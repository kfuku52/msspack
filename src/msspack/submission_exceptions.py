"""Content-bound human decisions for the built-in submission review."""
from __future__ import annotations

import hashlib
import json
import os
import stat
import tempfile
from collections.abc import Iterable, Mapping
from pathlib import Path

from .config_models import MSSPackConfig
from .config_validation import validate_approvals
from .execution import SYSTEM_ALIASES, _fingerprint
from .utils import MSSPackError, ensure_dir, expand_path, expand_user_path, resolve_path

DECISIONS_NAME = "submission-decisions.toml"


def configured_inputs(config: MSSPackConfig) -> tuple[Path, ...]:
    """Protect explicitly named inputs without loading the data or preparing databases."""
    annotation = config.functional_annotation
    sources = (
        config.inputs.fasta, config.inputs.gff,
        *(path for item in config.organelles
          for path in (item.fasta, item.gff, item.genbank, item.assessment_json)),
        annotation.reference_proteins, annotation.swissprot_fasta, annotation.uniref90_fasta,
        annotation.pfam_hmm, annotation.cdd_database, annotation.cdd_data_dir,
    )
    commands = (
        config.tools.java, config.tools.gff3sort, config.busco.command,
        annotation.diamond_command, annotation.hmmscan_command, annotation.hmmpress_command,
        annotation.rpsblast_command, annotation.rpsbproc_command,
    )
    paths: list[Path] = []
    for source in sources:
        if source.strip():
            # Relative inputs can be symlinks. Protect the selected file and
            # the configured name if it is redirected during validation.
            paths.extend((expand_path(source, config.base_dir), config.base_dir / expand_user_path(source)))
    paths.extend(Path(command) for command in commands if command and "/" in command)
    return tuple(dict.fromkeys(paths))


def review_directory(parent: Path) -> Path:
    """Never replace an earlier attempt or an input that aliases one of its files."""
    check_review_path(parent)
    return Path(tempfile.mkdtemp(prefix="review-", dir=ensure_dir(parent)))


def check_review_path(path: Path) -> None:
    for part in (path, *path.parents):
        if part.is_symlink() and (part not in SYSTEM_ALIASES or SYSTEM_ALIASES[part] != part.resolve()):
            raise MSSPackError(f"Refusing a symlink in submission review path: {part}")


def check_review_output(
    path: Path, *inputs: Path | None, linked_copy: Path | None = None,
    input_files: tuple[os.stat_result, ...] = (),
) -> None:
    check_review_path(path)
    try:
        info = path.lstat()
    except FileNotFoundError:
        return
    if not stat.S_ISREG(info.st_mode):
        raise MSSPackError(f"Expected a regular submission review output: {path}")
    if (any(os.path.samestat(info, source) for source in input_files)
            or any(source and source.exists() and path.samefile(source) for source in inputs)):
        raise MSSPackError(f"Refusing to overwrite a submission input: {path}")
    if info.st_nlink != 1 and not (
        info.st_nlink == 2 and linked_copy and linked_copy.exists() and path.samefile(linked_copy)
    ):
        raise MSSPackError(f"Expected a submission review output without extra links: {path}")


class ApprovalSnapshot:
    """Keep the same requested decisions across all targets of one invocation."""

    def __init__(self, source: Mapping[str, str] | None) -> None:
        self.source = source
        # Defer reporting invalid mappings until the current IDs are available.
        self._initial = dict(source) if isinstance(source, Mapping) else {}

    @staticmethod
    def capture(source: Mapping[str, str] | ApprovalSnapshot | None) -> ApprovalSnapshot:
        return source if isinstance(source, ApprovalSnapshot) else ApprovalSnapshot(source)

    def check(self) -> None:
        if self.source is not None and (not isinstance(self.source, Mapping) or self._initial != self.source):
            # Preserve the specific diagnostic for malformed decisions on retry.
            validate_approvals(self.source)
            raise MSSPackError("Review exceptions changed. Review and retry.")

    def load(self) -> dict[str, str]:
        self.check()
        validate_approvals(self._initial)
        return self._initial


class ReviewContext:
    """Bind each TSV record to the files actually reviewed for this target."""

    def __init__(
        self, ann: Path, fasta: Path, exceptions: Mapping[str, str] | ApprovalSnapshot | None = None,
        companion: Path | None = None,
        *, protected: Iterable[Path | None] = (),
        bindings: tuple[tuple[Path, Path], ...] = (),
    ) -> None:
        self._snapshot = ApprovalSnapshot.capture(exceptions)
        self.exceptions = self._snapshot.source
        self.inputs = (ann, fasta) if companion is None else (ann, fasta, companion)
        self._bindings = bindings
        self._check_bindings()
        self.protected = (*self.inputs, *protected, *(source for source, _ in bindings))
        self._files: dict[Path, str] = {}
        self._validated: dict[Path, str] = {}
        # Empty candidate files must reach the review so its report explains the failure.
        self.digests = tuple(self.watch(path, allow_empty=path in (ann, fasta)) for path in self.inputs)
        self.approvals: dict[str, str] = {}

    @staticmethod
    def input_digest(path: Path, *, allow_empty: bool = False) -> str:
        fingerprint = _fingerprint(path) if path.is_file() else None
        if not fingerprint or fingerprint["kind"] != "file" or (not allow_empty and not fingerprint["size"]):
            raise MSSPackError(f"Missing or empty submission review input: {path}")
        return str(fingerprint["sha256"])

    def watch(self, path: Path, *, allow_empty: bool = False, expected: str | None = None) -> str:
        digest = self.input_digest(path, allow_empty=allow_empty)
        if expected is None:
            expected = self._files.get(path, digest)
        if expected != digest:
            raise MSSPackError(f"Submission review input changed: {path}. Review and retry.")
        self._files[path] = digest
        return digest

    def load_approvals(self) -> None:
        # A failed retry must not record approvals from an earlier evaluation.
        self.approvals = {}
        self.approvals = self._snapshot.load()

    def finding_id(self, number: int, row: list[str]) -> str:
        # The record number distinguishes repeated identical warnings.
        payload = json.dumps(["msspack-review-v1", self.digests, number, row])
        return hashlib.sha256(payload.encode()).hexdigest()

    def _check_bindings(self) -> None:
        # Standalone validation locks and reads resolved paths. A caller's
        # symlink must still select that target, even for byte-identical files.
        for source, target in self._bindings:
            if resolve_path(source) != target:
                raise MSSPackError(f"Submission review input changed: {source}. Review and retry.")

    def check(self) -> None:
        """Check again before external validation and immediately before publication."""
        self._check_bindings()
        for path, digest in self._files.items():
            if self.input_digest(path) != digest:
                raise MSSPackError(f"Submission review input changed: {path}. Review and retry.")
        for path, digest in self._validated.items():
            # Empty logs and translations of submissions without CDS are valid.
            if self.input_digest(path, allow_empty=True) != digest:
                raise MSSPackError(f"Validation output changed: {path}. Review and retry.")
        self._snapshot.check()

    def bind_validation(self, digests: Mapping[Path, str]) -> None:
        """Keep successful tool outputs bound through publication."""
        self._validated.update(digests)
        self.check()

    def publication_digests(self, report: Path) -> dict[str, str]:
        paths = (*self.inputs[:2], report, report.with_name(DECISIONS_NAME))
        expected = {path.name: self._files[path] for path in paths}
        # Tool logs live outside the generation.
        expected.update((path.name, digest) for path, digest in self._validated.items()
                        if path.parent == self.inputs[0].parent)
        return expected

    @property
    def validation_inputs(self) -> tuple[Path | None, ...]:
        """Validation must also preserve the report and the decision record."""
        return (*self.protected, *(path for path in self._files if path not in self.inputs))
