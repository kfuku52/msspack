"""Content-bound human decisions for the built-in submission review."""
from __future__ import annotations

import hashlib
import json
import stat
import tempfile
from collections.abc import Iterable, Mapping
from pathlib import Path

from .config_models import MSSPackConfig
from .config_validation import validate_approvals
from .execution import SYSTEM_ALIASES, _fingerprint
from .utils import MSSPackError, ensure_dir, expand_path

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
    return (
        *(expand_path(source, config.base_dir) for source in sources if source.strip()),
        *(Path(command) for command in commands if command and "/" in command),
    )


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
) -> None:
    check_review_path(path)
    try:
        info = path.lstat()
    except FileNotFoundError:
        return
    if not stat.S_ISREG(info.st_mode):
        raise MSSPackError(f"Expected a regular submission review output: {path}")
    if any(source and source.exists() and path.samefile(source) for source in inputs):
        raise MSSPackError(f"Refusing to overwrite a submission input: {path}")
    if info.st_nlink != 1 and not (
        info.st_nlink == 2 and linked_copy and linked_copy.exists() and path.samefile(linked_copy)
    ):
        raise MSSPackError(f"Expected a submission review output without extra links: {path}")


class ReviewContext:
    """Bind each TSV record to the files actually reviewed for this target."""

    def __init__(
        self, ann: Path, fasta: Path, exceptions: Mapping[str, str] | None = None,
        companion: Path | None = None,
        *, protected: Iterable[Path | None] = (),
    ) -> None:
        self.exceptions = exceptions
        self.inputs = (ann, fasta) if companion is None else (ann, fasta, companion)
        self.protected = (*self.inputs, *protected)
        self._files: dict[Path, str] = {}
        # Empty candidate files must reach the review so its report explains the failure.
        self.digests = tuple(self.watch(path, allow_empty=path in (ann, fasta)) for path in self.inputs)
        self.approvals: dict[str, str] = {}

    @staticmethod
    def _digest(path: Path, *, allow_empty: bool = False) -> str:
        fingerprint = _fingerprint(path) if path.is_file() else None
        if not fingerprint or fingerprint["kind"] != "file" or (not allow_empty and not fingerprint["size"]):
            raise MSSPackError(f"Missing or empty submission review input: {path}")
        return str(fingerprint["sha256"])

    def watch(self, path: Path, *, allow_empty: bool = False, expected: str | None = None) -> str:
        digest = self._digest(path, allow_empty=allow_empty)
        if expected is None:
            expected = self._files.get(path, digest)
        if expected != digest:
            raise MSSPackError(f"Submission review input changed: {path}. Review and retry.")
        self._files[path] = digest
        return digest

    def load_approvals(self) -> None:
        if self.exceptions is not None:
            validate_approvals(self.exceptions)
            self.approvals = dict(self.exceptions)

    def finding_id(self, number: int, row: list[str]) -> str:
        # The record number distinguishes repeated identical warnings.
        payload = json.dumps(["msspack-review-v1", self.digests, number, row])
        return hashlib.sha256(payload.encode()).hexdigest()

    def check(self) -> None:
        """Check again before external validation and immediately before publication."""
        for path, digest in self._files.items():
            if self._digest(path) != digest:
                raise MSSPackError(f"Submission review input changed: {path}. Review and retry.")
        if self.exceptions is not None and self.approvals != self.exceptions:
            raise MSSPackError("Review exceptions changed. Review and retry.")

    @property
    def validation_inputs(self) -> tuple[Path | None, ...]:
        """Validation must also preserve the report and the decision record."""
        return (*self.protected, *(path for path in self._files if path not in self.inputs))
