"""Enforce submission rules and record review decisions separately from official tool results."""
from __future__ import annotations

import hashlib
import json
import logging
import re
import sys
from collections import Counter
from collections.abc import Iterable, Iterator
from contextlib import nullcontext
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from .submission_exceptions import DECISIONS_NAME, ReviewContext, check_review_output
from .submission_metadata import METADATA_FEATURES, MetadataReview
from .submission_review import (
    CODON_STARTS,
    DEFAULT_MINIMUM_INTRON_SIZE,
    MINIMUM_CDS_BP,
    MINIMUM_WGS_BP,
    REVIEW_COLUMNS,
    _local_location,
    _ReviewStream,
    _simple_length,
    _source_length,
    submission_warnings,
    write_submission_review,
)
from .submission_transcripts import exon_chain
from .utils import MSSPackError, atomic_binary_writer

if TYPE_CHECKING:
    from .config import MSSPackConfig

_FILE_ERRORS = frozenset({
    "ambiguous_annotation_row", "ambiguous_metadata", "ungrouped_annotation", "unreviewed_source",
    "empty_submission", "reserved_entry_name", "invalid_assembly_gap_location",
    "missing_estimated_length", "invalid_estimated_length",
    "long_unknown_gap", "inconsistent_unknown_gap_length",
    "invalid_hold_date", "misplaced_hold_date",
})
_BLOCKING = _FILE_ERRORS | {"unreviewed_cds_location", "unreviewed_codon_start"}
# Only the writer's advisory shapes may acquire an approvable finding ID.
_METADATA_WARNINGS = {
    "missing_genome_coverage": "ST_COMMENT",
    "unexpected_isolate": "source", "unexpected_strain": "source", "unexpected_hold_date": "DATE",
    **{pattern.format(key.lower().replace(" ", "_")): feature
       for key, feature in METADATA_FEATURES.items()
       for pattern in ("inconsistent_{}", "companion_{}_mismatch")},
}
_FEATURE_WARNINGS = {
    "short_wgs_entry": ("source",), "circular_organelle_draft_definition": ("source",),
    "short_cds": ("CDS",), "single_base_cds_segment": ("CDS",), "cds_product_review": ("CDS",),
    "short_cds_intron": ("CDS",), "shared_cds_segment": ("CDS",),
    "shared_intron": ("CDS", "mRNA", "CDS,mRNA"), "redundant_intron": ("intron",),
    "mrna_cds_exact_match": ("mRNA",), "mrna_cds_shared_end": ("mRNA",),
    "trna_gene_product_mismatch": ("tRNA",), "organelle_trna_gene_suffix": ("tRNA",),
}
_CONTROL = re.compile(r"[\x00-\x08\x0a-\x1f\x7f-\x9f\u2028\u2029\ufeff]")


def write_candidate_review(
    ann: Path, report: Path, config: MSSPackConfig | None = None,
    *, nuclear_metadata: MetadataReview | None = None, fasta_path: Path | None = None,
    candidate: ReviewContext | None = None,
) -> None:
    """Only builds have sample and release expectations for the candidate."""
    try:
        if candidate:
            # Check both destinations before opening either one. The atomic writers
            # also refuse replacement if a file appears after this check.
            for path in (report, report.with_name(DECISIONS_NAME)):
                check_review_output(path, *candidate.protected)
                if path.exists():
                    raise MSSPackError(f"Refusing to overwrite existing file: {path}")
        generated = hashlib.sha256()
        write_submission_review(
            ann, report, require_complete=True, nuclear_metadata=nuclear_metadata, fasta_path=fasta_path,
            _record=generated.update if candidate else None,
            _input_digests=candidate.digests if candidate else None,
            minimum_intron_size=(
                config.pipeline.min_artificial_intron_size if config else DEFAULT_MINIMUM_INTRON_SIZE
            ),
            expected_isolate=(config.sample.isolate.strip() or None) if config else None,
            expected_strain=(config.sample.strain.strip() or None) if config else None,
            expected_hold_date=(config.submission.hold_date or None) if config else None,
        )
        if candidate:
            candidate.watch(report, expected=generated.hexdigest())
    except (MSSPackError, OSError, ValueError) as exc:
        raise MSSPackError(
            f"Could not complete built-in submission review of {ann} (report {report}): {exc}"
        ) from exc


def _code_counts(codes: Counter[str]) -> str:
    return ", ".join(f"{code}={count}" for code, count in codes.items())


def _count(number: int, noun: str) -> str:
    return f"{number} {noun}" + ("" if number == 1 else "s")


def _review_rows(handle: Iterable[bytes], report: Path, expected: str | None) -> Iterator[list[str]]:
    # MSS fields cannot contain tabs or newlines. Split physical records first
    # so quoting cannot hide a finding. Companion details can exceed the CSV
    # module's process-wide field limit.
    consumed = hashlib.sha256()
    for number, data in enumerate(handle, 1):
        consumed.update(data)
        line = data.decode("utf-8")
        text = line.removesuffix("\n").removesuffix("\r")
        row = text.split("\t", len(REVIEW_COLUMNS))
        if (not line.endswith("\n") or len(row) != len(REVIEW_COLUMNS)
                or (not text.replace("\t", "").isprintable() and _CONTROL.search(text))):
            raise MSSPackError(f"Invalid submission review row in {report} at line {number}")
        if '"' in text:
            for i, field in enumerate(row):
                if '"' in field:
                    # csv.writer quotes only fields containing literal quotes,
                    # doubling each quote inside the enclosing pair.
                    value = field[1:-1].replace('""', '"')
                    if '"' not in value or field != '"' + value.replace('"', '""') + '"':
                        raise MSSPackError(f"Invalid submission review quoting in {report} at line {number}")
                    row[i] = value
        yield row
    # Check the stream itself before committing decisions. A temporary
    # substitution can leave the path unchanged at both fingerprint checks.
    if expected is not None and consumed.hexdigest() != expected:
        raise MSSPackError(f"Submission review input changed: {report}. Review and retry.")


def _shared_loci(locus: str, ambiguous: bool) -> bool:
    # The display joins distinct opaque tags, which can themselves contain
    # commas. At least one comma must be a possible boundary between tags.
    separator = r"(?<=.),(?=.)" if ambiguous else r"(?<=\S),(?=\S)"
    return any(locus[:m.start()] != locus[m.end():] for m in re.finditer(separator, locus))


def _valid_warning(row: list[str], errors: Counter[str], empty_source: str | None) -> bool:
    code, entry, feature, locus, location, _ = row
    if entry != entry.strip() or location != location.strip():
        return False
    if entry == "COMMON":
        if location and not errors["reserved_entry_name"]:
            return False
        # Only the coverage summary can refer to COMMON in MetadataReview.
        if code != "missing_genome_coverage" and (
            code in _METADATA_WARNINGS or code in {"organelle_trna_gene_suffix", "circular_organelle_draft_definition"}
        ):
            return False
    # On ambiguous ANN input the writer retains the original tag for diagnosis.
    if locus != locus.strip() and not errors["ambiguous_annotation_row"]:
        return False
    if code in _METADATA_WARNINGS:
        # One COMMON date applies to the whole file. Different effective
        # dates require an entry override or a misplaced COMMON header.
        if code == "inconsistent_hold_date" and not (
            errors["misplaced_hold_date"] or errors["ungrouped_annotation"] or errors["reserved_entry_name"]
        ):
            return False
        return feature == _METADATA_WARNINGS[code] and not locus and not location
    if feature not in _FEATURE_WARNINGS.get(code, ()):
        return False
    # tRNA checks compare names even on fragments without coordinates.
    # Product locations are checked against the next rows in the evaluation loop.
    if feature == "tRNA" or code == "cds_product_review":
        return True
    if code == "circular_organelle_draft_definition":
        return entry == empty_source or _local_location(location) is not None
    if code == "short_wgs_entry":
        length = _source_length(location)
        return length is not None and length < MINIMUM_WGS_BP
    if code == "short_cds":
        # The report has no codon_start column. Allow every supported offset.
        span = _local_location(location)
        if span is None:
            return False
        length = sum(int(part.end) - int(part.start) for part in span.parts)
        return length - (int(CODON_STARTS[-1]) - 1) < MINIMUM_CDS_BP
    if code == "single_base_cds_segment":
        return ".." not in location and _simple_length(location) == 1
    if code in {"mrna_cds_exact_match", "mrna_cds_shared_end"}:
        return bool(locus) and exon_chain(location) is not None
    if code in {"shared_intron", "shared_cds_segment"}:
        if not _shared_loci(locus, bool(errors["ambiguous_annotation_row"])):
            return False
    return bool(locus) and _simple_length(location) is not None


@dataclass(frozen=True)
class ReviewSummary:
    approved: Counter[str]
    pending: Counter[str]

    @property
    def warnings(self) -> int:
        return self.approved.total() + self.pending.total()

    def describe(self) -> str:
        counts = f"{self.approved.total()} approved, {self.pending.total()} unresolved"
        details = f" Unresolved ({_code_counts(self.pending)})." if self.pending else ""
        if self.approved:
            details += f" Approved ({_code_counts(self.approved)})."
        return f"{_count(self.warnings, 'warning')} ({counts}).{details}"


def require_submission_review(
    report: Path, candidate: ReviewContext | None = None, *, reused: bool = False,
) -> int:
    """Return the warning count, rejecting errors and invalid decisions."""
    return evaluate_submission_review(report, candidate, reused=reused).warnings


def evaluate_submission_review(
    report: Path, candidate: ReviewContext | None = None, *, reused: bool = False,
) -> ReviewSummary:
    """Always decide afresh, even when the six-column report was reused."""
    errors: Counter[str] = Counter()
    summary = ReviewSummary(Counter(), Counter())
    decisions = report.with_name(DECISIONS_NAME)
    generated = hashlib.sha256()
    invalid = ""
    expected = None
    if candidate:
        check_review_output(decisions, report, *candidate.protected)
        expected = candidate.watch(report)
        try:
            candidate.load_approvals()
        except MSSPackError as exc:
            # Still issue current IDs and all diagnostics. An invalid mapping always stops the gate.
            invalid = f"{exc}. "
    try:
        with (
            report.open("rb") as handle,
            atomic_binary_writer(decisions, overwrite="never") if candidate else nullcontext() as target,
        ):
            rows = _review_rows(handle, report, expected)
            if next(rows, None) != REVIEW_COLUMNS:
                raise MSSPackError(f"Invalid submission review header in {report}")
            audit = _ReviewStream(target, generated.update) if target is not None else None
            if audit:
                audit.write("# Copy to a separate file. Justify each accepted warning. Fix errors at source.\n")
                audit.write("[approvals]\n")
            encode_reason = json.JSONEncoder(ensure_ascii=False).encode
            empty_source = None
            unreadable_cds: tuple[int, list[str]] | None = None
            for number, row in enumerate(rows, start=2):
                code = row[0]
                if (not row[5].strip() or (not row[1].strip() and code != "empty_submission")
                        or (not row[2].strip() and code != "ungrouped_annotation")):
                    raise MSSPackError(f"Invalid submission review row in {report} at line {number}")
                # A CDS may have multiple product warnings. For an unreadable
                # location the writer immediately follows them with that CDS's error.
                if unreadable_cds:
                    start, fields = unreadable_cds
                    if row[1:5] != fields or code not in {"cds_product_review", "unreviewed_cds_location"}:
                        raise MSSPackError(f"Invalid submission review row in {report} at line {start}")
                    if code == "unreviewed_cds_location":
                        unreadable_cds = None
                if code in _BLOCKING:
                    errors[code] += 1
                    if code == "empty_submission" and row[2] == "source":
                        empty_source = row[1]
                    if audit:
                        audit.write(f"# TSV row {number}: {code} (error, cannot approve)\n")
                    continue
                if not _valid_warning(row, errors, empty_source):
                    raise MSSPackError(f"Invalid submission review row in {report} at line {number}")
                if code == "cds_product_review" and not unreadable_cds:
                    if exon_chain(row[4]) is None and _local_location(row[4]) is None:
                        unreadable_cds = number, row[1:5]
                key = candidate.finding_id(number, row) if candidate else ""
                reason = candidate.approvals.get(key, "") if candidate else ""
                if reason:
                    summary.approved[code] += 1
                else:
                    summary.pending[code] += 1
                if audit:
                    status = "approved" if reason else "pending"
                    audit.write(f'# TSV row {number}: "{code}" ({status})\n{key} = {encode_reason(reason)}\n')
            if unreadable_cds:
                raise MSSPackError(f"Invalid submission review row in {report} at line {unreadable_cds[0]}")
    except (OSError, ValueError) as exc:
        raise MSSPackError(f"Cannot complete submission review {report}: {exc}") from exc
    if candidate:
        candidate.watch(decisions, expected=generated.hexdigest())
    if errors or invalid:
        status = " (reused)" if reused else ""
        details = f" ({_code_counts(errors)})" if errors else ""
        paths = f"{report} and {decisions}" if candidate else str(report)
        raise MSSPackError(
            f"{invalid}Built-in submission review{status} failed with {_count(errors.total(), 'error')}{details} "
            f"and {summary.describe()} See {paths}. Correct errors and retry."
        )
    if candidate:
        candidate.check()
    return summary


def report_submission_review(report: Path, warnings: ReviewSummary | int, *, reused: bool = False) -> None:
    status = " (reused)" if reused else ""
    details = warnings.describe() if isinstance(warnings, ReviewSummary) else f"{_count(warnings, 'warning')}."
    advice = ""
    if isinstance(warnings, ReviewSummary) and warnings.pending:
        advice = (
            " Review unresolved warnings before submission. Correct the inputs or document reviewed IDs "
            "with reasons in [project.approvals] or via --review-exceptions-stdin."
        )
    print(f"Built-in submission review{status}: 0 errors, {details} "
          f"See {report} and {report.with_name(DECISIONS_NAME)}.{advice}", file=sys.stderr)


def review_edits(lines: Iterable[str]) -> Counter[str]:
    """Review the staged ANN without creating a public report or enforcing findings."""
    rows = submission_warnings(lines, DEFAULT_MINIMUM_INTRON_SIZE, MetadataReview(), {}, require_source=True)
    return Counter(row[0] for row in rows)


def report_edits(ann: Path, findings: Counter[str]) -> None:
    details = f" ({_code_counts(findings)})" if findings else ""
    # Keep feature diagnostics informational during editing. The console shows both levels.
    level = logging.WARNING if _FILE_ERRORS.intersection(findings) else logging.INFO
    logging.getLogger(__name__).log(
        level, "Built-in submission review of %s: %s%s. No approval granted. Use review-submission for details.",
        ann, _count(findings.total(), "warning"), details,
    )
