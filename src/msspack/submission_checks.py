"""Enforce submission rules and human review separately from official tool results."""
from __future__ import annotations

import csv
import hashlib
import json
import logging
import os
import sys
import threading
from collections import Counter
from collections.abc import Iterable, Iterator
from contextlib import nullcontext
from pathlib import Path
from typing import TYPE_CHECKING

from .submission_exceptions import DECISIONS_NAME, ReviewContext, check_review_output
from .submission_metadata import MetadataReview
from .submission_review import (
    DEFAULT_MINIMUM_INTRON_SIZE,
    REVIEW_COLUMNS,
    submission_warnings,
    write_submission_review,
)
from .utils import MSSPackError, atomic_text_writer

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
_CSV_LIMIT_LOCK = threading.Lock()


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


def _review_rows(reader: Iterator[list[str]], report_bytes: int) -> Iterator[list[str]]:
    # One companion detail can span thousands of entries. The UTF-8 report's
    # byte size bounds every field. CSV limits are shared, so serialize changes
    # between reviews and restore the limit before processing each record.
    while True:
        with _CSV_LIMIT_LOCK:
            limit = csv.field_size_limit()
            if report_bytes > limit:
                csv.field_size_limit(report_bytes)
                try:
                    row = next(reader, None)
                finally:
                    csv.field_size_limit(limit)
            else:
                row = next(reader, None)
        if row is None:
            return
        yield row


def require_submission_review(
    report: Path, candidate: ReviewContext | None = None, *, reused: bool = False,
) -> int:
    """Always decide afresh, even when the six-column report was reused."""
    errors: Counter[str] = Counter()
    pending: Counter[str] = Counter()
    approved = 0
    decisions = report.with_name(DECISIONS_NAME)
    invalid = ""
    if candidate:
        check_review_output(decisions, report, *candidate.protected)
        candidate.watch(report)
        try:
            candidate.load_approvals()
        except MSSPackError as exc:
            # Still issue current IDs and all diagnostics. An invalid mapping always stops the gate.
            invalid = f"{exc}. "
    try:
        with (
            report.open(encoding="utf-8", newline="") as handle,
            atomic_text_writer(decisions, overwrite="never") if candidate else nullcontext() as audit,
        ):
            reader = csv.reader(handle, delimiter="\t", strict=True)
            rows = _review_rows(reader, os.fstat(handle.fileno()).st_size)
            if next(rows, None) != REVIEW_COLUMNS:
                raise MSSPackError(f"Invalid submission review header in {report}")
            if audit:
                audit.write("# Copy to a separate file. Justify each accepted warning. Fix errors at source.\n")
                audit.write("[approvals]\n")
            for number, row in enumerate(rows, start=2):
                if len(row) != len(REVIEW_COLUMNS) or not row[0].strip():
                    raise MSSPackError(f"Invalid submission review row in {report} at line {reader.line_num}")
                code = row[0]
                if code in _BLOCKING:
                    errors[code] += 1
                    if audit:
                        audit.write(f"# TSV row {number}: {code} (error, cannot approve)\n")
                    continue
                key = candidate.finding_id(number, row) if candidate else ""
                reason = candidate.approvals.get(key, "") if candidate else ""
                if reason:
                    approved += 1
                else:
                    pending[code] += 1
                if audit:
                    status = "approved" if reason else "pending"
                    audit.write(f"# TSV row {number}: {json.dumps(code)} ({status})\n")
                    audit.write(f"{key} = {json.dumps(reason, ensure_ascii=False)}\n")
    except (OSError, ValueError, csv.Error) as exc:
        raise MSSPackError(f"Cannot complete submission review {report}: {exc}") from exc
    warnings = approved + pending.total()
    if errors or pending or invalid:
        status = " (reused)" if reused else ""
        details = f" ({_code_counts(errors)})" if errors else ""
        missing = f" ({_code_counts(pending)})" if pending else ""
        recovery = "Correct errors and unresolved findings, then retry."
        if candidate and pending:
            recovery += (
                f" Copy only reviewed IDs from {decisions} into [project.approvals] in the config "
                "and justify each one, or pipe a reviewed [approvals] table to --review-exceptions-stdin."
            )
        raise MSSPackError(
            f"{invalid}Built-in submission review{status} failed with {_count(errors.total(), 'error')}{details} "
            f"and {_count(warnings, 'warning')} ({approved} approved, {pending.total()} unresolved)"
            f"{missing}. See {report}. {recovery}"
        )
    if candidate:
        candidate.watch(decisions)
        candidate.check()
    return warnings


def report_submission_review(report: Path, warnings: int, *, reused: bool = False) -> None:
    status = " (reused)" if reused else ""
    print(f"Built-in submission review{status}: 0 errors, {_count(warnings, 'warning')} "
          f"({warnings} approved, 0 unresolved). See {report} and {report.with_name(DECISIONS_NAME)}",
          file=sys.stderr)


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
