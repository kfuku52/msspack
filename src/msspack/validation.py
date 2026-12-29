from __future__ import annotations

import hashlib
import json
import os
import re
import stat
from collections import Counter
from collections.abc import Callable, Mapping
from dataclasses import dataclass, replace
from functools import partial
from pathlib import Path
from typing import Literal, cast

from Bio.SeqFeature import Location

from .config import MSSPackConfig, _load_config
from .ddbj_tools import ToolInstallation, require_installed, run_parser, run_transchecker
from .execution import (
    NamedJob,
    _cache_state_path,
    append_job_if_needed,
    command_fingerprint,
    module_origin,
    path_list,
    run_named_jobs,
)
from .manifest_io import read_json_object
from .output_state import OUTPUT_LOCK_NAME, output_directory_lock
from .step_logging import count_fasta_records
from .submission_checks import (
    report_submission_review,
    require_submission_review,
    write_candidate_review,
)
from .submission_exceptions import (
    ReviewContext,
    check_review_output,
    check_review_path,
    configured_inputs,
    review_directory,
)
from .submission_review import SUBMISSION_REVIEW_NAME
from .utils import (
    CommandExecutionError,
    MSSPackError,
    ensure_dir,
    expand_user_path,
    resolve_path,
    write_text,
)

ValidationStatus = Literal["passed", "failed", "not_run"]
VALIDATION_COMPONENTS = ("parser", "transchecker")
VALIDATION_LABELS = {
    "parser": "Parser",
    "transchecker": "transChecker",
}
VALIDATION_SUMMARY_SCHEMA_VERSION = 1


@dataclass(frozen=True)
class ValidationCheckResult:
    component: str
    label: str
    status: ValidationStatus
    version: str | None
    log_path: Path | None
    output_paths: dict[str, Path]
    warning_count: int = 0
    error_count: int = 0
    record_counts: dict[str, int] | None = None
    message: str | None = None

    def to_dict(self) -> dict[str, object]:
        payload: dict[str, object] = {
            "component": self.component,
            "label": self.label,
            "status": self.status,
            "version": self.version,
            "log_path": str(self.log_path) if self.log_path is not None else None,
            "outputs": {key: str(path) for key, path in self.output_paths.items()},
            "warning_count": self.warning_count,
            "error_count": self.error_count,
            "record_counts": dict(self.record_counts or {}),
            "message": self.message,
        }
        return payload

    @classmethod
    def from_dict(cls, payload: object, *, source: Path) -> ValidationCheckResult:
        if not isinstance(payload, dict):
            raise MSSPackError(f"Invalid DDBJ validation check in {source}")
        component = payload.get("component")
        label = payload.get("label")
        status_value = payload.get("status")
        if not isinstance(component, str) or component not in VALIDATION_COMPONENTS:
            raise MSSPackError(f"Invalid DDBJ validation component in {source}")
        if not isinstance(label, str) or not label:
            raise MSSPackError(f"Invalid DDBJ validation label in {source}")
        if status_value not in ("passed", "failed", "not_run"):
            raise MSSPackError(f"Invalid DDBJ validation status in {source}")
        status = cast(ValidationStatus, status_value)
        version_value = payload.get("version")
        if version_value is not None and not isinstance(version_value, str):
            raise MSSPackError(f"Invalid DDBJ validation version in {source}")
        log_value = payload.get("log_path")
        if log_value is not None and not isinstance(log_value, str):
            raise MSSPackError(f"Invalid DDBJ validation log path in {source}")
        raw_outputs = payload.get("outputs", {})
        if not isinstance(raw_outputs, dict) or not all(
            isinstance(key, str) and isinstance(value, str)
            for key, value in raw_outputs.items()
        ):
            raise MSSPackError(f"Invalid DDBJ validation outputs in {source}")
        raw_records = payload.get("record_counts", {})
        if not isinstance(raw_records, dict) or not all(
            isinstance(key, str)
            and isinstance(value, int)
            and not isinstance(value, bool)
            and value >= 0
            for key, value in raw_records.items()
        ):
            raise MSSPackError(f"Invalid DDBJ validation record counts in {source}")
        warning_count = payload.get("warning_count", 0)
        error_count = payload.get("error_count", 0)
        if (
            not isinstance(warning_count, int)
            or isinstance(warning_count, bool)
            or warning_count < 0
            or not isinstance(error_count, int)
            or isinstance(error_count, bool)
            or error_count < 0
        ):
            raise MSSPackError(f"Invalid DDBJ validation diagnostic counts in {source}")
        message = payload.get("message")
        if message is not None and not isinstance(message, str):
            raise MSSPackError(f"Invalid DDBJ validation message in {source}")
        return cls(
            component=component,
            label=label,
            status=status,
            version=version_value,
            log_path=Path(log_value) if isinstance(log_value, str) else None,
            output_paths={
                cast(str, key): Path(cast(str, value))
                for key, value in raw_outputs.items()
            },
            warning_count=warning_count,
            error_count=error_count,
            record_counts={
                cast(str, key): cast(int, value) for key, value in raw_records.items()
            },
            message=message,
        )


@dataclass(frozen=True)
class ValidationSummary:
    path: Path
    status: ValidationStatus
    checks: tuple[ValidationCheckResult, ...]

    @property
    def attempted(self) -> bool:
        return any(check.status != "not_run" for check in self.checks)

    def to_dict(self) -> dict[str, object]:
        return {
            "schema_version": VALIDATION_SUMMARY_SCHEMA_VERSION,
            "status": self.status,
            "attempted": self.attempted,
            "checks": {check.component: check.to_dict() for check in self.checks},
        }


def _parse_check(payload: object, *, source: Path, component: str) -> ValidationCheckResult:
    check = ValidationCheckResult.from_dict(payload, source=source)
    if check.component != component:
        raise MSSPackError(f"Mismatched DDBJ validation component in {source}")
    if check.label != VALIDATION_LABELS[component]:
        raise MSSPackError(f"Mismatched DDBJ validation label in {source}")
    return check


def load_validation_summary(path: Path) -> ValidationSummary | None:
    payload = read_json_object(path, description="DDBJ validation summary")
    if payload is None:
        return None
    schema = payload.get("schema_version")
    if type(schema) is not int or schema != VALIDATION_SUMMARY_SCHEMA_VERSION:
        raise MSSPackError(f"Unsupported DDBJ validation summary schema: {path}")
    status_value = payload.get("status")
    if status_value not in ("passed", "failed", "not_run"):
        raise MSSPackError(f"Invalid DDBJ validation summary status: {path}")
    raw_checks = payload.get("checks")
    if not isinstance(raw_checks, dict):
        raise MSSPackError(f"Invalid DDBJ validation checks: {path}")
    if set(raw_checks) != set(VALIDATION_COMPONENTS):
        raise MSSPackError(f"Invalid DDBJ validation check set: {path}")
    typed_checks = tuple(
        _parse_check(raw_checks[component], source=path, component=component)
        for component in VALIDATION_COMPONENTS
    )
    expected_status = _summary_status(typed_checks)
    if status_value != expected_status:
        raise MSSPackError(
            f"DDBJ validation summary status does not match its checks: {path}"
        )
    attempted_value = payload.get("attempted")
    if not isinstance(attempted_value, bool):
        raise MSSPackError(f"Invalid DDBJ validation attempted flag: {path}")
    expected_attempted = any(check.status != "not_run" for check in typed_checks)
    if attempted_value != expected_attempted:
        raise MSSPackError(
            f"DDBJ validation attempted flag does not match its checks: {path}"
        )
    return ValidationSummary(
        path=path,
        status=cast(ValidationStatus, status_value),
        checks=typed_checks,
    )


@dataclass(frozen=True)
class ValidationOptions:
    cache_dir: Path | None
    heap: str
    parallel: bool
    java_cmd: str = "java"
    run_parser: bool = True
    run_transchecker: bool = True
    review_trans_splicing_overlaps: bool = False

    @classmethod
    def from_config(cls, config: MSSPackConfig | None) -> ValidationOptions:
        if config is None:
            return cls(
                cache_dir=None,
                heap="16G",
                parallel=True,
                java_cmd="java",
            )
        return cls(
            cache_dir=config.cache_dir,
            heap=config.tools.java_heap,
            parallel=config.pipeline.validate_in_parallel,
            java_cmd=config.tools.java,
            run_parser=config.pipeline.validate_with_parser,
            run_transchecker=config.pipeline.validate_with_transchecker,
        )

    @classmethod
    def for_explicit_validate(cls, config: MSSPackConfig | None) -> ValidationOptions:
        options = cls.from_config(config)
        return cls(
            cache_dir=options.cache_dir,
            heap=options.heap,
            parallel=options.parallel,
            java_cmd=options.java_cmd,
            run_parser=True,
            run_transchecker=True,
        )


@dataclass(frozen=True)
class ValidationArtifacts:
    ann_path: Path
    fasta_path: Path
    logs_dir: Path
    output_dir: Path

    @classmethod
    def for_existing_submission(
        cls,
        *,
        ann_path: Path,
        fasta_path: Path,
    ) -> ValidationArtifacts:
        base = ann_path.parent
        return cls(
            ann_path=ann_path,
            fasta_path=fasta_path,
            logs_dir=base / "logs",
            output_dir=base / "validation",
        )

    @property
    def parser_log(self) -> Path:
        return self.logs_dir / "parser.log"

    @property
    def transchecker_log(self) -> Path:
        return self.logs_dir / "transchecker.log"

    @property
    def aa_fasta(self) -> Path:
        return self.output_dir / "transChecker.aa.fasta"

    @property
    def nuc_fasta(self) -> Path:
        return self.output_dir / "transChecker.nuc.fasta"

    @property
    def parser_result(self) -> Path:
        return self.output_dir / "ddbj-parser-result.json"

    @property
    def transchecker_result(self) -> Path:
        return self.output_dir / "ddbj-transchecker-result.json"

    @property
    def submission_review(self) -> Path:
        return self.output_dir / SUBMISSION_REVIEW_NAME

    @property
    def validation_summary(self) -> Path:
        return self.output_dir / "ddbj-validation-summary.json"

    @property
    def parser_outputs(self) -> list[Path]:
        return [self.parser_log, self.parser_result]

    @property
    def transchecker_outputs(self) -> list[Path]:
        return [self.transchecker_log, self.aa_fasta, self.nuc_fasta, self.transchecker_result]

    def result_paths(
        self,
        *,
        include_parser: bool,
        include_transchecker: bool,
    ) -> dict[str, Path]:
        paths: dict[str, Path] = {"validation_summary": self.validation_summary}
        if include_parser:
            paths["parser_log"] = self.parser_log
        if include_transchecker:
            paths["transchecker_log"] = self.transchecker_log
            paths["aa_fasta"] = self.aa_fasta
            paths["nuc_fasta"] = self.nuc_fasta
        return paths


def _diagnostic_counts(log_path: Path) -> tuple[int, int]:
    if not log_path.is_file():
        return 0, 0
    warnings = 0
    errors = 0
    for line in log_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if re.search(r"(?:^|:)WAR(?=:)|\[\s*WARN(?:ING)?\s*\]", line, re.IGNORECASE):
            warnings += 1
        if re.search(r"(?:^|:)(?:ERR|ER\d)(?=:)|\[\s*ERROR\s*\]", line, re.IGNORECASE):
            errors += 1
    return warnings, errors


def _mss_cds_catalog(ann_path: Path) -> list[tuple[str, str, dict[str, str]]]:
    """Keep entry/location identity for CDS skipped by the official exception policy."""
    catalog: list[tuple[str, str, dict[str, str]]] = []
    entry = ""
    active: dict[str, str] | None = None
    with ann_path.open(encoding="utf-8") as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 3:
                continue
            fields += [""] * (5 - len(fields))
            if fields[0] and fields[0] != "COMMON":
                entry = fields[0]
            if fields[1]:
                active = None
                if fields[1] == "CDS":
                    active = {}
                    catalog.append((entry, fields[2], active))
            if active is not None and fields[3] in {"exception", "translation"}:
                active[fields[3]] = fields[4]
    return catalog


def _translated_locations(path: Path) -> Counter[tuple[str, str]]:
    locations: Counter[tuple[str, str]] = Counter()
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            fields = line[1:].strip().split(maxsplit=1)
            if len(fields) != 2 or "." not in fields[0]:
                raise MSSPackError(f"Unrecognizable transChecker record identity: {line.strip()}")
            entry, number = fields[0].rsplit(".", 1)
            if not number.isdigit():
                raise MSSPackError(f"Unrecognizable transChecker record identity: {line.strip()}")
            locations[(entry, re.sub(r"\s+", "", fields[1]))] += 1
    return locations


def _review_trans_splicing_warnings(ann_path: Path, log_path: Path) -> bool:
    """Prove JP0082 is a non-monotonic trans-splicing path, not overlapping DNA."""
    log = log_path.read_text(encoding="utf-8")
    diagnostics = [line for line in log.splitlines() if re.match(r"JP\d+:", line)]
    if not diagnostics or not re.search(r"jParser .* finished", log):
        return False
    warnings, errors = _diagnostic_counts(log_path)
    if errors or warnings != len(diagnostics):
        return False
    annotation = ann_path.read_text(encoding="utf-8").splitlines()
    for line in diagnostics:
        match = re.match(r"JP0082:WAR:LOC:ANN:Line \[(\d+)\]:", line)
        if not match:
            return False
        index = int(match[1]) - 1
        if not 0 <= index < len(annotation):
            return False
        fields = annotation[index].split("\t")
        if len(fields) < 5 or fields[1] != "CDS":
            return False
        qualifiers = {fields[3]}
        for following in annotation[index + 1:]:
            columns = following.split("\t")
            if len(columns) < 4 or columns[0] or columns[1]:
                break
            qualifiers.add(columns[3])
        if "trans_splicing" not in qualifiers:
            return False
        try:
            location = Location.fromstring(fields[2])
            intervals = sorted((int(part.start), int(part.end)) for part in location.parts)
        except (ValueError, TypeError, AttributeError):
            return False
        if (len(intervals) < 2 or any(part.ref or part.ref_db for part in location.parts)
                or any(start >= end for start, end in intervals)
                or any(left[1] > right[0] for left, right in zip(intervals, intervals[1:], strict=False))):
            return False
    return True


def _write_check_result(path: Path, result: ValidationCheckResult) -> Path:
    write_text(path, json.dumps(result.to_dict(), indent=2, sort_keys=True) + "\n")
    return path


def _read_check_result(path: Path, component: str) -> ValidationCheckResult:
    payload = read_json_object(path, description="DDBJ validation result")
    if payload is None:
        raise MSSPackError(f"Missing DDBJ validation result: {path}")
    return _parse_check(payload, source=path, component=component)


def _result_for_component(
    *,
    component: str,
    installation: ToolInstallation,
    status: ValidationStatus,
    log_path: Path,
    output_paths: dict[str, Path] | None = None,
    record_counts: dict[str, int] | None = None,
    message: str | None = None,
) -> ValidationCheckResult:
    warning_count, error_count = _diagnostic_counts(log_path)
    return ValidationCheckResult(
        component=component,
        label=VALIDATION_LABELS[component],
        status=status,
        version=installation.version,
        log_path=log_path,
        output_paths=output_paths or {},
        warning_count=warning_count,
        error_count=error_count,
        record_counts=record_counts or {},
        message=message,
    )


def _run_parser_with_result(
    *,
    installation: ToolInstallation,
    artifacts: ValidationArtifacts,
    options: ValidationOptions,
) -> None:
    review_message: str | None = None
    try:
        try:
            run_parser(
                installation,
                ann_path=artifacts.ann_path,
                fasta_path=artifacts.fasta_path,
                heap=options.heap,
                java_cmd=options.java_cmd,
                log_path=artifacts.parser_log,
            )
        except CommandExecutionError as exc:
            if not (exc.returncode == 2 and options.review_trans_splicing_overlaps
                    and _review_trans_splicing_warnings(artifacts.ann_path, artifacts.parser_log)):
                raise
            review_message = (
                "JP0082 warnings retained: all affected CDS declare trans_splicing and their "
                "genomic intervals do not overlap. Curator/biological review is still required."
            )
    except Exception as exc:
        _write_check_result(
            artifacts.parser_result,
            _result_for_component(
                component="parser",
                installation=installation,
                status="failed",
                log_path=artifacts.parser_log,
                message=str(exc) or type(exc).__name__,
            ),
        )
        raise
    _write_check_result(
        artifacts.parser_result,
        _result_for_component(
            component="parser",
            installation=installation,
            status="passed",
            log_path=artifacts.parser_log,
            message=review_message,
        ),
    )


def _run_transchecker_with_result(
    *,
    installation: ToolInstallation,
    artifacts: ValidationArtifacts,
    options: ValidationOptions,
) -> None:
    outputs = {
        "aa_fasta": artifacts.aa_fasta,
        "nuc_fasta": artifacts.nuc_fasta,
    }
    record_counts: dict[str, int] = {}
    try:
        run_transchecker(
            installation,
            ann_path=artifacts.ann_path,
            fasta_path=artifacts.fasta_path,
            aa_out=artifacts.aa_fasta,
            nuc_out=artifacts.nuc_fasta,
            heap=options.heap,
            java_cmd=options.java_cmd,
            log_path=artifacts.transchecker_log,
        )
        catalog = _mss_cds_catalog(artifacts.ann_path)
        expected_records = len(catalog)
        exceptions = [row for row in catalog if row[2].get("exception") and row[2].get("translation")]
        computed_records = expected_records - len(exceptions)
        aa_records = count_fasta_records(artifacts.aa_fasta)
        nuc_records = count_fasta_records(artifacts.nuc_fasta)
        record_counts = {
            "annotation_cds": expected_records,
            "aa_fasta": aa_records,
            "nuc_fasta": nuc_records,
        }
        if exceptions:
            record_counts.update(exception_cds=len(exceptions), expected_translated_cds=computed_records)
        if aa_records != computed_records or nuc_records != computed_records:
            raise MSSPackError(
                "transChecker output record counts do not match the final annotation: "
                f"annotation CDS={expected_records}, AA={aa_records}, "
                f"nucleotide={nuc_records}"
            )
        if exceptions:
            # transChecker deliberately omits supplied translations with /exception.
            # Require exact coverage of every remaining entry/location, not just a lower count.
            expected_locations = Counter(
                (entry, re.sub(r"\s+", "", location)) for entry, location, qualifiers in catalog
                if not (qualifiers.get("exception") and qualifiers.get("translation"))
            )
            if (_translated_locations(artifacts.aa_fasta) != expected_locations
                    or _translated_locations(artifacts.nuc_fasta) != expected_locations):
                raise MSSPackError("transChecker outputs do not cover the non-exception CDS locations exactly")
    except Exception as exc:
        _write_check_result(
            artifacts.transchecker_result,
            _result_for_component(
                component="transchecker",
                installation=installation,
                status="failed",
                log_path=artifacts.transchecker_log,
                output_paths={key: path for key, path in outputs.items() if path.is_file()},
                record_counts=record_counts,
                message=str(exc) or type(exc).__name__,
            ),
        )
        raise
    _write_check_result(
        artifacts.transchecker_result,
        _result_for_component(
            component="transchecker",
            installation=installation,
            status="passed",
            log_path=artifacts.transchecker_log,
            output_paths=outputs,
            record_counts=record_counts,
        ),
    )


def _not_run_result(component: str, *, message: str) -> ValidationCheckResult:
    return ValidationCheckResult(
        component=component,
        label=VALIDATION_LABELS[component],
        status="not_run",
        version=None,
        log_path=None,
        output_paths={},
        message=message,
    )


def _summary_status(checks: tuple[ValidationCheckResult, ...]) -> ValidationStatus:
    if any(check.status == "failed" for check in checks):
        return "failed"
    if any(check.status == "passed" for check in checks):
        return "passed"
    return "not_run"


def _write_validation_summary(
    artifacts: ValidationArtifacts, checks: tuple[ValidationCheckResult, ...],
    *, protected: tuple[Path | None, ...] = (),
) -> ValidationSummary:
    # The summary is written even when tools are disabled or discovery failed.
    check_review_output(artifacts.validation_summary, artifacts.ann_path, artifacts.fasta_path, *protected)
    summary = ValidationSummary(
        path=artifacts.validation_summary,
        status=_summary_status(checks),
        checks=checks,
    )
    write_text(
        artifacts.validation_summary,
        json.dumps(summary.to_dict(), indent=2, sort_keys=True) + "\n",
    )
    return summary


def write_validation_not_run_summary(
    *,
    artifacts: ValidationArtifacts,
    reason: str = "validation disabled",
    protected: tuple[Path | None, ...] = (),
) -> ValidationSummary:
    checks = tuple(
        _not_run_result(component, message=reason) for component in VALIDATION_COMPONENTS
    )
    return _write_validation_summary(artifacts, checks, protected=protected)


@dataclass
class _ValidationJob:
    component: str
    result_path: Path
    use_result: bool = False
    failure: BaseException | None = None

    def run(self, cached_action: Callable[[], object]) -> None:
        # The tool writes its result before the cache verifies inputs and commits.
        self.use_result = True
        try:
            cached_action()
        except BaseException as exc:
            self.failure = exc
            raise

    def result(self) -> ValidationCheckResult:
        check = None
        if self.use_result:
            try:
                check = _read_check_result(self.result_path, self.component)
            except MSSPackError as exc:
                if self.failure is None:
                    self.failure = exc

        if self.failure is None:
            if check is None:
                return _not_run_result(
                    self.component, message="not executed after an earlier validation failure",
                )
            if check.status == "passed":
                return check
            self.failure = MSSPackError(
                f"Unexpected DDBJ validation status {check.status} in {self.result_path}"
            )
        if check is not None and check.status == "failed":
            return check
        message = str(self.failure) or type(self.failure).__name__
        if check is None:
            return ValidationCheckResult(
                component=self.component, label=VALIDATION_LABELS[self.component],
                status="failed", version=None, log_path=None, output_paths={},
                error_count=1, message=message,
            )
        if check.message:
            message = f"{message} ({check.message})"
        return replace(check, status="failed", message=message, error_count=max(1, check.error_count))


def _build_validation_jobs(
    *,
    options: ValidationOptions,
    artifacts: ValidationArtifacts,
    requested: dict[str, _ValidationJob],
    check: Callable[[str | None], None],
) -> list[NamedJob]:
    if not requested:
        return []

    tools = require_installed(list(requested), cache_dir=options.cache_dir)
    check(None)

    def run_checked(component: str) -> None:
        # The worker can start after discovery, scheduling and a second cache lookup.
        check(component)
        runner = _run_parser_with_result if component == "parser" else _run_transchecker_with_result
        runner(installation=tools[component], artifacts=artifacts, options=options)

    jobs: list[NamedJob] = []
    for component, job in requested.items():
        try:
            parser = component == "parser"
            cache_key: dict[str, object] = {
                "component": component,
                "heap": options.heap,
                "java": command_fingerprint(options.java_cmd),
            }
            if parser:
                cache_key["review_trans_splicing_overlaps"] = options.review_trans_splicing_overlaps
            job_count = len(jobs)
            append_job_if_needed(
                jobs,
                name=component,
                outputs=artifacts.parser_outputs if parser else artifacts.transchecker_outputs,
                dependencies=path_list(
                    artifacts.ann_path,
                    artifacts.fasta_path,
                    tools[component].root,
                    module_origin("msspack.validation"),
                    module_origin("msspack.ddbj_tools"),
                ),
                cache_key=cache_key,
                action=partial(run_checked, component),
            )
            if len(jobs) == job_count:
                job.use_result = True
            else:
                job.result_path.unlink(missing_ok=True)
        except BaseException as exc:
            job.failure = exc
            raise
    return [(name, partial(requested[name].run, action)) for name, action in jobs]


def run_validation(
    *,
    options: ValidationOptions,
    artifacts: ValidationArtifacts,
    candidate: ReviewContext | None = None,
) -> dict[str, Path]:
    protected = candidate.validation_inputs if candidate else ()

    def check(component: str | None = None) -> None:
        if candidate:
            candidate.check()
            # Another job may still hold a temporary hard link to its translated FASTA.
            check_validation_outputs(artifacts, *protected, options=options, component=component)

    check()
    ensure_dir(artifacts.logs_dir)
    ensure_dir(artifacts.output_dir)
    requested = {}
    if options.run_parser:
        requested["parser"] = _ValidationJob("parser", artifacts.parser_result)
    if options.run_transchecker:
        requested["transchecker"] = _ValidationJob("transchecker", artifacts.transchecker_result)

    jobs: list[NamedJob] = []
    failure = None
    try:
        jobs = _build_validation_jobs(options=options, artifacts=artifacts, requested=requested, check=check)
        run_named_jobs(jobs, parallel=options.parallel)
        check()
    except BaseException as exc:
        failure = exc
        if requested and not any(job.failure is not None for job in requested.values()):
            # A tool lookup or scheduler interruption can precede any job error.
            candidates = [requested[name] for name, _ in jobs] or list(requested.values())
            interrupted = next((job for job in candidates if not job.use_result), candidates[-1])
            interrupted.failure = exc
        raise
    finally:
        checks = tuple(
            requested[name].result() if name in requested
            else _not_run_result(name, message="disabled by configuration")
            for name in VALIDATION_COMPONENTS
        )
        try:
            _write_validation_summary(artifacts, checks, protected=protected)
        except (OSError, MSSPackError) as exc:
            if failure is None:
                raise
            failure.add_note(f"Could not write {artifacts.validation_summary}: {exc}")

    for job in requested.values():
        if job.failure is not None:
            raise job.failure
    return artifacts.result_paths(
        include_parser=options.run_parser,
        include_transchecker=options.run_transchecker,
    )


def _validation_input(value: str | Path) -> Path:
    path = expand_user_path(value)
    if not path.is_file():
        raise MSSPackError(f"Expected a regular validation input file: {path}")
    return resolve_path(path)


def check_validation_outputs(
    artifacts: ValidationArtifacts, *protected: Path | None, options: ValidationOptions | None = None,
    component: str | None = None, redirected_input: os.stat_result | None = None,
) -> None:
    """Check both jobs before scheduling, then only the starting worker's own files."""
    inputs = path_list(artifacts.ann_path, artifacts.fasta_path, protected)

    def check(path: Path, *, directory: bool = False) -> None:
        if directory and options is not None:
            check_review_path(path)
        try:
            info = path.lstat()
        except FileNotFoundError:
            return
        if directory:
            if not stat.S_ISDIR(info.st_mode) or (options is None and path.resolve() != path):
                raise MSSPackError(f"Expected a validation directory without redirection: {path}")
        elif not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
            raise MSSPackError(f"Expected a regular validation output without links: {path}")
        elif ((redirected_input is not None and os.path.samestat(info, redirected_input))
              or any(source.exists() and path.samefile(source) for source in inputs)):
            raise MSSPackError(f"Refusing to overwrite a validation input: {path}")

    if options is None:
        check(artifacts.ann_path.parent / OUTPUT_LOCK_NAME)
    # Check parents before resolving job outputs for their cache identities.
    check(artifacts.logs_dir, directory=True)
    check(artifacts.output_dir, directory=True)
    check(artifacts.validation_summary)
    for name, enabled, outputs in (
        ("parser", options is None or options.run_parser, artifacts.parser_outputs),
        ("transchecker", options is None or options.run_transchecker, artifacts.transchecker_outputs),
    ):
        if not enabled or (component and name != component):
            continue
        for output in outputs:
            check(output)
        state = _cache_state_path(outputs)
        check(state.parent, directory=True)
        check(state)


def validate_existing(
    *,
    config_file: str | Path | None,
    ann_path: str | Path,
    fasta_path: str | Path,
    review_exceptions: Mapping[str, str] | None = None,
) -> dict[str, Path]:
    artifacts = ValidationArtifacts.for_existing_submission(
        ann_path=_validation_input(ann_path),
        fasta_path=_validation_input(fasta_path),
    )
    config_path = _validation_input(config_file) if config_file is not None else None
    # Reject unsafe destinations and invalid configs before creating the lock file.
    check_validation_outputs(artifacts, config_path)
    config = None
    protected = [config_path]
    if config_path:
        config, raw = _load_config(config_path)
        if review_exceptions is None:
            review_exceptions = config.project.approvals
        protected.extend(configured_inputs(config))
        check_validation_outputs(artifacts, *protected)
    with output_directory_lock(artifacts.ann_path.parent):
        # Another writer may have changed the tree since preflight.
        check_validation_outputs(artifacts, *protected)
        report = review_directory(artifacts.output_dir) / SUBMISSION_REVIEW_NAME
        candidate = ReviewContext(
            artifacts.ann_path, artifacts.fasta_path, review_exceptions, protected=protected,
        )
        if config_file is not None:
            candidate.watch(expand_user_path(config_file).absolute(), expected=hashlib.sha256(raw).hexdigest())
        write_candidate_review(artifacts.ann_path, report, fasta_path=artifacts.fasta_path, candidate=candidate)
        report_submission_review(report, require_submission_review(report, candidate))
        results = run_validation(
            options=ValidationOptions.for_explicit_validate(config),
            artifacts=artifacts,
            candidate=candidate,
        )
        candidate.check()
        return results
