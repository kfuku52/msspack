from __future__ import annotations

import tempfile
import time
from collections.abc import Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path

from .busco import BuscoArtifacts, run_busco_comparison
from .config import MSSPackConfig, writing_config
from .config_models import database_directory_override as database_directory_override
from .databases import (
    DatabaseStatus,
    check_database_manifest,
    collect_database_status,
    database_manifest_data,
    write_database_manifest,
)
from .doctor import doctor_succeeded, render_doctor_report, run_doctor
from .execution import STAGE_CACHE_DIR, SYSTEM_ALIASES, check_force_path, recompute_stages
from .manifest_io import read_build_manifest, write_build_manifest
from .output_state import output_directory_lock, publication_state
from .pipeline import PipelineOutputs, run_pipeline
from .pipeline_plots import PipelinePlotArtifacts, run_pipeline_plots
from .report import ReportArtifacts, _write_html_report
from .submission_exceptions import ApprovalSnapshot
from .utils import (
    MSSPackError,
    expand_user_path,
    resolve_path,
    resolve_user_path,
)


@dataclass(frozen=True)
class RunArtifacts:
    pipeline: PipelineOutputs
    busco: BuscoArtifacts | None
    plots: PipelinePlotArtifacts
    report: ReportArtifacts | None
    database_status: DatabaseStatus
    duration_seconds: float


def _check_force_compute_root(
    output_root: Path,
    *,
    protected_paths: tuple[Path, ...],
    protected_trees: tuple[Path, ...] = (),
) -> None:
    output_root = expand_user_path(output_root)
    check_force_path(output_root)
    resolved_root = resolve_path(output_root)
    filesystem_root = Path(resolved_root.anchor)
    unsafe_roots = {
        filesystem_root,
        Path.home().resolve(),
        Path(tempfile.gettempdir()).resolve(),
        *SYSTEM_ALIASES.values(),
    }
    if resolved_root in unsafe_roots or resolved_root.parent == filesystem_root:
        raise MSSPackError(
            f"Refusing to clear compute caches from an unsafe output root: "
            f"{resolved_root}"
        )
    for tree in protected_trees:
        if resolved_root.is_relative_to(resolve_user_path(tree)):
            raise MSSPackError(f"Refusing to clear compute caches inside a protected directory: {tree}")
    for protected_path in (*protected_paths, *protected_trees):
        resolved_protected = resolve_user_path(protected_path)
        if resolved_root == resolved_protected or resolved_root in resolved_protected.parents:
            raise MSSPackError(
                "Refusing to clear compute caches because the output root contains a "
                f"protected path: output={resolved_root}, protected={resolved_protected}"
            )


def _check_force_compute_links(config: MSSPackConfig, *, run_busco: bool, write_report: bool) -> None:
    # Fail before creating work areas, clearing BUSCO files or publishing.
    # The cache layer also checks each actual record and all declared outputs.
    root = config.output_dir
    owners = [root / "intermediate", root / "logs", root / ".msspack-work/final", root / "plots"]
    for owner in owners:
        check_force_path(owner / STAGE_CACHE_DIR)
    if run_busco:
        for mode, enabled in (("cds", config.busco.run_cds), ("genome", config.busco.run_genome)):
            if enabled:
                group = root / "busco" / mode
                check_force_path(group / "raw")
                check_force_path(group / STAGE_CACHE_DIR)
                for stage in ("input", "processed"):
                    check_force_path(group / "logs" / f"{stage}.log")
    check_force_path(root / ".msspack-generations")
    if config.organelles:
        for directory in (".msspack-work", "logs", ".msspack-generations"):
            check_force_path(root / "organelles" / directory)
    if write_report:
        check_force_path(root / "report")


def _preflight(
    config: MSSPackConfig,
    *,
    validate: bool,
    run_busco: bool,
) -> None:
    # run_all already checked both manifests before entering preflight.
    checks = run_doctor(config, check_manifests=False)
    if not validate:
        validation_names = {
            "DDBJ validation platform",
            "java",
            "bash",
            "DDBJ parser",
            "DDBJ transchecker",
        }
        for check in checks:
            if check.name in validation_names:
                check.required = False
    busco_names = {"BUSCO", "BUSCO database root"}
    for check in checks:
        if check.name in busco_names:
            check.required = run_busco
    if not doctor_succeeded(checks):
        raise MSSPackError(
            "Preflight checks failed:\n" + render_doctor_report(config, checks=checks)
        )


def _update_run_manifest(
    path: Path,
    *,
    status: str,
    started_at: datetime,
    duration_seconds: float,
    database_status: DatabaseStatus,
    busco_enabled: bool,
    validation_enabled: bool,
    report_enabled: bool,
    force_compute: bool,
    error: str = "",
) -> None:
    payload = read_build_manifest(path)
    previous_databases = payload.get("databases")
    databases = dict(previous_databases) if isinstance(previous_databases, dict) else {}
    databases.update(database_manifest_data(database_status))
    payload["databases"] = databases
    if status == "running":
        payload["publications"] = {
            name: publication_state(root, "not_run")
            for name, root in (("nuclear", path.parent), ("organelles", path.parent / "organelles"))
        }
    payload["run"] = {
        "status": status,
        "started_at": started_at.isoformat(),
        "finished_at": (
            datetime.now(UTC).isoformat() if status in {"completed", "failed"} else None
        ),
        "duration_seconds": duration_seconds,
        "database_root": str(database_status.root),
        "database_mode": database_status.mode,
        "busco_enabled": busco_enabled,
        "validation_enabled": validation_enabled,
        "report_enabled": report_enabled,
        "force_compute": force_compute,
        "error": error or None,
    }
    if status == "running" and not busco_enabled:
        busco = payload.get("busco")
        if isinstance(busco, dict):
            busco["enabled"] = False
            busco["status"] = "skipped"
    write_build_manifest(path, payload)


def run_all(
    config_file: str | Path,
    *,
    database_dir: str = "",
    force_compute: bool = False,
    run_busco: bool = True,
    validate: bool = True,
    write_report: bool = True,
    review_exceptions: Mapping[str, str] | None = None,
) -> RunArtifacts:
    exceptions = ApprovalSnapshot(review_exceptions) if review_exceptions is not None else None
    started_at = datetime.now(UTC)
    started = time.perf_counter()
    with database_directory_override(database_dir), writing_config(config_file) as writer:
        config = writer.config
        if exceptions is None:
            exceptions = ApprovalSnapshot(config.project.approvals)
        if force_compute:
            # Relative and default outputs are already resolved by config.output_dir.
            output = config.project.output_dir
            path = expand_user_path(output) if output else Path("build") / config.project.name
            check_force_path(config.base_dir / path)
            _check_force_compute_root(
                config.output_dir,
                protected_paths=(config.base_dir,),
                protected_trees=(config.database_dir, config.busco_database_dir, config.cache_dir),
            )
            check_force_path(config.output_dir / ".msspack-output.lock")
        with output_directory_lock(writer.root):
            writer.check()
            database_status = collect_database_status(config)
            manifest_path = writer.root / "build-manifest.json"
            effective_busco = run_busco and (config.busco.run_cds or config.busco.run_genome)
            effective_validation = validate and (
                config.pipeline.validate_with_parser
                or config.pipeline.validate_with_transchecker
            )
            _update_run_manifest(
                manifest_path,
                status="running",
                started_at=started_at,
                duration_seconds=0.0,
                database_status=database_status,
                busco_enabled=effective_busco,
                validation_enabled=effective_validation,
                report_enabled=write_report,
                force_compute=force_compute,
            )
            try:
                check_database_manifest(database_status.root / "manifest.json")
                _preflight(
                    config,
                    validate=effective_validation,
                    run_busco=effective_busco,
                )
                writer.check()
                if force_compute:
                    _check_force_compute_links(config, run_busco=effective_busco, write_report=write_report)

                with recompute_stages(config.output_dir if force_compute else None):
                    busco_artifacts: BuscoArtifacts | None = None
                    if effective_busco:
                        busco_artifacts = run_busco_comparison(
                            config_file,
                            force=force_compute,
                            prepare_only=True,
                        )

                    pipeline_outputs = run_pipeline(
                        config_file, validate=validate, review_exceptions=exceptions,
                    )
                    # Stage refresh also covers plots, without unlinking them up front.
                    plot_artifacts = run_pipeline_plots(config_file)
                writer.check()
                database_status = pipeline_outputs.database_status or collect_database_status(config)
                # During 0.8.x, run only refreshes existing shared snapshots.
                if database_status.mode != "shared" or check_database_manifest(
                    database_status.root / "manifest.json"
                ):
                    write_database_manifest(config, status=database_status)
                writer.check()
                report_artifacts = (
                    _write_html_report(config) if write_report else None
                )
                writer.check()
                exceptions.check()
                duration_seconds = time.perf_counter() - started
                _update_run_manifest(
                    manifest_path,
                    status="completed",
                    started_at=started_at,
                    duration_seconds=duration_seconds,
                    database_status=database_status,
                    busco_enabled=effective_busco,
                    validation_enabled=effective_validation,
                    report_enabled=write_report,
                    force_compute=force_compute,
                )
                return RunArtifacts(
                    pipeline=pipeline_outputs,
                    busco=busco_artifacts,
                    plots=plot_artifacts,
                    report=report_artifacts,
                    database_status=database_status,
                    duration_seconds=duration_seconds,
                )
            except BaseException as exc:
                try:
                    _update_run_manifest(
                        manifest_path,
                        status="failed",
                        started_at=started_at,
                        duration_seconds=time.perf_counter() - started,
                        database_status=database_status,
                        busco_enabled=effective_busco,
                        validation_enabled=effective_validation,
                        report_enabled=write_report,
                        force_compute=force_compute,
                        error=str(exc) or type(exc).__name__,
                    )
                except Exception:
                    pass
                raise
