from __future__ import annotations

import gzip
import importlib.util
import os
import platform
import shlex
import zlib
from dataclasses import dataclass
from pathlib import Path

from .config import MSSPackConfig
from .databases import cdd_data_directory_ready, check_database_manifest, require_cdd_prefix
from .ddbj_tools import list_installed
from .fasta import iter_fasta
from .gff import GFFRecord, repair_attributes
from .manifest_io import read_build_manifest
from .utils import (
    MSSPackError,
    default_cache_dir,
    expand_path,
    is_broad_directory,
    resolve_user_path,
    which,
)


@dataclass
class Check:
    name: str
    ok: bool
    detail: str
    required: bool = True


def _importable(module_name: str) -> bool:
    return importlib.util.find_spec(module_name) is not None


def _directory_target_check(path: Path) -> tuple[bool, str]:
    resolved = resolve_user_path(path)
    if is_broad_directory(resolved):
        return False, f"unsafe broad directory target: {resolved}"
    if resolved.exists():
        if not resolved.is_dir():
            return False, f"exists but is not a directory: {resolved}"
        if not os.access(resolved, os.W_OK | os.X_OK):
            return False, f"directory is not writable/searchable: {resolved}"
        return True, str(resolved)

    existing_parent = resolved.parent
    while not existing_parent.exists() and existing_parent != existing_parent.parent:
        existing_parent = existing_parent.parent
    if not existing_parent.is_dir():
        return False, f"{resolved}: parent is not a directory: {existing_parent}"
    if not os.access(existing_parent, os.W_OK | os.X_OK):
        return False, f"{resolved}: parent is not writable/searchable: {existing_parent}"
    return True, f"{resolved} (will be created below writable {existing_parent})"


def _input_checks(config: MSSPackConfig) -> list[Check]:
    checks: list[Check] = []
    fasta_path = config.fasta_path
    gff_path = config.gff_path
    checks.append(Check("input FASTA", fasta_path.is_file(), str(fasta_path)))
    checks.append(Check("input GFF", gff_path.is_file(), str(gff_path)))
    if not (fasta_path.is_file() and gff_path.is_file()):
        return checks
    source_path = fasta_path
    try:
        fasta_ids: set[str] = set()
        duplicates: set[str] = set()
        empty_records: set[str] = set()
        for fasta_record in iter_fasta(fasta_path):
            if fasta_record.id in fasta_ids:
                duplicates.add(fasta_record.id)
            fasta_ids.add(fasta_record.id)
            if not fasta_record.sequence:
                empty_records.add(fasta_record.id)
        checks.append(
            Check(
                "FASTA records",
                bool(fasta_ids),
                f"{len(fasta_ids)} unique record(s)" if fasta_ids else "no sequence records",
            )
        )
        checks.append(
            Check(
                "unique FASTA IDs",
                not duplicates,
                "unique" if not duplicates else ", ".join(sorted(duplicates)[:10]),
            )
        )
        checks.append(
            Check(
                "non-empty FASTA records",
                not empty_records,
                "all records contain sequence data"
                if not empty_records
                else ", ".join(sorted(empty_records)[:10]),
            )
        )
        source_path = gff_path
        gff_seqids: set[str] = set()
        if gff_path.suffix == ".gz":
            gff_handle = gzip.open(gff_path, "rt", encoding="utf-8")
        else:
            gff_handle = gff_path.open("r", encoding="utf-8")
        with gff_handle as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.rstrip("\n")
                if line == "##FASTA":
                    break
                if not line or line.startswith("#"):
                    continue
                fields = line.split("\t")
                if len(fields) != 9:
                    raise ValueError(f"line {line_number} has {len(fields)} columns")
                try:
                    fields[8], _, _ = repair_attributes(fields[8])
                    gff_record = GFFRecord.from_line("\t".join(fields))
                except ValueError as exc:
                    raise ValueError(f"line {line_number}: {exc}") from exc
                if gff_record.start < 1 or gff_record.end < gff_record.start:
                    raise ValueError(
                        f"line {line_number} has invalid coordinates "
                        f"{gff_record.start}..{gff_record.end}"
                    )
                gff_seqids.add(gff_record.seqid)
        missing = sorted(gff_seqids - fasta_ids)
        checks.append(
            Check(
                "GFF/FASTA seqids",
                not missing,
                "all GFF seqids are present"
                if not missing
                else "missing from FASTA: " + ", ".join(missing[:10]),
            )
        )
    except (OSError, EOFError, zlib.error, ValueError, MSSPackError) as exc:
        checks.append(Check("input format", False, f"{source_path}: {exc}"))
    return checks


def run_doctor(
    config: MSSPackConfig | None = None,
    *,
    check_manifests: bool = True,
) -> list[Check]:
    checks: list[Check] = []

    java_cmd = config.tools.java if config else "java"
    busco_cmd = config.busco.command if config else "busco"
    busco_required = config is not None and (config.busco.run_cds or config.busco.run_genome)
    validation_required = config is None or (
        config.pipeline.validate_with_parser or config.pipeline.validate_with_transchecker
    )

    supported_platform = platform.system() != "Windows"
    checks.append(
        Check(
            "DDBJ validation platform",
            supported_platform,
            "Linux/macOS"
            if supported_platform
            else "native Windows is unsupported; use WSL or DDBJ Windows tools separately",
            required=validation_required,
        )
    )

    checks.append(
        Check("java", which(java_cmd) is not None, java_cmd, required=validation_required)
    )
    checks.append(
        Check("bash", which("bash") is not None, "bash", required=validation_required)
    )
    checks.append(
        Check("BUSCO", which(busco_cmd) is not None, busco_cmd, required=busco_required)
    )
    annotation = config.functional_annotation if config is not None else None
    annotation_enabled = bool(annotation and annotation.enabled)
    diamond_required = bool(
        annotation_enabled
        and annotation
        and (
            annotation.swissprot_enabled
            or annotation.uniref90_enabled
            or annotation.reference_proteins.strip()
            or annotation.consistency.enabled
        )
    )
    diamond_cmd = annotation.diamond_command if annotation else "diamond"
    checks.append(
        Check(
            "DIAMOND (functional annotation)",
            which(diamond_cmd) is not None,
            diamond_cmd,
            required=diamond_required,
        )
    )
    pfam_required = bool(annotation_enabled and annotation and annotation.pfam_enabled)
    hmmscan_cmd = annotation.hmmscan_command if annotation else "hmmscan"
    hmmpress_cmd = annotation.hmmpress_command if annotation else "hmmpress"
    checks.extend(
        [
            Check(
                "HMMER hmmscan (Pfam fallback)",
                which(hmmscan_cmd) is not None,
                hmmscan_cmd,
                required=pfam_required,
            ),
            Check(
                "HMMER hmmpress (Pfam fallback)",
                which(hmmpress_cmd) is not None,
                hmmpress_cmd,
                required=pfam_required,
            ),
        ]
    )
    cdd_required = bool(annotation_enabled and annotation and annotation.cdd_enabled)
    rpsblast_cmd = annotation.rpsblast_command if annotation else "rpsblast"
    rpsbproc_cmd = annotation.rpsbproc_command if annotation else "rpsbproc"
    checks.extend(
        [
            Check(
                "NCBI RPS-BLAST (CDD fallback)",
                which(rpsblast_cmd) is not None,
                rpsblast_cmd,
                required=cdd_required,
            ),
            Check(
                "NCBI rpsbproc (CDD fallback)",
                which(rpsbproc_cmd) is not None,
                rpsbproc_cmd,
                required=cdd_required,
            ),
        ]
    )
    converter_modules = {
        "Bio": "biopython",
    }
    missing = [
        label for module_name, label in converter_modules.items() if not _importable(module_name)
    ]
    checks.append(
        Check(
            "msspack converter deps",
            not missing,
            ", ".join(missing) if missing else "bundled converter and GFF sorter ready",
        )
    )

    cache = config.cache_dir if config else None
    installed = list_installed(cache)
    cache = cache or default_cache_dir()
    for component, required in (
        ("parser", config is None or config.pipeline.validate_with_parser),
        ("transchecker", config is None or config.pipeline.validate_with_transchecker),
        ("ume", False),
    ):
        item = installed.get(component)
        detail = str(item.root) if item else "not installed"
        if item is None and os.path.lexists(cache / "ddbj-tools" / component):
            detail = (
                "No verified installation. Check cache permissions or run "
                f"msspack tools install --reinstall {component} --cache-dir {shlex.quote(str(cache))}"
            )
        name = "DDBJ ume (optional)" if component == "ume" else f"DDBJ {component}"
        checks.append(Check(name, item is not None, detail, required=required))

    if config is not None:
        output_dir = config.output_dir
        output_ok, output_detail = _directory_target_check(output_dir)
        checks.append(Check("project output directory", output_ok, output_detail))
        if check_manifests and output_ok:
            try:
                read_build_manifest(output_dir / "build-manifest.json")
            except MSSPackError as exc:
                checks.append(Check("build manifest", False, str(exc)))

        database_dir = config.database_dir
        try:
            database_dir.relative_to(config.base_dir)
        except ValueError:
            database_mode = "shared"
        else:
            database_mode = "project"
        database_ok, database_detail = _directory_target_check(database_dir)
        checks.append(
            Check(
                "database root",
                database_ok,
                f"{database_detail} ({database_mode})",
            )
        )
        if check_manifests and database_ok:
            try:
                check_database_manifest(database_dir / "manifest.json")
            except MSSPackError as exc:
                checks.append(Check("database manifest", False, str(exc)))

        busco_database_ok, busco_database_detail = _directory_target_check(
            config.busco_database_dir
        )
        checks.append(
            Check(
                "BUSCO database root",
                busco_database_ok,
                busco_database_detail,
                required=busco_required,
            )
        )
        checks.extend(_input_checks(config))
        annotation = config.functional_annotation
        if annotation.enabled:
            local_databases = (
                ("Swiss-Prot FASTA", annotation.swissprot_fasta, annotation.swissprot_enabled),
                ("UniRef90 FASTA", annotation.uniref90_fasta, annotation.uniref90_enabled),
                ("reference protein FASTA", annotation.reference_proteins, True),
                ("Pfam HMM", annotation.pfam_hmm, annotation.pfam_enabled),
            )
            for label, configured_path, enabled in local_databases:
                if not enabled or not configured_path.strip():
                    continue
                resolved = expand_path(configured_path, config.base_dir)
                checks.append(
                    Check(
                        f"functional annotation {label}",
                        resolved.is_file(),
                        str(resolved),
                    )
                )
            if annotation.cdd_enabled and annotation.cdd_database.strip():
                resolved = expand_path(annotation.cdd_database, config.base_dir)
                try:
                    prefix = require_cdd_prefix(resolved)
                except MSSPackError as exc:
                    checks.append(Check("functional annotation CDD database", False, str(exc)))
                else:
                    checks.append(Check("functional annotation CDD database", True, str(prefix)))
            if annotation.cdd_enabled and annotation.cdd_data_dir.strip():
                resolved = expand_path(annotation.cdd_data_dir, config.base_dir)
                checks.append(
                    Check(
                        "functional annotation CDD data directory",
                        cdd_data_directory_ready(resolved),
                        str(resolved),
                    )
                )

    return checks


def doctor_succeeded(checks: list[Check]) -> bool:
    return all(check.ok or not check.required for check in checks)


def render_doctor_report(
    config: MSSPackConfig | None = None,
    *,
    checks: list[Check] | None = None,
) -> str:
    checks = checks if checks is not None else run_doctor(config)
    lines = []
    for check in checks:
        status = "OK" if check.ok else ("MISSING" if check.required else "OPTIONAL")
        lines.append(f"[{status}] {check.name}: {check.detail}")
    return "\n".join(lines)
