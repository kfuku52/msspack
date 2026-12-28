from __future__ import annotations

import json
import re
import shlex
from dataclasses import asdict, dataclass
from pathlib import Path

from .config import MSSPackConfig
from .manifest_io import read_json_object
from .utils import MSSPackError, expand_path, write_text

CDD_DATA_FILES = (
    "cddid.tbl.gz", "cdtrack.txt", "family_superfamily_links", "cddannot.dat.gz",
    "cddannot_generic.dat.gz", "bitscore_specific.txt",
)


@dataclass(frozen=True)
class DatabaseResourceStatus:
    name: str
    path: Path
    enabled: bool
    ready: bool
    detail: str = ""


@dataclass(frozen=True)
class DatabaseStatus:
    root: Path
    mode: str
    resources: tuple[DatabaseResourceStatus, ...]


def database_manifest_data(status: DatabaseStatus) -> dict[str, object]:
    return {
        "schema_version": 1, "root": str(status.root), "mode": status.mode,
        "resources": [{**asdict(item), "path": str(item.path)} for item in status.resources],
    }


def _has_files(path: Path) -> bool:
    return path.is_dir() and any(item.is_file() for item in path.rglob("*"))


def _diamond_database_ready(root: Path, name: str) -> bool:
    database_root = root / "diamond" / name
    return (database_root / f"{name}.dmnd").is_file() or any(
        path.is_file()
        for path in database_root.glob(f"*/{name}.dmnd")
    )


def _pfam_database_ready(root: Path) -> bool:
    candidates = [
        root / "pfam" / "Pfam-A.hmm",
        *(root / "pfam" / "objects").glob("*.hmm"),
        *(root / "pfam" / "indexes").glob("*/*/Pfam-A.hmm"),
    ]
    return any(
        path.is_file()
        and all(
            Path(str(path) + suffix).is_file()
            for suffix in (".h3f", ".h3i", ".h3m", ".h3p")
        )
        for path in candidates
    )


def cdd_volumes(prefix: Path) -> list[Path]:
    alias = Path(str(prefix) + ".pal")
    if not alias.is_file():
        return [prefix]
    try:
        for line in alias.read_text(encoding="utf-8").splitlines():
            fields = line.split(maxsplit=1)
            if fields and fields[0] == "DBLIST":
                names = shlex.split(fields[1], comments=True) if len(fields) == 2 else []
                if names:
                    return [alias.parent / name for name in names]
                break
    except (OSError, ValueError) as exc:
        raise MSSPackError(f"Cannot read CDD volumes from {alias}: {exc}") from exc
    raise MSSPackError(f"Missing or empty DBLIST in {alias}")


def cdd_index_files(prefix: Path) -> list[Path]:
    members = {prefix, *cdd_volumes(prefix)}
    return sorted(path for directory in {member.parent for member in members}
                  for path in directory.iterdir() if path.suffix and path.with_suffix("") in members
                  and path.is_file())


def require_cdd_prefix(path: Path) -> Path:
    candidates = (
        dict.fromkeys(p.with_suffix("") for name in ("Cdd.pal", "Cdd.aux")
                      for p in sorted(path.rglob(name)))
        if path.is_dir() else [path]
    )
    errors = []
    for prefix in candidates:
        try:
            volumes = cdd_volumes(prefix)
        except MSSPackError as exc:
            errors.append(str(exc))
            continue
        missing = [str(volume) + suffix for volume in volumes
                   for suffix in (".aux", ".freq", ".loo", ".rps")
                   if not Path(str(volume) + suffix).is_file()]
        if not missing:
            return prefix
        errors.append("missing " + ", ".join(missing))
    detail = "; ".join(errors) if errors else "no index files"
    raise MSSPackError(f"No complete CDD database prefix found: {path} ({detail})")


def cdd_data_file(directory: Path, name: str) -> Path:
    uncompressed = directory / name.removesuffix(".gz")
    return uncompressed if uncompressed.is_file() else directory / name


def cdd_data_directory_ready(directory: Path) -> bool:
    return all(cdd_data_file(directory, name).is_file() for name in CDD_DATA_FILES)


def _cdd_data_ready(config: MSSPackConfig, root: Path) -> bool:
    annotation = config.functional_annotation
    if annotation.cdd_data_dir.strip():
        return cdd_data_directory_ready(
            expand_path(annotation.cdd_data_dir, config.base_dir)
        )
    cdd_root = root / "cdd"
    if cdd_data_directory_ready(cdd_root / "data"):
        return True
    versions_root = cdd_root / "data-versions"
    return versions_root.is_dir() and any(
        cdd_data_directory_ready(candidate)
        and (candidate / "provenance.json").is_file()
        for candidate in versions_root.iterdir()
        if candidate.is_dir()
    )


def _busco_lineage_ready(path: Path, *, explicit_lineage: bool) -> bool:
    if explicit_lineage:
        return (path / "dataset.cfg").is_file()
    return path.is_dir() and any(
        candidate.is_file() for candidate in path.glob("*/dataset.cfg")
    )


def collect_database_status(config: MSSPackConfig) -> DatabaseStatus:
    root = config.database_dir
    annotation = config.functional_annotation
    resources: list[DatabaseResourceStatus] = [
        DatabaseResourceStatus(
            "Swiss-Prot",
            root / "diamond" / "swissprot",
            annotation.enabled and annotation.swissprot_enabled,
            _diamond_database_ready(root, "swissprot"),
        )
    ]
    if annotation.reference_proteins.strip():
        safe_reference_name = re.sub(
            r"[^A-Za-z0-9_.-]+",
            "_",
            annotation.reference_name,
        ).strip("._") or "database"
        reference_path = (
            root
            / "diamond"
            / safe_reference_name
        )
        resources.append(
            DatabaseResourceStatus(
                annotation.reference_name,
                reference_path,
                annotation.enabled,
                _diamond_database_ready(root, safe_reference_name),
            )
        )
    cdd_path = (expand_path(annotation.cdd_database, config.base_dir)
                if annotation.cdd_database.strip() else root / "cdd")
    cdd_detail = ""
    try:
        require_cdd_prefix(cdd_path)
    except MSSPackError as exc:
        cdd_ready = False
        cdd_detail = str(exc)
    else:
        cdd_ready = _cdd_data_ready(config, root)
    resources.extend(
        [
            DatabaseResourceStatus(
                "UniRef90",
                root / "diamond" / "uniref90",
                annotation.enabled and annotation.uniref90_enabled,
                _diamond_database_ready(root, "uniref90"),
            ),
            DatabaseResourceStatus(
                "Pfam",
                root / "pfam",
                annotation.enabled and annotation.pfam_enabled,
                _pfam_database_ready(root),
            ),
            DatabaseResourceStatus(
                "CDD",
                cdd_path,
                annotation.enabled and annotation.cdd_enabled,
                cdd_ready,
                cdd_detail,
            ),
            DatabaseResourceStatus(
                "taxonomy",
                root / "taxonomy",
                annotation.enabled and annotation.taxonomy.enabled,
                _has_files(root / "taxonomy"),
            ),
        ]
    )
    busco_lineage_path = (
        config.busco_database_dir / "lineages" / config.busco.lineage_dataset
        if config.busco.lineage_dataset
        else config.busco_database_dir / "lineages"
    )
    resources.append(
        DatabaseResourceStatus(
            (
                f"BUSCO {config.busco.lineage_dataset}"
                if config.busco.lineage_dataset
                else "BUSCO lineages"
            ),
            busco_lineage_path,
            config.busco.run_cds or config.busco.run_genome,
            _busco_lineage_ready(
                busco_lineage_path,
                explicit_lineage=bool(config.busco.lineage_dataset),
            ),
        )
    )
    try:
        root.relative_to(config.base_dir)
    except ValueError:
        mode = "shared"
    else:
        mode = "project"
    return DatabaseStatus(root=root, mode=mode, resources=tuple(resources))


def render_database_status(status: DatabaseStatus) -> str:
    lines = [
        f"Database root: {status.root}",
        f"Database mode: {status.mode}",
    ]
    for resource in status.resources:
        if resource.enabled:
            state = "ready" if resource.ready else "missing"
        else:
            state = "disabled (cached)" if resource.ready else "disabled"
        detail = f" ({resource.detail})" if resource.enabled and resource.detail else ""
        lines.append(f"{resource.name}: {state}\t{resource.path}{detail}")
    return "\n".join(lines)


def _is_database_snapshot(payload: dict[str, object]) -> bool:
    # A database may have moved. Recognize the format, not the recorded paths.
    version = payload.get("schema_version")
    root = payload.get("root")
    resources = payload.get("resources")
    return (
        payload.keys() == {"schema_version", "root", "mode", "resources"}
        and type(version) is int and version == 1
        and isinstance(root, str) and bool(root.strip())
        and payload.get("mode") in ("project", "shared")
        and isinstance(resources, list)
        and all(
            isinstance(item, dict)
            and item.keys() <= {"name", "path", "enabled", "ready", "detail"}
            and isinstance(item.get("name"), str)
            and isinstance(item.get("path"), str)
            and isinstance(item.get("enabled"), bool)
            and isinstance(item.get("ready"), bool)
            and isinstance(item.get("detail", ""), str)
            for item in resources
        )
    )


def check_database_manifest(path: Path) -> bool:
    """Return whether a refreshable snapshot or legacy {} marker exists."""
    recovery = "Choose a different --db-dir or restore a valid msspack snapshot."
    try:
        payload = read_json_object(path, description="database manifest", single_link=True)
    except MSSPackError as exc:
        raise MSSPackError(f"{exc}. {recovery}") from exc
    if payload and not _is_database_snapshot(payload):
        raise MSSPackError(
            f"Unrecognized database manifest {path}: expected an msspack schema 1 "
            f"snapshot or {{}}. {recovery}"
        )
    return payload is not None


def write_database_manifest(config: MSSPackConfig, *, status: DatabaseStatus | None = None) -> Path:
    """Create or refresh a database snapshot in a project or shared root."""
    if status is None:
        status = collect_database_status(config)
    manifest_path = status.root / "manifest.json"
    text = json.dumps(database_manifest_data(status), indent=2, sort_keys=True, allow_nan=False)
    check_database_manifest(manifest_path)
    return write_text(manifest_path, text + "\n")
