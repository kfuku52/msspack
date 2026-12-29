from __future__ import annotations

import hashlib
import json
import os
import platform
import re
import shlex
import shutil
import stat
import sys
import tarfile
import urllib.request
import zipfile
from collections.abc import Iterable, Mapping
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from tempfile import TemporaryDirectory, mkstemp

from .manifest_io import read_cached_object, read_json_object
from .utils import (
    MSSPackError,
    default_cache_dir,
    ensure_dir,
    file_digest,
    link_or_copy,
    resolve_user_path,
    run_command,
    try_file_lock,
    write_text,
)

DDBJ_TOOL_INDEX = "https://ddbj.nig.ac.jp/public/ddbj-cib/MSS/"
DDBJ_LICENSE_URL = "https://www.ddbj.nig.ac.jp/ddbj/mss-tool-e.html"
_MAX_INSTALLATION_METADATA_DEPTH = 64
TRUSTED_ARCHIVE_SHA256 = {
    "UME_unix_V1.66.zip": "62342c07396ee8670486e5d3b7043d839de3ad4158de5a893908eafed2e1c351",
    "Parser_V6.80.tar.gz": "c3ec1cf9f90e5dcf647be42e9cd46f30b83e4a7b58c1dd30b7acafc7b94fdd64",
    "transChecker_V2.26.tar.gz": "2a4a68a44ef4f4a81ba7c72c516e2a7fec2922e2d43a18672d9abcc115657f21",
}


@dataclass(frozen=True)
class ToolInstallation:
    component: str
    version: str
    archive_name: str
    root: Path
    metadata: dict[str, object] | None = None

    @property
    def executable(self) -> Path:
        if self.component == "parser":
            return self.root / "jParser.sh"
        if self.component == "transchecker":
            return self.root / "transChecker.sh"
        if self.component == "ume":
            return self.root / "UME.sh"
        raise MSSPackError(f"Unsupported tool component: {self.component}")

    @property
    def metadata_path(self) -> Path:
        return self.root / ".msspack-install.json"


_PATTERNS = {
    "ume": re.compile(r"(UME_unix_V(?P<version>[\d.]+)\.zip)"),
    "parser": re.compile(r"(Parser_V(?P<version>[\d.]+)\.tar\.gz)"),
    "transchecker": re.compile(r"(transChecker_V(?P<version>[\d.]+)\.tar\.gz)"),
}


def normalize_component(component: str) -> str:
    component = component.lower()
    if component not in _PATTERNS:
        raise MSSPackError(f"Unsupported component: {component}")
    return component


def _version_key(version: str) -> tuple[int, ...]:
    return tuple(int(part) for part in version.split("."))


def _iso_utc_now() -> str:
    return datetime.now(UTC).isoformat()


def fetch_index_html() -> str:
    with urllib.request.urlopen(DDBJ_TOOL_INDEX, timeout=30) as response:
        payload: bytes = response.read()
        return payload.decode("utf-8")


def resolve_latest_archives(html: str) -> dict[str, tuple[str, str]]:
    resolved: dict[str, tuple[str, str]] = {}
    for component, pattern in _PATTERNS.items():
        matches = [
            (match.group("version"), match.group(1))
            for match in pattern.finditer(html)
        ]
        if not matches:
            continue
        version, filename = max(matches, key=lambda item: _version_key(item[0]))
        resolved[component] = (version, filename)
    return resolved


def cache_root(path: str | Path | None = None) -> Path:
    if path is None:
        return default_cache_dir()
    return resolve_user_path(path)


def _installation_tree_sha256(root: Path) -> str:
    digest = hashlib.sha256()
    metadata_path = root / ".msspack-install.json"
    for child in sorted(root.rglob("*"), key=lambda path: str(path.relative_to(root))):
        if child == metadata_path:
            continue
        mode = child.lstat().st_mode
        if stat.S_ISDIR(mode):
            continue
        if not stat.S_ISREG(mode):
            raise MSSPackError(f"Unsupported file in DDBJ tool installation: {child}")
        relative = str(child.relative_to(root)).encode("utf-8")
        digest.update(relative)
        digest.update(b"\0")
        digest.update(f"{stat.S_IMODE(mode):o}".encode("ascii"))
        digest.update(b"\0")
        with child.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
        digest.update(b"\0")
    return digest.hexdigest()


def _write_json(path: Path, payload: dict[str, object]) -> Path:
    write_text(path, json.dumps(payload, indent=2, sort_keys=True) + "\n")
    return path


def _read_json(path: Path) -> dict[str, object] | None:
    try:
        if path.is_symlink():
            return None
    except OSError:
        return None
    return read_cached_object(path)


def _download_metadata_path(archive_path: Path) -> Path:
    return archive_path.parent / f"{archive_path.name}.json"


def _download(
    url: str,
    destination: Path,
    *,
    expected_sha256: str | None = None,
) -> Path:
    ensure_dir(destination.parent)
    descriptor, temporary_name = mkstemp(
        prefix=f".{destination.name}.",
        suffix=".part",
        dir=destination.parent,
    )
    temporary = Path(temporary_name)
    try:
        # Keep ownership even if opening the response or wrapping the descriptor fails.
        try:
            with (
                os.fdopen(descriptor, "wb", closefd=False) as handle,
                urllib.request.urlopen(url, timeout=120) as response,
            ):
                shutil.copyfileobj(response, handle)
        finally:
            os.close(descriptor)
        actual_sha256 = file_digest(temporary)
        if expected_sha256 is not None and actual_sha256 != expected_sha256:
            raise MSSPackError(
                f"Checksum mismatch for {destination.name}: expected {expected_sha256}, "
                f"got {actual_sha256}"
            )
        os.replace(temporary, destination)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    _write_json(
        _download_metadata_path(destination),
        {
            "url": url,
            "path": str(destination),
            "size": destination.stat().st_size,
            "sha256": actual_sha256,
            "expected_sha256": expected_sha256,
            "checksum_verified": expected_sha256 is not None,
            "downloaded_at": _iso_utc_now(),
        },
    )
    return destination


def _safe_member_path(destination: Path, member_name: str) -> Path:
    base = destination.resolve()
    target = (destination / member_name).resolve()
    try:
        target.relative_to(base)
    except ValueError as exc:
        raise MSSPackError(f"Archive member escapes destination: {member_name}") from exc
    return target


def _extract_zip_safely(archive: zipfile.ZipFile, destination: Path) -> None:
    for info in archive.infolist():
        _safe_member_path(destination, info.filename)
        mode = info.external_attr >> 16
        if stat.S_ISLNK(mode):
            raise MSSPackError(f"Unsupported symlink in zip archive: {info.filename}")
        archive.extract(info, destination)


def _extract_tar_safely(archive: tarfile.TarFile, destination: Path) -> None:
    for member in archive.getmembers():
        _safe_member_path(destination, member.name)
        if member.issym() or member.islnk() or member.isdev():
            raise MSSPackError(f"Unsupported tar member: {member.name}")
        if sys.version_info >= (3, 12):
            archive.extract(member, destination, filter="data")
        else:  # pragma: no cover - Python 3.11 compatibility
            archive.extract(member, destination)


def _verified_installation(root: Path, component: str) -> ToolInstallation | None:
    try:
        if not stat.S_ISDIR(root.lstat().st_mode):
            return None
        metadata = read_installation_metadata(root)
    except OSError:
        return None
    if metadata is None:
        return None
    archive_name = metadata.get("archive_name")
    if not isinstance(archive_name, str):
        return None
    match = _PATTERNS[component].fullmatch(archive_name)
    if (
        metadata.get("component") != component
        or metadata.get("version") != root.name
        or match is None
        or match.group("version") != root.name
        or archive_name not in TRUSTED_ARCHIVE_SHA256
    ):
        return None
    # Older installs can lack download provenance, but a present record must verify.
    if "download" in metadata:
        download = metadata["download"]
        trusted_sha256 = TRUSTED_ARCHIVE_SHA256[archive_name]
        if (
            not isinstance(download, dict)
            or download.get("checksum_verified") is not True
            or download.get("expected_sha256") != trusted_sha256
            or download.get("sha256") != trusted_sha256
        ):
            return None
    expected_executable = metadata.get("executable_sha256")
    expected_tree = metadata.get("installation_tree_sha256")
    if not isinstance(expected_executable, str) or not isinstance(expected_tree, str):
        return None
    installation = ToolInstallation(component, root.name, archive_name, root, metadata)
    executable = installation.executable
    try:
        if not stat.S_ISREG(executable.lstat().st_mode):
            return None
        if expected_executable != file_digest(executable):
            return None
        if expected_tree != _installation_tree_sha256(root):
            return None
    except (MSSPackError, OSError, UnicodeError):
        return None
    return installation


def _is_valid_installation(root: Path, component: str) -> bool:
    return _verified_installation(root, component) is not None


def read_installation_metadata(root: Path | ToolInstallation) -> dict[str, object] | None:
    metadata_path = root.metadata_path if isinstance(root, ToolInstallation) else root / ".msspack-install.json"
    metadata = _read_json(metadata_path)
    # Decoder limits vary by platform. Count only containers, including the root.
    pending: list[tuple[object, int]] = [(metadata, 1)]
    while pending:
        value, depth = pending.pop()
        if not isinstance(value, (dict, list)):
            continue
        if depth > _MAX_INSTALLATION_METADATA_DEPTH:
            return None
        children = value.values() if isinstance(value, dict) else value
        pending.extend((child, depth + 1) for child in children)
    return metadata


def _write_installation_metadata(
    *,
    component: str,
    version: str,
    archive_name: str,
    root: Path,
    final_root: Path,
    archive_path: Path | None,
) -> dict[str, object]:
    installation = ToolInstallation(
        component=component,
        version=version,
        archive_name=archive_name,
        root=root,
    )
    if not installation.executable.is_file():
        raise MSSPackError(
            f"Missing DDBJ tool executable in {archive_name}: {installation.executable.name}"
        )
    archive_metadata = None
    if archive_path is not None:
        archive_metadata = read_json_object(
            _download_metadata_path(archive_path), description="DDBJ download metadata"
        )
    payload: dict[str, object] = {
        "component": component,
        "version": version,
        "archive_name": archive_name,
        "root": str(final_root),
        "executable": str(final_root / installation.executable.name),
        "executable_sha256": file_digest(installation.executable),
        "installation_tree_sha256": _installation_tree_sha256(root),
        "installed_at": _iso_utc_now(),
    }
    if archive_metadata is not None:
        payload["download"] = archive_metadata
    _write_json(installation.metadata_path, payload)
    return payload


def describe_installation(installation: ToolInstallation) -> dict[str, object]:
    payload: dict[str, object] = {
        "component": installation.component,
        "version": installation.version,
        "archive_name": installation.archive_name,
        "root": str(installation.root),
        "executable": str(installation.executable),
    }
    metadata = installation.metadata or read_installation_metadata(installation)
    if metadata is not None:
        payload["metadata"] = metadata
    return payload


def _unpack(archive_path: Path, destination: Path) -> Path:
    ensure_dir(destination)
    if archive_path.suffix == ".zip":
        with zipfile.ZipFile(archive_path) as archive:
            _extract_zip_safely(archive, destination)
    else:
        with tarfile.open(archive_path) as archive:
            _extract_tar_safely(archive, destination)
    entries = [entry for entry in destination.iterdir() if entry.is_dir()]
    if len(entries) != 1:
        raise MSSPackError(f"Unexpected archive layout in {archive_path}")
    return entries[0]


def _publish_installation(candidate: Path, root: Path, previous: Path) -> None:
    # Both directories can remain if a prior switch finished but cleanup stopped.
    if previous.exists() and root.exists():
        shutil.rmtree(previous)
    try:
        if root.exists():
            root.rename(previous)
        candidate.rename(root)
    except BaseException:
        if previous.exists() and not root.exists():
            previous.rename(root)
        raise
    if previous.exists():
        shutil.rmtree(previous)


def install_component(
    component: str,
    *,
    cache_dir: str | Path | None = None,
    reinstall: bool = False,
) -> ToolInstallation:
    if platform.system() == "Windows":
        raise MSSPackError(
            "Automated DDBJ validation-tool installation supports Linux and macOS only. "
            "Use WSL on Windows, or install and run the DDBJ Windows tools separately."
        )
    component = normalize_component(component)

    cache = cache_root(cache_dir)
    resolved = resolve_latest_archives(fetch_index_html())
    if component not in resolved:
        raise MSSPackError(f"Could not resolve a download for {component}")

    version, archive_name = resolved[component]
    expected_sha256 = TRUSTED_ARCHIVE_SHA256.get(archive_name)
    if expected_sha256 is None:
        raise MSSPackError(
            f"DDBJ archive {archive_name} has no trusted checksum in this msspack release. "
            "Upgrade msspack after the new tool release has been reviewed."
        )
    parent = ensure_dir(cache / "ddbj-tools" / component)
    root = parent / version
    with try_file_lock(parent / ".install.lock") as acquired:
        if not acquired:
            raise MSSPackError(f"Another installation of {component} is in progress in {parent}")

        # Keep the backup outside temporary storage, even if rollback itself fails.
        previous = parent / f".previous-{version}"
        if previous.exists() and not root.exists():
            previous.rename(root)
        if not reinstall:
            existing = _verified_installation(root, component)
            if existing is not None:
                return existing
        if root.is_symlink() or (root.exists() and not root.is_dir()):
            raise MSSPackError(f"Refusing to replace a non-directory tool installation: {root}")

        archive_path = cache / "downloads" / archive_name
        _download(
            f"{DDBJ_TOOL_INDEX}{archive_name}",
            archive_path,
            expected_sha256=expected_sha256,
        )
        actual_sha256 = file_digest(archive_path)
        if actual_sha256 != expected_sha256:
            raise MSSPackError(
                f"Checksum mismatch for cached archive {archive_name}: expected {expected_sha256}, "
                f"got {actual_sha256}"
            )

        with TemporaryDirectory(dir=parent, prefix=".install-") as tmp_dir:
            staging = Path(tmp_dir)
            candidate = _unpack(archive_path, staging).rename(staging / version)
            metadata = _write_installation_metadata(
                component=component,
                version=version,
                archive_name=archive_name,
                root=candidate,
                final_root=root,
                archive_path=archive_path,
            )
            if not _is_valid_installation(candidate, component):
                raise MSSPackError(f"Invalid DDBJ tool installation from {archive_name}")
            _publish_installation(candidate, root, previous)
    return ToolInstallation(component, version, archive_name, root, metadata)


def _latest_version_root(component_dir: Path) -> Path | None:
    latest = None
    latest_version: tuple[int, ...] = ()
    try:
        for entry in component_dir.iterdir():
            try:
                version = _version_key(entry.name)
            except ValueError:
                continue
            mode = entry.lstat().st_mode
            # Even a dangling link must not silently expose an older version.
            if version > latest_version and (stat.S_ISDIR(mode) or stat.S_ISLNK(mode)):
                latest, latest_version = entry, version
    except OSError:
        return None
    return latest


def list_installed(cache_dir: str | Path | None = None) -> dict[str, ToolInstallation]:
    installations: dict[str, ToolInstallation] = {}
    base = cache_root(cache_dir) / "ddbj-tools"
    for component in _PATTERNS:
        # Only verify the newest version. A failed check must not select an older one.
        root = _latest_version_root(base / component)
        if root is None:
            continue
        installation = _verified_installation(root, component)
        if installation is not None:
            installations[component] = installation
    return installations


def require_installed(
    components: Iterable[str],
    *,
    cache_dir: str | Path | None = None,
) -> dict[str, ToolInstallation]:
    requested = [component.lower() for component in components]
    installed = list_installed(cache_dir)
    missing = [component for component in requested if component not in installed]
    if missing:
        component_args = " ".join(missing)
        raise MSSPackError(
            "Required DDBJ validation tools are not installed: "
            f"{', '.join(missing)}. Review the DDBJ agreement at {DDBJ_LICENSE_URL}, "
            f"then run: msspack tools install {component_args}"
        )
    return {component: installed[component] for component in requested}


def _run_with_java(
    *,
    command: list[str],
    cwd: Path,
    log_path: Path,
    java_cmd: str,
    extra_env: Mapping[str, str] | None = None,
) -> None:
    env = dict(os.environ)
    if extra_env is not None:
        env.update(extra_env)
    resolved = shutil.which(java_cmd) if "/" not in java_cmd else str(resolve_user_path(java_cmd))
    if resolved and Path(resolved).name == "java":
        env["PATH"] = str(Path(resolved).parent) + os.pathsep + env.get("PATH", "")
        run_command(command, cwd=cwd, log_path=log_path, env=env)
        return

    with TemporaryDirectory(prefix="msspack-java-") as tmp_dir:
        shim = Path(tmp_dir) / "java"
        shim.write_text(
            "#!/bin/sh\n"
            f"exec {shlex.quote(java_cmd)} \"$@\"\n",
            encoding="utf-8",
        )
        shim.chmod(0o755)
        env["PATH"] = str(Path(tmp_dir)) + os.pathsep + env.get("PATH", "")
        run_command(command, cwd=cwd, log_path=log_path, env=env)


def run_parser(
    installation: ToolInstallation,
    *,
    ann_path: Path,
    fasta_path: Path,
    heap: str,
    java_cmd: str,
    log_path: Path,
) -> None:
    # The upstream shell wrapper does not quote every parsed argument. Use
    # no-space symlink paths so submissions stored in cloud folders remain valid.
    with TemporaryDirectory(prefix="msspack-ddbj-parser-") as temporary_name:
        staging = Path(temporary_name)
        staged_ann = staging / "submission.ann.txt"
        staged_fasta = staging / "submission.fasta"
        staged_error = staging / "parser.stderr.log"
        staged_ann.symlink_to(ann_path.resolve())
        staged_fasta.symlink_to(fasta_path.resolve())
        try:
            _run_with_java(
                command=[
                    "bash",
                    str(installation.executable),
                    "-x",
                    str(staged_ann),
                    "-s",
                    str(staged_fasta),
                    "-M",
                    heap,
                ],
                cwd=installation.root,
                log_path=log_path,
                java_cmd=java_cmd,
                extra_env={"err": str(staged_error)},
            )
        finally:
            if staged_error.is_file() and staged_error.stat().st_size > 0:
                with log_path.open("a", encoding="utf-8") as log_handle:
                    log_handle.write("\nParser stderr:\n")
                    log_handle.write(
                        staged_error.read_text(encoding="utf-8", errors="replace")
                    )


def run_transchecker(
    installation: ToolInstallation,
    *,
    ann_path: Path,
    fasta_path: Path,
    aa_out: Path,
    nuc_out: Path,
    heap: str,
    java_cmd: str,
    log_path: Path,
) -> None:
    with TemporaryDirectory(prefix="msspack-ddbj-transchecker-") as temporary_name:
        staging = Path(temporary_name)
        staged_ann = staging / "submission.ann.txt"
        staged_fasta = staging / "submission.fasta"
        staged_aa = staging / "translated.aa.fasta"
        staged_nuc = staging / "translated.nuc.fasta"
        staged_ann.symlink_to(ann_path.resolve())
        staged_fasta.symlink_to(fasta_path.resolve())
        _run_with_java(
            command=[
                "bash",
                str(installation.executable),
                "-x",
                str(staged_ann),
                "-s",
                str(staged_fasta),
                "-o",
                str(staged_aa),
                "-t",
                str(staged_nuc),
                "-M",
                heap,
            ],
            cwd=installation.root,
            log_path=log_path,
            java_cmd=java_cmd,
        )
        if not staged_aa.is_file() or not staged_nuc.is_file():
            raise MSSPackError("TransChecker did not create both translated FASTA outputs")
        link_or_copy(staged_aa, aa_out)
        link_or_copy(staged_nuc, nuc_out)
