"""Exclusive project writers and publication of complete submission generations."""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import shutil
import stat
import sys
import threading
import uuid
import zlib
from collections.abc import Callable, Iterator, Mapping
from contextlib import contextmanager
from functools import wraps
from pathlib import Path
from typing import ParamSpec, TypeVar

from .config import WriterConfig, active_writer, writing_config
from .execution import _fingerprint
from .manifest_io import read_build_manifest, read_cached_object, read_json_object
from .utils import (
    MSSPackError,
    atomic_gzip_writer,
    check_gzip_path,
    ensure_dir,
    expand_user_path,
    try_file_lock,
)

P = ParamSpec("P")
T = TypeVar("T")
OUTPUT_LOCK_NAME = ".msspack-output.lock"
_guard = threading.Lock()
_locks: set[Path] = set()
_local = threading.local()
_Signatures = dict[str, dict[str, object]]
_STAMP_NAME = ".msspack-generation.json"


@contextmanager
def output_directory_lock(root: Path) -> Iterator[None]:
    """Fail promptly on another writer; nested operations in one thread are allowed."""
    root = root.resolve()
    held: set[Path] = getattr(_local, "held", set())
    if root in held:
        yield
        return
    _local.held = held
    # Reserve the root from before OS lock acquisition until after its release.
    with _guard:
        if root in _locks:
            raise MSSPackError(f"Another operation is writing output directory: {root}")
        _locks.add(root)
    try:
        ensure_dir(root)
        with try_file_lock(root / OUTPUT_LOCK_NAME) as acquired:
            if not acquired:
                raise MSSPackError(f"Another operation is writing output directory: {root}")
            held.add(root)
            try:
                yield
            finally:
                held.remove(root)
    finally:
        with _guard:
            _locks.remove(root)


def locked_config(config_file: str | Path) -> WriterConfig:
    """Get the configuration that selected the current writer's lock."""
    writer = active_writer()
    if writer is None or writer.source != expand_user_path(config_file).absolute():
        raise MSSPackError(f"No active writer for config {config_file}")
    writer.check()
    return writer


@contextmanager
def locked_project(writer: WriterConfig) -> Iterator[None]:
    with output_directory_lock(writer.root):
        writer.check()
        # Check before preparing workspaces, removing plots or publishing final/.
        read_build_manifest(writer.root / "build-manifest.json")
        yield
        writer.check()


def locked_output(function: Callable[P, T]) -> Callable[P, T]:
    @wraps(function)
    def wrapped(*args: P.args, **kwargs: P.kwargs) -> T:
        config_file = args[0] if args else kwargs.get("config_file")
        if not isinstance(config_file, str | Path):
            raise TypeError("Expected a config file path")
        with writing_config(config_file) as writer, locked_project(writer):
            return function(*args, **kwargs)
    return wrapped


def _relocate_json_paths(value: object, source: Path, destination: Path) -> object:
    if isinstance(value, dict):
        return {key: _relocate_json_paths(item, source, destination)
                for key, item in value.items()}
    if isinstance(value, list):
        return [_relocate_json_paths(item, source, destination) for item in value]
    if isinstance(value, str):
        if value == str(source):
            return str(destination)
        prefix = str(source) + os.sep
        if value.startswith(prefix):
            return str(destination / value[len(prefix):])
    return value


def publication_state(root: Path, status: str) -> dict[str, str | None]:
    final = root / "final"
    if not final.is_dir():
        return {"status": status, "generation": None, "path": None}
    target = final.resolve()
    generation = target.name if target.parent == root.resolve() / ".msspack-generations" else None
    stamp = final / _STAMP_NAME
    if generation is None and stamp.is_file():
        # A directory publication (Windows) is identified by its content stamp.
        data = _fingerprint(stamp)
        generation = str(data["sha256"]) if data else None
    return {"status": status, "generation": generation, "path": str(target)}


def _source_signatures(files: list[Path]) -> _Signatures:
    if not files:
        raise MSSPackError("Cannot publish an empty submission")
    sources = {}
    for path in files:
        if path.name == _STAMP_NAME or path.name in sources:
            raise MSSPackError(f"Duplicate or reserved submission filename: {path.name}")
        signature = _fingerprint(path) if not path.is_symlink() and path.is_file() else None
        if signature is None or signature["kind"] != "file":
            raise MSSPackError(f"Expected a regular submission source file: {path}")
        sources[path.name] = signature
    return sources


def _independent_file(path: Path) -> bool:
    try:
        info = path.lstat()
    except (FileNotFoundError, NotADirectoryError):
        return False
    return stat.S_ISREG(info.st_mode) and info.st_nlink == 1


def _published_signatures(directory: Path, sources: _Signatures) -> _Signatures | None:
    """Check the whole directory, including entries absent from the stamp."""
    if {path.name for path in directory.iterdir()} != sources.keys() | {_STAMP_NAME}:
        return None
    published = {}
    for name, source in sources.items():
        path = directory / name
        signature = _fingerprint(path) if _independent_file(path) else None
        if signature is None or (path.suffix != ".json" and signature != source):
            return None
        published[name] = signature
    return published


def _gzip_signatures(
    directory: Path, sources: _Signatures, gzip_names: tuple[str, ...],
) -> _Signatures | None:
    """Bind gzip members to the plain bytes, including when reusing a generation."""
    copies = {}
    for name in gzip_names:
        path = directory / name
        signature = _fingerprint(path) if _independent_file(path) else None
        if not signature or not signature["size"]:
            return None
        try:
            with gzip.open(path, "rb") as stream:
                digest = hashlib.file_digest(stream, "sha256").hexdigest()
        except (gzip.BadGzipFile, EOFError, zlib.error):
            return None
        if digest != sources[path.stem]["sha256"]:
            return None
        copies[name] = signature
    return copies


def _write_generation(
    files: list[Path], sources: _Signatures, generation: Path, destination: Path,
    gzip_names: tuple[str, ...],
) -> _Signatures:
    # Reserve the stamp and let the destination filesystem decide which names alias.
    stamp = generation / _STAMP_NAME
    stamp.touch(exist_ok=False)
    for source in files:
        target = generation / source.name
        if os.path.lexists(target):
            raise MSSPackError(f"Duplicate or reserved submission filename: {source.name}")
        shutil.copy2(source, target)

    # Once copying finishes, verify the original JSON bytes before relocating paths.
    relocated_digests = {}
    for source in files:
        if source.suffix != ".json":
            continue
        target = generation / source.name
        if not _independent_file(target):
            raise MSSPackError(f"Invalid submission copy: {target}")
        raw = target.read_bytes()
        if hashlib.sha256(raw).hexdigest() != sources[source.name]["sha256"]:
            raise MSSPackError(f"Submission copy differs from source: {source}")
        payload = json.loads(raw.decode("utf-8"))
        relocated = _relocate_json_paths(payload, source.parent, destination)
        data = (json.dumps(relocated, indent=2) + "\n").replace("\n", os.linesep).encode()
        relocated_digests[source.name] = hashlib.sha256(data).hexdigest()
        target.write_bytes(data)

    for name in gzip_names:
        target = generation / name
        plain = target.with_suffix("")
        if not _independent_file(plain) or os.path.lexists(target):
            raise MSSPackError(f"Invalid submission copy or duplicate filename: {target}")
        with plain.open("rb") as source_stream, atomic_gzip_writer(target, overwrite="never") as compressed:
            shutil.copyfileobj(source_stream, compressed)

    copies = _gzip_signatures(generation, sources, gzip_names)
    if copies is None:
        raise MSSPackError(f"Gzip submission copy is invalid or differs from source: {generation}")
    published_signatures = _published_signatures(generation, sources | copies)
    if published_signatures is None or not _independent_file(stamp):
        raise MSSPackError(f"Incomplete or damaged submission copy: {generation}")
    for name, digest in relocated_digests.items():
        if published_signatures[name]["sha256"] != digest:
            raise MSSPackError(f"Submission copy changed after JSON path relocation: {generation / name}")
    # The fingerprint cache reuses digests for unchanged files.
    if _source_signatures(files) != sources:
        raise MSSPackError("Submission sources changed during publication")
    stamp.write_text(json.dumps({
        "schema_version": 1,
        "sources": sources,
        "published": published_signatures,
    }, sort_keys=True) + "\n", encoding="utf-8")
    return published_signatures


def publish_submission(
    root: Path, files: list[Path], *, check_inputs: Callable[[], None] | None = None,
    expected_digests: Mapping[str, str] | None = None,
    gzip_sources: tuple[Path, ...] = (),
) -> Path:
    """Publish a complete directory, keeping older generations available to readers."""
    gzip_names = tuple(source.name + ".gz" for source in gzip_sources)
    if gzip_names:
        if len(set(gzip_names)) != len(gzip_names) or not set(gzip_sources).issubset(files):
            raise MSSPackError("Gzip copies require distinct submission sources")
        if set(gzip_names).intersection(path.name for path in files):
            raise MSSPackError("Gzip copy would replace a submission source")
    writer = active_writer()

    def check() -> None:
        if writer is not None:
            writer.check()
        if check_inputs is not None:
            check_inputs()

    check()
    if gzip_names:
        check_gzip_path(root / ".msspack-generations")
    root = root.resolve()
    generations = ensure_dir(root / ".msspack-generations")
    final = root / "final"
    backup = root / ".msspack-previous-final"
    # Recover the bounded directory-to-pointer migration (or Windows directory swap).
    if backup.exists():
        if not os.path.lexists(final):
            backup.rename(final)
        else:
            backup.rename(generations / ("previous-" + uuid.uuid4().hex))
    source_signatures = _source_signatures(files)
    for name, digest in (expected_digests or {}).items():
        if source_signatures.get(name, {}).get("sha256") != digest:
            raise MSSPackError(f"Submission review input changed: {name}. Review and retry.")

    checked_names = (*(expected_digests or {}), *gzip_names)

    def check_selected(selected: Path, published: _Signatures) -> None:
        if checked_names:
            # JSON paths can be relocated. Compare the selected files with the
            # verified published signatures and the stamp with both sets.
            record = selected / _STAMP_NAME
            saved = read_json_object(record, description="submission generation", single_link=True)
            if (not saved or saved.get("schema_version") != 1
                    or saved.get("sources") != source_signatures or saved.get("published") != published):
                raise MSSPackError(f"Submission generation changed: {record}. Review and retry.")
            for name in checked_names:
                path = selected / name
                if not _independent_file(path) or _fingerprint(path) != published[name]:
                    raise MSSPackError(f"Submission review input changed: {path}. Review and retry.")
        check()

    stamp = final / _STAMP_NAME
    if _independent_file(stamp):
        previous = read_cached_object(stamp)
        if (previous is not None and previous.get("schema_version") == 1
                and previous.get("sources") == source_signatures
                and (copies := _gzip_signatures(final, source_signatures, gzip_names)) is not None):
            published_signatures = _published_signatures(final, source_signatures | copies)
            if published_signatures is not None and previous.get("published") == published_signatures:
                check_selected(final, published_signatures)
                return final
    generation = generations / uuid.uuid4().hex
    generation.mkdir()
    try:
        destination = final if sys.platform == "win32" else generation
        published_signatures = _write_generation(files, source_signatures, generation, destination, gzip_names)
        check_selected(generation, published_signatures)
        if sys.platform == "win32":
            # Directory renames preserve a complete pair on platforms without symlinks.
            if final.exists():
                final.rename(backup)
            try:
                generation.rename(final)
            except BaseException:
                if backup.exists():
                    backup.rename(final)
                raise
        else:
            pointer = root / (".msspack-final-" + uuid.uuid4().hex)
            relative = generation.relative_to(root)
            try:
                pointer.symlink_to(relative, target_is_directory=True)
                if final.exists() and not final.is_symlink():
                    final.rename(backup)
                os.replace(pointer, final)
            except BaseException:
                if backup.exists() and not os.path.lexists(final):
                    backup.rename(final)
                raise
            finally:
                if pointer.is_symlink() and pointer.readlink() == relative:
                    pointer.unlink(missing_ok=True)
        if backup.exists():
            backup.rename(generations / ("previous-" + uuid.uuid4().hex))
        return final
    except BaseException:
        # If publication completed, keep the generation even when later housekeeping fails.
        if generation.exists() and (not final.exists() or final.resolve() != generation):
            shutil.rmtree(generation)
        raise
