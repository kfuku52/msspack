from __future__ import annotations

import hashlib
import importlib.metadata
import importlib.util
import json
import os
import sys
from collections.abc import Callable, Iterator
from concurrent.futures import ThreadPoolExecutor, as_completed
from contextlib import contextmanager
from contextvars import ContextVar, copy_context
from dataclasses import dataclass
from functools import cache, lru_cache
from pathlib import Path
from stat import S_ISREG

from .config import active_writer
from .manifest_io import read_cached_object
from .utils import MSSPackError, file_digest, which, write_text

NamedJob = tuple[str, Callable[[], object]]
CACHE_SCHEMA_VERSION = 3
STAGE_CACHE_DIR = ".msspack-cache"
SYSTEM_ALIASES = {
    Path("/") / name: Path("/private") / name for name in ("tmp", "var", "etc")
} if sys.platform == "darwin" else {}


@dataclass
class _StageRefresh:
    root: Path | None
    refreshed: set[Path]


_refresh: ContextVar[_StageRefresh | None] = ContextVar("msspack_stage_refresh", default=None)


@contextmanager
def recompute_stages(root: Path | None) -> Iterator[None]:
    """Refresh each output set once for this run. None selects ordinary reuse."""
    run = _StageRefresh(root, set())
    previous = _refresh.set(run)
    try:
        yield
    finally:
        run.root = None  # Expire the run in any surviving copies of this context too.
        _refresh.reset(previous)


def _refreshed_for(path: Path) -> set[Path] | None:
    run = _refresh.get()
    if run is not None and run.root is not None and path.is_relative_to(run.root):
        return run.refreshed
    return None


def check_force_path(path: Path) -> None:
    """Reject redirected writes, including through a dangling parent link."""
    for part in (*reversed(path.parents), path):
        if not part.is_symlink():
            continue
        if part in SYSTEM_ALIASES and part.resolve() == SYSTEM_ALIASES[part]:
            continue
        raise MSSPackError(f"Refusing to force compute through a symlink: {part}")


@cache
def module_origin(module_name: str) -> Path:
    spec = importlib.util.find_spec(module_name)
    if spec is None or spec.origin is None:
        raise MSSPackError(f"Could not resolve module path: {module_name}")
    return Path(spec.origin).resolve()


def path_list(*items: object) -> list[Path]:
    paths: list[Path] = []
    for item in items:
        if item is None:
            continue
        if isinstance(item, list | tuple | set):
            paths.extend(path_list(*item))
        elif isinstance(item, Path):
            paths.append(item)
        else:
            paths.append(Path(str(item)))
    return paths


@lru_cache(maxsize=1024)
def _cached_file_digest(path: str, size: int, mtime_ns: int, ctime_ns: int) -> str:
    """Reuse hashes by resolved path and stat identity, bounding old paths and revisions."""
    return file_digest(Path(path))


def _file_fingerprint(path: str, info: os.stat_result) -> dict[str, object]:
    return {
        "kind": "file",
        "size": info.st_size,
        "sha256": _cached_file_digest(path, info.st_size, info.st_mtime_ns, info.st_ctime_ns),
    }


def _fingerprint(path: Path) -> dict[str, object] | None:
    if not path.exists():
        return None
    resolved = path.resolve()
    if resolved.is_file():
        return _file_fingerprint(str(resolved), resolved.stat())
    if resolved.is_dir():
        entries: list[dict[str, object]] = []
        for child in sorted(item for item in resolved.rglob("*") if item.is_file()):
            stat = child.stat()
            entries.append(
                {
                    "path": str(child.relative_to(resolved)),
                    "size": stat.st_size,
                    "sha256": file_digest(child),
                }
            )
        return {"kind": "directory", "entries": entries}
    return {"kind": "other"}


def _fingerprints(paths: list[Path]) -> dict[str, dict[str, object]] | None:
    fingerprints: dict[str, dict[str, object]] = {}
    writer = active_writer()
    for path in paths:
        if writer is not None and path == writer.path:
            # A stage using parsed settings must identify the exact bytes parsed.
            writer.check()
            fingerprints[str(path)] = {"kind": "file", "size": len(writer.raw), "sha256": writer.sha256}
            continue
        fingerprint = _fingerprint(path)
        if fingerprint is None:
            return None
        fingerprints[str(path.resolve())] = fingerprint
    return fingerprints


def _source_fingerprints(package: Path) -> dict[str, dict[str, object] | None]:
    """Scan afresh, propagating directory errors instead of losing sources to glob."""
    sources: dict[str, dict[str, object] | None] = {}
    # With a resolved root and no descent through links, regular paths are canonical.
    pending = [(str(package.resolve(strict=True)), "")]
    while pending:
        directory, prefix = pending.pop()
        with os.scandir(directory) as entries:
            for entry in entries:
                relative = os.path.join(prefix, entry.name)
                if entry.is_dir(follow_symlinks=False):
                    pending.append((entry.path, relative))
                if not os.path.normcase(entry.name).endswith(".py"):
                    continue
                info = entry.stat(follow_symlinks=False)
                sources[relative] = (
                    _file_fingerprint(entry.path, info) if S_ISREG(info.st_mode)
                    else _fingerprint(Path(entry.path))
                )
    return sources


def implementation_fingerprint() -> str:
    """Cover transitive local imports without relying on hand-maintained module lists."""
    identity = {
        "sources": _source_fingerprints(Path(__file__).parent),
        "python": list(sys.version_info[:3]),
        "dependencies": {name: importlib.metadata.version(name) for name in ("biopython", "reportlab")},
    }
    return hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()


def command_fingerprint(command: str) -> dict[str, object]:
    resolved = which(command)
    return {"command": command, "path": resolved,
            "executable": _fingerprint(Path(resolved)) if resolved else None}


def _normalized_cache_key(
    cache_key: object | None, *, implementation: str | None = None,
) -> object | None:
    try:
        normalized: object = json.loads(json.dumps(
            {"implementation": (
                implementation if implementation is not None else implementation_fingerprint()
            ), "options": cache_key}, sort_keys=True, allow_nan=False,
        ))
        return normalized
    except (TypeError, ValueError) as exc:
        raise MSSPackError(f"Cache key is not JSON serializable: {exc}") from exc


def _cache_state_path(outputs: list[Path]) -> Path:
    forced = _refreshed_for(outputs[0]) is not None
    if forced:
        for output in outputs:
            check_force_path(output)
    identity = "\0".join(str(path.resolve()) for path in outputs)
    digest = hashlib.sha256(identity.encode("utf-8")).hexdigest()
    path = outputs[0].parent / STAGE_CACHE_DIR / f"{digest}.json"
    if forced:
        check_force_path(path)
    return path


def is_up_to_date(
    outputs: list[Path],
    dependencies: list[Path],
    *,
    cache_key: object | None = None,
) -> bool:
    if not outputs:
        return False
    state_path = _cache_state_path(outputs)
    refreshed = _refreshed_for(state_path)
    if refreshed is not None and state_path not in refreshed:
        return False
    state = read_cached_object(state_path)
    if state is None or state.get("schema_version") != CACHE_SCHEMA_VERSION:
        return False
    output_fingerprints = _fingerprints(outputs)
    dependency_fingerprints = _fingerprints(dependencies)
    if output_fingerprints is None or dependency_fingerprints is None:
        return False
    return (
        state.get("outputs") == output_fingerprints
        and state.get("dependencies") == dependency_fingerprints
        and state.get("cache_key") == _normalized_cache_key(cache_key)
    )


def _write_cache_state(
    outputs: list[Path],
    dependency_fingerprints: dict[str, dict[str, object]],
    *,
    normalized_key: object,
) -> None:
    output_fingerprints = _fingerprints(outputs)
    if output_fingerprints is None:
        missing = [str(path) for path in outputs if not path.exists()]
        raise MSSPackError("Action did not create all declared outputs: " + ", ".join(missing))
    payload = {
        "schema_version": CACHE_SCHEMA_VERSION,
        "outputs": output_fingerprints,
        "dependencies": dependency_fingerprints,
        "cache_key": normalized_key,
    }
    state_path = _cache_state_path(outputs)
    write_text(state_path, json.dumps(payload, indent=2, sort_keys=True) + "\n")
    refreshed = _refreshed_for(state_path)
    if refreshed is not None:
        refreshed.add(state_path)


def run_if_needed(
    *,
    outputs: list[Path],
    dependencies: list[Path],
    action: Callable[[], object],
    cache_key: object | None = None,
) -> bool:
    if not outputs:
        raise MSSPackError("Cached actions must declare at least one output")
    writer = active_writer()
    if writer is not None and not outputs[0].is_relative_to(writer.root):
        writer = None
    if writer is not None:
        writer.check()
    if is_up_to_date(outputs, dependencies, cache_key=cache_key):
        return False
    # A cache miss can bypass the key comparison. Validate before invalidating the record.
    implementation_before = implementation_fingerprint()
    normalized_key = _normalized_cache_key(cache_key, implementation=implementation_before)
    _cache_state_path(outputs).unlink(missing_ok=True)
    dependency_fingerprints_before = _fingerprints(dependencies)
    if dependency_fingerprints_before is None:
        missing = [str(path) for path in dependencies if not path.exists()]
        raise MSSPackError("Action dependencies are missing: " + ", ".join(missing))
    action()
    if writer is not None:
        writer.check()
    implementation_after = implementation_fingerprint()
    if implementation_before != implementation_after:
        raise MSSPackError("Implementation changed while the step was running; rerun the step")
    dependency_fingerprints_after = _fingerprints(dependencies)
    if dependency_fingerprints_before != dependency_fingerprints_after:
        raise MSSPackError("Action dependencies changed while the step was running; rerun the step")
    _write_cache_state(outputs, dependency_fingerprints_before, normalized_key=normalized_key)
    return True


def append_job_if_needed(
    jobs: list[NamedJob],
    *,
    name: str,
    outputs: list[Path],
    dependencies: list[Path],
    action: Callable[[], object],
    cache_key: object | None = None,
) -> None:
    if is_up_to_date(outputs, dependencies, cache_key=cache_key):
        return

    def cached_action() -> object:
        run_if_needed(
            outputs=outputs,
            dependencies=dependencies,
            action=action,
            cache_key=cache_key,
        )
        return None

    jobs.append((name, cached_action))


def run_named_jobs(jobs: list[NamedJob], *, parallel: bool) -> None:
    if not jobs:
        return
    if not parallel or len(jobs) == 1:
        for _, action in jobs:
            action()
        return

    failures: list[tuple[str, Exception]] = []
    with ThreadPoolExecutor(
        max_workers=len(jobs),
        thread_name_prefix="msspack-validate",
    ) as executor:
        # Validation workers recheck the cache after the initial scheduling decision.
        future_to_name = {executor.submit(copy_context().run, action): name for name, action in jobs}
        for future in as_completed(future_to_name):
            try:
                future.result()
            except Exception as exc:  # pragma: no cover - exercised via callers
                failures.append((future_to_name[future], exc))

    if failures:
        _, first_error = failures[0]
        if isinstance(first_error, MSSPackError):
            raise first_error
        raise MSSPackError(f"Validation job failed: {failures[0][0]}") from first_error
