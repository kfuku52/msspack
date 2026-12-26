from __future__ import annotations

import errno
import json
import math
import os
import socket
import stat
import sys
import threading
import time
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from uuid import UUID

from .utils import ensure_dir, try_file_lock

_LOCK_FORMAT = "msspack-database-lock-v1"
_MAX_METADATA_BYTES = 16 * 1024
_MAX_TIMESTAMP = datetime.max.replace(tzinfo=UTC).timestamp()


@dataclass(frozen=True)
class DatabaseLockSettings:
    poll_seconds: float = 5.0
    timeout_seconds: float = 86_400.0
    heartbeat_seconds: float = 60.0
    stale_seconds: float = 900.0

    def validate(self) -> None:
        for name, value in (
            ("poll_seconds", self.poll_seconds),
            ("timeout_seconds", self.timeout_seconds),
            ("heartbeat_seconds", self.heartbeat_seconds),
            ("stale_seconds", self.stale_seconds),
        ):
            if not math.isfinite(value) or value <= 0:
                raise ValueError(f"Database lock {name} must be finite and > 0")
        if self.stale_seconds <= self.heartbeat_seconds:
            raise ValueError(
                "Database lock stale_seconds must be greater than heartbeat_seconds"
            )


def database_lock_path(database_root: Path, resource_name: str) -> Path:
    safe_name = "".join(
        character if character.isalnum() or character in "._-" else "_"
        for character in resource_name.strip()
    ).strip("._")
    return database_root / "locks" / f"{safe_name or 'database'}.lock"


def _assert_regular_file_or_absent(path: Path, *, label: str) -> None:
    if not os.path.lexists(path):
        return
    try:
        result = path.lstat()
    except FileNotFoundError:
        return
    if stat.S_ISLNK(result.st_mode) or not stat.S_ISREG(result.st_mode):
        raise IsADirectoryError(f"{label} path exists but is not a regular file: {path}")


def _local_boot_id() -> str | None:
    path = Path("/proc/sys/kernel/random/boot_id")
    try:
        if not path.is_file():
            return None
        value = path.read_text(encoding="ascii").strip()
    except (OSError, UnicodeError):
        return None
    return value or None


def _boot_uuid(value: object) -> UUID | None:
    if not isinstance(value, str) or len(value) != 36:
        return None
    try:
        boot = UUID(value)
    except ValueError:
        return None
    # UUID also accepts misplaced hyphens. Require the kernel spelling, ignoring case.
    return boot if boot.int and str(boot) == value.lower() else None


def _metadata() -> dict[str, object]:
    return {
        "format": _LOCK_FORMAT,
        "pid": os.getpid(),
        "hostname": socket.gethostname(),
        "boot_id": _local_boot_id(),
        "created_at": time.time(),
    }


def _unique_fields(pairs: list[tuple[str, object]]) -> dict[str, object]:
    fields = dict(pairs)
    if len(fields) != len(pairs):
        raise ValueError("Ambiguous database lock metadata")
    return fields


def _read_metadata(path: Path) -> dict[str, object] | None:
    try:
        with path.open("rb") as handle:
            data = handle.read(_MAX_METADATA_BYTES + 1)
        if len(data) > _MAX_METADATA_BYTES:
            return None
        payload = json.loads(data.decode("utf-8"), object_pairs_hook=_unique_fields)
    except (OSError, ValueError, RecursionError):
        return None
    return payload if isinstance(payload, dict) else None


def _owner_pid(metadata: dict[str, object]) -> int | None:
    pid = metadata.get("pid")
    return pid if type(pid) is int and 0 < pid < 2**31 else None


def _describe_owner(metadata: dict[str, object] | None) -> str:
    if metadata is None:
        return "owner=unknown"
    parts = []
    host = metadata.get("hostname")
    if isinstance(host, str) and 0 < len(host) <= 255 and host.isprintable():
        parts.append(f"host={host}")
    pid = _owner_pid(metadata)
    if pid is not None:
        parts.append(f"pid={pid}")
    created_at = metadata.get("created_at")
    if (type(created_at) is int or type(created_at) is float) and 0 <= created_at < _MAX_TIMESTAMP:
        parts.append(f"created_at={created_at:.0f}")
    return ", ".join(parts) if parts else "owner=unknown"


def _owns_lock(path: Path, created: os.stat_result) -> bool:
    try:
        current = path.lstat()
    except FileNotFoundError:
        return False
    return stat.S_ISREG(current.st_mode) and os.path.samestat(created, current)


def _release_lock(path: Path, descriptor: int, created: os.stat_result | None) -> None:
    # Keep the inode pinned through unlink where possible. Windows requires closing first.
    if sys.platform == "win32":
        os.close(descriptor)
    try:
        if created is not None and _owns_lock(path, created):
            path.unlink(missing_ok=True)
    finally:
        if sys.platform != "win32":
            os.close(descriptor)


@contextmanager
def _try_create(path: Path) -> Iterator[tuple[int, os.stat_result] | None]:
    _assert_regular_file_or_absent(path, label="Database lock")
    try:
        descriptor = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        yield None
        return
    created = None
    try:
        created = os.fstat(descriptor)
        with os.fdopen(descriptor, "w", encoding="utf-8", closefd=False) as handle:
            json.dump(_metadata(), handle, sort_keys=True)
            handle.write("\n")
            handle.flush()
            os.fsync(descriptor)
        yield descriptor, created
    except BaseException as exc:
        try:
            _release_lock(path, descriptor, created)
        except OSError as cleanup_error:
            exc.add_note(f"Could not release database lock {path}: {cleanup_error}")
        raise
    else:
        _release_lock(path, descriptor, created)


def _process_alive(pid: int) -> bool:
    if sys.platform == "win32":
        import ctypes
        from ctypes import wintypes

        kernel = ctypes.WinDLL("kernel32", use_last_error=True)
        kernel.OpenProcess.restype = wintypes.HANDLE
        handle = kernel.OpenProcess(0x00100000, False, pid)  # SYNCHRONIZE
        if not handle:
            return ctypes.get_last_error() != 87  # ERROR_INVALID_PARAMETER: no such PID
        try:
            return kernel.WaitForSingleObject(wintypes.HANDLE(handle), 0) != 0
        finally:
            kernel.CloseHandle(wintypes.HANDLE(handle))
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    except OSError as exc:
        return exc.errno != errno.ESRCH
    return True


def _dead_local_owner(metadata: dict[str, object] | None) -> bool:
    if metadata is None or metadata.get("hostname") != socket.gethostname():
        return False
    # Legacy records omitted the format. An explicit unknown format has no trusted fields.
    if metadata.get("format", _LOCK_FORMAT) != _LOCK_FORMAT:
        return False
    pid = _owner_pid(metadata)
    if pid is None:
        return False
    owner_boot = _boot_uuid(metadata.get("boot_id"))
    if owner_boot is not None:
        local_boot = _boot_uuid(_local_boot_id())
        if local_boot is not None and owner_boot != local_boot:
            return True
    return not _process_alive(pid)


def _remove_stale_lock(path: Path) -> bool:
    if not _dead_local_owner(_read_metadata(path)):
        return False
    # Serialize recovery so a second waiter cannot unlink the next owner's lock.
    guard = path.with_name(path.name + ".recovery")
    _assert_regular_file_or_absent(guard, label="Database lock recovery guard")
    with try_file_lock(guard) as acquired:
        if not acquired:
            return False
        _assert_regular_file_or_absent(path, label="Database lock")
        owner = _read_metadata(path)
        if not _dead_local_owner(owner):
            return False
        path.unlink()
        print(f"Removed stale database lock: {path} ({_describe_owner(owner)})", flush=True)
        return True


@contextmanager
def _heartbeat(
    path: Path, descriptor: int, created: os.stat_result, seconds: float
) -> Iterator[None]:
    stop = threading.Event()

    def heartbeat() -> None:
        while not stop.wait(seconds):
            try:
                if not _owns_lock(path, created) or stop.is_set():
                    return
                if os.utime in os.supports_fd:
                    os.utime(descriptor, None)
                elif os.utime in os.supports_follow_symlinks:
                    os.utime(path, None, follow_symlinks=False)
                else:
                    os.utime(path, None)
            except OSError:
                return

    thread = threading.Thread(
        target=heartbeat,
        name="msspack-database-lock-heartbeat",
        daemon=True,
    )
    try:
        thread.start()
        yield
    finally:
        stop.set()
        if thread.is_alive():
            thread.join(timeout=max(1.0, seconds))


@contextmanager
def acquire_database_lock(
    lock_path: Path,
    *,
    label: str,
    settings: DatabaseLockSettings | None = None,
) -> Iterator[None]:
    resolved_settings = settings or DatabaseLockSettings()
    resolved_settings.validate()
    ensure_dir(lock_path.parent)
    _assert_regular_file_or_absent(lock_path, label=label)
    started = time.monotonic()
    reported_wait = False
    while True:
        with _try_create(lock_path) as lock:
            if lock is not None:
                descriptor, created = lock
                with _heartbeat(lock_path, descriptor, created, resolved_settings.heartbeat_seconds):
                    if not _owns_lock(lock_path, created):
                        continue
                    yield
                    return
        if _remove_stale_lock(lock_path):
            continue
        if not reported_wait:
            print(
                f"Another process holds {label}; waiting: {lock_path} "
                f"({_describe_owner(_read_metadata(lock_path))})",
                flush=True,
            )
            reported_wait = True
        elapsed = time.monotonic() - started
        if elapsed > resolved_settings.timeout_seconds:
            try:
                updated = lock_path.stat().st_mtime
                last_update = datetime.fromtimestamp(updated, UTC).isoformat()
            except FileNotFoundError:
                continue
            except (OSError, OverflowError, ValueError):
                last_update = heartbeat = "unknown"
            else:
                age = time.time() - updated
                heartbeat = "stale" if age > resolved_settings.stale_seconds else "recent"
            owner = _describe_owner(_read_metadata(lock_path))
            raise TimeoutError(
                f"Timed out after {resolved_settings.timeout_seconds:.0f}s "
                f"waiting for {label}: {lock_path} ({owner}, last_update={last_update}, heartbeat={heartbeat})"
            )
        time.sleep(min(resolved_settings.poll_seconds, max(0, resolved_settings.timeout_seconds - elapsed)))
