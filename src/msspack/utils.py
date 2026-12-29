from __future__ import annotations

import errno
import gzip
import hashlib
import os
import platform
import shlex
import shutil
import stat
import subprocess
import sys
import tempfile
from collections.abc import Iterator, Mapping, Sequence
from contextlib import ExitStack, contextmanager, suppress
from pathlib import Path
from typing import BinaryIO, Literal, TextIO

SYSTEM_ALIASES = {
    Path("/") / name: Path("/private") / name for name in ("tmp", "var", "etc")
} if sys.platform == "darwin" else {}


class MSSPackError(RuntimeError):
    """Base exception for msspack errors."""


class CommandExecutionError(MSSPackError):
    """A completed command's exit status, without parsing human-readable errors."""

    def __init__(self, returncode: int, command: Sequence[str]) -> None:
        self.returncode = returncode
        super().__init__(f"Command failed with exit code {returncode}: {shell_join(command)}")


def _require_lock_file(path: Path, info: os.stat_result) -> None:
    if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
        raise MSSPackError(f"Lock must be a regular file with a single link: {path}")


def _open_lock_file(path: Path) -> int:
    flags = os.O_RDWR | getattr(os, "O_NOFOLLOW", 0) | getattr(os, "O_NONBLOCK", 0)
    try:
        info = path.lstat()
    except FileNotFoundError:
        # Never create through a dangling link, even without O_NOFOLLOW.
        with suppress(FileExistsError):
            return os.open(path, flags | os.O_CREAT | os.O_EXCL, 0o666)
        info = path.lstat()  # Another writer created the lock first.
    _require_lock_file(path, info)
    return os.open(path, flags)


def _try_lock_descriptor(descriptor: int) -> bool:
    try:
        if sys.platform == "win32":
            import msvcrt

            msvcrt.locking(descriptor, msvcrt.LK_NBLCK, 1)
        else:
            import fcntl

            fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError as exc:
        if exc.errno in (errno.EACCES, errno.EAGAIN, errno.EDEADLK, errno.EWOULDBLOCK):
            return False
        raise
    return True


@contextmanager
def try_file_lock(path: Path) -> Iterator[bool]:
    """Hold a nonblocking OS lock on a persistent file, yielding False on contention."""
    with ExitStack() as cleanup:
        try:
            descriptor = _open_lock_file(path)
            cleanup.callback(os.close, descriptor)
            opened = os.fstat(descriptor)
            _require_lock_file(path, opened)
            acquired = _try_lock_descriptor(descriptor)
            current = path.lstat()
            _require_lock_file(path, current)
            if not os.path.samestat(opened, current):
                raise MSSPackError(f"Lock file changed during acquisition: {path}")
        except OSError as exc:
            raise MSSPackError(f"Could not lock {path}: {exc}") from exc
        yield acquired


def expand_user_path(value: str | Path) -> Path:
    """Expand a home prefix without resolving links or making the path absolute."""
    # Check the original spelling before Path drops the "./" in "./~literal".
    if isinstance(value, str) and not value.startswith("~"):
        return Path(value)
    try:
        return Path(value).expanduser()
    except RuntimeError as exc:
        raise MSSPackError(
            f"Could not expand the home directory in {str(value)!r}. "
            "Check the user name or use an absolute path."
        ) from exc


def check_symlink_loop(path: Path) -> None:
    # Python 3.13+ can silently leave a loop in a non-strict resolve().
    # Permit missing targets and leave other errors to the actual file operation.
    try:
        path.stat()
    except OSError as exc:
        if exc.errno == errno.ELOOP:
            raise MSSPackError(
                f"Could not resolve path {str(path)!r}: too many symbolic links."
            ) from exc


def resolve_path(path: Path) -> Path:
    check_symlink_loop(path)
    try:
        return path.resolve()
    except RuntimeError as exc:  # pathlib on Python 3.11 and 3.12
        raise MSSPackError(
            f"Could not resolve path {str(path)!r}. Check for a symbolic link loop."
        ) from exc


def resolve_user_path(value: str | Path) -> Path:
    return resolve_path(expand_user_path(value))


def check_gzip_path(path: Path) -> None:
    """Check the original output path before resolving links or creating parents."""
    current = Path()
    for part in path.absolute().parts:
        # A missing prefix can become traversable when mkdir creates it.
        if part == "..":
            current = current.parent
            continue
        current /= part
        if current.is_symlink():
            if current not in SYSTEM_ALIASES or current.resolve() != SYSTEM_ALIASES[current]:
                raise MSSPackError(f"Refusing to write gzip output through a symlink: {current}")
            current = SYSTEM_ALIASES[current]


def is_broad_directory(resolved: Path) -> bool:
    """Check a resolved directory against the filesystem root and the user's home."""
    home = Path.home().resolve()
    if resolved == Path(resolved.anchor) or resolved == home:
        return True
    # resolve() can preserve alternate spellings on case-insensitive filesystems.
    try:
        return resolved.samefile(home)
    except (FileNotFoundError, NotADirectoryError, PermissionError):
        # Leave missing or inaccessible targets to the caller's usual access checks.
        return False


def default_cache_dir() -> Path:
    if platform.system() == "Darwin":
        return Path.home() / "Library" / "Caches" / "msspack"
    if platform.system() == "Windows":
        local_app_data = os.environ.get("LOCALAPPDATA")
        if local_app_data:
            return expand_user_path(local_app_data) / "msspack" / "Cache"
        return Path.home() / "AppData" / "Local" / "msspack" / "Cache"
    xdg_cache_home = os.environ.get("XDG_CACHE_HOME")
    if xdg_cache_home:
        xdg_cache_path = expand_user_path(xdg_cache_home)
        if xdg_cache_path.is_absolute():
            return xdg_cache_path / "msspack"
    return Path.home() / ".cache" / "msspack"


def expand_path(value: str, base_dir: Path | None = None) -> Path:
    path = expand_user_path(value)
    if path.is_absolute():
        check_symlink_loop(path)
        return path
    return resolve_path(base_dir / path if base_dir is not None else path)


def file_digest(path: Path, algorithm: str = "sha256") -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, algorithm).hexdigest()


def unique_json_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    """JSON object_pairs_hook that rejects repeated decoded keys."""
    fields: dict[str, object] = {}
    for key, value in pairs:
        if key in fields:
            raise ValueError(f"Duplicate JSON key {key!r}")
        fields[key] = value
    return fields


def ensure_dir(path: Path) -> Path:
    path.mkdir(parents=True, exist_ok=True)
    return path


def shell_join(command: Sequence[str]) -> str:
    if platform.system() == "Windows":
        return subprocess.list2cmdline(command)
    return shlex.join(command)


def run_command(
    command: Sequence[str],
    *,
    cwd: Path | None = None,
    log_path: Path | None = None,
    env: Mapping[str, str] | None = None,
) -> None:
    command = list(command)
    if command:
        resolved = which(command[0])
        if resolved:
            command[0] = resolved

    if log_path is not None:
        ensure_dir(log_path.parent)
        with log_path.open("w", encoding="utf-8") as handle:
            handle.write(f"$ {shell_join(command)}\n\n")
            handle.flush()
            try:
                result = subprocess.run(
                    command,
                    cwd=str(cwd) if cwd else None,
                    env=dict(env) if env else None,
                    stdout=handle,
                    stderr=subprocess.STDOUT,
                    check=False,
                    text=True,
                )
            except FileNotFoundError as exc:
                raise MSSPackError(f"Command not found: {command[0]}") from exc
        if result.returncode != 0:
            raise CommandExecutionError(result.returncode, command)
        return

    try:
        result = subprocess.run(
            command,
            cwd=str(cwd) if cwd else None,
            env=dict(env) if env else None,
            check=False,
            text=True,
        )
    except FileNotFoundError as exc:
        raise MSSPackError(f"Command not found: {command[0]}") from exc
    if result.returncode != 0:
        raise CommandExecutionError(result.returncode, command)


def copy_or_decompress(source: Path, destination: Path) -> Path:
    with atomic_binary_writer(destination) as dst:
        if source.suffix == ".gz":
            with gzip.open(source, "rb") as src:
                shutil.copyfileobj(src, dst)
        else:
            with source.open("rb") as src:
                shutil.copyfileobj(src, dst)
    return destination


def link_or_copy(source: Path, destination: Path) -> Path:
    ensure_dir(destination.parent)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{destination.name}.",
        suffix=".tmp",
        dir=destination.parent,
    )
    os.close(descriptor)
    temporary = Path(temporary_name)
    temporary.unlink()
    try:
        try:
            os.link(source, temporary)
        except OSError:
            shutil.copy2(source, temporary)
        os.replace(temporary, destination)
    finally:
        # Replacing another hard link to the same inode can leave the source in place.
        temporary.unlink(missing_ok=True)
    return destination


def write_text(path: Path, text: str) -> Path:
    with atomic_text_writer(path) as handle:
        handle.write(text)
    return path


# "files" restricts replacement to regular files and links. "never" requires a new name.
_Overwrite = Literal["always", "files", "never"]


def _target_mode(path: Path, *, files_only: bool) -> int | None:
    try:
        mode = path.lstat().st_mode
    except FileNotFoundError:
        return None
    if stat.S_ISLNK(mode):
        return 0o644
    if files_only and not stat.S_ISREG(mode):
        raise MSSPackError(f"Refusing to replace {path}: expected a regular file or symlink.")
    return mode & 0o777


def replaceable_file_exists(path: Path) -> bool:
    """Count links, including dangling ones, and reject directories and special files."""
    return _target_mode(path, files_only=True) is not None


def _link_or_copy_exclusive(temporary: Path, path: Path) -> None:
    """Publish a finished file without replacing an entry created after preflight."""
    try:
        path.hardlink_to(temporary)
        return
    except NotImplementedError:
        pass
    except OSError as exc:
        # Linux can report EPERM, Windows ERROR_INVALID_FUNCTION or ERROR_NOT_SUPPORTED.
        if (
            exc.errno not in (errno.EPERM, errno.ENOSYS, errno.ENOTSUP, errno.EOPNOTSUPP)
            and getattr(exc, "winerror", None) not in (1, 50)
        ):
            raise

    # Exclusive creation still protects the name, but readers can see the copy in progress.
    created = None
    try:
        with temporary.open("rb") as source, path.open("xb") as destination:
            created = os.fstat(destination.fileno())
            shutil.copyfileobj(source, destination)
            destination.flush()
            os.fsync(destination.fileno())
    except BaseException:
        # The name may have been replaced while we were writing.
        if created is not None and created.st_ino:
            with suppress(FileNotFoundError):
                if os.path.samestat(created, path.lstat()):
                    path.unlink()
        raise


def _publish_temporary_file(temporary: Path, path: Path, *, overwrite: _Overwrite) -> None:
    if overwrite == "never":
        temporary.chmod(0o644)
        try:
            _link_or_copy_exclusive(temporary, path)
        except FileExistsError as exc:
            raise MSSPackError(f"Refusing to overwrite existing file: {path}") from exc
        temporary.unlink()
        return

    # A target can change between preflight and publication.
    mode = _target_mode(path, files_only=overwrite == "files")
    temporary.chmod(0o644 if mode is None else mode)
    os.replace(temporary, path)


@contextmanager
def atomic_text_writer(path: Path, *, overwrite: _Overwrite = "always") -> Iterator[TextIO]:
    """Write text to a sibling temporary file and publish the target on success."""
    ensure_dir(path.parent)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
        text=True,
    )
    temporary_path = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            yield handle
            handle.flush()
            os.fsync(handle.fileno())
        _publish_temporary_file(temporary_path, path, overwrite=overwrite)
    except BaseException:
        temporary_path.unlink(missing_ok=True)
        raise


@contextmanager
def atomic_binary_writer(path: Path, *, overwrite: _Overwrite = "always") -> Iterator[BinaryIO]:
    """Write bytes to a sibling temporary file and publish the target on success."""
    ensure_dir(path.parent)
    descriptor, temporary_name = tempfile.mkstemp(
        prefix=f".{path.name}.",
        suffix=".tmp",
        dir=path.parent,
    )
    temporary_path = Path(temporary_name)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            yield handle
            handle.flush()
            os.fsync(handle.fileno())
        _publish_temporary_file(temporary_path, path, overwrite=overwrite)
    except BaseException:
        temporary_path.unlink(missing_ok=True)
        raise


@contextmanager
def atomic_gzip_writer(path: Path, *, overwrite: _Overwrite = "files") -> Iterator[gzip.GzipFile]:
    """Close the gzip stream before publishing, omitting the temp name and timestamp."""
    check_gzip_path(path)
    _target_mode(path, files_only=True)
    with atomic_binary_writer(path, overwrite=overwrite) as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=6) as stream:
            yield stream
        check_gzip_path(path)


def which(command: str) -> str | None:
    resolved = shutil.which(command)
    if resolved:
        return resolved

    if "/" not in command:
        for base in (Path(sys.executable).parent, Path(sys.executable).resolve().parent):
            sibling = base / command
            if sibling.is_file() and os.access(sibling, os.X_OK):
                return str(sibling)

    return None
