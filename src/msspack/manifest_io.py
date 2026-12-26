"""JSON state shared by project writers and disposable cache records."""
from __future__ import annotations

import json
import math
import os
import stat
from pathlib import Path
from typing import Any

from .utils import MSSPackError, unique_json_object, write_text


def _finite_float(value: str) -> float:
    # Both explicit Infinity/NaN and ordinary exponents like 1e9999 can be non-finite.
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("JSON numbers must be finite")
    return number


def _require_regular(info: os.stat_result, *, single_link: bool) -> None:
    if not stat.S_ISREG(info.st_mode):
        raise ValueError("Expected a regular file")
    if single_link and info.st_nlink != 1:
        raise ValueError("Expected a file without other hard links")


def _read_object(path: Path, *, single_link: bool = False) -> dict[str, Any] | None:
    def opener(name: str, flags: int) -> int:
        if single_link:
            flags |= getattr(os, "O_NOFOLLOW", 0)
        return os.open(name, flags | getattr(os, "O_NONBLOCK", 0))

    try:
        info = path.stat(follow_symlinks=not single_link)
    except FileNotFoundError:
        if path.is_symlink():
            raise ValueError("Dangling symbolic link") from None
        return None
    _require_regular(info, single_link=single_link)
    # A pipe could replace the file between stat and open.
    with open(path, encoding="utf-8", opener=opener) as handle:
        _require_regular(os.fstat(handle.fileno()), single_link=single_link)
        payload = json.load(
            handle, object_pairs_hook=unique_json_object,
            parse_float=_finite_float, parse_constant=_finite_float,
        )
    if not isinstance(payload, dict):
        raise ValueError("Expected a JSON object")
    return payload


def read_json_object(
    path: Path, *, description: str, single_link: bool = False,
) -> dict[str, Any] | None:
    """Return None only for a missing file. single_link also rejects symlinks and hard links."""
    try:
        return _read_object(path, single_link=single_link)
    except (OSError, ValueError, RecursionError) as exc:
        raise MSSPackError(f"Invalid {description} JSON: {path}: {exc}") from exc


def read_cached_object(path: Path) -> dict[str, object] | None:
    """Unreadable stage records and generation stamps cannot establish reuse."""
    try:
        return _read_object(path)
    except (OSError, ValueError, RecursionError):
        return None


def read_build_manifest(path: Path, *, required: bool = False) -> dict[str, Any]:
    """Only a missing manifest can be initialized as an empty object."""
    try:
        payload = _read_object(path)
    except OSError as exc:
        raise MSSPackError(f"Cannot read build manifest {path}: {exc}") from exc
    except (ValueError, RecursionError) as exc:
        raise MSSPackError(
            f"Invalid build manifest {path}: {exc}. Restore a valid UTF-8 JSON object "
            "or move the file aside and rerun the command."
        ) from exc
    if payload is not None:
        return payload
    if required:
        raise MSSPackError(f"Build manifest not found: {path}. Run 'msspack pack' first.")
    return {}


def write_build_manifest(path: Path, payload: dict[str, Any]) -> Path:
    try:
        text = json.dumps(payload, indent=2, sort_keys=True, allow_nan=False)
    except (TypeError, ValueError, RecursionError) as exc:
        raise MSSPackError(f"Cannot write build manifest {path}: {exc}") from exc
    return write_text(path, text + "\n")
