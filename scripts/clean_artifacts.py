#!/usr/bin/env python3

from __future__ import annotations

import argparse
import fnmatch
import os
import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
ROOT_DIRECTORIES = {
    "build",
    "dist",
    ".mypy_cache",
    ".ruff_cache",
    ".pytest_cache",
    ".cache-test",
    "busco_downloads",
}


def _targets() -> list[tuple[Path, bool]]:
    """Plan removals without following links or descending into virtual environments."""
    directories: set[Path] = set()
    unlink: set[Path] = set()
    for base, dirs, files in os.walk(ROOT, followlinks=False):
        parent = Path(base)
        if parent.name in {".venv", "venv"} or "pyvenv.cfg" in files:
            dirs.clear()
            # An environment can be inside a previously discovered build directory.
            directories.discard(parent)
            directories.difference_update(parent.parents)
            continue

        names = dirs + files
        directory_names = {"__pycache__"}
        if parent == ROOT:
            directory_names.update(ROOT_DIRECTORIES)
            for name in fnmatch.filter(names, "busco_*.log"):
                path = parent / name
                if path.is_symlink() or path.is_file():
                    unlink.add(path)
        elif parent == ROOT / "src":
            directory_names.update(fnmatch.filter(names, "*.egg-info"))

        for name in directory_names.intersection(names):
            path = parent / name
            if path.is_symlink():
                unlink.add(path)
            elif path.is_dir():
                directories.add(path)

    return [
        (path, path in directories)
        for path in sorted(directories | unlink)
        if directories.isdisjoint(path.parents)
    ]


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Remove repo-local build, cache, and BUSCO artifact files."
    )
    parser.add_argument("--dry-run", action="store_true", help="show what would be removed")
    args = parser.parse_args()

    targets = _targets()
    if not targets:
        print("nothing to remove")
        return 0

    for path, recursive in targets:
        if not args.dry_run:
            if recursive:
                shutil.rmtree(path)
            else:
                path.unlink(missing_ok=True)
        print(path.relative_to(ROOT))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
