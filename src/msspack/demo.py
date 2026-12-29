from __future__ import annotations

import importlib.resources
from pathlib import Path

from .utils import (
    MSSPackError,
    atomic_binary_writer,
    expand_user_path,
    replaceable_file_exists,
    resolve_path,
)

DEMO_FILENAMES = (
    "README.md",
    "annotation.gff3",
    "config.functional.toml",
    "config.toml",
    "expected-summary.json",
    "genome.fa",
    "reference.faa",
    "review.toml",
)


def write_demo_dataset(output: str | Path, *, force: bool = False) -> Path:
    destination = expand_user_path(output)
    if (destination.exists() or destination.is_symlink()) and not destination.is_dir():
        raise MSSPackError(f"Demo output exists and is not a directory: {destination}")
    destination = resolve_path(destination)

    conflicts = [name for name in DEMO_FILENAMES if replaceable_file_exists(destination / name)]
    if conflicts and not force:
        raise MSSPackError(
            f"Refusing to overwrite demo files in {destination}: {', '.join(conflicts)}. "
            "Pass --force to replace the bundled files."
        )

    source_root = importlib.resources.files("msspack").joinpath("demo_data")
    contents = {}
    for filename in DEMO_FILENAMES:
        source = source_root.joinpath(filename)
        if not source.is_file():
            raise MSSPackError(f"Bundled demo file is missing: {filename}")
        contents[filename] = source.read_bytes()

    for filename, data in contents.items():
        path = destination / filename
        with atomic_binary_writer(path, overwrite="files" if force else "never") as handle:
            handle.write(data)
    return destination


__all__ = ["DEMO_FILENAMES", "write_demo_dataset"]
