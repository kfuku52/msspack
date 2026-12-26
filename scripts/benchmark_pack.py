#!/usr/bin/env python3
from __future__ import annotations

import argparse
import json
import shutil
import stat
import statistics
import sys
import tempfile
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from msspack.config import WriterConfig, writing_config  # noqa: E402
from msspack.execution import SYSTEM_ALIASES, check_force_path  # noqa: E402
from msspack.output_state import output_directory_lock  # noqa: E402
from msspack.pipeline import run_pipeline  # noqa: E402
from msspack.utils import MSSPackError, atomic_text_writer  # noqa: E402


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Benchmark msspack pack runs against a config file.",
    )
    parser.add_argument("--config", required=True, help="Path to msspack TOML config")
    parser.add_argument(
        "--repeats",
        type=int,
        default=3,
        help="Number of timed runs to execute",
    )
    parser.add_argument(
        "--no-validate",
        action="store_true",
        help="Skip Parser/transChecker during the benchmark",
    )
    parser.add_argument(
        "--clean-first",
        action="store_true",
        help="Clear the configured output directory before the first run",
    )
    parser.add_argument(
        "--clean-between-runs",
        action="store_true",
        help="Clear the configured output directory before every timed run",
    )
    parser.add_argument(
        "--json-out",
        help="JSON summary file outside project outputs, inputs and caches",
    )
    return parser


def _check_file(path: Path, purpose: str) -> None:
    # Check the original spelling, including dangling parents and standard macOS aliases.
    try:
        check_force_path(path)
    except MSSPackError:
        raise ValueError(f"Refusing {purpose} through a symlink: {path}") from None
    try:
        info = path.lstat()
    except FileNotFoundError:
        # Non-strict resolution can skip a missing component in "missing/../link".
        if any(part.name == ".." and not part.is_dir() for part in (path, *path.parents)):
            raise ValueError(f"Invalid parent directory for {purpose}: {path}") from None
        return
    except NotADirectoryError:
        raise ValueError(f"Invalid parent directory for {purpose}: {path}") from None
    if not stat.S_ISREG(info.st_mode) or info.st_nlink != 1:
        raise ValueError(f"Expected a regular file without links for {purpose}: {path}")


def _protected_paths(writer: WriterConfig) -> tuple[Path, ...]:
    config = writer.config
    annotation = config.functional_annotation
    local_resources = [
        config.inputs.fasta, config.inputs.gff,
        annotation.swissprot_fasta, annotation.uniref90_fasta, annotation.reference_proteins,
        annotation.pfam_hmm, annotation.cdd_database, annotation.cdd_data_dir,
        *(source for item in config.organelles
          for source in (item.fasta, item.gff, item.genbank, item.assessment_json)),
    ]
    return (
        writer.source, writer.path, config.database_dir, config.busco_database_dir, config.cache_dir,
        *(config.base_dir / Path(source).expanduser() for source in local_resources
          if source.strip()),
    )


def _contains(root: Path, path: Path) -> bool:
    if path.is_relative_to(root):
        return True
    # Use file identity for case aliases. Future macOS outputs have no inode yet.
    if not root.exists():
        return sys.platform == "darwin" and Path(str(path).casefold()).is_relative_to(
            Path(str(root).casefold())
        )
    return any(part.exists() and part.samefile(root) for part in (path, *path.parents))


def _overlaps(target: Path, resource: Path) -> bool:
    # Preserve both the configured entry and its target when an input is a link.
    resolved = resource.resolve()
    return _contains(target, resource) or _contains(target, resolved) or _contains(resolved, target)


def _check_json_out(writer: WriterConfig, path: Path) -> Path:
    _check_file(path, "--json-out")
    target = path.resolve()
    for protected in (writer.root, *_protected_paths(writer)):
        if _overlaps(target, protected):
            raise ValueError(f"Refusing --json-out {path}: overlaps protected path {protected}")
    return target


def remove_output_dir(config_path: Path) -> None:
    with writing_config(config_path) as writer:
        config = writer.config
        output = config.project.output_dir
        path = Path(output).expanduser() if output else Path("build") / config.project.name
        lock = config.base_dir / path / ".msspack-output.lock"
        _check_file(lock, "benchmark cleanup")
        root = writer.root
        protected_dirs = (
            Path.home().resolve(), Path(tempfile.gettempdir()).resolve(),
            REPO_ROOT, config.base_dir, *SYSTEM_ALIASES.values(),
        )
        if root == Path(root.anchor) or any(_contains(root, item) for item in protected_dirs):
            raise ValueError(f"Refusing to remove protected output directory: {root}")
        for resource in _protected_paths(writer):
            if _overlaps(root, resource):
                raise ValueError(f"Refusing to clear {root}: overlaps protected path {resource}")
        if not root.exists():
            return
        with output_directory_lock(root):
            writer.check()
            # Keep the locked inode in place so other writers cannot acquire a new lock.
            for child in root.iterdir():
                if child.name.casefold() == lock.name:
                    continue
                if not child.is_symlink() and child.is_dir():
                    shutil.rmtree(child)
                else:
                    child.unlink()


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    if args.repeats <= 0:
        raise ValueError("--repeats must be greater than zero")
    with writing_config(args.config) as writer:
        return _benchmark(args, writer)


def _benchmark(args: argparse.Namespace, writer: WriterConfig) -> int:
    json_out = Path(args.json_out).expanduser().absolute() if args.json_out else None
    if json_out:
        _check_json_out(writer, json_out)

    runs: list[float] = []
    for run_index in range(args.repeats):
        if args.clean_between_runs or (run_index == 0 and args.clean_first):
            remove_output_dir(writer.source)
        started = time.perf_counter()
        run_pipeline(writer.source, validate=not args.no_validate)
        elapsed = time.perf_counter() - started
        writer.check()
        runs.append(elapsed)
        print(f"run {run_index + 1}: {elapsed:.3f}s")

    summary = {
        "config": str(writer.path),
        "repeats": args.repeats,
        "validate": not args.no_validate,
        "clean_first": args.clean_first,
        "clean_between_runs": args.clean_between_runs,
        "runs_seconds": runs,
        "min_seconds": min(runs),
        "max_seconds": max(runs),
        "mean_seconds": statistics.mean(runs),
        "median_seconds": statistics.median(runs),
    }
    rendered = json.dumps(summary, indent=2, sort_keys=True)
    print(rendered)

    if json_out:
        writer.check()
        output_path = _check_json_out(writer, json_out)
        with atomic_text_writer(output_path, overwrite="files") as handle:
            handle.write(rendered + "\n")
        print(f"wrote {output_path}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
