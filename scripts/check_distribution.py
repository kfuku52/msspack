#!/usr/bin/env python3

from __future__ import annotations

import argparse
import stat
import tarfile
import zipfile
import zlib
from pathlib import Path

_ROOT = Path(__file__).resolve().parents[1]
_LICENSE_FILES = ("LICENSE", "THIRD_PARTY_NOTICES.md")
# Keep these guarantees even when scripts are copied without the source tree.
_PACKAGE_FILES = (
    "msspack/__init__.py",
    "msspack/annotation_consistency.py",
    "msspack/annotation_consistency_plots.py",
    "msspack/annotation_taxonomy.py",
    "msspack/cli.py",
    "msspack/database_lock.py",
    "msspack/databases.py",
    "msspack/demo_data/README.md",
    "msspack/demo_data/annotation.gff3",
    "msspack/demo_data/config.functional.toml",
    "msspack/demo_data/config.toml",
    "msspack/demo_data/expected-summary.json",
    "msspack/demo_data/genome.fa",
    "msspack/demo_data/reference.faa",
    "msspack/demo_data/review.toml",
    "msspack/functional_annotation.py",
    "msspack/output_state.py",
    "msspack/product_names.py",
    "msspack/py.typed",
    "msspack/submission_update.py",
    "msspack/templates/msspack.example.toml",
    "msspack/transcript_models.py",
    "msspack/workflow.py",
)
_SDIST_FILES = (
    "CHANGELOG.md",
    "CONTRIBUTING.md",
    "README.md",
    "RELEASE.md",
    "docs/annotation-updates.md",
    "docs/execution-integrity.md",
    "docs/assets/msspack-header.png",
    "docs/assets/sample-busco-cds-comparison.svg",
    "docs/assets/sample-pipeline-gene-flow.sankey.pdf",
    "docs/assets/sample-pipeline-gene-flow.sankey.svg",
    "examples/msspack.example.toml",
    "pyproject.toml",
    "scripts/check_distribution.py",
    "tests/test_annotation_consistency.py",
    "tests/test_annotation_taxonomy.py",
    "tests/test_database_lock.py",
    "tests/test_databases.py",
    "tests/test_functional_annotation.py",
    "tests/test_product_names.py",
    "tests/test_workflow.py",
    "tests/test_submission_update.py",
    "tests/test_audit_regressions.py",
    "tests/fixtures/minimal_pack/benchmark-reviews.toml",
    "tests/fixtures/minimal_pack/busco-reviews.toml",
    "tests/fixtures/minimal_pack/config.toml",
    "tests/fixtures/minimal_pack/expected.ann.txt",
    "tests/fixtures/minimal_pack/expected.fasta",
    "tests/fixtures/minimal_pack/input.fa",
    "tests/fixtures/minimal_pack/input.gff3",
    "tests/fixtures/minimal_pack/review.toml",
    "tests/fixtures/minimal_pack/variant-reviews.txt",
)


def _required_files(root: Path, explicit: tuple[str, ...], *directories: str) -> list[str]:
    files = set(explicit)
    for directory in directories:
        for module in (root / directory).rglob("*.py"):
            if module.is_file():
                files.add(module.relative_to(root).as_posix())
    return sorted(files)


# ZIP and tar lookups use the last member with a given name, even if it's a link.
def _wheel_members(path: Path) -> dict[str, bool]:
    with zipfile.ZipFile(path) as archive:
        # Some ZIP writers store permissions without Unix file type bits.
        return {
            entry.orig_filename: (
                not entry.is_dir()
                and not entry.external_attr & stat.FILE_ATTRIBUTE_DIRECTORY
                and stat.S_IFMT(entry.external_attr >> 16) in (0, stat.S_IFREG)
            )
            for entry in archive.infolist()
        }


def _sdist_members(path: Path) -> dict[str, bool]:
    with tarfile.open(path, "r:gz") as archive:
        return {entry.name: entry.isfile() for entry in archive}


def verify_distribution(path: Path) -> None:
    if path.suffix == ".whl":
        # The optional build tag and compatibility tags aren't part of dist-info.
        fields = path.stem.split("-")
        if len(fields) < 2 or fields[0] != "msspack" or not fields[1]:
            raise ValueError(f"Invalid msspack wheel name: {path}")
        licenses = f"msspack-{fields[1]}.dist-info/licenses"
        members = _wheel_members(path)
        required = [f"{licenses}/{name}" for name in _LICENSE_FILES]
        package_prefix = ""
    elif path.name.endswith(".tar.gz"):
        root = path.name.removesuffix(".tar.gz")
        if not root.startswith("msspack-") or root == "msspack-":
            raise ValueError(f"Invalid msspack sdist name: {path}")
        members = _sdist_members(path)
        sdist_files = _required_files(_ROOT, _SDIST_FILES, "tests", "scripts")
        required = [f"{root}/{name}" for name in (*_LICENSE_FILES, *sdist_files)]
        package_prefix = f"{root}/src/"
    else:
        raise ValueError(f"Unsupported distribution file: {path}")
    package_files = _required_files(_ROOT / "src", _PACKAGE_FILES, "msspack")
    required.extend(package_prefix + name for name in package_files)
    missing = [name for name in required if not members.get(name)]
    if missing:
        raise ValueError(f"{path} is missing required files: {', '.join(missing)}")


def main() -> int:
    parser = argparse.ArgumentParser(description="Verify built msspack distributions")
    parser.add_argument("paths", nargs="*", type=Path, help="wheel/sdist files")
    args = parser.parse_args()
    paths = args.paths or sorted(Path("dist").glob("msspack-*"))
    if not paths:
        raise SystemExit("error: No distribution files were found matching dist/msspack-*")
    for path in paths:
        try:
            verify_distribution(path)
        except ValueError as exc:
            raise SystemExit(f"error: {exc}") from None
        except (OSError, EOFError, tarfile.TarError, zipfile.BadZipFile, zlib.error) as exc:
            reason = exc.strerror if isinstance(exc, OSError) and exc.strerror else str(exc)
            raise SystemExit(f"error: cannot read {path}: {reason}") from None
        print(f"verified {path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
