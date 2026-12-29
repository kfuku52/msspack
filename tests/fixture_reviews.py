"""Private minimal_pack copies and pre-reviewed synthetic variants."""
import json
import shutil
import tempfile
from pathlib import Path
from unittest import TestCase


def include_fixture_variants(base: Path) -> None:
    config = base / "config.toml"
    variants = (base / "variant-reviews.txt").read_text(encoding="utf-8")
    config.write_text(config.read_text().replace("[inputs]", variants + "\n[inputs]"), encoding="utf-8")
    with (base / "review.toml").open("a", encoding="utf-8") as output:
        output.write(variants)


def copy_review_fixture(case: TestCase, *, approvals: bool = True) -> Path:
    base = Path(case.enterContext(tempfile.TemporaryDirectory())).resolve()
    shutil.copytree(Path(__file__).parent / "fixtures/minimal_pack", base, dirs_exist_ok=True)
    if not approvals:
        config = base / "config.toml"
        project, rest = config.read_text().split("[project.approvals]")
        config.write_text(project + "[inputs]" + rest.split("[inputs]")[1])
    return base


def cached_report(root: Path) -> Path:
    stages = json.loads((root / "build-manifest.json").read_text())["stages"]
    [report] = next(stage["outputs"] for stage in stages if stage["name"] == "18.review-submission")
    return Path(report)
