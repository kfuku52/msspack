import csv
import hashlib
import importlib.resources
import io
import json
import os
import runpy
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import unittest
import zipfile
from contextlib import chdir, redirect_stderr, redirect_stdout
from dataclasses import replace
from pathlib import Path
from unittest.mock import Mock, patch

from msspack.databases import collect_database_status
from msspack.pipeline import PipelineOutputs, run_pipeline
from msspack.submission_review import submission_warnings
from msspack.utils import MSSPackError, file_digest, try_file_lock
from msspack.workflow import database_directory_override

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


class DistributionTests(unittest.TestCase):
    def setUp(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        scripts = root / "scripts"
        scripts.mkdir()
        self.script = shutil.copy(SCRIPTS / "check_distribution.py", scripts)
        checker = runpy.run_path(str(self.script))
        self.verify = checker["verify_distribution"]
        self.package_files = set(checker["_PACKAGE_FILES"])
        self.sdist_files = checker["_SDIST_FILES"]
        self.wheel = root / "msspack-0.3.0-py3-none-any.whl"
        self.sdist = root / "msspack-0.3.0.tar.gz"

    def _write_wheel(self, omit: str = "", extra: str | zipfile.ZipInfo | None = None) -> None:
        with zipfile.ZipFile(self.wheel, "w") as archive:
            for name in (
                *sorted(self.package_files),
                "msspack-0.3.0.dist-info/licenses/LICENSE",
                "msspack-0.3.0.dist-info/licenses/THIRD_PARTY_NOTICES.md",
            ):
                if name != omit:
                    archive.writestr(name, b"")
            if extra is not None:
                archive.writestr(extra, b"target")

    def _write_sdist(self, omit: str = "", extra: tarfile.TarInfo | None = None) -> None:
        with tarfile.open(self.sdist, "w:gz") as archive:
            package = (f"src/{name}" for name in sorted(self.package_files))
            for name in ("LICENSE", "THIRD_PARTY_NOTICES.md", *self.sdist_files, *package):
                if name != omit:
                    archive.addfile(tarfile.TarInfo(f"msspack-0.3.0/{name}"))
            if extra is not None:
                archive.addfile(extra)

    def test_setuptools_layouts(self) -> None:
        self._write_wheel()
        self._write_sdist()
        self.verify(self.wheel)
        self.verify(self.sdist)

    def test_standalone_checker_requires_sdist_metadata_and_explicit_sources(self) -> None:
        for name in (
            "pyproject.toml",
            "README.md",
            "scripts/check_distribution.py",
            "tests/test_workflow.py",
            "tests/fixtures/minimal_pack/busco-reviews.toml",
        ):
            with self.subTest(name=name):
                self._write_sdist(omit=name)
                with self.assertRaisesRegex(ValueError, f"msspack-0.3.0/{name}"):
                    self.verify(self.sdist)

    def test_only_sdist_requires_checkout_tests_and_scripts(self) -> None:
        modules = (
            "tests/test_cli.py",
            "tests/test_scripts.py",
            "tests/test_report.py",
            "tests/support/helper.py",
            "scripts/benchmark_followup.py",
            "scripts/benchmark_pack.py",
            "scripts/clean_artifacts.py",
            "scripts/nested/future.py",
        )
        for name in modules:
            source = self.sdist.parent / name
            source.parent.mkdir(parents=True, exist_ok=True)
            source.write_text("raise AssertionError('must not import')\n")
        self.sdist_files = (*self.sdist_files, *modules)
        self._write_wheel()
        self._write_sdist()
        self.verify(self.wheel)
        self.verify(self.sdist)
        for name in modules:
            with self.subTest(name=name):
                self._write_sdist(omit=name)
                with self.assertRaisesRegex(ValueError, f"msspack-0.3.0/{name}"):
                    self.verify(self.sdist)

    def test_distribution_cli_reports_failures_without_tracebacks(self) -> None:
        self._write_sdist(omit="README.md")
        self.wheel.write_bytes(b"bad zip")
        corrupt = self.sdist.with_name("msspack-1.tar.gz")
        corrupt.write_bytes(b"bad gzip")
        for args, expected in (
            ([], "dist/msspack-*"),
            (["invalid.whl"], "Invalid msspack wheel name"),
            (["msspack-missing.tar.gz"], "msspack-missing.tar.gz"),
            ([self.sdist], "msspack-0.3.0/README.md"),
            ([self.wheel], self.wheel.name),
            ([corrupt], corrupt.name),
        ):
            with self.subTest(args=args):
                result = subprocess.run(
                    [sys.executable, self.script, *args],
                    cwd=self.sdist.parent,
                    capture_output=True,
                    text=True,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(expected, result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertEqual(result.stdout, "")

    def test_both_layouts_require_source_modules_and_runtime_files(self) -> None:
        modules = (
            "msspack/__init__.py",
            "msspack/cli.py",
            "msspack/report_html.py",
            "msspack/mss_converter/render.py",
            "msspack/new_package/future.py",
        )
        for name in modules:
            source = self.wheel.parent / "src" / name
            source.parent.mkdir(parents=True, exist_ok=True)
            source.write_text("raise AssertionError('must not import')\n")
        self.package_files.update(modules)
        self._write_wheel()
        self._write_sdist()
        self.verify(self.wheel)
        self.verify(self.sdist)

        for name in (
            *modules,
            "msspack/submission_update.py",
            "msspack/py.typed",
            "msspack/templates/msspack.example.toml",
            "msspack/demo_data/config.toml",
            "msspack/demo_data/review.toml",
        ):
            with self.subTest(wheel=name):
                self._write_wheel(omit=name)
                with self.assertRaisesRegex(ValueError, name):
                    self.verify(self.wheel)
            with self.subTest(sdist=name):
                self._write_sdist(omit=f"src/{name}")
                with self.assertRaisesRegex(ValueError, f"msspack-0.3.0/src/{name}"):
                    self.verify(self.sdist)

    def test_later_link_cannot_replace_a_required_file(self) -> None:
        link = zipfile.ZipInfo("msspack/py.typed")
        link.create_system = 3
        link.external_attr = stat.S_IFLNK << 16
        with self.assertWarnsRegex(UserWarning, "Duplicate name"):
            self._write_wheel(extra=link)
        alias = tarfile.TarInfo("msspack-0.3.0/LICENSE")
        alias.type = tarfile.SYMTYPE
        alias.linkname = "THIRD_PARTY_NOTICES.md"
        self._write_sdist(extra=alias)
        for path, required in ((self.wheel, "msspack/py.typed"), (self.sdist, "LICENSE")):
            with self.subTest(path=path), self.assertRaisesRegex(ValueError, required):
                self.verify(path)

    def test_wheel_requires_package_and_license_paths(self) -> None:
        module = "msspack/workflow.py"
        license_path = "msspack-0.3.0.dist-info/licenses/LICENSE"
        for required, misplaced in (
            (module, "src/" + module),
            (module, "../" + module),
            (license_path, "LICENSE"),
            (license_path, "msspack-0.4.0.dist-info/licenses/LICENSE"),
            (license_path, "other/" + license_path),
        ):
            with self.subTest(misplaced=misplaced):
                self._write_wheel(required, misplaced)
                with self.assertRaisesRegex(ValueError, Path(required).name):
                    self.verify(self.wheel)

    def test_wheel_requires_regular_files(self) -> None:
        for mode, flags in ((stat.S_IFLNK, 0), (stat.S_IFDIR, 0), (0, stat.FILE_ATTRIBUTE_DIRECTORY)):
            with self.subTest(mode=mode, flags=flags):
                entry = zipfile.ZipInfo("msspack/py.typed")
                entry.create_system = 3
                entry.external_attr = (mode << 16) | flags
                self._write_wheel(entry.filename, entry)
                with self.assertRaisesRegex(ValueError, "msspack/py.typed"):
                    self.verify(self.wheel)

    def test_distribution_check_requires_sdist_test_data(self) -> None:
        required = "tests/fixtures/minimal_pack/config.toml"
        for prefix in (None, "", "other-0.3.0/", "msspack-0.3.0/extra/", "msspack-0.3.0/../"):
            with self.subTest(prefix=prefix):
                extra = tarfile.TarInfo(prefix + required) if prefix is not None else None
                self._write_sdist(required, extra)
                with self.assertRaisesRegex(ValueError, required):
                    self.verify(self.sdist)

    def test_sdist_requires_regular_files(self) -> None:
        for kind in (tarfile.DIRTYPE, tarfile.SYMTYPE, tarfile.LNKTYPE, tarfile.FIFOTYPE):
            with self.subTest(kind=kind):
                entry = tarfile.TarInfo("msspack-0.3.0/LICENSE")
                entry.type = kind
                entry.linkname = "THIRD_PARTY_NOTICES.md"
                self._write_sdist("LICENSE", entry)
                with self.assertRaisesRegex(ValueError, "LICENSE"):
                    self.verify(self.sdist)


class CleanupTests(unittest.TestCase):
    def setUp(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.root = base / "repo"
        scripts = self.root / "scripts"
        scripts.mkdir(parents=True)
        script = shutil.copy(SCRIPTS / "clean_artifacts.py", scripts)
        self.main = runpy.run_path(str(script))["main"]

    def _clean(self, *args: str) -> list[str]:
        output = io.StringIO()
        with patch("sys.argv", ["clean_artifacts.py", *args]), redirect_stdout(output):
            self.assertEqual(self.main(), 0)
        return output.getvalue().splitlines()

    def test_cleanup_unlinks_artifact_alias_without_removing_its_target(self) -> None:
        keep = self.root.parent / "data"
        keep.mkdir()
        (keep / "keep").write_text("input")
        (keep / "other.egg-info").mkdir()
        (keep / "__pycache__").mkdir()
        (self.root / "src").symlink_to(keep, target_is_directory=True)
        (self.root / "build").symlink_to(keep, target_is_directory=True)
        (self.root / "dist").symlink_to(keep / "missing")
        (self.root / "busco_run.log").symlink_to(keep / "keep")
        aliases = ["build", "dist", "busco_run.log"]
        self.assertCountEqual(self._clean("--dry-run"), aliases)
        self.assertCountEqual(self._clean(), aliases)
        for name in aliases:
            self.assertFalse((self.root / name).is_symlink())
        self.assertTrue((self.root / "src").is_symlink())
        self.assertEqual((keep / "keep").read_text(), "input")
        self.assertTrue((keep / "other.egg-info").is_dir())
        self.assertTrue((keep / "__pycache__").is_dir())

    def test_wrong_artifact_types_survive_cleanup(self) -> None:
        for name in ("build", "src/data.egg-info", "src/__pycache__", "busco_run.log/keep"):
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("input")
            with self.subTest(name=name):
                preview = self._clean("--dry-run")
                removed = self._clean()
                self.assertTrue(path.is_file())
                self.assertEqual(preview, ["nothing to remove"])
                self.assertEqual(removed, preview)

    def test_virtual_environments_survive_recursive_cleanup(self) -> None:
        for name in (".venv", "tools/.venv", "venv", "tools/custom", "build/env", "dist"):
            env = self.root / name
            cache = env / "lib/__pycache__"
            cache.mkdir(parents=True)
            if env.name not in {".venv", "venv"}:
                (env / "pyvenv.cfg").touch()
            with self.subTest(name=name):
                preview = self._clean("--dry-run")
                removed = self._clean()
                self.assertTrue(cache.is_dir())
                self.assertEqual(preview, ["nothing to remove"])
                self.assertEqual(removed, preview)

    def test_preview_and_cleanup_report_only_outermost_artifacts(self) -> None:
        directories = ["build", "busco_downloads", "src/pkg.egg-info", "src/pkg/__pycache__"]
        for name in directories:
            (self.root / name / "nested/__pycache__").mkdir(parents=True)
        log = self.root / "busco_run.log"
        log.touch()
        preview = self._clean("--dry-run")
        self.assertTrue(log.is_file())
        for name in directories:
            self.assertTrue((self.root / name / "nested/__pycache__").is_dir())
        self.assertEqual(self._clean(), preview)
        self.assertCountEqual(preview, [*directories, log.name])
        self.assertFalse(log.exists())
        for name in directories:
            self.assertFalse((self.root / name).exists())
        self.assertEqual(self._clean(), ["nothing to remove"])


class SyntheticBenchmarkTests(unittest.TestCase):
    cases = (
        ("benchmark_sequence_hotspots.py", "pack"),
        ("benchmark_followup.py", "pack"),
        ("benchmark_followup.py", "workflow"),
    )

    def setUp(self) -> None:
        self.caller = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.enterContext(patch.dict(os.environ, MSSPACK_DB_DIR=str(self.caller)))

    def _run(self, script: str, case: str, size: int = 2, exons: int | None = None) -> None:
        args = [str(SCRIPTS / script), "--case", case, "--size", str(size), "--repeats", "1"]
        if exons is not None:
            args.extend(["--exons", str(exons)])
        with (
            patch.object(sys, "path", sys.path.copy()),
            patch.object(sys, "argv", args),
            redirect_stdout(io.StringIO()) as stdout,
            redirect_stderr(io.StringIO()) as stderr,
        ):
            runpy.run_path(args[0], run_name="__main__")
        result = json.loads(stdout.getvalue())
        self.assertEqual((result["case"], result["warmups"], result["repeats"]), (case, 1, 1))
        self.assertEqual(len(result["seconds" if script == "benchmark_sequence_hotspots.py" else "wall_seconds"]), 1)
        self.assertRegex(result["output_sha256"], r"^[0-9a-f]{64}$")
        if case == "pack":
            count, checksum = {
                ("benchmark_sequence_hotspots.py", 2, None):
                    (3, "cb1cfc94126e3cc197187cfbee473121d93033a7a7136ff0bd6df117f76775bc"),
                ("benchmark_followup.py", 2, None):
                    (2, "9e0d8987972ec7045a53ea0ddc43d6b1a04698c7ffbd914304af08da2d816aa8"),
                ("benchmark_sequence_hotspots.py", 3, None):
                    (3, "ec116bac1f59cd2d2f6b0f42416d86b24e335740a0fa734742aa38e577a618fb"),
                ("benchmark_followup.py", 3, None):
                    (3, "38aa1c6a942806bb934e3954db108e31d6b4ef3f2d0a191ba19d4b39018e253c"),
                ("benchmark_followup.py", 3, 2):
                    (4, "c98335e7e0b19538c14801c54acd5001e07ce69ad25857726860adef257b4a5b"),
                ("benchmark_followup.py", 3, 1):
                    (7, "c897555c65bcbf9cf1fe0d9ad4196a9bb6cd3d8a5fbf599d9ed8c765a533c751"),
                ("benchmark_followup.py", 1, 10000):
                    (1, "891937c06bbaa15b156b8b298e9704e5b2cd6aab522d333732ef8f756b44bc6e"),
            }[script, size, exons]
            self.assertEqual(result["output_sha256"], checksum)
            self.assertEqual(stderr.getvalue().count(f"{count} approved, 0 unresolved"), 2)

    def test_submission_review_benchmark_preserves_original_bytes_and_ids(self) -> None:
        args = [str(SCRIPTS / "benchmark_submission_review.py"), "--entries", "1", "--repeats", "1"]
        with patch.object(sys, "argv", args), redirect_stdout(io.StringIO()) as stdout:
            runpy.run_path(args[0], run_name="__main__")
        result = json.loads(stdout.getvalue())
        self.assertEqual(result["warmups"], 1)
        self.assertEqual(len(result["wall"]), 1)
        self.assertEqual(len(result["cpu"]), 1)
        self.assertEqual(result["codes"], {"cds_product_review": 62, "mrna_cds_exact_match": 126,
                                           "mrna_cds_shared_end": 124, "redundant_intron": 1250})
        self.assertEqual(result["warnings"], 1562)
        self.assertEqual(result["ids_sha256"], "c315e99681dbd038f4d9ca689e05c603a3746bf94d908db8fad535cde50d43b9")
        # ANN, FASTA, ordered TSV, and approved decision record from the original review.
        self.assertEqual(result["sha256"], [
            "947a0f13ba8457e3ab4c68259a2885891cd611c6177d9a8139c948ca3b784d18",
            "04f8517936c016df9ad2ddf0fdb61fef6adbaad6535ef6de366036cc8f993572",
            "ae388dcd7c82b34ff516bd90b2ce59fcebff3c93652e13e3c7db84e1409e0a25",
            "feee6e815cbe0680f65865bbbc4f57062b1f314c4048508b809ed638d087129c",
        ])

    def test_pack_entry_points_use_exact_script_decisions(self) -> None:
        fixture = Path(__file__).parent / "fixtures/minimal_pack/benchmark-reviews.toml"
        approvals = tomllib.loads(fixture.read_text())["approvals"]
        demo = importlib.resources.files("msspack").joinpath("demo_data/config.toml")
        self.assertEqual(len(approvals), 5)
        self.assertTrue(approvals.keys().isdisjoint(tomllib.loads(demo.read_text())["project"]["approvals"]))
        supplied = {}
        for script, case in self.cases:
            if case == "pack":
                with self.subTest(script=script), patch("msspack.pipeline.run_pipeline", wraps=run_pipeline) as run:
                    self._run(script, case)
                    warmup, timed = run.call_args_list
                    decisions = warmup.kwargs["review_exceptions"]
                    self.assertEqual(decisions, timed.kwargs["review_exceptions"])
                    self.assertTrue(supplied.keys().isdisjoint(decisions))
                    supplied.update(decisions)
        self.assertEqual(supplied, approvals)

    def test_nondefault_pack_sizes_and_single_exon_models(self) -> None:
        self._run("benchmark_sequence_hotspots.py", "pack", size=3)
        for exons in (None, 2, 1):
            with self.subTest(exons=exons):
                self._run("benchmark_followup.py", "pack", size=3, exons=exons)

    def test_pack_reviews_long_joined_locations_in_warmup_and_timed_run(self) -> None:
        limit = csv.field_size_limit()
        expected = {
            "1e29e7318682a04cc8b9aeb329ffd452a6f0310819af7aedcb5a9d39e793db32":
                "MSSPACK_TEST_GENE_g0: The synthetic benchmark puts a UTR at only one end by design.",
        }
        with patch("msspack.pipeline.run_pipeline", wraps=run_pipeline) as run:
            self._run("benchmark_followup.py", "pack", size=1, exons=10000)
        self.assertEqual([call.kwargs["review_exceptions"] for call in run.call_args_list], [expected, expected])
        self.assertEqual(csv.field_size_limit(), limit)

    def test_synthetic_decisions_reject_changed_content_and_review_drift(self) -> None:
        def change_sequence(config, **kwargs):
            fasta = config.parent / "genome.fa"
            fasta.write_text(fasta.read_text().replace("AAA", "AAG", 1))
            return run_pipeline(config, **kwargs)

        def change_detail(*args, **kwargs):
            for row in submission_warnings(*args, **kwargs):
                yield (*row[:-1], row[-1] + " Changed detail.")

        def extra_occurrence(*args, **kwargs):
            rows = list(submission_warnings(*args, **kwargs))
            return [*rows, rows[-1]]

        def drop_findings(*args, **kwargs):
            self.assertEqual(len(list(submission_warnings(*args, **kwargs))), 3)
            return []

        for script, case in self.cases:
            if case != "pack":
                continue
            with self.subTest(script=script), patch("msspack.pipeline.run_pipeline", side_effect=change_sequence):
                with self.assertRaisesRegex(RuntimeError, "Synthetic pack review changed.*0 approved, 3 unresolved"):
                    self._run(script, case, size=3)
            with self.subTest(script=script), patch("msspack.submission_review.submission_warnings", change_detail):
                with self.assertRaisesRegex(RuntimeError, "Synthetic pack review changed.*0 approved, 3 unresolved"):
                    self._run(script, case, size=3)
            with self.subTest(script=script), patch("msspack.submission_review.submission_warnings", extra_occurrence):
                with self.assertRaisesRegex(RuntimeError, "Synthetic pack review changed.*3 approved, 1 unresolved"):
                    self._run(script, case, size=3)
            with self.subTest(script=script), patch("msspack.submission_review.submission_warnings", drop_findings):
                with self.assertRaisesRegex(RuntimeError, "Synthetic pack review changed.*0 approved, 0 unresolved"):
                    self._run(script, case, size=3)

    def test_warmup_and_repeat_use_private_databases(self) -> None:
        marker = self.caller / "manifest.json"
        marker.write_text("{}")
        observed = []

        def record_status(config):
            status = collect_database_status(config)
            observed.append((config, status.root))
            return status

        for script, case in self.cases:
            with self.subTest(script=script, case=case), patch(
                "msspack.pipeline.collect_database_status", side_effect=record_status,
            ):
                observed.clear()
                self._run(script, case)
                self.assertEqual(marker.read_text(), "{}")
                self.assertEqual(os.environ["MSSPACK_DB_DIR"], str(self.caller))
                self.assertEqual(len(observed), 2)
                for config, root in observed:
                    self.assertIn(config.base_dir, root.parents)
                    self.assertEqual(config.database_dir, self.caller)

    def test_failure_restores_caller_override(self) -> None:
        def fail(config):
            self.assertIn(config.base_dir, config.database_dir.parents)
            raise RuntimeError("injected")

        outer = self.caller / "outer"
        for script, case in self.cases:
            with (
                self.subTest(script=script, case=case),
                database_directory_override(str(outer)),
                patch("msspack.pipeline.collect_database_status", side_effect=fail) as status,
            ):
                with self.assertRaisesRegex(RuntimeError, "injected"):
                    self._run(script, case)
                config = status.call_args.args[0]
                self.assertEqual(config.database_dir, outer)
                self.assertEqual(os.environ["MSSPACK_DB_DIR"], str(self.caller))


class BenchmarkTests(unittest.TestCase):
    def setUp(self) -> None:
        self.enterContext(patch.dict(os.environ, MSSPACK_DB_DIR=""))
        # The standalone script prepends its sibling src directory.
        with patch.object(sys, "path", sys.path.copy()):
            script = runpy.run_path(str(SCRIPTS / "benchmark_pack.py"))
        self.main = script["main"]
        self.remove = script["remove_output_dir"]
        self.base = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.fixture = Path(__file__).parent / "fixtures/minimal_pack"
        for name in ("config.toml", "input.fa", "input.gff3"):
            shutil.copy(self.fixture / name, self.base)
        self.config = self.base / "config.toml"
        self.output = self.base / "build/Fixture"
        self.args = ["--config", str(self.config), "--no-validate", "--repeats", "2"]

    def test_defaults_show_stage_reuse_and_effective_validation_without_hashing(self) -> None:
        summary = self.base / "result.json"
        args = ["--config", str(self.config), "--json-out", str(summary)]
        digest = Mock(side_effect=AssertionError("unexpected benchmark output read"))
        with patch.dict(self.main.__globals__, file_digest=digest), redirect_stdout(io.StringIO()):
            self.assertEqual(self.main(args), 0)
        result = json.loads(summary.read_text())
        self.assertEqual(result["warmups"], 0)
        self.assertEqual(result["repeats"], 3)
        self.assertFalse(result["verify_outputs"])
        self.assertTrue(result["validate"])  # Both tools are disabled in the fixture config.
        samples = result["samples"]
        self.assertEqual(len(samples), 3)
        self.assertTrue(all(not sample["validation_enabled"] for sample in samples))
        self.assertGreater(samples[0]["stage_summary"]["ran"], 0)
        for sample in samples[1:]:
            self.assertEqual(sample["stage_summary"]["ran"], 0)
            self.assertGreater(sample["stage_summary"]["reused"], 0)

    def test_warmup_cleanup_timing_and_verified_summary(self) -> None:
        summary = self.base / "result.json"
        args = [*self.args, "--warmups", "1", "--verify-outputs", "--json-out", str(summary)]
        expected = {
            name: hashlib.sha256((self.fixture / filename).read_bytes()).hexdigest()
            for name, filename in (("annotation", "expected.ann.txt"), ("fasta", "expected.fasta"))
        }
        for flag in ("--clean-first", "--clean-between-runs"):
            events = Mock()
            events.clean.side_effect = self.remove
            events.pack.side_effect = run_pipeline
            events.digest.side_effect = file_digest
            events.perf_counter.side_effect = [10, 13, 20, 21]
            events.process_time.side_effect = [2, 2.5, 3, 3.25]
            with (
                self.subTest(flag=flag),
                patch.dict(
                    self.main.__globals__, time=events, run_pipeline=events.pack,
                    remove_output_dir=events.clean, file_digest=events.digest,
                ),
                redirect_stdout(io.StringIO()),
            ):
                self.assertEqual(self.main([*args, flag]), 0)
                clean = ["clean"] if flag == "--clean-between-runs" else []
                timed = [
                    *clean, "perf_counter", "process_time", "pack", "process_time",
                    "perf_counter", "digest", "digest",
                ]
                self.assertEqual(
                    [name for name, _, _ in events.method_calls],
                    ["clean", "pack", "digest", "digest", *timed, *timed],
                )
                result = json.loads(summary.read_text())
                self.assertEqual(result["warmups"], 1)
                self.assertTrue(result["verify_outputs"])
                self.assertEqual(result["output_sha256"], expected)
                self.assertEqual(result["runs_seconds"], [3, 1])
                self.assertEqual(result["min_seconds"], 1)
                self.assertEqual(result["max_seconds"], 3)
                self.assertEqual(result["mean_seconds"], 2)
                self.assertEqual(result["median_seconds"], 2)
                samples = result["samples"]
                self.assertEqual([s["wall_seconds"] for s in samples], [3, 1])
                self.assertEqual([s["process_cpu_seconds"] for s in samples], [0.5, 0.25])
                for sample in samples:
                    self.assertEqual(sample["stage_summary"]["ran"] == 0, flag == "--clean-first")

    def test_output_drift_stops_at_first_mismatch_and_preserves_summary(self) -> None:
        outputs = run_pipeline(self.config, validate=False)
        summary = self.base / "result.json"
        summary.write_text("{}")
        for warmups, field, message in (
            (2, "ann_path", "warmup 2: annotation"),
            (1, "fasta_path", "run 1: fasta"),
            (0, "ann_path", "run 2: annotation"),
        ):
            changed = self.base / "different-line-endings"
            changed.write_bytes(getattr(outputs, field).read_bytes().replace(b"\n", b"\r\n"))
            pipeline = Mock(side_effect=[outputs, replace(outputs, **{field: changed})])
            with (
                self.subTest(warmups=warmups),
                patch.dict(self.main.__globals__, run_pipeline=pipeline),
                redirect_stdout(io.StringIO()),
                self.assertRaisesRegex(MSSPackError, message + " SHA-256 mismatch"),
            ):
                self.main([
                    *self.args, "--warmups", str(warmups), "--verify-outputs",
                    "--json-out", str(summary),
                ])
            self.assertEqual(pipeline.call_count, 2)
            self.assertEqual(summary.read_text(), "{}")

    def test_benchmark_cli_reports_operational_errors_without_tracebacks(self) -> None:
        for flag, value in (
            ("--warmups", "-1"), ("--repeats", "0"), ("--json-out", str(self.config)),
        ):
            with self.subTest(flag=flag):
                result = subprocess.run(
                    [sys.executable, SCRIPTS / "benchmark_pack.py", *self.args, flag, value],
                    capture_output=True, text=True,
                )
                self.assertNotEqual(result.returncode, 0)
                self.assertIn(flag, result.stderr)
                self.assertNotIn("Traceback", result.stderr)
                self.assertFalse(self.output.exists())

    def test_unknown_home_fails_before_benchmark_cleanup(self) -> None:
        self.output.mkdir(parents=True)
        marker = self.output / "keep"
        marker.write_text("original")
        bad = f"~msspack-missing-{self.base.name}/result.json"
        result = subprocess.run(
            [sys.executable, SCRIPTS / "benchmark_pack.py", *self.args,
             "--clean-first", "--json-out", bad],
            cwd=self.base, capture_output=True, text=True,
            env=dict(os.environ, HOME=str(self.base), USERPROFILE=str(self.base), USERNAME="fixture"),
        )
        self.assertEqual(result.returncode, 1)
        self.assertEqual(result.stdout, "")
        self.assertIn(bad, result.stderr)
        self.assertIn("home directory", result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(marker.read_text(), "original")
        self.assertFalse((self.base / bad).parent.exists())

    def test_benchmark_accepts_literal_tilde_paths(self) -> None:
        self.config.rename(self.base / "~config.toml")
        with chdir(self.base), redirect_stdout(io.StringIO()):
            self.assertEqual(self.main([
                "--config", "./~config.toml", "--no-validate", "--repeats", "1",
                "--json-out", "./~result.json",
            ]), 0)
            self.assertTrue(Path("~result.json").is_file())

    def test_json_rejects_protected_paths_before_cleanup_or_pack(self) -> None:
        self.config.write_text(self.config.read_text() + """
cache_dir = "tools"
[busco]
download_path = "downloads"
[functional_annotation]
reference_proteins = "reference.faa"
cdd_database = "cdd"
[[organelles]]
name = "mito"
organelle = "mitochondrion"
genbank = "mito.gb"
assessment_json = "assessment.json"
""")
        self.output.mkdir(parents=True)
        marker = self.output / "keep"
        marker.write_text("original")
        for directory in ("cdd", "msspack_db", "tools", "downloads"):
            (self.base / directory).mkdir()
        (self.base / "source.faa").touch()
        (self.base / "reference.faa").symlink_to(self.base / "source.faa")
        (self.base / "link").symlink_to(self.base / "input.fa")
        (self.base / "dangling").symlink_to(self.base / "missing")
        (self.base / "alias").symlink_to(self.base, target_is_directory=True)
        (self.base / "hardlink").hardlink_to(self.base / "input.gff3")
        pipeline = Mock()
        for name in (
            "config.toml", "input.fa", "input.gff3", "reference.faa", "source.faa", "cdd/db",
            "mito.gb", "assessment.json", "msspack_db/db", "tools/file", "downloads/db",
            "build/Fixture/build-manifest.json", "build/Fixture/.msspack-output.lock",
            "build/Fixture/final/result", "link", "dangling", "alias/result", "hardlink",
            "missing/../alias/result", "input.fa/result", "build",
        ):
            path = self.base / name
            with self.subTest(name=name), patch.dict(self.main.__globals__, run_pipeline=pipeline):
                before = path.read_bytes() if path.is_file() else None
                with self.assertRaisesRegex(ValueError, "--json-out"):
                    self.main([*self.args, "--clean-first", "--json-out", str(path)])
                pipeline.assert_not_called()
                self.assertEqual(marker.read_text(), "original")
                self.assertEqual(path.read_bytes() if path.is_file() else None, before)
        self.assertFalse((self.base / "missing").exists())

    def test_json_rejects_future_output_and_case_aliases_before_pack(self) -> None:
        paths = [self.output.parent, self.output / "build-manifest.json"]
        if (self.base / "INPUT.fa").exists():
            paths.extend([self.base / "INPUT.fa", self.base / "BUILD/fixture/build-manifest.json"])
        pipeline = Mock()
        with patch.dict(self.main.__globals__, run_pipeline=pipeline):
            for path in paths:
                with self.subTest(path=path), self.assertRaisesRegex(ValueError, "--json-out"):
                    self.main([*self.args, "--json-out", str(path)])
            pipeline.assert_not_called()
        self.assertFalse(self.output.parent.exists())

    def test_json_rechecks_destination_after_pack(self) -> None:
        summary = self.base / "result.json"
        original = self.config.read_bytes()

        def redirect(*args, **kwargs) -> PipelineOutputs:
            if not summary.is_symlink():
                summary.symlink_to(self.config)
            return run_pipeline(*args, **kwargs)

        with patch.dict(self.main.__globals__, run_pipeline=redirect), redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(ValueError, "--json-out"):
                self.main([*self.args, "--json-out", str(summary)])
        self.assertEqual(self.config.read_bytes(), original)
        self.assertTrue(summary.is_symlink())

    def test_json_replace_failure_preserves_previous_summary(self) -> None:
        summary = self.base / "result.json"
        summary.write_text("{}")
        outputs = run_pipeline(self.config, validate=False)
        with (
            patch.dict(self.main.__globals__, run_pipeline=Mock(return_value=outputs)),
            patch("msspack.utils.os.replace", side_effect=OSError("replace failed")),
            redirect_stdout(io.StringIO()),
            self.assertRaisesRegex(OSError, "replace failed"),
        ):
            self.main([*self.args, "--json-out", str(summary)])
        self.assertEqual(summary.read_text(), "{}")
        self.assertEqual(list(self.base.glob(".result.json.*.tmp")), [])

    def test_cleanup_cannot_clear_inline_approvals_through_config_alias(self) -> None:
        self.output.mkdir(parents=True)
        path = self.output / "project.toml"
        self.config.rename(path)
        path.write_text(path.read_text().replace('output_dir = "build/Fixture"', 'output_dir = "."'))
        self.config.symlink_to(path)
        original = path.read_bytes()
        self.assertIn(b"[project.approvals]", original)
        for flag in ("--clean-first", "--clean-between-runs"):
            with self.subTest(flag=flag), self.assertRaisesRegex(ValueError, "protected"):
                self.main([*self.args, flag])
            self.assertEqual(path.read_bytes(), original)

    def test_cleanup_rejects_redirected_parent_and_lock(self) -> None:
        target = self.base / "data"
        (target / "Fixture").mkdir(parents=True)
        marker = target / "Fixture/keep"
        marker.touch()
        self.output.parent.symlink_to(target, target_is_directory=True)
        with self.assertRaisesRegex(ValueError, "symlink"):
            self.remove(self.config)
        self.assertTrue(marker.exists())
        self.output.parent.unlink()
        self.output.mkdir(parents=True)
        (self.output / ".msspack-output.lock").symlink_to(marker)
        with self.assertRaisesRegex(ValueError, "symlink"):
            self.remove(self.config)
        self.assertTrue(marker.exists())

    def test_cleanup_respects_writer_and_preserves_lock_across_repeats(self) -> None:
        self.output.mkdir(parents=True)
        marker = self.output / "old"
        marker.touch()
        lock = self.output / ".msspack-output.lock"
        with try_file_lock(lock) as acquired:
            self.assertTrue(acquired)
            original = lock.stat()
            with self.assertRaisesRegex(MSSPackError, "Another operation"):
                self.main([*self.args, "--clean-first"])
            self.assertTrue(marker.exists())
            self.assertEqual(lock.stat().st_ino, original.st_ino)

        summary = self.base / "result.json"
        summary.write_text("{}")
        for flag in ("--clean-first", "--clean-between-runs"):
            with self.subTest(flag=flag), redirect_stdout(io.StringIO()):
                self.assertEqual(self.main([*self.args, flag, "--json-out", str(summary)]), 0)
                self.assertFalse(marker.exists())
                self.assertEqual(lock.stat().st_ino, original.st_ino)
                result = json.loads(summary.read_text())
                self.assertEqual(result["config"], str(self.config.resolve()))
                self.assertEqual(len(result["runs_seconds"]), 2)
                self.assertEqual(result["clean_first"], flag == "--clean-first")
                self.assertEqual(result["clean_between_runs"], flag == "--clean-between-runs")
                manifest = json.loads((self.output / "build-manifest.json").read_text())
                self.assertEqual(manifest["status"], "completed")
                self.assertEqual(manifest["stage_summary"]["ran"] == 0, flag == "--clean-first")

    def test_config_edit_cannot_redirect_cleanup_between_runs(self) -> None:
        other = self.base / "other"
        other.mkdir()
        marker = other / "keep"
        marker.touch()
        new_config = self.config.read_text().replace("build/Fixture", "other")
        pipeline = Mock(side_effect=lambda *a, **kw: self.config.write_text(new_config))
        with patch.dict(self.main.__globals__, run_pipeline=pipeline), redirect_stdout(io.StringIO()):
            with self.assertRaisesRegex(MSSPackError, "config.*changed"):
                self.main([*self.args, "--clean-between-runs"])
        pipeline.assert_called_once()
        self.assertEqual(list(other.iterdir()), [marker])

    def test_benchmark_refuses_to_remove_config_directory(self) -> None:
        self.config.write_text(self.config.read_text().replace("build/Fixture", "."))
        with self.assertRaisesRegex(ValueError, "protected"):
            self.remove(self.config)
        self.assertTrue(self.config.exists())

    def test_benchmark_preserves_symlink_target_and_configured_resources(self) -> None:
        data = self.base / "data"
        data.mkdir()
        sentinel = data / "reference.faa"
        sentinel.touch()
        (data / "volumes").mkdir()
        (self.base / "alias").symlink_to(data, target_is_directory=True)
        original = self.config.read_text()
        for output, extra in [
            ("alias", ""),
            ("data", '[databases]\nroot = "data"'),
            ("data", '[functional_annotation]\nreference_proteins = "data/reference.faa"'),
            ("data/volumes", '[functional_annotation]\ncdd_database = "data"'),
        ]:
            with self.subTest(output=output, extra=extra):
                self.config.write_text(original.replace("build/Fixture", output) + "\n" + extra)
                with self.assertRaises(ValueError):
                    self.remove(self.config)
                self.assertTrue(sentinel.is_file())
                self.assertTrue((data / "volumes").is_dir())


if __name__ == "__main__":
    unittest.main()
