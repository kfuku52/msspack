import contextlib
import io
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from fixture_reviews import copy_review_fixture
from msspack import __version__
from msspack.busco import BuscoArtifacts
from msspack.cli import _build_parser, main
from msspack.coordinate_duplicates import COORDINATE_DUPLICATE_POLICIES
from msspack.databases import DatabaseStatus
from msspack.demo import write_demo_dataset
from msspack.doctor import Check
from msspack.workflow import RunArtifacts


class CliTests(unittest.TestCase):
    def _assert_path_error(self, args: list[str], path: str) -> str:
        stdout, stderr = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            status = main(args)
        self.assertEqual(status, 1)
        self.assertEqual(stdout.getvalue(), "")
        message = stderr.getvalue()
        self.assertTrue(message.startswith("error: "), message)
        self.assertEqual(len(message.splitlines()), 1)
        self.assertIn(path, message)
        return message

    def _help(self, *command: str) -> str:
        stdout = io.StringIO()
        with (
            patch.dict(os.environ, COLUMNS="80", NO_COLOR="1"),
            contextlib.redirect_stdout(stdout),
            self.assertRaises(SystemExit) as raised,
        ):
            main([*command, "--help"])
        self.assertEqual(raised.exception.code, 0)
        return stdout.getvalue()

    def test_root_help_lists_commands_without_a_long_usage_line(self) -> None:
        help_text = self._help()
        self.assertLessEqual(max(map(len, help_text.splitlines())), 80)
        self.assertNotIn("{init,demo,", help_text)
        for term in ("FASTA", "GFF3", "DDBJ MSS", "review-submission", "prepare-update"):
            self.assertIn(term, help_text)

    def test_root_and_demo_help_show_the_offline_workflow(self) -> None:
        for command in ((), ("demo",)):
            with self.subTest(command=command):
                help_text = self._help(*command)
                self.assertIn(
                    "  msspack demo --output msspack-demo &&\n"
                    "  msspack run --config msspack-demo/config.toml \\\n"
                    "    --db-dir msspack_db --no-busco --no-validate\n",
                    help_text,
                )
                self.assertIn("MSSPACK_DB_DIR", help_text)
                self.assertIn("skips BUSCO and official DDBJ validation", help_text)
                self.assertIn("never submit", help_text.lower())

    def test_prepare_update_help_explains_mapping_output_and_retention(self) -> None:
        help_text = " ".join(self._help("prepare-update").split())
        self.assertIn("entry<TAB>accession<TAB>submitter_seqid", help_text)
        self.assertIn("must not already exist", help_text)
        self.assertIn("keep UTR features", help_text)
        self.assertIn("same strand", help_text)

    def test_lightweight_commands_avoid_pipeline_imports(self) -> None:
        # Start fresh for each command because the test suite imports the workflow itself.
        probe = """
import sys
from msspack.cli import main

try:
    raise SystemExit(main())
finally:
    for name in (
        "Bio", "reportlab", "msspack.config", "msspack.config_models",
        "msspack.pipeline", "msspack.pipeline_actions", "msspack.workflow",
    ):
        if name in sys.modules:
            print(f"unexpected import: {name}", file=sys.stderr)
"""
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "input.fa"
            fasta.write_text(">seq1\nACGTNN\n", encoding="utf-8")
            output = root / "trimmed.fa"
            for args in (
                ["--version"],
                ["--help"],
                ["run", "--help"],
                ["internal", "drop-duplicate-coordinate-gene", "--help"],
                ["init", str(root / "config.toml")],
                ["demo", "--output", str(root / "demo")],
                ["tools", "list", "--cache-dir", tmp],
                ["internal", "remove-trailing-ns", "--input", str(fasta), "--output", str(output)],
            ):
                with self.subTest(args=args):
                    result = subprocess.run(
                        [sys.executable, "-c", probe, *args], capture_output=True, text=True
                    )
                    self.assertEqual(result.returncode, 0, result.stderr)
                    self.assertEqual(result.stderr, "")
            self.assertEqual(output.read_text(encoding="utf-8"), ">seq1\nACGT\n")

    def test_internal_duplicate_policy_choices_match_pipeline(self) -> None:
        parser = _build_parser()
        args = [
            "internal", "drop-duplicate-coordinate-gene",
            "--input", "in.gff", "--fasta", "in.fa", "--output", "out.gff",
        ]
        self.assertEqual(parser.parse_args(args).policy, "longest_valid_cds")
        for policy in COORDINATE_DUPLICATE_POLICIES:
            with self.subTest(policy=policy):
                self.assertEqual(parser.parse_args([*args, "--policy", policy]).policy, policy)
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit) as raised:
            parser.parse_args([*args, "--policy", "unsupported"])
        self.assertEqual(raised.exception.code, 2)

    def test_internal_rejects_path_collisions_before_writing(self) -> None:
        fasta = ["fasta-to-mss", "--input", "in.fa", "--output", "out"]
        pad = ["pad-from-gff", "--fasta", "in.fa", "--gff", "in.gff"]
        gap = [
            "gapjust", "--fasta", "in.fa", "--gap-len", "2", "--input-gff", "in.gff",
            "--output", "out",
        ]
        update = [
            "update-gff-with-padding", "--gff", "in.gff", "--padding-log", "pad.log",
            "--output", "out", "--genes-with-stops", "stops",
        ]
        misc = ["mss-cds-to-misc", "--mss-input", "ann", "--genes-input", "genes", "--output", "out"]
        for args, first, second, target in (
            (fasta, "--input", "--log", "in.fa"),
            (fasta, "--output", "--log", "out"),
            (fasta, "--input", "--log", "~/link"),
            (fasta, "--output", "--log", "missing/../out"),
            (pad, "--fasta", "--output-log", "in.fa"),
            ([*pad, "--output-log", "out"], "--gff", "--extract-log", "in.gff"),
            ([*pad, "--output-log", "out"], "--output-log", "--extract-log", "out"),
            (gap, "--output", "--output-gff", "alias"),
            ([*gap, "--output-gff", "out.gff"], "--output-gff", "--log", "out.gff"),
            ([*gap, "--output-gff", "out.gff"], "--input-gff", "--log", "in.gff"),
            (update, "--padding-log", "--updated-genes", "pad.log"),
            (update, "--genes-with-stops", "--updated-genes", "stops"),
            (update, "--output", "--updated-genes", "out"),
            ([*update, "--updated-genes", "updated"], "--genes-with-stops", "--log", "stops"),
            (misc, "--mss-input", "--log", "ann"),
            (misc, "--genes-input", "--log", "hardlink"),
        ):
            with (
                self.subTest(command=args[0], flags=(first, second), target=target),
                tempfile.TemporaryDirectory() as tmp,
                contextlib.chdir(tmp),
                patch.dict(os.environ, HOME=tmp, USERPROFILE=tmp),
            ):
                inputs = {
                    "in.fa": ">seq1\nACGT\n", "in.gff": "##gff-version 3\n",
                    "pad.log": "", "ann": "", "genes": "gene1\n",
                }
                for name, content in inputs.items():
                    Path(name).write_text(content)
                Path("link").symlink_to("in.fa")
                Path("alias").symlink_to("out")
                Path("hardlink").hardlink_to("genes")
                before = set(Path().iterdir())
                path = Path(args[args.index(first) + 1]).resolve()
                message = self._assert_path_error(["internal", *args, second, target], str(path))
                self.assertIn(first, message.split())
                self.assertIn(second, message.split())
                self.assertEqual(set(Path().iterdir()), before)
                self.assertEqual({name: Path(name).read_text() for name in inputs}, inputs)
                self.assertTrue(Path("hardlink").samefile("genes"))

    def test_internal_rejects_macos_aliases_for_missing_outputs(self) -> None:
        for output, log in (("out", "OUT"), ("caf\u00e9", "cafe\u0301")):
            with (
                self.subTest(output=output, log=log),
                tempfile.TemporaryDirectory() as tmp,
                contextlib.chdir(tmp),
                patch.object(sys, "platform", "darwin"),
            ):
                Path("in.fa").write_text(">seq1\nACGT\n")
                args = ["internal", "fasta-to-mss", "--input", "in.fa", "--output", output]
                message = self._assert_path_error([*args, "--log", log], str(Path(output).resolve()))
                self.assertIn("--output", message.split())
                self.assertIn("--log", message.split())
                self.assertEqual(list(Path().iterdir()), [Path("in.fa")])

    def test_internal_gapjust_allows_in_place_fasta_and_gff(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, contextlib.chdir(tmp):
            Path("in.fa").write_text(">seq1\nAAANNNNAAA\n")
            Path("in.gff").write_text("seq1\t.\tgene\t8\t10\t.\t+\t.\tID=g1\n")
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                status = main([
                    "internal", "gapjust", "--gap-len", "2", "--fasta", "in.fa", "--output", "in.fa",
                    "--input-gff", "in.gff", "--output-gff", "in.gff", "--log", "gap.log",
                ])
            self.assertEqual(status, 0)
            self.assertEqual(Path("in.fa").read_text(), ">seq1\nAAANNAAA\n")
            self.assertIn("\t6\t8\t", Path("in.gff").read_text())
            self.assertIn("gapjust", Path("gap.log").read_text())
            self.assertEqual(
                stdout.getvalue().splitlines(),
                [str(Path(p).resolve()) for p in ("in.fa", "in.gff", "gap.log")],
            )

    def test_main_version_prints_package_version(self) -> None:
        stdout = io.StringIO()

        with self.assertRaises(SystemExit) as raised:
            with contextlib.redirect_stdout(stdout):
                main(["--version"])

        self.assertEqual(raised.exception.code, 0)
        self.assertEqual(stdout.getvalue().strip(), f"msspack {__version__}")

    def test_main_init_writes_config(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            output = Path(tmp_dir) / "msspack.toml"
            stdout = io.StringIO()

            with contextlib.redirect_stdout(stdout):
                exit_code = main(["init", str(output)])

            self.assertEqual(exit_code, 0)
            self.assertEqual(stdout.getvalue().strip(), str(output.resolve()))
            self.assertEqual(
                output.read_text(encoding="utf-8"),
                (
                    "# Replace the placeholder paths and submission metadata for your project.\n"
                    + (Path(__file__).parents[1] / "examples/msspack.example.toml").read_text()
                ),
            )

            expected = output.read_text(encoding="utf-8")
            output.write_text("keep me\n", encoding="utf-8")
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(main(["init", str(output)]), 1)
            self.assertEqual(output.read_text(encoding="utf-8"), "keep me\n")
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(["init", str(output), "--force"]), 0)
            self.assertEqual(output.read_text(encoding="utf-8"), expected)

    def test_unexpandable_paths_fail_before_writing(self) -> None:
        with (
            tempfile.TemporaryDirectory() as tmp,
            contextlib.chdir(tmp),
            patch.dict(os.environ, HOME=tmp, USERPROFILE=tmp, USERNAME="fixture"),
        ):
            bad = f"~msspack-missing-{Path(tmp).name}/file"
            Path("input").touch()
            for args in (
                ["init", bad],
                ["demo", "--output", bad],
                ["doctor", "--config", bad],
                ["pack", "--config", bad, "--no-validate"],
                ["tools", "list", "--cache-dir", bad],
                ["validate", "--ann", bad, "--fasta", "input"],
                ["validate", "--ann", "input", "--fasta", bad],
                ["validate", "--ann", "input", "--fasta", "input", "--config", bad],
                ["review-submission", "--ann", "input", "--output", bad],
                ["internal", "remove-trailing-ns", "--input", bad, "--output", "out"],
            ):
                with self.subTest(args=args):
                    self.assertIn("home directory", self._assert_path_error(args, bad))
                    self.assertEqual(list(Path().iterdir()), [Path("input")])

    def test_invalid_toml_paths_fail_before_creating_output(self) -> None:
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.dict(os.environ, HOME=tmp, USERPROFILE=tmp, USERNAME="fixture"),
        ):
            root = write_demo_dataset(Path(tmp) / "demo")
            config = root / "config.toml"
            original = config.read_text()
            bad = f"~msspack-missing-{Path(tmp).name}/file"
            for field, value in (
                ("inputs.fasta", "genome.fa"),
                ("inputs.gff", "annotation.gff3"),
                ("project.output_dir", "build/MSSPackDemo"),
            ):
                with self.subTest(field=field):
                    config.write_text(original.replace(value, bad))
                    args = ["pack", "--config", str(config), "--no-validate"]
                    message = self._assert_path_error(args, bad)
                    self.assertIn(field, message)
                    self.assertIn(str(config), message)
                    self.assertFalse((root / "build").exists())
                    self.assertFalse((root / bad).exists())

    def test_project_writers_refuse_home_before_writing(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory()))
        home = base / "home"
        home.mkdir()
        config = write_demo_dataset(base / "demo") / "config.toml"
        config.write_text(config.read_text().replace("build/MSSPackDemo", "~"))
        args = ["--config", str(config)]
        with (
            patch.dict(os.environ, HOME=str(home), USERPROFILE=str(home), MSSPACK_DB_DIR=""),
            patch(
                "msspack.busco._prepare_busco_lineage_database",
                side_effect=AssertionError("BUSCO preparation started"),
            ),
        ):
            for command in (
                ["pack", "--no-validate"],
                ["run", "--no-busco", "--no-validate"],
                ["organelles", "--no-validate"],
                ["busco", "--clean-cache"],
                ["plot", "--force"],
                ["report", "--force"],
            ):
                with self.subTest(command=command):
                    message = self._assert_path_error([*command, *args], str(home.resolve()))
                    self.assertIn("project.output_dir", message)
                    self.assertEqual(list(home.iterdir()), [])

            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(main(["doctor", *args]), 1)
                self.assertIn(
                    "[MISSING] project output directory: unsafe broad directory target",
                    stdout.getvalue(),
                )
                self.assertEqual(main(["db", "status", *args]), 0)
            self.assertEqual(list(home.iterdir()), [])

    def test_symlink_loops_are_path_errors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = write_demo_dataset(Path(tmp) / "demo")
            loop = root / "build"
            loop.symlink_to(loop.name, target_is_directory=True)
            config = root / "config.toml"
            config.write_text(config.read_text().replace('output_dir = "build/MSSPackDemo"', ""))
            for args in (
                ["init", str(loop / "new.toml")],
                ["demo", "--output", str(loop / "subdir")],
                ["doctor", "--config", str(loop / "config.toml")],
                ["pack", "--config", str(config), "--no-validate"],
                ["tools", "list", "--cache-dir", str(loop)],
            ):
                with self.subTest(args=args):
                    self._assert_path_error(args, str(loop))
                    self.assertEqual(loop.readlink(), Path(loop.name))

    def test_tilde_paths_use_temporary_home(self) -> None:
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch.dict(os.environ, HOME=tmp, USERPROFILE=tmp, MSSPACK_DB_DIR=""),
            contextlib.redirect_stdout(io.StringIO()),
        ):
            self.assertEqual(main(["init", "~/starter.toml"]), 0)
            self.assertTrue((Path(tmp) / "starter.toml").is_file())
            with contextlib.chdir(tmp):
                self.assertEqual(main(["init", "./~/starter.toml"]), 0)
                self.assertTrue(Path("~/starter.toml").is_file())
            self.assertEqual(main(["demo", "--output", "~/demo"]), 0)
            self.assertEqual(main(["db", "status", "--config", "~/demo/config.toml"]), 0)

    def test_unrelated_runtime_error_propagates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch(
            "msspack.cli._example_config_text", side_effect=RuntimeError("template bug")
        ):
            with self.assertRaisesRegex(RuntimeError, "template bug"):
                main(["init", str(Path(tmp) / "out.toml")])

    def test_init_force_replaces_only_the_named_link(self) -> None:
        for dangling in (False, True):
            with self.subTest(dangling=dangling), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp).resolve()
                parent = root / "configs"
                parent.mkdir()
                alias = root / "alias"
                alias.symlink_to(parent, target_is_directory=True)
                target = root / "unrelated"
                if not dangling:
                    target.write_bytes(b"keep me")
                output = alias / "new.toml"
                output.symlink_to(target)
                args = ["init", str(output)]
                stderr = io.StringIO()
                with contextlib.redirect_stderr(stderr):
                    self.assertEqual(main(args), 1)
                self.assertIn(str(parent / output.name), stderr.getvalue())
                self.assertEqual(output.readlink(), target)

                stdout = io.StringIO()
                with contextlib.redirect_stdout(stdout):
                    self.assertEqual(main([*args, "--force"]), 0)
                self.assertEqual(stdout.getvalue().strip(), str(parent / output.name))
                self.assertTrue(alias.is_symlink())
                self.assertFalse(output.is_symlink())
                self.assertIn("[project]", output.read_text(encoding="utf-8"))
                if dangling:
                    self.assertFalse(target.exists())
                else:
                    self.assertEqual(target.read_bytes(), b"keep me")

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFOs")
    def test_init_force_refuses_fifo(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "new.toml"
            os.mkfifo(output)
            with contextlib.redirect_stderr(io.StringIO()):
                self.assertEqual(main(["init", str(output), "--force"]), 1)
            self.assertTrue(output.is_fifo())

    def test_main_demo_writes_bundled_dataset(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            output = Path(tmp_dir) / "demo"
            stdout = io.StringIO()

            with contextlib.redirect_stdout(stdout):
                exit_code = main(["demo", "--output", str(output)])

            self.assertEqual(exit_code, 0)
            self.assertTrue((output / "genome.fa").is_file())
            self.assertTrue((output / "annotation.gff3").is_file())
            self.assertEqual(
                stdout.getvalue().splitlines(),
                [
                    str(output.resolve()),
                    str(output.resolve() / "config.toml"),
                    str(output.resolve() / "config.functional.toml"),
                ],
            )

    def test_main_doctor_returns_nonzero_for_required_failure(self) -> None:
        stdout = io.StringIO()
        checks = [Check("required", False, "missing", required=True)]
        with (
            patch("msspack.doctor.run_doctor", return_value=checks),
            contextlib.redirect_stdout(stdout),
        ):
            exit_code = main(["doctor"])

        self.assertEqual(exit_code, 1)
        self.assertIn("[MISSING]", stdout.getvalue())

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_doctor_checks_default_output_without_creating_it(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = root / "config.toml"
            config.write_text(
                config.read_text().replace('output_dir = "build/MSSPackDemo"', "")
                + "\n[busco]\nrun_cds = false\nrun_genome = false\n"
            )
            args = ["doctor", "--config", str(config)]
            build = root / "build"
            output = build / "MSSPackDemo"
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(main(args), 0)
            self.assertIn(f"[OK] project output directory: {output}", stdout.getvalue())
            self.assertFalse(build.exists())
            self.assertFalse((root / "msspack_db").exists())

            build.write_text("blocked")
            with contextlib.redirect_stdout(io.StringIO()) as stdout:
                self.assertEqual(main(args), 1)
            self.assertIn("[MISSING] project output directory:", stdout.getvalue())
            self.assertIn(f"parent is not a directory: {build}", stdout.getvalue())
            self.assertEqual(build.read_text(), "blocked")

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_doctor_reports_both_manifest_errors_without_writing(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory()))
        root = write_demo_dataset(base / "demo")
        config = root / "config.toml"
        with config.open("a", encoding="utf-8") as handle:
            handle.write("\n[busco]\nrun_cds = false\nrun_genome = false\n")
        build = root / "build/MSSPackDemo/build-manifest.json"
        database = base / "shared/manifest.json"
        records = {
            build: rb'{"run":{"status":"failed","sta\u0074us":"completed"}}',
            database: b'{"owner":"another app"}',
        }
        for path, data in records.items():
            path.parent.mkdir(parents=True)
            path.write_bytes(data)

        with (
            patch.dict(
                os.environ,
                HOME=str(base),
                USERPROFILE=str(base),
                XDG_CACHE_HOME=str(base / "cache"),
                LOCALAPPDATA=str(base / "cache"),
                MSSPACK_DB_DIR=str(database.parent),
            ),
            contextlib.redirect_stdout(io.StringIO()) as stdout,
            contextlib.redirect_stderr(io.StringIO()) as stderr,
        ):
            self.assertEqual(main(["doctor", "--config", str(config)]), 1)
        self.assertEqual(stderr.getvalue(), "")
        report = stdout.getvalue()
        self.assertIn("[MISSING] build manifest:", report)
        self.assertIn("Duplicate JSON key 'status'", report)
        self.assertIn("Restore", report)
        self.assertIn("[MISSING] database manifest:", report)
        self.assertIn("--db-dir", report)
        self.assertIn("[OK] GFF/FASTA seqids:", report)
        for path, data in records.items():
            self.assertIn(str(path), report)
            self.assertEqual(path.read_bytes(), data)
            self.assertEqual(list(path.parent.iterdir()), [path])
        self.assertFalse((root / "msspack_db").exists())

    def test_main_pack_dispatches_to_pipeline(self) -> None:
        outputs = SimpleNamespace(
            ann_path=Path("/tmp/build/final/sample.ann.txt"),
            fasta_path=Path("/tmp/build/final/sample.fasta"),
        )
        stdout = io.StringIO()

        with patch("msspack.pipeline.run_pipeline", return_value=outputs) as mocked:
            with contextlib.redirect_stdout(stdout):
                exit_code = main(["pack", "--config", "/tmp/demo.toml", "--no-validate"])

        self.assertEqual(exit_code, 0)
        mocked.assert_called_once_with("/tmp/demo.toml", validate=False)
        self.assertEqual(
            stdout.getvalue().splitlines(),
            [str(outputs.ann_path), str(outputs.fasta_path)],
        )

    def test_main_run_dispatches_full_workflow(self) -> None:
        outputs = SimpleNamespace(
            ann_path=Path("/tmp/build/final/sample.ann.txt"),
            fasta_path=Path("/tmp/build/final/sample.fasta"),
        )
        plots = SimpleNamespace(
            gene_flow_svg=Path("/tmp/build/plots/flow.svg"),
        )
        status = DatabaseStatus(
            root=Path("/shared/msspack-db"),
            mode="shared",
            resources=(),
        )
        artifacts = RunArtifacts(
            pipeline=outputs,
            busco=None,
            plots=plots,
            report=None,
            database_status=status,
            duration_seconds=12.3456,
        )
        stdout = io.StringIO()

        with patch("msspack.workflow.run_all", return_value=artifacts) as mocked:
            with contextlib.redirect_stdout(stdout):
                exit_code = main(
                    [
                        "run",
                        "--config",
                        "/tmp/demo.toml",
                        "--db-dir",
                        "/shared/msspack-db",
                        "--force-compute",
                        "--no-busco",
                        "--no-validate",
                        "--no-report",
                    ]
                )

        self.assertEqual(exit_code, 0)
        mocked.assert_called_once_with(
            "/tmp/demo.toml",
            database_dir="/shared/msspack-db",
            force_compute=True,
            run_busco=False,
            validate=False,
            write_report=False,
        )
        self.assertEqual(
            stdout.getvalue().splitlines(),
            [
                "Database root: /shared/msspack-db",
                "Database mode: shared",
                str(outputs.ann_path),
                str(outputs.fasta_path),
                str(plots.gene_flow_svg),
                "duration_seconds\t12.346",
            ],
        )

    def test_invalid_manifest_stops_standalone_writers_before_work(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = write_demo_dataset(Path(tmp) / "demo")
            root = base / "build/MSSPackDemo"
            (root / "logs").mkdir(parents=True)
            old_plot = root / "plots/pipeline-gene-overlap.svg"
            old_plot.parent.mkdir()
            manifest = root / "build-manifest.json"
            for command, flag, data in (
                ("plot", "--force", b"{"),
                ("report", "--force", b"\xff"),
                ("organelles", "--no-validate", b"null"),
                ("busco", "--clean-cache", b"[]"),
            ):
                with self.subTest(command=command):
                    old_plot.write_text("keep")
                    manifest.write_bytes(data)
                    stderr = io.StringIO()
                    with contextlib.redirect_stderr(stderr), patch(
                        "msspack.busco._prepare_busco_lineage_database",
                        side_effect=AssertionError("BUSCO preparation started"),
                    ):
                        code = main([command, "--config", str(base / "config.toml"), flag])
                    self.assertEqual(code, 1)
                    self.assertIn(str(manifest.resolve()), stderr.getvalue())
                    self.assertIn("move", stderr.getvalue())
                    self.assertNotIn("Traceback", stderr.getvalue())
                    self.assertEqual(manifest.read_bytes(), data)
                    self.assertEqual(old_plot.read_text(), "keep")

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFOs")
    def test_config_commands_reject_fifo_before_opening_it(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            fifo = Path(tmp).resolve() / "config.toml"
            os.mkfifo(fifo)
            link = fifo.with_name("link.toml")
            link.symlink_to(fifo)
            # A blocking read would hang the suite without a writer.
            with (
                patch("builtins.open", side_effect=AssertionError("opened FIFO")) as opened,
                patch("io.open", opened),
                patch("os.open", opened),
            ):
                for command, path in (("pack", fifo), ("run", fifo), ("doctor", link)):
                    with self.subTest(command=command):
                        message = self._assert_path_error(
                            [command, "--config", str(path)], str(fifo)
                        )
                        self.assertIn("regular file", message)

    def test_main_reports_invalid_config_without_a_traceback(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack" / "config.toml"
        with tempfile.TemporaryDirectory() as tmp_dir:
            config = Path(tmp_dir) / "bad.toml"
            for data, detail in (
                (b"# \xff", "UTF-8"),
                (fixture.read_bytes() + b"\n[databases]\nlock_poll_seconds = " + b"9" * 350,
                 "databases.lock_poll_seconds"),
                (b'[project]\n"hidden\\nkey" = 1', "control characters"),
            ):
                with self.subTest(detail=detail):
                    config.write_bytes(data)
                    stdout, stderr = io.StringIO(), io.StringIO()
                    with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                        code = main(["db", "status", "--config", str(config)])
                    self.assertEqual(code, 1)
                    self.assertEqual(stdout.getvalue(), "")
                    message = stderr.getvalue()
                    self.assertTrue(message.startswith("error: "))
                    self.assertEqual(len(message.splitlines()), 1)
                    self.assertIn(str(config.resolve()), message)
                    self.assertIn(detail, message)
                    self.assertNotIn("hidden", message)

    def test_main_db_status_uses_database_override(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack" / "config.toml"
        stdout = io.StringIO()
        with tempfile.TemporaryDirectory() as tmp_dir, contextlib.redirect_stdout(stdout):
            exit_code = main(
                [
                    "db",
                    "status",
                    "--config",
                    str(fixture),
                    "--db-dir",
                    tmp_dir,
                ]
            )
            self.assertEqual(exit_code, 0)
            self.assertIn(f"Database root: {tmp_dir}", stdout.getvalue())
            self.assertIn("Database mode: shared", stdout.getvalue())

    def test_main_busco_dispatches_to_busco_module(self) -> None:
        artifacts = BuscoArtifacts(
            root=Path("/tmp/build/Demo/busco"),
            cds=SimpleNamespace(
                comparison_tsv=Path("/tmp/build/Demo/busco/cds/comparison.tsv"),
                comparison_svg=Path("/tmp/build/Demo/busco/cds/comparison.svg"),
                comparison_pdf=Path("/tmp/build/Demo/busco/cds/comparison.pdf"),
            ),
            genome=SimpleNamespace(
                comparison_tsv=Path("/tmp/build/Demo/busco/genome/comparison.tsv"),
                comparison_svg=Path("/tmp/build/Demo/busco/genome/comparison.svg"),
                comparison_pdf=Path("/tmp/build/Demo/busco/genome/comparison.pdf"),
            ),
        )
        stdout = io.StringIO()

        with (
            patch("msspack.busco.run_busco_comparison", return_value=artifacts) as mocked,
            patch(
                "msspack.busco.summarize_busco_artifacts",
                return_value=[
                    "cds\tlineage=eudicotyledons_odb12\tcomplete=95.3->95.2",
                    "genome\tlineage=eudicotyledons_odb12\tcomplete=98.0->98.0",
                ],
            ),
        ):
            with contextlib.redirect_stdout(stdout):
                exit_code = main(
                    [
                        "busco",
                        "--config",
                        "/tmp/demo.toml",
                        "--lineage-dataset",
                        "embryophyta_odb12",
                        "--threads",
                        "4",
                        "--force",
                        "--clean-cache",
                        "--genome",
                        "--auto-lineage-scope",
                        "euk",
                    ]
                )

        self.assertEqual(exit_code, 0)
        mocked.assert_called_once_with(
            "/tmp/demo.toml",
            lineage_dataset="embryophyta_odb12",
            threads=4,
            force=True,
            clean_cache=True,
            prepare_only=True,
            auto_lineage=None,
            auto_lineage_scope="euk",
            run_genome=True,
            run_cds=None,
        )
        self.assertEqual(
            stdout.getvalue().splitlines(),
            [
                str(artifacts.root),
                str(artifacts.cds.comparison_tsv),
                str(artifacts.cds.comparison_svg),
                str(artifacts.cds.comparison_pdf),
                str(artifacts.genome.comparison_tsv),
                str(artifacts.genome.comparison_svg),
                str(artifacts.genome.comparison_pdf),
                "cds\tlineage=eudicotyledons_odb12\tcomplete=95.3->95.2",
                "genome\tlineage=eudicotyledons_odb12\tcomplete=98.0->98.0",
            ],
        )

    def test_main_busco_prints_cds_only_when_genome_is_disabled(self) -> None:
        artifacts = BuscoArtifacts(
            root=Path("/tmp/build/Demo/busco"),
            cds=SimpleNamespace(
                comparison_tsv=Path("/tmp/build/Demo/busco/cds/comparison.tsv"),
                comparison_svg=Path("/tmp/build/Demo/busco/cds/comparison.svg"),
                comparison_pdf=Path("/tmp/build/Demo/busco/cds/comparison.pdf"),
            ),
            genome=None,
        )
        stdout = io.StringIO()

        with (
            patch("msspack.busco.run_busco_comparison", return_value=artifacts),
            patch(
                "msspack.busco.summarize_busco_artifacts",
                return_value=["cds\tlineage=eudicotyledons_odb12\tcomplete=95.3->95.2"],
            ),
        ):
            with contextlib.redirect_stdout(stdout):
                exit_code = main(["busco", "--config", "/tmp/demo.toml"])

        self.assertEqual(exit_code, 0)
        self.assertEqual(
            stdout.getvalue().splitlines(),
            [
                str(artifacts.root),
                str(artifacts.cds.comparison_tsv),
                str(artifacts.cds.comparison_svg),
                str(artifacts.cds.comparison_pdf),
                "cds\tlineage=eudicotyledons_odb12\tcomplete=95.3->95.2",
            ],
        )

    def test_run_console_reports_pending_warnings_on_fresh_and_cached_output(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        final = base / "build/Fixture/final"
        for cached in (False, True):
            with self.subTest(cached=cached):
                result = subprocess.run([
                    sys.executable, "-c", "from msspack.cli import main; raise SystemExit(main())",
                    "run", "--config", str(base / "config.toml"), "--no-busco", "--no-validate",
                    "--db-dir", "msspack_db",
                ], capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual("review (reused)" in result.stderr, cached)
                self.assertIn("0 approved, 3 unresolved", result.stderr)
                self.assertIn("short_cds=1", result.stderr)
                self.assertNotIn("unresolved", result.stdout)
                for suffix in ("ann.txt", "fasta"):
                    path = final / f"Fix.{suffix}"
                    self.assertIn(str(path), result.stdout.splitlines())
                    self.assertEqual(path.read_bytes(), (base / f"expected.{suffix}").read_bytes())
                for name in ("submission-review.tsv", "submission-decisions.toml"):
                    self.assertIn(str(final / name), result.stderr)
                self.assertEqual((final / "submission-decisions.toml").read_text().count("(pending)"), 3)
                self.assertEqual(len((final / "submission-review.tsv").read_text().splitlines()), 4)

    def test_prepare_console_shows_advisories_and_preserves_edit_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            ann = Path(tmp) / "in.ann"
            out = Path(tmp) / "out.ann"
            ann.write_text("seq\tsource\t1..9\n\tCDS\t1..9\tlocus_tag\tA\n")
            result = subprocess.run([
                sys.executable, "-c", "from msspack.cli import main; raise SystemExit(main())",
                "prepare-submission", "--ann", str(ann), "--output", str(out), "--omit-redundant-mrna",
            ], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, f"{out}\tomitted_introns=0\tretained_introns=0"
                             "\tomitted_mrnas=0\tmarked_mrna_ends=0\n")
            self.assertIn("1 warning (short_cds=1)", result.stderr)
            self.assertEqual(ann.read_bytes(), out.read_bytes())

    def test_validate_requires_file_inputs_before_creating_directories(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            ann, fasta = base / "sample.ann", base / "sample.fasta"
            ann.touch()
            fasta.touch()
            invalid = (("--ann", base / "missing/file"), ("--fasta", base), ("--config", base))
            for flag, path in invalid:
                inputs = {"--ann": ann, "--fasta": fasta, flag: path}
                args = ["validate"]
                for option, value in inputs.items():
                    args.extend([option, str(value)])
                stderr = io.StringIO()
                with (
                    self.subTest(flag=flag),
                    patch("msspack.validation.run_validation", return_value={}) as run,
                    contextlib.redirect_stderr(stderr),
                ):
                    status = main(args)
                    self.assertEqual(status, 1)
                    self.assertIn(str(path), stderr.getvalue())
                    run.assert_not_called()
                    self.assertEqual(set(base.iterdir()), {ann, fasta})

    def test_validate_forwards_explicit_trans_splicing_review(self) -> None:
        with patch("msspack.validation.validate_existing", return_value={}) as validate:
            self.assertEqual(main([
                "validate", "--ann", "sample.ann", "--fasta", "sample.fa",
                "--review-trans-splicing-overlaps",
            ]), 0)
        validate.assert_called_once_with(
            config_file=None, ann_path="sample.ann", fasta_path="sample.fa",
            review_trans_splicing_overlaps=True,
        )

    def test_main_validate_dispatches_to_validation_module(self) -> None:
        validation_outputs = {
            "parser_log": Path("/tmp/final/logs/parser.log"),
            "transchecker_log": Path("/tmp/final/logs/transchecker.log"),
            "aa_fasta": Path("/tmp/final/validation/transChecker.aa.fasta"),
            "nuc_fasta": Path("/tmp/final/validation/transChecker.nuc.fasta"),
        }
        stdout = io.StringIO()

        with patch("msspack.validation.validate_existing", return_value=validation_outputs) as mocked:
            with contextlib.redirect_stdout(stdout):
                exit_code = main(
                    [
                        "validate",
                        "--config",
                        "/tmp/demo.toml",
                        "--ann",
                        "/tmp/final/sample.ann.txt",
                        "--fasta",
                        "/tmp/final/sample.fasta",
                    ]
                )

        self.assertEqual(exit_code, 0)
        mocked.assert_called_once_with(
            config_file="/tmp/demo.toml",
            ann_path="/tmp/final/sample.ann.txt",
            fasta_path="/tmp/final/sample.fasta",
        )
        self.assertEqual(
            stdout.getvalue().splitlines(),
            [str(path) for path in validation_outputs.values()],
        )

    def test_tools_install_defaults_to_validation_components(self) -> None:
        stdout = io.StringIO()
        stderr = io.StringIO()

        with patch(
            "msspack.ddbj_tools.install_component",
            side_effect=lambda component, **_kwargs: type(
                "Install", (), {"component": component, "version": "1.0", "root": Path("/tmp")}
            )(),
        ) as mocked:
            with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                exit_code = main(["tools", "install"])

        self.assertEqual(exit_code, 0)
        self.assertEqual(
            [call.args[0] for call in mocked.call_args_list],
            ["parser", "transchecker"],
        )
        self.assertIn("DDBJ agreement", stderr.getvalue())

    def test_tools_install_checks_all_names_before_reinstalling(self) -> None:
        stdout = io.StringIO()
        stderr = io.StringIO()
        with (
            patch("msspack.ddbj_tools.install_component") as install,
            contextlib.redirect_stdout(stdout),
            contextlib.redirect_stderr(stderr),
        ):
            result = main(["tools", "install", "--reinstall", "ParSER", "unknown"])

        self.assertEqual(result, 1)
        install.assert_not_called()
        self.assertEqual(stdout.getvalue(), "")
        self.assertIn("DDBJ agreement", stderr.getvalue())
        self.assertIn("Unsupported component: unknown", stderr.getvalue())

    def test_main_internal_remove_trailing_ns_runs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            input_path = base / "input.fa"
            output_path = base / "output.fa"
            log_path = base / "remove.log"
            input_path.write_text(">seq1\nACGTNNN\n", encoding="utf-8")
            stdout = io.StringIO()

            with contextlib.redirect_stdout(stdout):
                exit_code = main(
                    [
                        "internal",
                        "remove-trailing-ns",
                        "--input",
                        str(input_path),
                        "--output",
                        str(output_path),
                        "--log",
                        str(log_path),
                    ]
                )

            self.assertEqual(exit_code, 0)
            self.assertEqual(output_path.read_text(encoding="utf-8"), ">seq1\nACGT\n")
            log_text = log_path.read_text(encoding="utf-8")
            self.assertIn("Summary table:", log_text)
            self.assertIn("| Metric | Value |", log_text)
            self.assertIn("| Step | remove-trailing-ns |", log_text)
            self.assertIn("| Input total | 1 |", log_text)
            self.assertIn("| Changed total | 1 |", log_text)
            self.assertIn("| Output total | 1 |", log_text)
            self.assertIn("Count unit: sequences", log_text)
            self.assertIn("Input total: 1", log_text)
            self.assertIn("Changed total: 1", log_text)
            self.assertIn("Output total: 1", log_text)
            self.assertIn("Started at:", log_text)
            self.assertIn("Ended at:", log_text)
            self.assertIn("Total Ns removed: 3", log_text)
            self.assertEqual(
                stdout.getvalue().splitlines(),
                [str(output_path.resolve()), str(log_path.resolve())],
            )
