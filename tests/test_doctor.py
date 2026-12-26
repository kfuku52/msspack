import gzip
import os
import tempfile
import unittest
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path
from unittest.mock import patch

from msspack.config import MSSPackConfig, load_config
from msspack.demo import write_demo_dataset
from msspack.doctor import doctor_succeeded, run_doctor


@patch.dict("os.environ", MSSPACK_DB_DIR="")
class DoctorTests(unittest.TestCase):
    def test_damaged_tool_reports_recovery_and_respects_validation_settings(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory()))
        config = load_config(write_demo_dataset(base / "demo") / "config.toml")
        config.busco.run_cds = config.busco.run_genome = False
        config.tools.cache_dir = str(base / "tool cache")
        root = config.cache_dir / "ddbj-tools" / "parser" / "6.80"
        root.mkdir(parents=True)
        (root / "jParser.sh").write_bytes(b"fixture")
        (root / ".msspack-install.json").write_bytes(b"\xff")
        for required in (False, True):
            with self.subTest(required=required), patch("msspack.doctor.which", return_value="tool"):
                config.pipeline.validate_with_parser = required
                checks = run_doctor(config)
                parser = next(check for check in checks if check.name == "DDBJ parser")
                self.assertFalse(parser.ok)
                self.assertEqual(parser.required, required)
                self.assertEqual(doctor_succeeded(checks), not required)
                self.assertIn(str(config.cache_dir), parser.detail)
                self.assertIn("tools install", parser.detail)
                self.assertIn("--reinstall", parser.detail)

    def test_run_doctor_rejects_unusable_project_output(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(root / "config.toml")
            config.busco.run_cds = config.busco.run_genome = False
            for target, reason in (
                ("genome.fa", "not a directory"),
                ("genome.fa/subdir/out", "parent is not a directory"),
                (root.anchor, "unsafe broad directory target"),
                (str(Path.home()), "unsafe broad directory target"),
            ):
                with self.subTest(target=target), patch(
                    "msspack.doctor.read_build_manifest"
                ) as read_build:
                    config.project.output_dir = target
                    checks = run_doctor(config)
                    read_build.assert_not_called()
                    self.assertFalse(doctor_succeeded(checks))
                    output = next(c for c in checks if c.name == "project output directory")
                    self.assertTrue(output.required)
                    self.assertFalse(output.ok)
                    self.assertIn(str(config.output_dir.resolve()), output.detail)
                    self.assertIn(reason, output.detail)

    @contextmanager
    def _manifest_config(self) -> Iterator[MSSPackConfig]:
        with (
            tempfile.TemporaryDirectory() as tmp_dir,
            patch.dict(os.environ, HOME=tmp_dir, USERPROFILE=tmp_dir),
        ):
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(root / "config.toml")
            config.tools.cache_dir = "tool-cache"
            config.busco.run_cds = config.busco.run_genome = False
            yield config

    def test_run_doctor_checks_each_manifest_independently(self) -> None:
        with self._manifest_config() as config:
            build = config.output_dir / "build-manifest.json"
            database = config.database_dir / "manifest.json"
            build.parent.mkdir(parents=True)
            database.parent.mkdir()
            custom = b'{"custom":{"values":[1,2]}}'
            moved = b'{"schema_version":1,"mode":"shared","root":"old","resources":[]}'
            duplicate = moved.replace(b'"root":', b'"root":"first","root":')
            for project, snapshot, failures in (
                (b'{"run":', b'{}', ["build manifest"]),
                (custom, duplicate, ["database manifest"]),
                (custom, b'{}', []),
                (custom, moved, []),
            ):
                with self.subTest(project=project, snapshot=snapshot):
                    build.write_bytes(project)
                    database.write_bytes(snapshot)
                    checks = run_doctor(config)
                    self.assertEqual([c.name for c in checks if c.required and not c.ok], failures)
                    self.assertEqual(build.read_bytes(), project)
                    self.assertEqual(database.read_bytes(), snapshot)

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFOs")
    def test_run_doctor_rejects_build_manifest_fifo_without_opening_it(self) -> None:
        with self._manifest_config() as config:
            metadata = config.cache_dir / "ddbj-tools/parser/6.80/.msspack-install.json"
            metadata.parent.mkdir(parents=True)
            metadata.write_text("{}", encoding="utf-8")
            path = config.output_dir / "build-manifest.json"
            path.parent.mkdir(parents=True)
            os.mkfifo(path)

            def open_except_fifo(file, *args, **kwargs):
                self.assertNotEqual(Path(file), path, "opened FIFO")
                return open(file, *args, **kwargs)

            with patch("msspack.manifest_io.open", open_except_fifo):
                checks = run_doctor(config)
            self.assertFalse(doctor_succeeded(checks))
            error = next(c for c in checks if c.name == "build manifest")
            self.assertIn("regular file", error.detail)
            self.assertIn(str(path), error.detail)
            self.assertTrue(path.is_fifo())

    def test_project_output_requires_write_and_search_access(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(root / "config.toml")
            blocked = root / "blocked"
            blocked.mkdir()
            access = os.access

            def deny_output(path: Path, mode: int) -> bool:
                return path != blocked and access(path, mode)

            for target in (blocked, blocked / "nested" / "out"):
                with self.subTest(target=target), patch(
                    "msspack.doctor.os.access", side_effect=deny_output
                ) as probe:
                    config.project.output_dir = str(target)
                    checks = run_doctor(config)
                    probe.assert_any_call(blocked, os.W_OK | os.X_OK)
                    output = next(c for c in checks if c.name == "project output directory")
                    self.assertFalse(output.ok)
                    self.assertIn(str(target), output.detail)
                    self.assertIn("not writable/searchable", output.detail)
            self.assertEqual(list(blocked.iterdir()), [])

    def test_run_doctor_reports_damaged_gzip_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(root / "config.toml")
            config.busco.run_cds = config.busco.run_genome = False
            for field in ("fasta", "gff"):
                source = root / getattr(config.inputs, field)
                path = root / (source.name + ".gz")
                valid = gzip.compress(source.read_bytes())
                for damage, data in (
                    ("truncated trailer", valid[:-1]),
                    ("reserved DEFLATE block type", valid[:10] + b"\x07" + valid[11:]),
                ):
                    with self.subTest(field=field, damage=damage), patch.object(
                        config.inputs, field, path.name
                    ):
                        path.write_bytes(data)
                        checks = run_doctor(config)
                        self.assertFalse(doctor_succeeded(checks))
                        error = next(c for c in checks if c.name == "input format")
                        self.assertFalse(error.ok)
                        self.assertTrue(error.required)
                        self.assertIn(str(path), error.detail)

    def test_run_doctor_accepts_gzipped_fasta_and_gff(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            with gzip.open(base / "input.fa.gz", "wt", encoding="utf-8") as handle:
                handle.write(">ctg1\nATG\n")
            with gzip.open(base / "input.gff3.gz", "wt", encoding="utf-8") as handle:
                handle.write("ctg1\tsrc\tgene\t1\t3\t.\t+\t.\tID=g1\n")
            config_path = base / "config.toml"
            config_path.write_text(
                (fixture / "config.toml")
                .read_text(encoding="utf-8")
                .replace('fasta = "input.fa"', 'fasta = "input.fa.gz"')
                .replace('gff = "input.gff3"', 'gff = "input.gff3.gz"'),
                encoding="utf-8",
            )
            config = load_config(config_path)
            with patch("msspack.doctor.which", return_value="/usr/bin/tool"), patch(
                "msspack.doctor._importable", return_value=True
            ), patch("msspack.doctor.list_installed", return_value={}):
                checks = run_doctor(config)

        by_name = {check.name: check for check in checks}
        self.assertTrue(by_name["FASTA records"].ok)
        self.assertTrue(by_name["GFF/FASTA seqids"].ok)
        self.assertNotIn("input format", by_name)

    def test_functional_annotation_tools_are_required_only_when_enabled(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = base / "config.toml"
            config_path.write_text(
                (fixture / "config.toml").read_text(encoding="utf-8")
                + "\n[functional_annotation]\nenabled = true\n"
                + 'uniref90_fasta = "disabled-missing.faa"\ncdd_database = "disabled-missing-cdd"\n',
                encoding="utf-8",
            )
            config = load_config(config_path)
            with patch(
                "msspack.doctor.which",
                side_effect=lambda command: None
                if command in {"diamond", "hmmscan", "hmmpress"}
                else "/usr/bin/tool",
            ), patch("msspack.doctor._importable", return_value=True), patch(
                "msspack.doctor.list_installed", return_value={}
            ):
                checks = run_doctor(config)

        by_name = {check.name: check for check in checks}
        self.assertNotIn("functional annotation UniRef90 FASTA", by_name)
        self.assertNotIn("functional annotation CDD database", by_name)
        self.assertTrue(by_name["DIAMOND (functional annotation)"].required)
        self.assertTrue(by_name["HMMER hmmscan (Pfam fallback)"].required)
        self.assertTrue(by_name["HMMER hmmpress (Pfam fallback)"].required)
        self.assertFalse(doctor_succeeded(checks))

    def test_run_doctor_rejects_native_windows_for_validation(self) -> None:
        with patch("msspack.doctor.platform.system", return_value="Windows"), patch(
            "msspack.doctor.which", return_value="C:/tool.exe"
        ), patch("msspack.doctor._importable", return_value=True), patch(
            "msspack.doctor.list_installed", return_value={}
        ):
            checks = run_doctor()

        by_name = {check.name: check for check in checks}
        self.assertFalse(by_name["DDBJ validation platform"].ok)
        self.assertTrue(by_name["DDBJ validation platform"].required)

    def test_run_doctor_marks_ume_optional(self) -> None:
        with patch(
            "msspack.doctor.which",
            side_effect=lambda command: "/usr/bin/" + command if command in {"java", "bash"} else None,
        ), patch(
            "msspack.doctor._importable",
            return_value=True,
        ), patch("msspack.doctor.list_installed", return_value={}):
            checks = run_doctor()

        by_name = {check.name: check for check in checks}
        self.assertFalse(by_name["BUSCO"].ok)
        self.assertFalse(by_name["BUSCO"].required)
        self.assertFalse(by_name["DDBJ parser"].ok)
        self.assertFalse(by_name["DDBJ transchecker"].ok)
        self.assertFalse(by_name["DDBJ ume (optional)"].ok)
        self.assertFalse(by_name["DDBJ ume (optional)"].required)
        self.assertFalse(doctor_succeeded(checks))

    def test_run_doctor_reports_mismatched_input_seqids(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = base / "config.toml"
            config_path.write_text(
                (fixture / "config.toml")
                .read_text(encoding="utf-8")
                .replace('fasta = "input.fa"', f'fasta = "{fixture / "input.fa"}"')
                .replace('gff = "input.gff3"', 'gff = "mismatch.gff3"'),
                encoding="utf-8",
            )
            (base / "mismatch.gff3").write_text(
                "other\tsrc\tgene\t1\t3\t.\t+\t.\tID=g1\n",
                encoding="utf-8",
            )
            config = load_config(config_path)
            with patch("msspack.doctor.which", return_value="/usr/bin/tool"), patch(
                "msspack.doctor._importable", return_value=True
            ), patch("msspack.doctor.list_installed", return_value={}):
                checks = run_doctor(config)

            by_name = {check.name: check for check in checks}
            self.assertFalse(by_name["GFF/FASTA seqids"].ok)

    def test_run_doctor_reports_empty_fasta_records_and_malformed_gff(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            (base / "empty.fa").write_text(">empty\n", encoding="utf-8")
            (base / "bad.gff3").write_text(
                "##gff-version 3\nempty\tsrc\tgene\tbad\t3\t.\t+\t.\tID=g1\n",
                encoding="utf-8",
            )
            config_path = base / "config.toml"
            config_path.write_text(
                (fixture / "config.toml")
                .read_text(encoding="utf-8")
                .replace('fasta = "input.fa"', 'fasta = "empty.fa"')
                .replace('gff = "input.gff3"', 'gff = "bad.gff3"'),
                encoding="utf-8",
            )
            config = load_config(config_path)
            with patch("msspack.doctor.which", return_value="/usr/bin/tool"), patch(
                "msspack.doctor._importable", return_value=True
            ), patch("msspack.doctor.list_installed", return_value={}):
                checks = run_doctor(config)

            by_name = {check.name: check for check in checks}
            self.assertFalse(by_name["non-empty FASTA records"].ok)
            self.assertFalse(by_name["input format"].ok)
            self.assertIn(str(config.gff_path), by_name["input format"].detail)
            self.assertIn("line 2", by_name["input format"].detail)

    def test_run_doctor_rejects_database_root_that_is_a_file(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            database_file = base / "not-a-directory"
            database_file.write_text("file\n", encoding="utf-8")
            config_path = base / "config.toml"
            config_path.write_text(
                (fixture / "config.toml").read_text(encoding="utf-8")
                + f'\n[databases]\nroot = "{database_file}"\n',
                encoding="utf-8",
            )
            config = load_config(config_path)
            with patch("msspack.doctor.which", return_value="/usr/bin/tool"), patch(
                "msspack.doctor._importable", return_value=True
            ), patch("msspack.doctor.list_installed", return_value={}), patch(
                "msspack.doctor.check_database_manifest"
            ) as check_manifest:
                checks = run_doctor(config)
                check_manifest.assert_not_called()

        by_name = {check.name: check for check in checks}
        self.assertFalse(by_name["database root"].ok)
        self.assertTrue(by_name["database root"].required)
        self.assertIn("not a directory", by_name["database root"].detail)

    def test_busco_executable_and_database_requirements_follow_enabled_modes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(root / "config.toml")
            blocked = root / "blocked-busco-cache"
            blocked.write_text("not a directory")
            config.busco.download_path = str(blocked)
            config.busco.command = "msspack-test-missing-busco"
            for run_cds, run_genome in ((True, False), (False, True), (False, False)):
                with self.subTest(run_cds=run_cds, run_genome=run_genome):
                    config.busco.run_cds = run_cds
                    config.busco.run_genome = run_genome
                    checks = run_doctor(config)
                    by_name = {check.name: check for check in checks}
                    enabled = run_cds or run_genome
                    for name in ("BUSCO", "BUSCO database root"):
                        self.assertFalse(by_name[name].ok)
                        self.assertEqual(by_name[name].required, enabled)
                    self.assertEqual(doctor_succeeded(checks), not enabled)
