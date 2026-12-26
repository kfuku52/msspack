import json
import os
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from msspack.config import ToolsConfig
from msspack.output_state import output_directory_lock
from msspack.utils import CommandExecutionError, MSSPackError
from msspack.validation import (
    ValidationArtifacts,
    ValidationCheckResult,
    ValidationOptions,
    load_validation_summary,
    run_validation,
    validate_existing,
)


class ValidationJobTests(unittest.TestCase):
    def setUp(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.files = ValidationArtifacts(base / "a.ann", base / "a.fa", base / "logs", base / "results")
        self.files.ann_path.write_text("COMMON\n")
        self.files.fasta_path.write_text(">demo\nATG\n")
        self.tools = {
            name: SimpleNamespace(version="1", root=base / name)
            for name in ("parser", "transchecker")
        }
        for tool in self.tools.values():
            tool.root.mkdir()
        self.enterContext(patch("msspack.validation.require_installed", return_value=self.tools))
        self.parser = self.enterContext(patch("msspack.validation.run_parser"))
        self.checker = self.enterContext(patch("msspack.validation.run_transchecker"))
        self.parser.side_effect = lambda *args, **kwargs: self.files.parser_log.touch()
        self.checker.side_effect = self.fake_transchecker

    def fake_transchecker(self, *args: object, **kwargs: object) -> None:
        self.files.transchecker_log.touch()
        self.files.aa_fasta.touch()
        self.files.nuc_fasta.touch()

    def failed_checks(self) -> tuple[ValidationCheckResult, ...]:
        summary = load_validation_summary(self.files.validation_summary)
        assert summary is not None
        self.assertEqual(summary.status, "failed")
        return summary.checks

    def test_parser_pass_then_input_change_fails_parser_and_skips_later_job(self) -> None:
        def change_input(*args: object, **kwargs: object) -> None:
            self.files.parser_log.write_text("[WARN] example\n")
            with self.files.fasta_path.open("a") as fasta:
                fasta.write("A\n")

        self.parser.side_effect = change_input
        for enabled in (True, False):
            with self.subTest(transchecker=enabled):
                options = ValidationOptions(None, "1G", False, run_transchecker=enabled)
                with self.assertRaisesRegex(MSSPackError, "dependencies changed") as raised:
                    run_validation(options=options, artifacts=self.files)
                parser, checker = self.failed_checks()
                self.assertEqual(parser.status, "failed")
                self.assertIn(str(raised.exception), parser.message or "")
                self.assertEqual(parser.warning_count, 1)
                self.assertEqual(checker.status, "not_run")
                self.assertIn("earlier" if enabled else "disabled", checker.message or "")
                self.checker.assert_not_called()

    def test_parallel_cache_failure_keeps_successful_parser(self) -> None:
        def change_tool(*args: object, **kwargs: object) -> None:
            self.fake_transchecker()
            (self.tools["transchecker"].root / "changed").touch()

        self.checker.side_effect = change_tool
        with self.assertRaisesRegex(MSSPackError, "dependencies changed"):
            run_validation(options=ValidationOptions(None, "1G", True), artifacts=self.files)
        parser, checker = self.failed_checks()
        self.assertEqual((parser.status, checker.status), ("passed", "failed"))
        self.assertIn("dependencies changed", checker.message or "")
        assert checker.record_counts is not None
        self.assertEqual(checker.record_counts["aa_fasta"], 0)

    def test_interrupted_cache_write_keeps_reused_parser(self) -> None:
        run_validation(
            options=ValidationOptions(None, "1G", False, run_transchecker=False), artifacts=self.files,
        )
        with patch("msspack.execution._write_cache_state", side_effect=KeyboardInterrupt):
            with self.assertRaises(KeyboardInterrupt):
                run_validation(options=ValidationOptions(None, "1G", True), artifacts=self.files)
        self.parser.assert_called_once()
        parser, checker = self.failed_checks()
        self.assertEqual((parser.status, checker.status), ("passed", "failed"))
        self.assertIn("KeyboardInterrupt", checker.message or "")

    def test_scheduling_failure_ignores_previous_success_for_that_job(self) -> None:
        options = ValidationOptions(None, "1G", False)
        run_validation(options=options, artifacts=self.files)
        with patch(
            "msspack.execution.is_up_to_date", side_effect=[True, MSSPackError("cache lookup failed")],
        ), self.assertRaisesRegex(MSSPackError, "cache lookup failed"):
            run_validation(options=options, artifacts=self.files)
        parser, checker = self.failed_checks()
        self.assertEqual((parser.status, checker.status), ("passed", "failed"))
        self.assertIn("cache lookup failed", checker.message or "")
        self.parser.assert_called_once()
        self.checker.assert_called_once()

    def test_wrong_component_result_cannot_produce_a_pass(self) -> None:
        wrong = {"component": "transchecker", "label": "transChecker", "status": "passed"}
        with patch("msspack.validation._write_check_result",
                   side_effect=lambda path, result: path.write_text(json.dumps(wrong))):
            with self.assertRaises(MSSPackError) as raised:
                run_validation(
                    options=ValidationOptions(None, "1G", False, run_transchecker=False),
                    artifacts=self.files,
                )
        self.assertIn(str(self.files.parser_result), str(raised.exception))
        parser, checker = self.failed_checks()
        self.assertEqual((parser.status, checker.status), ("failed", "not_run"))

    def test_invalid_result_does_not_mask_action_failure(self) -> None:
        self.parser.side_effect = MSSPackError("original failure")
        with patch("msspack.validation._write_check_result",
                   side_effect=lambda path, result: path.write_bytes(b"\xff")):
            with self.assertRaisesRegex(MSSPackError, "original failure"):
                run_validation(options=ValidationOptions(None, "1G", False), artifacts=self.files)
        parser, checker = self.failed_checks()
        self.assertEqual((parser.status, checker.status), ("failed", "not_run"))
        self.assertIn("original failure", parser.message or "")


class ValidationTests(unittest.TestCase):
    def test_only_nonoverlapping_declared_trans_splicing_warnings_are_reviewable(self) -> None:
        for enabled, overlap, accepted in ((True, False, True), (False, False, False), (True, True, False)):
            with self.subTest(enabled=enabled, overlap=overlap), tempfile.TemporaryDirectory() as tmp_dir:
                base = Path(tmp_dir)
                artifacts = ValidationArtifacts(base / "a.ann", base / "a.fa", base / "logs", base / "validation")
                location = "join(complement(1..6),4..9)" if overlap else "join(complement(1..3),7..9)"
                artifacts.ann_path.write_text(
                    "ctg1\tsource\t1..9\torganism\tTest organism\n"
                    f"\tCDS\t{location}\tproduct\ttest protein\n\t\t\ttrans_splicing\t\n")
                artifacts.fasta_path.write_text(">ctg1\nATGATGATG\n")
                installation = SimpleNamespace(version="6.80", root=base / "tool")
                installation.root.mkdir()
                options = ValidationOptions(None, "1G", False, run_transchecker=False,
                                            review_trans_splicing_overlaps=enabled)

                def warning_parser(*args: object, **kwargs: object) -> None:
                    Path(str(kwargs["log_path"])).write_text(
                        "JP0082:WAR:LOC:ANN:Line [2]: Location is possibly overlapped.\n"
                        "jParser (Ver. 6.80) finished.\n")
                    raise CommandExecutionError(2, ["parser"])

                with patch("msspack.validation.require_installed", return_value={"parser": installation}), patch(
                    "msspack.validation.run_parser", side_effect=warning_parser,
                ):
                    if accepted:
                        run_validation(options=options, artifacts=artifacts)
                    else:
                        with self.assertRaises(CommandExecutionError):
                            run_validation(options=options, artifacts=artifacts)
                summary = load_validation_summary(artifacts.validation_summary)
                assert summary is not None
                self.assertEqual(summary.status, "passed" if accepted else "failed")
                self.assertEqual(summary.checks[0].warning_count, 1)
                if accepted:
                    self.assertIn("warnings retained", summary.checks[0].message or "")

    def test_exception_translations_are_accounted_for_without_hiding_missing_normal_cds(self) -> None:
        for emitted_location, accepted in (("1..3", True), ("4..6", False)):
            with self.subTest(location=emitted_location), tempfile.TemporaryDirectory() as tmp_dir:
                base = Path(tmp_dir)
                artifacts = ValidationArtifacts(base / "a.ann", base / "a.fa", base / "logs", base / "validation")
                artifacts.ann_path.write_text(
                    "ctg1\tsource\t1..6\torganism\tTest organism\n"
                    "\tCDS\t1..3\tproduct\tnormal\n"
                    "\tCDS\t4..6\tproduct\tedited\n"
                    "\t\t\texception\tRNA editing\n\t\t\ttranslation\tM\n")
                artifacts.fasta_path.write_text(">ctg1\nATGACG\n")
                installation = SimpleNamespace(version="2.26", root=base / "tool")
                installation.root.mkdir()
                options = ValidationOptions(None, "1G", False, run_parser=False)

                def fake_transchecker(*args: object, location: str = emitted_location, **kwargs: object) -> None:
                    Path(str(kwargs["log_path"])).write_text("finished\n")
                    for key in ("aa_out", "nuc_out"):
                        Path(str(kwargs[key])).write_text(f">ctg1.1 {location}\nM\n")

                with patch("msspack.validation.require_installed", return_value={"transchecker": installation}), patch(
                    "msspack.validation.run_transchecker", side_effect=fake_transchecker,
                ):
                    if accepted:
                        run_validation(options=options, artifacts=artifacts)
                    else:
                        with self.assertRaisesRegex(MSSPackError, "non-exception CDS locations"):
                            run_validation(options=options, artifacts=artifacts)
                summary = load_validation_summary(artifacts.validation_summary)
                assert summary is not None
                self.assertEqual(summary.status, "passed" if accepted else "failed")
                assert summary.checks[1].record_counts is not None
                self.assertEqual(summary.checks[1].record_counts["exception_cds"], 1)

    def test_run_validation_writes_structured_pass_results(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            artifacts = ValidationArtifacts(
                ann_path=base / "sample.ann.txt",
                fasta_path=base / "sample.fasta",
                logs_dir=base / "logs",
                output_dir=base / "validation",
            )
            options = ValidationOptions(
                cache_dir=None,
                heap="1G",
                parallel=True,
                run_parser=True,
                run_transchecker=True,
            )
            tools = {
                "parser": SimpleNamespace(version="6.80", root=base / "parser"),
                "transchecker": SimpleNamespace(
                    version="2.26", root=base / "transchecker"
                ),
            }
            artifacts.ann_path.write_text(
                "ctg1\tsource\t1..6\torganism\tDemo\n"
                "ctg1\tCDS\t1..3\tlocus_tag\tDemo_1\n"
                "\tCDS\t4..6\tlocus_tag\tDemo_2\n",
                encoding="utf-8",
            )
            artifacts.fasta_path.write_text(">ctg1\nATGATG\n", encoding="utf-8")

            def fake_parser(*args: object, **kwargs: object) -> None:
                Path(str(kwargs["log_path"])).write_text(
                    "jParser (Ver. 6.80) finished.\n", encoding="utf-8"
                )

            def fake_transchecker(*args: object, **kwargs: object) -> None:
                Path(str(kwargs["log_path"])).write_text(
                    "TransChecker (Ver. 2.26) finished\n", encoding="utf-8"
                )
                Path(str(kwargs["aa_out"])).write_text(">a\nM\n>b\nM\n", encoding="utf-8")
                Path(str(kwargs["nuc_out"])).write_text(
                    ">a\nATG\n>b\nATG\n", encoding="utf-8"
                )

            for installation in tools.values():
                installation.root.mkdir()

            with patch(
                "msspack.validation.require_installed", return_value=tools
            ), patch("msspack.validation.run_parser", side_effect=fake_parser), patch(
                "msspack.validation.run_transchecker", side_effect=fake_transchecker
            ):
                run_validation(options=options, artifacts=artifacts)

            summary = load_validation_summary(artifacts.validation_summary)
            assert summary is not None
            self.assertEqual(summary.status, "passed")
            self.assertEqual([check.status for check in summary.checks], ["passed", "passed"])
            self.assertEqual(summary.checks[0].version, "6.80")
            self.assertEqual(
                summary.checks[1].record_counts,
                {"annotation_cds": 2, "aa_fasta": 2, "nuc_fasta": 2},
            )

    def test_transchecker_fails_when_outputs_do_not_cover_annotation_cds(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            artifacts = ValidationArtifacts(
                ann_path=base / "sample.ann.txt",
                fasta_path=base / "sample.fasta",
                logs_dir=base / "logs",
                output_dir=base / "validation",
            )
            artifacts.ann_path.write_text(
                "ctg1\tsource\t1..6\torganism\tDemo\n"
                "ctg1\tCDS\t1..3\tlocus_tag\tDemo_1\n",
                encoding="utf-8",
            )
            artifacts.fasta_path.write_text(">ctg1\nATG\n", encoding="utf-8")
            options = ValidationOptions(
                cache_dir=None,
                heap="1G",
                parallel=False,
                run_parser=False,
                run_transchecker=True,
            )
            tools = {
                "transchecker": SimpleNamespace(
                    version="2.26", root=base / "transchecker"
                )
            }

            def empty_transchecker(*args: object, **kwargs: object) -> None:
                Path(str(kwargs["log_path"])).write_text("finished\n", encoding="utf-8")
                Path(str(kwargs["aa_out"])).write_text("", encoding="utf-8")
                Path(str(kwargs["nuc_out"])).write_text("", encoding="utf-8")

            for installation in tools.values():
                installation.root.mkdir()

            with patch(
                "msspack.validation.require_installed", return_value=tools
            ), patch(
                "msspack.validation.run_transchecker", side_effect=empty_transchecker
            ):
                with self.assertRaisesRegex(
                    MSSPackError,
                    "annotation CDS=1, AA=0, nucleotide=0",
                ):
                    run_validation(options=options, artifacts=artifacts)

            summary = load_validation_summary(artifacts.validation_summary)
            assert summary is not None
            self.assertEqual(summary.status, "failed")
            self.assertEqual(summary.checks[0].status, "not_run")
            self.assertEqual(summary.checks[1].status, "failed")
            self.assertEqual(
                summary.checks[1].record_counts,
                {"annotation_cds": 1, "aa_fasta": 0, "nuc_fasta": 0},
            )

    def test_transchecker_allows_zero_outputs_for_zero_cds_annotation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            artifacts = ValidationArtifacts(
                ann_path=base / "sample.ann.txt",
                fasta_path=base / "sample.fasta",
                logs_dir=base / "logs",
                output_dir=base / "validation",
            )
            artifacts.ann_path.write_text("COMMON\n", encoding="utf-8")
            artifacts.fasta_path.write_text(">ctg1\nATG\n", encoding="utf-8")
            options = ValidationOptions(
                cache_dir=None,
                heap="1G",
                parallel=False,
                run_parser=False,
                run_transchecker=True,
            )
            tools = {
                "transchecker": SimpleNamespace(
                    version="2.26", root=base / "transchecker"
                )
            }

            def empty_transchecker(*args: object, **kwargs: object) -> None:
                Path(str(kwargs["log_path"])).write_text("finished\n", encoding="utf-8")
                Path(str(kwargs["aa_out"])).write_text("", encoding="utf-8")
                Path(str(kwargs["nuc_out"])).write_text("", encoding="utf-8")

            for installation in tools.values():
                installation.root.mkdir()

            with patch(
                "msspack.validation.require_installed", return_value=tools
            ), patch(
                "msspack.validation.run_transchecker", side_effect=empty_transchecker
            ):
                run_validation(options=options, artifacts=artifacts)

            summary = load_validation_summary(artifacts.validation_summary)
            assert summary is not None
            self.assertEqual(summary.status, "passed")
            self.assertEqual(summary.checks[1].status, "passed")
            self.assertEqual(
                summary.checks[1].record_counts,
                {"annotation_cds": 0, "aa_fasta": 0, "nuc_fasta": 0},
            )

    def test_sequential_parser_failure_marks_transchecker_not_run(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            artifacts = ValidationArtifacts(
                ann_path=base / "sample.ann.txt",
                fasta_path=base / "sample.fasta",
                logs_dir=base / "logs",
                output_dir=base / "validation",
            )
            artifacts.ann_path.write_text("COMMON\n", encoding="utf-8")
            artifacts.fasta_path.write_text(">ctg1\nATG\n", encoding="utf-8")
            options = ValidationOptions(
                cache_dir=None,
                heap="1G",
                parallel=False,
                run_parser=True,
                run_transchecker=True,
            )
            tools = {
                "parser": SimpleNamespace(version="6.80", root=base / "parser"),
                "transchecker": SimpleNamespace(
                    version="2.26", root=base / "transchecker"
                ),
            }

            def fail_parser(*args: object, **kwargs: object) -> None:
                Path(str(kwargs["log_path"])).write_text(
                    "JP0038:WAR:STX:SEQ:short sequence\n",
                    encoding="utf-8",
                )
                raise MSSPackError("parser rejected the submission")

            for installation in tools.values():
                installation.root.mkdir()

            with patch(
                "msspack.validation.require_installed", return_value=tools
            ), patch("msspack.validation.run_parser", side_effect=fail_parser), patch(
                "msspack.validation.run_transchecker"
            ) as mocked_transchecker:
                with self.assertRaisesRegex(MSSPackError, "rejected"):
                    run_validation(options=options, artifacts=artifacts)

            mocked_transchecker.assert_not_called()
            summary = load_validation_summary(artifacts.validation_summary)
            assert summary is not None
            self.assertEqual(summary.status, "failed")
            self.assertEqual(summary.checks[0].status, "failed")
            self.assertEqual(summary.checks[0].warning_count, 1)
            self.assertEqual(summary.checks[1].status, "not_run")
            self.assertIn("earlier validation failure", summary.checks[1].message or "")
            self.assertEqual(summary.checks[1].error_count, 0)

    def test_load_validation_summary_rejects_contradictory_aggregate_fields(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            path = Path(tmp_dir) / "summary.json"
            checks = {
                "parser": {
                    "component": "parser",
                    "label": "Parser",
                    "status": "failed",
                    "version": "6.80",
                    "log_path": None,
                    "outputs": {},
                    "warning_count": 0,
                    "error_count": 1,
                    "record_counts": {},
                    "message": "failed",
                },
                "transchecker": {
                    "component": "transchecker",
                    "label": "transChecker",
                    "status": "not_run",
                    "version": None,
                    "log_path": None,
                    "outputs": {},
                    "warning_count": 0,
                    "error_count": 0,
                    "record_counts": {},
                    "message": "skipped",
                },
            }
            path.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "status": "passed",
                        "attempted": False,
                        "checks": checks,
                    }
                ),
                encoding="utf-8",
            )

            with self.assertRaisesRegex(MSSPackError, "status does not match"):
                load_validation_summary(path)

            path.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "status": "failed",
                        "attempted": False,
                        "checks": checks,
                    }
                ),
                encoding="utf-8",
            )
            with self.assertRaisesRegex(MSSPackError, "attempted flag does not match"):
                load_validation_summary(path)

    def test_run_validation_skips_install_when_all_checks_disabled(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            artifacts = ValidationArtifacts(
                ann_path=base / "sample.ann.txt",
                fasta_path=base / "sample.fasta",
                logs_dir=base / "logs",
                output_dir=base / "validation",
            )
            options = ValidationOptions(
                cache_dir=None,
                heap="1G",
                parallel=False,
                java_cmd="java",
                run_parser=False,
                run_transchecker=False,
            )

            with patch("msspack.validation.require_installed") as mocked:
                result = run_validation(options=options, artifacts=artifacts)

            mocked.assert_not_called()
            self.assertEqual(result, {"validation_summary": artifacts.validation_summary})
            payload = artifacts.validation_summary.read_text(encoding="utf-8")
            self.assertIn('"status": "not_run"', payload)

    def test_validate_existing_forces_both_checks_for_explicit_command(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = base / "msspack.toml"
            fixture = Path(__file__).parent / "fixtures" / "minimal_pack" / "config.toml"
            config_path.write_text(fixture.read_text(encoding="utf-8"), encoding="utf-8")
            (base / "sample.ann.txt").touch()
            (base / "sample.fasta").touch()

            with patch("msspack.validation.run_validation", return_value={}) as mocked:
                validate_existing(
                    config_file=config_path,
                    ann_path=base / "sample.ann.txt",
                    fasta_path=base / "sample.fasta",
                )

            options = mocked.call_args.kwargs["options"]
            self.assertTrue(options.run_parser)
            self.assertTrue(options.run_transchecker)

    def _assert_unsafe_destination(
        self, ann: Path, fasta: Path, destination: Path, config: Path | None = None,
    ) -> None:
        before = set(ann.parent.rglob("*"))
        with patch(
            "msspack.validation.require_installed", side_effect=MSSPackError("missing tools")
        ) as lookup, self.assertRaises(MSSPackError) as raised:
            validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
        self.assertEqual(set(ann.parent.rglob("*")), before)
        lookup.assert_not_called()
        self.assertIn(str(destination), str(raised.exception))

    def test_validate_existing_protects_inputs_before_failure_summary_or_cleanup(self) -> None:
        for name in (
            "ddbj-validation-summary.json", "ddbj-parser-result.json",
            "ddbj-transchecker-result.json", "transChecker.aa.fasta", "transChecker.nuc.fasta",
        ):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                base = Path(tmp).resolve()
                ann = base / "sample.ann"
                ann.touch()
                target = base / "validation" / name
                target.parent.mkdir()
                target.write_bytes(b">demo\nATG\n")
                fasta = base / "sample.fasta"
                fasta.symlink_to(target)
                self._assert_unsafe_destination(ann, fasta, target)
                self.assertEqual(fasta.read_bytes(), b">demo\nATG\n")

    def test_validate_existing_respects_and_releases_resolved_parent_lock(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(1) as worker:
            base = Path(tmp).resolve()
            submission = base / "submission"
            submission.mkdir()
            ann, fasta = base / "sample.ann", base / "sample.fasta"
            original = submission / "original.ann"
            original.touch()
            ann.symlink_to(original)
            fasta.touch()

            def validate() -> None:
                worker.submit(
                    validate_existing, config_file=None, ann_path=ann, fasta_path=fasta,
                ).result(timeout=5)

            with patch(
                "msspack.validation.require_installed", side_effect=MSSPackError("missing tools")
            ) as lookup:
                with (
                    output_directory_lock(submission),
                    self.assertRaisesRegex(MSSPackError, "Another operation"),
                ):
                    validate()
                lookup.assert_not_called()
                self.assertFalse((submission / "logs").exists())
                self.assertFalse((submission / "validation").exists())
                with self.assertRaisesRegex(MSSPackError, "missing tools"):
                    validate()
            with output_directory_lock(submission):
                summary = load_validation_summary(
                    submission / "validation/ddbj-validation-summary.json"
                )
                assert summary is not None
                self.assertEqual(summary.status, "failed")

    def test_validate_existing_rejects_unsafe_lock_before_open(self) -> None:
        with (
            tempfile.TemporaryDirectory() as tmp,
            patch("msspack.output_state.try_file_lock") as acquire,
        ):
            base = Path(tmp).resolve()
            ann, fasta = base / "sample.ann", base / "sample.fasta"
            ann.touch()
            fasta.touch()
            lock = base / ".msspack-output.lock"
            fixture = Path(__file__).parent / "fixtures/minimal_pack/config.toml"
            lock.write_bytes(fixture.read_bytes())
            self._assert_unsafe_destination(lock, fasta, lock)
            self._assert_unsafe_destination(ann, lock, lock)
            self._assert_unsafe_destination(ann, fasta, lock, config=lock)

            other = base / "other"
            lock.rename(other)
            lock.hardlink_to(other)
            self._assert_unsafe_destination(ann, fasta, lock)
            lock.unlink()
            lock.symlink_to(other)
            self._assert_unsafe_destination(ann, fasta, lock)
            other.unlink()
            self._assert_unsafe_destination(ann, fasta, lock)
            acquire.assert_not_called()

    def test_validate_existing_protects_config_and_linked_logs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            ann, fasta = base / "sample.ann", base / "sample.fasta"
            ann.write_bytes(b"annotation")
            fasta.write_bytes(b"sequence")
            log = base / "logs/parser.log"
            log.parent.mkdir()
            fixture = Path(__file__).parent / "fixtures/minimal_pack/config.toml"
            log.write_bytes(fixture.read_bytes())
            config = base / "config.toml"
            config.symlink_to(log)
            self._assert_unsafe_destination(ann, fasta, log, config)
            self.assertEqual(config.read_bytes(), fixture.read_bytes())
            log.unlink()
            log.hardlink_to(ann)
            self._assert_unsafe_destination(ann, fasta, log)
            self.assertTrue(log.samefile(ann))
            self.assertEqual(ann.read_bytes(), b"annotation")
            log.unlink()
            log.symlink_to(fasta)
            self._assert_unsafe_destination(ann, fasta, log)
            self.assertTrue(log.is_symlink())
            self.assertEqual(fasta.read_bytes(), b"sequence")

    def test_validate_existing_rejects_redirected_directories_and_dangling_log(self) -> None:
        for name in ("validation", "logs", "logs/.msspack-cache", "logs/transchecker.log"):
            with self.subTest(name=name), tempfile.TemporaryDirectory() as tmp:
                base = Path(tmp).resolve()
                ann, fasta = base / "sample.ann", base / "sample.fasta"
                ann.touch()
                fasta.touch()
                link = base / name
                link.parent.mkdir(exist_ok=True)
                target = base / "elsewhere"
                if not name.endswith(".log"):
                    target.mkdir()
                link.symlink_to(target, target_is_directory=target.is_dir())
                self._assert_unsafe_destination(ann, fasta, link)
                self.assertTrue(link.is_symlink())

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFOs")
    def test_validate_existing_refuses_fifo_before_creating_logs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            ann, fasta = base / "sample.ann", base / "sample.fasta"
            ann.touch()
            fasta.touch()
            target = base / "validation/ddbj-validation-summary.json"
            target.parent.mkdir()
            os.mkfifo(target)
            self._assert_unsafe_destination(ann, fasta, target)
            self.assertTrue(target.is_fifo())
            target.unlink()
            lock = base / ".msspack-output.lock"
            os.mkfifo(lock)
            with patch("msspack.output_state.try_file_lock") as acquire:
                self._assert_unsafe_destination(ann, fasta, lock)
                acquire.assert_not_called()

    def test_validate_existing_reuses_regular_outputs_and_protects_cache_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp).resolve()
            submission = base / "submission"
            submission.mkdir()
            ann = submission / "sample.ann"
            ann.write_text("demo\tsource\t1..3\torganism\tDemo\n")
            fasta = submission / "sample.fasta"
            fasta.write_bytes(b">demo\nATG\n")
            ann_link, fasta_link = base / "ann", base / "fasta"
            ann_link.symlink_to(ann)
            fasta_link.symlink_to(fasta)
            tool = SimpleNamespace(version="1", root=base / "tools")
            tool.root.mkdir()

            def fake_tool(*args: object, log_path: Path, **kwargs: object) -> None:
                log_path.write_text("finished\n", encoding="utf-8")
                if "aa_out" in kwargs:
                    Path(str(kwargs["aa_out"])).touch()
                    Path(str(kwargs["nuc_out"])).touch()

            with (
                patch(
                    "msspack.validation.require_installed",
                    return_value={"parser": tool, "transchecker": tool},
                ),
                patch("msspack.validation.run_parser", side_effect=fake_tool) as parser,
                patch("msspack.validation.run_transchecker", side_effect=fake_tool) as checker,
            ):
                for _ in range(2):
                    outputs = validate_existing(
                        config_file=None, ann_path=ann_link, fasta_path=fasta_link,
                    )
                    self.assertEqual(outputs["parser_log"], submission / "logs/parser.log")
                    summary = load_validation_summary(outputs["validation_summary"])
                    assert summary is not None
                    self.assertEqual(summary.status, "passed")
                parser.assert_called_once()
                checker.assert_called_once()

            records = list((submission / "logs/.msspack-cache").glob("*.json"))
            self.assertEqual(len(records), 2)
            for record in records:
                original = record.read_bytes()
                self._assert_unsafe_destination(ann, record, record)
                self.assertEqual(record.read_bytes(), original)

    def test_validation_options_from_config_includes_java_command(self) -> None:
        config = SimpleNamespace(
            cache_dir=Path("/tmp/cache"),
            tools=ToolsConfig(java="/custom/java", java_heap="2G"),
            pipeline=SimpleNamespace(
                validate_in_parallel=False,
                validate_with_parser=True,
                validate_with_transchecker=True,
            ),
        )

        options = ValidationOptions.from_config(config)

        self.assertEqual(options.java_cmd, "/custom/java")
        self.assertEqual(options.heap, "2G")
