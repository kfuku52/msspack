import io
import json
import os
import tempfile
import threading
import tomllib
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import redirect_stderr
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from msspack.cli import main
from msspack.config import ToolsConfig
from msspack.execution import run_named_jobs
from msspack.output_state import output_directory_lock
from msspack.submission_exceptions import review_directory
from msspack.utils import CommandExecutionError, MSSPackError, link_or_copy
from msspack.validation import (
    ValidationArtifacts,
    ValidationOptions,
    load_validation_summary,
    run_validation,
    validate_existing,
)
from review_support import ValidationJobCase


class ValidationJobTests(ValidationJobCase):
    def test_existing_pair_trans_splicing_review_is_opt_in_and_keeps_diagnostics(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        self.files = ValidationArtifacts.for_existing_submission(ann_path=ann, fasta_path=fasta)
        fasta.write_text(">demo\nATGATGATG\n")
        warning = "JP0082:WAR:LOC:ANN:Line [2]: Location is possibly overlapped.\n"
        finished = "jParser (Ver. 6.80) finished.\n"
        join = "join(7..9,1..3)"

        def parser(*args, log_path, **kwargs):
            log_path.write_text(log)
            raise CommandExecutionError(2, ["parser"])

        def checker(*args, log_path, aa_out, nuc_out, **kwargs):
            log_path.touch()
            aa_out.write_text(">demo.1\nMM\n")
            nuc_out.write_text(">demo.1\nATGATG\n")

        self.parser.side_effect = parser
        self.checker.side_effect = checker
        ann.write_text(f"demo\tsource\t1..9\n\tCDS\t{join}\tproduct\ttest protein\n\t\t\ttrans_splicing\t\n")
        log = warning + finished
        with redirect_stderr(io.StringIO()) as review:
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta, review_trans_splicing_overlaps=True)
        self.assertIn("0 approved, 1 unresolved", review.getvalue())
        summary = load_validation_summary(self.files.validation_summary)
        self.assertEqual(summary.status, "passed")
        parser_result, checker_result = summary.checks
        self.assertEqual(checker_result.status, "passed")
        self.assertEqual(parser_result.warning_count, 1)
        self.assertIn("JP0082 warnings retained", parser_result.message)
        self.assertEqual(self.files.parser_log.read_text(), log)

        # A strict retry must not reuse the reviewed Parser pass.
        with redirect_stderr(io.StringIO()), self.assertRaises(CommandExecutionError):
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
        self.assertEqual(self.failed_checks()[0].warning_count, 1)
        self.assertEqual(self.parser.call_count, 2)

        for location, qualifier, extra in (
            ("join(4..9,1..6)", "trans_splicing", ""),
            (join, "note", ""),
            (join, "trans_splicing", "JP0099:WAR:LOC:ANN:Line [2]: Other warning.\n"),
            (join, "trans_splicing", "JP0099:ERR:LOC:ANN:Line [2]: Other error.\n"),
        ):
            with self.subTest(location=location, qualifier=qualifier, extra=extra):
                ann.write_text(f"demo\tsource\t1..9\n\tCDS\t{location}\t{qualifier}\t\n")
                log = warning + extra + finished
                with redirect_stderr(io.StringIO()), self.assertRaises(CommandExecutionError):
                    validate_existing(
                        config_file=None, ann_path=ann, fasta_path=fasta, review_trans_splicing_overlaps=True,
                    )
                result = self.failed_checks()[0]
                self.assertEqual(result.warning_count, 1 + extra.count(":WAR:"))
                self.assertEqual(result.error_count, extra.count(":ERR:"))
                self.assertEqual(self.files.parser_log.read_text(), log)

    def test_parallel_validation_during_transchecker_staging_with_incomplete_cdd(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        self.files = ValidationArtifacts.for_existing_submission(ann_path=ann, fasta_path=fasta)
        ann.write_text("demo\tsource\t1..3\n")
        config = ann.parent / "config.toml"
        settings = (Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_text()
        config.write_text(settings + '\n[functional_annotation]\nenabled=true\ncdd_enabled=true\n'
                          'cdd_database="missing/Cdd"\n')
        linked, started = threading.Event(), threading.Event()

        def schedule(jobs, **kwargs):
            def delayed():
                self.assertTrue(linked.wait(10))
                dict(jobs)["parser"]()
            run_named_jobs([(name, delayed if name == "parser" else action) for name, action in jobs], **kwargs)

        def parser(*args, **kwargs):
            self.assertEqual(staged_aa.stat().st_nlink, 2)
            self.assertEqual(self.files.aa_fasta.stat().st_nlink, 2)
            kwargs["log_path"].touch()
            started.set()

        staged_aa = self.files.aa_fasta

        def checker(*args, **kwargs):
            nonlocal staged_aa
            staged_aa = kwargs["aa_out"]
            with tempfile.TemporaryDirectory(dir=ann.parent) as staging:
                translated = Path(staging) / "protein.fa"
                translated.touch()
                link_or_copy(translated, staged_aa)
                prior = Path(staging) / "prior.fa"
                prior.touch()
                link_or_copy(prior, self.files.aa_fasta)
                linked.set()
                self.assertTrue(started.wait(10))
            kwargs["nuc_out"].touch()
            kwargs["log_path"].touch()

        self.files.output_dir.mkdir()
        self.files.aa_fasta.hardlink_to(fasta)
        with self.assertRaisesRegex(MSSPackError, "without links"):
            validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
        self.assertEqual(fasta.read_text(), ">demo\nATG\n")
        self.parser.assert_not_called()
        self.checker.assert_not_called()
        self.files.aa_fasta.unlink()
        self.parser.side_effect = parser
        self.checker.side_effect = checker
        with patch("msspack.validation.run_named_jobs", side_effect=schedule):
            validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
        self.parser.assert_called_once()
        self.checker.assert_called_once()
        self.assertEqual(self.files.aa_fasta.stat().st_nlink, 1)
        summary = load_validation_summary(self.files.validation_summary)
        self.assertEqual([c.status for c in summary.checks], ["passed", "passed"])

    def test_direct_validation_rejects_input_changed_after_staging_and_rechecks_on_retry(self) -> None:
        fasta = self.files.fasta_path
        options = ValidationOptions(None, "1G", False, run_transchecker=False)

        def edit_before_start(jobs, **kwargs):
            fasta.write_text(">demo\nZZZ\n")
            run_named_jobs(jobs, **kwargs)

        def parse(*args, fasta_path, log_path, **kwargs):
            log_path.touch()
            if "ZZZ" in fasta_path.read_text():
                raise MSSPackError("invalid sequence")

        self.parser.side_effect = parse
        with patch("msspack.validation.run_named_jobs", side_effect=edit_before_start):
            with self.assertRaisesRegex(MSSPackError, r"input changed.*a\.fa"):
                run_validation(options=options, artifacts=self.files)
        self.assertEqual(self.failed_checks()[0].status, "failed")
        self.parser.assert_not_called()

        with self.assertRaisesRegex(MSSPackError, "invalid sequence"):
            run_validation(options=options, artifacts=self.files)
        self.parser.assert_called_once()
        self.assertEqual(self.failed_checks()[0].status, "failed")

    def test_parser_pass_then_input_change_fails_parser_and_skips_later_job(self) -> None:
        def change_input(*args: object, log_path: Path, **kwargs: object) -> None:
            log_path.write_text("[WARN] example\n")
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
            self.fake_transchecker(*args, **kwargs)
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
        with patch("msspack.validation._ValidationJob.commit", side_effect=KeyboardInterrupt):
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

    def test_scheduled_job_without_completion_cannot_reuse_an_old_result(self) -> None:
        options = ValidationOptions(None, "1G", False)
        run_validation(options=options, artifacts=self.files)
        self.files.aa_fasta.unlink()
        with patch("msspack.validation.run_named_jobs") as schedule:
            with self.assertRaisesRegex(MSSPackError, "Missing DDBJ validation result.*transchecker"):
                run_validation(options=options, artifacts=self.files)
        self.assertEqual([name for name, _ in schedule.call_args.args[0]], ["transchecker"])
        parser, checker = self.failed_checks()
        self.assertEqual((parser.status, checker.status), ("passed", "failed"))
        run_validation(options=options, artifacts=self.files)
        self.parser.assert_called_once()
        self.assertEqual(self.checker.call_count, 2)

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
            (base / "sample.ann.txt").write_text("sample\tsource\t1..3\n")
            (base / "sample.fasta").write_text(">sample\nATG\n")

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

    def _sample_submission(self) -> tuple[Path, Path, Path]:
        base = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        ann, fasta = base / "sample.ann", base / "sample.fasta"
        ann.write_text("sample\tsource\t1..3\n")
        fasta.write_text(">sample\nATG\n")
        return base, ann, fasta

    def test_review_writers_refuse_existing_inputs_links_and_special_files(self) -> None:
        base, ann, fasta = self._sample_submission()
        prior = base / "submission-review.tsv"
        prior.write_text("published")
        report = base / "validation/submission-review.tsv"
        report.parent.mkdir()
        with patch("msspack.validation.review_directory", return_value=report.parent), patch(
            "msspack.validation.require_installed",
        ) as lookup:
            report.write_text("input")
            with self.assertRaisesRegex(MSSPackError, "overwrite"):
                validate_existing(config_file=None, ann_path=ann, fasta_path=report)
            self.assertEqual(report.read_text(), "input")
            report.unlink()
            for target in (prior, base / "dangling"):
                report.symlink_to(target)
                with self.assertRaisesRegex(MSSPackError, "symlink"):
                    validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
                report.unlink()
            report.hardlink_to(prior)
            with self.assertRaisesRegex(MSSPackError, "links"):
                validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            report.unlink()
            report.mkdir()
            with self.assertRaisesRegex(MSSPackError, "regular"):
                validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            lookup.assert_not_called()
        self.assertEqual(prior.read_text(), "published")

    def test_review_isolated_from_configured_inputs_and_path_java(self) -> None:
        settings = (Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_text()
        cdd = '\n[functional_annotation]\nenabled=true\ncdd_enabled=true\ncdd_database="db"\n'
        for filename, extra in (
            ("local-java", ""), ("input.fa", ""), ("db/Cdd.aux", cdd), ("db/Cdd.pal", cdd),
            ("db/Cdd.rps", cdd), ("support/cdtrack.txt", '\n[functional_annotation]\ncdd_data_dir="support"\n'),
            ("bin/java", None),
        ):
            for name in ("submission-review.tsv", "submission-decisions.toml"):
                with self.subTest(source=filename, name=name), tempfile.TemporaryDirectory() as tmp:
                    base = Path(tmp).resolve()
                    ann, fasta = base / "sample.ann", base / "sample.fasta"
                    ann.write_text("sample\tsource\t1..3\n")
                    fasta.write_text(">sample\nATG\n")
                    config = None
                    if extra is not None:
                        config = base / "config.toml"
                        java = json.dumps(str(base / "local-java"))
                        config.write_text(settings.replace("[tools]", f'[tools]\njava = {java}') + extra)
                    destination = base / "validation" / name
                    destination.parent.mkdir()
                    data = b"synthetic input\n"
                    destination.write_bytes(data)
                    destination.chmod(0o700)
                    source = base / filename
                    source.parent.mkdir(exist_ok=True)
                    source.symlink_to(destination)
                    with (
                        patch.dict(os.environ, PATH=str(base / "bin")),
                        patch("msspack.validation.run_validation", return_value={}) as official,
                    ):
                        # Even a collision inside the allocated directory must stop before any official job.
                        with patch("msspack.validation.review_directory", return_value=destination.parent):
                            with self.assertRaisesRegex(MSSPackError, f"overwrite.*{name}"):
                                validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
                        official.assert_not_called()
                        self.assertEqual(list(destination.parent.iterdir()), [destination])
                        self.assertEqual(source.read_bytes(), data)
                        validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
                        official.assert_called_once()
                    [fresh] = destination.parent.glob("review-*/" + name)
                    self.assertFalse(fresh.samefile(source))
                    self.assertEqual(fresh.parent.stat().st_mode & 0o077, 0)
                    self.assertTrue(source.is_symlink())
                    self.assertEqual(source.read_bytes(), data)

    def test_standalone_validation_preserves_configured_build_approvals(self) -> None:
        base, ann, fasta = self._sample_submission()
        settings = (Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_bytes()
        for name in ("validation/ddbj-validation-summary.json", "logs/parser.log", ".msspack-output.lock"):
            destination = base / name
            destination.parent.mkdir(exist_ok=True)
            destination.write_bytes(settings)
            with self.subTest(name=name):
                self._assert_unsafe_destination(ann, fasta, destination, config=destination)
                self.assertEqual(destination.read_bytes(), settings)
            destination.unlink()

    def test_redirected_decisions_cannot_become_validation_outputs(self) -> None:
        base, ann, fasta = self._sample_submission()
        args = ["validate", "--ann", str(ann), "--fasta", str(fasta), "--review-exceptions-stdin"]
        reviewed = base / "reviewed.toml"
        data = ('[approvals]\n' + 'a' * 64 + ' = "Synthetic decision for another target"\n').encode()
        for name in ("validation/ddbj-validation-summary.json", "logs/parser.log", ".msspack-output.lock"):
            destination = base / name
            destination.parent.mkdir(exist_ok=True)
            destination.write_bytes(data)
            reviewed.symlink_to(destination)
            before = set(base.rglob("*"))
            with (
                self.subTest(name=name), reviewed.open() as stream, patch("sys.stdin", stream),
                patch("msspack.validation.require_installed", side_effect=MSSPackError("missing tools")) as lookup,
                redirect_stderr(io.StringIO()) as err,
            ):
                self.assertEqual(main(args), 1)
                self.assertEqual(reviewed.read_bytes(), data)
                self.assertIn(str(destination), err.getvalue())
                self.assertEqual(set(base.rglob("*")), before)
                lookup.assert_not_called()
            reviewed.unlink()
            destination.unlink()

    def test_validation_protects_additional_configured_inputs_through_aliases(self) -> None:
        base, ann, fasta = self._sample_submission()
        config = base / "config.toml"
        settings = (Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_text()
        config.write_text(settings + '\njava = "' + str(base / "java") + '"\n'
                          '[functional_annotation]\nreference_proteins = "ref.fa"\n'
                          '[[organelles]]\nname = "mt"\norganelle = "mitochondrion"\n'
                          'genbank = "mt.gb"\nassessment_json = "assessment.json"\n')
        target = base / "validation/ddbj-validation-summary.json"
        target.parent.mkdir()
        for name in ("mt.gb", "assessment.json", "ref.fa", "java"):
            source = base / name
            target.write_bytes(b"original input\n")
            source.symlink_to(target)
            with self.subTest(name=name):
                self._assert_unsafe_destination(ann, fasta, target, config=config)
                self.assertEqual(source.read_bytes(), b"original input\n")
            source.unlink()

    def test_standalone_review_stops_on_errors_and_runs_tools_after_correction(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, patch("msspack.validation.run_validation") as run:
            base = Path(tmp).resolve()
            ann, fasta = base / "sample.ann", base / "sample.fasta"
            fasta.write_text(">sample\nATG\n")
            prior = base / "submission-review.tsv"
            prior.write_text("published")
            def track_review(parent):
                nonlocal report
                directory = review_directory(parent)
                report = directory / "submission-review.tsv"
                return directory

            report = None
            self.enterContext(patch("msspack.validation.review_directory", side_effect=track_review))
            valid = "sample\tsource\t1..3\n\tCDS\t<1..3\tlocus_tag\tA\n"
            for body, code in (
                ("", "empty_submission"), ("COMMON\tDATATYPE\t\ttype\tWGS\n", "empty_submission"),
                ("foo\tST_COMMENT\t\tGenome Coverage\t12x\n", "empty_submission"),
                ("COMMON\tDATE\t\thold_date\t20410229\n" + valid, "invalid_hold_date"),
                (valid + "\tassembly_gap\t2..3\n", "missing_estimated_length"),
            ):
                with self.subTest(code=code):
                    ann.write_text(body)
                    with self.assertRaisesRegex(MSSPackError, code) as error:
                        validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
                    self.assertIn(str(report), str(error.exception))
                    self.assertIn(code, report.read_text())
            ann.write_text("invalid row\n")
            with self.assertRaisesRegex(MSSPackError, "submission review.*line 1"):
                validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            run.assert_not_called()
            self.assertFalse((base / "validation/ddbj-validation-summary.json").exists())
            ann.write_text(valid)
            run.return_value = {"validation_summary": base / "validation/ddbj-validation-summary.json"}
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(validate_existing(config_file=None, ann_path=ann, fasta_path=fasta), run.return_value)
            self.assertRegex(err.getvalue(), "0 approved, 1 unresolved.*short_cds=1")
            run.assert_called_once()
            audit = report.with_name("submission-decisions.toml")
            [key] = tomllib.loads(audit.read_text())["approvals"]
            self.assertEqual(tomllib.loads(audit.read_text())["approvals"][key], "")
            decisions = base / "reviewed.toml"
            decisions.write_text(f'[approvals]\n{key} = "Deliberate three-base partial test CDS"\n')
            outputs = validate_existing(
                config_file=None, ann_path=ann, fasta_path=fasta,
                review_exceptions=tomllib.loads(decisions.read_text())["approvals"],
            )
            self.assertEqual(outputs, run.return_value)
            self.assertEqual(run.call_count, 2)
            self.assertIn("(approved)", report.with_name(audit.name).read_text())
            self.assertIn("short_cds", report.read_text())
            self.assertNotIn("missing_estimated_length", report.read_text())
            self.assertEqual(prior.read_text(), "published")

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
            original.write_text("sample\tsource\t1..3\n")
            ann.symlink_to(original)
            fasta.write_text(">sample\nATG\n")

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
                reports = set()
                for attempt in range(2):
                    if attempt:
                        [previous] = reports
                        previous.write_text("stale review")
                    outputs = validate_existing(
                        config_file=None, ann_path=ann_link, fasta_path=fasta_link,
                    )
                    fresh = set((submission / "validation").glob("review-*/submission-review.tsv"))
                    if attempt:
                        self.assertEqual(previous.read_text(), "stale review")
                    [review] = fresh - reports
                    reports = fresh
                    self.assertEqual(review.read_text(), "warning\tentry\tfeature\tlocus_tag\tlocation\tdetail\n")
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
