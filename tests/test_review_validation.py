import csv
import io
import tomllib
from contextlib import contextmanager, redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from msspack import execution, validation
from msspack.cli import main
from msspack.execution import _cache_state_path, run_named_jobs
from msspack.output_state import output_directory_lock
from msspack.submission_exceptions import ReviewContext
from msspack.utils import CommandExecutionError, MSSPackError
from msspack.validation import (
    ValidationArtifacts,
    ValidationOptions,
    run_validation,
    validate_existing,
)
from review_support import ValidationJobCase


class StandaloneReviewTests(ValidationJobCase):
    def setUp(self) -> None:
        super().setUp()
        self.files = ValidationArtifacts.for_existing_submission(
            ann_path=self.files.ann_path, fasta_path=self.files.fasta_path,
        )

    def test_official_cache_lookup_uses_the_reviewed_fasta(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..3\n")
        old = fasta.read_bytes()
        validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
        current = b">demo\nTGA\n"
        fasta.write_bytes(current)

        reuse = validation._ValidationJob.reuse
        scheduled = set()

        def lookup(job):
            if job.component in scheduled:
                return reuse(job)
            scheduled.add(job.component)
            fasta.write_bytes(old)
            try:
                return reuse(job)
            finally:
                fasta.write_bytes(current)

        with patch.object(validation._ValidationJob, "reuse", lookup):
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
        self.assertEqual(scheduled, {"parser", "transchecker"})
        self.assertEqual(fasta.read_bytes(), current)
        self.assertEqual((self.parser.call_count, self.checker.call_count), (2, 2))
        validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
        self.assertEqual((self.parser.call_count, self.checker.call_count), (2, 2))

    def test_tool_result_writes_and_cache_commits_preserve_moved_inputs(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..3\n")
        approvals = ann.parent / "reviewed.toml"
        approvals.write_text("[approvals]\n")
        args = ["validate", "--ann", str(ann), "--fasta", str(fasta), "--review-exceptions-stdin"]
        state = _cache_state_path(self.files.parser_outputs)
        for index, (source, dest, fails) in enumerate((
            (ann, self.files.parser_result, True),
            (approvals, self.files.transchecker_result, True),
            (approvals, self.files.parser_result, False),
            (approvals, self.files.parser_log, True),
            (approvals, self.files.aa_fasta, False),
            (approvals, self.files.nuc_fasta, False),
            (approvals, state, False),
        )):
            ann.write_text(f"demo\tsource\t1..3\tnote\tcase {index}\n")
            original = source.read_bytes()
            component = "transchecker" if dest in self.files.transchecker_outputs else "parser"
            previous = self.checker.side_effect if component == "transchecker" else self.parser.side_effect

            def move(*args, source=source, dest=dest, fails=fails, previous=previous, **kwargs):
                previous(*args, **kwargs)
                dest.parent.mkdir(exist_ok=True)
                source.replace(dest)
                if fails:
                    raise MSSPackError("official failure")

            with (
                self.subTest(source=source, dest=dest, fails=fails),
                approvals.open() as stream, patch("sys.stdin", stream),
                patch(f"msspack.validation.run_{component}", side_effect=move), redirect_stderr(io.StringIO()) as err,
                redirect_stdout(io.StringIO()),
            ):
                self.assertEqual(main(args), 1)
                self.assertEqual(dest.read_bytes(), original)
                # Both jobs can fail if the ANN moved. Either can finish first.
                self.assertIn("error:", err.getvalue())
                check = next(c for c in self.failed_checks() if c.component == component)
                self.assertEqual(check.status, "failed")
                self.assertIn("official failure" if fails else dest.name, check.message)
                dest.replace(source)

    def test_replacement_during_cache_commit_cannot_authorize_retry(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..3\n\tCDS\t1..3\tlocus_tag\tTest_1\n")
        state = _cache_state_path(self.files.transchecker_outputs)
        target = self.files.aa_fasta
        save = validation._ValidationJob.commit

        def translate(*args, **kwargs):
            self.fake_transchecker(*args, **kwargs)
            kwargs["aa_out"].write_text(">demo.1 1..3\nM\n")
            kwargs["nuc_out"].write_text(">demo.1 1..3\nATG\n")

        def substitute(job, *args, **kwargs):
            if target.resolve() not in job.outputs:
                return save(job, *args, **kwargs)
            original = target.read_bytes()
            target.write_bytes(b"")
            try:
                return save(job, *args, **kwargs)
            finally:
                target.write_bytes(original)

        self.checker.side_effect = translate
        with (
            patch.object(validation._ValidationJob, "commit", substitute),
            self.assertRaisesRegex(MSSPackError, target.name),
        ):
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
        self.assertEqual(self.failed_checks()[1].status, "failed")
        self.assertFalse(state.exists())
        target.write_bytes(b"")
        validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
        self.assertEqual(target.read_bytes(), b">demo.1 1..3\nM\n")
        self.assertEqual(self.checker.call_count, 2)
        self.parser.assert_called_once()

    def test_cache_invalidation_preserves_input_moved_after_scheduling(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..3\n")
        state = _cache_state_path(self.files.parser_outputs)
        original = fasta.read_bytes()

        def before_start(jobs, **kwargs):
            state.parent.mkdir(exist_ok=True)
            fasta.replace(state)
            run_named_jobs(jobs, **kwargs)

        with patch("msspack.validation.run_named_jobs", side_effect=before_start), self.assertRaises(MSSPackError):
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
        self.assertEqual(state.read_bytes(), original)
        self.parser.assert_not_called()
        self.checker.assert_not_called()
        self.failed_checks()

    def test_cache_changes_preserve_redirected_approval_moved_during_worker_checks(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..3\n")
        approvals = ann.parent / "reviewed.toml"
        original = b"[approvals]\n"
        state = _cache_state_path(self.files.parser_outputs)
        args = ["validate", "--ann", str(ann), "--fasta", str(fasta), "--review-exceptions-stdin"]
        lookup, fingerprints = execution.is_up_to_date, execution._fingerprints
        parser_outputs = [p.resolve() for p in self.files.parser_outputs]

        def move():
            state.parent.mkdir(exist_ok=True)
            approvals.replace(state)

        def before_invalidation(outputs, *args, **kwargs):
            nonlocal lookups
            result = lookup(outputs, *args, **kwargs)
            if outputs == parser_outputs:
                lookups += 1
                if lookups == 2:
                    move()
            return result

        def before_commit(paths):
            result = fingerprints(paths)
            if paths == parser_outputs and self.parser.called and approvals.exists():
                move()
            return result

        for function, change in (("is_up_to_date", before_invalidation), ("_fingerprints", before_commit)):
            lookups = 0
            approvals.write_bytes(original)
            with (
                self.subTest(function=function), approvals.open() as stream, patch("sys.stdin", stream),
                patch(f"msspack.execution.{function}", side_effect=change),
                redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as err,
            ):
                self.assertEqual(main(args), 1)
                self.assertIn(state.name, err.getvalue())
                self.assertEqual(state.read_bytes(), original)
                self.assertEqual(self.failed_checks()[0].status, "failed")
                if change is before_invalidation:
                    self.assertEqual(lookups, 2)
                    self.parser.assert_not_called()
                else:
                    self.parser.assert_called_once()
                state.replace(approvals)

    def test_substituted_parser_log_cannot_authorize_a_failed_check(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..9\n\tCDS\tjoin(complement(1..3),7..9)\ttrans_splicing\t\n")
        fasta.write_text(">demo\nATGATGATG\n")
        options = ValidationOptions(None, "1G", False, run_transchecker=False, review_trans_splicing_overlaps=True)
        eligible = ("JP0082:WAR:LOC:ANN:Line [2]: Location is possibly overlapped.\n"
                    "jParser (Ver. 6.80) finished.\n")
        replace = Path.replace

        def warn(*args, log_path, **kwargs):
            log_path.write_text(eligible.replace("JP0082", "JP0099"))
            raise CommandExecutionError(2, ["parser"])

        def substitute(source, destination):
            result = replace(source, destination)
            if destination == self.files.parser_log:
                destination.write_text(eligible)
            return result

        self.parser.side_effect = warn
        for attempt in ("substitution", "retry"):
            with self.subTest(attempt=attempt):
                with patch.object(Path, "replace", substitute if attempt == "substitution" else replace):
                    with self.assertRaises(CommandExecutionError):
                        run_validation(options=options, artifacts=self.files, candidate=ReviewContext(ann, fasta))
                self.assertEqual(self.failed_checks()[0].status, "failed")
                self.assertFalse(_cache_state_path(self.files.parser_outputs).exists())
        self.assertEqual(self.parser.call_count, 2)

    def test_transchecker_catalog_is_bound_to_the_reviewed_annotation(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        # Finish Parser first so only the catalog reader can see the substitution.
        config = ann.parent / "config.toml"
        settings = (Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_text()
        config.write_text(settings.replace("[pipeline]", "[pipeline]\nvalidate_in_parallel = false"))
        source = "demo\tsource\t1..3\n"
        original = source + "\tCDS\t1..3\tlocus_tag\tTest_1\n"
        ann.write_text(original)
        catalog = validation._mss_cds_catalog

        def substitute(*args, **kwargs):
            ann.write_text(source)
            try:
                return catalog(*args, **kwargs)
            finally:
                ann.write_text(original)

        with (
            patch("msspack.validation._mss_cds_catalog", side_effect=substitute),
            redirect_stderr(io.StringIO()) as err,
            self.assertRaisesRegex(MSSPackError, "review input changed"),
        ):
            validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
        self.assertRegex(err.getvalue(), "0 approved, 1 unresolved.*short_cds=1")
        parser, checker = self.failed_checks()
        self.assertEqual((parser.status, checker.status), ("passed", "failed"))
        self.assertIn("review input changed", checker.message)
        self.assertFalse(_cache_state_path(self.files.transchecker_outputs).exists())
        with self.assertRaisesRegex(MSSPackError, "annotation CDS=1, AA=0, nucleotide=0"):
            validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
        self.parser.assert_called_once()
        self.assertEqual(self.checker.call_count, 2)

    def test_parser_overlap_exception_reads_the_reviewed_annotation(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        original = "demo\tsource\t1..9\n\tCDS\tjoin(complement(1..6),4..9)\ttrans_splicing\t\n"
        ann.write_text(original)
        fasta.write_text(">demo\nATGATGATG\n")
        review = validation._review_trans_splicing_warnings
        options = ValidationOptions(None, "1G", False, run_transchecker=False, review_trans_splicing_overlaps=True)

        def warn(*args, log_path, **kwargs):
            log_path.write_text("JP0082:WAR:LOC:ANN:Line [2]: Location is possibly overlapped.\n"
                                "jParser (Ver. 6.80) finished.\n")
            raise CommandExecutionError(2, ["parser"])

        def substitute(*args, **kwargs):
            ann.write_text(original.replace("1..6", "1..3"))
            try:
                return review(*args, **kwargs)
            finally:
                ann.write_text(original)

        self.parser.side_effect = warn
        context = ReviewContext(ann, fasta)
        with (
            patch("msspack.validation._review_trans_splicing_warnings", side_effect=substitute),
            self.assertRaisesRegex(MSSPackError, "review input changed"),
        ):
            run_validation(options=options, artifacts=self.files, candidate=context)
        self.assertEqual(self.failed_checks()[0].status, "failed")
        self.assertFalse(_cache_state_path(self.files.parser_outputs).exists())
        with self.assertRaises(CommandExecutionError):
            run_validation(options=options, artifacts=self.files, candidate=context)
        self.assertEqual(self.parser.call_count, 2)

    def test_discovery_failure_cannot_overwrite_retargeted_validation_inputs(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("COMMON\tDATATYPE\t\ttype\tWGS\n\tST_COMMENT\t\tGenome Coverage\t1x\ndemo\tsource\t1..3\n")
        summary = self.files.validation_summary
        config = ann.parent / "config.toml"
        config.write_bytes((Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_bytes())
        genome = ann.parent / "genome.fa"
        genome.write_bytes(b">genome\nACG\n")
        for source in (ann, fasta, config, genome):
            link = ann.parent / "input.fa" if source == genome else source.with_suffix(source.suffix + ".link")
            link.symlink_to(source)
            original = source.read_bytes()
            prior = set(self.files.output_dir.glob("review-*"))

            def redirect(*args, link=link, original=original, **kwargs):
                summary.write_bytes(original)
                link.unlink()
                link.symlink_to(summary)
                raise MSSPackError("missing tools")

            with (
                self.subTest(source=source),
                patch("msspack.validation.require_installed", side_effect=redirect),
                redirect_stderr(io.StringIO()) as err,
                self.assertRaisesRegex(MSSPackError, "missing tools") as failure,
            ):
                validate_existing(
                    config_file=link if source == config else config,
                    ann_path=link if source == ann else ann, fasta_path=link if source == fasta else fasta,
                )
            self.assertEqual(link.read_bytes(), original)
            self.assertEqual(source.read_bytes(), original)
            self.assertIn(summary.name, str(failure.exception.__notes__))
            [attempt] = set(self.files.output_dir.glob("review-*")) - prior
            self.assertIn("short_wgs_entry", (attempt / "submission-review.tsv").read_text())
            audit = attempt / "submission-decisions.toml"
            self.assertEqual(list(tomllib.loads(audit.read_text())["approvals"].values()), [""])
            self.assertIn("0 approved, 1 unresolved", err.getvalue())
            summary.unlink()
        self.parser.assert_not_called()
        self.checker.assert_not_called()

    def test_moved_input_is_preserved_when_discovery_fails(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("COMMON\tDATATYPE\t\ttype\tWGS\n\tST_COMMENT\t\tGenome Coverage\t1x\ndemo\tsource\t1..3\n")
        summary = self.files.validation_summary
        approvals = ann.parent / "reviewed.toml"
        approvals.write_text("[approvals]\n")
        args = ["validate", "--ann", str(ann), "--fasta", str(fasta), "--review-exceptions-stdin"]
        for source in (ann, fasta, approvals, "submission-review.tsv", "submission-decisions.toml"):
            previous = set(self.files.output_dir.glob("review-*"))
            saved = {}

            def move(*args, source=source, previous=previous, saved=saved, **kwargs):
                [attempt] = set(self.files.output_dir.glob("review-*")) - previous
                path = attempt / source if isinstance(source, str) else source
                saved[path] = path.read_bytes()
                path.replace(summary)
                raise MSSPackError("missing tools")

            with (
                self.subTest(source=source), approvals.open() as stream, patch("sys.stdin", stream),
                patch("msspack.validation.require_installed", side_effect=move),
                redirect_stderr(io.StringIO()) as err,
            ):
                self.assertEqual(main(args), 1)
                self.assertIn("missing tools", err.getvalue())
                self.assertIn("0 approved, 1 unresolved", err.getvalue())
                [(path, original)] = saved.items()
                self.assertEqual(summary.read_bytes(), original)
                summary.replace(path)
        self.parser.assert_not_called()
        self.checker.assert_not_called()

    def test_changed_input_link_stops_validation_even_if_target_bytes_match(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..3\n")
        link = ann.parent / "current.fa"
        other = ann.parent / "other.fa"
        link.symlink_to(fasta)
        other.write_bytes(fasta.read_bytes())

        def redirect(*args, **kwargs):
            link.unlink()
            link.symlink_to(other)
            return self.tools

        with patch("msspack.validation.require_installed", side_effect=redirect):
            with self.assertRaisesRegex(MSSPackError, "changed.*current.fa"):
                validate_existing(config_file=None, ann_path=ann, fasta_path=link)
        self.failed_checks()
        self.parser.assert_not_called()
        self.checker.assert_not_called()

    def test_ann_link_must_still_select_the_locked_submission(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("demo\tsource\t1..3\n")
        link = ann.parent / "current.ann"
        other = ann.parent / "other" / ann.name
        other.parent.mkdir()
        other.write_bytes(ann.read_bytes())
        link.symlink_to(ann)

        @contextmanager
        def redirect_at_lock(root):
            self.assertEqual(root, ann.parent.resolve())
            with output_directory_lock(root):
                link.unlink()
                link.symlink_to(other)
                yield

        with (
            patch("msspack.validation.output_directory_lock", redirect_at_lock),
            patch("msspack.validation.require_installed") as discover,
            self.assertRaisesRegex(MSSPackError, "changed.*current.ann"),
        ):
            validate_existing(config_file=None, ann_path=link, fasta_path=fasta)
        discover.assert_not_called()
        self.assertFalse(self.files.output_dir.exists())
        self.assertEqual(list(other.parent.iterdir()), [other])
        self.assertEqual(ann.read_bytes(), other.read_bytes())

    def test_discovery_cannot_redirect_a_protected_input_to_a_job_or_failure_summary(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("seq\tsource\t1..3\n")
        fasta.write_text(">seq\nATG\n")
        config = ann.parent / "config.toml"
        original = (Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_bytes()
        genome = ann.parent / "input.fa"
        genome.write_bytes(b">genome\nGCA\n")

        for source, destination in (
            (config, self.files.parser_log),
            (config, self.files.validation_summary),
            (genome, self.files.parser_log),
            ("submission-review.tsv", self.files.parser_log),
            ("submission-decisions.toml", self.files.validation_summary),
        ):
            reviewed = None
            prior = set(self.files.output_dir.glob("review-*"))

            def redirect(*args, protected=source, target=destination, prior=prior, **kwargs):
                nonlocal reviewed
                if isinstance(protected, str):
                    protected = next(p for p in self.files.output_dir.glob("review-*/" + protected)
                                     if not p.is_symlink() and p.parent not in prior)
                    reviewed = protected
                # Keep the digest identical. The output would overwrite a reviewed input.
                protected.replace(target)
                protected.symlink_to(target)
                return self.tools

            config.write_bytes(original)
            with self.subTest(source=source, path=destination), patch(
                "msspack.validation.require_installed", side_effect=redirect,
            ):
                with self.assertRaisesRegex(MSSPackError, f"validation input.*{destination.name}"):
                    validate_existing(config_file=config, ann_path=ann, fasta_path=fasta)
                self.parser.assert_not_called()
                self.checker.assert_not_called()
                self.assertEqual(config.read_bytes(), original)
                if source == genome:
                    self.assertEqual(source.read_bytes(), b">genome\nGCA\n")
                if source == "submission-decisions.toml":
                    self.assertEqual(tomllib.loads(destination.read_text()), {"approvals": {}})
                elif source == "submission-review.tsv":
                    self.assertEqual(destination.read_text(), "warning\tentry\tfeature\tlocus_tag\tlocation\tdetail\n")
            (reviewed or source).unlink()

    def test_ambiguous_annotation_rows_cannot_hide_findings_before_discovery(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        fasta.write_text(">seq\n" + "A" * 1000 + "\n")
        diagnostic = ann.parent / "diagnostic.tsv"
        for feature, codes in (
            ("\tassembly_gap \t1..1000\testimated_length\tunknown\n", ["long_unknown_gap"]),
            ("\tCDS\t1..120\tcodon_start \t4\n", ["unreviewed_codon_start"]),
            ("\tCDS\t1..120\tcodon_start\t1\n\t\t\t\t4\n", []),
            ("\tCDS\t1..120\n\t\t2..5\tnote\tignored location\n", []),
        ):
            with self.subTest(feature=feature), patch("msspack.validation.require_installed") as discover:
                original = "seq\tsource\t1..1000\n" + feature
                ann.write_text(original)
                with self.assertRaisesRegex(MSSPackError, "ambiguous_annotation_row") as error:
                    validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
                discover.assert_not_called()
                self.assertFalse(self.files.validation_summary.exists())
                reports = self.files.output_dir.glob("review-*/submission-review.tsv")
                [report] = [path for path in reports if str(path) in str(error.exception)]
                with redirect_stdout(io.StringIO()):
                    self.assertEqual(main(["review-submission", "--ann", str(ann), "--output", str(diagnostic)]), 0)
                self.assertEqual(ann.read_text(), original)
                self.assertEqual(report.read_bytes(), diagnostic.read_bytes())
                with diagnostic.open(newline="") as stream:
                    rows = list(csv.DictReader(stream, delimiter="\t"))
                self.assertCountEqual([r["warning"] for r in rows], ["ambiguous_annotation_row", *codes])
                self.assertIn("line", rows[0]["detail"])
                audit = report.with_name("submission-decisions.toml").read_text()
                self.assertEqual(audit.count("cannot approve"), len(rows))
                self.assertEqual(tomllib.loads(audit)["approvals"], {})

    def test_blank_wgs_coverage_warns_and_runs_both_tools(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        body = (
            "COMMON\tDATATYPE\t\ttype\tWGS\n"
            "\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"
            "\t\t\tGenome Coverage\t   \n"
            "seq\tsource\t1..1000\n"
        )
        ann.write_text(body)
        fasta.write_text(">seq\n" + "A" * 1000 + "\n")
        with patch("msspack.validation.require_installed", return_value=self.tools) as discover:
            with redirect_stderr(io.StringIO()) as err:
                validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            self.assertRegex(err.getvalue(), "0 approved, 1 unresolved.*missing_genome_coverage=1")
            discover.assert_called_once()
            self.parser.assert_called_once()
            self.checker.assert_called_once()
            self.assertTrue(self.files.validation_summary.is_file())
            [report] = self.files.output_dir.glob("review-*/submission-review.tsv")
            audit = report.with_name("submission-decisions.toml")
            for path in (report, audit):
                self.assertIn(str(path), err.getvalue())
            self.assertIn("missing_genome_coverage\tCOMMON\tST_COMMENT", report.read_text())
            [key] = tomllib.loads(audit.read_text())["approvals"]
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta,
                              review_exceptions={key: "Synthetic record testing absent coverage"})
            self.assertEqual(discover.call_count, 2)
            self.assertEqual(ann.read_text(), body)
            ann.write_text(body.replace("   ", "Unknown"))
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            self.assertEqual(discover.call_count, 3)
            self.assertEqual(self.parser.call_count, 2)
            self.assertEqual(self.checker.call_count, 2)

    def test_incomplete_metadata_and_repeated_dates_stop_before_discovery(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        fasta.write_text(">seq\nATG\n")
        source = "seq\tsource\t1..3\n"
        date = "COMMON\tDATE\t\thold_date\t20320229\n"
        for body, code in (
            (source + "\tsource\t2..3\tstrain\tOther\n", "unreviewed_source"),
            ("COMMON\tsource\t\tstrain\tA\n\tsource\t\tstrain\tB\n" + source, "unreviewed_source"),
            ("COMMON\tDATATYPE\t\ttype\tWGS\n\tST_COMMENT\t\tGenome Coverage\t1x\n"
             "seq\tsource\t1..>3\n", "unreviewed_source"),
            (date + "\tDATE\t\thold_date\t20330301\n" + source, "invalid_hold_date"),
            (date + date + source, "invalid_hold_date"),
        ):
            with self.subTest(body=body), patch("msspack.validation.require_installed") as discover:
                ann.write_text(body)
                with self.assertRaisesRegex(MSSPackError, f"1 error .*{code}") as error:
                    validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
                discover.assert_not_called()
                self.assertFalse(self.files.validation_summary.exists())
                reports = self.files.output_dir.glob("review-*/submission-review.tsv")
                [report] = [path for path in reports if str(path) in str(error.exception)]
                audit = report.with_name("submission-decisions.toml").read_text()
                self.assertIn(f"{code} (error, cannot approve)", audit)
                self.assertEqual(tomllib.loads(audit)["approvals"], {})

    def test_locationless_common_cds_is_diagnosed_before_tool_discovery(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        source = "seq\tsource\t1..3\n"
        ann.write_text("COMMON\tCDS\t\tcodon_start\t4\n" + source)
        fasta.write_text(">seq\nATG\n")
        diagnostic = ann.parent / "diagnostic.tsv"
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(["review-submission", "--ann", str(ann), "--output", str(diagnostic)]), 0)
        with diagnostic.open(newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(
            [(r["warning"], r["entry"], r["feature"], r["location"]) for r in rows],
            [("unreviewed_cds_location", "COMMON", "CDS", ""),
             ("unreviewed_codon_start", "COMMON", "CDS", "")],
        )
        with patch("msspack.validation.require_installed", return_value=self.tools) as discover:
            with self.assertRaisesRegex(MSSPackError, "2 errors.*unreviewed_cds_location.*unreviewed_codon_start"):
                validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            discover.assert_not_called()
            self.assertFalse(self.files.validation_summary.exists())
            [report] = self.files.output_dir.glob("review-*/submission-review.tsv")
            self.assertEqual(report.read_bytes(), diagnostic.read_bytes())
            self.assertEqual(report.with_name("submission-decisions.toml").read_text().count("cannot approve"), 2)

            ann.write_text("COMMON\tDATE\t\thold_date\t20320229\n\tsource\t\tstrain\tExample\n" + source)
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            discover.assert_called_once()

    def test_validate_config_approvals_and_explicit_overrides_on_tool_cache_hits(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        ann.write_text("COMMON\tDATATYPE\t\ttype\tWGS\n\tST_COMMENT\t\tGenome Coverage\t1x\ndemo\tsource\t1..3\n")
        config = ann.parent / "config.toml"
        original = (Path(__file__).parent / "fixtures/minimal_pack/config.toml").read_text()
        config.write_text(original)
        args = ["validate", "--config", str(config), "--ann", str(ann), "--fasta", str(fasta)]

        def validate(exceptions=None):
            return validate_existing(config_file=config, ann_path=ann, fasta_path=fasta, review_exceptions=exceptions)

        with redirect_stderr(io.StringIO()) as err:
            initial = validate()
        self.assertRegex(err.getvalue(), "0 approved, 1 unresolved.*short_wgs_entry=1")
        [audit] = self.files.output_dir.glob("review-*/submission-decisions.toml")
        [key] = tomllib.loads(audit.read_text())["approvals"]
        entry = f'{key} = "Deliberate three-base WGS record for the tool cache test"'
        configured = original.replace("[project.approvals]", "[project.approvals]\n" + entry)
        config.write_text(configured)
        outputs = validate()
        with redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()) as err:
            self.assertEqual(main(args), 0)
        self.assertIn("1 approved, 0 unresolved", err.getvalue())
        self.assertEqual(stdout.getvalue().splitlines(), list(map(str, outputs.values())))
        with patch("msspack.validation.require_installed", return_value=self.tools) as discover:
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(validate({}), initial)
            self.assertIn("0 approved, 1 unresolved", err.getvalue())
            with (patch("sys.stdin", io.StringIO("[approvals]\n")), redirect_stderr(io.StringIO()) as err,
                  redirect_stdout(io.StringIO()) as stdout):
                self.assertEqual(main([*args, "--review-exceptions-stdin"]), 0)
            self.assertIn("0 approved, 1 unresolved", err.getvalue())
            self.assertEqual(stdout.getvalue().splitlines(), list(map(str, initial.values())))
            self.assertEqual(config.read_text(), configured)
            config.write_text(original)
            with redirect_stderr(io.StringIO()) as err:
                self.assertEqual(validate(), initial)
            self.assertIn("0 approved, 1 unresolved", err.getvalue())
            self.assertEqual(discover.call_count, 3)
            records = self.files.output_dir.glob("review-*/submission-decisions.toml")
            self.assertCountEqual([tomllib.loads(p.read_text())["approvals"][key] for p in records],
                                  [""] * 4 + [tomllib.loads(entry)[key]] * 2)
        with patch("sys.stdin", io.StringIO("[approvals]\n" + entry)), redirect_stdout(io.StringIO()):
            self.assertEqual(main([*args, "--review-exceptions-stdin"]), 0)
        self.assertEqual(config.read_text(), original)
        self.parser.assert_called_once()
        self.checker.assert_called_once()

        def revoke(*args, **kwargs):
            config.write_text(original)
            return self.tools

        config.write_text(configured)
        with patch("msspack.validation.require_installed", side_effect=revoke):
            with self.assertRaisesRegex(MSSPackError, "changed.*config.toml"):
                validate()

    def test_review_stays_current_through_discovery_scheduling_and_cached_validation(self) -> None:
        ann, fasta = self.files.ann_path, self.files.fasta_path
        source = "seq\tsource\t1..3\n"
        ann.write_text("COMMON\tDATATYPE\t\ttype\tWGS\n\tST_COMMENT\t\tGenome Coverage\t1x\n" + source)
        fasta.write_text(">seq\nATG\n")
        approvals = {}

        def validate():
            return validate_existing(config_file=None, ann_path=ann, fasta_path=fasta, review_exceptions=approvals)

        with (patch("msspack.validation.require_installed", side_effect=MSSPackError("missing tools")),
              redirect_stderr(io.StringIO()) as err, self.assertRaisesRegex(MSSPackError, "missing tools")):
            validate()
        self.assertRegex(err.getvalue(), "0 approved, 1 unresolved.*short_wgs_entry=1")
        self.failed_checks()
        [decisions] = self.files.output_dir.glob("review-*/submission-decisions.toml")
        [key] = tomllib.loads(decisions.read_text())["approvals"]
        approved = {key: "Three-base WGS entry to test validation scheduling"}

        def change_fasta(*args, **kwargs):
            fasta.write_text(">seq\nTGA\n")
            return self.tools

        def revoke(*args, **kwargs):
            approvals.clear()
            return self.tools

        def revoke_before_start(jobs, **kwargs):
            revoke()
            run_named_jobs(jobs, **kwargs)

        for method, change in (("require_installed", change_fasta), ("require_installed", revoke),
                               ("run_named_jobs", revoke_before_start)):
            approvals.update(approved)
            fasta.write_text(">seq\nATG\n")
            with self.subTest(change=change.__name__), patch(f"msspack.validation.{method}", side_effect=change):
                with self.assertRaisesRegex(MSSPackError, "changed"):
                    validate()
                self.failed_checks()
                self.parser.assert_not_called()
                self.checker.assert_not_called()

        def redirect_log(*args, **kwargs):
            self.files.parser_log.symlink_to(decisions)
            return self.tools

        approvals.update(approved)
        with patch("msspack.validation.require_installed", side_effect=redirect_log):
            with self.assertRaisesRegex(MSSPackError, "parser.log"):
                validate()
        self.assertEqual(approvals, approved)
        self.files.parser_log.unlink()
        self.parser.assert_not_called()
        self.checker.assert_not_called()

        job_counts = []

        def revoke_after_jobs(jobs, **kwargs):
            job_counts.append(len(jobs))
            run_named_jobs(jobs, **kwargs)
            revoke()

        with patch("msspack.validation.run_named_jobs", side_effect=revoke_after_jobs):
            for cached in (False, True):
                approvals.update(approved)
                with self.subTest(cached=cached), self.assertRaisesRegex(MSSPackError, "exceptions changed"):
                    validate()
                self.failed_checks()
        self.assertEqual(job_counts, [2, 0])
        self.parser.assert_called_once()
        self.checker.assert_called_once()
