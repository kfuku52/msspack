import csv
import io
import json
import shutil
import tomllib
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from fixture_reviews import cached_report, copy_review_fixture
from msspack import config as config_module
from msspack import ddbj_tools, execution, output_state, utils, validation
from msspack.cli import main
from msspack.pipeline import PipelineContext, run_pipeline
from msspack.submission_checks import write_candidate_review
from msspack.submission_exceptions import ReviewContext
from msspack.submission_review import submission_warnings, write_submission_review
from msspack.utils import MSSPackError
from msspack.validation import run_validation, validate_existing, write_validation_not_run_summary
from msspack.workflow import run_all


def substitute_findings(rows):
    """Read the real candidate, then inject a damaged result before serialization."""
    def generate(*args, **kwargs):
        list(submission_warnings(*args, **kwargs))
        return rows

    return patch("msspack.submission_review.submission_warnings", side_effect=generate)


@patch.dict("os.environ", MSSPACK_DB_DIR="")
class PackReviewIntegrityTests(unittest.TestCase):
    def test_java_wrappers_consume_reviewed_pair_even_if_originals_temporarily_change(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config = base / "config.toml"
        config.write_text(config.read_text().replace("validate_with_parser = false", "validate_with_parser = true")
                          .replace("validate_with_transchecker = false", "validate_with_transchecker = true")
                          .replace("[pipeline]", "[pipeline]\nvalidate_in_parallel = false"))
        work = base / "build/Fixture/.msspack-work/final"
        ann, fasta = work / "Fix.ann.txt", work / "Fix.fasta"
        pair = (base / "expected.ann.txt").read_bytes(), (base / "expected.fasta").read_bytes()
        tools = {}
        for name in ("parser", "transchecker"):
            tools[name] = ddbj_tools.ToolInstallation(name, "1", "", base / name)
            tools[name].root.mkdir()
        seen = []

        def invoke(*, command, log_path, **kwargs):
            def argument(flag):
                return Path(command[command.index(flag) + 1])

            try:
                ann.write_bytes(pair[0].replace(b"ctg1", b"other"))
                fasta.write_bytes(pair[1].replace(b"ATGAAATAA", b"ATGCCCTAA"))
                seen.append((argument("-x").read_bytes(), argument("-s").read_bytes()))
                log_path.write_text("finished\n")
                if "-o" in command:
                    sequence = seen[-1][1].splitlines()[1]
                    argument("-t").write_bytes(b">ctg1\n" + sequence + b"\n")
                    argument("-o").write_bytes(b">ctg1\n" + (b"MK\n" if sequence == b"ATGAAATAA" else b"MP\n"))
            finally:
                ann.write_bytes(pair[0])
                fasta.write_bytes(pair[1])

        with (
            patch("msspack.pipeline.list_installed", return_value={}),
            patch("msspack.validation.require_installed", return_value=tools),
            patch("msspack.ddbj_tools._run_with_java", side_effect=invoke),
        ):
            for attempt in ("fresh", "cached"):
                with self.subTest(attempt=attempt):
                    final = run_pipeline(config).final
                    self.assertEqual((final / "transChecker.aa.fasta").read_bytes(), b">ctg1\nMK\n")
                    self.assertEqual((final / "transChecker.nuc.fasta").read_bytes(), b">ctg1\nATGAAATAA\n")
                    self.assertEqual(seen, [pair, pair])

    def test_failed_stage_verification_cannot_remove_input_moved_to_review_cache(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config, source = base / "config.toml", base / "input.fa"
        original = source.read_bytes()
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        previous = {p.name: p.read_bytes() for p in active.iterdir()}
        step = PipelineContext.run_step
        moved = []

        def replace_record(ctx, **kwargs):
            result = step(ctx, **kwargs)
            if kwargs["name"] == "18.review-submission":
                record = execution._cache_state_path(kwargs["outputs"])
                self.assertTrue(record.is_file())
                moved.append(source.replace(record))
            return result

        with patch.object(PipelineContext, "run_step", replace_record), self.assertRaisesRegex(MSSPackError, "cache"):
            run_pipeline(config, validate=False)
        self.assertEqual(moved[0].read_bytes(), original)
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, previous)
        moved[0].replace(source)
        with patch("msspack.pipeline.write_candidate_review", wraps=write_candidate_review) as regenerate:
            run_pipeline(config, validate=False)
            regenerate.assert_called_once()

    def test_disabled_validation_cannot_publish_a_substituted_pass(self) -> None:
        config = copy_review_fixture(self) / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        name = "ddbj-validation-summary.json"
        original = (active / name).read_bytes()

        def substitute(**kwargs):
            summary = write_validation_not_run_summary(**kwargs)
            summary.path.write_bytes(original.replace(b"not_run", b"passed"))
            return summary

        with (
            patch("msspack.pipeline.write_validation_not_run_summary", side_effect=substitute),
            self.assertRaisesRegex(MSSPackError, name),
        ):
            run_pipeline(config, validate=False, review_exceptions={})
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual((active / name).read_bytes(), original)

    def test_review_cannot_move_project_input_into_validation_summary_and_lose_it(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config, source = base / "config.toml", base / "input.fa"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = source.read_bytes()
        summary = out.root / ".msspack-work/final/ddbj-validation-summary.json"
        step = PipelineContext.run_step

        def after_review(ctx, **kwargs):
            result = step(ctx, **kwargs)
            if kwargs["name"] == "18.review-submission":
                source.replace(summary)
            return result

        for validate in (False, True):
            with self.subTest(validate=validate), patch.object(PipelineContext, "run_step", after_review):
                with self.assertRaisesRegex(MSSPackError, f"overwrite.*{summary.name}"):
                    run_pipeline(config, validate=validate)
                self.assertEqual(summary.read_bytes(), original)
                self.assertEqual(out.final.resolve(), active)
                summary.replace(source)

    def test_relocated_validation_summary_must_still_match_the_job(self) -> None:
        config = copy_review_fixture(self) / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        name = "ddbj-validation-summary.json"
        original = (active / name).read_bytes()
        stamp = output_state._published_signatures

        def damage(directory, sources):
            path = directory / name
            path.write_bytes(path.read_bytes().replace(b"not_run", b"passed"))
            return stamp(directory, sources)

        with (
            patch("msspack.output_state._published_signatures", side_effect=damage),
            self.assertRaisesRegex(MSSPackError, name),
        ):
            run_pipeline(config, validate=False, review_exceptions={})
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual((active / name).read_bytes(), original)

    def test_validation_outputs_must_survive_cache_hits_and_publication(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config = base / "config.toml"
        config.write_text(config.read_text().replace("validate_with_transchecker = false",
                                                    "validate_with_transchecker = true"))
        tool = SimpleNamespace(root=base / "tools", version="1")
        tool.root.mkdir()
        protein = b">seq.1\nM\n"

        def translate(*args, log_path, aa_out, nuc_out, **kwargs):
            log_path.write_text("ok\n")
            aa_out.write_bytes(protein)
            nuc_out.write_text(">seq.1\nATG\n")

        def truncate(jobs, **kwargs):
            self.assertEqual(jobs, [])
            execution.run_named_jobs(jobs, **kwargs)
            translated.write_bytes(b"")

        def change_before_publication(**kwargs):
            result = run_validation(**kwargs)
            translated.unlink()
            return result

        with (
            patch("msspack.pipeline.list_installed", return_value={}),
            patch("msspack.validation.require_installed", return_value={"transchecker": tool}),
            patch("msspack.validation.run_transchecker", side_effect=translate) as checker,
        ):
            out = run_pipeline(config)
            active = out.final.resolve()
            previous = {p.name: p.read_bytes() for p in active.iterdir()}
            translated = out.root / ".msspack-work/final/transChecker.aa.fasta"
            self.assertEqual(previous[translated.name], protein)
            for target, change in (("validation.run_named_jobs", truncate),
                                   ("pipeline.run_validation", change_before_publication)):
                with self.subTest(target=target), patch(f"msspack.{target}", side_effect=change):
                    with redirect_stderr(io.StringIO()) as err, self.assertRaisesRegex(MSSPackError, translated.name):
                        run_pipeline(config)
                    self.assertRegex(err.getvalue(), "0 approved, 3 unresolved.*short_cds=1")
                    self.assertEqual(out.final.resolve(), active)
                    self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, previous)
                    if change is truncate:
                        checker.assert_called_once()
                        results = json.loads((translated.parent / "ddbj-validation-summary.json").read_text())
                        self.assertEqual(results["checks"]["transchecker"]["status"], "failed")
                run_pipeline(config)
                self.assertEqual(translated.read_bytes(), protein)
                self.assertEqual((out.final / translated.name).read_bytes(), protein)
        self.assertEqual(checker.call_count, 3)

    def test_publication_checks_only_the_selected_generation(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        retained = out.final.resolve().parent
        original = Path.iterdir

        def entries(directory):
            if directory == retained:
                self.fail("Publication scanned retained generations")
            return original(directory)

        with patch.object(Path, "iterdir", entries):
            for approvals in (None, {}, {}):
                result = run_pipeline(config, validate=False, review_exceptions=approvals)
                audit = (result.final / "submission-decisions.toml").read_text()
                self.assertEqual(audit.count("(pending)"), 0 if approvals is None else 3)

    def test_official_cache_lookup_cannot_validate_a_different_reviewed_ann(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config = base / "config.toml"
        config.write_text(config.read_text().replace("validate_with_parser = false", "validate_with_parser = true")
                          .replace("validate_with_transchecker = false", "validate_with_transchecker = true"))
        step = PipelineContext.run_step

        def source_only(ctx, **kwargs):
            ran = step(ctx, **kwargs)
            if kwargs["name"] == "17.render-final-annotation":
                ann = ctx.outputs.ann_path
                ann.write_bytes(ann.read_bytes().split(b"\tmRNA\t")[0])
            return ran

        def finish(*args, log_path, **kwargs):
            log_path.write_text("ok\n")
            if "aa_out" in kwargs:
                kwargs["aa_out"].touch()
                kwargs["nuc_out"].touch()

        reuse = validation._ValidationJob.reuse
        scheduled = []

        def lookup(job):
            if job.component in scheduled:
                return reuse(job)
            scheduled.append(job.component)
            current = ann.read_bytes()
            self.assertIn(b"\tCDS\t", current)
            ann.write_bytes(previous[ann.name])
            try:
                return reuse(job)
            finally:
                ann.write_bytes(current)

        tool = SimpleNamespace(root=base / "tools", version="1")
        tool.root.mkdir()
        with (
            patch("msspack.pipeline.list_installed", return_value={}),
            patch("msspack.validation.require_installed", return_value=dict.fromkeys(("parser", "transchecker"), tool)),
            patch("msspack.validation.run_parser", side_effect=finish) as parser,
            patch("msspack.validation.run_transchecker", side_effect=finish) as checker,
        ):
            with patch.object(PipelineContext, "run_step", source_only):
                out = run_pipeline(config)
            active = out.final.resolve()
            previous = {p.name: p.read_bytes() for p in active.iterdir()}
            ann = out.root / ".msspack-work/final" / out.ann_path.name
            self.assertNotIn(b"\tCDS\t", previous[ann.name])
            with (
                patch.object(validation._ValidationJob, "reuse", lookup),
                redirect_stderr(io.StringIO()) as err,
                self.assertRaisesRegex(MSSPackError, "annotation CDS=1, AA=0, nucleotide=0"),
            ):
                run_pipeline(config)
        self.assertCountEqual(scheduled, ["parser", "transchecker"])
        self.assertEqual((parser.call_count, checker.call_count), (2, 2))
        self.assertRegex(err.getvalue(), "0 approved, 3 unresolved.*short_cds=1")
        self.assertEqual(json.loads((ann.parent / "ddbj-validation-summary.json").read_text())["status"], "failed")
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, previous)

    def test_cache_lookup_cannot_authorize_a_different_candidate(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        ann = out.root / ".msspack-work/final" / out.ann_path.name
        good = before[ann.name]
        invalid = good.replace(b"codon_start\t1", b"codon_start\t4")
        self.assertNotEqual(good, invalid)
        step = PipelineContext.run_step

        def stage_invalid(ctx, **kwargs):
            ran = step(ctx, **kwargs)
            if kwargs["name"] == "17.render-final-annotation":
                ann.write_bytes(invalid)
            return ran

        def lookup(*args, **kwargs):
            self.assertEqual(ann.read_bytes(), invalid)
            ann.write_bytes(good)
            try:
                return execution.is_up_to_date(*args, **kwargs)
            finally:
                ann.write_bytes(invalid)

        with patch.object(PipelineContext, "run_step", stage_invalid):
            with (
                patch("msspack.pipeline.is_up_to_date", side_effect=lookup) as check,
                self.assertRaisesRegex(MSSPackError, "unreviewed_codon_start|review input changed"),
            ):
                run_pipeline(config, validate=False, review_exceptions={})
            check.assert_called_once()
            with self.assertRaisesRegex(MSSPackError, "unreviewed_codon_start"):
                run_pipeline(config, validate=False, review_exceptions={})
        self.assertIn("unreviewed_codon_start", cached_report(out.root).read_text())
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)

    def test_cached_report_must_match_the_digest_that_authorized_reuse(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = (active / "submission-review.tsv").read_bytes()
        header = original.splitlines(keepends=True)[0]

        def lookup(*args, **kwargs):
            report.write_bytes(original)
            cache.write_bytes(state)
            try:
                return execution.is_up_to_date(*args, **kwargs)
            finally:
                report.write_bytes(header)
                if stale:
                    record = json.loads(state)
                    record["cache_key"]["implementation"] = "obsolete"
                    record["outputs"][str(report)] = execution._fingerprint(report)
                    cache.write_text(json.dumps(record))

        for stale in (False, True):
            active = out.final.resolve()
            report = cached_report(out.root)
            cache = execution._cache_state_path([report])
            state = cache.read_bytes()
            report.write_bytes(header)
            with (
                self.subTest(stale=stale),
                patch("msspack.pipeline.is_up_to_date", side_effect=lookup) as check,
                self.assertRaisesRegex(MSSPackError, "changed.*submission-review"),
            ):
                run_pipeline(config, validate=False, review_exceptions={})
            check.assert_called_once()
            self.assertEqual(out.final.resolve(), active)
            run_pipeline(config, validate=False, review_exceptions={})
            self.assertEqual((out.final / report.name).read_bytes(), original)
            self.assertEqual((out.final / "submission-decisions.toml").read_text().count("(pending)"), 3)

    def test_publisher_cannot_reuse_approved_generation_for_pending_decisions(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        signatures = output_state._source_signatures

        def substitute(files):
            audit = next(p for p in files if p.name == "submission-decisions.toml")
            pending = audit.read_bytes()
            self.assertEqual(pending.count(b"(pending)"), 3)
            audit.write_bytes(before[audit.name])
            try:
                return signatures(files)
            finally:
                audit.write_bytes(pending)

        with (
            patch("msspack.output_state._source_signatures", side_effect=substitute) as sampled,
            redirect_stderr(io.StringIO()) as err,
            self.assertRaisesRegex(MSSPackError, "changed.*submission-decisions"),
        ):
            run_pipeline(config, validate=False, review_exceptions={})
        sampled.assert_called_once()
        self.assertIn("0 approved, 3 unresolved", err.getvalue())
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)
        self.assertEqual(json.loads(out.manifest_path.read_text())["publications"]["nuclear"]["status"], "failed")
        run_pipeline(config, validate=False, review_exceptions={})
        self.assertEqual((out.final / "submission-decisions.toml").read_text().count("(pending)"), 3)

    def test_python_approval_override_is_bound_before_loading_config(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        approved = tomllib.loads(config.read_text())["project"]["approvals"]
        supplied = {}
        load = config_module._load_config

        def add_approvals(path):
            supplied.update(approved)
            return load(path)

        for build, options in ((run_pipeline, {}), (run_all, {"run_busco": False})):
            supplied.clear()
            with (
                self.subTest(build=build.__name__),
                patch("msspack.config._load_config", side_effect=add_approvals),
                self.assertRaisesRegex(MSSPackError, "exceptions changed"),
            ):
                build(config, validate=False, review_exceptions=supplied, **options)
            self.assertEqual(out.final.resolve(), previous)

    def test_substituted_candidate_stream_cannot_validate_publish_or_seed_review_cache(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        original_open = Path.open
        alternate = base / "alternate"
        for index, source in enumerate((out.ann_path, out.fasta_path)):
            cached_report(out.root).unlink()
            alternate.write_bytes(b"ctg1\tsource\t1..3\n" if index == 0 else b">ctg1\nACG\n")
            reads = []

            def substitute(path, *args, source=source, reads=reads, **kwargs):
                if path.name == source.name and not reads:
                    reads.append(path)
                    path = alternate
                return original_open(path, *args, **kwargs)

            def write(*args, substitute=substitute, **kwargs):
                with patch.object(Path, "open", substitute):
                    return write_submission_review(*args, **kwargs)

            with (
                self.subTest(input=source.name),
                patch("msspack.submission_checks.write_submission_review", side_effect=write),
                patch("msspack.pipeline.run_validation") as official,
            ):
                with self.assertRaisesRegex(MSSPackError, f"review input changed.*{source.name}"):
                    run_pipeline(config, validate=True, review_exceptions={})
                official.assert_not_called()
                self.assertEqual(len(reads), 1)
                self.assertEqual(out.final.resolve(), active)
                self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)
            with patch("msspack.pipeline.write_candidate_review", wraps=write_candidate_review) as generate:
                run_pipeline(config, validate=False)
                generate.assert_called_once()
            self.assertEqual(cached_report(out.root).read_bytes(), before["submission-review.tsv"])

    def test_missing_layout_errors_block_fresh_and_cached_publication(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = {p.name: p.read_bytes() for p in active.iterdir()}
        ann, report = base / "damaged.ann", base / "diagnostic.tsv"
        for text, error, count, warnings in (
            ("COMMON\tDATATYPE\t\ttype\tWGS\n\tsource\t1..9\nseq\tsource\t1..1000\n",
             "reserved_entry_name", 1, ["short_wgs_entry", "missing_genome_coverage"]),
            ("COMMON\tDATE\t\thold_date\t20320101\nseq\tsource\t1..9\n"
             "next\tsource\t1..9\n\tDATE\t\thold_date\t20320102\n",
             "misplaced_hold_date", 1, ["inconsistent_hold_date"]),
            ("seq\tsource\t1..300\n\tCDS\tjoin(1..120,151..240)\tlocus_tag\tA \n"
             "\tCDS\tjoin(1..120,151..260)\tlocus_tag\tB\n",
             "ambiguous_annotation_row", 1, ["shared_cds_segment", "shared_intron"]),
            ("seq\tsource\t1..300\n\tCDS\tjoin(1..120,151..240)\tlocus_tag\tA \n"
             "\tCDS\tjoin(1..120,151..250)\tlocus_tag\tB \n\tCDS\tjoin(1..120,151..260)\tlocus_tag\tC\n",
             "ambiguous_annotation_row", 2, ["shared_cds_segment", "shared_intron"]),
        ):
            ann.write_text(text)
            write_candidate_review(ann, report)
            with report.open(newline="") as handle:
                _, *findings = csv.reader(handle, delimiter="\t")
            self.assertEqual([r[0] for r in findings[:count]], [error] * count)
            rows = findings[count:]
            self.assertEqual([row[0] for row in rows], warnings)
            with patch("msspack.validation.run_validation") as official:
                with self.assertRaisesRegex(MSSPackError, f"{count} errors? .*{error}={count}.*{len(rows)} unresolved"):
                    validate_existing(config_file=None, ann_path=ann, fasta_path=out.fasta_path)
                official.assert_not_called()
            # Remove only the blockers and supply exact IDs for the remaining rows on reuse.
            cached_report(out.root).unlink()
            context = ReviewContext(out.ann_path, out.fasta_path)
            exact = {context.finding_id(i, row): "Exact approval" for i, row in enumerate(rows, 2)}
            with substitute_findings(rows) as generate:
                for approvals in ({}, exact):
                    with self.subTest(error=error, cached=bool(approvals)), self.assertRaisesRegex(
                        MSSPackError, "submission-review.tsv.*line 2",
                    ):
                        run_pipeline(config, validate=False, review_exceptions=approvals)
                    generate.assert_called_once()
                    self.assertFalse(cached_report(out.root).with_name("submission-decisions.toml").exists())
                    self.assertEqual(out.final.resolve(), active)
                    self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, original)

    def test_approval_changes_during_review_stop_publication_until_retry(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        approved = tomllib.loads(config.read_text())["project"]["approvals"]
        decisions = out.final / "submission-decisions.toml"
        supplied = approved.copy()

        def change_during_review(*args, **kwargs):
            write_candidate_review(*args, **kwargs)
            if supplied:
                supplied.clear()
            else:
                supplied.update(approved)

        for expected in (dict.fromkeys(approved, ""), approved):
            cached_report(out.root).unlink()
            active = out.final.resolve()
            before = decisions.read_bytes()
            with (
                patch("msspack.pipeline.write_candidate_review", side_effect=change_during_review) as generate,
                patch("msspack.pipeline.run_validation") as official,
                self.assertRaisesRegex(MSSPackError, "exceptions changed"),
            ):
                run_pipeline(config, validate=True, review_exceptions=supplied)
            generate.assert_called_once()
            official.assert_not_called()
            self.assertEqual(out.final.resolve(), active)
            self.assertEqual(decisions.read_bytes(), before)
            with redirect_stderr(io.StringIO()) as err:
                run_pipeline(config, validate=False, review_exceptions=supplied)
            self.assertIn("review (reused)", err.getvalue())
            self.assertEqual(tomllib.loads(decisions.read_text())["approvals"], expected)

    def test_replaced_decisions_stop_validation_and_publication_at_writer_exit(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = {p.name: p.read_bytes() for p in active.iterdir()}
        publish = utils._publish_temporary_file
        changed = []

        def replace_decisions(temporary, path, **kwargs):
            publish(temporary, path, **kwargs)
            if path.name == "submission-decisions.toml":
                text = path.read_text()
                self.assertEqual(text.count("(pending)"), 3)
                path.write_text(text.replace("(pending)", "(approved)").replace('= ""', '= "Not supplied"'))
                changed.append(path)

        with (
            patch("msspack.utils._publish_temporary_file", side_effect=replace_decisions),
            patch("msspack.pipeline.run_validation", wraps=run_validation) as build_tools,
            patch("msspack.validation.run_validation", return_value={}) as standalone_tools,
        ):
            with self.assertRaisesRegex(MSSPackError, "changed.*submission-decisions.toml"):
                run_pipeline(config, validate=True, review_exceptions={})
            with self.assertRaisesRegex(MSSPackError, "changed.*submission-decisions.toml"):
                validate_existing(config_file=None, ann_path=base / "expected.ann.txt", fasta_path=base / "expected.fasta")
            build_tools.assert_not_called()
            standalone_tools.assert_not_called()
        self.assertEqual(len(changed), 2)
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, original)

    def test_missing_location_errors_block_fresh_and_cached_publication(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = {p.name: p.read_bytes() for p in active.iterdir()}
        for code, entry, feature, location in (
            ("cds_product_review", "ctg1", "CDS", "other:1..90"),
            ("circular_organelle_draft_definition", "ctg1", "source", "other:1..90"),
            ("short_wgs_entry", "ctg1", "source", "1..1000"),
            ("short_cds", "ctg1", "CDS", "1..95"),
            ("unexpected_isolate", "COMMON", "source", ""),
            ("organelle_trna_gene_suffix", "COMMON", "tRNA", ""),
        ):
            cached_report(out.root).unlink()
            row = [code, entry, feature, "", location, "Inconsistent finding"]
            key = ReviewContext(out.ann_path, out.fasta_path).finding_id(2, row)
            with substitute_findings([row]) as generate:
                for approvals in ({}, {key: "Exact approval on cache hit"}):
                    with self.subTest(code=code, cached=bool(approvals)), self.assertRaisesRegex(
                        MSSPackError, "submission-review.tsv.*line 2",
                    ):
                        run_pipeline(config, validate=False, review_exceptions=approvals)
                    generate.assert_called_once()
                    self.assertFalse(cached_report(out.root).with_name("submission-decisions.toml").exists())
                    self.assertEqual(out.final.resolve(), active)
                    self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, original)

    def test_malformed_finding_blocks_fresh_and_content_verified_cached_review(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = {p.name: p.read_bytes() for p in active.iterdir()}
        cached_report(out.root).unlink()

        def wrong_feature(*args, **kwargs):
            for row in submission_warnings(*args, **kwargs):
                yield (*row[:2], "DATE", *row[3:]) if row[0] == "short_cds" else row

        with patch("msspack.submission_review.submission_warnings", side_effect=wrong_feature) as generate:
            for attempt in ("fresh", "cached"):
                with self.subTest(attempt=attempt), self.assertRaisesRegex(MSSPackError, "submission-review.tsv.*line"):
                    run_pipeline(config, validate=False, review_exceptions={})
                generate.assert_called_once()
                report = cached_report(out.root)
                self.assertIn("short_cds\tctg1\tDATE", report.read_text())
                self.assertFalse(report.with_name("submission-decisions.toml").exists())
                self.assertEqual(out.final.resolve(), active)
                self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, original)

    def test_redirected_review_cache_cannot_replace_project_or_published_inputs(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        cache = execution._cache_state_path([cached_report(out.root)])
        cache.parent.rename(base / "saved-cache")
        cache.parent.symlink_to(base, target_is_directory=True)
        original = config.read_bytes()
        (base / cache.name).symlink_to(config)
        with self.assertRaisesRegex(MSSPackError, "symlink"):
            run_pipeline(config, validate=False)
        self.assertEqual(config.read_bytes(), original)
        self.assertEqual(out.final.resolve(), active)
        self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)

    def test_replacement_before_review_cache_commit_cannot_authorize_retry(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        report = cached_report(out.root)
        original = report.read_bytes()
        header = original.splitlines(keepends=True)[0]
        save_cache = execution._write_cache_state

        def before_return(*args, **kwargs):
            report = args[1]
            count = write_submission_review(*args, **kwargs)
            self.assertEqual(count, 3)
            self.assertEqual(report.read_bytes(), original)
            report.write_bytes(header)
            return count

        def after_write(*args, **kwargs):
            report = args[1]
            write_candidate_review(*args, **kwargs)
            self.assertEqual(report.read_bytes(), original)
            report.write_bytes(header)

        def before_commit(outputs, *args, **kwargs):
            report = outputs[0]
            if report.name == "submission-review.tsv":
                self.assertEqual(report.read_bytes(), original)
                report.write_bytes(header)
            save_cache(outputs, *args, **kwargs)

        for method, change in (("submission_checks.write_submission_review", before_return),
                               ("pipeline.write_candidate_review", after_write),
                               ("execution._write_cache_state", before_commit)):
            report.unlink()
            with self.subTest(method=method), patch(f"msspack.{method}", side_effect=change):
                with self.assertRaisesRegex(MSSPackError, "changed.*submission-review"):
                    run_pipeline(config, validate=False, review_exceptions={})
            self.assertEqual(out.final.resolve(), previous)
            with patch("msspack.pipeline.write_candidate_review", wraps=write_candidate_review) as regenerate:
                with redirect_stderr(io.StringIO()) as err:
                    run_pipeline(config, validate=False, review_exceptions={})
                self.assertIn("0 approved, 3 unresolved", err.getvalue())
                regenerate.assert_called_once()
            report = cached_report(out.root)
            self.assertEqual(report.read_bytes(), original)
            self.assertEqual((out.final / report.name).read_bytes(), original)
            self.assertEqual((out.final / "submission-decisions.toml").read_text().count("(pending)"), 3)
            self.assertEqual((previous / report.name).read_bytes(), original)
            previous = out.final.resolve()

    def test_changed_prefix_reaches_review_with_previous_staged_hard_link(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        before = {p.name: p.read_bytes() for p in previous.iterdir()}
        work = out.root / ".msspack-work/final"
        stage = out.intermediate / "03.fasta.submission.fasta"
        self.assertTrue(stage.samefile(work / "Fix.fasta"))
        config.write_text(config.read_text().replace('locus_tag = "Fix"', 'locus_tag = "New"'))
        with redirect_stderr(io.StringIO()) as err:
            changed = run_pipeline(config, validate=False)
        self.assertIn("0 approved, 3 unresolved", err.getvalue())
        self.assertNotEqual(out.final.resolve(), previous)
        self.assertEqual(changed.ann_path.name, "New.ann.txt")
        self.assertEqual(changed.fasta_path.read_bytes(), before["Fix.fasta"])
        self.assertEqual({p.name: p.read_bytes() for p in previous.iterdir()}, before)
        self.assertTrue(stage.samefile(work / "New.fasta"))
        work = cached_report(out.root).parent
        self.assertEqual((work / "submission-review.tsv").read_bytes(),
                         before["submission-review.tsv"].replace(b"Fix_gene1", b"New_gene1"))
        pending = tomllib.loads((work / "submission-decisions.toml").read_text())["approvals"]
        self.assertEqual(tomllib.loads((changed.final / "submission-decisions.toml").read_text())["approvals"], pending)
        self.assertTrue(pending.keys().isdisjoint(tomllib.loads(before["submission-decisions.toml"].decode())["approvals"]))
        wgs, cds, ends = pending
        self.assertEqual(list(pending.values()), ["", "", ""])
        reviewed = tomllib.loads(
            f'[approvals]\n{wgs} = "Nine-base synthetic WGS contig for prefix test"\n'
            f'{cds} = "New_gene1 deliberately encodes the miniature test protein"\n'
            f'{ends} = "New_gene1 transcript intentionally shares both CDS ends"\n'
        )
        updated = run_pipeline(config, validate=False, review_exceptions=reviewed["approvals"])
        self.assertNotEqual(updated.final.resolve(), previous)
        self.assertEqual(updated.ann_path.name, "New.ann.txt")
        self.assertEqual(updated.fasta_path.read_bytes(), before["Fix.fasta"])
        self.assertIn("New_gene1", updated.ann_path.read_text())

    def test_common_contig_cannot_hide_among_ordinary_sequences(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        fasta, gff = base / "input.fa", base / "input.gff3"
        fasta.write_text(fasta.read_text().replace("ctg1", "COMMON") + ">ordinary\n" + "A" * 1200 + "\n")
        gff.write_text(gff.read_text().replace("ctg1", "COMMON"))
        with self.assertRaisesRegex(MSSPackError, "reserved_entry_name"):
            run_pipeline(config, validate=False)
        work = out.root / ".msspack-work/final"
        self.assertEqual(out.final.resolve(), previous)
        self.assertIn("ordinary\tsource", (work / "Fix.ann.txt").read_text())
        diagnostic = base / "diagnostic.tsv"
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(["review-submission", "--ann", str(work / "Fix.ann.txt"),
                                   "--output", str(diagnostic)]), 0)
        work = cached_report(out.root).parent
        for report in (diagnostic, work / "submission-review.tsv"):
            text = report.read_text()
            self.assertIn("reserved_entry_name\tCOMMON\tsource", text)
            self.assertIn("short_wgs_entry\tCOMMON\tsource", text)
            self.assertIn("short_cds\tCOMMON\tCDS", text)
        self.assertIn("reserved_entry_name\tCOMMON\tFASTA", (work / "submission-review.tsv").read_text())
        self.assertIn("reserved_entry_name (error, cannot approve)", (work / "submission-decisions.toml").read_text())

    def test_header_substitution_after_fresh_or_cached_review_cannot_publish(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        report = cached_report(out.root)
        original = report.read_bytes()
        header = original.splitlines(keepends=True)[0]
        self.assertNotEqual(original, header)
        step = PipelineContext.run_step
        ran = []

        def replace_report(ctx, **kwargs):
            result = step(ctx, **kwargs)
            if kwargs["name"] == "18.review-submission":
                ran.append(result)
                staged = Path(ctx.manifest.stages[-1].outputs[0])
                self.assertEqual(staged.read_bytes(), original)
                staged.write_bytes(header)
            return result

        with patch.object(PipelineContext, "run_step", replace_report):
            # The second attempt must regenerate the damaged cache entry.
            for fresh in (False, True):
                with self.subTest(fresh=fresh), self.assertRaisesRegex(MSSPackError, "changed.*submission-review"):
                    run_pipeline(config, validate=False)
                self.assertEqual(ran[-1], fresh)
                self.assertEqual(out.final.resolve(), previous)
                self.assertEqual((previous / report.name).read_bytes(), original)
        self.assertEqual(ran, [False, True])

    def test_resolved_fasta_cannot_be_overwritten_by_review_outputs(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        original = config.read_text()
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        fasta = (base / "input.fa").read_bytes()
        for name in ("submission-decisions.toml", "submission-review.tsv"):
            target = cached_report(out.root).with_name(name)
            target.write_bytes(fasta)
            config.write_text(original.replace("input.fa", f"missing/../{target.relative_to(base)}"))
            with self.subTest(name=name), redirect_stderr(io.StringIO()) as err:
                run_pipeline(config, validate=False, review_exceptions={})
            self.assertIn("0 approved, 3 unresolved", err.getvalue())
            self.assertFalse((base / "missing").exists())
            self.assertEqual(target.read_bytes(), fasta)
            self.assertNotEqual(out.final.resolve(), previous)
            self.assertEqual((out.final / "submission-review.tsv").read_bytes(),
                             (previous / "submission-review.tsv").read_bytes())
            self.assertEqual((out.final / "submission-decisions.toml").read_text().count("(pending)"), 3)

    def test_staged_fasta_and_disabled_summary_cannot_replace_aliased_input(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        original = (base / "input.fa").read_bytes()
        (base / "input.fa").unlink()
        for name in ("Fix.fasta", "ddbj-validation-summary.json"):
            target = out.root / ".msspack-work/final" / name
            target.unlink()
            target.write_bytes(original)
            (base / "input.fa").symlink_to(target)
            for validate in (False, True):
                with self.subTest(name=name, validate=validate), self.assertRaisesRegex(
                    MSSPackError, f"overwrite.*{name}",
                ):
                    run_pipeline(config, validate=validate)
                self.assertEqual(target.read_bytes(), original)
                self.assertEqual(out.final.resolve(), previous)
                self.assertEqual(out.fasta_path.read_bytes(), (base / "expected.fasta").read_bytes())
            (base / "input.fa").unlink()

    def test_revocation_during_generation_copy_stops_before_switch(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        audit = (previous / "submission-decisions.toml").read_bytes()
        revised = config.read_text().replace("Short entry", "Compact entry")
        config.write_text(revised)
        copy = shutil.copy2

        def revoke(source, target):
            result = copy(source, target)
            if target.name == "submission-decisions.toml":
                config.write_text("[project.approvals]\n")
            return result

        with patch("msspack.output_state.shutil.copy2", side_effect=revoke):
            with self.assertRaisesRegex(MSSPackError, "config or output changed"):
                run_pipeline(config, validate=False)
        self.assertEqual(config.read_text(), "[project.approvals]\n")
        self.assertEqual(out.final.resolve(), previous)
        self.assertEqual((out.final / "submission-decisions.toml").read_bytes(), audit)
        config.write_text(revised)
        run_pipeline(config, validate=False)
        self.assertIn("Compact entry", (out.final / "submission-decisions.toml").read_text())

    def test_revocation_during_generation_reuse_stops_before_success(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        before = {p.name: p.read_bytes() for p in previous.iterdir()}
        approvals = tomllib.loads(config.read_text())["project"]["approvals"]
        signatures = output_state._published_signatures

        def revoke(directory, sources):
            verified = signatures(directory, sources)
            self.assertEqual(directory, out.final)
            self.assertIsNotNone(verified)
            approvals.clear()
            return verified

        with patch("msspack.output_state._published_signatures", side_effect=revoke) as verify:
            with self.assertRaisesRegex(MSSPackError, "exceptions changed"):
                run_pipeline(config, validate=False, review_exceptions=approvals)
            verify.assert_called_once()
        self.assertEqual(out.final.resolve(), previous)
        self.assertEqual({p.name: p.read_bytes() for p in previous.iterdir()}, before)
        self.assertEqual(json.loads(out.manifest_path.read_text())["publications"]["nuclear"]["status"], "failed")
