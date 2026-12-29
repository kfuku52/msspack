import io
import json
import shutil
import tomllib
import unittest
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from fixture_reviews import cached_report, copy_review_fixture
from msspack import execution, output_state
from msspack.cli import main
from msspack.pipeline import PipelineContext, run_pipeline
from msspack.submission_checks import write_candidate_review
from msspack.submission_review import write_submission_review
from msspack.utils import MSSPackError


@patch.dict("os.environ", MSSPACK_DB_DIR="")
class PackReviewIntegrityTests(unittest.TestCase):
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
                with self.assertRaisesRegex(MSSPackError, "3 unresolved"):
                    run_pipeline(config, validate=False, review_exceptions={})
                regenerate.assert_called_once()
            report = cached_report(out.root)
            self.assertEqual(report.read_bytes(), original)
            self.assertEqual(out.final.resolve(), previous)
            self.assertEqual((previous / report.name).read_bytes(), original)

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
        with self.assertRaisesRegex(MSSPackError, "0 approved, 3 unresolved"):
            run_pipeline(config, validate=False)
        self.assertEqual(out.final.resolve(), previous)
        self.assertEqual({p.name: p.read_bytes() for p in previous.iterdir()}, before)
        self.assertTrue(stage.samefile(work / "New.fasta"))
        work = cached_report(out.root).parent
        self.assertEqual((work / "submission-review.tsv").read_bytes(),
                         before["submission-review.tsv"].replace(b"Fix_gene1", b"New_gene1"))
        pending = tomllib.loads((work / "submission-decisions.toml").read_text())["approvals"]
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
            with self.subTest(name=name), self.assertRaisesRegex(MSSPackError, "3 unresolved"):
                run_pipeline(config, validate=False, review_exceptions={})
            self.assertFalse((base / "missing").exists())
            self.assertEqual(target.read_bytes(), fasta)
            self.assertEqual(out.final.resolve(), previous)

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
