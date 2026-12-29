import gzip
import io
import json
import os
import shutil
import tempfile
import tomllib
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from fixture_reviews import cached_report, copy_review_fixture, include_fixture_variants
from msspack import output_state
from msspack.cli import main
from msspack.databases import CDD_DATA_FILES
from msspack.functional_annotation import write_empty_cdd_results
from msspack.pipeline import run_pipeline
from msspack.pipeline_plots import run_pipeline_plots
from msspack.report import run_html_report
from msspack.utils import MSSPackError
from msspack.validation import run_validation


@patch.dict("os.environ", MSSPACK_DB_DIR="")
class IntegrationPackTests(unittest.TestCase):
    def test_gzip_pack_lists_copies_and_reuses_review_before_plain_rebuild(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config = base / "config.toml"
        root = base / "build/Fixture"
        final = root / "final"
        plain = [final / "Fix.ann.txt", final / "Fix.fasta"]
        copies = [path.with_name(path.name + ".gz") for path in plain]
        args = ["pack", "--config", str(config), "--no-validate", "--gzip"]
        with redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(main(args), 0)
        self.assertEqual(stdout.getvalue().splitlines(), list(map(str, plain + copies)))
        self.assertIn("0 approved, 3 unresolved", stderr.getvalue())
        manifest = json.loads((root / "build-manifest.json").read_text())
        self.assertFalse(manifest["validation"]["enabled"])
        html = run_html_report(config).index_html.read_text()
        for key, source, copy in zip(("annotation", "fasta"), plain, copies, strict=True):
            expected = (base / source.name.replace("Fix", "expected")).read_bytes()
            self.assertEqual(source.read_bytes(), expected)
            self.assertEqual(gzip.decompress(copy.read_bytes()), expected)
            self.assertEqual(manifest["outputs"][key]["path"], str(source))
            self.assertEqual(manifest["outputs"][key + "_gz"]["path"], str(copy))
            self.assertIn(f'../final/{copy.name}', html)

        generation = final.resolve()
        report = (final / "submission-review.tsv").read_bytes()
        with redirect_stderr(io.StringIO()) as stderr:
            again = run_pipeline(config, validate=False, gzip=True)
        self.assertEqual(again.gzip_paths, tuple(copies))
        self.assertEqual(final.resolve(), generation)
        self.assertIn("reused", stderr.getvalue())
        self.assertIn("0 approved, 3 unresolved", stderr.getvalue())
        approvals = (base / "review.toml").read_text()
        with (
            patch("sys.stdin", io.StringIO(approvals)),
            redirect_stderr(io.StringIO()) as stderr,
            redirect_stdout(io.StringIO()),
        ):
            self.assertEqual(main([*args, "--review-exceptions-stdin"]), 0)
        self.assertIn("3 approved, 0 unresolved", stderr.getvalue())
        self.assertEqual(tomllib.loads((final / "submission-decisions.toml").read_text()), tomllib.loads(approvals))
        self.assertEqual((final / "submission-review.tsv").read_bytes(), report)
        with redirect_stderr(io.StringIO()) as stderr:
            rebuilt = run_pipeline(config, validate=False)
        self.assertIn("0 approved, 3 unresolved", stderr.getvalue())
        self.assertEqual(rebuilt.gzip_paths, ())
        self.assertFalse(list(final.glob("*.gz")))
        manifest = json.loads(rebuilt.manifest_path.read_text())
        self.assertEqual(manifest["stage_summary"]["ran"], 0)
        self.assertNotIn("annotation_gz", manifest["outputs"])
        self.assertNotIn("fasta_gz", manifest["outputs"])

    def test_gzip_still_blocks_on_cached_review_errors(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        fasta = base / "input.fa"
        fasta.write_text(fasta.read_text().rstrip() + "N" * 1000 + "A\n")
        with self.assertRaisesRegex(MSSPackError, "long_unknown_gap"):
            run_pipeline(config, validate=False)
        with (
            patch("msspack.pipeline.write_candidate_review") as regenerate,
            patch("msspack.output_state.atomic_gzip_writer") as compress,
            self.assertRaisesRegex(MSSPackError, "long_unknown_gap"),
        ):
            run_pipeline(config, validate=False, gzip=True)
        regenerate.assert_not_called()
        compress.assert_not_called()
        self.assertEqual(out.final.resolve(), active)
        self.assertFalse(list(out.final.glob("*.gz")))

    def test_gzip_publication_rechecks_copies_and_review_evidence_before_switching(self) -> None:
        config = copy_review_fixture(self) / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        signatures = output_state._published_signatures

        def damage(directory, sources):
            checked = signatures(directory, sources)
            self.assertIsNotNone(checked)
            (directory / name).write_bytes(b"changed after verification")
            return checked

        for name in ("Fix.fasta.gz", "submission-review.tsv", "submission-decisions.toml"):
            with (
                self.subTest(name=name),
                patch("msspack.output_state._published_signatures", side_effect=damage),
                self.assertRaisesRegex(MSSPackError, f"changed.*{name}"),
            ):
                run_pipeline(config, validate=False, gzip=True)
            self.assertEqual(out.final.resolve(), active)
            self.assertFalse(list(out.final.glob("*.gz")))
            self.assertEqual(json.loads(out.manifest_path.read_text())["status"], "failed")

    def test_gzip_keeps_official_validation_on_verified_plain_inputs(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        config.write_text(config.read_text().replace("validate_with_parser = false", "validate_with_parser = true")
                          .replace("validate_with_transchecker = false", "validate_with_transchecker = true"))
        tools = {}
        for name in ("parser", "transchecker"):
            tools[name] = SimpleNamespace(root=base / name, version="fixture")
            tools[name].root.mkdir()

        def validate(installation, *, ann_path, fasta_path, log_path, **kwargs):
            self.assertEqual(ann_path.name, "submission.ann.txt")
            self.assertEqual(fasta_path.name, "submission.fasta")
            self.assertEqual(ann_path.read_bytes(), (base / "expected.ann.txt").read_bytes())
            self.assertEqual(fasta_path.read_bytes(), (base / "expected.fasta").read_bytes())
            log_path.write_text("ok\n")
            if installation is tools["transchecker"]:
                kwargs["aa_out"].write_text(">ctg1\nMK\n")
                kwargs["nuc_out"].write_text(">ctg1\nATGAAATAA\n")

        with (
            patch("msspack.pipeline.list_installed", return_value={}),
            patch("msspack.validation.require_installed", return_value=tools),
            patch("msspack.validation.run_parser", side_effect=validate) as parser,
            patch("msspack.validation.run_transchecker", side_effect=validate) as checker,
        ):
            out = run_pipeline(config, gzip=True)
            self.assertEqual(len(out.gzip_paths), 2)
            self.assertCountEqual(out.final.glob("*.gz"), out.gzip_paths)
            self.assertEqual((out.final / "transChecker.aa.fasta").read_text(), ">ctg1\nMK\n")
            self.assertEqual(json.loads((out.final / "ddbj-validation-summary.json").read_text())["status"], "passed")
            run_pipeline(config)
        parser.assert_called_once()
        checker.assert_called_once()
        self.assertFalse(list(out.final.glob("*.gz")))

    def test_gzip_rejects_redirected_project_paths_before_writing(self) -> None:
        for folder in ("build", "build/Fixture/.msspack-work/final", "build/Fixture/.msspack-generations"):
            with self.subTest(folder=folder):
                base = copy_review_fixture(self)
                target = base / "other"
                target.mkdir()
                link = base / folder
                link.parent.mkdir(parents=True, exist_ok=True)
                link.symlink_to(target, target_is_directory=True)
                with self.assertRaisesRegex(MSSPackError, "symlink"):
                    run_pipeline(base / "config.toml", validate=False, gzip=True)
                self.assertTrue(link.is_symlink())
                self.assertEqual(list(target.iterdir()), [])
                self.assertFalse((base / "build/Fixture/final").exists())

    def test_combined_build_preserves_organelle_input_aliased_to_nuclear_output(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        with config.open("a") as handle:
            handle.write('\n[[organelles]]\nname = "mt"\norganelle = "mitochondrion"\nfasta = "mt.fa"\n')
        source = base / "mt.fa"
        data = b">mt\nACGT\n"
        for name in ("Fix.ann.txt", "Fix.fasta", "ddbj-validation-summary.json"):
            target = out.root / ".msspack-work/final" / name
            target.unlink()
            target.write_bytes(data)
            source.symlink_to(target)
            with self.subTest(name=name):
                with self.assertRaisesRegex(MSSPackError, f"overwrite.*{name}"):
                    run_pipeline(config, validate=False)
                self.assertEqual(source.read_bytes(), data)
                self.assertEqual(out.final.resolve(), active)
                self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)
            source.unlink()

    def test_absolute_tmp_build_checks_enabled_validation_paths(self) -> None:
        temp = Path("/tmp") if Path("/tmp").is_dir() else Path(tempfile.gettempdir())
        base = Path(self.enterContext(tempfile.TemporaryDirectory(dir=temp)))
        shutil.copytree(Path(__file__).parent / "fixtures/minimal_pack", base, dirs_exist_ok=True)
        config = base / "config.toml"
        root = temp / base.name / "build"
        config.write_text(config.read_text().replace("build/Fixture", str(root)).replace(
            "validate_with_parser = false", "validate_with_parser = true",
        ))
        tool = SimpleNamespace(version="1", root=base / "parser")
        tool.root.mkdir()

        def parser(*args, **kwargs):
            kwargs["log_path"].write_text("ok")

        with (
            patch("msspack.pipeline.list_installed", return_value={}),
            patch("msspack.validation.require_installed", return_value={"parser": tool}),
            patch("msspack.validation.run_parser", side_effect=parser) as run,
        ):
            out = run_pipeline(config)
        run.assert_called_once()
        self.assertTrue(out.final.samefile(root / "final"))
        self.assertEqual(json.loads((out.final / "ddbj-validation-summary.json").read_text())["status"], "passed")

    def test_pending_and_approved_decisions_recomputed_on_cache_hits_and_after_revocation(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config = base / "config.toml"
        review = base / "review.toml"
        root = base / "build/Fixture"
        final = root / "final"
        args = ["--config", str(config), "--no-validate"]
        with redirect_stderr(io.StringIO()) as stderr, redirect_stdout(io.StringIO()) as stdout:
            self.assertEqual(main(["pack", *args]), 0)
        pair = [final / "Fix.ann.txt", final / "Fix.fasta"]
        self.assertEqual(stdout.getvalue().splitlines(), list(map(str, pair)))
        expected = [(base / "expected.ann.txt").read_bytes(), (base / "expected.fasta").read_bytes()]
        self.assertEqual([path.read_bytes() for path in pair], expected)
        for detail in ("0 approved, 3 unresolved", "short_cds=1", "short_wgs_entry=1", "mrna_cds_exact_match=1",
                       "--review-exceptions-stdin", str(final / "submission-review.tsv"),
                       str(final / "submission-decisions.toml")):
            self.assertIn(detail, stderr.getvalue())
        candidate = cached_report(root).parent
        report = (candidate / "submission-review.tsv").read_bytes()
        decisions = "submission-decisions.toml"
        original = review.read_text()
        approved = tomllib.loads(original)["approvals"]
        self.assertEqual(len(approved), 3)
        template = tomllib.loads((candidate / decisions).read_text())["approvals"]
        self.assertEqual(template, dict.fromkeys(approved, ""))
        self.assertEqual((final / "submission-review.tsv").read_bytes(), report)
        self.assertEqual((final / decisions).read_bytes(), (candidate / decisions).read_bytes())
        self.assertEqual((final / decisions).read_text().count("(pending)"), 3)
        with patch("msspack.pipeline.write_candidate_review") as regenerate:
            with redirect_stderr(io.StringIO()) as stderr, redirect_stdout(io.StringIO()):
                with patch("sys.stdin", io.StringIO(original)):
                    self.assertEqual(main(["run", *args, "--no-busco", "--review-exceptions-stdin"]), 0)
            self.assertIn("reused", stderr.getvalue())
            self.assertIn("3 approved, 0 unresolved", stderr.getvalue())
            active = final.resolve()
            old_audit = (final / decisions).read_bytes()
            self.assertEqual(tomllib.loads(old_audit.decode())["approvals"], approved)
            self.assertEqual(review.read_text(), original)

            review.write_text(original.rsplit("\n", 2)[0] + "\n")
            partial = tomllib.loads(review.read_text())["approvals"]
            with redirect_stderr(io.StringIO()) as stderr:
                run_pipeline(config, validate=True, review_exceptions=partial)
            self.assertRegex(stderr.getvalue(), "reused.*2 approved, 1 unresolved.*Unresolved .*mrna_cds_exact_match=1")
            self.assertNotEqual(final.resolve(), active)
            self.assertEqual(tomllib.loads((final / decisions).read_text())["approvals"], template | partial)
            self.assertEqual((active / decisions).read_bytes(), old_audit)
            self.assertEqual((candidate / "submission-review.tsv").read_bytes(), report)
            review.write_text("[approvals]\n")
            with redirect_stderr(io.StringIO()) as stderr, redirect_stdout(io.StringIO()):
                with patch("sys.stdin", io.StringIO(review.read_text())):
                    self.assertEqual(main(["pack", *args, "--review-exceptions-stdin"]), 0)
            self.assertIn("0 approved, 3 unresolved", stderr.getvalue())
            self.assertIn("reused", stderr.getvalue())
            self.assertEqual(tomllib.loads((final / decisions).read_text())["approvals"], template)
            self.assertEqual([path.read_bytes() for path in pair], expected)
            review.write_text(original.replace("Short entry", "Compact entry"))
            run_pipeline(config, validate=False, review_exceptions=tomllib.loads(review.read_text())["approvals"])
            self.assertIn("Compact entry", (final / decisions).read_text())
            self.assertNotEqual((final / decisions).read_bytes(), old_audit)
            self.assertEqual((final / "submission-review.tsv").read_bytes(), report)
            regenerate.assert_not_called()

    def test_build_decisions_use_config_or_pipe_without_owning_a_redirected_file(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config = base / "config.toml"
        args = ["--config", str(config), "--no-validate", "--review-exceptions-stdin"]
        target = base / "build/Fixture/.msspack-work/final/ddbj-validation-summary.json"
        target.parent.mkdir(parents=True)
        data = (base / "review.toml").read_bytes()
        target.write_bytes(data)
        reviewed = base / "reviewed.toml"
        reviewed.symlink_to(target)
        before = set(base.rglob("*"))
        for command in ("pack", "run", "organelles"):
            with (
                self.subTest(command=command), reviewed.open() as stream, patch("sys.stdin", stream),
                redirect_stderr(io.StringIO()) as err,
            ):
                self.assertEqual(main([command, *args]), 1)
                self.assertIn("[project.approvals]", err.getvalue())
                self.assertEqual(reviewed.read_bytes(), data)
                self.assertEqual(set(base.rglob("*")), before)
        reviewed.unlink()
        target.unlink()
        reader, writer = os.pipe()
        with os.fdopen(reader) as stream, patch("sys.stdin", stream):
            with os.fdopen(writer, "wb") as output:
                output.write(data)
            with redirect_stdout(io.StringIO()), redirect_stderr(io.StringIO()) as err:
                self.assertEqual(main(["pack", *args]), 0)
                self.assertIn("3 approved, 0 unresolved", err.getvalue())
        audit = base / "build/Fixture/final/submission-decisions.toml"
        self.assertEqual(tomllib.loads(audit.read_text()), tomllib.loads(data.decode()))

    def test_inline_approvals_can_be_overridden_and_revoked_without_losing_evidence(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        original = config.read_text()
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        args = ["pack", "--config", str(config), "--no-validate"]
        with patch("sys.stdin", io.StringIO("[approvals]\n")), redirect_stderr(io.StringIO()) as err:
            self.assertEqual(main([*args, "--review-exceptions-stdin"]), 0)
        self.assertIn("reused", err.getvalue())
        self.assertIn("0 approved, 3 unresolved", err.getvalue())
        self.assertEqual(config.read_text(), original)
        approvals = tomllib.loads(original)["project"]["approvals"]
        audit = out.final / "submission-decisions.toml"
        self.assertEqual(tomllib.loads(audit.read_text())["approvals"], dict.fromkeys(approvals, ""))
        key = next(iter(approvals))
        config.write_text("".join(line for line in original.splitlines(True) if not line.startswith(key)))
        with redirect_stderr(io.StringIO()) as err:
            run_pipeline(config, validate=False)
        self.assertIn("2 approved, 1 unresolved", err.getvalue())
        self.assertEqual(tomllib.loads(audit.read_text())["approvals"], approvals | {key: ""})
        self.assertEqual(audit.read_bytes(), cached_report(out.root).with_name(audit.name).read_bytes())
        self.assertNotEqual(out.final.resolve(), active)
        self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)

    def test_changed_approval_during_validation_and_redirected_outputs_cannot_publish(self) -> None:
        base = copy_review_fixture(self)
        config, review = base / "config.toml", base / "review.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = review.read_text()
        audit = cached_report(out.root).with_name("submission-decisions.toml")
        with self.assertRaisesRegex(MSSPackError, "mapping"):
            run_pipeline(config, validate=False, review_exceptions=audit)
        audit.unlink()
        audit.symlink_to(review)
        approvals = tomllib.loads(original)["approvals"]
        run_pipeline(config, validate=False, review_exceptions=approvals)
        self.assertTrue(audit.is_symlink())
        self.assertEqual(review.read_text(), original)

        def revoke(**kwargs):
            result = run_validation(**kwargs)
            approvals.clear()
            return result

        with patch("msspack.pipeline.run_validation", side_effect=revoke):
            with self.assertRaisesRegex(MSSPackError, "exceptions changed"):
                run_pipeline(config, review_exceptions=approvals)
        self.assertEqual(out.final.resolve(), active)

    def test_redirected_validation_log_cannot_truncate_approvals_or_start_either_tool(self) -> None:
        base = copy_review_fixture(self)
        config, review = base / "config.toml", base / "review.toml"
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        before = {p.name: p.read_bytes() for p in previous.iterdir()}
        approvals = review.read_bytes()
        config.write_text(config.read_text().replace(
            "validate_with_parser = false", "validate_with_parser = true",
        ).replace("validate_with_transchecker = false", "validate_with_transchecker = true"))
        for name in ("parser.log", "transchecker.log"):
            with (
                self.subTest(name=name),
                patch("msspack.pipeline.list_installed") as lookup,
                patch("msspack.pipeline.run_validation") as validate,
            ):
                redirected = out.logs / name
                redirected.symlink_to(review)
                with self.assertRaisesRegex(MSSPackError, name):
                    run_pipeline(config)
                lookup.assert_not_called()
                validate.assert_not_called()
                self.assertTrue(redirected.is_symlink())
                self.assertEqual(review.read_bytes(), approvals)
                self.assertEqual(out.final.resolve(), previous)
                self.assertEqual({p.name: p.read_bytes() for p in previous.iterdir()}, before)
                redirected.unlink()

    def test_parser_failure_after_pending_review_preserves_active_generation(self) -> None:
        base = copy_review_fixture(self, approvals=False)
        config = base / "config.toml"
        config.write_text(config.read_text().replace("validate_with_parser = false", "validate_with_parser = true"))
        out = run_pipeline(config, validate=False)
        previous = out.final.resolve()
        before = {path.name: path.read_bytes() for path in previous.iterdir()}
        tool = SimpleNamespace(version="1", root=base / "parser")
        tool.root.mkdir()
        with (
            patch("msspack.pipeline.list_installed", return_value={}),
            patch("msspack.validation.require_installed", return_value={"parser": tool}),
            patch("msspack.validation.run_parser", side_effect=MSSPackError("parser rejected input")) as parser,
            redirect_stdout(io.StringIO()) as stdout,
            redirect_stderr(io.StringIO()) as err,
        ):
            self.assertEqual(main(["pack", "--config", str(config)]), 1)
        parser.assert_called_once()
        self.assertEqual(stdout.getvalue(), "")
        self.assertRegex(err.getvalue(), "reused.*0 approved, 3 unresolved.*short_cds=1")
        self.assertIn("parser rejected input", err.getvalue())
        report = cached_report(out.root)
        for path in (report, report.with_name("submission-decisions.toml")):
            self.assertIn(str(path), err.getvalue())
            self.assertEqual(path.read_bytes(), before[path.name])
        self.assertEqual(out.final.resolve(), previous)
        self.assertEqual({path.name: path.read_bytes() for path in previous.iterdir()}, before)

    def test_completed_review_identifies_current_attempt_when_later_steps_fail(self) -> None:
        base = copy_review_fixture(self)
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        before = {path.name: path.read_bytes() for path in active.iterdir()}
        reports = {cached_report(out.root)}
        config.write_text(config.read_text().replace("validate_with_parser = false", "validate_with_parser = true"))
        stdin = (base / "review.toml").read_text().replace("Short entry", "Compact entry")
        for failing_step, reused, flags in (
            ("list_installed", False, []),
            ("list_installed", True, ["--review-exceptions-stdin"]),
            ("publish_submission", True, ["--no-validate"]),
        ):
            with (
                self.subTest(step=failing_step, reused=reused),
                patch("sys.stdin", io.StringIO(stdin)),
                patch(f"msspack.pipeline.{failing_step}", side_effect=MSSPackError("injected failure")) as fail,
                redirect_stdout(io.StringIO()) as stdout,
                redirect_stderr(io.StringIO()) as stderr,
            ):
                self.assertEqual(main(["pack", "--config", str(config), *flags]), 1)
                fail.assert_called_once()
                self.assertEqual(stdout.getvalue(), "")
                message = stderr.getvalue()
                self.assertIn("injected failure", message)
                self.assertEqual(message.count("0 errors, 3 warnings (3 approved, 0 unresolved)"), 1)
                self.assertEqual("review (reused)" in message, reused)
                report = cached_report(out.root)
                self.assertNotIn(report, reports)
                reports.add(report)
                audit = report.with_name("submission-decisions.toml")
                self.assertIn(str(report), message)
                self.assertIn(str(audit), message)
                self.assertEqual(report.read_bytes(), before[report.name])
                expected = stdin if "--review-exceptions-stdin" in flags else (base / "review.toml").read_text()
                self.assertEqual(tomllib.loads(audit.read_text()), tomllib.loads(expected))
                self.assertEqual(out.final.resolve(), active)
                self.assertEqual({path.name: path.read_bytes() for path in active.iterdir()}, before)

    def test_review_enforced_on_cached_failure_and_reported_on_cached_success(self) -> None:
        fixture = Path(__file__).resolve().parent / "fixtures/minimal_pack"
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "input"
            shutil.copytree(fixture, base)
            config = base / "config.toml"
            outputs = run_pipeline(config, validate=False)
            active = outputs.final.resolve()
            review = outputs.final / "submission-review.tsv"
            original = review.read_bytes()
            args = ["pack", "--config", str(config), "--no-validate"]
            with redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()) as stderr:
                self.assertEqual(main(args), 0)
            self.assertEqual(stdout.getvalue().splitlines(), [str(outputs.ann_path), str(outputs.fasta_path)])
            self.assertIn("reused", stderr.getvalue())
            self.assertIn(f"0 errors, {len(original.splitlines()) - 1} warnings", stderr.getvalue())
            self.assertIn(str(review), stderr.getvalue())
            self.assertEqual(outputs.final.resolve(), active)

            fasta = base / "input.fa"
            source = fasta.read_text()
            fasta.write_text(source.rstrip() + "N" * 1000 + "A\n")
            with patch("msspack.pipeline.run_validation") as official:
                with redirect_stderr(io.StringIO()) as stderr, redirect_stdout(io.StringIO()) as stdout:
                    self.assertEqual(main(args), 1)
                self.assertEqual(stdout.getvalue(), "")
                self.assertIn("long_unknown_gap", stderr.getvalue())
                candidate = cached_report(outputs.root)
                self.assertIn(str(candidate), stderr.getvalue())
                self.assertIn("long_unknown_gap", candidate.read_text())
                with patch("msspack.pipeline.write_candidate_review") as regenerate:
                    with self.assertRaisesRegex(MSSPackError, "long_unknown_gap"):
                        run_pipeline(config, validate=True)  # Both tools disabled in this config.
                    with redirect_stderr(io.StringIO()) as stderr:
                        self.assertEqual(main(["run", *args[1:], "--no-busco"]), 1)
                    self.assertIn("long_unknown_gap", stderr.getvalue())
                    regenerate.assert_not_called()
                official.assert_not_called()
            manifest = json.loads(outputs.manifest_path.read_text())
            self.assertEqual(manifest["publications"]["nuclear"]["status"], "failed")
            self.assertEqual(manifest["stage_summary"]["ran"], 0)
            self.assertEqual(outputs.final.resolve(), active)
            self.assertEqual(review.read_bytes(), original)
            self.assertEqual(outputs.fasta_path.read_bytes(), (base / "expected.fasta").read_bytes())
            fasta.write_text(source)
            run_pipeline(config, validate=False)
            self.assertEqual(review.read_bytes(), original)

    def test_curator_options_apply_to_the_published_pair_and_invalidate_cached_inputs(self) -> None:
        fixture = Path(__file__).resolve().parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir) / "input"
            shutil.copytree(fixture, base)
            include_fixture_variants(base)
            config_path = base / "config.toml"
            original_config = config_path.read_text()
            config = (
                original_config.replace('gff = "input.gff3"', 'gff = "input.gff3"\nexclude_contigs = ["foreign"]')
                .replace("locus_tag_digits = 6", 'locus_tag_digits = 5\nlocus_tag_number_prefix = "g"')
                .replace("[pipeline]", "[pipeline]\nomit_redundant_mrna = true")
                .replace('genome_coverage = "10x"', 'genome_coverage = "Unknown"')
            )
            fasta_path = base / "input.fa"
            gff_path = base / "input.gff3"
            fasta = fasta_path.read_text() + ">foreign\nATGCCCTAA\n"
            gff = (
                gff_path.read_text().replace("gene1", "g1").replace("tx1", "g1.t1")
                .replace("test protein", "DNA -binding protein")
                + "##sequence-region foreign 1 9\n"
                + "foreign\tsrc\tgene\t1\t9\t.\t+\t.\tID=g2\n"
                + "##FASTA\n>ctg1\nATGAAATAA\n>foreign\nATGCCCTAA\n"
            )
            fasta_path.write_text(fasta)
            gff_path.write_text(gff)
            original = run_pipeline(config_path, validate=False)
            self.assertIn(">foreign", original.fasta_path.read_text())
            self.assertIn("\tmRNA\t", original.ann_path.read_text())

            config_path.write_text(config)
            updated = run_pipeline(config_path, validate=False)
            self.assertEqual(updated.fasta_path.read_text(), (base / "expected.fasta").read_text())
            ann = updated.ann_path.read_text()
            self.assertIn("\tGenome Coverage\tUnknown\n", ann)
            self.assertIn("\tCDS\t1..9\tlocus_tag\tFix_g00001\n", ann)
            self.assertIn("transcript_id:Fix_g00001.t1", ann)
            self.assertIn("\tproduct\tDNA-binding protein\n", ann)
            self.assertNotIn("\tmRNA\t", ann)
            self.assertNotIn("foreign", ann)
            self.assertEqual(fasta_path.read_text(), fasta)
            self.assertEqual(gff_path.read_text(), gff)
            copied_gff = (updated.intermediate / "00.input.annotations.gff").read_text()
            self.assertNotIn("foreign", copied_gff)
            self.assertIn("##FASTA\n>ctg1\nATGAAATAA\n", copied_gff)
            counts = json.loads((updated.logs / "00.copy-input-fasta.metrics.json").read_text())
            self.assertEqual(counts["details"]["excluded_contigs"], {"foreign": 9})
            counts = json.loads((updated.logs / "00.copy-input-gff.metrics.json").read_text())
            self.assertEqual(counts["details"]["excluded_gff_features"], {"foreign": 1})
            review = (updated.final / "submission-review.tsv").read_text()
            self.assertIn("short_cds\tctg1\tCDS\tFix_g00001", review)
            self.assertNotIn("missing_genome_coverage", review)

            config_path.write_text(config.replace('["foreign"]', '["missing"]'))
            with self.assertRaisesRegex(MSSPackError, "absent from FASTA: missing"):
                run_pipeline(config_path, validate=False)
            self.assertEqual(updated.ann_path.read_text(), ann)

    def test_cdd_search_tracks_the_selected_volumes_and_support_files(self) -> None:
        fixture = Path(__file__).parent / "fixtures/minimal_pack"
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp) / "project"
            shutil.copytree(fixture, base)
            config = base / "config.toml"
            config.write_text(config.read_text() + '\n[functional_annotation]\nenabled=true\n'
                              'swissprot_enabled=false\npfam_enabled=false\ncdd_enabled=true\n'
                              'cdd_database="db"\ncdd_data_dir="support"\n'
                              '[functional_annotation.taxonomy]\nenabled=false\n')
            index = base / "db/nested"
            index.mkdir(parents=True)
            (index / "Cdd.pal").write_text("DBLIST Cdd.00\n")
            for name in ("Cdd.00.aux", "Cdd.00.rps", "Cdd.00.freq", "Cdd.00.loo"):
                (index / name).write_bytes(b"index")
            data = base / "support"
            data.mkdir()
            for name in CDD_DATA_FILES:
                (data / name).touch()

            def no_hits(**kwargs):
                write_empty_cdd_results(**{k: kwargs[k] for k in (
                    "output_path", "metadata_path", "provenance_path", "log_path", "metrics_path"
                )})

            with patch("msspack.pipeline.run_cdd_domain_search", side_effect=no_hits) as search:
                out = run_pipeline(config, validate=False)
                run_pipeline(config, validate=False)
                self.assertEqual(search.call_count, 1)
                (index / "Cdd.00.rps").write_bytes(b"new index")
                run_pipeline(config, validate=False)
                (data / "cdtrack.txt").write_bytes(b"new metadata")
                run_pipeline(config, validate=False)
                self.assertEqual(search.call_count, 3)

                active = out.final.resolve()
                before = {p.name: p.read_bytes() for p in active.iterdir()}
                decisions = cached_report(out.root).with_name("submission-decisions.toml")
                for calls, source in enumerate((index / "Cdd.00.rps", data / "cdtrack.txt"), 4):
                    content = source.read_bytes()
                    decisions.write_bytes(content)
                    source.unlink()
                    source.symlink_to(decisions)
                    with self.subTest(source=source), redirect_stderr(io.StringIO()) as err:
                        run_pipeline(config, validate=False, review_exceptions={})
                    self.assertIn("0 approved, 3 unresolved", err.getvalue())
                    self.assertEqual((out.final / decisions.name).read_text().count("(pending)"), 3)
                    self.assertEqual(source.read_bytes(), content)
                    self.assertEqual(search.call_count, calls)
                    self.assertNotEqual(out.final.resolve(), active)
                    self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)
                    source.unlink()
                    source.write_bytes(content)

    def test_functional_annotation_updates_ann_with_local_reference(self) -> None:
        fixture_dir = Path(__file__).resolve().parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir) / "minimal_pack"
            shutil.copytree(fixture_dir, base)
            include_fixture_variants(base)
            fake_diamond = base / "fake-diamond.py"
            fake_diamond.write_text(
                "#!/usr/bin/env python3\n"
                "import sys\n"
                "from pathlib import Path\n"
                "args = sys.argv[1:]\n"
                "if args[0] == 'makedb':\n"
                "    target = args[args.index('--db') + 1]\n"
                "    Path(target + '.dmnd').write_bytes(b'fake database')\n"
                "elif args[0] == 'blastp':\n"
                "    target = Path(args[args.index('--out') + 1])\n"
                "    if '--max-target-seqs' in args and args[args.index('--max-target-seqs') + 1] == '0':\n"
                "        target.write_text('tx1\\ttx1\\t100\\t100\\t100\\t0\\t100\\t2\\t2\\n')\n"
                "    else:\n"
                "        target.write_text('tx1\\tref1\\t100\\t2\\t2\\t100\\t100\\t1e-30\\t100\\tref1 ATP synthase subunit alpha\\n')\n"
                "else:\n"
                "    raise SystemExit(2)\n",
                encoding="utf-8",
            )
            fake_diamond.chmod(0o755)
            (base / "reference.faa").write_text(
                ">ref1 ATP synthase subunit alpha\nMK\n", encoding="utf-8"
            )
            config_path = base / "config.toml"
            config_text = config_path.read_text(encoding="utf-8")
            config_text = config_text.replace(
                "replace_product_patterns = []",
                'replace_product_patterns = ["test protein"]',
            ).replace(
                'java_heap = "1G"',
                'java_heap = "1G"\ncache_dir = "cache"',
            )
            config_text += (
                "\n[functional_annotation]\n"
                "enabled = true\n"
                f'diamond_command = "{fake_diamond}"\n'
                "swissprot_enabled = false\n"
                'swissprot_fasta = "disabled-swissprot"\nuniref90_fasta = "disabled-uniref"\n'
                'pfam_hmm = "disabled-pfam"\ncdd_database = "disabled-cdd"\n'
                'cdd_data_dir = "disabled-cdd-data"\n'
                'reference_proteins = "reference.faa"\n'
                'reference_name = "close-reference"\n'
                "pfam_enabled = false\n"
                "\n[functional_annotation.taxonomy]\n"
                "enabled = false\n"
                "\n[functional_annotation.consistency]\n"
                "enabled = true\n"
            )
            config_path.write_text(config_text, encoding="utf-8")

            outputs = run_pipeline(config_path, validate=False)

            database_files = list(
                (
                    base
                    / "msspack_db"
                    / "diamond"
                    / "close-reference"
                ).glob("*/close-reference.dmnd")
            )
            self.assertEqual(len(database_files), 1)
            annotation_text = outputs.ann_path.read_text(encoding="utf-8")
            self.assertIn("\t\t\tproduct\tATP synthase subunit alpha", annotation_text)
            evidence = outputs.final / "functional-annotation.tsv"
            self.assertTrue(evidence.is_file())
            self.assertIn(
                "\tclose-reference\tclose-reference\tref1\thigh\t",
                evidence.read_text(encoding="utf-8"),
            )
            manifest = json.loads(outputs.manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(
                manifest["outputs"]["functional_annotation_evidence"]["path"],
                str(evidence),
            )
            name_standardization = (
                outputs.final / "functional-annotation-name-standardization.tsv"
            )
            self.assertTrue(name_standardization.is_file())
            self.assertEqual(
                manifest["outputs"]["functional_annotation_name_standardization"][
                    "path"
                ],
                str(name_standardization),
            )
            taxonomy = outputs.final / "functional-annotation-taxonomy.json"
            self.assertTrue(taxonomy.is_file())
            self.assertEqual(
                json.loads(taxonomy.read_text(encoding="utf-8"))["status"],
                "disabled",
            )
            self.assertEqual(
                manifest["outputs"]["functional_annotation_taxonomy"]["path"],
                str(taxonomy),
            )
            stage_names = [stage["name"] for stage in manifest["stages"]]
            self.assertIn("14a.functional-annotation-extract-proteins", stage_names)
            self.assertIn("14a2.functional-annotation-resolve-taxonomy", stage_names)
            self.assertIn("14b.functional-annotation-primary-search", stage_names)
            self.assertIn("14c.functional-annotation-uniref90-search", stage_names)
            self.assertIn("14d.functional-annotation-pfam-search", stage_names)
            self.assertIn("14e.functional-annotation-cdd-search", stage_names)
            assignment_stage = (
                "14f.functional-annotation-assign-and-standardize-products"
            )
            self.assertIn(assignment_stage, stage_names)
            self.assertIn("14g.functional-annotation-family-search", stage_names)
            self.assertIn("14h.functional-annotation-consistency-audit", stage_names)
            self.assertLess(
                stage_names.index(assignment_stage),
                stage_names.index("14h.functional-annotation-consistency-audit"),
            )
            consistency = outputs.final / "functional-annotation-consistency.tsv"
            review = outputs.final / "functional-annotation-conflicts.tsv"
            self.assertTrue(consistency.is_file())
            self.assertTrue(review.is_file())
            self.assertIn(
                "no_close_family_peer",
                consistency.read_text(encoding="utf-8"),
            )
            self.assertEqual(
                manifest["outputs"]["functional_annotation_consistency"]["path"],
                str(consistency),
            )

            alternate_root = base / "other-db"
            with patch.dict(os.environ, {"MSSPACK_DB_DIR": str(alternate_root)}):
                run_pipeline(config_path, validate=False)
            self.assertTrue(list(alternate_root.glob("diamond/close-reference/*/*.dmnd")))
            # Return to the original root before independently checking executable changes.
            run_pipeline(config_path, validate=False)
            fake_diamond.write_text(fake_diamond.read_text() + "\n# replaced executable\n")
            run_pipeline(config_path, validate=False)
            rerun = json.loads(outputs.manifest_path.read_text())
            ran = {stage["name"] for stage in rerun["stages"] if stage["ran"]}
            self.assertIn("14b.functional-annotation-primary-search", ran)
            self.assertIn("14g.functional-annotation-family-search", ran)
            self.assertNotIn("00.copy-input-fasta", ran)
            self.assertNotIn("14d.functional-annotation-pfam-search", ran)

            plot_artifacts = run_pipeline_plots(config_path)
            self.assertTrue(plot_artifacts.name_consistency_svg.is_file())
            self.assertTrue(plot_artifacts.source_consistency_svg.is_file())
            self.assertNotIn(
                "Name consistency",
                plot_artifacts.gene_flow_tsv.read_text(encoding="utf-8"),
            )
            self.assertIn(
                "Name consistency (genes)",
                plot_artifacts.gene_flow_svg.read_text(encoding="utf-8"),
            )
            self.assertIn(
                "each bar totals 100%",
                plot_artifacts.name_consistency_svg.read_text(encoding="utf-8"),
            )

            config_path.write_text(config_text.replace(
                "[functional_annotation.consistency]\nenabled = true",
                "[functional_annotation.consistency]\nenabled = false",
            ))
            run_pipeline(config_path, validate=False)
            run_pipeline_plots(config_path)
            self.assertFalse(plot_artifacts.name_consistency_svg.exists())
            self.assertFalse(plot_artifacts.source_consistency_tsv.exists())

    def test_minimal_fixture_matches_expected_outputs(self) -> None:
        fixture_dir = Path(__file__).resolve().parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir) / "minimal_pack"
            shutil.copytree(fixture_dir, base)

            outputs = run_pipeline(base / "config.toml", validate=False)

            self.assertEqual(
                outputs.fasta_path.read_text(encoding="utf-8"),
                (base / "expected.fasta").read_text(encoding="utf-8"),
            )
            self.assertEqual(
                outputs.ann_path.read_text(encoding="utf-8"),
                (base / "expected.ann.txt").read_text(encoding="utf-8"),
            )
            manifest = json.loads(
                (outputs.root / "build-manifest.json").read_text(encoding="utf-8")
            )
            self.assertEqual(manifest["status"], "completed")
            self.assertIn("duration_seconds", manifest)
            self.assertIn("runtime", manifest)
            self.assertFalse(manifest["validation"]["enabled"])
            self.assertEqual(manifest["stage_summary"]["count"], len(manifest["stages"]))
            self.assertGreaterEqual(manifest["stage_summary"]["ran"], 1)
            self.assertEqual(manifest["stages"][0]["name"], "00.copy-input-fasta")
            self.assertTrue(all("duration_seconds" in stage for stage in manifest["stages"]))
            self.assertTrue(
                any(stage["name"] == "17.render-final-annotation" for stage in manifest["stages"])
            )
            copy_log = outputs.logs / "00.copy-input-fasta.log"
            copy_metrics = outputs.logs / "00.copy-input-fasta.metrics.json"
            render_log = outputs.logs / "17.render-final-annotation.log"
            render_metrics = outputs.logs / "17.render-final-annotation.metrics.json"
            self.assertTrue(copy_log.exists())
            self.assertTrue(copy_metrics.exists())
            self.assertTrue(render_log.exists())
            self.assertTrue(render_metrics.exists())
            self.assertIn("Summary table:", copy_log.read_text(encoding="utf-8"))
            self.assertIn("| Metric | Value |", copy_log.read_text(encoding="utf-8"))
            self.assertIn("Input total:", copy_log.read_text(encoding="utf-8"))
            self.assertIn("Changed total:", copy_log.read_text(encoding="utf-8"))
            self.assertIn("Output total:", copy_log.read_text(encoding="utf-8"))
            self.assertIn("Summary table:", render_log.read_text(encoding="utf-8"))
            self.assertIn("| Metric | Value |", render_log.read_text(encoding="utf-8"))
            self.assertIn("Input total:", render_log.read_text(encoding="utf-8"))
            self.assertIn("Changed total:", render_log.read_text(encoding="utf-8"))
            self.assertIn("Output total:", render_log.read_text(encoding="utf-8"))
            self.assertEqual(
                json.loads(copy_metrics.read_text(encoding="utf-8"))["step"],
                "copy-input-fasta",
            )
            self.assertEqual(
                json.loads(render_metrics.read_text(encoding="utf-8"))["step"],
                "render-final-annotation",
            )

            generation = outputs.final.resolve()
            run_pipeline(base / "config.toml", validate=False)

            self.assertEqual(outputs.final.resolve(), generation)
            manifest = json.loads(outputs.manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(manifest["stage_summary"]["ran"], 0)
            self.assertEqual(
                manifest["stage_summary"]["reused"],
                manifest["stage_summary"]["count"],
            )

            stale = outputs.final / "obsolete-result.tsv"
            stale.write_text("old result")
            run_pipeline(base / "config.toml", validate=False)
            self.assertFalse(stale.exists())
            if outputs.final.is_symlink():
                self.assertEqual((generation / stale.name).read_text(), "old result")
            manifest = json.loads(outputs.manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(manifest["publications"]["nuclear"]["path"], str(outputs.final.resolve()))
            self.assertEqual(manifest["stage_summary"]["ran"], 0)

    def test_same_size_same_mtime_input_edit_invalidates_pipeline_cache(self) -> None:
        fixture_dir = Path(__file__).resolve().parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir) / "minimal_pack"
            shutil.copytree(fixture_dir, base)
            include_fixture_variants(base)
            config_path = base / "config.toml"
            input_fasta = base / "input.fa"

            outputs = run_pipeline(config_path, validate=False)
            original_stat = input_fasta.stat()
            original_text = input_fasta.read_text(encoding="utf-8")
            changed_text = original_text.replace("AAA", "AAT", 1)
            self.assertEqual(len(changed_text), len(original_text))
            input_fasta.write_text(changed_text, encoding="utf-8")
            os.utime(
                input_fasta,
                ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns),
            )

            run_pipeline(config_path, validate=False)

            manifest = json.loads(outputs.manifest_path.read_text(encoding="utf-8"))
            stages = {stage["name"]: stage for stage in manifest["stages"]}
            self.assertTrue(stages["00.copy-input-fasta"]["ran"])
            self.assertFalse(stages["00.copy-input-gff"]["ran"])
            self.assertGreater(manifest["stage_summary"]["ran"], 1)


if __name__ == "__main__":
    unittest.main()
