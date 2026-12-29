import csv
import io
import tomllib
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from msspack.cli import main
from msspack.execution import run_named_jobs
from msspack.utils import MSSPackError
from msspack.validation import (
    ValidationArtifacts,
    validate_existing,
)
from review_support import ValidationJobCase


class StandaloneReviewTests(ValidationJobCase):
    def setUp(self) -> None:
        super().setUp()
        self.files = ValidationArtifacts.for_existing_submission(
            ann_path=self.files.ann_path, fasta_path=self.files.fasta_path,
        )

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

    def test_blank_wgs_coverage_requires_review_before_discovery(self) -> None:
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
            with self.assertRaisesRegex(MSSPackError, "1 unresolved.*missing_genome_coverage") as error:
                validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            discover.assert_not_called()
            self.assertFalse(self.files.validation_summary.exists())
            [report] = self.files.output_dir.glob("review-*/submission-review.tsv")
            audit = report.with_name("submission-decisions.toml")
            for path in (report, audit):
                self.assertIn(str(path), str(error.exception))
            self.assertIn("missing_genome_coverage\tCOMMON\tST_COMMENT", report.read_text())
            [key] = tomllib.loads(audit.read_text())["approvals"]
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta,
                              review_exceptions={key: "Synthetic record testing absent coverage"})
            discover.assert_called_once()
            self.assertEqual(ann.read_text(), body)
            ann.write_text(body.replace("   ", "Unknown"))
            validate_existing(config_file=None, ann_path=ann, fasta_path=fasta)
            self.assertEqual(discover.call_count, 2)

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

        with self.assertRaisesRegex(MSSPackError, "1 unresolved.*short_wgs_entry"):
            validate()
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
        with patch("msspack.validation.require_installed") as discover:
            with self.assertRaisesRegex(MSSPackError, "1 unresolved"):
                validate({})
            with patch("sys.stdin", io.StringIO("[approvals]\n")), redirect_stderr(io.StringIO()) as err:
                self.assertEqual(main([*args, "--review-exceptions-stdin"]), 1)
            self.assertIn("1 unresolved", err.getvalue())
            self.assertEqual(config.read_text(), configured)
            config.write_text(original)
            with self.assertRaisesRegex(MSSPackError, "1 unresolved"):
                validate()
            discover.assert_not_called()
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

        with self.assertRaisesRegex(MSSPackError, "1 unresolved.*short_wgs_entry"):
            validate()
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
