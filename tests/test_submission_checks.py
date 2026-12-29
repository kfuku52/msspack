import csv
import io
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from msspack.cli import main
from msspack.config import load_config
from msspack.submission_checks import (
    require_submission_review,
    review_edits,
    write_candidate_review,
)
from msspack.utils import MSSPackError

_SOURCE = "seq\tsource\t1..3000\n"


class SubmissionCheckTests(unittest.TestCase):
    def setUp(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.ann = root / "sample.ann"
        self.report = root / "review.tsv"

    def review(self, text: str) -> int:
        self.ann.write_text(text)
        write_candidate_review(self.ann, self.report)
        self.assertEqual(text, self.ann.read_text())
        return require_submission_review(self.report)

    def test_gap_rules_apply_across_entries_and_without_a_measurable_location(self) -> None:
        unknown = "\tassembly_gap\t1..999\testimated_length\tunknown\n"
        known = "\tassembly_gap\t1001..2500\testimated_length\tknown\n"
        other = "other\tsource\t1..1000\n"
        self.assertEqual(self.review(_SOURCE + unknown + known + other + unknown), 0)
        for gap, code in (
            ("\tassembly_gap\t1..10\n", "missing_estimated_length"),
            ("\tassembly_gap\t<1..10\testimated_length\t100\n", "invalid_estimated_length"),
            (unknown + "\t\t\testimated_length\tunknown\n", "invalid_estimated_length"),
            (unknown.replace("999", "1000"), "long_unknown_gap"),
            (unknown + other + unknown.replace("999", "9"), "inconsistent_unknown_gap_length"),
        ):
            with self.subTest(gap=gap), self.assertRaisesRegex(MSSPackError, code):
                self.review(_SOURCE + gap)
        for location in ("join(1..5,11..20)", "order(1..5,11..20)", "complement(1..5)", "", "4..2"):
            with self.subTest(location=location), self.assertRaisesRegex(
                MSSPackError, "invalid_assembly_gap_location",
            ):
                self.review(_SOURCE + known.replace("1001..2500", location))

    def test_date_optional_calendar_and_placement(self) -> None:
        self.assertEqual(self.review(_SOURCE), 0)
        date = "COMMON\tDATE\t\thold_date\t20320229\n"
        self.assertEqual(self.review(date + _SOURCE), 0)
        for value in ("", "20310229", "20321301", "０３２００２２９", "2032-02-29", "20320229 "):
            with self.subTest(value=value), self.assertRaisesRegex(MSSPackError, "invalid_hold_date"):
                self.review(date.replace("20320229", value) + _SOURCE)
        with self.assertRaisesRegex(MSSPackError, "invalid_hold_date"):
            self.review("COMMON\tDATE\t\n" + _SOURCE)
        for row in (date.removeprefix("COMMON"), "\t\t\thold_date\t20320229\n"):
            with self.subTest(row=row), self.assertRaisesRegex(MSSPackError, "misplaced_hold_date"):
                self.review(_SOURCE + row)

    def test_incomplete_groups_cannot_hide_metadata_from_the_gate(self) -> None:
        comment = "\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"
        for body in (
            _SOURCE + "\t\t\tstrain\tA\n\t\t\tstrain\tB\n",
            _SOURCE + comment + "\t\t\tAssembly Name\tA\n\t\t\tAssembly Name\tB\n",
            _SOURCE + comment + "\t\t\tGenome Coverage\t10x\n" + comment + "\t\t\tGenome Coverage\t20x\n",
            "COMMON\tDATATYPE\t\ttype\tMISC\n\t\t\ttype\tWGS\n" + _SOURCE,
        ):
            with self.subTest(body=body), self.assertRaisesRegex(MSSPackError, "1 error .*ambiguous_metadata"):
                self.review(body)
        for body in (_SOURCE + "other\tsource\t1..10\n" + _SOURCE, _SOURCE + "COMMON\tsource\t\tstrain\tA\n"):
            with self.subTest(body=body), self.assertRaisesRegex(MSSPackError, "1 error .*ungrouped_annotation"):
                self.review(body)
        # An entry may override a shared value, and unrelated fields may repeat.
        self.assertEqual(self.review(
            "COMMON\tsource\t\tstrain\tA\n" + _SOURCE + "\t\t\tstrain\tB\n\t\t\tnote\ta\n\t\t\tnote\tb\n"
        ), 0)

    def test_diagnostic_reports_missing_or_empty_source_without_enforcing_it(self) -> None:
        for body in ("foo\tST_COMMENT\t\tGenome Coverage\t12x\n", "foo\tsource\t1..0\n"):
            with self.subTest(body=body), redirect_stdout(io.StringIO()) as stdout:
                self.ann.write_text(body)
                self.assertEqual(main([
                    "review-submission", "--ann", str(self.ann), "--output", str(self.report),
                ]), 0)
                with self.report.open(newline="") as stream:
                    header, row = csv.reader(stream, delimiter="\t")
                self.assertEqual(len(header), 6)
                self.assertEqual(len(row), 6)
                self.assertEqual(row[0], "empty_submission")
                self.assertEqual(stdout.getvalue(), f"{self.report}\t1 warnings\n")

    def test_edit_summary_includes_incomplete_source_and_missing_coverage(self) -> None:
        body = (
            "COMMON\tDATATYPE\t\ttype\tWGS\n"
            "\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"
            "\t\t\tGenome Coverage\t   \n"
            "seq\tsource\t1..500\n\tsource\t501..1000\n"
        )
        self.assertEqual(review_edits(io.StringIO(body)), {"unreviewed_source": 1, "missing_genome_coverage": 1})

    def test_diagnostic_reports_all_blockers_and_advisories_without_failing(self) -> None:
        body = (
            "COMMON\tDATE\t\thold_date\t20310229\n"
            "seq\tsource\t1..3000\n"
            "\tassembly_gap\tjoin(100..105,110..115)\n"
            "\tCDS\t<5..30\tproduct\tfiber\n"
            "\tCDS\t200..250\tproduct\ttest protein\n"
        )
        self.ann.write_text(body)
        with redirect_stdout(io.StringIO()) as stdout:
            self.assertEqual(main([
                "review-submission", "--ann", str(self.ann), "--output", str(self.report),
            ]), 0)
        with self.report.open(newline="") as stream:
            header, *rows = csv.reader(stream, delimiter="\t")
        self.assertEqual(len(header), 6)
        self.assertTrue(all(len(row) == 6 for row in rows))
        self.assertCountEqual([row[0] for row in rows], [
            "invalid_hold_date", "invalid_assembly_gap_location", "missing_estimated_length",
            "short_cds", "short_cds", "cds_product_review",
        ])
        self.assertEqual(stdout.getvalue(), f"{self.report}\t6 warnings\n")
        with self.assertRaisesRegex(MSSPackError, "3 errors.*3 warnings") as failure:
            require_submission_review(self.report)
        self.assertIn(str(self.report), str(failure.exception))
        self.assertEqual(self.ann.read_text(), body)

    def test_only_configured_build_expectations_require_review(self) -> None:
        fixture = Path(__file__).parent / "fixtures/minimal_pack/config.toml"
        config = self.ann.parent / "config.toml"
        config.write_text(fixture.read_text().replace('strain = ""', 'strain = "Stock B"'))
        self.ann.write_text(_SOURCE + "\t\t\tisolate\tOther\n")
        write_candidate_review(self.ann, self.report, load_config(config))
        with self.assertRaisesRegex(MSSPackError, "3 warnings .*3 unresolved"):
            require_submission_review(self.report)
        self.assertEqual(len(self.report.read_text().splitlines()) - 1, 3)
        for name in ("strain", "isolate", "hold_date"):
            self.assertIn(f"unexpected_{name}", self.report.read_text())
        self.assertEqual(self.review(_SOURCE), 0)

    def test_missing_or_damaged_report_cannot_pass(self) -> None:
        with self.assertRaisesRegex(MSSPackError, "review.tsv"):
            require_submission_review(self.report)
        self.assertEqual(self.review(_SOURCE), 0)
        header = self.report.read_text()
        for invalid in ("", "wrong\n", header + "short_cds\n", header + '"invalid\n'):
            self.report.write_text(invalid)
            with self.subTest(invalid=invalid), self.assertRaisesRegex(MSSPackError, "review.tsv"):
                require_submission_review(self.report)
