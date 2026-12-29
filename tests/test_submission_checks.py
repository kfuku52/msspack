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
from msspack.submission_review import write_submission_review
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

    def test_valid_common_coverage_and_companion_dates_need_no_layout_error(self) -> None:
        header = "COMMON\tDATE\t\thold_date\t20320101\n"
        self.ann.write_text(header + "\tDATATYPE\t\ttype\tWGS\n" + _SOURCE)
        companion = self.ann.with_name("other.ann")
        companion.write_text(header.replace("20320101", "20320102") + _SOURCE)
        write_submission_review(self.ann, self.report, companion_ann=companion, require_complete=True)
        with self.report.open(newline="") as handle:
            _, coverage, difference = csv.reader(handle, delimiter="\t")
        self.assertEqual(coverage[:2], ["missing_genome_coverage", "COMMON"])
        self.assertEqual(difference[:2], ["companion_hold_date_mismatch", "seq"])
        self.assertEqual(require_submission_review(self.report), 2)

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

    def test_only_configured_build_expectations_warn(self) -> None:
        fixture = Path(__file__).parent / "fixtures/minimal_pack/config.toml"
        config = self.ann.parent / "config.toml"
        config.write_text(fixture.read_text().replace('strain = ""', 'strain = "Stock B"'))
        self.ann.write_text(_SOURCE + "\t\t\tisolate\tOther\n")
        write_candidate_review(self.ann, self.report, load_config(config))
        self.assertEqual(require_submission_review(self.report), 3)
        self.assertEqual(len(self.report.read_text().splitlines()) - 1, 3)
        for name in ("strain", "isolate", "hold_date"):
            self.assertIn(f"unexpected_{name}", self.report.read_text())
        self.assertEqual(self.review(_SOURCE), 0)

    def test_missing_or_damaged_report_cannot_pass(self) -> None:
        with self.assertRaisesRegex(MSSPackError, "review.tsv"):
            require_submission_review(self.report)
        self.assertEqual(self.review(_SOURCE), 0)
        header = self.report.read_text()
        for invalid in ("", "wrong\n", header.rstrip(), header + "short_cds\n", header + '"invalid\n'):
            self.report.write_text(invalid)
            with self.subTest(invalid=invalid), self.assertRaisesRegex(MSSPackError, "review.tsv"):
                require_submission_review(self.report)

    def test_six_columns_do_not_make_an_incomplete_or_unknown_finding_a_warning(self) -> None:
        self.assertEqual(self.review(_SOURCE + "\tCDS\t1..9\n"), 1)
        header, warning = self.report.read_text().splitlines(keepends=True)
        for invalid in (
            header,
            "invalid_hold_date \tCOMMON\tDATE\t\t\tInvalid date\n",
            " unreviewed_codon_start\tseq\tCDS\t\t1..9\tInvalid start\n",
            warning.replace("short_cds", "unknown_finding"),
            warning.replace("short_cds", "short_cdsx"),
            warning.replace("seq", "seq\0"),
            "short_cds\t\t\t\t\t\n",
            "short_cds\t\tCDS\t\t1..9\tMissing entry\n",
            "short_cds\tseq\t\t\t1..9\tMissing feature\n",
            "redundant_intron\tseq\tintron\t\t1..9\tMissing locus\n",
            "short_cds\tseq\tCDS\t\t\tMissing location\n",
            "short_cds\tseq\tCDS\t\t1..9\t   \n",
            "short_cds\tseq\tCDS\t\t1..9\tTruncated det",
            'short_cds\tseq\tCDS\t\t1..9\t"detail\ninvalid_hold_date\tCOMMON\tDATE\t\t\tbad"\n',
        ):
            self.report.write_text(header + warning + invalid)
            with self.subTest(invalid=invalid), self.assertRaisesRegex(MSSPackError, "review.tsv"):
                require_submission_review(self.report)

    def test_invalid_review_fields_and_noncanonical_tsv_cannot_hide_among_warnings(self) -> None:
        self.assertEqual(self.review(_SOURCE + "\tCDS\t1..9\n"), 1)
        header, valid = self.report.read_bytes().splitlines(keepends=True)
        for row in (
            b"short_cds\tseq\tDATE\t\t1..9\tWrong feature",
            b"short_cds\tseq\tCDS\t\tbad\tBad location",
            b"single_base_cds_segment\tseq\tCDS\t\t1..9\tNot a point",
            b"short_wgs_entry\tseq\tsource\t\t2..9\tNot a whole source",
            b"redundant_intron\tseq\tintron\tA\tjoin(1,4)\tNot one interval",
            b"shared_intron\tseq\tCDS,tRNA\tA,B\t2..9\tWrong pair",
            b"shared_cds_segment\tseq\tCDS\tA\t2..9\tOnly one locus",
            b"shared_cds_segment\tseq\tCDS\tA,A\t2..9\tRepeated locus",
            b"shared_cds_segment\tseq\tCDS\tA ,B\t2..9\tPadded first locus",
            b"shared_intron\tseq\tCDS\tA, B\t2..9\tPadded second locus",
            b"shared_intron\tseq\tCDS\tA,\t2..9\tMissing second locus",
            b"shared_intron\tseq\tCDS\t,B\t2..9\tMissing first locus",
            b"mrna_cds_shared_end\tseq\tCDS\tA\t1..9\tWrong model",
            b"cds_product_review\tseq\tCDS\t\t\tMissing location",
            b"organelle_trna_gene_suffix\tseq\tCDS\t\t1..9\tWrong feature",
            b"missing_genome_coverage\tseq\tST_COMMENT\t\t1..9\tUnexpected span",
            b"unexpected_hold_date\tseq\tsource\t\t\tWrong field",
            b"companion_strain_mismatch\tseq\tsource\tA\t\tUnexpected tag",
            b"short_cds\t seq\tCDS\t\t1..9\tPadded entry",
            b"short_cds\tseq\tCDS\t \t1..9\tBlank tag",
            b"short_cds\tseq\tCDS\tA\t1..9 \tPadded span",
            'short_cds\tseq\tCDS\tA\t1..9\t\u3000'.encode(),
            b'short_cds\tseq\tCDS\tA\t1..9\tstray "quote',
            b'short_cds\tseq\tCDS\tA\t1..9\t"detail\tinvalid_hold_date"',
            b'"short_cds"\tseq\tCDS\tA\t1..9\tUnnecessary quoting',
            b"short_cds\tseq\tCDS\tA\t1..9\tbad\x1bcontrol",
            b"short_cds\tseq\tCDS\tA\t1..9\tbad\x7fcontrol",
            "short_cds\tseq\tCDS\tA\t1..9\tbad\u2028line".encode(),
            b"short_cds\tseq\tCDS\tA\t1..9\tbad\xffencoding",
        ):
            with self.subTest(row=row), self.assertRaisesRegex(MSSPackError, "review.tsv"):
                self.report.write_bytes(header + valid + row + b"\n" + valid)
                require_submission_review(self.report)

    def test_writer_quotes_unicode_fields_and_preserves_distinct_warning_shapes(self) -> None:
        text = (
            'COMMON\tDATATYPE\t\ttype\tWGS\n'
            '染色体"1\tsource\t1..3000\n'
            '\tmRNA\tjoin(1..50,60..150)\tlocus_tag\tA\n'
            '\tCDS\tjoin(15..50,60..150)\tlocus_tag\tA\n'
            '\tCDS\tjoin(15..50,60..160)\tlocus_tag\tB\n'
            '\tCDS\torder(201..208,230..240)\tproduct\t"β"; protein\n'
        )
        self.assertEqual(self.review(text), 8)
        with self.report.open(newline="") as stream:
            _, *rows = csv.reader(stream, delimiter="\t", strict=True)
        self.assertEqual([row[0] for row in rows], [
            "short_cds_intron", "short_cds_intron", "cds_product_review", "short_cds",
            "shared_cds_segment", "shared_intron", "mrna_cds_shared_end", "missing_genome_coverage",
        ])
        self.assertEqual(rows[2][1:5], ['染色体"1', "CDS", "", "order(201..208,230..240)"])
        self.assertIn('"β"', rows[2][-1])
        self.assertEqual(rows[5][2:5], ["CDS,mRNA", "A,B", "51..59"])
        self.assertEqual(rows[-1][1:5], ["COMMON", "ST_COMMENT", "", ""])

    def test_name_checks_can_report_trna_fragments_without_coordinates(self) -> None:
        self.assertEqual(self.review(
            _SOURCE + "\t\t\torganelle\tplastid\n\ttRNA\t\tgene\ttrnH-GUG\n\t\t\tproduct\ttRNA-Gly\n"
        ), 2)
        with self.report.open(newline="") as stream:
            _, suffix, mismatch = csv.reader(stream, delimiter="\t")
        self.assertEqual(suffix[:5], ["organelle_trna_gene_suffix", "seq", "tRNA", "", ""])
        self.assertEqual(mismatch[:5], ["trna_gene_product_mismatch", "seq", "tRNA", "", ""])
