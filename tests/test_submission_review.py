import csv
import tempfile
import unittest
from pathlib import Path

from msspack.submission_review import (
    consolidate_gap_mrna,
    omit_redundant_mrna,
    write_submission_review,
)


class SubmissionReviewTests(unittest.TestCase):
    def _review(self, ann: str) -> list[dict[str, str]]:
        with tempfile.TemporaryDirectory() as directory:
            path, review = Path(directory) / "test.ann", Path(directory) / "warnings.tsv"
            path.write_bytes(ann.encode())
            count = write_submission_review(path, review)
            self.assertEqual(path.read_bytes(), ann.encode())
            with review.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                self.assertEqual(reader.fieldnames, ["warning", "entry", "feature", "locus_tag", "location", "detail"])
                rows = list(reader)
            self.assertEqual(count, len(rows))
            self.assertTrue(all(len(row) == 6 and None not in row.values() for row in rows))
            return rows

    def test_only_ordinary_wgs_with_one_exact_full_source_is_measured(self) -> None:
        entries = (
            "short\tsource\t1..999\n"
            "boundary\tsource\t1..1000\n"
            "offset\tsource\t2..500\n"
            "fuzzy\tsource\t1..>500\n"
            "remote\tsource\tother:1..500\n"
            "split\tsource\tjoin(1..200,301..500)\n"
            "malformed\tsource\t1..99,101..113\n"
            "reverse\tsource\tcomplement(1..500)\n"
            "multiple\tsource\t1..500\n"
            "\tsource\t1..100\n"
            "absent\tgene\t1..100\n"
        )
        rows = self._review("COMMON\tDATATYPE\t\ttype\tWGS\n\tST_COMMENT\t\tGenome Coverage\t30x\n" + entries)
        self.assertEqual(
            [(r["warning"], r["entry"], r["feature"], r["location"]) for r in rows],
            [("short_wgs_entry", "short", "source", "1..999")],
        )
        self.assertIn("1000 bp", rows[0]["detail"])
        for header in ("", "COMMON\tDATATYPE\t\ttype\tTSA\n", "COMMON\tDATATYPE\t\ttype\tWGS_UPDATE\n"):
            with self.subTest(header=header):
                self.assertEqual(self._review(header + entries), [])

    def test_gap_qualifiers_and_lengths_use_only_exact_local_spans(self) -> None:
        rows = self._review(
            "a\tsource\t1..9000\n"
            "\tassembly_gap\t1..10\n"
            "\tassembly_gap\t21..30\testimated_length\t\n"
            "\tassembly_gap\t41..140\testimated_length\t100\n"
            "\tassembly_gap\t151..250\testimated_length\tunknown100\n"
            "\tassembly_gap\t301..400\testimated_length\tknown\n"
            "\tassembly_gap\t501..1800\testimated_length\tknown\n"
            "\tassembly_gap\t1901..>2000\testimated_length\tunknown\n"
            "\tassembly_gap\tother:1..100\testimated_length\tunknown\n"
            "\tassembly_gap\tjoin(2101..2200,2301..2400)\testimated_length\tunknown\n"
            "\tassembly_gap\t2401..2499,\testimated_length\tunknown\n"
            "\tassembly_gap\t2499..2401\testimated_length\tunknown\n"
            "\tassembly_gap\t2501..3499\testimated_length\tunknown\n"
            "b\tsource\t1..9000\n"
            "\tassembly_gap\t101..1099\testimated_length\tunknown\n"
            "\tassembly_gap\t1101..1200\testimated_length\tunknown\n"
        )
        self.assertEqual(
            [(r["warning"], r["entry"], r["location"]) for r in rows],
            [
                ("missing_estimated_length", "a", "1..10"),
                ("missing_estimated_length", "a", "21..30"),
                ("invalid_estimated_length", "a", "41..140"),
                ("invalid_estimated_length", "a", "151..250"),
                ("invalid_assembly_gap_location", "a", "1901..>2000"),
                ("invalid_assembly_gap_location", "a", "other:1..100"),
                ("invalid_assembly_gap_location", "a", "join(2101..2200,2301..2400)"),
                ("invalid_assembly_gap_location", "a", "2401..2499,"),
                ("invalid_assembly_gap_location", "a", "2499..2401"),
                ("inconsistent_unknown_gap_length", "b", "1101..1200"),
            ],
        )
        self.assertTrue(all(r["feature"] == "assembly_gap" for r in rows))
        self.assertIn("999 bp", rows[-1]["detail"])
        self.assertIn("a 2501..3499", rows[-1]["detail"])
        self.assertIn("100 bp", rows[-1]["detail"])
        (long_gap,) = self._review("new\tassembly_gap\t21..1020\testimated_length\tunknown\n")
        self.assertEqual(long_gap["warning"], "long_unknown_gap")
        self.assertIn("1000 bp", long_gap["detail"])

    def test_short_cds_counts_spliced_bases_after_offset_and_describes_evidence(self) -> None:
        rows = self._review(
            "ctg\tsource\t1..2000\n"
            "\tCDS\tcomplement(join(1..42,101..150))\tlocus_tag\tComplete\n"
            "\tCDS\tjoin(201..243,301..350)\tlocus_tag\tBoundary\n"
            "\tCDS\tcomplement(join(401..444,501..550))\tlocus_tag\tOffset\n"
            "\t\t\tcodon_start\t3\n"
            "\tCDS\t601..694\tcodon_start\t2\n"
            "\tCDS\tcomplement(<701..790)\tlocus_tag\tFuzzy\n"
            "\tCDS\t801..890\tlocus_tag\tException\n"
            "\t\t\texception\tRNA editing\n"
            "\tCDS\t901..990\tlocus_tag\tRecoded\n"
            "\t\t\ttransl_except\t(pos:907..909,aa:Sec)\n"
            "\tCDS\t1001..1090\tpseudo\t\n"
            "\tCDS\t1101..1190\tpseudogene\tunknown\n"
        )
        self.assertEqual([r["warning"] for r in rows], ["short_cds"] * 5)
        details = {r["locus_tag"]: r["detail"] for r in rows}
        self.assertIn("92 coding bp", details["Complete"])
        self.assertIn("apparently complete CDS", details["Complete"])
        self.assertIn("92 coding bp", details["Offset"])
        self.assertIn("partial CDS (codon_start=3)", details["Offset"])
        self.assertIn("partial CDS (fuzzy location)", details["Fuzzy"])
        self.assertIn("exceptional CDS", details["Exception"])
        self.assertIn("exceptional CDS", details["Recoded"])
        for detail in details.values():
            self.assertIn("terminal stop", detail)
            self.assertIn("evidence for a true short protein", detail)

    def test_product_review_uses_final_cds_products_and_entry_organelle_scope(self) -> None:
        entries = (
            "mt\tsource\t1..1500\torganelle\tmitochondrion\n"
            "\tCDS\t1..300\tproduct\tNad5\n"
            "\tCDS\t301..600\tproduct\tNad5; proteiny\n"
            "nuc\tsource\t1..1500\n"
            "\tCDS\t1..300\tlocus_tag\tN_1\n"
            "\t\t\tproduct\tNad5\n"
            "\tCDS\t301..600\tproduct\tfiber\n"
            "\t\t\tpseudo\t\n"
            "\tCDS\t601..900\tproduct\tlate\n"
            "\t\t\tpseudogene\tunknown\n"
            "\tmRNA\t901..1200\tproduct\tAT2G31720\n"
            "\tCDS\t901..1200\tproduct\thypothetical protein\n"
            "\t\t\tproduct\tAF211538_1Avr9\n"
        )
        rows = self._review(entries)
        self.assertEqual(
            [(r["warning"], r["entry"], r["locus_tag"], r["location"]) for r in rows],
            [
                ("cds_product_review", "mt", "", "301..600"),
                ("cds_product_review", "nuc", "N_1", "1..300"),
                ("cds_product_review", "nuc", "", "901..1200"),
            ],
        )
        self.assertIn("Nad5; proteiny", rows[0]["detail"])
        self.assertIn("typo", rows[0]["detail"])
        self.assertIn("semicolon", rows[0]["detail"])
        self.assertNotIn("organellar symbol", rows[0]["detail"])
        self.assertIn("organellar symbol", rows[1]["detail"])
        self.assertIn("accession prefix", rows[2]["detail"])
        common = "COMMON\tsource\t\torganelle\tmitochondrion\n"
        self.assertEqual(self._review(common + entries), [rows[0], rows[2]])

    def test_product_review_is_independent_of_cds_size_review(self) -> None:
        rows = self._review(
            "ctg\tCDS\tother:1..90\tproduct\tlate\n"
            "\tCDS\t101..190\tcodon_start\t4\n"
            "\t\t\tproduct\tfiber\n"
        )
        self.assertCountEqual(
            [(r["warning"], r["location"]) for r in rows],
            [
                ("unreviewed_cds_location", "other:1..90"), ("cds_product_review", "other:1..90"),
                ("unreviewed_codon_start", "101..190"), ("cds_product_review", "101..190"),
            ],
        )

    def test_redundant_mrna_omission_preserves_transcript_evidence_and_partial_cds(self) -> None:
        source = "ctg\tsource\t1..900\n"
        mrna = "\tmRNA\tcomplement(join(1..40,61..99))\tlocus_tag\tTest_1\n"
        cds = "\tCDS\tcomplement(join(1..40,61..>99))\tlocus_tag\tTest_1\n"
        others = (
            "\tmRNA\t101..110\tlocus_tag\tTest_2\n"
            "\tmisc_feature\t101..110\tlocus_tag\tTest_2\n"
            "\tmRNA\t201..320\tlocus_tag\tTest_3\n"
            "\t\t\tnote\tRNA evidence\n"
            "\tCDS\t201..320\tlocus_tag\tTest_3\n"
            "\tmRNA\t401..520\tlocus_tag\tTest_4\n"
            "\tCDS\t404..520\tlocus_tag\tTest_4\n"
            "\tmRNA\t601..720\tlocus_tag\tTest_5\n"
            "\tmRNA\t610..720\tlocus_tag\tTest_5\n"
            "\tCDS\t601..720\tlocus_tag\tTest_5\n"
            "other\tsource\t1..900\n"
            "\tmRNA\tcomplement(join(1..40,61..99))\tlocus_tag\tTest_1\n"
        )
        result, count = omit_redundant_mrna(source + mrna + cds + others)
        self.assertEqual(count, 1)
        self.assertEqual(result, source + cds + others)

    def test_advisory_review_identifies_specific_loci_and_strands(self) -> None:
        ann = (
            "COMMON\tDATATYPE\t\ttype\tWGS\n"
            "ctg1\tsource\t1..1000\n"
            "\tCDS\tjoin(9,21..70)\tlocus_tag\tDemo_1\n"
            "\tCDS\tjoin(21..70,101..200)\tlocus_tag\tDemo_2\n"
            "\tCDS\tcomplement(join(21..70,301..400))\tlocus_tag\tDemo_3\n"
            "\tCDS\t501..>576\tlocus_tag\tDemo_4\n"
            "\ttRNA\t601..675\tlocus_tag\tDemo_Ile\n"
            "\t\t\tgene\ttrnI-CAU\n"
            "\t\t\tproduct\ttRNA-Met\n"
            "\ttRNA\t701..775\tlocus_tag\tDemo_fMet\n"
            "\t\t\tgene\ttrnfM-CAU\n"
            "\t\t\tproduct\ttRNA-Met\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            path, review = Path(directory) / "test.ann", Path(directory) / "warnings.tsv"
            path.write_text(ann)
            self.assertEqual(write_submission_review(path, review), 6)
            with review.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(path.read_text(), ann)
        self.assertEqual(
            {(r["warning"], r["locus_tag"], r["location"]) for r in rows},
            {
                ("missing_genome_coverage", "", ""),
                ("short_cds", "Demo_1", "join(9,21..70)"),
                ("short_cds", "Demo_4", "501..>576"),
                ("single_base_cds_segment", "Demo_1", "9"),
                ("shared_cds_segment", "Demo_1,Demo_2", "21..70"),
                ("trna_gene_product_mismatch", "Demo_Ile", "601..675"),
            },
        )
        self.assertIn("partial CDS", next(r["detail"] for r in rows if r["locus_tag"] == "Demo_4"))

    def test_only_matching_gap_replacement_without_separate_rna_evidence_is_consolidated(self) -> None:
        pair = (
            "\tmRNA\tcomplement(join(1..40,60..120))\tlocus_tag\tA_1\n"
            "\t\t\tnote\ttranscript_id:tx1\n"
            "\t\t\tartificial_location\tlow-quality sequence region\n"
            "\tmisc_feature\tcomplement(join(10..40,60..110))\tlocus_tag\tA_1\n"
            "\t\t\tnote\ttranscript_id:tx1\n"
        )
        head = "ctg\tsource\t1..200\n"
        result, count = consolidate_gap_mrna(head + pair)
        self.assertEqual(count, 1)
        self.assertNotIn("\tmRNA\t", result)
        self.assertIn("\tmisc_feature\tcomplement(join(10..40,60..110))", result)
        self.assertEqual(consolidate_gap_mrna(result), (result, 0))
        for changed in (
            pair.replace("\tnote\ttranscript_id:tx1\n", "\tnote\ttranscript_id:tx2\n", 1),
            pair.replace("\t\t\tartificial_location", "\t\t\tnote\tRNA evidence\n\t\t\tartificial_location"),
            pair.replace("10..40", "10..41"),
            pair + "\tCDS\tcomplement(10..40)\tlocus_tag\tA_1\n",
        ):
            with self.subTest(ann=changed):
                self.assertEqual(consolidate_gap_mrna(head + changed), (head + changed, 0))

    def test_short_and_shared_introns_report_loci_without_counting_trans_splicing(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            ann = Path(directory) / "test.ann"
            review = Path(directory) / "warnings.tsv"
            ann.write_text(
                "ctg\tsource\t1..1000\n"
                "\tmRNA\tjoin(1..50,60..135)\tlocus_tag\tA_1\n"
                "\tCDS\tjoin(15..50,60..135)\tlocus_tag\tA_1\n"
                "\tmRNA\tjoin(20..50,60..150)\tlocus_tag\tA_2\n"
                "\tCDS\tjoin(1..50,60..139)\tlocus_tag\tA_3\n"
                "\t\t\ttrans_splicing\t\n",
                encoding="utf-8",
            )
            self.assertEqual(write_submission_review(ann, review), 3)
            with review.open(newline="") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(write_submission_review(ann, review, minimum_intron_size=9), 2)
        self.assertEqual(
            [(row["warning"], row["locus_tag"], row["location"]) for row in rows],
            [("short_cds_intron", "A_1", "51..59"), ("shared_intron", "A_1,A_2", "51..59"),
             ("mrna_cds_shared_end", "A_1", "join(1..50,60..135)")],
        )
