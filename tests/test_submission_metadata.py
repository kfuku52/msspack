"""Synthetic genome MSS examples for the advisory metadata review."""
from __future__ import annotations

import csv
import io
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from msspack.cli import main
from msspack.submission_review import write_submission_review
from msspack.utils import MSSPackError

_ASSEMBLY = (
    "COMMON\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"
    "\t\t\tAssembly Name\tModel A\n"
    "\t\t\tAssembly Method\tMethod A\n"
    "\t\t\tGenome Coverage\t12x\n"
    "\t\t\tSequencing Technology\tReader A\n"
)
_ENTRY = "seq1\tsource\t1..2000\torganism\tExample species\n"
_OVERRIDE = "\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"


class SubmissionMetadataTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        self.primary = root / "first.ann.txt"
        self.companion = root / "second.ann.txt"
        self.output = root / "review.tsv"

    def review(self, first: str, second: str | None = None, *options: str) -> list[list[str]]:
        self.primary.write_text(first, encoding="utf-8")
        args = ["review-submission", "--ann", str(self.primary), "--output", str(self.output), *options]
        if second is not None:
            self.companion.write_text(second, encoding="utf-8")
            args.extend(["--companion-ann", str(self.companion)])
        with redirect_stdout(io.StringIO()) as printed:
            self.assertEqual(main(args), 0)
        self.assertEqual(self.primary.read_bytes(), first.encode())
        if second is not None:
            self.assertEqual(self.companion.read_bytes(), second.encode())
        with self.output.open(encoding="utf-8", newline="") as report:
            header, *rows = csv.reader(report, delimiter="\t")
        self.assertEqual(header, ["warning", "entry", "feature", "locus_tag", "location", "detail"])
        self.assertTrue(all(len(row) == 6 for row in rows))
        self.assertEqual(printed.getvalue(), f"{self.output}\t{len(rows)} warnings\n")
        return rows

    def test_effective_values_ignore_unrelated_comments_methods_and_overridden_defaults(self) -> None:
        first = (
            _ASSEMBLY
            + "\tsource\t\tstrain\tS1\n"
            + _ENTRY
            + "\tST_COMMENT\t\ttagset_id\tUnrelated-Data\n"
            "\t\t\tAssembly Name\tDifferent name\n"
            "seq2\tsource\t1..1500\tstrain\tS1\n"
            + _OVERRIDE
            + "\t\t\tAssembly Method\tMethod B\n"
        )
        second = (
            _ASSEMBLY.replace("Model A", "Unused")
            + "\tsource\t\tstrain\tUnused\n"
            + _ENTRY
            + "\t\t\tstrain\tS1\n"
            + _OVERRIDE
            + "\t\t\tAssembly Name\tModel A\n"
        )
        self.assertEqual(self.review(first, second, "--expected-strain", "S1"), [])

    def test_only_single_source_entries_contribute_metadata_examples(self) -> None:
        unsupported = (
            "no_source\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"
            "\t\t\tGenome Coverage\t50x\n"
            "multiple\tsource\t1..1000\tstrain\tS3\n"
            "\tsource\t1001..2000\tstrain\tS4\n"
        )
        first = _ASSEMBLY + unsupported + _ENTRY + "\t\t\tstrain\tS1\n"
        second = _ASSEMBLY + _ENTRY + "\t\t\tstrain\tS2\n"
        rows = self.review(first, second)
        self.assertEqual([r[:2] for r in rows], [
            ["empty_submission", "no_source"], ["unreviewed_source", "multiple"],
            ["companion_strain_mismatch", "seq1"],
        ])
        self.assertIn("primary:", rows[0][-1])
        self.assertIn("primary:", rows[1][-1])
        self.assertIn("seq1='S1'", rows[2][-1])
        self.assertIn("seq1='S2'", rows[2][-1])

    def test_multiple_sources_are_reported_in_sequence_and_common_diagnostics(self) -> None:
        for entry, body in (
            ("seq", "seq\tsource\t1..500\n\tsource\t501..1000\n"),
            ("COMMON", "COMMON\tsource\t\tstrain\tA\n\tsource\t\tstrain\tB\n" + _ENTRY),
        ):
            with self.subTest(entry=entry):
                [row] = self.review(body)
                self.assertEqual(row[:3], ["unreviewed_source", entry, "source"])
                self.assertIn("one source", row[-1])

    def test_wgs_coverage_uses_effective_assembly_metadata(self) -> None:
        wgs = "\tDATATYPE\t\ttype\tWGS\n"
        unrelated = "\tST_COMMENT\t\ttagset_id\tUnrelated-Data\n\t\t\tGenome Coverage\t50x\n"
        override = _OVERRIDE + "\t\t\tGenome Coverage\t   \n"
        later = _ENTRY.replace("seq1", "seq2")
        for body in (
            _ASSEMBLY + wgs + _ENTRY + override + later,
            _ASSEMBLY.replace("12x", "   ") + wgs + _ENTRY + unrelated + later
            + _OVERRIDE + "\t\t\tGenome Coverage\tUnknown\n",
        ):
            with self.subTest(body=body):
                rows = self.review(body)
                self.assertEqual([row[:2] for row in rows], [
                    ["missing_genome_coverage", "seq1"], ["inconsistent_genome_coverage", "seq2"],
                ])
                self.assertIn("<missing>", rows[1][-1])

    def test_within_file_comparison_uses_each_field_and_reports_distinct_values_once(self) -> None:
        different = (
            "seq2\tsource\t1..1500\tstrain\tS2\n"
            "\t\t\tisolate\tI2\n"
            "\tDATE\t\thold_date\t20300102\n"
            + _OVERRIDE
            + "\t\t\tAssembly Name\tModel B\n"
            "\t\t\tGenome Coverage\t23x\n"
            "\t\t\tSequencing Technology\tReader B\n"
        )
        first = (
            _ASSEMBLY
            + "\tDATE\t\thold_date\t20300101\n"
            "\tsource\t\tstrain\tS1\n"
            + _ENTRY
            + different
            + different.replace("seq2", "seq3")
            + _ENTRY.replace("seq1", "seq4")
        )
        rows = self.review(first)
        self.assertEqual([r[1] for r in rows if r[0] == "misplaced_hold_date"], ["seq2", "seq3"])
        rows = [r for r in rows if r[0] != "misplaced_hold_date"]
        self.assertCountEqual([r[0] for r in rows], [
            "inconsistent_assembly_name", "inconsistent_genome_coverage", "inconsistent_sequencing_technology",
            "inconsistent_isolate", "inconsistent_strain", "inconsistent_hold_date",
        ])
        for row in rows:
            self.assertEqual(row[1], "seq2")
            self.assertIn("seq1", row[-1])
            self.assertNotIn("primary", row[-1])
        details = {r[0]: r[-1] for r in rows}
        self.assertIn("<missing>", details["inconsistent_isolate"])
        self.assertIn("12x", details["inconsistent_genome_coverage"])
        self.assertIn("23x", details["inconsistent_genome_coverage"])

    def test_companion_comparison_includes_later_entries_and_missing_fields(self) -> None:
        first = _ASSEMBLY + "\tDATE\t\thold_date\t20300101\n" + _ENTRY + "\t\t\tstrain\tS1\n"
        second = (
            _ASSEMBLY.replace("Reader A", "Reader B").replace("12x", "Unknown")
            + "\tsource\t\tisolate\tI1\n"
            + _ENTRY
            + "seq2\tsource\t1..3000\torganism\tExample species\n"
            + _OVERRIDE
            + "\t\t\tAssembly Name\tModel B\n"
        )
        rows = self.review(first, second)
        self.assertCountEqual([r[0] for r in rows], [
            "inconsistent_assembly_name", "companion_assembly_name_mismatch",
            "companion_genome_coverage_mismatch", "companion_sequencing_technology_mismatch",
            "companion_strain_mismatch", "companion_isolate_mismatch", "companion_hold_date_mismatch",
        ])
        for code, *_, detail in rows:
            self.assertIn("companion", detail)
            if code.startswith("companion_"):
                self.assertIn("primary", detail)
            if code == "companion_assembly_name_mismatch":
                self.assertIn("Model A", detail)
                self.assertIn("Model B", detail)
                self.assertIn("seq2", detail)
            if code == "companion_hold_date_mismatch":
                self.assertIn("<missing>", detail)

    def test_assembly_fields_are_compared_across_organelle_types(self) -> None:
        first = _ASSEMBLY + "mt\tsource\t1..3000\torganelle\tmitochondrion\n"
        plastid = (
            "pt\tsource\t1..2000\torganelle\tplastid\n"
            + _OVERRIDE
            + "\t\t\tAssembly Name\tModel B\n"
            "\t\t\tAssembly Method\tMethod B\n"
            "\t\t\tGenome Coverage\tUnknown\n"
            "\t\t\tSequencing Technology\tReader B\n"
        )
        fields = ["assembly_name", "genome_coverage", "sequencing_technology"]
        within = [f"inconsistent_{field}" for field in fields]
        for organelle in ("plastid", "mitochondrion"):
            rows = self.review(first + plastid.replace("plastid", organelle))
            self.assertCountEqual([r[0] for r in rows], within)
            for row in rows:
                self.assertEqual(row[1:3], ["pt", "ST_COMMENT"])
                self.assertIn("mt", row[-1])
        source_change = first.replace("mitochondrion\n", "mitochondrion\n\t\t\tisolate\tI1\n")
        self.assertCountEqual([r[0] for r in self.review(source_change + plastid)], [*within, "inconsistent_isolate"])
        self.assertCountEqual([r[0] for r in self.review(first, _ASSEMBLY + plastid)],
                              [f"companion_{field}_mismatch" for field in fields])

    def test_matching_mitochondria_do_not_hide_different_plastid_coverage(self) -> None:
        common = _ASSEMBLY.replace("12x", "30x") + "\tDATATYPE\t\ttype\tMISC\n"
        mt = "mt\tsource\t1..3000\torganelle\tmitochondrion\n"
        pt = "pt\tsource\t1..2000\torganelle\tplastid\n" + _OVERRIDE + "\t\t\tGenome Coverage\t12x\n"
        other = pt.replace("plastid", "plastid:chloroplast").replace("12x", "23x")
        for shared in ("", mt):
            with self.subTest(shared_mitochondrion=bool(shared)):
                first = common + shared + pt + pt.replace("pt\t", "repeat1\t")
                second = common + shared + other + other.replace("pt\t", "repeat2\t")
                rows = self.review(first, second)
                within = [["inconsistent_genome_coverage", "pt"]] * (2 if shared else 0)
                self.assertCountEqual([r[:2] for r in rows], [
                    *within, ["companion_genome_coverage_mismatch", "pt"],
                ])
                detail = next(r[-1] for r in rows if r[0] == "companion_genome_coverage_mismatch")
                self.assertIn("primary", detail)
                self.assertIn("pt='12x'", detail)
                self.assertIn("companion", detail)
                self.assertIn("pt='23x'", detail)
                self.assertNotIn("repeat", detail)

    def test_companion_compares_distinct_values_independently_of_entry_order_and_organelle(self) -> None:
        mt = "mt\tsource\t1..3000\torganelle\tmitochondrion\n"
        pt = "pt\tsource\t1..2000\torganelle\tplastid\n"
        deeper = _OVERRIDE + "\t\t\tGenome Coverage\t23x\n"
        primary = _ASSEMBLY + mt + pt + deeper
        for companion in (_ASSEMBLY + pt + deeper + mt, _ASSEMBLY + pt + mt + deeper):
            rows = self.review(primary, companion)
            self.assertEqual([r[:2] for r in rows], [
                ["inconsistent_genome_coverage", "pt"],
                ["inconsistent_genome_coverage", "mt"],
            ])
            self.assertTrue(rows[0][-1].startswith("primary:"))
            self.assertTrue(rows[1][-1].startswith("companion:"))
            for row in rows:
                self.assertIn("12x", row[-1])
                self.assertIn("23x", row[-1])
        rows = self.review(primary, _ASSEMBLY + mt.replace("mt", "other"))
        self.assertCountEqual([r[:2] for r in rows], [
            ["inconsistent_genome_coverage", "pt"],
            ["companion_genome_coverage_mismatch", "pt"],
        ])

    def test_verified_expectations_apply_to_both_even_when_files_agree(self) -> None:
        ann = _ASSEMBLY + "\tsource\t\tisolate\tI1\n" + _ENTRY
        rows = self.review(ann, ann, "--expected-isolate", "I2", "--expected-strain", "S2",
                           "--expected-hold-date", "20320229")
        for role in ("primary", "companion"):
            details = {r[0]: r[-1] for r in rows if r[-1].startswith(role)}
            self.assertEqual(set(details), {"unexpected_isolate", "unexpected_strain", "unexpected_hold_date"})
            self.assertIn("I1", details["unexpected_isolate"])
            self.assertIn("I2", details["unexpected_isolate"])
            self.assertIn("<missing>", details["unexpected_strain"])
            self.assertIn("20320229", details["unexpected_hold_date"])
        self.assertEqual(len(rows), 6)
        self.assertEqual(self.review(ann, None, "--expected-isolate", "I1"), [])

    def test_existing_checks_run_independently_and_keep_single_input_details(self) -> None:
        short = _ENTRY.replace("2000", "300")
        wgs = "COMMON\tDATATYPE\t\ttype\tWGS\n" + short
        single = self.review(wgs)
        self.assertEqual([r[0] for r in single], ["short_wgs_entry", "missing_genome_coverage"])
        for role, first, second in (("primary", wgs, short), ("companion", short, wgs)):
            self.assertEqual(self.review(first, second), [[*r[:-1], f"{role}: {r[-1]}"] for r in single])

    def test_circular_draft_and_trna_suffix_are_independent_organelle_findings(self) -> None:
        ann = (
            "COMMON\tsource\t\torganelle\tplastid\n"
            "seq1\tTOPOLOGY\t\tcircular\n"
            "\tsource\t1..2000\tff_definition\tDraft sequence\n"
            "\ttRNA\t10..90\tgene\ttrnH-GUG\n"
            "\t\t\tlocus_tag\tT1\n"
            "\t\t\tproduct\ttRNA-Gly\n"
            "\ttRNA\t100..180\tgene\ttrnfM-CAU\n"
            "\t\t\tlocus_tag\tT2\n"
            "\t\t\tproduct\ttRNA-Met\n"
            "\ttRNA\t200..280\tgene\ttrnH\n"
            "\ttRNA\t300..380\tgene\ttrnH-other\n"
            "seq2\tsource\t1..1800\tff_definition\tdraft sequence\n"
            "\tTOPOLOGY\t\tlinear\t\n"
        )
        rows = self.review(ann)
        self.assertCountEqual([r[:5] for r in rows], [
            ["circular_organelle_draft_definition", "seq1", "source", "", "1..2000"],
            ["organelle_trna_gene_suffix", "seq1", "tRNA", "T1", "10..90"],
            ["organelle_trna_gene_suffix", "seq1", "tRNA", "T2", "100..180"],
            ["trna_gene_product_mismatch", "seq1", "tRNA", "T1", "10..90"],
        ])
        self.assertIn("Draft sequence", rows[0][-1])

    def test_draft_requires_organelle_and_valueless_circular_marker(self) -> None:
        draft = "COMMON\tTOPOLOGY\t\tcircular\t\n" + _ENTRY + "\t\t\tff_definition\tdraft genome\n"
        self.assertEqual(self.review(draft + "\ttRNA\t1..80\tgene\ttrnfM-CAU\n"), [])
        organelle = draft + "\t\t\torganelle\tmitochondrion\n"
        self.assertEqual([r[0] for r in self.review(organelle)], ["circular_organelle_draft_definition"])
        self.assertEqual(self.review(organelle.replace("draft genome", "DNA region")), [])
        self.assertEqual(self.review(organelle.replace("circular\t", "circular\tyes")), [])
        self.assertEqual(self.review(organelle + "\tTOPOLOGY\t\tlinear\n"), [])

    def test_invalid_expectations_and_bad_companion_preserve_existing_report(self) -> None:
        self.primary.write_text(_ENTRY, encoding="utf-8")
        self.output.write_text("prior report", encoding="utf-8")
        args = ["review-submission", "--ann", str(self.primary), "--output", str(self.output)]
        for option, value in (("--expected-hold-date", "20300229"), ("--expected-hold-date", "2030-01-01"),
                              ("--expected-isolate", " "), ("--expected-strain", "")):
            with self.subTest(value=value), redirect_stderr(io.StringIO()) as error:
                self.assertEqual(main([*args, option, value]), 1)
                self.assertIn(option, error.getvalue())
        with self.assertRaisesRegex(MSSPackError, "not found"):
            write_submission_review(self.primary, self.output, companion_ann=self.companion)
        self.companion.write_text("bad row\n", encoding="utf-8")
        with self.assertRaisesRegex(MSSPackError, "columns"):
            write_submission_review(self.primary, self.output, companion_ann=self.companion)
        self.assertEqual(self.output.read_text(encoding="utf-8"), "prior report")

    def test_output_must_not_alias_either_input(self) -> None:
        for path in (self.primary, self.companion):
            path.write_text(_ENTRY, encoding="utf-8")
        for path in (self.primary, self.companion):
            link = path.with_suffix(".link")
            link.symlink_to(path)
            hardlink = path.with_suffix(".hardlink")
            hardlink.hardlink_to(path)
            for output in (path, link, hardlink):
                with self.subTest(output=output), self.assertRaisesRegex(MSSPackError, "must differ"):
                    write_submission_review(self.primary, output, companion_ann=self.companion)
                self.assertEqual(path.read_bytes(), _ENTRY.encode())

    def test_output_alias_through_missing_directory_protects_both_inputs(self) -> None:
        for path in (self.primary, self.companion):
            with self.subTest(path=path):
                self.primary.write_text(_ENTRY, encoding="utf-8")
                self.companion.write_text(_ENTRY, encoding="utf-8")
                alias = path.with_name(path.name.upper())
                if not alias.exists():  # Exercise the same identity check on case-sensitive volumes.
                    alias.hardlink_to(path)
                missing = path.with_suffix(".missing")
                output = missing / ".." / alias.name
                self.assertTrue(output.resolve().samefile(path))
                with self.assertRaisesRegex(MSSPackError, "must differ"):
                    write_submission_review(self.primary, output, companion_ann=self.companion)
                self.assertEqual(path.read_bytes(), _ENTRY.encode())
                self.assertFalse(missing.exists())
