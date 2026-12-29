import csv
import io
import tempfile
import tomllib
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from msspack.cli import main
from msspack.submission_checks import require_submission_review, write_candidate_review
from msspack.submission_exceptions import ReviewContext, review_directory
from msspack.utils import MSSPackError
from msspack.validation import validate_existing


class SubmissionExceptionTests(unittest.TestCase):
    def setUp(self) -> None:
        self.base = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.ann = self.base / "sample.ann"
        self.fasta = self.base / "sample.fasta"
        self.report = self.base / "validation/submission-review.tsv"

        def track_review(parent):
            directory = review_directory(parent)
            self.report = directory / "submission-review.tsv"
            self.audit = directory / "submission-decisions.toml"
            return directory

        self.enterContext(patch("msspack.validation.review_directory", side_effect=track_review))
        self.file = self.base / "reviewed.toml"
        self.ann.write_text("seq\tsource\t1..9\n" + "\tCDS\t1..9\tlocus_tag\tA\n" * 2)
        self.fasta.write_text(">seq\nATGAAATAA\n//\n")
        self.official = self.enterContext(patch("msspack.validation.run_validation", return_value={}))

    def validate(self, exceptions=None):
        return validate_existing(
            config_file=None, ann_path=self.ann, fasta_path=self.fasta, review_exceptions=exceptions,
        )

    def decisions(self):
        return tomllib.loads(self.audit.read_text())["approvals"]

    def test_duplicate_rows_partial_review_and_cli_retry_without_clobbering_input(self) -> None:
        args = ["validate", "--ann", str(self.ann), "--fasta", str(self.fasta)]
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(main(args), 1)
        self.assertIn("2 unresolved", stderr.getvalue())
        self.assertIn("--review-exceptions-stdin", stderr.getvalue())
        self.assertIn(str(self.audit), stderr.getvalue())
        original = self.report.read_bytes()
        header, first, second = original.splitlines()
        self.assertEqual(len(header.split(b"\t")), 6)
        self.assertEqual(first, second)
        one, two = self.decisions()
        self.assertNotEqual(one, two)
        self.assertEqual(self.decisions(), {one: "", two: ""})
        self.file.write_text(f'[approvals]\n{one} = "First miniature CDS for duplicate test"\n')
        with self.assertRaisesRegex(MSSPackError, "1 approved, 1 unresolved"):
            self.validate(tomllib.loads(self.file.read_text())["approvals"])
        self.assertEqual(self.decisions()[two], "")
        self.official.assert_not_called()
        text = self.file.read_text() + f'{two} = "Second copy retained for duplicate test"\n'
        self.file.write_text(text)
        with redirect_stderr(io.StringIO()) as stderr, redirect_stdout(io.StringIO()) as stdout:
            with self.file.open() as stream, patch("sys.stdin", stream):
                self.assertEqual(main([*args, "--review-exceptions-stdin"]), 0)
        self.assertEqual(stdout.getvalue(), "")
        self.assertIn("2 approved, 0 unresolved", stderr.getvalue())
        self.assertEqual(self.decisions(), tomllib.loads(text)["approvals"])
        self.assertEqual(self.file.read_text(), text)
        self.assertEqual(self.report.read_bytes(), original)
        self.official.assert_called_once()

    def test_exact_ann_fasta_and_all_finding_fields_are_bound(self) -> None:
        with self.assertRaisesRegex(MSSPackError, "2 unresolved"):
            self.validate()
        one, two = self.decisions()
        self.file.write_text(
            f'[approvals]\n{one} = "Synthetic short CDS"\n{two} = "Synthetic duplicate"\n'
        )
        report = self.report.read_text()
        for path, before, after in (
            (self.ann, "seq\tsource", "COMMON\tDATE\t\thold_date\t20320101\nseq\tsource"),
            (self.fasta, "AAA", "CCC"),
        ):
            with self.subTest(path=path):
                original = path.read_text()
                path.write_text(original.replace(before, after))
                with self.assertRaisesRegex(MSSPackError, "0 approved, 2 unresolved"):
                    self.validate(tomllib.loads(self.file.read_text())["approvals"])
                self.assertEqual(self.report.read_text(), report)
                path.write_text(original)
        for index in range(6):
            header, first, second = report.splitlines()
            fields = first.split("\t")
            fields[index] += "x"
            altered = self.base / str(index) / "submission-review.tsv"
            altered.parent.mkdir()
            altered.write_text("\n".join([header, "\t".join(fields), second]) + "\n")
            with self.subTest(field=index), self.assertRaisesRegex(MSSPackError, "1 approved, 1 unresolved"):
                approvals = tomllib.loads(self.file.read_text())["approvals"]
                require_submission_review(altered, ReviewContext(self.ann, self.fasta, approvals))
        self.official.assert_not_called()

    def test_even_exact_ids_cannot_approve_errors(self) -> None:
        self.ann.write_text(
            "COMMON\tDATE\t\thold_date\t20260229\nseq\tsource\t1..9\n"
            "\tCDS\t1..9\tlocus_tag\tA\n\tassembly_gap\t3..5\n"
        )
        write_candidate_review(self.ann, self.report)
        candidate = ReviewContext(self.ann, self.fasta)
        with self.report.open() as handle:
            _, *rows = csv.reader(handle, delimiter="\t")
        self.assertEqual([r[0] for r in rows], ["invalid_hold_date", "missing_estimated_length", "short_cds"])
        date, gap, short = [candidate.finding_id(i, row) for i, row in enumerate(rows, 2)]
        self.file.write_text(
            f'[approvals]\n{date} = "Attempt to waive date"\n{gap} = "Attempt to waive gap"\n'
            f'{short} = "Tiny synthetic coding model"\n'
        )
        with self.assertRaisesRegex(MSSPackError, "2 errors.*invalid_hold_date.*missing_estimated_length.*1 approved"):
            self.validate(tomllib.loads(self.file.read_text())["approvals"])
        self.assertEqual(list(self.decisions()), [short])
        self.assertEqual(self.audit.read_text().count("cannot approve"), 2)
        self.official.assert_not_called()

    def test_incomplete_cds_checks_cannot_be_approved_even_by_exact_id(self) -> None:
        for feature, code in (
            ("\tCDS\t1..9\tcodon_start\t4\n", "unreviewed_codon_start"),
            ("\tCDS\t1..9\tcodon_start\t\n", "unreviewed_codon_start"),
            ("\tCDS\t1..9\tcodon_start\t1\n\t\t\tcodon_start\t2\n", "unreviewed_codon_start"),
            ("\tCDS\t9..1\n", "unreviewed_cds_location"),
        ):
            with self.subTest(feature=feature):
                self.ann.write_text("seq\tsource\t1..9\n" + feature)
                diagnostic = self.base / "diagnostic.tsv"
                with redirect_stdout(io.StringIO()):
                    self.assertEqual(main(["review-submission", "--ann", str(self.ann),
                                           "--output", str(diagnostic)]), 0)
                with diagnostic.open(newline="") as stream:
                    _, row = csv.reader(stream, delimiter="\t")
                self.assertEqual(row[0], code)
                key = ReviewContext(self.ann, self.fasta).finding_id(2, row)
                with self.assertRaisesRegex(MSSPackError, f"1 error .*{code}.*0 approved"):
                    self.validate({key: "Attempted exception for failed CDS check"})
                self.assertEqual(self.report.read_bytes(), diagnostic.read_bytes())
                self.assertEqual(self.decisions(), {})
                self.assertIn("cannot approve", self.audit.read_text())
        self.official.assert_not_called()

    def test_unmeasurable_unknown_gaps_and_empty_submissions_cannot_be_approved(self) -> None:
        source = "seq\tsource\t1..9\n"
        sequence = self.fasta.read_text()
        cases = [
            ("seq\tsource\t1..0\n", sequence, "empty_submission"),
            ("seq\tsource\t8..2\n", sequence, "empty_submission"),
            (source + "later\tgene\t1..3\n", sequence + ">later\nACG\n", "empty_submission"),
            (source + "later\tsource\t1..0\n", sequence + ">later\nACG\n", "empty_submission"),
            *[(source, text, "empty_submission") for text in (
                "", "  \n\t\n", ">seq\n", ">seq\n \n//\n", "ACGT\n", ">seq\nZZZ\n//\n",
                sequence + ">later\n//\n", sequence + ">later\n", sequence + ">later\nZZZ\n//\n",
                sequence + ">later\n>last\nACG\n", sequence + ">\nAGT\n",
            )],
            *[(source + f"\tassembly_gap\t{location}\testimated_length\tunknown\n",
               sequence, "invalid_assembly_gap_location") for location in ("1..>1000", "<1..4", "", "7..2")],
        ]
        for ann, fasta, code in cases:
            with self.subTest(ann=ann, fasta=fasta):
                self.ann.write_text(ann)
                self.fasta.write_text(fasta)
                with self.assertRaisesRegex(MSSPackError, f"1 error .*{code}") as blocked:
                    self.validate()
                self.assertIn(str(self.report), str(blocked.exception))
                with self.report.open(newline="") as handle:
                    _, row = csv.reader(handle, delimiter="\t")
                self.assertEqual(row[0], code)
                key = ReviewContext(self.ann, self.fasta).finding_id(2, row)
                self.file.write_text(f'[approvals]\n{key} = "Attempted exception for malformed fixture"\n')
                with self.assertRaisesRegex(MSSPackError, f"1 error .*{code}"):
                    self.validate(tomllib.loads(self.file.read_text())["approvals"])
                self.assertEqual(self.decisions(), {})
                self.assertIn("cannot approve", self.audit.read_text())
        self.official.assert_not_called()

    def test_bad_exception_file_still_reports_unresolved_findings_and_current_ids(self) -> None:
        self.file.write_text("[approvals]\nshort_cds = 'all'\n")
        with self.assertRaisesRegex(MSSPackError, "exact .*finding ID.*0 approved, 2 unresolved") as error:
            self.validate(tomllib.loads(self.file.read_text())["approvals"])
        self.assertIn(str(self.report), str(error.exception))
        self.assertIn(str(self.audit), str(error.exception))
        self.assertEqual(self.report.read_text().count("short_cds"), 2)
        self.assertEqual(list(self.decisions().values()), ["", ""])
        self.official.assert_not_called()

    def test_reserved_sequence_name_in_either_input_is_unwaivable(self) -> None:
        header = "COMMON\tsource\t\tstrain\tExample\n"
        ordinary = "seq\tsource\t1..9\n"
        sequence = ">seq\nATGAAATAA\n"
        for ann, fasta in (
            (header + ordinary + "COMMON\tsource\t1..9\n", sequence),
            (header + ordinary, sequence + ">COMMON\nATGAAATAA\n"),
        ):
            self.ann.write_text(ann)
            self.fasta.write_text(fasta)
            with self.subTest(ann=ann, fasta=fasta), self.assertRaisesRegex(MSSPackError, "1 error .*reserved_entry_name"):
                self.validate()
            self.assertEqual(self.decisions(), {})
            self.assertIn("reserved_entry_name (error, cannot approve)", self.audit.read_text())
        self.official.assert_not_called()
        self.ann.write_text(header + ordinary)
        self.fasta.write_text(sequence)
        self.validate()
        self.official.assert_called_once()

    def test_invalid_decisions_are_rejected_even_without_warnings(self) -> None:
        self.ann.write_text("seq\tsource\t1..9\n")
        key = "a" * 64
        for text in (
            "", "[other]", "[approvals]\nshort_cds = 'allow'", "[approvals]\n'*' = 'all'",
            f"[approvals]\n{key} = 'a'\n{key} = 'b'", f"[approvals]\n{key} = true",
            f"[approvals]\n{key} = '   '", f"[approvals]\n{key} = []", "[approvals]\n[other]",
        ):
            self.file.write_text(text)
            with self.subTest(text=text), patch("sys.stdin", io.StringIO(text)), redirect_stderr(io.StringIO()) as err:
                self.assertEqual(main(["validate", "--ann", str(self.ann), "--fasta", str(self.fasta),
                                       "--review-exceptions-stdin"]), 1)
                self.assertIn("error:", err.getvalue())
            self.assertEqual(self.file.read_text(), text)
        for invalid in (self.file, "reviewed.toml", [], {1: "test"}, {key: 0}, {key: "a\nb"}):
            with self.subTest(invalid=invalid), self.assertRaises(MSSPackError):
                self.validate(invalid)
        self.official.assert_not_called()

    def test_decisions_are_exclusive_and_never_replace_input_aliases(self) -> None:
        self.file.write_text("[approvals]\n")
        for kind in ("regular", "hardlink", "symlink"):
            directory = self.base / kind
            directory.mkdir()
            report = directory / "submission-review.tsv"
            write_candidate_review(self.ann, report)
            audit = directory / "submission-decisions.toml"
            if kind == "regular":
                audit.write_bytes(self.file.read_bytes())
            elif kind == "hardlink":
                audit.hardlink_to(self.file)
            else:
                audit.symlink_to(self.file)
            with self.subTest(kind=kind), self.assertRaisesRegex(MSSPackError, "overwrite|link"):
                require_submission_review(report, ReviewContext(self.ann, self.fasta))
            self.assertEqual(audit.read_text(), "[approvals]\n")
            self.assertEqual(self.file.read_text(), "[approvals]\n")
        self.official.assert_not_called()
