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
from msspack.submission_review import submission_warnings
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

    def test_review_must_parse_the_fingerprinted_ann_and_fasta_bytes(self) -> None:
        header = b"COMMON\tDATATYPE\t\ttype\tWGS\r\n\tST_COMMENT\t\tGenome Coverage\t20x\r\n"
        source = b"seq\tsource\t1..3\r\n"
        original_open = Path.open
        alternate = self.base / "alternate"
        for path, bad, good in (
            (self.fasta, b">seq\r\nZZZ\r\n", b">seq\r\nACG\r\n"),
            (self.ann, header + b"\tDATE\t\thold_date\t20310229\r\n" + source, header + source),
        ):
            self.ann.write_bytes(header + source)
            self.fasta.write_bytes(b">seq\r\nACG\r\n")
            path.write_bytes(bad)
            alternate.write_bytes(good)

            def switch(target, *args, path=path, **kwargs):
                return original_open(alternate if target == path else target, *args, **kwargs)

            def substitute(*args, switch=switch, **kwargs):
                with patch.object(Path, "open", switch):
                    write_candidate_review(*args, **kwargs)

            with self.subTest(path=path), patch("msspack.validation.write_candidate_review", substitute):
                with self.assertRaisesRegex(MSSPackError, f"review input changed.*{path.name}"):
                    self.validate()
                self.assertEqual(path.read_bytes(), bad)
                self.assertFalse(self.audit.exists())
                self.official.assert_not_called()
            with self.assertRaisesRegex(MSSPackError, "empty_submission|invalid_hold_date"):
                self.validate()
            self.official.assert_not_called()
        self.ann.write_bytes(header + source)
        self.validate()
        self.official.assert_called_once()
        self.assertEqual(list(self.decisions().values()), [""])

    def test_short_warning_limits_and_common_fragments_survive_approved_reuse(self) -> None:
        self.ann.write_text(
            "COMMON\tDATATYPE\t\ttype\tWGS\n\ttRNA\t\tgene\ttrnH-GUG\n\t\t\tproduct\ttRNA-Gly\n"
            "seq\tsource\t1..999\n\tCDS\t1..94\tcodon_start\t3\n"
            "\tCDS\tcomplement(join(1..40,101..154))\tcodon_start\t3\n"
        )
        self.fasta.write_text(">seq\n" + "A" * 999 + "\n//\n")
        self.validate()
        with self.report.open(newline="") as handle:
            _, *rows = csv.reader(handle, delimiter="\t")
        self.assertEqual([r[0] for r in rows], [
            "trna_gene_product_mismatch", "short_wgs_entry", "short_cds", "short_cds", "missing_genome_coverage",
        ])
        self.assertEqual([r[1] for r in (rows[0], rows[-1])], ["COMMON", "COMMON"])
        approvals = dict.fromkeys(self.decisions(), "Reviewed these boundary cases")
        self.assertEqual(len(approvals), 5)
        cached = review_directory(self.base) / self.report.name
        cached.write_bytes(self.report.read_bytes())
        self.assertEqual(require_submission_review(
            cached, ReviewContext(self.ann, self.fasta, approvals), reused=True,
        ), 5)
        self.assertEqual(tomllib.loads(cached.with_name(self.audit.name).read_text())["approvals"], approvals)

    def test_reader_rejects_substituted_stream_even_when_report_path_is_unchanged(self) -> None:
        self.ann.write_text("COMMON\tDATE\t\thold_date\t20310229\n" + self.ann.read_text())
        original_open = Path.open
        original_load = ReviewContext.load_approvals
        alternate = self.base / "warnings.tsv"
        streams = []

        def open_alternate(path, *args, **kwargs):
            if path == self.report and not streams:
                streams.append(path)
                return original_open(alternate, *args, **kwargs)
            return original_open(path, *args, **kwargs)

        def after_fingerprint(candidate):
            original_load(candidate)
            header, error, *warnings = self.report.read_bytes().splitlines(keepends=True)
            self.assertTrue(error.startswith(b"invalid_hold_date\t"))
            self.assertEqual(len(warnings), 2)
            alternate.write_bytes(header + b"".join(warnings))
            self.enterContext(patch.object(Path, "open", open_alternate))

        with patch.object(ReviewContext, "load_approvals", after_fingerprint):
            with self.assertRaisesRegex(MSSPackError, "changed.*submission-review.tsv"):
                self.validate()
        self.assertEqual(streams, [self.report])
        self.assertIn("invalid_hold_date", self.report.read_text())
        self.assertFalse(self.audit.exists())
        self.official.assert_not_called()

    def test_changed_approvals_during_generation_stop_validation_until_retry(self) -> None:
        self.validate()
        self.official.reset_mock()
        approved = dict.fromkeys(self.decisions(), "Reviewed short CDS")
        supplied = {}

        def add_during_review(*args, **kwargs):
            supplied.update(approved)
            write_candidate_review(*args, **kwargs)

        with patch("msspack.validation.write_candidate_review", side_effect=add_during_review):
            with self.assertRaisesRegex(MSSPackError, "exceptions changed.*0 approved, 2 unresolved"):
                self.validate(supplied)
        self.official.assert_not_called()
        self.assertEqual(self.decisions(), dict.fromkeys(approved, ""))
        self.validate(supplied)
        self.assertEqual(self.decisions(), approved)
        self.official.assert_called_once()

    def test_duplicate_rows_partial_review_and_cli_retry_without_clobbering_input(self) -> None:
        args = ["validate", "--ann", str(self.ann), "--fasta", str(self.fasta)]
        with redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(main(args), 0)
        self.assertIn("0 approved, 2 unresolved", stderr.getvalue())
        self.assertIn("short_cds=2", stderr.getvalue())
        self.official.assert_called_once()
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
        with redirect_stderr(io.StringIO()) as stderr:
            self.validate(tomllib.loads(self.file.read_text())["approvals"])
        self.assertIn("1 approved, 1 unresolved", stderr.getvalue())
        self.assertIn("Unresolved (short_cds=1)", stderr.getvalue())
        self.assertEqual(self.decisions(), {one: "First miniature CDS for duplicate test", two: ""})
        self.assertEqual(self.official.call_count, 2)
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
        self.assertEqual(self.official.call_count, 3)

    def test_exact_ann_fasta_and_all_finding_fields_are_bound(self) -> None:
        self.validate()
        self.assertEqual(list(self.decisions().values()), ["", ""])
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
                with redirect_stderr(io.StringIO()) as err:
                    self.validate(tomllib.loads(self.file.read_text())["approvals"])
                self.assertIn("0 approved, 2 unresolved", err.getvalue())
                self.assertTrue({one, two}.isdisjoint(self.decisions()))
                self.assertEqual(list(self.decisions().values()), ["", ""])
                self.assertEqual(self.report.read_text(), report)
                path.write_text(original)
        for index in range(6):
            header, first, second = report.splitlines()
            fields = first.split("\t")
            fields[index] = ["cds_product_review", "other", "CDSx", "B", "1..6", "Other detail"][index]
            altered = self.base / str(index) / "submission-review.tsv"
            altered.parent.mkdir()
            altered.write_text("\n".join([header, "\t".join(fields), second]) + "\n")
            with self.subTest(field=index):
                approvals = tomllib.loads(self.file.read_text())["approvals"]
                candidate = ReviewContext(self.ann, self.fasta, approvals)
                self.assertNotEqual(candidate.finding_id(2, fields), one)
                if index == 2:  # A different feature cannot be a short CDS.
                    with self.assertRaisesRegex(MSSPackError, "submission-review.tsv.*line 2"):
                        require_submission_review(altered, candidate)
                    self.assertFalse(altered.with_name(self.audit.name).exists())
                    continue
                self.assertEqual(require_submission_review(altered, candidate), 2)
                audit = tomllib.loads(altered.with_name(self.audit.name).read_text())["approvals"]
                self.assertNotIn(one, audit)
                self.assertEqual(audit, {candidate.finding_id(2, fields): "", two: approvals[two]})
        self.assertEqual(self.official.call_count, 3)

    def test_malformed_report_stops_validation_even_with_exact_approval(self) -> None:
        header = "warning\tentry\tfeature\tlocus_tag\tlocation\tdetail\n"
        for row in (
            ["invalid_hold_date ", "COMMON", "DATE", "", "", "Invalid date"],
            ["short_cds", "seq", "CDS", "A", "1..9", ""],
            ["short_cds", "seq", "DATE", "A", "1..9", "Not a CDS"],
            ["short_cds", "seq", "CDS", "A", "1..9x", "Broken location"],
            ["short_cds", "seq", "CDS", "A", "1..9", "Broken\x01detail"],
            ["unexpected_isolate", "", "source", "", "", "Missing entry"],
            ["invalid_hold_date", "", "DATE", "", "", "Missing date entry"],
        ):
            key = ReviewContext(self.ann, self.fasta).finding_id(2, row)
            damaged = header + "\t".join(row) + "\n"
            with self.subTest(row=row), patch(
                "msspack.validation.write_candidate_review",
                side_effect=lambda ann, report, text=damaged, **kwargs: report.write_text(text),
            ):
                with self.assertRaisesRegex(MSSPackError, "submission-review.tsv.*line 2"):
                    self.validate({key: "This must not authorize a damaged report"})
                self.assertEqual(self.report.read_text(), damaged)
                self.assertFalse(self.audit.exists())
                self.official.assert_not_called()

    def test_shared_tags_need_at_least_one_possible_unpadded_separator(self) -> None:
        self.ann.write_text("seq\tsource\t1..300\n" + "".join(
            f"\tCDS\tjoin(1..120,151..{end})\tlocus_tag\t{tag}\n"
            for tag, end in (("A ", 240), ("B ", 250), ("C", 260))
        ))
        self.fasta.write_text(">seq\n" + "A" * 300 + "\n//\n")
        with self.assertRaisesRegex(MSSPackError, "2 errors .*ambiguous_annotation_row=2.*2 unresolved"):
            self.validate()
        self.official.assert_not_called()
        with self.report.open(newline="") as stream:
            header, error1, error2, segment, intron = csv.reader(stream, delimiter="\t")
        self.assertEqual([error1[0], error2[0]], ["ambiguous_annotation_row"] * 2)
        self.assertEqual([segment[0], intron[0]], ["shared_cds_segment", "shared_intron"])
        context = ReviewContext(self.ann, self.fasta)
        for row in (segment, intron):
            self.assertEqual(row[3], "A ,B ,C")
            key = context.finding_id(2, row)
            for reused in (False, True):
                for supplied in ({}, {key: "Exact ID"}):
                    report = review_directory(self.base) / self.report.name
                    with report.open("w", newline="") as stream:
                        csv.writer(stream, delimiter="\t", lineterminator="\n").writerows([header, row])
                    with self.subTest(code=row[0], reused=reused, approved=bool(supplied)):
                        with self.assertRaisesRegex(MSSPackError, "submission-review.tsv.*line 2"):
                            require_submission_review(
                                report, ReviewContext(self.ann, self.fasta, supplied), reused=reused,
                            )
                        self.assertFalse(report.with_name(self.audit.name).exists())

    def test_shared_locus_tags_with_commas_keep_their_bytes_and_ids_on_reuse(self) -> None:
        cases = (("A,", "B", "A,,B"), ("A", "A,A", "A,A,A"), ("A, B", "C", "A, B,C"),
                 ("A ,B", "C", "A ,B,C"), ("A", "B ,C", "A,B ,C"))
        for first, second, display in cases:
            with self.subTest(display=display):
                self.ann.write_text(
                    "seq\tsource\t1..300\n"
                    f"\tCDS\tjoin(1..120,151..240)\tlocus_tag\t{first}\n"
                    f"\tCDS\tjoin(1..120,151..260)\tlocus_tag\t{second}\n"
                )
                self.fasta.write_text(">seq\n" + "A" * 300 + "\n//\n")
                with redirect_stderr(io.StringIO()) as err:
                    self.validate()
                self.assertIn("0 approved, 2 unresolved", err.getvalue())
                expected = (
                    "warning\tentry\tfeature\tlocus_tag\tlocation\tdetail\n"
                    f"shared_cds_segment\tseq\tCDS\t{display}\t1..120\tExact same-strand segment at distinct loci\n"
                    f"shared_intron\tseq\tCDS\t{display}\t121..150\t{first} (CDS); {second} (CDS)\n"
                )
                self.assertEqual(self.report.read_text(), expected)
                before = self.report.read_bytes()
                candidate = ReviewContext(self.ann, self.fasta)
                ids = [candidate.finding_id(i, row.split("\t")) for i, row in enumerate(expected.splitlines()[1:], 2)]
                self.assertEqual(self.decisions(), dict.fromkeys(ids, ""))
                approvals = dict.fromkeys(ids, "Reviewed overlapping models")
                cached = review_directory(self.base) / self.report.name
                cached.write_bytes(before)
                self.assertEqual(require_submission_review(
                    cached, ReviewContext(self.ann, self.fasta, approvals), reused=True,
                ), 2)
                self.assertEqual(cached.read_bytes(), before)
                self.assertEqual(tomllib.loads(cached.with_name(self.audit.name).read_text())["approvals"], approvals)
        self.assertEqual(self.official.call_count, len(cases))

    def test_unicode_decisions_round_trip_and_invalid_retry_cannot_reuse_a_reason(self) -> None:
        self.validate()
        first, second = self.decisions()
        reason = '確認済み "β" \\ copy 🧬'
        approvals = {first: reason}
        candidate = ReviewContext(self.ann, self.fasta, approvals)
        for index, invalid in enumerate(("", "\u3000", "bad\x7f", "bad\ud800", "bad\nline")):
            directory = self.base / str(index)
            directory.mkdir()
            report = directory / self.report.name
            report.write_bytes(self.report.read_bytes())
            with self.subTest(reason=invalid):
                approvals[first] = reason
                self.assertEqual(require_submission_review(report, candidate, reused=True), 2)
                audit = directory / self.audit.name
                self.assertEqual(tomllib.loads(audit.read_text())["approvals"], {first: reason, second: ""})
                retry = directory / "retry" / report.name
                retry.parent.mkdir()
                retry.write_bytes(report.read_bytes())
                approvals[first] = invalid
                with self.assertRaisesRegex(MSSPackError, "justification.*0 approved, 2 unresolved"):
                    require_submission_review(retry, candidate, reused=True)
                failed = retry.with_name(self.audit.name)
                self.assertEqual(tomllib.loads(failed.read_text())["approvals"], {first: "", second: ""})
                self.assertEqual(failed.read_text().count("(pending)"), 2)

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

    def test_product_warning_preserves_the_following_location_error(self) -> None:
        self.ann.write_text("seq\tsource\t1..9\n\tCDS\t\tproduct\tfiber\n\tCDS\t1..9\n")
        with self.assertRaisesRegex(MSSPackError, "1 error .*unreviewed_cds_location.*2 warnings.*2 unresolved"):
            self.validate()
        with self.report.open() as handle:
            _, product, error, short = csv.reader(handle, delimiter="\t")
        self.assertEqual([product[0], error[0], short[0]],
                         ["cds_product_review", "unreviewed_cds_location", "short_cds"])
        candidate = ReviewContext(self.ann, self.fasta)
        self.assertEqual(self.decisions(), {candidate.finding_id(2, product): "", candidate.finding_id(4, short): ""})
        self.assertIn("unreviewed_cds_location (error, cannot approve)", self.audit.read_text())
        self.official.assert_not_called()

    def test_unreadable_locations_require_their_error_even_with_exact_approvals(self) -> None:
        for text, warning, error in (
            ("seq\tsource\t1..9\n\tCDS\tother:1..90\tlocus_tag\tA\n\t\t\tproduct\tlate\n\t\t\tproduct\tfiber\n",
             "cds_product_review", "unreviewed_cds_location"),
            ("seq\tsource\tother:1..90\torganelle\tplastid\n\t\t\tff_definition\tDraft sequence\n"
             "\tTOPOLOGY\t\tcircular\n", "circular_organelle_draft_definition", "empty_submission"),
        ):
            self.ann.write_text(text)
            with self.subTest(warning=warning), self.assertRaisesRegex(MSSPackError, f"1 error .*{error}.*{warning}"):
                self.validate()
            with self.report.open(newline="") as stream:
                _, *rows = csv.reader(stream, delimiter="\t")
            self.assertEqual([r[0] for r in rows], [warning, warning, error] if error.startswith("unreviewed")
                             else [error, warning])
            candidate = ReviewContext(self.ann, self.fasta)
            self.assertEqual(self.decisions(), {
                candidate.finding_id(i, row): "" for i, row in enumerate(rows, 2) if row[0] == warning
            })
            self.assertIn(f"{error} (error, cannot approve)", self.audit.read_text())
            incomplete = [row for row in rows if row[0] == warning]
            approvals = {candidate.finding_id(i, row): "Exact ID" for i, row in enumerate(incomplete, 2)}

            def omit_error(*args, error=error, **kwargs):
                for finding in submission_warnings(*args, **kwargs):
                    if finding[0] != error:
                        yield finding

            for decisions in ({}, approvals):
                with self.subTest(warning=warning, approved=bool(decisions)), patch(
                    "msspack.submission_review.submission_warnings", side_effect=omit_error,
                ), self.assertRaisesRegex(MSSPackError, "submission-review.tsv.*line 2"):
                    self.validate(decisions)
                with self.report.open(newline="") as stream:
                    _, *damaged = csv.reader(stream, delimiter="\t")
                self.assertEqual(damaged, incomplete)
                self.assertFalse(self.audit.exists())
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
