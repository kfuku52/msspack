import io
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from msspack.cli import main
from msspack.submission_prepare import PreparationCounts, prepare_submission
from msspack.utils import MSSPackError

_SOURCE = "seq\tsource\t1..1000\torganism\tExample species\n"
_CHAIN = "join(10..70,101..160)"
_RNA = f"\tmRNA\t{_CHAIN}\tlocus_tag\tA\n"
_CDS = f"\tCDS\t{_CHAIN}\tlocus_tag\tA\n"
_INTRON = "\tintron\t71..100\tlocus_tag\tA\n"
_PAIR = _RNA + _CDS


class SubmissionPrepareTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.ann = self.root / "input.ann"
        self.out = self.root / "new.ann"

    def _cli(self, *edits: str, status: int = 0) -> str:
        stdout, stderr = io.StringIO(), io.StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            result = main([
                "prepare-submission", "--ann", str(self.ann), "--output", str(self.out), *edits,
            ])
        self.assertEqual(result, status, stderr.getvalue())
        if status:
            self.assertEqual(stdout.getvalue(), "")
            self.assertTrue(stderr.getvalue().startswith("error: "))
            return stderr.getvalue()
        self.assertEqual(stderr.getvalue(), "")
        return stdout.getvalue()

    def test_review_uses_edited_ann_without_blocking_or_creating_a_sidecar(self) -> None:
        original = _SOURCE + _PAIR + "\tassembly_gap\t200..210\testimated_length\t11\n"
        self.ann.write_text(original)
        prior = self.root / "submission-review.tsv"
        prior.write_text("keep")
        with redirect_stdout(io.StringIO()) as stdout, redirect_stderr(io.StringIO()) as stderr:
            self.assertEqual(main([
                "prepare-submission", "--ann", str(self.ann), "--output", str(self.out),
                "--omit-redundant-mrna",
            ]), 0)
        self.assertIn("invalid_estimated_length=1", stderr.getvalue())
        self.assertNotIn("mrna_cds_exact_match", stderr.getvalue())
        self.assertIn("omitted_mrnas=1", stdout.getvalue())
        self.assertEqual(self.out.read_text(), original.replace(_RNA, ""))
        self.assertEqual(prior.read_text(), "keep")
        self.assertCountEqual(self.root.iterdir(), [self.ann, self.out, prior])

    def test_review_failure_discards_staged_edits(self) -> None:
        self.ann.write_text(_SOURCE + _PAIR)
        with patch("msspack.submission_prepare.review_edits", side_effect=MSSPackError("review failed")):
            with self.assertRaisesRegex(MSSPackError, "review failed"):
                prepare_submission(self.ann, self.out, omit_redundant_mrna=True)
        self.assertEqual(list(self.root.iterdir()), [self.ann])
        self.assertEqual(self.ann.read_text(), _SOURCE + _PAIR)

    def test_only_redundant_blocks_removed_with_all_other_bytes_preserved(self) -> None:
        header = (
            "\nCOMMON\tDATATYPE\t\ttype\tWGS\n"
            "\tsource\t\tisolate\tIsolate 1\n"
            "seq\tTOPOLOGY\t\tcircular\t\n"
            "\tST_COMMENT\t\tGenome Coverage\t30x\n"
            "\tsource\t1..1000\tff_definition\t@@[entry]@@\n"
        )
        note = "\t\t\tnote\ttranscript_id: tx:1\n"
        coding = (
            _CDS.replace("160", ">160") + note
            + "\t\t\tproduct\texample protein\n\t\t\tprotein_id\tABC12345.1\n"
            "\tassembly_gap\t190..200\testimated_length\t11\n"
            "\ttRNA\t250..310\tgene\ttrnH-GUG\n"
            "\t\t\tproduct\ttRNA-His\n"
        )
        other = "second\tsource\t1..500\n" + _INTRON.rstrip("\n")
        original = header + _RNA + note + "\n\tintron\t71..100\n\t\t\tlocus_tag\tA\n" + coding + other
        raw = original.replace("\n", "\r\n").encode()
        self.ann.write_bytes(raw)
        counts = prepare_submission(
            self.ann, self.out, omit_redundant_introns=True, omit_redundant_mrna=True,
        )
        self.assertEqual(counts, PreparationCounts(omitted_introns=1, retained_introns=1, omitted_mrnas=1))
        self.assertEqual(self.ann.read_bytes(), raw)
        expected = (header + "\n" + coding + other).replace("\n", "\r\n").encode()
        self.assertEqual(self.out.read_bytes(), expected)
        again = self.root / "again.ann"
        counts = prepare_submission(
            self.out, again, omit_redundant_introns=True, omit_redundant_mrna=True,
        )
        self.assertEqual(counts, PreparationCounts(retained_introns=1))
        self.assertEqual(again.read_bytes(), expected)

    def test_junctions_of_lone_models_and_extended_mrna(self) -> None:
        reverse = _CDS.replace(_CHAIN, "complement(join(10..70,72..160))")
        extra = _RNA.replace("join(", "join(1..5,") + _CDS
        expected = (
            _SOURCE + _RNA
            + "two\tsource\t1..500\n" + reverse
            + "three\tsource\t1..500\n" + extra
        )
        original = (
            _SOURCE + _INTRON + _RNA
            + "two\tsource\t1..500\n" + reverse + "\tintron\tcomplement(71)\tlocus_tag\tA\n"
            + "three\tsource\t1..500\n" + extra + "\tintron\t6..9\tlocus_tag\tA\n"
        )
        self.ann.write_text(original)
        counts = prepare_submission(self.ann, self.out, omit_redundant_introns=True)
        self.assertEqual(counts, PreparationCounts(omitted_introns=3))
        self.assertEqual(self.out.read_text(), expected)

    def test_preserve_intron_evidence_unmatched_and_gap_replacements(self) -> None:
        original = (
            _SOURCE + _PAIR + _INTRON + "\t\t\tnote\tevidence\n"
            + _INTRON + "\t\t\tpseudo\n"
            + "\tintron\t72..100\tlocus_tag\tA\n"
            "\tintron\tcomplement(71..100)\tlocus_tag\tA\n"
            "\tintron\t71..100\tlocus_tag\tB\n"
            "\tintron\t71..100\n"
            "two\tsource\t1..500\n"
            + _RNA.replace("mRNA", "misc_feature") + "\t\t\tartificial_location\tlow-quality sequence region\n"
            + _INTRON
        )
        self.ann.write_text(original)
        counts = prepare_submission(self.ann, self.out, omit_redundant_introns=True)
        self.assertEqual(counts, PreparationCounts(retained_introns=7))
        self.assertEqual(self.out.read_text(), original)

    def test_omit_mrna_requires_exact_unmarked_chain_and_all_qualifiers(self) -> None:
        note = "\t\t\tnote\ttranscript evidence\n"
        pairs = [
            _PAIR.replace("10..", "<10..", 1),
            _PAIR.replace("160", ">160", 1),
            _PAIR.replace("10..", "9..", 1),
            _PAIR.replace("70,", "71,", 1),
            _PAIR.replace(_CHAIN, f"complement({_CHAIN})", 1),
            _PAIR.replace(_CHAIN, "join(101..160,10..70)"),
            _RNA + note + _CDS,
            _RNA + note * 2 + _CDS + note,
            _RNA + _CDS.replace("\tA\n", "\tB\n"),
            _RNA + _CDS + "\t\t\texception\ttrans-splicing\n",
            _PAIR + _CDS,
            _PAIR + _RNA.replace("mRNA", "misc_feature"),
        ]
        original = "".join(f"s{i}\tsource\t1..1000\n{pair}" for i, pair in enumerate(pairs))
        self.ann.write_text(original)
        self.assertEqual(prepare_submission(self.ann, self.out, omit_redundant_mrna=True), PreparationCounts())
        self.assertEqual(self.out.read_text(), original)

    def test_cli_keeps_mrna_product_even_when_identical_on_cds(self) -> None:
        product = "\t\t\tproduct\texample protein\n"
        original = (_SOURCE + _RNA + product + _CDS + product).encode()
        self.ann.write_bytes(original)
        summary = self._cli("--omit-redundant-mrna")
        self.assertEqual(self.out.read_bytes(), original)
        self.assertIn("omitted_mrnas=0", summary)

    def test_source_limits_and_codon_start_guard_the_whole_candidate(self) -> None:
        first = "first\tsource\t1..1000\n"
        start = "\t\t\tcodon_start\t"
        for i, (length, models) in enumerate((
            (159, _PAIR),
            (160, _RNA.replace("160", "161") + _CDS),
            (160, _PAIR + start + "4\n"),
            (160, _PAIR + start + "0\n"),
            (160, _PAIR + start + "\n"),
            (160, _PAIR + start + "2x\n"),
            (160, _PAIR + start + "1\n" + start + "4\n"),
            (160, _PAIR + start + "2\n" + start + "2\n"),
        )):
            with self.subTest(length=length, models=models):
                invalid = f"seq\tsource\t1..{length}\n" + models + _INTRON
                original = (first + _PAIR + _INTRON + invalid).encode()
                self.ann.write_bytes(original)
                self.out = self.root / f"marked{i}"
                before = set(self.root.iterdir())
                message = self._cli(
                    "--omit-redundant-introns", "--omit-redundant-mrna",
                    "--mark-mrna-partial", "first", "A", "both",
                    "--mark-mrna-partial", "seq", "A", "5", status=1,
                )
                self.assertIn("codon_start" if start in models else "source", message)
                self.assertEqual(set(self.root.iterdir()), before)
                out = self.root / f"omissions{i}"
                counts = prepare_submission(
                    self.ann, out, omit_redundant_introns=True, omit_redundant_mrna=True,
                )
                self.assertEqual(counts, PreparationCounts(
                    omitted_introns=1, retained_introns=1, omitted_mrnas=1,
                ))
                self.assertEqual(out.read_bytes(), (first + _CDS + invalid).encode())
                self.assertEqual(self.ann.read_bytes(), original)

    def test_lone_model_must_fit_source_and_have_valid_codon_start(self) -> None:
        original = (
            "seq\tsource\t1..159\n" + _RNA + _INTRON
            + "two\tsource\t1..159\n" + _CDS.replace(_CHAIN, f"complement({_CHAIN})")
            + _INTRON.replace("71..100", "complement(71..100)")
            + "three\tsource\t1..160\n" + _CDS + "\t\t\tcodon_start\t4\n" + _INTRON
        ).encode()
        self.ann.write_bytes(original)
        summary = self._cli("--omit-redundant-introns")
        self.assertIn("omitted_introns=0\tretained_introns=3", summary)
        self.assertEqual(self.out.read_bytes(), original)

        # The console prints the failed CDS check, but editing remains available.
        edited = self.root / "console.ann"
        with (
            patch("sys.argv", ["msspack", "prepare-submission", "--ann", str(self.ann),
                               "--output", str(edited), "--omit-redundant-introns"]),
            redirect_stderr(io.StringIO()) as err, redirect_stdout(io.StringIO()) as out,
        ):
            self.assertEqual(main(), 0)
        self.assertEqual(out.getvalue(), summary.replace(str(self.out), str(edited)))
        self.assertIn("unreviewed_codon_start=1", err.getvalue())
        self.assertIn("No approval granted", err.getvalue())
        self.assertEqual(edited.read_bytes(), original)

    def test_valid_codon_starts_at_source_boundary_and_unrelated_rows(self) -> None:
        header = (
            "seq\tTOPOLOGY\t\tlinear\n\tsource\t1..160\n"
            "\tassembly_gap\t180..190\testimated_length\tunknown\n"
            "\tCDS\t10..70\tlocus_tag\tB\n\t\t\tcodon_start\t4\n"
        )
        for start in ("1", "2", "3"):
            with self.subTest(start=start):
                cds = _CDS + f"\t\t\tcodon_start\t{start}\n"
                self.ann.write_text(header + _RNA + cds + _INTRON)
                out = self.root / start
                counts = prepare_submission(
                    self.ann, out, omit_redundant_introns=True, omit_redundant_mrna=True,
                )
                self.assertEqual(counts, PreparationCounts(omitted_introns=1, omitted_mrnas=1))
                self.assertEqual(out.read_text(), header + cds)
                marked = self.root / f"marked{start}"
                prepare_submission(self.ann, marked, mark_mrna_partial=[("seq", "A", "3")])
                self.assertEqual(marked.read_text(), header + _RNA.replace("160", ">160") + cds + _INTRON)

    def test_conflicting_evidence_suppresses_omissions_and_prevents_marking(self) -> None:
        original = (
            _SOURCE + _PAIR + "\t\t\tnote\ttranscript_id: tx1\n" + _INTRON
            + "\texon\t10..70\tlocus_tag\tA\n\t\t\ttranscript_id\ttx2\n"
        )
        self.ann.write_text(original)
        self.assertIn("unambiguous", self._cli("--mark-mrna-partial", "seq", "A", "3", status=1))
        self.assertFalse(self.out.exists())
        counts = prepare_submission(
            self.ann, self.out, omit_redundant_introns=True, omit_redundant_mrna=True,
        )
        self.assertEqual(counts, PreparationCounts(retained_introns=1))
        self.assertEqual(self.out.read_text(), original)

    def test_cli_repeatable_biological_ends_take_priority_and_count_only_new_marks(self) -> None:
        reverse = f"complement({_CHAIN})"
        reverse_pair = _PAIR.replace(_CHAIN, reverse)
        other = "other\tsource\t1..500\n"
        original = (
            _SOURCE + _PAIR + _INTRON + _PAIR.replace("\tA\n", "\tB\n")
            + other + reverse_pair + _INTRON
        )
        self.ann.write_text(original)
        summary = self._cli(
            "--omit-redundant-mrna", "--omit-redundant-introns",
            "--mark-mrna-partial", "seq", "A", "both",
            "--mark-mrna-partial", "other", "A", "5",
        )
        for count in ("omitted_introns=1", "retained_introns=1", "omitted_mrnas=1", "marked_mrna_ends=3"):
            self.assertIn(count, summary)
        expected = (
            _SOURCE + _RNA.replace(_CHAIN, "join(<10..70,101..>160)") + _CDS
            + _CDS.replace("\tA\n", "\tB\n") + other
            + reverse_pair.replace("160", ">160", 1) + _INTRON
        )
        self.assertEqual(self.out.read_text(), expected)
        self.assertEqual(self.ann.read_text(), original)
        again = self.root / "again.ann"
        counts = prepare_submission(
            self.out, again, mark_mrna_partial=[
                ("seq", "A", "5"), ("seq", "A", "3"), ("other", "A", "5"),
            ],
        )
        self.assertEqual(counts, PreparationCounts(retained_introns=1))
        self.assertEqual(again.read_text(), expected)

    def test_mark_only_requested_shared_side_preserving_other_markers_and_text(self) -> None:
        models = [
            ("10..>180", "<10..160", "5", "<10..>180"),
            ("5..160", "10..160", "3", "5..>160"),
            ("complement(10..180)", "complement(10..160)", "3", "complement(<10..180)"),
            ("complement(join(<10..70,101..160))", f"complement({_CHAIN})", "5",
             "complement(join(<10..70,101..>160))"),
        ]
        for i, (rna, cds, end, expected) in enumerate(models):
            with self.subTest(rna=rna, end=end):
                prefix = _SOURCE + _CDS.replace(_CHAIN, cds)
                suffix = f"\r\n\t\t\tlocus_tag\tA\r\n\t\t\tnote\t{rna}"
                self.ann.write_bytes(f"{prefix}seq\tmRNA\t{rna}{suffix}".encode())
                out = self.root / f"out{i}"
                counts = prepare_submission(self.ann, out, mark_mrna_partial=[("seq", "A", end)])
                self.assertEqual(counts.marked_mrna_ends, 1)
                self.assertEqual(out.read_bytes(), f"{prefix}seq\tmRNA\t{expected}{suffix}".encode())

    def test_unclear_or_nonmatching_ends_abort_even_if_already_marked(self) -> None:
        for pair, end in (
            (_RNA, "5"), (_CDS + _INTRON, "5"), (_PAIR + _RNA, "5"),
            (_PAIR.replace("10..70", "10"), "5"),
            (_PAIR.replace("101..160", "160..160"), "3"),
            (_PAIR.replace("join", "order"), "both"),
            (_PAIR.replace("10..", "<9..", 1), "5"),
            (_PAIR.replace("160", "180", 1), "both"),
            (_PAIR.replace(_CHAIN, f"complement({_CHAIN})").replace("160", "170", 1), "5"),
            (_PAIR.replace(_CHAIN, f"complement({_CHAIN})", 1), "3"),
        ):
            with self.subTest(pair=pair, end=end):
                self.ann.write_text(_SOURCE + pair)
                with self.assertRaises(MSSPackError):
                    prepare_submission(self.ann, self.out, mark_mrna_partial=[("seq", "A", end)])
                self.assertFalse(self.out.exists())

    def test_invalid_structure_and_ambiguous_rows_never_publish(self) -> None:
        for original in (
            "", "\n", "COMMON\tDATE\t\thold_date\t20280101\n",
            "COMMON" + _PAIR + _SOURCE, "seq" + _PAIR, "seq" + _PAIR + _SOURCE,
            "seq\tTOPOLOGY\t\tlinear\n", "seq\tsource\t\torganism\tExample\n",
            _SOURCE + _PAIR + "\tsource\t1..1000\n",
            _SOURCE + _PAIR + "\t\t20..30\tnote\ttext\n",
            _SOURCE + _PAIR + "\t\t\t\tunlabelled evidence\n",
            _SOURCE + _PAIR + "\tintron\t71..100\t\tunlabelled evidence\n",
            _SOURCE + _PAIR + "\tTOPOLOGY\t71..100\tcircular\n",
            _SOURCE + _PAIR + "seq\t\t\tnote\tambiguous\n",
            _SOURCE + _PAIR + "\tintron\t\tlocus_tag\tA\n",
            _SOURCE + _PAIR + "\t\t\t locus_tag\tB\n",
            _SOURCE + _PAIR + "COMMON\tTOPOLOGY\t\tcircular\n",
        ):
            with self.subTest(original=original):
                self.ann.write_text(original)
                with self.assertRaises(MSSPackError):
                    prepare_submission(self.ann, self.out, omit_redundant_mrna=True)
                self.assertFalse(self.out.exists())

    def test_bom_cannot_disguise_duplicate_or_unnamed_sources(self) -> None:
        group = _SOURCE + _PAIR
        for original in (
            "\ufeff" + group + group,
            "\ufeff" + group + "other\tsource\t1..200\n" + group,
            "\ufeff" + group.removeprefix("seq"),
            group + "\ufeff" + group,
        ):
            with self.subTest(original=original):
                self.ann.write_bytes(original.encode())
                self.assertIn("BOM", self._cli("--omit-redundant-mrna", status=1))
                self.assertIn("BOM", self._cli("--mark-mrna-partial", "seq", "A", "5", status=1))
                self.assertEqual(list(self.root.iterdir()), [self.ann])
                self.assertEqual(self.ann.read_bytes(), original.encode())

    def test_late_entry_and_missing_selection_errors_discard_staged_edits(self) -> None:
        original = _SOURCE + _PAIR + "other\tsource\t1..400\n" + _PAIR
        for suffix in (_SOURCE, "bad\trow\n", "last\tsource\t1..200\n\tsource\t1..200\n"):
            with self.subTest(suffix=suffix):
                self.ann.write_text(original + suffix)
                self._cli("--omit-redundant-mrna", status=1)
                self.assertEqual(list(self.root.iterdir()), [self.ann])
        self.ann.write_text(original)
        self._cli("--mark-mrna-partial", "seq", "A", "5",
                  "--mark-mrna-partial", "other", "B", "3", status=1)
        self.assertEqual(list(self.root.iterdir()), [self.ann])
        self.assertEqual(self.ann.read_text(), original)

    def test_cli_requires_edits_and_recognized_end(self) -> None:
        self.ann.write_text(_SOURCE + _PAIR)
        self.assertIn("edit", self._cli(status=1))
        self.assertIn("END", self._cli("--mark-mrna-partial", "seq", "A", "left", status=1))
        self.assertFalse(self.out.exists())

    def test_refuse_existing_files_aliases_and_dangling_links(self) -> None:
        original = _SOURCE + _PAIR
        self.ann.write_text(original)
        self.out.write_text("prior output\n")
        hard, link, dangling = (self.root / name for name in ("hard", "link", "dangling"))
        hard.hardlink_to(self.ann)
        link.symlink_to(self.ann)
        dangling.symlink_to(self.root / "absent")
        for path in (self.ann, self.out, hard, link, dangling, self.root / "missing/../input.ann"):
            with self.subTest(path=path), self.assertRaises(MSSPackError):
                prepare_submission(self.ann, path, omit_redundant_mrna=True)
        self.assertEqual(self.ann.read_text(), original)
        self.assertEqual(self.out.read_text(), "prior output\n")
        self.assertTrue(self.ann.samefile(hard))
        self.assertTrue(link.is_symlink())
        self.assertTrue(dangling.is_symlink())
        self.assertFalse(dangling.exists())

    def test_exclusive_publish_protects_a_late_writer(self) -> None:
        self.ann.write_text(_SOURCE + _PAIR)

        def race(temporary: Path) -> None:
            self.assertEqual(temporary.read_text(), _SOURCE + _CDS)
            self.out.write_text("other writer\n")
            raise FileExistsError()

        with patch.object(Path, "hardlink_to", side_effect=race):
            self._cli("--omit-redundant-mrna", status=1)
        self.assertEqual(self.out.read_text(), "other writer\n")
        self.assertCountEqual(self.root.iterdir(), [self.ann, self.out])
