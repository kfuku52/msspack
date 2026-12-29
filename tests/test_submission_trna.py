import io
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path

from msspack.cli import main
from msspack.submission_prepare import PreparationCounts, prepare_submission
from msspack.utils import MSSPackError

_SOURCE = "cp\tsource\t1..500\torganelle\tplastid\n"
_TRNA = "\ttRNA\t10..80\tgene\ttrnH-GUG\n\t\t\tlocus_tag\tT1\n\t\t\tproduct\ttRNA-His\n"
_ORIGINAL = _SOURCE + _TRNA
_SELECTION = ("cp", "T1", "trnH-GUG")
_FLAG = "--simplify-trna-gene"


class SubmissionTrnaTests(unittest.TestCase):
    def setUp(self) -> None:
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.root = Path(directory.name)
        self.ann = self.root / "input.ann"
        self.out = self.root / "new.ann"

    def _cli(self, *args: str, status: int = 0) -> str:
        stdout, stderr = io.StringIO(), io.StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            code = main([
                "prepare-submission", "--ann", str(self.ann), "--output", str(self.out), *args,
            ])
        self.assertEqual(code, status, stderr.getvalue())
        if status:
            self.assertEqual(stdout.getvalue(), "")
            self.assertTrue(stderr.getvalue().startswith("error: "))
            return stderr.getvalue()
        self.assertEqual(stderr.getvalue(), "")
        return stdout.getvalue()

    def _reject(
        self, original: str, *requests: tuple[str, str, str],
        mark: tuple[str, str, str] | None = None,
    ) -> None:
        # Isolate subtests so an unexpected output cannot trip the overwrite guard later.
        with tempfile.TemporaryDirectory(dir=self.root) as case:
            ann, out = Path(case) / "input.ann", Path(case) / "new.ann"
            ann.write_bytes(original.encode())
            with self.assertRaises(MSSPackError):
                prepare_submission(
                    ann, out, simplify_trna_gene=requests or [_SELECTION],
                    mark_mrna_partial=[mark] if mark else (),
                )
            self.assertEqual(ann.read_bytes(), original.encode())
            self.assertEqual(list(Path(case).iterdir()), [ann])

    def test_cli_repeatable_exact_edits_preserve_every_other_byte(self) -> None:
        header = (
            "\nCOMMON\tDBLINK\t\tproject\tPRJDB00000\n"
            "\t\t\tbiosample\tSAMD00000000\n"
            "cp\tTOPOLOGY\t\tcircular\t\n"
            "\tsource\t1..500\tff_definition\ttrnH-GUG\n"
            "\t\t\torganelle\tplastid:chloroplast\n"
        )
        # The same suffix on two verified names conveys no amino-acid rule.
        met = (
            "\ttRNA\tcomplement(join(100..130,160..200))\tlocus_tag\tT2\n"
            "\n\t\t\tgene\ttrnfM-CAU\n\t\t\tproduct\ttRNA-Met\n"
        )
        untouched = (
            "\ttRNA\t250..320\tgene\ttrnH-GUG\n\t\t\tlocus_tag\tT3\n"
            "\t\t\tproduct\ttRNA-His\n\t\t\tanticodon\t(pos:280..282,aa:His)\n"
            "\tmisc_feature\t350..420\tnote\ttrnH-GUG\n"
            "other\tsource\t1..500\n" + _TRNA
        )
        tail = (
            "mt\tsource\t1..500\torganelle\tmitochondrion\n"
            "\ttRNA\tcomplement(430..500)\tproduct\ttRNA-Ile\n"
            "\t\t\tlocus_tag\tT1\n\t\t\tgene\ttrnI-CAU"
        )
        original = (header + _TRNA + met + untouched).replace("\n", "\r\n") + tail
        self.ann.write_bytes(original.encode())
        summary = self._cli(
            _FLAG, "mt", "T1", "trnI-CAU", _FLAG, *_SELECTION, _FLAG, "cp", "T2", "trnfM-CAU",
        )
        self.assertIn("\tsimplified_trna_genes=3\n", summary)
        expected = (
            header + _TRNA.replace("trnH-GUG", "trnH")
            + met.replace("trnfM-CAU", "trnfM") + untouched
        ).replace("\n", "\r\n") + tail.removesuffix("-CAU")
        self.assertEqual(self.out.read_bytes(), expected.encode())
        self.assertEqual(self.ann.read_bytes(), original.encode())

    def test_single_and_repeated_notes_are_opaque_and_preserved_byte_for_byte(self) -> None:
        before = (
            _SOURCE + _TRNA + "\t\t\tnote\tplastid-derived\n"
            "\ttRNA\t100..170\tnote\t  gene=trnH-GUG (original)  \r\n"
            "\t\t\tlocus_tag\tT2\r\n\t\t\tnote\ttrnH-GUG\r\n"
        )
        after = "\r\n\t\t\tproduct\ttRNA-His\r\n\t\t\tnote\ttrnH-GUG"
        original = before + "\t\t\tgene\ttrnH-GUG" + after
        self.ann.write_bytes(original.encode())
        summary = self._cli(_FLAG, *_SELECTION, _FLAG, "cp", "T2", "trnH-GUG")
        self.assertIn("\tsimplified_trna_genes=2\n", summary)
        expected = before.replace("gene\ttrnH-GUG", "gene\ttrnH") + "\t\t\tgene\ttrnH" + after
        self.assertEqual(self.out.read_bytes(), expected.encode())
        self.assertEqual(self.ann.read_bytes(), original.encode())

    def test_notes_cannot_supply_missing_or_stale_fields_or_allow_other_qualifiers(self) -> None:
        notes = "\t\t\tnote\ttrnH-GUG\n\t\t\tnote\tT1\n\t\t\tnote\ttRNA-His\n"
        for target in (
            _TRNA.replace("trnH-GUG", "trnH"), _TRNA.replace("trnH-GUG", "trnH-GUG "),
            _TRNA.replace("T1", "T2"), _TRNA.replace("tRNA-His", "tRNA-Gly"),
            _TRNA.replace("\tgene\ttrnH-GUG", ""),
            _TRNA + "\t\t\tgene\ttrnH-GUG\n", _TRNA + "\t\t\tlocus_tag\tT2\n",
            _TRNA + "\t\t\tproduct\ttRNA-His\n", _TRNA + "\t\t\texception\tRNA editing\n",
            _TRNA + "\t\t\tgene_synonym\ttrnH\n",
            _TRNA + "\t\t\tanticodon\t(pos:40..42,aa:His)\n", _TRNA + "\t\t\tpseudo\n",
        ):
            with self.subTest(target=target):
                self._reject(_SOURCE + target + notes)

    def test_only_gene_value_changes_even_if_entry_and_locus_match_gene(self) -> None:
        original = (
            "trnH-GTG\tsource\t1..80\torganelle\tplastid\n"
            "trnH-GTG\ttRNA\t1..80\tgene\ttrnH-GTG\n"
            "\t\t\tlocus_tag\ttrnH-GTG\n\t\t\tproduct\ttRNA-His\n"
        )
        self.ann.write_text(original)
        selection = [("trnH-GTG", "trnH-GTG", "trnH-GTG")]
        counts = prepare_submission(self.ann, self.out, simplify_trna_gene=selection)
        self.assertEqual(counts, PreparationCounts(simplified_trna_genes=1))
        self.assertEqual(self.out.read_text(), original.replace("gene\ttrnH-GTG", "gene\ttrnH"))
        again = self.root / "again.ann"
        with self.assertRaises(MSSPackError):
            prepare_submission(self.out, again, simplify_trna_gene=selection)
        self.assertFalse(again.exists())

    def test_transcript_edits_work_with_and_without_selection(self) -> None:
        pair = "\tmRNA\t150..300\tlocus_tag\tA\n\tCDS\t150..300\tlocus_tag\tA\n"
        self.ann.write_text(_ORIGINAL + pair)
        summary = self._cli("--omit-redundant-mrna")
        self.assertNotIn("simplified_trna_genes", summary)
        self.assertEqual(self.out.read_text(), _ORIGINAL + "\tCDS\t150..300\tlocus_tag\tA\n")
        self.out = self.root / "combined.ann"
        summary = self._cli("--mark-mrna-partial", "cp", "A", "5", _FLAG, *_SELECTION)
        self.assertIn("marked_mrna_ends=1\tsimplified_trna_genes=1", summary)
        expected = _ORIGINAL.replace("-GUG", "") + pair.replace("150", "<150", 1)
        self.assertEqual(self.out.read_text(), expected)

    def test_new_mrna_markers_cannot_create_gene_conflicts(self) -> None:
        for strand, low, high in (("{}", "5", "3"), ("complement({})", "3", "5")):
            target = _TRNA.replace("10..80", strand.format("10..80"))
            for location, end in (("81..179", low), ("1..9", high)):
                for name in ("trnH", "trnH-GUG"):
                    with self.subTest(strand=strand, location=location, end=end, name=name):
                        pair = "".join(
                            f"\t{key}\t{strand.format(location)}\tlocus_tag\tA\n\t\t\tgene\t{name}\n"
                            for key in ("mRNA", "CDS")
                        )
                        self._reject(_SOURCE + target + pair, mark=("cp", "A", end))

    def test_reject_missing_stale_duplicate_and_conflicting_requests(self) -> None:
        for selection in (
            ("CP", "T1", "trnH-GUG"), ("cp", "t1", "trnH-GUG"), ("cp", "T1", "trnH-GTG"),
            ("COMMON", "T1", "trnH-GUG"), ("", "T1", "trnH-GUG"), ("cp", "", "trnH-GUG"),
        ):
            with self.subTest(selection=selection):
                self._reject(_ORIGINAL, selection)
        for repeated in (_SELECTION, ("cp", "T1", "trnH-GTG")):
            with self.subTest(repeated=repeated):
                self._reject(_ORIGINAL, _SELECTION, repeated)

    def test_requires_a_single_explicit_local_organelle(self) -> None:
        for source in (
            "cp\tsource\t1..500\n",
            "COMMON\tsource\t\torganelle\tplastid\ncp\tsource\t1..500\n",
            "cp\tTOPOLOGY\t\torganelle\tplastid\n\tsource\t1..500\n",
            _SOURCE + "\tsource\t1..500\torganelle\tplastid\n",
            _SOURCE + "\t\t\torganelle\tplastid\n",
            _SOURCE + "\t\t\torganelle\tmitochondrion\n",
            _SOURCE.replace("1..500", "2..500"),
            *(_SOURCE.replace("plastid", v) for v in ("", "plastid ", "chloroplast", "nuclear")),
        ):
            with self.subTest(source=source):
                self._reject(source + _TRNA)

    def test_reject_unsupported_or_discordant_names_even_when_requested_exactly(self) -> None:
        for gene, product in (
            ("trnH-GUG", "tRNA-Gly"), ("trnH-GUG", "tRNA-Xyz"), ("trnH-GUG", "tRNA-His "),
            ("trnH-GUG", "tRNA-His (GUG)"), ("trnH-GUG", "tRNA His"), ("trnH-GUG", ""),
            ("trnZ-GUG", "tRNA-His"), ("trnH", "tRNA-His"), ("trnfH-GUG", "tRNA-His"),
            ("trnH-GUN", "tRNA-His"), ("trnH-GU", "tRNA-His"), ("trnH-GUGG", "tRNA-His"),
            ("trnH-GUG-2", "tRNA-His"), ("trnH-gug", "tRNA-His"), ("tRNAH-GUG", "tRNA-His"),
        ):
            with self.subTest(gene=gene, product=product):
                ann = _ORIGINAL.replace("trnH-GUG", gene).replace("tRNA-His", product)
                self._reject(ann, ("cp", "T1", gene))

    def test_reject_noncanonical_targets_and_related_features(self) -> None:
        for target in (
            _TRNA.replace("tRNA\t", "CDS\t"),
            _TRNA.replace("\tgene\ttrnH-GUG", ""),
            _TRNA.replace("\t\t\tlocus_tag\tT1\n", ""),
            _TRNA.replace("\t\t\tproduct\ttRNA-His\n", ""),
            _TRNA * 2,
            _TRNA + "\t\t\tlocus_tag\tT1\n", _TRNA + "\t\t\tlocus_tag\tT2\n",
            _TRNA + "\t\t\tgene\ttrnH-GUG\n", _TRNA + "\t\t\tproduct\ttRNA-His\n",
            _TRNA + "\t\t\tproduct\ttRNA-Gly\n", _TRNA + "\t\t\texception\tRNA editing\n",
            _TRNA + "\t\t\tpseudo\n", _TRNA + "\t\t\tanticodon\t(pos:40..42,aa:His)\n",
            "\tgene\t1..100\tlocus_tag\tT1\n\t\t\tgene\ttrnH-GUG\n" + _TRNA,
            _TRNA + "\tgene\t10..80\tgene\ttrnH-GUG\n",
            _TRNA + "\tmisc_feature\t10..80\tgene\ttrnH\n",
            _TRNA + "\tCDS\t100..200\tlocus_tag\tB\n\t\t\tlocus_tag\tT1\n",
            _TRNA + "\ttRNA\t100..200\tlocus_tag\tT1\n",
        ):
            with self.subTest(target=target):
                self._reject(_SOURCE + target)

    def test_joined_trna_cannot_leave_a_covering_gene_with_the_old_label(self) -> None:
        joined = _TRNA.replace("10..80", "join(10..30,50..80)")
        for location in ("10..80", "5..90"):
            with self.subTest(location=location):
                self._reject(_SOURCE + f"\tgene\t{location}\tgene\ttrnH-GUG\n" + joined)
        other = (
            "\tgene\tcomplement(10..80)\tgene\ttrnH-GUG\n"
            "\tgene\t110..180\tgene\ttrnH-GUG\n"
            "\tgene\t<1..9\tgene\ttrnH-GUG\n"
            "\tgene\t81..>120\tgene\ttrnH\n"
            "\tgene\tcomplement(1..>9)\tgene\ttrnH\n"
            "\tmisc_feature\tcomplement(order(10..30,50..80))\tgene\ttrnH-GUG\n"
            "\tmisc_feature\torder(210..230,250..280)\tgene\ttrnH-GUG\n"
            "\tmisc_feature\tjoin(450..500,1..9)\tgene\ttrnH-GUG\n"
            "\texon\t10..30\tnote\ttrnH-GUG\n"
            "\texon\t10..30\tlocus_tag\tT2\n\t\t\tgene\tother\n"
            "\tintron\t31..49\tlocus_tag\tT3\n\t\t\tnote\ttrnH-GUG\n"
            "\tintron\tcomplement(31..49)\tgene\ttrnH-GUG\n"
        )
        self.ann.write_text(_SOURCE + other + joined)
        self._cli(_FLAG, *_SELECTION)
        self.assertEqual(self.out.read_text(), _SOURCE + other + joined.replace("-GUG", ""))

    def test_reject_gene_bearing_parts_and_ordered_features_on_either_strand(self) -> None:
        for strand in ("{}", "complement({})"):
            joined = _TRNA.replace("10..80", strand.format("join(10..30,50..80)"))
            for feature, location in (
                ("exon", "10..30"), ("exon", "50..80"), ("intron", "31..49"),
                ("misc_feature", "order(10..30,50..80)"),
            ):
                for tag in ("", "\t\t\tlocus_tag\tT2\n"):
                    with self.subTest(strand=strand, feature=feature, location=location, tag=tag):
                        related = f"\t{feature}\t{strand.format(location)}\tgene\ttrnH-GUG\n"
                        self._reject(_SOURCE + joined + related + tag)

    def test_reject_ambiguous_untagged_gene_links(self) -> None:
        joined = _TRNA.replace("10..80", "join(10..30,50..80)")
        for location, name in (
            ("order(5..30,50..90)", "other"), ("10..30", "other"),
            ("20..40", "trnH"), ("20..40", "trnH-GUG "), ("20..40", " trnH"),
            ("one-of(9,10)..80", "trnH-GUG"),
        ):
            with self.subTest(location=location, name=name):
                self._reject(_SOURCE + f"\tmisc_feature\t{location}\tgene\t{name}\n" + joined)

    def test_uncertain_untagged_gene_discards_edits_to_earlier_entries(self) -> None:
        earlier = _ORIGINAL.replace("cp\t", "mt\t")
        for strand in ("{}", "complement({})"):
            target = _TRNA.replace("10..80", strand.format("10..80"))
            for location in ("one-of(9,10)..80", "10..one-of(80,81)", "1..>79", "<11..90"):
                with self.subTest(strand=strand, location=location):
                    other = f"\tmisc_feature\t{strand.format(location)}\tgene\tother\n"
                    self._reject(
                        earlier + _SOURCE + target + other, ("mt", "T1", "trnH-GUG"), _SELECTION,
                    )

    def test_linked_synonyms_protect_both_original_and_proposed_names(self) -> None:
        for strand in ("{}", "complement({})"):
            joined = _TRNA.replace("10..80", strand.format("join(10..30,50..80)"))
            for name in ("trnH-GUG", "trnH"):
                exon = f"\texon\t{strand.format('10..30')}\tgene_synonym\t{name}\n"
                tagged = (
                    f"\tintron\t{strand.format('31..49')}\tlocus_tag\tT2\n"
                    f"\t\t\tgene\tother\n\t\t\tgene_synonym\tother\n\t\t\tgene_synonym\t {name} \n"
                )
                for related in (exon, tagged, tagged.replace(f" {name} ", f"alias; {name}")):
                    with self.subTest(strand=strand, name=name, related=related):
                        self._reject(_SOURCE + joined + related)

    def test_reject_unresolved_gene_links_even_with_a_different_tag(self) -> None:
        for strand in ("{}", "complement({})"):
            target = _TRNA.replace("10..80", strand.format("10..80"))
            for location, gene in (
                ("one-of(9,10)..80", "trnH-GUG"), ("10..one-of(80,81)", " trnH "),
                ("1..>9", "trnH-GUG"), ("<81..120", "trnH"),
                ("complement(complement(10..80))", "trnH"),
                ("join(11..30,<50..80)", "other"), ("join(10..>30,50..79)", "other"),
            ):
                with self.subTest(strand=strand, location=location, gene=gene):
                    other = (
                        f"\tmisc_feature\t{strand.format(location)}\tlocus_tag\tT2\n"
                        f"\t\t\tgene\t{gene}\n"
                    )
                    self._reject(_SOURCE + target + other)

    def test_reject_overlapping_proposed_names_in_either_request_order(self) -> None:
        second = ("cp", "T2", "trnH-GTG")
        other = _TRNA.replace("T1", "T2").replace("trnH-GUG", "trnH-GTG")
        for strand in ("{}", "complement({})"):
            for first, last in (("10..80", "11..81"), ("join(10..30,50..80)", "31..49")):
                ann = (
                    _SOURCE + _TRNA.replace("10..80", strand.format(first))
                    + other.replace("10..80", strand.format(last))
                )
                for requests in ((_SELECTION, second), (second, _SELECTION)):
                    with self.subTest(strand=strand, first=first, last=last, requests=requests):
                        self._reject(ann, *requests)

    def test_separate_loci_can_share_a_proposed_name_in_either_order(self) -> None:
        second = ("cp", "T2", "trnH-GTG")
        other = _TRNA.replace("T1", "T2").replace("trnH-GUG", "trnH-GTG")
        for side, strand in (("forward", "{}"), ("reverse", "complement({})")):
            ann = (
                _SOURCE + _TRNA.replace("10..80", strand.format("10..80"))
                + other.replace("10..80", strand.format("81..151"))
            )
            self.ann.write_text(ann)
            for requests in ((_SELECTION, second), (second, _SELECTION)):
                with self.subTest(strand=strand, requests=requests):
                    out = self.root / f"{side}-{requests[0][1]}.ann"
                    counts = prepare_submission(self.ann, out, simplify_trna_gene=requests)
                    self.assertEqual(counts.simplified_trna_genes, 2)
                    self.assertEqual(out.read_text(), ann.replace("-GUG", "").replace("-GTG", ""))

    def test_shortened_names_can_coincide_on_opposite_strands_or_in_separate_entries(self) -> None:
        other = _TRNA.replace("10..80", "complement(11..81)").replace("T1", "T2")
        other = other.replace("trnH-GUG", "trnH-GTG")
        mt = _SOURCE.replace("cp\t", "mt\t").replace("plastid", "mitochondrion")
        original = _ORIGINAL + other + mt + _TRNA
        self.ann.write_text(original)
        summary = self._cli(
            _FLAG, "cp", "T2", "trnH-GTG", _FLAG, *_SELECTION, _FLAG, "mt", "T1", "trnH-GUG",
        )
        self.assertIn("\tsimplified_trna_genes=3\n", summary)
        self.assertEqual(self.out.read_text(), original.replace("-GUG", "").replace("-GTG", ""))

    def test_reject_unsupported_locations_and_source_overruns(self) -> None:
        for location in (
            "", "0..80", "80..10", "10..501", "complement(430..501)", "other:10..80",
            "<10..80", "10..>80", "10^11", "order(10..30,50..80)", "join(50..80,10..30)",
            "join(10..50,40..80)", "complement(join(10..30,480..501))",
        ):
            with self.subTest(location=location):
                self._reject(_ORIGINAL.replace("10..80", location))

    def test_late_failures_discard_all_edits_and_existing_output_is_protected(self) -> None:
        pair = "\tmRNA\t100..200\tlocus_tag\tA\n\tCDS\t100..200\tlocus_tag\tA\n"
        edits = ("--omit-redundant-mrna", _FLAG, *_SELECTION)
        for later in ("", "mt\tsource\t1..500\n" + _TRNA, _ORIGINAL):
            with self.subTest(later=later):
                original = _ORIGINAL + pair + later
                self.ann.write_text(original)
                self._cli(*edits, _FLAG, "mt", "T1", "trnH-GUG", status=1)
                self.assertEqual(list(self.root.iterdir()), [self.ann])
                self.assertEqual(self.ann.read_text(), original)
        self.ann.write_text(_ORIGINAL)
        self.out.write_text("prior\n")
        self.assertIn("overwrite", self._cli(_FLAG, *_SELECTION, status=1))
        self.assertEqual(self.out.read_text(), "prior\n")
