import csv
import tempfile
import unittest
from pathlib import Path

from msspack.submission_review import _entries, write_submission_review
from msspack.submission_transcripts import transcript_candidates, transcript_warnings


def _row(feature: str, location: str, reverse: bool, locus: str = "A") -> str:
    if reverse:
        location = f"complement({location})"
    return f"\t{feature}\t{location}\tlocus_tag\t{locus}\n"


class _EvidenceTests(unittest.TestCase):
    def _check(self, features: str, expected: list[str]) -> None:
        ann = "ctg\tsource\t1..300\n" + features
        entry, blocks = next(_entries(ann.splitlines(keepends=True)))
        candidates = list(transcript_candidates(iter(blocks)))
        self.assertEqual([c.locus for c in candidates], ["A"] if expected else [])
        self.assertEqual([row[0] for row in transcript_warnings(entry, blocks)], expected)


class TranscriptNoteTests(_EvidenceTests):
    def test_embedded_labels_in_unrelated_notes_do_not_supply_ids(self) -> None:
        chain = "join(10..70,101..160)"
        rna = _row("mRNA", chain, False) + "\t\t\tnote\ttranscript_id:tx1\n"
        cds = _row("CDS", chain, False) + "\t\t\ttranscript_id\ttx1\n"
        intron = _row("intron", "71..100", False)
        for value in (
            "db_xref:ExampleDB:transcript_id:external42",
            "https://example.org/?transcript_id=external42",
            "Compare transcript_id:external42 with transcript_id:external43",
        ):
            note = f"\t\t\tnote\t{value}\n"
            with self.subTest(value=value, model="pair"):
                self._check(rna + note + cds + intron, ["mrna_cds_exact_match", "redundant_intron"])
            with self.subTest(value=value, model="lone"):
                self._check(rna + intron + note, ["redundant_intron"])

        self._check(rna + cds + intron + "\t\t\tnote\t  Transcript_ID = tx2\n", [])

    def test_multiple_labels_in_one_note_exclude_pairs_and_lone_models(self) -> None:
        chain = "join(10..70,101..160)"
        for reverse in (False, True):
            rna = _row("mRNA", chain, reverse)
            cds = _row("CDS", chain, reverse) + "\t\t\tnote\ttranscript_id:tx1\n"
            intron = _row("intron", "71..100", reverse)
            for value in ("transcript_id:tx1", "tx1 transcript_id:", "tx1 Transcript_ID = tx1"):
                note = f"\t\t\tnote\ttranscript_id:{value}\n"
                with self.subTest(reverse=reverse, value=value, model="pair"):
                    self._check(rna + note + cds + intron, [])
                with self.subTest(reverse=reverse, value=value, model="lone"):
                    self._check(rna + intron + note, [])

    def test_colons_in_ids_and_separate_matching_notes_are_unambiguous(self) -> None:
        note = "\t\t\tnote\ttranscript_id:sample:tx1\n"
        rna = _row("mRNA", "10..160", False) + note + note
        cds = _row("CDS", "10..160", False)
        self._check(rna + cds + "\t\t\ttranscript_id\tsample:tx1\n", ["mrna_cds_exact_match"])
        self._check(rna + cds + "\t\t\ttranscript_id\ttx1\n", [])


class JoinedUtrEvidenceTests(_EvidenceTests):
    def test_lone_mrna_requires_ordered_disjoint_utr_segments(self) -> None:
        for reverse, low, high in ((False, "5'UTR", "3'UTR"), (True, "3'UTR", "5'UTR")):
            model = _row("mRNA", "join(1..30,61..180,201..230,251..280)", reverse)
            model += _row("intron", "31..60", reverse)
            # Only the parts supply transcript IDs.
            for left, right, valid in (
                ("1..30", "201..230", True),
                ("join(1..30,61..180)", "251..280", True),
                ("1..30", "1..30", False),
                ("201..230", "1..30", False),
                ("join(1..30,61..180)", "join(61..180,201..230)", False),
            ):
                first = _row(low, left, reverse) + "\t\t\tnote\ttranscript_id:tx1\n\t\t\tgene_synonym\tx\n"
                second = _row(high, right, reverse) + "\t\t\ttranscript_id\ttx1\n\t\t\tgene_synonym\ty\n"
                with self.subTest(reverse=reverse, left=left, right=right):
                    expected = ["redundant_intron"] if valid else []
                    self._check(first + model + second, expected)
                    self._check(second + model + first, expected)
                    if valid:
                        self._check(first + model + second.replace("tx1", "tx2"), [])

    def test_exact_coding_segments_cannot_also_be_utrs(self) -> None:
        chain = "join(1..30,61..180,201..230)"
        for reverse in (False, True):
            cds = _row("CDS", chain, reverse) + _row("intron", "31..60", reverse)
            for rna in ("", _row("mRNA", chain, reverse)):
                with self.subTest(reverse=reverse, paired=bool(rna)):
                    model = rna + cds
                    self._check(model + _row("5'UTR", "1..30", reverse), [])
                    self._check(model + _row("3'UTR", "join(61..180,201..230)", reverse), [])
                    ignored = (
                        _row("5'UTR", "1..29", reverse)
                        + _row("3'UTR", "201..230", not reverse)
                        + _row("3'UTR", "201..>230", reverse)
                    )
                    expected = ["mrna_cds_exact_match"] if rna else []
                    self._check(model + ignored, [*expected, "redundant_intron"])

    def test_exact_utr_must_name_the_biological_end_of_the_flank(self) -> None:
        ids = "\t\t\tgene\tabc\n\t\t\ttranscript_id\ttx1\n"
        for reverse, low, high in ((False, "5'UTR", "3'UTR"), (True, "3'UTR", "5'UTR")):
            rna = _row("mRNA", "join(1..30,61..180)", reverse) + ids
            intron = _row("intron", "31..60", reverse) + ids
            for cds, span, correct, wrong in (
                ("61..180", "1..30", low, high),
                ("71..180", "join(1..30,61..70)", low, high),
                ("join(1..30,61..179)", "180", high, low),
            ):
                pair = rna + _row("CDS", cds, reverse) + ids + intron
                valid = _row(correct, span, reverse) + ids
                conflict = _row(wrong, span, reverse) + ids
                with self.subTest(reverse=reverse, span=span, label=correct):
                    self._check(pair + valid, ["mrna_cds_shared_end", "redundant_intron"])
                for parts in (conflict, valid + conflict, conflict + valid):
                    with self.subTest(reverse=reverse, span=span, parts=parts):
                        self._check(pair + parts, [])

    def test_joined_and_split_flanks_supply_the_same_evidence(self) -> None:
        for reverse in (False, True):
            for low, rna, cds, intron, first, second in (
                (True, "join(1..30,61..190)", "71..190", "31..60", "1..30", "61..70"),
                (False, "join(1..130,161..190)", "1..129", "131..160", "130", "161..190"),
            ):
                key = "5'UTR" if low != reverse else "3'UTR"
                model = (
                    _row("mRNA", rna, reverse) + "\t\t\tgene\tabc\n\t\t\tnote\ttranscript_id:tx1\n"
                    + _row("CDS", cds, reverse) + _row("intron", intron, reverse)
                )
                for spans in ((f"join({first},{second})",), (first, second)):
                    for qualifier in ("gene\txyz", "transcript_id\ttx2", "note\ttranscript_id:tx2"):
                        with self.subTest(reverse=reverse, spans=spans, qualifier=qualifier):
                            utr = "".join(_row(key, s, reverse) + f"\t\t\t{qualifier}\n" for s in spans)
                            self._check(utr + model, [])
                            matching = utr.replace("xyz", "abc").replace("tx2", "tx1")
                            self._check(model + matching, ["mrna_cds_shared_end", "redundant_intron"])

    def test_join_must_match_consecutive_segments_on_one_flank(self) -> None:
        for reverse in (False, True):
            key = "3'UTR" if reverse else "5'UTR"
            rna = _row("mRNA", "join(1..10,21..30,61..190,211..230)", reverse)
            lone = rna + "\t\t\tgene\tabc\n" + _row("intron", "31..60", reverse)
            pair = lone + _row("CDS", "71..190", reverse)
            conflict = "\t\t\tgene\txyz\n"
            exact = "join(1..10,21..30,61..70)"
            with self.subTest(reverse=reverse):
                self._check(pair + _row(key, exact, reverse) + conflict, [])
                whole = _row(key, "join(1..10,21..30)", reverse) + conflict
                self._check(lone + whole, [])
                self._check(lone + _row(key, exact, reverse) + conflict, ["redundant_intron"])
            for other in (
                _row(key, exact, not reverse),
                _row(key, exact, reverse, "B"),
                _row(key, "join(1..10,21..29,61..70)", reverse),
                _row("5'UTR" if reverse else "3'UTR", "join(1..10,21..29)", reverse),
                _row(key, "join(1..10,61..70)", reverse),
                _row(key, "join(61..70,211..230)", reverse),
                _row(key, "join(1..10,21..30,61..>70)", reverse),
                _row(key, "join(1..10,21..>30,61..70)", reverse),
            ):
                with self.subTest(other=other):
                    self._check(pair + other + conflict, ["redundant_intron"])


class RepeatedLocusTagTests(unittest.TestCase):
    def _check_review(self, ann: str) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            source, review = Path(tmp) / "input.ann", Path(tmp) / "review.tsv"
            source.write_text(ann, encoding="utf-8")
            count = write_submission_review(source, review)
            with review.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                rows = [(r["locus_tag"], r["warning"]) for r in reader]
            self.assertEqual(rows, [("B", "mrna_cds_exact_match")])
            self.assertEqual(count, 1)
            self.assertEqual(source.read_text(encoding="utf-8"), ann)

    def test_ambiguous_matching_parts_exclude_only_the_affected_candidate(self) -> None:
        chain = "join(10..70,101..160)"
        for reverse in (False, True):
            model = (
                _row("mRNA", chain, reverse) + "\t\t\tgene\tabc\n\t\t\ttranscript_id\ttx1\n"
                + _row("intron", "71..100", reverse)
            )
            # The other named locus has the same coordinates on the opposite strand.
            control = _row("mRNA", chain, not reverse, "B") + _row("CDS", chain, not reverse, "B")
            for key, span, first, second, evidence in (
                ("exon", "10..70", "A", "A", "gene\txyz"),
                ("exon", "10..70", "A", "A", "transcript_id\ttx2"),
                ("exon", "10..70", "B", "A", "transcript_id\ttx2"),
                ("intron", "71..100", "A", "B", "note\ttranscript_id:tx2"),
                ("intron", "71..100", "A", "A", "gene\tabc"),
                ("3'UTR" if reverse else "5'UTR", "10..19", "A", "A", "gene\txyz"),
            ):
                cds = "join(20..70,101..160)" if key.endswith("UTR") else chain
                part = _row(key, span, reverse, first)
                part += f"\t\t\tlocus_tag\t{second}\n\t\t\t{evidence}\n"
                ann = "ctg\tsource\t1..300\n" + part + model + _row("CDS", cds, reverse) + control
                with self.subTest(reverse=reverse, part=part, output="candidates"):
                    _, blocks = next(_entries(ann.splitlines(keepends=True)))
                    self.assertEqual([c.locus for c in transcript_candidates(blocks)], ["B"])
                with self.subTest(reverse=reverse, part=part, output="TSV"):
                    self._check_review(ann)
