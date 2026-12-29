import csv
import tempfile
import unittest
from pathlib import Path

from msspack.gff import parse_attributes
from msspack.submission_review import _entries, write_submission_review
from msspack.submission_transcripts import transcript_candidates

_CHAIN = "join(10..70,101..160)"
_RNA = f"\tmRNA\t{_CHAIN}\tlocus_tag\tA\n"
_CDS = f"\tCDS\t{_CHAIN}\tlocus_tag\tA\n"
_INTRON = "\tintron\t71..100\tlocus_tag\tA\n"
_WARNINGS = {"mrna_cds_exact_match", "mrna_cds_shared_end", "redundant_intron"}


def _feature(key: str, location: str, reverse: bool, *qualifiers: str) -> str:
    if reverse:
        location = f"complement({location})"
    return f"\t{key}\t{location}\tlocus_tag\tA\n" + "".join(f"\t\t\t{q}\n" for q in qualifiers)


class TranscriptReviewTests(unittest.TestCase):
    def _review(self, features: str, companion: str | None = None) -> list[dict[str, str]]:
        with tempfile.TemporaryDirectory() as directory:
            ann = Path(directory) / "input.ann"
            output = Path(directory) / "review.tsv"
            content = ("ctg\tsource\t1..1000\n" + features).encode()
            ann.write_bytes(content)
            other = None
            if companion is not None:
                other = Path(directory) / "other.ann"
                other.write_bytes(companion.encode())
            count = write_submission_review(ann, output, companion_ann=other)
            self.assertEqual(ann.read_bytes(), content)
            if other is not None and companion is not None:
                self.assertEqual(other.read_bytes(), companion.encode())
            with output.open(encoding="utf-8", newline="") as handle:
                reader = csv.DictReader(handle, delimiter="\t")
                self.assertEqual(reader.fieldnames, ["warning", "entry", "feature", "locus_tag", "location", "detail"])
                rows = list(reader)
            self.assertEqual(count, len(rows))
            self.assertTrue(all(len(row) == 6 and None not in row.values() for row in rows))
            return [row for row in rows if row["warning"] in _WARNINGS]

    def test_same_exons_with_partial_cds_and_independent_rna_annotation(self) -> None:
        for reverse in (False, True):
            with self.subTest(reverse=reverse):
                rna = f"complement({_CHAIN})" if reverse else _CHAIN
                cds = rna.replace("10..70", "<10..70").replace("..160", "..>160")
                (row,) = self._review(
                    f"\tCDS\t{cds}\tlocus_tag\tA\n"
                    "\t\t\tnote\ttranscript_id:tx1\n"
                    f"\tmRNA\t{rna}\tlocus_tag\tA\n"
                    "\t\t\ttranscript_id\ttx1\n"
                    "\t\t\tnote\tIndependent RNA evidence\n"
                )
                self.assertEqual(
                    [row[k] for k in ("warning", "entry", "feature", "locus_tag", "location")],
                    ["mrna_cds_exact_match", "ctg", "mRNA", "A", rna],
                )
                detail = row["detail"]
                self.assertIn(cds, detail)
                self.assertIn("left (low, 3')" if reverse else "left (low, 5')", detail)
                self.assertIn("right (high, 5')" if reverse else "right (high, 3')", detail)
                self.assertIn("<", detail)
                self.assertIn(">", detail)
                self.assertNotIn("already marked", detail)
                self.assertIn("only if transcript evidence confirms that the mRNA end is partial", detail)

    def test_one_shared_end_with_outer_exons_and_clipping_on_both_strands(self) -> None:
        for rna, side, marker in (
            ("join(10..70,101..190,211..260)", "left", "<"),
            ("join(1..3,6..70,101..160)", "right", ">"),
        ):
            for reverse in (False, True):
                with self.subTest(rna=rna, reverse=reverse):
                    transcript = f"complement({rna})" if reverse else rna
                    coding = f"complement({_CHAIN})" if reverse else _CHAIN
                    (row,) = self._review(_RNA.replace(_CHAIN, transcript) + _CDS.replace(_CHAIN, coding))
                    self.assertEqual(row["warning"], "mrna_cds_shared_end")
                    self.assertEqual(row["location"], transcript)
                    end = "5'" if (side == "left") != reverse else "3'"
                    self.assertIn(f"{side} ({'low' if side == 'left' else 'high'}, {end})", row["detail"])
                    self.assertIn(marker, row["detail"])
                    self.assertNotIn("right" if side == "left" else "left", row["detail"])

    def test_simple_ranges_and_already_marked_mrna_ends(self) -> None:
        for rna, cds, code, marked in (
            ("<1..>120", "1..120", "mrna_cds_exact_match", ("<", ">")),
            ("complement(<1..140)", "complement(1..>120)", "mrna_cds_shared_end", ("<",)),
            ("1..>120", "21..120", "mrna_cds_shared_end", (">",)),
        ):
            with self.subTest(rna=rna):
                (row,) = self._review(_RNA.replace(_CHAIN, rna) + _CDS.replace(_CHAIN, cds))
                self.assertEqual(row["warning"], code)
                for marker in marked:
                    self.assertIn(f"already marked {marker}", row["detail"])

    def test_clipping_can_leave_one_base_of_a_terminal_exon(self) -> None:
        (row,) = self._review(
            _RNA.replace(_CHAIN, "join(1..70,101..200)")
            + _CDS.replace(_CHAIN, "join(70,101..>200)")
            + "\t\t\tcodon_start\t2\n"
        )
        self.assertEqual(row["warning"], "mrna_cds_shared_end")
        self.assertIn("right (high, 3')", row["detail"])
        self.assertNotIn("already marked", row["detail"])

    def test_incompatible_chains_cannot_correspond_even_with_identical_bounds_or_a_common_junction(self) -> None:
        for rna in (
            "10..160", "join(10..69,101..160)", "join(10..70,102..160)",
            "join(10..70,101..110,131..160)", "join(11..70,101..160)",
            "join(10..70,101..159)", "complement(join(10..70,101..160))",
        ):
            with self.subTest(rna=rna):
                self.assertEqual(self._review(_RNA.replace(_CHAIN, rna) + _CDS + _INTRON), [])

    def test_both_ends_extended_only_exact_junctions_warn_once_each(self) -> None:
        rna = "join(1..3,6..70,101..190,211..260)"
        rows = self._review(
            _INTRON + "\t\t\tnote\tUnique splice evidence\n" + _CDS + _RNA.replace(_CHAIN, rna)
            + "\tintron\t191..210\tlocus_tag\tA\n"
        )
        self.assertEqual(
            [(row["warning"], row["feature"], row["locus_tag"], row["location"]) for row in rows],
            [("redundant_intron", "intron", "A", "71..100"), ("redundant_intron", "intron", "A", "191..210")],
        )
        self.assertIn("mRNA", rows[0]["detail"])
        self.assertIn("CDS", rows[0]["detail"])
        self.assertIn("unique annotation", rows[0]["detail"])
        self.assertIn("mRNA", rows[1]["detail"])
        self.assertNotIn("CDS", rows[1]["detail"])

    def test_single_base_junction_in_lone_model_on_reverse_strand(self) -> None:
        for model in (_RNA, _CDS):
            with self.subTest(model=model):
                rows = self._review(
                    model.replace(_CHAIN, "complement(join(<1..70,72..>140))")
                    + "\tintron\tcomplement(71)\tlocus_tag\tA\n"
                    + "\tintron\t71\tlocus_tag\tA\n"
                )
                (row,) = rows
                self.assertEqual((row["warning"], row["location"]), ("redundant_intron", "complement(71)"))
                self.assertIn(model.split("\t")[1], row["detail"])

    def test_introns_require_exact_local_evidence(self) -> None:
        for location in (
            "70..100", "71..101", "<71..100", "71..>100", "complement(71..100)",
            "join(71..80,81..100)", "other:71..100", "71^72",
        ):
            with self.subTest(location=location):
                self.assertEqual(self._review(_CDS + _INTRON.replace("71..100", location)), [])
        for extra in ("pseudo\t", "trans_splicing\t", "locus_tag\tB", "transcript_id\ttx2"):
            with self.subTest(extra=extra):
                self.assertEqual(self._review(_RNA + "\t\t\tnote\ttranscript_id:tx1\n" + _INTRON + f"\t\t\t{extra}\n"), [])

    def test_no_matching_across_files_entries_or_loci(self) -> None:
        self.assertEqual(self._review(_RNA, "ctg\tsource\t1..1000\n" + _CDS), [])
        self.assertEqual(self._review(_CDS + "other\tsource\t1..1000\n" + _INTRON), [])
        self.assertEqual(self._review(_CDS + "other\tsource\t1..1000\n" + _RNA + _INTRON.replace("A\n", "B\n")), [])
        self.assertEqual(self._review((_CDS + _RNA + _INTRON).replace("\tlocus_tag\tA", "")), [])
        self.assertEqual(self._review(_CDS + _RNA.replace("A\n", "B\n") + _INTRON.replace("A\n", "C\n")), [])
        rows = self._review(_RNA + _CDS, "ctg\tsource\t1..1000\n" + _INTRON + _CDS)
        self.assertEqual([r["warning"] for r in rows], ["mrna_cds_exact_match", "redundant_intron"])
        self.assertTrue(rows[0]["detail"].startswith("primary: "))
        self.assertTrue(rows[1]["detail"].startswith("companion: "))

    def test_multiple_or_exceptional_candidates_are_never_silently_dropped(self) -> None:
        for extra in (
            _RNA, _CDS, _CDS + "\t\t\tpseudo\t\n", "\tmisc_feature\t10..160\tlocus_tag\tA\n",
            "\tncRNA\t10..160\tlocus_tag\tA\n", "\t\t\tlocus_tag\tB\n",
            "\tgene\t10..160\tlocus_tag\tA\n\t\t\tpseudo\t\n",
        ):
            with self.subTest(extra=extra):
                self.assertEqual(self._review(_RNA + _CDS + extra + _INTRON), [])
        for qualifier in (
            "pseudo", "pseudogene", "trans_splicing", "circular_RNA", "exception",
            "artificial_location", "ribosomal_slippage", "transl_except",
        ):
            for first, second in ((_RNA, _CDS), (_CDS, _RNA)):
                with self.subTest(qualifier=qualifier, first=first):
                    self.assertEqual(self._review(first + f"\t\t\t{qualifier}\t\n" + second + _INTRON), [])

    def test_blank_transcript_ids_are_missing(self) -> None:
        rna = _RNA + "\t\t\tnote\ttranscript_id:tx1\n"
        for blank in ("note\ttranscript_id:", "note\ttranscript_id:  ", "transcript_id\t", "transcript_id\t  "):
            with self.subTest(blank=blank):
                rows = self._review(rna + _CDS + f"\t\t\t{blank}\n" + _INTRON)
                self.assertEqual([r["warning"] for r in rows], ["mrna_cds_exact_match", "redundant_intron"])

    def test_gene_transcript_ids_constrain_candidates_and_warnings(self) -> None:
        for reverse in (False, True):
            pair = (
                _feature("mRNA", _CHAIN, reverse, "note\ttranscript_id:tx1")
                + _feature("CDS", _CHAIN, reverse, "transcript_id\ttx1")
                + _feature("intron", "71..100", reverse)
            )
            for evidence in ("transcript_id\ttx2", "note\ttranscript_id:tx2"):
                with self.subTest(reverse=reverse, evidence=evidence):
                    gene = _feature("gene", "10..160", reverse, evidence)
                    ann = "ctg\tsource\t1..1000\n" + gene + pair
                    _, blocks = next(_entries(ann.splitlines(keepends=True)))
                    self.assertEqual(list(transcript_candidates(blocks)), [])
                    self.assertEqual(self._review(pair + gene), [])
                    rows = self._review(gene.replace("tx2", "tx1") + pair)
                    self.assertEqual([r["warning"] for r in rows], ["mrna_cds_exact_match", "redundant_intron"])

    def test_conflicting_transcript_evidence(self) -> None:
        repeated = "\t\t\tnote\ttranscript_id:tx1; transcript_id:tx2\n"
        self.assertEqual(self._review(_RNA + repeated + _CDS + _INTRON), [])
        self.assertEqual(self._review(_CDS + _INTRON + repeated), [])
        for first, second in (
            ("note\ttranscript_id:tx1", "note\ttranscript_id:tx2"),
            ("transcript_id\ttx1", "transcript_id\ttx2"),
            ("transcript_id\ttx1", "note\ttranscript_id: tx2"),
            ("note\ttranscript_id:tx1\n\t\t\tnote\ttranscript_id:tx2", "transcript_id\ttx1"),
        ):
            with self.subTest(first=first, second=second):
                features = _RNA + f"\t\t\t{first}\n" + _CDS + f"\t\t\t{second}\n"
                self.assertEqual(self._review(features + _INTRON), [])

    def test_notes_preserve_decoded_delimiters_in_transcript_ids(self) -> None:
        for escape in ("%2C", "%3B", "%20"):
            with self.subTest(escape=escape):
                # Each decoded ID occupies the rest of its own note in the final ANN.
                first = parse_attributes(f"ID=tx{escape}one")["ID"]
                second = parse_attributes(f"ID=tx{escape}two")["ID"]
                rna = _RNA + f"\t\t\tnote\ttranscript_id:{first}\n"
                other = f"\t\t\tnote\ttranscript_id:{second}\n"
                self.assertEqual(self._review(rna + _CDS + other + _INTRON), [])
                self.assertEqual(self._review(rna + _INTRON + other), [])
                rows = self._review(rna + _CDS + f"\t\t\ttranscript_id\t{first}\n" + _INTRON)
                self.assertEqual([row["warning"] for row in rows], ["mrna_cds_exact_match", "redundant_intron"])

    def test_matching_introns_must_agree_on_one_transcript_before_any_warning(self) -> None:
        chain = "join(1..50,61..110,121..170)"
        first = "\tintron\t51..60\tlocus_tag\tA\n\t\t\tnote\ttranscript_id:tx1\n"
        second = "\tintron\t111..120\tlocus_tag\tA\n\t\t\ttranscript_id\ttx2\n"
        for model in (_CDS, _RNA, _RNA + _CDS):
            with self.subTest(model=model):
                features = model.replace(_CHAIN, chain)
                self.assertEqual(self._review(first + features + second), [])
                self.assertEqual(self._review(second + features + first), [])

    def test_only_exact_same_strand_introns_supply_transcript_evidence(self) -> None:
        model = _CDS.replace(_CHAIN, "join(1..50,61..110,121..170)")
        rows = self._review(
            model
            + "\tintron\t51..60\tlocus_tag\tA\n\t\t\tnote\ttranscript_id:tx1\n"
            + "\tintron\tcomplement(51..60)\tlocus_tag\tA\n\t\t\ttranscript_id\ttx2\n"
            + "\tintron\t111..119\tlocus_tag\tA\n\t\t\ttranscript_id\ttx3\n"
            + "\tintron\t111..120\tlocus_tag\tA\n\t\t\ttranscript_id\ttx1\n"
        )
        self.assertEqual([row["location"] for row in rows], ["51..60", "111..120"])

    def test_exceptional_introns_and_exact_exons_can_contradict_the_model(self) -> None:
        chain = "join(1..50,61..110,121..170)"
        for reverse in (False, True):
            first = _feature("intron", "51..60", reverse, "note\ttranscript_id:tx1")
            pair = _feature("mRNA", chain, reverse, "transcript_id\ttx1") + _feature(
                "CDS", chain, reverse, "note\ttranscript_id:tx1"
            )
            for key, span, near, flags in (
                ("intron", "111..120", "111..119", ("trans_splicing\t",)),
                ("exon", "61..110", "61..109", ()),
                ("exon", "61..110", "61..109", ("exception\tRNA editing",)),
            ):
                with self.subTest(reverse=reverse, key=key, flags=flags):
                    second = _feature(key, span, reverse, "transcript_id\ttx2", *flags)
                    self.assertEqual(self._review(pair + first + second), [])
                    for key_only in ("CDS", "mRNA"):
                        # Only the matching parts identify the conflicting transcripts.
                        self.assertEqual(self._review(second + _feature(key_only, chain, reverse) + first), [])
                    for control in (
                        second.replace("tx2", "tx1"),
                        _feature(key, span, not reverse, "transcript_id\ttx2", *flags),
                        second.replace("..", "..>"),
                        second.replace(span, near),
                        second.replace("locus_tag\tA", "locus_tag\tB"),
                    ):
                        rows = self._review(control + pair + first)
                        self.assertEqual([r["warning"] for r in rows], ["mrna_cds_exact_match", "redundant_intron"])

    def test_explicit_gene_conflicts_suppress_only_the_affected_locus(self) -> None:
        name = "\t\t\tgene\tabc\n"
        other = "\t\t\tgene\txyz\n"
        exon = "\texon\t10..70\tlocus_tag\tA\n"
        gene = "\tgene\t10..160\tlocus_tag\tA\n"
        for features in (
            _RNA + name + _CDS + other + _INTRON,
            _RNA + name + other + _CDS + _INTRON,
            gene + other + _RNA + _CDS + name + _INTRON,
            _RNA + _CDS + name + _INTRON + other,
            _RNA + name + _CDS + _INTRON + exon + other,
            _CDS + _INTRON + name + exon + other,
        ):
            with self.subTest(features=features):
                self.assertEqual(self._review(features), [])
        rows = self._review(
            gene + name + _RNA + name + _CDS + _INTRON + name
            + exon.replace("10..70", "complement(10..70)") + other
            + _INTRON.replace("71..100", "71..99") + other
            + gene.replace("A\n", "B\n") + other
        )
        self.assertEqual([r["warning"] for r in rows], ["mrna_cds_exact_match", "redundant_intron"])

    def test_retained_utr_evidence_qualifies_the_candidate_before_warnings(self) -> None:
        for reverse in (False, True):
            rna = _feature("mRNA", "join(1..30,61..180)", reverse, "gene\tabc", "note\ttranscript_id:tx1")
            intron = _feature("intron", "31..60", reverse)
            for cds, span, low in (
                ("61..180", "1..30", True),                 # whole exon
                ("join(10..30,61..180)", "1..9", True),     # part of an exon
                ("join(1..30,61..179)", "180", False),      # one base
            ):
                key = "5'UTR" if low != reverse else "3'UTR"
                pair = rna + intron + _feature("CDS", cds, reverse)
                for conflict in ("gene\txyz", "note\ttranscript_id:tx2", "transcript_id\ttx2"):
                    with self.subTest(reverse=reverse, span=span, conflict=conflict):
                        utr = _feature(key, span, reverse, conflict)
                        self.assertEqual(self._review(pair + utr), [])
                        ann = "ctg\tsource\t1..1000\n" + utr + pair
                        _, blocks = next(_entries(ann.splitlines(keepends=True)))
                        self.assertEqual(list(transcript_candidates(blocks)), [])
                        if span == "1..30":
                            self.assertEqual(self._review(utr + rna + intron), [])
                with self.subTest(reverse=reverse, span=span):
                    matching = _feature(key, span, reverse, "gene\tabc", "transcript_id\ttx1")
                    unrelated = (
                        _feature(key, span, not reverse, "gene\txyz")
                        + _feature(key, span, reverse, "gene\txyz").replace("locus_tag\tA", "locus_tag\tB")
                        + _feature(key, "1..8", reverse, "gene\txyz")
                        + _feature(key, "<1..30", reverse, "gene\txyz")
                    )
                    rows = self._review(matching + pair + unrelated)
                    self.assertEqual([r["warning"] for r in rows], ["mrna_cds_shared_end", "redundant_intron"])

    def test_candidate_blocks_and_chains_are_available_without_an_end_warning(self) -> None:
        rna = _RNA.replace(_CHAIN, "join(<1..70,101..190)")
        cds = _CDS.replace("..160", "..>160")
        pair = rna + cds
        self.assertEqual(self._review(pair), [])
        lone = (_CDS + _INTRON).replace("A\n", "B\n")
        rejected = (_RNA + _CDS + _INTRON + "\t\t\tgene\tx\n" + _feature(
            "exon", "10..70", False, "gene\ty"
        )).replace("A\n", "C\n")
        ann = "ctg\tsource\t1..1000\n" + pair + lone + rejected
        _, blocks = next(_entries(ann.splitlines(keepends=True)))
        both, single = transcript_candidates(iter(blocks))
        self.assertEqual((both.locus, single.locus), ("A", "B"))
        self.assertIs(both.models["mRNA"], blocks[1])
        self.assertIs(both.models["CDS"], blocks[2])
        self.assertEqual(both.chains["mRNA"].exons, ((1, 70), (101, 190)))
        self.assertTrue(both.chains["mRNA"].marked_left)
        self.assertTrue(both.chains["CDS"].marked_right)
        self.assertEqual(both.introns, [])
        self.assertIs(single.models["CDS"], blocks[3])
        ((intron, features),) = single.introns
        self.assertIs(intron, blocks[4])
        self.assertEqual(features, ["CDS"])
        self.assertEqual("".join(line for block in blocks for line in block.lines), ann)

    def test_malformed_location_does_not_block_another_locus(self) -> None:
        for first, second in ((_RNA, _CDS), (_CDS, _RNA)):
            with self.subTest(first=first):
                invalid = first.replace(_CHAIN, "10..70,101..160") + second + _INTRON
                valid = ("\tgene\t10..160\tlocus_tag\tA\n" + _RNA + _CDS + _INTRON).replace("A\n", "B\n")
                rows = self._review(invalid + valid)
                self.assertEqual(
                    [(r["locus_tag"], r["warning"]) for r in rows],
                    [("B", "mrna_cds_exact_match"), ("B", "redundant_intron")],
                )

    def test_unsupported_or_fuzzy_internal_locations_do_not_supply_junctions(self) -> None:
        for location in (
            "other:10..160", "order(10..70,101..160)", "join(101..160,10..70)",
            "join(10..70,complement(101..160))", "join(complement(101..160),complement(10..70))",
            "join(10..70,60..100,101..160)", "join(10..30,31..70,101..160)",
            "join(10..>70,101..160)", "join(10..70,<101..160)",
            "join(10..70,101..>130,151..160)", "complement(join(10..70,<101..160))",
        ):
            with self.subTest(location=location):
                pair = (_RNA + _CDS).replace(_CHAIN, location)
                self.assertEqual(self._review(pair + _INTRON), [])
                self.assertEqual(self._review(_RNA + _CDS.replace(_CHAIN, location) + _INTRON), [])
