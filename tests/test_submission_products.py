import unittest

from msspack.product_names import cds_product_review_reasons
from msspack.submission_products import fix_cds_product

DOMAIN = "domain-containing protein"
REPEATED = f"{DOMAIN} {DOMAIN}"
AT_LIKE = "At1g12345-like"


class SubmissionProductTests(unittest.TestCase):
    def assert_repair(self, original: str, expected: str) -> None:
        self.assertTrue(cds_product_review_reasons(original))
        repaired = fix_cds_product(original)
        self.assertEqual(repaired, expected)
        self.assertEqual(fix_cds_product(repaired), repaired)
        self.assertEqual(cds_product_review_reasons(expected), ())

    def assert_preserved_for_review(self, *products: str) -> None:
        for original in products:
            with self.subTest(product=original):
                warnings = cds_product_review_reasons(original)
                self.assertTrue(warnings)
                repaired = fix_cds_product(original)
                self.assertEqual(repaired, original)
                self.assertEqual(fix_cds_product(repaired), repaired)
                self.assertEqual(cds_product_review_reasons(repaired), warnings)

    def test_remove_recognized_identifiers_without_losing_the_name(self) -> None:
        for original, expected in (
            ("At1g12345-like kinase", "kinase"),
            ("aTMg12345, ABC transporter", "ABC transporter"),
            ("Os01g1234567-like, zinc finger protein", "zinc finger protein"),
            ("putative kinase (LOC_OS01G1234567)", "putative kinase"),
            ("F-box protein At1G12345-like, isoform 2", "F-box protein, isoform 2"),
            ("ABC transporter SELMODRAFT_123456", "ABC transporter"),
            ("DNA-binding protein RCOM_1234567", "DNA-binding protein"),
            ("ubiquitin ligase At1g12345 (isoform X1, partial)", "ubiquitin ligase (isoform X1, partial)"),
            ("ATPase - SELMODRAFT_123456", "ATPase"),
            ("membrane protein, RCOM_1234567-like", "membrane protein"),
            (f"at1g12345/AtABC1, LRR {DOMAIN}", f"AtABC1, LRR {DOMAIN}"),
            (f"at1g12345/AtMIF1, LRR {DOMAIN}", f"AtMIF1, LRR {DOMAIN}"),
            ("AtCg12345/Os01g1234567, ABC family protein", "ABC family protein"),
            ("zinc finger protein At1g12345-like protein", "zinc finger protein"),
            ("zinc finger protein At1g12345 protein, chloroplastic", "zinc finger protein, chloroplastic"),
            ("zinc finger protein, At1g12345-like protein, chloroplastic", "zinc finger protein, chloroplastic"),
            ("zinc finger protein, At1g12345-like protein (isoform 2)", "zinc finger protein (isoform 2)"),
            ("ABC transporter At1g12345, chloroplastic isoform X1", "ABC transporter, chloroplastic isoform X1"),
            ("ATPase, At1g12345-like,", "ATPase"),
        ):
            with self.subTest(original=original):
                self.assert_repair(original, expected)

    def test_incomplete_or_competing_descriptions_keep_their_exact_diagnostics(self) -> None:
        awkward = "-like domain-containing protein"
        repeated = "repeated domain-containing protein"
        locus = "locus identifier"
        for original, reasons in (
            ("At1g12345-like protein isoform Nad5", (locus, "organellar symbol without an organelle qualifier")),
            ("At1g12345-like isoform (AtABC1) protein", (locus,)),
            ("At1g12345-like (isoform Qrx9, partial) (RCOM_1234567)", (locus,)),
            ("similar to protein kinase-like At1g12345", (locus,)),
            ("kinase-like At1g12345, mitochondrial", (locus,)),
            ("similar to ATP synthase beta subunit-like At1g12345", (locus,)),
            ("NADH dehydrogenase 4L subunit-like (RCOM_1234567), partial", (locus,)),
            (f"putative {REPEATED}, probable", (repeated,)),
            (f"targets {REPEATED}", (repeated,)),
            (f"putative acts-on ZpX-like {DOMAIN}", (awkward,)),
            (f"putative associated-with ZpX-like {DOMAIN}", (awkward,)),
            (f"putative subject-case ZpX-like {DOMAIN}", (awkward,)),
            (f"putative acts-type ZpX-like {DOMAIN}", (awkward,)),
            (f"putative intracellular-rich ZpX-like {DOMAIN}", (awkward,)),
            (f"binds-derived protein PEG10, N-terminal capsid-like {DOMAIN}", (awkward,)),
            (f"targets nodulin-like {DOMAIN}", (awkward,)),
            (f"nodulin-like {DOMAIN} (RCOM_1234567)", (locus, awkward)),
            (f"cyclin-like {DOMAIN}, putative, probable", (awkward,)),
            (f"intracellular ABC-like {DOMAIN}, extracellular", (awkward,)),
            (f"isoform (X1/X2) ABC-like {DOMAIN}", (awkward,)),
            (f"member (1/2) PF12345 {REPEATED}", (repeated,)),
            (f"(isoform X1)-like {DOMAIN}", (awkward,)),
            (f"isoform (X1)-like {DOMAIN}", (awkward,)),
            (f"putative member-A ZpX-like {DOMAIN} 4A", (awkward,)),
            (f"putative intracellular-extracellular ZpX-like {DOMAIN}", (awkward,)),
            ("isoform At1g12345 (X1) protein", (locus,)),
            (f"targets kinase-like {DOMAIN}", (awkward,)),
            (f"binds kinase-like {DOMAIN} At1g12345", (locus, awkward)),
            ("VexQ family member 9 (RCOM_1234567)", (locus,)),
            (f"VexQ family member 9-like {DOMAIN}", (awkward,)),
        ):
            with self.subTest(product=original):
                self.assertEqual(cds_product_review_reasons(original), reasons)
                self.assert_preserved_for_review(original)

    def test_generic_order_does_not_authorize_discarding_a_designation(self) -> None:
        for original in (
            "At1g12345-like isoform (X1) protein", "At1g12345-like protein isoform X1",
            "At1g12345-like protein superfamily", "At1g12345-like superfamily protein",
            "conserved putative At1g12345-like protein", "putative conserved At1g12345-like protein",
            "conserved partial At1g12345-like protein", "partial conserved At1g12345-like protein",
        ):
            with self.subTest(original=original):
                self.assert_repair(original, "hypothetical protein")
            self.assert_preserved_for_review(original + " Zqx9", original + " isoform Zqx9")

    def test_single_labels_and_complete_domain_names_survive_wording_edits(self) -> None:
        for original, expected in (
            ("similar to protein kinase-like protein At1g12345", "similar to protein kinase-like protein"),
            ("ATP synthase beta subunit-like protein At1g12345", "ATP synthase beta subunit-like protein"),
            (f"ABC-like {DOMAIN} isoform (X1)", "ABC-like domain protein isoform (X1)"),
            (f"leucine-rich repeat {REPEATED} (RCOM_1234567)",
             f"leucine-rich repeat {DOMAIN}"),
            (f"BTB/POZ-like {DOMAIN} (SELMODRAFT_123456)", "BTB/POZ-like domain protein"),
            (f"  putative  ABC-like {DOMAIN} (RCOM_1234567),  isoform (X1)  ",
             "  putative  ABC-like domain protein,  isoform (X1)  "),
        ):
            with self.subTest(product=original):
                self.assert_repair(original, expected)

    def test_ambiguous_qualifiers_across_loci_stay_visible(self) -> None:
        self.assert_preserved_for_review(
            "isoformX1 ABC transporter (RCOM_1234567), isoform X2",
            f"putative {AT_LIKE} isoform2 protein, isoform X2",
            "uncharacterized mitochondrial protein (RCOM_1234567), chloroplastic",
            "putative At1g12345, putative kinase",
            "ABC transporter, putative (RCOM_1234567), putative",
            "ABC transporter, partial (RCOM_1234567), partial",
            f"putative {AT_LIKE} family protein, probable",
            f"putative zinc finger protein {AT_LIKE} protein, putative",
            f"protein (isoform X1) {AT_LIKE} {DOMAIN}",
            f"protein, putative {AT_LIKE} family protein",
            f"protein (partial) {AT_LIKE} protein",
            f"hypothetical protein {AT_LIKE} {DOMAIN}",
            f"{DOMAIN} {AT_LIKE} family protein",
            "ABC transporter isoform X1 (RCOM_1234567), isoform X2",
            "ABC transporter (isoform2, partial) At1g12345 (isoform X1)",
            "ABC transporter (chloroplastic) At1g12345 mitochondrial",
            "zinc finger protein isoform 1 Os01g1234567 protein, isoform 2",
            f"N-terminal {DOMAIN} At1g12345 family protein",
            f"conserved protein {AT_LIKE} {DOMAIN}",
            f"protein 3 {AT_LIKE} protein",
            f"zinc finger protein (isoform 1) {AT_LIKE} family protein",
        )

    def test_conflicts_block_wording_repairs_even_without_a_locus(self) -> None:
        for phrase in (f"ABC-like {DOMAIN}",
                       f"PF12345 {REPEATED}"):
            for locus in ("", " (SELMODRAFT_123456)"):
                for marker, label in (
                    ("isoform_X1", "isoform X2"), ("isoform-A1", "isoform X2"), ("isoform_III", "isoform X2"),
                    ("chloroplast_targeted", "mitochondrial"), ("mitochondrion-targeted", "chloroplastic"),
                    ("plastid_targeted", "nuclear"), ("endoplasmic_reticulum", "mitochondrial"),
                    ("nucleolar-targeted", "mitochondrial"),
                    ("nucleolar", "mitochondrial"), ("plastidic", "mitochondrial"),
                    ("full-length", "partial"), ("member 2", "(member 3)"),
                    ("putative_candidate", "partial"),
                ):
                    product = f"{marker} {phrase}{locus}, {label}"
                    with self.subTest(product=product):
                        self.assert_preserved_for_review(product)
                for prefix in ("nucleolar/mitochondrial", "isoform X1 or X2", "isoform X1/X2",
                               "isoform X1, X2", "member 1 or 2"):
                    self.assert_preserved_for_review(f"{prefix} {phrase}{locus}")
        self.assert_preserved_for_review(
            f"ABC-like {DOMAIN} (isoform X1), isoform X2",
            f"isoformX1 ABC-like {DOMAIN}, isoform X2",
            f"ABC-like {DOMAIN}, chloroplastic (mitochondrial)",
            f"putative ABC-like {DOMAIN}, probable",
            f"ABC-like {DOMAIN}, partial (fragment)",
            f"protein kinase-like {DOMAIN}, putative (RCOM_1234567), putative",
        )

    def test_competing_labels_block_every_kind_of_repair(self) -> None:
        for label in ("isoform-X1", "isoform_X1", "isoform_III"):
            self.assert_preserved_for_review(f"{label} {DOMAIN} (RCOM_1234567)")
            self.assert_repair(f"ABC-like {DOMAIN} {label}", f"ABC-like domain protein {label}")
            self.assert_repair(f"ABC {REPEATED} {label} At1g12345",
                               f"ABC {DOMAIN} {label}")
        self.assert_preserved_for_review(
            f"ABC-like {DOMAIN} isoformA1 (RCOM_1234567), isoform 2",
            f"ABC-like {DOMAIN} isoformA1, isoform 2",
            f"RNase H-like {DOMAIN} isoform AB1, isoformA2",
            f"isoform-A1 RNase H-like {DOMAIN} isoform 2",
            f"{AT_LIKE} isoformA1 protein, isoform 2",
            f"unknown protein {AT_LIKE} protein isoform2 (isoformA1)",
            f"{AT_LIKE} family protein, partial (fragment)",
            f"protein {AT_LIKE} {DOMAIN}, partial (fragment)",
            "family protein At1g12345 family protein, fragment (RCOM_1234567), partial",
            f"{AT_LIKE} (chloroplastic/mitochondrial)",
            "ABC transporter 1 (RCOM_1234567), chloroplastic/mitochondrial",
            f"RcsF-like {DOMAIN} (mitochondrial/chloroplastic)",
        )
        self.assert_repair(f"protein {AT_LIKE} family protein, partial", "hypothetical protein")
        self.assert_repair(f"{AT_LIKE} family protein (isoformA1, partial)", "hypothetical protein")
        self.assert_repair("ABC transporter isoformA1 (RCOM_1234567), partial",
                           "ABC transporter isoformA1, partial")

    def test_generic_echoes_require_matching_descriptions(self) -> None:
        for original in (
            f"uncharacterized protein {AT_LIKE} protein",
            f"uncharacterised conserved protein {AT_LIKE} protein",
            f"protein {AT_LIKE} conserved hypothetical protein",
            f"N-terminal {DOMAIN} {AT_LIKE} (N-terminal) {DOMAIN}",
            f"conserved family protein {AT_LIKE} family protein",
            f"unknown protein {AT_LIKE} protein",
            "putative unnamed protein Os01g1234567 protein",
            "family protein At1g12345 family protein",
            "Family protein (aTMg12345) FAMILY PROTEIN, partial",
        ):
            with self.subTest(original=original):
                self.assert_repair(original, "hypothetical protein")
        self.assert_preserved_for_review(
            f"unknown protein {AT_LIKE} family protein",
            f"uncharacterized protein At1g12345 {DOMAIN}",
            f"N-terminal {AT_LIKE} C-terminal {DOMAIN}",
            f"unknown protein {AT_LIKE} hypothetical protein",
            "conserved family protein At1g12345 unknown family protein",
            f"protein product {AT_LIKE} protein",
            f"{AT_LIKE} unknown hypothetical protein",
            f"protein {AT_LIKE} (Os01g1234567) family protein, partial (fragment)",
            f"{AT_LIKE} N-terminal {DOMAIN} (C-terminal)",
            f"family protein At1g12345 {DOMAIN}",
            "family protein At1g12345 protein",
            f"conserved hypothetical protein {AT_LIKE} family protein",
            f"(N-terminal) {DOMAIN} {AT_LIKE} C-terminal {DOMAIN}",
        )

    def test_nonspecific_remainders_use_the_fallback(self) -> None:
        for numeral in ("I", "II", "III", "IV", "XIV"):
            with self.subTest(isoform=numeral):
                self.assert_repair(f"{AT_LIKE} N-terminal {DOMAIN} (isoform {numeral})",
                                   "hypothetical protein")
                self.assert_repair(f"ABC-like {DOMAIN} isoform {numeral}",
                                   f"ABC-like domain protein isoform {numeral}")
        for ending in (
            "protein family", "protein domain", "family", "conserved hypothetical protein",
            "(N-terminal)", f"{DOMAIN} (N-terminal)", f"(N-terminal) {DOMAIN}",
            f"(C-terminal) {DOMAIN}, partial", f"N-terminal {DOMAIN}",
            "isoform2 protein", "isoform2", "isoform2 (partial), putative",
            f"N-terminal {DOMAIN}, chloroplastic isoform X1",
            "family protein (chloroplastic) isoform X1",
            "family protein (isoform X1, partial)",
            "family protein (isoform X1, partial), putative",
        ):
            with self.subTest(ending=ending):
                self.assert_repair(f"{AT_LIKE} {ending}", "hypothetical protein")
        for original in (
            f"putative partial {AT_LIKE} {DOMAIN}", f"partial putative {AT_LIKE} {DOMAIN}",
            "At1g12345 (N-terminal fragment)", "uncharacterized At1g12345",
            "hypothetical AtMg12345-like", "conserved hypothetical At1g12345",
            "C-terminal Os01g1234567", "fragment AtMg12345 family protein",
            f"partial {AT_LIKE} N-terminal {DOMAIN}", f"uncharacterized {AT_LIKE} protein",
            f"conserved hypothetical {AT_LIKE} protein", "conserved AtMg12345-like hypothetical protein",
            "putative uncharacterised (At1g12345) family protein",
            f"Os01g1234567 {DOMAIN} C-terminal, partial", f"N-terminal {AT_LIKE} {DOMAIN}",
            "uncharacterized conserved protein (RCOM_1234567)", "uncharacterised protein (SELMODRAFT_123456)",
            f"putative {AT_LIKE} (N-terminal) {DOMAIN}", f"putative {AT_LIKE} isoform2 protein",
            f"hypothetical protein {AT_LIKE} protein", "AT1G12345", "AtMg12345-like",
            "protein Os01g1234567-like", "uncharacterized protein SELMODRAFT_123456", "RCOM_1234567",
            "at1g12345 family protein", f"At1g12345 {DOMAIN}", f"putative {AT_LIKE} protein",
            f"protein {AT_LIKE}, chloroplastic", f"{AT_LIKE}, C-terminal {DOMAIN}",
            "At1g12345 (fragment)", "candidate protein At1g12345 isoform X1", "Os01g1234567 (isoform 2)",
            "AtMg12345 family protein (isoform X1), mitochondrial", "Os01g1234567 (chloroplastic)",
            "At1g12345 (isoform 2, partial)", f"Os01g1234567 {DOMAIN}, putative (chloroplastic, fragment)",
            "At1g12345 (ISOFORM2)", "Os01g1234567-like family protein isoformX1",
            f"protein {AT_LIKE} protein", f"{DOMAIN} {AT_LIKE} {DOMAIN}",
        ):
            with self.subTest(original=original):
                self.assert_repair(original, "hypothetical protein")

    def test_only_generic_terms_around_identifiers(self) -> None:
        for original in (
            "At1g12345",
            "At1g12345/At1g12346",
            "At1g12345-like isoform2",
            "protein At1g12345-like domain-containing protein",
            "protein At1g12345 family protein",
            "protein At1g12345-like N-terminal domain-containing protein",
            "putative protein Os01g1234567-like family protein (isoform X1, partial)",
            "protein At1g12345/At1g12346 family protein",
            "protein At1g12345-like (Os01g1234567) protein",
            "protein At1g12345-like Os01g1234567 family protein",
            "protein [AtMg12345] (LOC_Os01g1234567) domain-containing protein (C-terminal)",
            "uncharacterized AtMg12345 Os01g1234567-like protein",
            "At1g12345-like protein Os01g1234567 family protein",
            "At1g12345-like family protein",
        ):
            for draft in ("", " (RCOM_1234567)", " (SELMODRAFT_123456), partial"):
                with self.subTest(original=original, draft=draft):
                    self.assert_repair(original + draft, "hypothetical protein")

    def test_locus_groups_and_labels_with_no_specific_name(self) -> None:
        for original in (
            "putative SELMODRAFT_123456",
            "putative (RCOM_1234567)",
            "At1g12345-like (isoform X1) (Os01g1234567)",
            "protein At1g12345-like (Os01g1234567)",
            "protein Os01g1234567 (AtMg12345-like), partial",
            "protein At1g12345-like (isoform 2) [Os01g1234567]",
            "putative protein At1g12345-like family protein (Os01g1234567)",
        ):
            with self.subTest(original=original):
                self.assert_repair(original, "hypothetical protein")

    def test_do_not_strip_targets_or_change_ambiguous_members(self) -> None:
        self.assert_preserved_for_review(
            "KH domain-containing protein binding At1g12345/At1g12346",
            "At1g12345-like kinase targeting Os01g1234567",
            "protein At1g12345 family protein-binding factor",
            "protein At1g12345 domain-containing protein 1",
            "At1g12345/AtABC1, protein targeting Os01g1234567",
            "F-box/kelch-repeat protein At1g12345/other",
            "ABC-like domain-containing protein domain-containing protein ABCD1-like-binding factor",
            "ABC-like domain-containing protein 1A2-like associated factor",
            "At1g12345-like FRAGMENT2 (partial)",
            "At1g12345-like associated protein",
            "At1g12345-like regulated protein",
            "At1g12345-like protein-binding factor",
            "At1g12345-like protein ABC transporter",
            "ABC transporter WITH At1g12345",
            "ABC transporter BINDS At1g12345",
            "protein kinase BINDING At1g12345",
            "kinase TARGETS At1g12345",
            "protein kinase BOUND At1g12345",
            "protein kinase activates protein At1g12345",
            "At1g12345-like interacting domain-containing protein",
            "malate synthase acting on protein (RCOM_1234567)",
            "malate synthase or kinase (RCOM_1234567)",
            "WD40 repeat domain-containing protein binding Os01g1234567",
            "WD40 repeat (domain-containing protein (RCOM_1234567)",
            "malate synthase (other) (RCOM_1234567)",
            "At1g12345-like unknown fragment",
        )

    def test_case_and_word_endings_do_not_establish_a_complete_name(self) -> None:
        self.assert_preserved_for_review(
            "AT1G12345 BOUND PROTEIN",
            "AT1G12345-LIKE FAMILY KINASE",
            "At1g12345-like RELEASE",
            "At1g12345-like BOUND PROTEIN (partial), putative",
            "Os01g1234567 bound protein",
            "AtMg12345-like family kinase isoform 2",
            "At1g12345-like release factor",
            "At1g12345-like PHASE protein",
            "At1g12345-like BOUND domain-containing protein",
            "FAMILY KINASE (RCOM_1234567)",
            "At1g12345-like isoform of",
            "ABC transporter isoform targeting At1g12345",
            "At1g12345-like fragment2 (partial)",
            "ABC transporter MYDRAFT_123456",
            "kinase (otherdraft_123456), partial",
            "inactive protein kinase targeting SELMODRAFT_123456",
            "glycosyltransferase family 42 protein related to RCOM_1234567",
            "At1g12345-like ankyrin-like domain-containing protein-binding factor",
            "ABC-like domain-containing protein 4A-binding factor",
        )

    def test_preserve_relationships_and_composite_names_for_review(self) -> None:
        self.assert_preserved_for_review(
            "binds kinase domain-containing protein At1g12345",
            "targets kinase domain-containing protein Os01g1234567",
            "activates kinase-like domain-containing protein (RCOM_1234567)",
            "binding domain-containing protein (SELMODRAFT_123456)",
            "kinase that may phosphorylate protein Os01g1234567",
            "ubiquitin ligase that can target protein At1g12345",
            "DNA HELICASE NEAR AT1G12345",
            "PROTEIN KINASE PLUS AT1G12345",
            "At1g12345 ligand protein",
            "At1g12345 inhibitor protein",
            "At1g12345 substrate protein",
            "At1g12345-like decoy domain-containing protein",
            "At1g12345 control kinase",
            "At1g12345 signal ABC transporter",
            "At1g12345-like FRAGMENT2 protein",
            "ubiquitin ligase targeting At1g12345",
            "protein kinase phosphorylating Os01g1234567",
            "protein kinase phosphorylating protein At1g12345, mitochondrial",
            "At1g12345 binding protein",
            "protein kinase acting on At1g12345",
            "protein kinase similar to protein At1g12345",
            "protein kinase similar to a protein At1g12345",
            "protein kinase interacting with putative protein Os01g1234567, mitochondrial",
            "At1g12345-like domain-containing protein-binding factor",
            "At1g12345-like protein-associated factor",
            "ABC domain-containing protein, At1g12345-like domain-containing protein-binding factor",
            "ABC domain-containing protein, At1g12345-like domain-containing protein-associated factor",
            "ABC domain-containing protein, domain-containing protein-binding factor",
            "ABC domain-containing protein domain-containing protein-associated factor",
        )

    def test_do_not_promote_fragments_or_unsupported_separators_to_names(self) -> None:
        self.assert_preserved_for_review(
            "At1g12345-like protein, zinc finger protein",
            "At1g12345-like family protein, ABC transporter",
            "At1g12345-like family protein ABC transporter",
            "At1g12345-like protein protein",
            "At1g12345-like protein OR kinase",
            "At1g12345-like AND kinase",
            "At1g12345 FOR protein",
            "At1g12345-like FAMILY, ABC transporter",
            "At1g12345 protein-like domain-containing protein",
            "At1g12345/protein kinase",
            "ABC protein SELMODRAFT_123456 protein",
            "At1g12345 domain-containing protein 1",
            "At1g12345-like FAMILY PROTEIN 1",
            "ATPase | RCOM_1234567",
            "ATPase + At1g12345",
            "At1g12345 | ATPase",
        )
