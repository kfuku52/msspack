from __future__ import annotations

import unittest

from msspack.functional_annotation import _domain_product
from msspack.product_names import (
    ProductNameContext,
    audit_product_name,
    cds_product_review_reasons,
    standardize_product_name,
)
from msspack.submission_products import fix_cds_product


class ProductNameTests(unittest.TestCase):
    def test_generated_products_are_safe_for_ddbj_qualifiers(self) -> None:
        self.assertEqual(
            standardize_product_name('regulatory subunit B" gamma\\delta\tprotein').product,
            "regulatory subunit B gamma/delta protein",
        )

    def test_standardizes_case_localization_and_evolutionary_wording(self) -> None:
        localized = standardize_product_name(
            "Glyceraldehyde-3-phosphate dehydrogenase B, chloroplastic",
            source="swissprot",
        )
        homolog = standardize_product_name(
            "Protein unc-50 homolog",
            source="uniref90",
        )

        self.assertEqual(
            localized.product,
            "glyceraldehyde-3-phosphate dehydrogenase B",
        )
        self.assertIn("lowercased_initial", localized.actions)
        self.assertIn("removed_localization_suffix", localized.actions)
        self.assertEqual(homolog.product, "unc-50-like protein")
        self.assertIn("replaced_evolutionary_term", homolog.actions)
        self.assertEqual(
            standardize_product_name("PsbQ-like protein 3 chloroplastic").product,
            "PsbQ-like protein 3",
        )

    def test_keeps_acronyms_chemical_symbols_and_established_truncated_name(self) -> None:
        self.assertEqual(
            standardize_product_name("DNA repair protein RAD51").product,
            "DNA repair protein RAD51",
        )
        self.assertEqual(
            standardize_product_name("Fe(3+)/Cu(2+)-chelate reductase").product,
            "Fe(3+)/Cu(2+)-chelate reductase",
        )
        truncated = standardize_product_name("Group 2 truncated hemoglobin 3-2")
        self.assertEqual(truncated.product, "group 2 truncated hemoglobin 3-2")
        self.assertNotIn("partial_or_fragment_term", truncated.warnings)

    def test_reduces_cdd_explanations_and_decodes_html_entities(self) -> None:
        result = standardize_product_name(
            "KOW: an acronym for the authors&apos; surnames "
            "(Kyrpides, Ouzounis and Woese) domain-containing protein",
            source="cdd",
            evidence_id="cl00001",
        )

        self.assertEqual(result.product, "KOW domain-containing protein")
        self.assertIn("decoded_html_entity", result.actions)
        self.assertIn("removed_explanatory_text", result.actions)
        self.assertEqual(result.warnings, ())

    def test_removes_cog_category_and_normalizes_contains_description(self) -> None:
        result = standardize_product_name(
            "Lipoprotein NlpI, contains TPR repeats "
            "[Cell wall/membrane/envelope biogenesis] domain-containing protein",
            source="cdd",
            evidence_id="COG4785",
            context=ProductNameContext(domain="Eukaryota", kingdom="Viridiplantae"),
        )

        self.assertEqual(result.product, "TPR repeat-containing protein")
        self.assertIn("removed_cog_category", result.actions)
        self.assertIn("reduced_contains_description", result.actions)
        self.assertEqual(result.warnings, ())

    def test_generalizes_cross_domain_names_for_eukaryotes(self) -> None:
        result = standardize_product_name(
            "Type IV pilus assembly protein PilF/PilW "
            "[Cell motility, Extracellular structures] domain-containing protein",
            source="cdd",
            evidence_id="COG3063",
            context=ProductNameContext(domain="Eukaryota", kingdom="Viridiplantae"),
        )

        self.assertEqual(result.product, "PilF/PilW family protein")
        self.assertIn("generalized_cross_domain_name", result.actions)
        self.assertEqual(result.warnings, ())

    def test_uses_stable_model_identifier_for_uninformative_domain_label(self) -> None:
        result = standardize_product_name(
            "Plant protein 1589 of unknown function (A_thal_3526) "
            "domain-containing protein",
            source="pfam",
            evidence_id="PF12345.7",
            context=ProductNameContext(domain="Eukaryota", kingdom="Viridiplantae"),
        )

        self.assertEqual(result.product, "PF12345 domain-containing protein")
        self.assertIn("used_stable_model_identifier", result.actions)
        self.assertEqual(result.warnings, ())

    def test_replaces_uninformative_product_with_ddbj_recommended_fallback(self) -> None:
        result = standardize_product_name("Uncharacterized protein")

        self.assertEqual(result.product, "hypothetical protein")
        self.assertFalse(result.informative)
        self.assertIn("used_hypothetical_product", result.actions)

    def test_audit_reports_residual_nonstandard_terms(self) -> None:
        self.assertEqual(
            set(audit_product_name("probable enzyme homolog, mitochondrial")),
            {
                "evolutionary_term",
                "discouraged_uncertainty",
                "localization_suffix",
            },
        )

    def test_review_recognizes_identifiers_inside_products(self) -> None:
        for identifier in ("AtMg00860", "AT2G31720", "Os04g0629400", "SELMODRAFT_444075", "RCOM_0530710"):
            with self.subTest(identifier=identifier):
                self.assertEqual(
                    cds_product_review_reasons(f"protein {identifier}-like"),
                    ("locus identifier",),
                )
        self.assertEqual(cds_product_review_reasons("AF211538_1Avr9"), ("accession prefix",))

    def test_review_explains_suspicious_final_wording(self) -> None:
        for product, reason in (
            ("ABC domain-containing protein domain-containing protein", "repeated"),
            ("ABC domain-containing protein and DEF domain-containing protein", "repeated"),
            ("kinase-like domain-containing protein", "-like"),
            ("subunit 8, mitochondrial domain-containing protein", "subunit"),
            ("subunit 8,mitochondrial domain-containing protein", "subunit"),
            ("subunit 8 mitochondrial domain-containing protein", "subunit"),
            ("small ribosomal subunit protein mS35 mitochondrial domain-containing protein", "subunit"),
            ("small ribosomal subunit protein (mS35), mitochondrial domain-containing protein", "subunit"),
            ("subunit protein S2, chloroplastic domain-containing protein", "subunit"),
            ("DNA -binding protein", "hyphen"),
            ("DNA- binding protein", "hyphen"),
            ("domain - containing protein", "hyphen"),
            ("Fe(3+)/Cu(2+)- chelate reductase", "hyphen"),
            ("Fe(3+)/Cu(2+) -chelate reductase", "hyphen"),
            ("glyceraldehyde- 3-phosphate dehydrogenase B", "hyphen"),
            ("glyceraldehyde - 3-phosphate dehydrogenase B", "hyphen"),
            ("14- 3-3 protein", "hyphen"),
            ("14 -3-3 protein", "hyphen"),
            ("membrane proteiny", "typo"),
            ("Late", "vague"),
            ("fiber", "vague"),
            ("kinase; transferase", "semicolon"),
            ("WD40 domain", "domain"),
            ("kinase family", "family"),
            ("ABC superfamily", "family"),
            ("protein in ABC region", "region"),
        ):
            with self.subTest(product=product):
                (detail,) = cds_product_review_reasons(product)
                self.assertIn(reason, detail)

    def test_review_leaves_ordinary_names_and_product_assignment_alone(self) -> None:
        for product in (
            "hypothetical protein", "domain-containing protein", "kinase domain-containing protein",
            "ABC domain-containing protein", "small ribosomal subunit protein mS35, mitochondrial",
            "small ribosomal subunit protein (mS35), mitochondrial",
            "subunit 8 domain-containing protein", "mitochondrial domain-containing protein",
            "PF12345 domain-containing protein", "cd12345 domain-containing protein",
            "late embryogenesis abundant protein", "fiber protein", "alpha- and beta-tubulin",
            "Fe(3+)/Cu(2+)-chelate reductase",
            "glyceraldehyde-3-phosphate dehydrogenase B", "14-3-3 protein",
            "promoter -10", "promoter -10 element binding protein", "alpha- or beta-tubulin",
            "NADH dehydrogenase subunit 5", "ABC family protein",
        ):
            with self.subTest(product=product):
                self.assertEqual(cds_product_review_reasons(product), ())
        product = "Nad5"
        self.assertIn("organellar symbol", cds_product_review_reasons(product)[0])
        self.assertEqual(cds_product_review_reasons(product, organelle=True), ())
        self.assertEqual(audit_product_name(product), ())
        assigned = standardize_product_name(product)
        self.assertEqual(assigned.product, product)
        self.assertEqual(assigned.warnings, ())


DOMAIN = "domain-containing protein"
REPEATED = f"{DOMAIN} {DOMAIN}"


class FinalProductNameTests(unittest.TestCase):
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

    def test_preserve_complete_domain_and_family_names_around_loci(self) -> None:
        for original, expected in (
            ("ATP synthase subunit beta (SELMODRAFT_123456)", "ATP synthase subunit beta"),
            ("ATP-dependent helicase (RCOM_1234567)", "ATP-dependent helicase"),
            (f"protein kinase-like {DOMAIN} (RCOM_1234567)", "protein kinase-like domain protein"),
            (f"At1g12345-like ankyrin-like {DOMAIN}", "ankyrin-like domain protein"),
            (f"AtMg12345 transmembrane helix {DOMAIN}",
             f"transmembrane helix {DOMAIN}"),
            (f"putative OS01G1234567-like helix-turn-helix {DOMAIN}, partial",
             f"putative helix-turn-helix {DOMAIN}, partial"),
            ("inactive protein kinase SELMODRAFT_123456", "inactive protein kinase"),
            ("glycosyltransferase family 42 protein RCOM_1234567", "glycosyltransferase family 42 protein"),
            ("probable inactive protein kinase (rcom_1234567), partial",
             "probable inactive protein kinase, partial"),
        ):
            with self.subTest(original=original):
                self.assert_repair(original, expected)

    def test_labels_on_either_side_of_a_terminal_identifier(self) -> None:
        for name, label, locus, expected in (
            ("ABC transporter", " isoform X1", "(SELMODRAFT_123456)", "ABC transporter"),
            (f"ABC-like {REPEATED}",
             ", putative", "(RCOM_1234567)", "ABC-like domain protein"),
            ("inactive protein kinase", " (isoform2, partial)", "At1g12345", "inactive protein kinase"),
            ("zinc finger protein", " (isoform X1)", "At1g12345-like protein", "zinc finger protein"),
            (f"B3 {DOMAIN}", ", chloroplastic", f"Os01g1234567 {DOMAIN}",
             f"B3 {DOMAIN}"),
        ):
            for original in (f"{name}{label} {locus}", f"{name} {locus}{label}"):
                with self.subTest(original=original):
                    self.assert_repair(original, expected + label)
        self.assert_repair("ABC transporter isoform X1 (SELMODRAFT_123456), putative",
                           "ABC transporter isoform X1, putative")

    def test_domain_repairs_preserve_similarity_modifiers_and_suffixes(self) -> None:
        for original, expected in (
            (REPEATED, DOMAIN),
            (f"putative {REPEATED}", f"putative {DOMAIN}"),
            (f"Probable  Domain-Containing Protein, {DOMAIN} (member 4A),  partial",
             "Probable  Domain-Containing Protein (member 4A),  partial"),
            (f"{DOMAIN}, {DOMAIN}, partial", f"{DOMAIN}, partial"),
            (f"ABC {REPEATED}", f"ABC {DOMAIN}"),
            (f"ABC {DOMAIN}, {REPEATED}, partial",
             f"ABC {DOMAIN}, partial"),
            (f"kinase-like {DOMAIN}", "kinase-like domain protein"),
            (f"putative ABC-like {DOMAIN}, mitochondrial",
             "putative ABC-like domain protein, mitochondrial"),
            (f"similar to zinc finger-like {DOMAIN} isoform 2",
             "similar to zinc finger-like domain protein isoform 2"),
            (f"At1g12345-like Ig-like {REPEATED}",
             "Ig-like domain protein"),
            (f"At1g12345-like ABC {DOMAIN},{DOMAIN}",
             f"ABC {DOMAIN}"),
            (f"putative ABC-like {REPEATED}, chloroplastic (isoform 2)",
             "putative ABC-like domain protein, chloroplastic (isoform 2)"),
            (f"ABC-like {REPEATED}, putative",
             "ABC-like domain protein, putative"),
            (f"ABC-like {DOMAIN},{DOMAIN}",
             "ABC-like domain protein"),
            (f"ABC-like {DOMAIN},{DOMAIN} 1, putative",
             "ABC-like domain protein 1, putative"),
            (f"ABC {DOMAIN},{DOMAIN} (isoform X1, partial)",
             f"ABC {DOMAIN} (isoform X1, partial)"),
            (f"B3 {DOMAIN} At2g12345-like {DOMAIN}",
             f"B3 {DOMAIN}"),
            (f"B3 {DOMAIN} At2g12345-like {REPEATED}",
             f"B3 {DOMAIN}"),
            (f"B3-like {DOMAIN} (isoform X1) At2g12345-like "
             f"{DOMAIN}, {DOMAIN}, partial",
             "B3-like domain protein (isoform X1), partial"),
            (f"putative B3-like {DOMAIN}, At2g12345-like {DOMAIN}, mitochondrial",
             "putative B3-like domain protein, mitochondrial"),
        ):
            with self.subTest(original=original):
                self.assert_repair(original, expected)

    def test_keep_member_suffixes_during_domain_repairs(self) -> None:
        self.assert_repair(
            f"ABC-like {REPEATED} ABCD1-like, putative",
            "ABC-like domain protein ABCD1-like, putative",
        )
        for member in (
            "2A", "2-like", "4A", "CIP73", "ABCD1", "1A2-like", "AB12C3-like", "AtABCD1-like",
            "bZIP1-like", "mS35", "Exa2b3-like",
        ):
            for repeat in ("", f" {DOMAIN}"):
                with self.subTest(member=member, repeat=repeat):
                    self.assert_repair(
                        f"ABC-like {DOMAIN}{repeat} {member}, putative",
                        f"ABC-like domain protein {member}, putative",
                    )
        self.assert_repair(f"At1g12345-like ankyrin-like {DOMAIN} 4A",
                           "ankyrin-like domain protein 4A")

    def test_anchored_wording_repairs_are_independent_of_the_domain_name(self) -> None:
        for descriptor in (
            "PF12345", "RcsF", "RNase H", "reverse transcriptase", "EGF", "F-box",
            "ABC1 atypical kinase", "pre-mRNA processing factor 4 (PRP4)", "rhodanese",
            "myb/SANT", "Quill9 repeat", "similar to Quill9 repeat", "putative  mixed-case  ZpX",
            "nodulin", "malectin", "cyclin", "putative  zinc-rich  ZpX", "probable Luma7 repeat",
        ):
            with self.subTest(descriptor=descriptor):
                self.assert_repair(
                    f"{descriptor} {REPEATED}",
                    f"{descriptor} {DOMAIN}",
                )
                self.assert_repair(
                    f"{descriptor}-like {DOMAIN}",
                    f"{descriptor}-like domain protein",
                )
                self.assert_repair(
                    f"{descriptor}-Like Domain-Containing Protein, {DOMAIN} 4A,  partial",
                    f"{descriptor}-Like Domain Protein 4A,  partial",
                )
        self.assert_repair(f"rhodanese-like {DOMAIN} (member 4A)",
                           "rhodanese-like domain protein (member 4A)")
        self.assert_repair(f"probable RNase H-like {DOMAIN} (isoformA1, partial)",
                           "probable RNase H-like domain protein (isoformA1, partial)")
        self.assert_repair(f"similar to Quill9 repeat-like {REPEATED} isoform X1",
                           "similar to Quill9 repeat-like domain protein isoform X1")
        self.assert_preserved_for_review(
            f"begin-like {DOMAIN}", f"within {REPEATED}",
            f"targets Quill9 repeat-like {DOMAIN}", f"isoformX1 repeat {REPEATED}",
            f"similar to Quill9 repeat-like {DOMAIN} isoform X1, isoform 2",
            f"retrotransposon-derived protein PEG10, N-terminal capsid-like {DOMAIN} member 2",
            f"At1g12345-binding factor-like {DOMAIN}",
            f"substrate of Os01g1234567-like {DOMAIN}",
            "isoform At1g12345",
            "At1g12345-like kinase isoform Os01g1234567",
            f"ABC-like {DOMAIN} isoform At1g12345",
            f"MYDRAFT_123456-like {DOMAIN}",
            f"test factor targeting protein (RCOM_1234567) {REPEATED}",
            f"test factor-like {DOMAIN} 4A-binding factor",
        )

    def test_numbered_subunit_similarity_survives_terminal_id_removal(self) -> None:
        for subunit in ("subunit beta 1", "beta subunit 1"):
            with self.subTest(subunit=subunit):
                name = standardize_product_name(f"ATP synthase {subunit} homolog").product
                self.assertEqual(name, f"ATP synthase {subunit}-like protein")
                self.assert_repair(f"{name} (RCOM_1234567)", name)

    def test_terminal_identifiers_after_subunit_and_member_designations(self) -> None:
        for name in (
            "protein kinase 1", "protein kinase 2-like", "inactive protein kinase (member 3B)",
            "ATP synthase alpha subunit", "NADH dehydrogenase 4L subunit", "ubiquitin ligase 7B-like",
            standardize_product_name("cellulose synthase homolog B4").product,
            standardize_product_name("protein kinase 2 homolog").product,
            "ATP synthase subunit gamma", "ATP synthase subunit delta",
            "NADH dehydrogenase subunit 4L", "ABC transporter 1", "ABC transporter A2",
            "DNA repair protein RAD51B", "DNA repair protein RAD52A-like",
            "small ribosomal subunit protein S2", "small ribosomal subunit protein (mS35)",
            "small ribosomal subunit protein uS12A", "mechanosensitive ion channel protein 6B",
            "ATP synthase subunit beta-like", "ABC transporter (member 2B)",
            "ABC transporter-like protein isoform X1", "putative ABC transporter-like protein 3",
            "DNA repair protein RAD51C-like protein (isoform III)",
            "signal peptidase complex catalytic subunit SEC11A",
            "similar to NADH dehydrogenase subunit 4L-like protein, partial",
            "F-box-like protein", "14-3-3-like protein 2", "ATP synthase subunit (gamma)",
            "ATP synthase subunit zeta", "NADH dehydrogenase subunit (4L)",
            "ATP synthase subunit III", "ATP synthase subunit beta-1", "ATP synthase beta subunit 1",
            "ATP synthase subunit beta 1", "ATP synthase F1 subunit beta",
            "ABC transporter member 2", "ABC transporter B family member 1", "ABC transporter family member 1",
            "ABC transporter subfamily B member 1", "protein kinase A", "protein kinase II",
            "DNA-directed RNA polymerase II subunit 2", "F-box protein 2-like protein",
            "protein kinase subunit alpha", "ABC transporter protein 1", "ABC transporter family protein 2",
            "glycosyltransferase family 42 member 3", "ABC transporter B family member 1-like protein",
        ):
            for identifier in ("(RCOM_1234567)", "SELMODRAFT_123456", "At1g12345-like"):
                with self.subTest(name=name, identifier=identifier):
                    self.assert_repair(f"{name} {identifier}", name)
        self.assert_preserved_for_review(
            "zinc finger protein-like protein (RCOM_1234567)",
            "F-box-like protein-like protein (RCOM_1234567)",
            "ABC transporter 2-like protein 3 (RCOM_1234567)",
            "DNA repair protein RAD51C-like protein 7 (RCOM_1234567)",
            "protein kinase 2-like targeting protein (RCOM_1234567)",
            "ATP synthase subunit NEAR (RCOM_1234567)",
            "ABC transporter 1 targets SELMODRAFT_123456",
            "ABC transporter PLUS At1g12345",
            "DNA repair protein RAD51B targeting protein (RCOM_1234567)",
            "small ribosomal subunit protein (other) At1g12345",
            "ABC transporter-like protein associated with Os01g1234567",
            "ABC transporter (member 2B)-binding At1g12345",
            "unrelated receptor-like protein isoform X1 (RCOM_1234567)",
            "DNA repair protein RAD51-like-like protein (RCOM_1234567)",
            "ABC transporter FRAGMENT2 (RCOM_1234567)",
            "ABC transporter-like protein 2-like (RCOM_1234567)",
            "ATP synthase alpha-like subunit-like protein (RCOM_1234567)",
            "F-box-like protein 2-like (RCOM_1234567)",
            "ATP synthase subunit 1 2 (RCOM_1234567)",
            "ABC transporter member 1 (member 2) At1g12345",
            "ATP synthase subunit member 2 (RCOM_1234567)",
        )

    def test_model_and_symbol_domain_endings_with_and_without_terminal_loci(self) -> None:
        for domain in ("PF12345", "cd0721", "cl00102", "smart567", "RcsF", "PspC", "ClfA", "rcsf", "PSPC",
                       "RNase H", "KOW", "MCP signaling", "ABC", "DUF1234", "LIM", "F-box", "myb/SANT",
                       "rhodanese", "ankyrin repeat", "EF-hand", "reverse transcriptase", "RNA recognition motif",
                       "C2H2 zinc finger", "C3HC4 RING finger", "protein tyrosine kinase", "DNA binding",
                       "serine/threonine protein kinase", "protein serine/threonine kinase",
                       "SH2", "RRM", "GATA", "zinc finger C2H2-type"):
            for member in ("", " 3", " (4A)", " (member bZIP2-like)"):
                for locus in ("", " (RCOM_1234567)", " (SELMODRAFT_123456)"):
                    with self.subTest(domain=domain, member=member, locus=locus):
                        self.assert_repair(
                            f"{domain} {REPEATED}{member}{locus}",
                            f"{domain} {DOMAIN}{member}",
                        )
                        self.assert_repair(
                            f"{domain}-like {DOMAIN}{member}{locus}",
                            f"{domain}-like domain protein{member}",
                        )
        self.assert_repair(
            "probable RcsF-Like Domain-Containing Protein (member 7B) (RCOM_1234567), isoform II",
            "probable RcsF-Like Domain Protein (member 7B), isoform II",
        )
        self.assert_repair(
            f"putative  RcsF-like {DOMAIN} (member 5),  partial (RCOM_1234567)",
            "putative  RcsF-like domain protein (member 5),  partial",
        )
        self.assert_preserved_for_review(
            f"BOUND {DOMAIN} (RCOM_1234567)",
            f"FAMILY-like {DOMAIN} (RCOM_1234567)",
            f"ABC-like-like {DOMAIN}",
            f"ABC-like-like {REPEATED}",
            f"ABC-like {DOMAIN} (isoform X1) {DOMAIN}",
            f"kinase targeting ABC-like {DOMAIN} (SELMODRAFT_123456)",
            f"At1g12345-like BounD {DOMAIN}",
            f"At1g12345 NeaR {DOMAIN}",
            f"kinase targeting PF12345 {REPEATED} (RCOM_1234567)",
            f"substrate of RcsF-like {DOMAIN} (SELMODRAFT_123456)",
            f"RcsF-like {DOMAIN} (member 2)-binding factor (RCOM_1234567)",
            f"PF12345 {DOMAIN} and ABC {DOMAIN} At1g12345",
            f"ABC-like {DOMAIN} (member 1) isoform of At1g12345",
        )

    def test_domain_products_from_annotation_and_name_normalization(self) -> None:
        duf = _domain_product("DUF857", "domain of unknown function")
        self.assertEqual(duf, f"DUF857 {DOMAIN}")
        model = standardize_product_name("unknown protein", source="pfam", evidence_id="PF12345.1").product
        symbol = standardize_product_name(
            f"RcsF lipoprotein {DOMAIN}", source="pfam", context=ProductNameContext(domain="Eukaryota"),
        ).product
        for name in (duf, model, symbol):
            with self.subTest(name=name):
                self.assert_repair(f"{name} {DOMAIN} (RCOM_1234567)",
                                   name.replace("-like domain-containing", "-like domain"))

    def test_complete_product_names_keep_their_full_description(self) -> None:
        for name in (
            "glyceraldehyde-3-phosphate dehydrogenase B",
            "DNA-directed RNA polymerase V subunit 7",
            "mechanosensitive ion channel protein 6",
            "DNA 5'-3' helicase FANCJ",
            "signal peptidase complex catalytic subunit SEC11",
            "tRNA (adenine(58)-N(1))-methyltransferase non-catalytic subunit TRM6",
            f"HMG (high mobility group) box {DOMAIN}",
            f"bZIP transcription factor {DOMAIN}",
            f"casparian strip membrane protein {DOMAIN}",
            "UDP-glycosyltransferase family protein",
            f"plant-specific B3-DNA binding {DOMAIN}",
            "cytochrome P450 (CYP) superfamily protein",
        ):
            with self.subTest(name=name):
                self.assertEqual(fix_cds_product(name), name)
                self.assert_repair(f"{name} (RCOM_1234567)", name)

    def test_name_and_locus_group_positions(self) -> None:
        for name in (
            f"KH {DOMAIN}",
            "pentatricopeptide repeat-containing protein",
            "F-box/kelch-repeat protein",
            "uncharacterized mitochondrial protein",
            "14-3-3 protein",
            "NADH dehydrogenase subunit 5",
            "malate synthase",
            "glutathione S-transferase",
            f"WD40 repeat {DOMAIN}",
            f"RING finger {DOMAIN}",
            "DNA repair protein RAD51",
            "small ribosomal subunit protein mS35",
        ):
            self.assertEqual(fix_cds_product(name), name)
            for product in (
                f"{name} At1g12345",
                f"{name} (SELMODRAFT_123456)",
                f"{name} (RCOM_1234567)",
                f"{name} At1g12345/At1g12346",
                f"At1g12345/Os01g1234567-like {name}",
                f"AtMg12345-like {name} (RCOM_1234567)",
            ):
                with self.subTest(product=product):
                    self.assert_repair(product, name)

    def test_modifiers_labels_and_symbols_around_locus_groups(self) -> None:
        for original, expected in (
            ("At1g12345-like kinase (RCOM_1234567)", "kinase"),
            (f"putative at1g12345/AtABC1, LRR {DOMAIN}",
             f"putative AtABC1, LRR {DOMAIN}"),
            (f"At1g12345/AtABC1, probable LRR {DOMAIN} (SELMODRAFT_123456)",
             f"AtABC1, probable LRR {DOMAIN}"),
            (f"probable KH {DOMAIN} (At1g12345/Os01g1234567), partial",
             f"probable KH {DOMAIN}, partial"),
            (f"At1g12345 ABC-like {REPEATED} ABCD1-like, putative "
             "(RCOM_1234567)", "ABC-like domain protein ABCD1-like, putative"),
            ("similar to F-box/kelch-repeat protein isoform X1 (SELMODRAFT_123456), partial",
             "similar to F-box/kelch-repeat protein isoform X1, partial"),
        ):
            with self.subTest(original=original):
                self.assert_repair(original, expected)

    def test_leave_uncertain_names_and_unrelated_warnings_for_review(self) -> None:
        self.assert_preserved_for_review(
            "PsbP", "Nad5", "Nad5 subunit", "fiber", "proteiny",
            "ABC_123456", "protein ABC_123456", "AF211538_1Example", "At1g12345-binding protein",
            "protein kinase related to At1g12345", "At1g12345 and ABC transporter",
            "kinase At1g12345 binding protein", "At1g12345 -like protein", "putative At1g12345 or kinase",
            f"ABC {DOMAIN} and DEF {DOMAIN}",
            f"ABC {DOMAIN}-like {DOMAIN}",
        )
        self.assertIn("locus identifier", cds_product_review_reasons("protein ABC_123456"))
        self.assertTrue(cds_product_review_reasons("PsbP"))

    def test_ordinary_names_and_near_matches_are_unchanged(self) -> None:
        for product in (
            "AtABC1", f"PF12345 {DOMAIN}", "protein At1g1234",
            "Os01g123456", "At1g123456", "XAt1g12345",
            "ABC-like protein", f"  kinase  {DOMAIN}  ", "",
            "partial", "(putative)", "  isoform 1 ", "chloroplastic",
        ):
            with self.subTest(product=product):
                self.assertEqual(fix_cds_product(product), product)
                self.assertEqual(cds_product_review_reasons(product), ())


if __name__ == "__main__":
    unittest.main()
