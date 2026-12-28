from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from urllib.parse import quote

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import BeforePosition, CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from msspack.config import ConfigError, load_config
from msspack.organelles import _write_report, prepare_organelles
from msspack.pipeline import run_pipeline
from msspack.utils import MSSPackError
from msspack.workflow import run_all


class OrganelleTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        source = Path(__file__).parent / "fixtures" / "minimal_pack"
        shutil.copytree(source, self.root, dirs_exist_ok=True)
        self.config = self.root / "config.toml"
        self.base = self.config.read_text()

    def genbank(self, name: str = "annotated.gb", *, topology: str = "circular") -> Path:
        record = SeqRecord(Seq("ATG" + "GCT" * 8 + "TAA" + "A" * 170), id="ctg1")
        record.annotations.update(molecule_type="DNA", topology=topology)
        location = SimpleLocation(0, 30, strand=1)
        record.features = [
            SeqFeature(location, type="gene", qualifiers={"gene": ["abc"]}),
            SeqFeature(location, type="CDS", qualifiers={"gene": ["abc"], "product": ["test protein"],
                                                        "transl_table": ["1"], "translation": ["MAAAAAAAA"]}),
        ]
        path = self.root / name
        SeqIO.write([record], path, "genbank")
        return path

    def configure(self, text: str) -> None:
        self.config.write_text(self.base + "\n" + text)

    def test_offline_report_without_validation_has_no_empty_table(self) -> None:
        entry = "contig" * 40
        record = {"entry": entry, "organelle": "plastid", "length": 200, "topology": "linear",
                  "completeness": "partial", "feature_counts": {"CDS": 1}}
        _write_report(self.root, [record], [entry + " <note>"], None, [])
        html = (self.root / "index.html").read_text(encoding="utf-8")
        self.assertIn('lang="en"', html)
        self.assertIn('name="viewport" content="width=device-width, initial-scale=1"', html)
        self.assertIn("<main>", html)
        self.assertIn("overflow-wrap:anywhere", html)
        self.assertIn(".table-scroll{overflow-x:auto", html)
        self.assertIn("@media print", html)
        self.assertIn((self.root / "sequences.svg").read_text(), html)
        self.assertIn('role="region" aria-label="Organelle sequences" tabindex="0"><table>', html)
        self.assertIn('<th scope="col">feature_counts</th>', html)
        self.assertIn(f'<th scope="row">{entry}</th>', html)
        self.assertIn(entry + " &lt;note&gt;", html)
        validation = html.split("<h2>Official DDBJ validation</h2>")[1].split("<h2>Review notes</h2>")[0]
        self.assertIn("Validation was not run.", validation)
        self.assertNotIn("<table", validation)

    def test_standalone_report_keeps_inline_figures_and_available_downloads(self) -> None:
        record = {"entry": "pt", "organelle": "plastid", "length": 200, "topology": "circular",
                  "completeness": "partial", "feature_counts": {}}
        chart = self.root / "map #?%雪.svg"
        chart.write_text("<svg><title>Local chart</title></svg>", encoding="utf-8")
        table = self.root / "data #?%雪.tsv"
        table.touch()
        flow = {
            "title": "Plastid", "svg": chart.name,
            "gene_maps": [{"title": "Map & legend", "svg": chart.name, "pdf": "missing.pdf"}],
            "assessment": {
                "functional_svg": str(chart), "gene_content_tsv": table.name,
                "complete_percent": None, "detected_percent": None, "markers": [],
            },
        }
        _write_report(self.root, [record], [], None, [flow])
        html = (self.root / "index.html").read_text(encoding="utf-8")
        self.assertIn('alt="Map &amp; legend"', html)
        self.assertIn("data:image/svg+xml;base64,", html)
        self.assertIn(f'href="{quote(chart.name)}"', html)
        self.assertIn(f'href="{quote(table.name)}"', html)
        self.assertNotIn("missing.pdf", html)
        self.assertIn("Reference gene-set recovery figure unavailable", html)
        self.assertEqual(html.count("<title>Local chart</title>"), 2)

    def test_genbank_preserves_sequences_features_and_separates_misc(self) -> None:
        self.genbank()
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
completeness = { ctg1 = "complete" }
''')
        config = load_config(self.config)
        nuclear = config.output_dir / "final" / "preserved.txt"
        nuclear.parent.mkdir(parents=True)
        nuclear.write_text("completed nuclear results")
        result = prepare_organelles(self.config, validate=False)
        annotation = result.ann_path.read_text()
        self.assertNotIn("\tDATATYPE\t", annotation)
        self.assertNotIn("\tgene\t1..30\t", annotation)
        self.assertNotIn("\tsubmitter_seqid\t", annotation)
        self.assertNotIn("\tkeyword\tWGS", annotation)
        self.assertIn("mt_ctg1\tTOPOLOGY\t\tcircular\t\n", annotation)
        self.assertIn("\t\t\torganelle\tmitochondrion\n", annotation)
        self.assertIn("\tCDS\t1..30\t", annotation)
        self.assertNotIn("\ttranslation\t", annotation)
        self.assertEqual(annotation.count("locus_tag\t"), 1)
        self.assertEqual(nuclear.read_text(), "completed nuclear results")
        self.assertEqual(result.final.parent, config.output_dir / "organelles")
        self.assertEqual(list((result.final.parent / ".msspack-work").iterdir()), [])
        self.assertIn("ATGGCTGCT", result.fasta_path.read_text())
        summary = json.loads(result.summary_path.read_text())
        self.assertEqual(summary["records"][0]["feature_counts"], {"CDS": 1})
        self.assertEqual(summary["records"][0]["input_feature_counts"], {"gene": 1, "CDS": 1})
        self.assertFalse(summary["nuclear_analysis_executed"])
        self.assertEqual(summary["validation_status"], "not_run")
        audit = json.loads((result.final / "feature-audit.json").read_text())
        self.assertEqual(audit[1]["input_qualifiers"]["translation"], ["MAAAAAAAA"])
        html = result.report_path.read_text()
        self.assertIn("<svg", html)
        self.assertIn("Pipeline gene flow", html)
        self.assertIn('<th scope="row">mt_ctg1</th><td class="short-label">mitochondrion</td>', html)
        self.assertIn("Validation was not run.", html)
        self.assertIn('role="region" aria-label="Official DDBJ validation" tabindex="0"><table>', html)
        self.assertIn('<th scope="col">Record counts</th>', html)
        for tool in ("Parser", "transChecker"):
            self.assertIn(f'<th scope="row" class="short-label">{tool}</th><td>not_run</td>', html)
        self.assertTrue((result.final / "organelle-mt-gene-flow.sankey.pdf").is_file())
        flows = json.loads((result.final / "organelle-gene-flows.json").read_text())
        self.assertEqual(flows[0]["total"], 1)
        self.assertTrue((result.final / flows[0]["svg"]).is_file())
        [gene_map] = flows[0]["gene_maps"]
        self.assertIn("abc", (result.final / gene_map["svg"]).read_text())
        self.assertTrue((result.final / gene_map["pdf"]).read_bytes().startswith(b"%PDF"))
        self.assertIn("Circular gene maps", result.report_path.read_text())

    def test_same_sequence_names_in_different_organelles_are_namespaced(self) -> None:
        self.genbank()
        self.genbank("linear.gb", topology="linear")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
[[organelles]]
name = "pt"
organelle = "plastid:chloroplast"
genbank = "linear.gb"
''')
        result = prepare_organelles(self.config, validate=False)
        annotation = result.ann_path.read_text()
        self.assertEqual(annotation.count("\tTOPOLOGY\t"), 1)
        self.assertIn("pt_ctg1\tsource\t", annotation)
        self.assertEqual(len(json.loads(result.summary_path.read_text())["records"]), 2)
        self.assertTrue((result.final / "organelle-mt_ctg1-gene-map.svg").is_file())
        self.assertFalse((result.final / "organelle-pt_ctg1-gene-map.svg").exists())

    def test_per_organelle_st_comment_definition_and_feature_omissions(self) -> None:
        mito = self.genbank(topology="linear")
        plastid = self.genbank("plastid.gb")
        for path, kind, location in (
            (mito, "exon", SimpleLocation(0, 30, strand=1)),
            (plastid, "intron", SimpleLocation(50, 70, strand=1)),
        ):
            record = SeqIO.read(path, "genbank")
            record.features.append(SeqFeature(location, type=kind))
            SeqIO.write(record, path, "genbank")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
ff_definition = { ctg1 = "@@[organism]@@ mitochondrial DNA region" }
omit_features = ["exon"]
[organelles.st_comment]
assembly_method = "Mito Assembler v. 1.0"
assembly_name = "Fixture_1.0"
genome_coverage = "Unknown"
sequencing_technology = "PacBio Revio"

[[organelles]]
name = "pt"
organelle = "plastid:chloroplast"
genbank = "plastid.gb"
completeness = { ctg1 = "complete" }
ff_definition = { ctg1 = "@@[organism]@@ chloroplast DNA, complete sequence" }
omit_features = ["intron"]
[organelles.st_comment]
assembly_method = "Plastid Assembler v. 2.0"
assembly_name = "Fixture_1.0"
genome_coverage = "80X"
sequencing_technology = "PacBio Revio"
''')
        result = prepare_organelles(self.config, validate=False)
        annotation = result.ann_path.read_text()
        common, entries = annotation.split("mt_ctg1\tsource", 1)
        mt, pt = entries.split("pt_ctg1\tTOPOLOGY", 1)
        self.assertNotIn("ST_COMMENT", common)
        self.assertIn("ff_definition\t@@[organism]@@ mitochondrial DNA region\n", mt)
        self.assertIn("Assembly Method\tMito Assembler v. 1.0\n", mt)
        self.assertIn("Genome Coverage\tUnknown\n", mt)
        self.assertNotIn("\texon\t", mt)
        self.assertIn("ff_definition\t@@[organism]@@ chloroplast DNA, complete sequence\n", pt)
        self.assertIn("Assembly Method\tPlastid Assembler v. 2.0\n", pt)
        self.assertIn("Genome Coverage\t80x\n", pt)
        self.assertNotIn("\tintron\t", pt)
        self.assertEqual(annotation.count("\tCDS\t1..30\t"), 2)
        with result.fasta_path.open() as handle:
            records = list(SeqIO.parse(handle, "fasta"))
        for output, source in zip(records, (mito, plastid), strict=True):
            self.assertEqual(
                str(output.seq).removesuffix("//"), str(SeqIO.read(source, "genbank").seq),
            )
        summary = json.loads(result.summary_path.read_text())
        self.assertEqual(
            [record["omitted_feature_counts"] for record in summary["records"]],
            [{"exon": 1}, {"intron": 1}],
        )
        self.assertEqual(summary["submission_review_warning_count"], 2)
        self.assertIn("short_cds\tmt_ctg1", (result.final / "submission-review.tsv").read_text())

    def test_reviewed_trna_overrides_change_only_selected_qualifiers(self) -> None:
        source = self.genbank()
        record = SeqIO.read(source, "genbank")
        for index, tag in enumerate(("Demo_mt000010", "Demo_mt000011", "Demo_mt000012")):
            location = SimpleLocation(40 + 50 * index, 90 + 50 * index, strand=-1)
            record.features.extend([
                SeqFeature(location, type="gene", qualifiers={"gene": ["trnI-CAU"], "locus_tag": [tag]}),
                SeqFeature(location, type="tRNA", qualifiers={"product": ["tRNA-Met"], "note": [tag]}),
            ])
        SeqIO.write(record, source, "genbank")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
''')
        baseline = prepare_organelles(self.config, validate=False)
        before = json.loads((baseline.final / "feature-audit.json").read_text())
        fasta = baseline.fasta_path.read_bytes()
        genbank = source.read_bytes()
        with self.config.open("a") as handle:
            handle.write('''[organelles.trna_overrides]
Demo_mt000010 = { gene = "trnI-CAU", product = "tRNA-Ile" }
Demo_mt000011 = { gene = "trnM-CAU", product = "tRNA-Met" }
''')
        result = prepare_organelles(self.config, validate=False)
        after = json.loads((result.final / "feature-audit.json").read_text())
        for old in before:
            qualifiers = old["output_qualifiers"]
            tag = qualifiers.get("locus_tag", [""])[0]
            if tag in {"Demo_mt000010", "Demo_mt000011"}:
                old["trna_qualifiers_before_override"] = {key: qualifiers[key] for key in ("gene", "product")}
                if tag == "Demo_mt000010":
                    qualifiers["product"] = ["tRNA-Ile"]
                else:
                    qualifiers["gene"] = ["trnM-CAU"]
        self.assertEqual(after, before)
        self.assertEqual(result.fasta_path.read_bytes(), fasta)
        self.assertEqual(source.read_bytes(), genbank)
        annotation = result.ann_path.read_text()
        self.assertIn("\ttRNA\tcomplement(41..90)\tproduct\ttRNA-Ile\n", annotation)
        self.assertIn("\tgene\ttrnM-CAU\n", annotation)
        review = (result.final / "submission-review.tsv").read_text()
        mismatches = [row for row in review.splitlines() if "trna_gene_product_mismatch" in row]
        self.assertEqual(len(mismatches), 1)
        self.assertIn("Demo_mt000012", mismatches[0])

    def test_trna_overrides_reject_invalid_pairs_and_missing_or_ambiguous_tags(self) -> None:
        source = self.genbank()
        record = SeqIO.read(source, "genbank")
        record.features.extend(
            SeqFeature(SimpleLocation(40, 90, strand=1), type="tRNA",
                       qualifiers={"locus_tag": ["Demo_mt000010"], "gene": ["trnI-CAU"], "product": ["tRNA-Met"]})
            for _ in range(2)
        )
        SeqIO.write(record, source, "genbank")
        for tag, override, error, message in (
            ("Demo_mt000010", '{ gene = "trnI-CAU" }', ConfigError, "exactly 'gene' and 'product'"),
            ("Demo_mt000010", '{ gene = "trnI-CAU", product = "tRNA-Met" }', ConfigError, "same recognized"),
            ("Demo_mt000011", '{ gene = "trnI-CAU", product = "tRNA-Ile" }', MSSPackError, "No input tRNA"),
            ("Demo_mt000010", '{ gene = "trnI-CAU", product = "tRNA-Ile" }', MSSPackError, "Ambiguous organelle"),
        ):
            with self.subTest(tag=tag, override=override):
                self.configure(f'''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
[organelles.trna_overrides]
{tag} = {override}
''')
                with self.assertRaisesRegex(error, message):
                    prepare_organelles(self.config, validate=False)

    def test_source_only_is_explicitly_reported_and_topology_is_not_guessed(self) -> None:
        (self.root / "org.fa").write_text(">ctg1 circular=true\naCGTacgtN\n")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
fasta = "org.fa"
''')
        with self.assertRaisesRegex(MSSPackError, "Specify topology"):
            prepare_organelles(self.config, validate=False)
        with self.config.open("a") as handle:
            handle.write('topology = { ctg1 = "linear" }\n')
        result = prepare_organelles(self.config, validate=False)
        self.assertIn("aCGTacgtN", result.fasta_path.read_text())
        warnings = json.loads(result.summary_path.read_text())["warnings"]
        self.assertTrue(any("source-only" in value for value in warnings))
        self.assertTrue(any("completeness" in value for value in warnings))

    def test_failed_validation_keeps_previous_published_pair(self) -> None:
        self.genbank()
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
''')
        first = prepare_organelles(self.config, validate=False)
        generation = first.final.resolve()
        original = first.ann_path.read_bytes()
        with patch("msspack.organelles.run_validation", side_effect=MSSPackError("validation failed")):
            with self.assertRaisesRegex(MSSPackError, "validation failed"):
                prepare_organelles(self.config)
        self.assertEqual(first.final.resolve(), generation)
        self.assertEqual(first.ann_path.read_bytes(), original)
        self.assertEqual(len(list((first.final.parent / ".msspack-work").iterdir())), 1)

    def test_gff_joined_negative_cds_uses_phase_without_moving_coordinates(self) -> None:
        (self.root / "org.fa").write_text(">ctg1\n" + "A" * 100 + "\n")
        (self.root / "org.gff").write_text(
            "ctg1\t.\tgene\t1\t100\t.\t-\t.\tID=g1;gene=abc\n"
            "ctg1\t.\tmRNA\t1\t100\t.\t-\t.\tID=t1;Parent=g1\n"
            "ctg1\t.\tCDS\t1\t8\t.\t-\t1\tID=c1;Parent=t1;product=test\n"
            "ctg1\t.\tCDS\t30\t40\t.\t-\t0\tID=c2;Parent=t1;product=test\n")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
fasta = "org.fa"
gff = "org.gff"
genetic_code = "1"
topology = { ctg1 = "linear" }
''')
        result = prepare_organelles(self.config, validate=False)
        self.assertIn("\tCDS\tcomplement(join(1..8,30..40))\t", result.ann_path.read_text())
        self.assertIn("codon_start\t1\n", result.ann_path.read_text())

    def test_gff_source_and_explicit_parent_survive_overlapping_genes(self) -> None:
        (self.root / "org.fa").write_text(">ctg1\nAAAAAA\n")
        gff = self.root / "org.gff"
        gff.write_text(
            "ctg1\t.\tsource\t1\t6\t.\t.\t.\tID=s;cultivar=Demo;organism=Fixture organism\n"
            "ctg1\t.\ttRNA\t1\t6\t.\t+\t.\tParent=g2;product=tRNA-Gly\n"
            "ctg1\t.\tgene\t1\t6\t.\t+\t.\tID=g1;Parent=s;locus_tag=Fix_first\n"
            "ctg1\t.\tgene\t1\t6\t.\t+\t.\tID=g2;Parent=s;locus_tag=Fix_second\n"
        )
        self.configure('[[organelles]]\nname="pt"\norganelle="plastid"\nfasta="org.fa"\n'
                       'gff="org.gff"\ngenetic_code="1"\ntopology={ctg1="linear"}')
        result = prepare_organelles(self.config, validate=False)
        self.assertIn("cultivar\tDemo\n", result.ann_path.read_text())
        audit = json.loads((result.final / "feature-audit.json").read_text())
        rna = next(row for row in audit if row["type"] == "tRNA")
        self.assertEqual(rna["output_qualifiers"]["locus_tag"], ["Fix_second"])
        gff.write_text(gff.read_text().replace("organism=Fixture organism", "organism=Other species"))
        with self.assertRaisesRegex(MSSPackError, "pt_ctg1/organism.*Fixture organism.*Other species"):
            prepare_organelles(self.config, validate=False)

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_partial_pack_and_organelle_retry_record_active_generations(self) -> None:
        gb = self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        first = run_pipeline(self.config, validate=False)
        previous = json.loads(first.manifest_path.read_text())["publications"]
        self.config.write_text(self.config.read_text().replace('strain = ""', 'strain = "new strain"'))
        original = gb.read_bytes()
        gb.write_text("")
        with self.assertRaisesRegex(MSSPackError, "Nuclear submission published.*previous organelle generation retained"):
            run_pipeline(self.config, validate=False)
        failed = json.loads(first.manifest_path.read_text())
        current = failed["publications"]
        self.assertEqual(failed["status"], "failed")
        self.assertEqual(current["nuclear"]["status"], "published")
        self.assertNotEqual(current["nuclear"]["generation"], previous["nuclear"]["generation"])
        self.assertEqual(current["organelles"]["status"], "failed")
        self.assertEqual(current["organelles"]["generation"], previous["organelles"]["generation"])
        gb.write_bytes(original)
        prepare_organelles(self.config, validate=False)
        retried = json.loads(first.manifest_path.read_text())["publications"]
        self.assertEqual(retried["nuclear"], current["nuclear"])
        self.assertEqual(retried["organelles"]["status"], "published")

    def test_gff_rejects_a_parent_on_another_record(self) -> None:
        (self.root / "org.fa").write_text(">a\nAAAAAA\n>b\nAAAAAA\n")
        (self.root / "org.gff").write_text(
            "a\t.\tgene\t1\t6\t.\t+\t.\tID=g\n"
            "b\t.\ttRNA\t1\t6\t.\t+\t.\tParent=g\n"
        )
        self.configure('[[organelles]]\nname="pt"\norganelle="plastid"\nfasta="org.fa"\n'
                       'gff="org.gff"\ngenetic_code="1"\ntopology={a="linear", b="linear"}')
        with self.assertRaisesRegex(MSSPackError, "parent on another sequence"):
            prepare_organelles(self.config, validate=False)

    def test_circular_join_rna_editing_and_partial_locations_are_preserved(self) -> None:
        path = self.genbank()
        record = SeqIO.read(path, "genbank")
        record.features = [SeqFeature(
            CompoundLocation([SimpleLocation(180, 200, strand=1),
                              SimpleLocation(BeforePosition(0), 10, strand=1)]),
            type="CDS", qualifiers={"exception": ["RNA editing"], "trans_splicing": [""],
                                    "product": ["test protein"], "transl_table": ["1"],
                                    "translation": ["MKKKKKKKKK"]})]
        SeqIO.write(record, path, "genbank")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
''')
        result = prepare_organelles(self.config, validate=False)
        self.assertIn("\tCDS\tjoin(181..200,<1..10)\t", result.ann_path.read_text())
        self.assertIn("exception\tRNA editing\n", result.ann_path.read_text())
        self.assertIn("trans_splicing\t\n", result.ann_path.read_text())
        self.assertIn("translation\tMKKKKKKKKK\n", result.ann_path.read_text())

    def test_invalid_configuration_and_stale_sequence_metadata_are_rejected(self) -> None:
        self.genbank()
        for text, message in [
            ('name="../unsafe"\norganelle="mitochondrion"\ngenbank="annotated.gb"', "organelle.name"),
            ('name="mt"\norganelle="wrong"\ngenbank="annotated.gb"', "organelle.organelle"),
            ('name="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"\nfasta="org.fa"', "either fasta"),
            ('name="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"\ngenetic_code="9999"', "genetic code"),
        ]:
            with self.subTest(text=text):
                self.configure("[[organelles]]\n" + text)
                with self.assertRaisesRegex(ConfigError, message):
                    load_config(self.config)
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
topology = { absent = "linear" }
''')
        with self.assertRaisesRegex(MSSPackError, "Unknown sequence ID"):
            prepare_organelles(self.config, validate=False)

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_run_keeps_nuclear_pair_compatible_and_links_organelle_report(self) -> None:
        self.genbank()
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
''')
        result = run_all(self.config, run_busco=False, validate=False)
        self.assertEqual(result.pipeline.ann_path.read_text(), (self.root / "expected.ann.txt").read_text())
        self.assertEqual(result.pipeline.fasta_path.read_text(), (self.root / "expected.fasta").read_text())
        self.assertIsNotNone(result.report)
        assert result.report is not None
        html = result.report.index_html.read_text()
        self.assertIn("../organelles/final/index.html", html.split("<main>")[1].split("</main>")[0])
        self.assertIn("Validation was not run.", html)
        self.assertIn("NOT RUN", html)
        manifest = json.loads(result.pipeline.manifest_path.read_text())
        self.assertTrue(manifest["organelles"]["enabled"])

    def test_duplicate_gene_names_at_distinct_loci_get_distinct_tags(self) -> None:
        path = self.genbank()
        record = SeqIO.read(path, "genbank")
        loc = SimpleLocation(100, 130, strand=1)
        record.features.extend([
            SeqFeature(loc, type="gene", qualifiers={"gene": ["abc"]}),
            SeqFeature(loc, type="CDS", qualifiers={"gene": ["abc"], "product": ["test protein"],
                                                   "transl_table": ["1"]}),
        ])
        SeqIO.write(record, path, "genbank")
        self.configure('''[[organelles]]
name = "pt"
organelle = "plastid:chloroplast"
genbank = "annotated.gb"
''')
        result = prepare_organelles(self.config, validate=False)
        tags = [line.split("\t")[4] for line in result.ann_path.read_text().splitlines()
                if line.split("\t")[3] == "locus_tag"]
        self.assertEqual(len(tags), 2)
        self.assertEqual(len(set(tags)), 2)

    def test_inherited_locus_tag_must_identify_a_unique_gene(self) -> None:
        path = self.genbank()
        record = SeqIO.read(path, "genbank")
        record.features[0].qualifiers["locus_tag"] = ["Fix_shared"]
        record.features.append(SeqFeature(
            SimpleLocation(100, 130, strand=1),
            type="gene",
            qualifiers={"gene": ["different"], "locus_tag": ["Fix_shared"]},
        ))
        SeqIO.write(record, path, "genbank")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
''')
        with self.assertRaisesRegex(MSSPackError, "Ambiguous organelle gene locus_tag: ctg1/Fix_shared"):
            prepare_organelles(self.config, validate=False)

    def test_nuclear_locus_tag_collision_prevents_publication(self) -> None:
        path = self.genbank()
        record = SeqIO.read(path, "genbank")
        for feature in record.features:
            feature.qualifiers["locus_tag"] = ["Fix_shared"]
        SeqIO.write(record, path, "genbank")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
''')
        nuclear = self.root / "nuclear.ann"
        nuclear.write_text("\tCDS\t1..30\tlocus_tag\tFix_shared\n")
        with self.assertRaisesRegex(MSSPackError, "Nuclear/organelle locus_tag collision"):
            prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear)
        self.assertFalse((load_config(self.config).output_dir / "organelles/final").exists())


if __name__ == "__main__":
    unittest.main()
