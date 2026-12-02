import hashlib
import json
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from xml.etree import ElementTree

from msspack.config import load_config
from msspack.config_models import OrganelleConfig
from msspack.organelle_maps import _features, _write_map
from msspack.organelle_plots import prepare_organelle_gene_flows, write_organelle_gene_flows
from msspack.utils import MSSPackError


class OrganellePlotTests(unittest.TestCase):
    def config(self, root):
        fixture = Path(__file__).parent / "fixtures/minimal_pack/config.toml"
        items = [OrganelleConfig("mt", "mitochondrion", genbank=str(root / "mt.gb")),
                 OrganelleConfig("pt", "plastid:chloroplast", genbank=str(root / "pt.gb"))]
        config = load_config(fixture)
        return replace(config, project=replace(config.project, output_dir=str(root)), organelles=items)

    def summary(self):
        return {"records": [
            {"entry": "mt_c1", "input_id": "c1", "organelle": "mitochondrion",
             "input_feature_counts": {"gene": 4, "CDS": 2, "tRNA": 1, "rRNA": 1, "exon": 8},
             "feature_counts": {"CDS": 2, "tRNA": 1, "rRNA": 1, "exon": 8}},
            {"entry": "mt_l2", "input_id": "l2", "organelle": "mitochondrion",
             "input_feature_counts": {"gene": 1, "CDS": 1}, "feature_counts": {"CDS": 1}},
            {"entry": "pt_c1", "input_id": "c1", "organelle": "plastid:chloroplast",
             "input_feature_counts": {"gene": 5, "CDS": 4, "rRNA": 1, "repeat_region": 2},
             "feature_counts": {"CDS": 4, "rRNA": 1, "repeat_region": 2}},
        ]}

    def test_groups_records_counts_features_once_and_reuses_unchanged_charts(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            config = self.config(root)
            summary = self.summary()
            summary["records"][0].update(topology="circular", length=100, completeness="unknown")
            final = root / "organelles/final"
            final.mkdir(parents=True)
            summary["inputs"] = []
            for item in config.organelles:
                path = Path(item.genbank)
                path.write_text("supplied external annotation " + item.name)
                summary["inputs"].append({"organelle": item.name, "path": str(path),
                                          "sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
            (final / "summary.json").write_text(json.dumps(summary))
            audit = [
                {"organelle": organelle, "source_record": source, "type": "CDS",
                 "location": location, "output_qualifiers": {"gene": [gene]}}
                for organelle, source, location, gene in [
                    ("mt", "c1", "1..20", "atp1"), ("mt", "c1", "complement(30..60)", "nad2"),
                    ("mt", "l2", "1..20", "cox1"),
                    ("pt", "c1", "1..20", "rbcL"), ("pt", "c1", "21..40", "matK"),
                    ("pt", "c1", "41..60", "psaA"), ("pt", "c1", "61..80", "psbA"),
                ]
            ]
            audit_path = final / "feature-audit.json"
            audit_path.write_text(json.dumps(audit))
            flows = prepare_organelle_gene_flows(config)
            self.assertEqual([row["name"] for row in flows], ["mt", "pt"])
            self.assertEqual(flows[0]["input_counts"], {"CDS": 3, "tRNA": 1, "rRNA": 1})
            self.assertEqual(flows[0]["total"], 5)
            self.assertEqual(flows[0]["entries"], ["mt_c1", "mt_l2"])
            svg = Path(flows[0]["svg"])
            self.assertIn("CDS/RNA feature counts", svg.read_text())
            self.assertNotIn("BUSCO", svg.read_text())
            self.assertTrue(Path(flows[1]["pdf"]).read_bytes().startswith(b"%PDF"))
            stamp = svg.stat().st_mtime_ns
            gene_map = Path(flows[0]["gene_maps"][0]["svg"])
            map_stamp = gene_map.stat().st_mtime_ns
            self.assertIn("atp1", gene_map.read_text())
            self.assertNotIn("Completeness", gene_map.read_text())
            prepare_organelle_gene_flows(config)
            self.assertEqual(svg.stat().st_mtime_ns, stamp)
            self.assertEqual(gene_map.stat().st_mtime_ns, map_stamp)
            audit[0]["output_qualifiers"]["gene"] = ["atp6"]
            audit_path.write_text(json.dumps(audit))
            prepare_organelle_gene_flows(config)
            self.assertIn("atp6", gene_map.read_text())
            Path(config.organelles[0].genbank).write_text("changed input")
            with self.assertRaisesRegex(MSSPackError, "inputs changed"):
                prepare_organelle_gene_flows(config)

    def test_source_only_has_no_invented_gene_flow(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            config = self.config(root)
            config.organelles = config.organelles[:1]
            summary = {"records": [{"entry": "mt_c1", "input_id": "c1", "organelle": "mitochondrion",
                                    "input_feature_counts": {}, "feature_counts": {}}]}
            flow = write_organelle_gene_flows(config, summary, root)[0]
            self.assertTrue(flow["source_only"])
            self.assertEqual(flow["gene_maps"], [])
            self.assertEqual(flow["total"], 0)
            text = (root / flow["svg"]).read_text()
            self.assertIn("No CDS/RNA annotation supplied", text)
            self.assertNotIn("Retained", text)
            self.assertFalse(Path(flow["svg"]).is_absolute())

    def test_conversion_mismatch_or_missing_group_is_not_hidden(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            config = self.config(root)
            summary = self.summary()
            summary["records"][0]["feature_counts"]["CDS"] = 1
            with self.assertRaisesRegex(MSSPackError, "counts differ"):
                write_organelle_gene_flows(config, summary, root)
            with self.assertRaisesRegex(MSSPackError, "No prepared organelle records"):
                write_organelle_gene_flows(config, {"records": []}, root)
            with self.assertRaisesRegex(MSSPackError, "results are missing"):
                prepare_organelle_gene_flows(config)

    def test_map_segments_preserve_origin_strands_and_partial_bounds(self):
        rows = [
            {"type": "CDS", "location": "join(95..100,1..3,complement(<31..42))",
             "output_qualifiers": {"gene": ["nad1"], "locus_tag": ["Example_mt1"]}},
            {"type": "gene", "location": "1..100", "output_qualifiers": {}},
            {"type": "repeat_region", "location": "complement(51..60)",
             "output_qualifiers": {"rpt_type": ["inverted"]}},
            {"type": "repeat_region", "location": "51..60", "output_qualifiers": {}},
        ]
        cds, ir = _features(rows, 100)
        self.assertEqual(cds.label, "nad1")
        self.assertEqual(cds.parts, ((94, 100, 1), (0, 3, 1), (30, 42, -1)))
        self.assertEqual(ir.kind, "Inverted repeat")
        self.assertEqual(ir.parts, ((50, 60, -1),))

    def test_map_italicizes_scientific_names_and_gene_symbols_only(self):
        rows = [
            {"type": kind, "location": "1..20", "output_qualifiers": qualifiers}
            for kind, qualifiers in [
                ("CDS", {"gene": ["rbcL"], "locus_tag": ["Example1"]}),
                ("tRNA", {"gene": ["trnK-UUU"]}), ("rRNA", {"gene": ["rrn16"]}),
                ("CDS", {"locus_tag": ["Example2"]}),
                ("CDS", {"gene": ["Example3"], "locus_tag": ["Example3"]}),
            ]
        ]
        with tempfile.TemporaryDirectory() as temp:
            svg, pdf = Path(temp) / "map.svg", Path(temp) / "map.pdf"
            _write_map(svg, pdf, title="Chloroplast gene map", organism="Byblis aquatica",
                       length=100, completeness="unknown", rows=rows)
            styles = {node.text: node.attrib["style"] for node in
                      ElementTree.parse(svg).iter("{http://www.w3.org/2000/svg}text")}
            for label in ("Byblis aquatica", "rbcL", "trnK-UUU", "rrn16"):
                self.assertIn("font-style: italic", styles[label])
            for label in ("Example2", "Example3", "CDS", "tRNA", "rRNA"):
                self.assertNotIn("italic", styles[label].lower())
            pdf_data = pdf.read_bytes()
            self.assertRegex(pdf_data, rb"/MediaBox\s*\[\s*0\s+0\s+518\.4\s+[\d.]+\s*\]")
            self.assertIn(b"/FontFile2", pdf_data)
            self.assertIn(b"BitstreamVeraSans-Oblique", pdf_data)


if __name__ == "__main__":
    unittest.main()
