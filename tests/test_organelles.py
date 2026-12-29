from __future__ import annotations

import csv
import gzip
import io
import json
import shutil
import tempfile
import tomllib
import unittest
from contextlib import nullcontext, redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch
from urllib.parse import quote

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import BeforePosition, CompoundLocation, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from fixture_reviews import include_fixture_variants
from msspack import config as config_module
from msspack import output_state
from msspack.cli import main
from msspack.config import ConfigError, load_config
from msspack.organelles import _write_report, load_organelle_records, prepare_organelles
from msspack.pipeline import run_pipeline
from msspack.report import run_html_report
from msspack.submission_exceptions import ReviewContext
from msspack.utils import MSSPackError
from msspack.workflow import run_all


class OrganelleTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        source = Path(__file__).parent / "fixtures" / "minimal_pack"
        shutil.copytree(source, self.root, dirs_exist_ok=True)
        include_fixture_variants(self.root)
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
        self.assertEqual(summary["submission_review_warning_count"], 3)
        review = (result.final / "submission-review.tsv").read_text()
        self.assertIn("short_cds\tmt_ctg1", review)
        self.assertIn("short_cds\tpt_ctg1", review)
        self.assertIn("inconsistent_genome_coverage\tpt_ctg1\tST_COMMENT", review)
        self.assertIn("Genome Coverage is '80x', compared with 'Unknown' at mt_ctg1", review)
        self.assertNotIn("inconsistent_assembly_method", review)
        self.assertNotIn("Assembly Method", review)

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

    def test_review_workspace_cannot_redirect_candidates_into_the_active_generation(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        result = prepare_organelles(self.config, validate=False)
        active = result.final.resolve()
        before = set(active.iterdir())
        workspace = result.final.parent / ".msspack-work"
        workspace.rmdir()
        workspace.symlink_to(active, target_is_directory=True)
        with self.assertRaisesRegex(MSSPackError, "symlink"):
            prepare_organelles(self.config, validate=False)
        self.assertEqual(active, result.final.resolve())
        self.assertEqual(set(active.iterdir()), before)

    def test_completed_organelle_review_survives_discovery_and_publication_failure(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        previous = prepare_organelles(self.config, validate=False)
        active = previous.final.resolve()
        before = {path.name: path.read_bytes() for path in active.iterdir()}
        self.config.write_text(self.config.read_text().replace(
            "validate_with_parser = false", "validate_with_parser = true",
        ))
        for step, flags in (("validation.require_installed", []), ("organelles.publish_submission", ["--no-validate"])):
            with (
                self.subTest(step=step),
                patch(f"msspack.{step}", side_effect=MSSPackError("injected failure")) as fail,
                redirect_stderr(io.StringIO()) as stderr,
                redirect_stdout(io.StringIO()) as stdout,
            ):
                self.assertEqual(main(["organelles", "--config", str(self.config), *flags]), 1)
                fail.assert_called_once()
                self.assertEqual(stdout.getvalue(), "")
                message = stderr.getvalue()
                self.assertIn("injected failure", message)
                candidates = (previous.final.parent / ".msspack-work").glob("candidate-*/submission-review.tsv")
                [report] = [path for path in candidates if str(path) in message]
                audit = report.with_name("submission-decisions.toml")
                self.assertIn(str(audit), message)
                self.assertEqual(report.read_bytes(), before[report.name])
                self.assertEqual(audit.read_bytes(), before[audit.name])
                count = len(tomllib.loads(audit.read_text())["approvals"])
                self.assertGreater(count, 0)
                self.assertIn(f"{count} approved, 0 unresolved", message)
                self.assertEqual(previous.final.resolve(), active)
                self.assertEqual({path.name: path.read_bytes() for path in active.iterdir()}, before)

    def test_unmeasurable_unknown_gap_keeps_previous_organelle_pair_without_tools(self) -> None:
        path = self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        previous = prepare_organelles(self.config, validate=False)
        generation = previous.final.resolve()
        record = SeqIO.read(path, "genbank")
        record.features = [SeqFeature(
            SimpleLocation(BeforePosition(100), 120, strand=1), type="assembly_gap",
            qualifiers={"estimated_length": ["unknown"]},
        )]
        SeqIO.write(record, path, "genbank")
        # Render the fuzzy GenBank location normally. Simulate malformed renderer output
        # for spans that Biopython cannot represent in a SimpleLocation.
        for location in ("<101..120", "", "120..101"):
            render = (nullcontext() if location.startswith("<")
                      else patch("msspack.organelles._location", return_value=location))
            with self.subTest(location=location), render, patch("msspack.organelles.run_validation") as tools:
                with self.assertRaisesRegex(MSSPackError, "1 error .*invalid_assembly_gap_location") as blocked:
                    prepare_organelles(self.config, validate=False)
                tools.assert_not_called()
                self.assertEqual(previous.final.resolve(), generation)
                reports = (previous.final.parent / ".msspack-work").glob("*/submission-review.tsv")
                [report] = [p for p in reports if str(p) in str(blocked.exception)]
                self.assertIn(f"\tassembly_gap\t\t{location}\t", report.read_text())
                self.assertIn("cannot approve", report.with_name("submission-decisions.toml").read_text())

    def test_unavailable_companion_records_failed_attempt_and_keeps_publications(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        out = run_pipeline(self.config, validate=False)
        companion = self.root / "companion.ann"
        for empty in (False, True):
            companion.write_bytes(out.ann_path.read_bytes())
            previous = prepare_organelles(self.config, validate=False, nuclear_annotation=companion)
            active = previous.final.resolve()
            before = {p.name: p.read_bytes() for p in active.iterdir()}
            publications = json.loads(out.manifest_path.read_text())["publications"]
            self.assertEqual(publications["organelles"]["status"], "published")
            if empty:
                companion.write_bytes(b"")
            else:
                companion.unlink()
            with self.subTest(empty=empty), patch("msspack.organelles.load_organelle_records") as load:
                with self.assertRaisesRegex(MSSPackError, "Missing or empty.*companion.ann"):
                    prepare_organelles(self.config, validate=False, nuclear_annotation=companion)
                load.assert_not_called()
                current = json.loads(out.manifest_path.read_text())["publications"]
                self.assertEqual(current["organelles"], publications["organelles"] | {"status": "failed"})
                self.assertEqual(current["nuclear"], publications["nuclear"])
                self.assertEqual(previous.final.resolve(), active)
                self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)

    def test_standalone_bindings_precede_config_and_record_loading(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        nuclear = self.root / "expected.ann.txt"
        previous = prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear)
        active = previous.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        approved = tomllib.loads((self.root / "review.toml").read_text())["approvals"]
        supplied = {}
        load = config_module._load_config

        def add_approvals(path):
            supplied.update(approved)
            return load(path)

        def change_companion(*args, **kwargs):
            nuclear.write_bytes(nuclear.read_bytes().replace(b"codon_start\t1", b"codon_start\t4"))
            return load_organelle_records(*args, **kwargs)

        for target, change, diagnostic in (
            ("config._load_config", add_approvals, "exceptions changed"),
            ("organelles.load_organelle_records", change_companion, "review input changed.*expected.ann.txt"),
        ):
            supplied.clear()
            with (
                self.subTest(target=target),
                patch(f"msspack.{target}", side_effect=change) as called,
                patch("msspack.organelles.run_validation", side_effect=AssertionError("started validation")) as tools,
                self.assertRaisesRegex(MSSPackError, diagnostic),
            ):
                prepare_organelles(self.config, nuclear_annotation=nuclear, review_exceptions=supplied)
            called.assert_called_once()
            tools.assert_not_called()
            self.assertEqual(previous.final.resolve(), active)
            self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)

    def test_combined_companion_keeps_nuclear_review_digest_during_record_load(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        out = run_pipeline(self.config, validate=False)
        organelles = out.root / "organelles/final"
        active = organelles.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        original = out.ann_path.read_bytes()
        invalid = original.replace(b"codon_start\t1", b"codon_start\t4")
        self.assertNotEqual(invalid, original)

        def change_companion(*args, **kwargs):
            out.ann_path.write_bytes(invalid)
            return load_organelle_records(*args, **kwargs)

        for build, options in ((run_pipeline, {}), (run_all, {"run_busco": False})):
            with (
                self.subTest(build=build.__name__),
                patch("msspack.organelles.load_organelle_records", side_effect=change_companion) as load,
                patch("msspack.organelles.run_validation", side_effect=AssertionError("started validation")) as tools,
                self.assertRaisesRegex(MSSPackError, "previous organelle generation retained.*review input changed"),
            ):
                build(self.config, validate=True, review_exceptions={}, **options)
            load.assert_called_once()
            tools.assert_not_called()
            self.assertEqual(out.ann_path.read_bytes(), invalid)
            self.assertEqual(organelles.resolve(), active)
            self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)
            publications = json.loads(out.manifest_path.read_text())["publications"]
            self.assertEqual(publications["nuclear"]["status"], "published")
            self.assertEqual(publications["organelles"]["status"], "failed")
        run_pipeline(self.config, validate=False, review_exceptions={})
        self.assertEqual(out.ann_path.read_bytes(), original)
        self.assertIn("(pending)", (organelles / "submission-decisions.toml").read_text())

    def test_fresh_generation_must_contain_the_reviewed_bytes(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        previous = prepare_organelles(self.config, validate=False)
        active = previous.final.resolve()
        before = {p.name: p.read_bytes() for p in active.iterdir()}
        signatures = output_state._source_signatures
        copy = shutil.copy2

        def replace_during_call(files, function, *args):
            path = next(p for p in files if p.name == name)
            original = path.read_bytes()
            path.write_bytes(original + b"altered\n")
            try:
                return function(*args)
            finally:
                path.write_bytes(original)

        def substitute(files):
            return replace_during_call(files, signatures, files)

        def copy_changed(source, target):
            if source.name == name:
                return replace_during_call([source], copy, source, target)
            return copy(source, target)

        for name in (previous.ann_path.name, previous.fasta_path.name, "submission-review.tsv",
                     "submission-decisions.toml"):
            with (
                self.subTest(name=name),
                patch("msspack.output_state._source_signatures", side_effect=substitute),
                patch("msspack.output_state.shutil.copy2", side_effect=copy_changed),
                self.assertRaisesRegex(MSSPackError, f"changed.*{name}"),
            ):
                prepare_organelles(self.config, validate=False, review_exceptions={})
            self.assertEqual(previous.final.resolve(), active)
            self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, before)

    def test_companion_streams_must_match_the_nuclear_fingerprint(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        nuclear = (self.root / "expected.ann.txt").resolve()
        previous = prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear)
        generation = previous.final.resolve()
        alternate = self.root / "other.ann"
        alternate.write_text(nuclear.read_text().replace("10x", "15x"))
        self.assertNotEqual(alternate.read_bytes(), nuclear.read_bytes())
        original_open = Path.open
        for read in (1, 2):
            attempts = []

            def change_companion(path, *args, read=read, attempts=attempts, **kwargs):
                if path == nuclear and kwargs.get("buffering") == 0:
                    attempts.append(path)
                    if len(attempts) == read:
                        path = alternate
                return original_open(path, *args, **kwargs)

            with (
                self.subTest(read=read),
                patch.object(Path, "open", change_companion),
                patch("msspack.organelles.run_validation") as official,
                self.assertRaisesRegex(MSSPackError, "review input changed.*expected.ann.txt"),
            ):
                prepare_organelles(self.config, nuclear_annotation=nuclear)
            official.assert_not_called()
            self.assertEqual(len(attempts), read)
            self.assertEqual(previous.final.resolve(), generation)

    def test_companion_changed_during_copy_cannot_publish_organelle_decisions(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        previous = prepare_organelles(self.config, validate=False)
        generation = previous.final.resolve()
        nuclear = self.root / "nuclear.ann"
        original = self.root / "expected.ann.txt"
        changed = self.root / "changed.ann"
        changed.write_text(original.read_text().replace("10x", "15x"))
        copy = shutil.copy2

        def change_companion(source, target):
            result = copy(source, target)
            if target.name == "submission-decisions.toml":
                if nuclear.is_symlink():
                    nuclear.unlink()
                    nuclear.symlink_to(changed)
                else:
                    nuclear.write_bytes(changed.read_bytes())
            return result

        for symlink in (False, True):
            with self.subTest(symlink=symlink), patch("msspack.output_state.shutil.copy2", side_effect=change_companion):
                if symlink:
                    nuclear.symlink_to(original)
                else:
                    nuclear.write_bytes(original.read_bytes())
                with self.assertRaisesRegex(MSSPackError, "review input changed.*nuclear.ann"):
                    prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear)
                self.assertEqual(previous.final.resolve(), generation)
                self.assertNotIn("companion_", (previous.final / "submission-review.tsv").read_text())
                nuclear.unlink()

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
    def test_gzip_pack_publishes_both_pairs_until_standalone_organelle_rebuild(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        out = run_pipeline(self.config, validate=False, gzip=True)
        manifest = json.loads(out.manifest_path.read_text())
        organelles = manifest["organelles"]
        self.assertEqual(len(out.gzip_paths), 4)
        html = run_html_report(self.config).index_html.read_text()
        for key in ("annotation", "fasta"):
            plain = Path(organelles[key])
            copy = Path(organelles[key + "_gz"])
            self.assertIn(copy, out.gzip_paths)
            self.assertEqual(copy.name, plain.name + ".gz")
            self.assertEqual(gzip.decompress(copy.read_bytes()), plain.read_bytes())
            self.assertIn(f"../organelles/final/{copy.name}", html)
        final = out.root / "organelles/final"
        self.assertTrue((final / "submission-review.tsv").is_file())
        self.assertTrue((final / "submission-decisions.toml").is_file())
        prepare_organelles(self.config, validate=False)
        self.assertFalse(list(final.glob("*.gz")))
        updated = json.loads(out.manifest_path.read_text())
        self.assertNotIn("annotation_gz", updated["organelles"])
        self.assertNotIn("fasta_gz", updated["organelles"])
        self.assertEqual(updated["outputs"], manifest["outputs"])
        self.assertCountEqual(out.final.glob("*.gz"), out.gzip_paths[:2])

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

    def test_incomplete_nuclear_metadata_cannot_publish_a_partial_comparison(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        previous = prepare_organelles(self.config, validate=False)
        published = previous.final.resolve()
        review = (previous.final / "submission-review.tsv").read_bytes()
        nuclear = self.root / "nuclear.ann"
        valid = "first\tsource\t1..2000\n"
        for body, code in (
            (valid + "second\tsource\t1..500\n\tsource\t501..1000\tstrain\tDifferent\n", "unreviewed_source"),
            ("COMMON\tDATATYPE\t\ttype\tWGS\n" + valid + "second\tsource\t1..>1000\n", "unreviewed_source"),
            (valid + "second\tgene\t1..100\n", "empty_submission"),
            (valid + "second\tsource\t1..900\tstrain \tDifferent\n", "ambiguous_annotation_row"),
            (valid + "\t\t\tisolate\tA\n\t\t\tisolate\tB\n", "ambiguous_metadata"),
            ("COMMON\tDATE\t\thold_date\t20320101\n\tDATE\t\thold_date\t20330101\n" + valid, "invalid_hold_date"),
        ):
            with self.subTest(body=body):
                nuclear.write_text(body)
                with self.assertRaisesRegex(MSSPackError, code) as error:
                    prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear)
                self.assertIn(str(nuclear), str(error.exception))
                self.assertEqual(previous.final.resolve(), published)
                self.assertEqual((previous.final / "submission-review.tsv").read_bytes(), review)

    def test_explicit_nuclear_metadata_only_and_no_implicit_file_search(self) -> None:
        self.genbank()
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
''')
        nuclear = self.root / "nuclear.ann"
        nuclear.write_text(
            "COMMON\tDATE\t\thold_date\t20320601\n"
            "\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"
            "\t\t\tAssembly Name\tAnother assembly\n"
            "\t\t\tGenome Coverage\t25x\n"
            "\t\t\tSequencing Technology\tOther technology\n"
            "nuc\tsource\t1..900\tstrain\tS2\n"
            "\t\t\tisolate\tI2\n"
            "\tCDS\t1..30\tlocus_tag\tNuclear_short\n"
        )
        artifacts = prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear)
        review = (artifacts.final / "submission-review.tsv").read_text()
        for name in ("assembly_name", "genome_coverage", "sequencing_technology",
                     "isolate", "strain", "hold_date"):
            self.assertIn(f"companion_{name}_mismatch\t", review)
        self.assertIn("Another assembly", review)
        self.assertIn("short_cds\tmt_ctg1", review)
        self.assertNotIn("Nuclear_short", review)
        self.assertEqual(json.loads(artifacts.summary_path.read_text())["submission_review_warning_count"],
                         len(review.splitlines()) - 1)
        published = artifacts.final.resolve()
        # The metadata and the organelle ANN are unchanged, but the companion bytes differ.
        nuclear.write_text(nuclear.read_text().replace("Nuclear_short", "Other_short"))
        audit = "submission-decisions.toml"
        old = tomllib.loads((published / audit).read_text())["approvals"]
        self.assertTrue(all(old.values()))
        with patch("msspack.organelles.run_validation") as official, redirect_stderr(io.StringIO()) as err:
            prepare_organelles(self.config, nuclear_annotation=nuclear)
            official.assert_called_once()
        self.assertRegex(err.getvalue(), "0 approved, 7 unresolved.*companion_assembly_name_mismatch=1")
        self.assertNotEqual(artifacts.final.resolve(), published)
        new = tomllib.loads((artifacts.final / audit).read_text())["approvals"]
        self.assertTrue(old.keys().isdisjoint(new))
        self.assertEqual(list(new.values()), [""] * 7)
        self.assertEqual((artifacts.final / "submission-review.tsv").read_text(), review)
        standalone = prepare_organelles(self.config, validate=False)
        self.assertNotIn("companion_", (standalone.final / "submission-review.tsv").read_text())

    def test_large_companion_coverage_finding_preserves_exact_decision(self) -> None:
        (self.root / "org.fa").write_text(">C\nACGTACGT\n")
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
fasta = "org.fa"
topology = { C = "linear" }
[organelles.st_comment]
assembly_method = "Assembler"
assembly_name = "Fixture_1.0"
genome_coverage = "30x"
sequencing_technology = "Illumina"
''')
        nuclear = self.root / "nuclear.ann"
        depths = {f"contig{i:06d}": f"{1 + i / 100:.2f}x" for i in range(7000)}
        nuclear.write_text(
            "COMMON\tDATE\t\thold_date\t20271231\n"
            "\tST_COMMENT\t\ttagset_id\tGenome-Assembly-Data\n"
            "\t\t\tAssembly Name\tFixture_1.0\n\t\t\tSequencing Technology\tIllumina\n"
            + "".join(f"{entry}\tsource\t1..2000\tisolate\tIso1\n\tST_COMMENT\t\tGenome Coverage\t{depth}\n"
                      for entry, depth in depths.items())
        )
        limit = csv.field_size_limit()
        code = "companion_genome_coverage_mismatch"
        with redirect_stderr(io.StringIO()) as err:
            pending = prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear)
        self.assertRegex(err.getvalue(), f"0 errors, 1 warning .*0 approved, 1 unresolved.*{code}=1")
        self.assertEqual(csv.field_size_limit(), limit)
        attempt = pending.final.resolve()
        self.assertIn("0 approved, 1 unresolved", pending.report_path.read_text())
        summary = json.loads(pending.summary_path.read_text())
        self.assertTrue(summary["review_required"])
        self.assertIn("0 approved, 1 unresolved", " ".join(summary["warnings"]))
        report = (attempt / "submission-review.tsv").read_text()
        header, finding = report.splitlines()
        self.assertEqual(len(header.split("\t")), 6)
        examples = ", ".join(f"{entry}='{depth}'" for entry, depth in depths.items())
        detail = f"Genome Coverage differs between primary (mt_C='30x') and companion ({examples})"
        row = [code, "contig000000", "ST_COMMENT", "", "", detail]
        self.assertEqual(finding.split("\t"), row)
        candidate = ReviewContext(attempt / "Fix.organelles.ann.txt", attempt / "Fix.organelles.fasta",
                                  companion=nuclear)
        key = candidate.finding_id(2, row)
        audit = attempt / "submission-decisions.toml"
        self.assertEqual(tomllib.loads(audit.read_text())["approvals"], {key: ""})
        approvals = {key: "Synthetic contigs deliberately have distinct coverage values."}
        with redirect_stderr(io.StringIO()) as stderr:
            result = prepare_organelles(self.config, validate=False, nuclear_annotation=nuclear,
                                        review_exceptions=approvals)
        self.assertEqual(csv.field_size_limit(), limit)
        self.assertIn("1 warning (1 approved, 0 unresolved)", stderr.getvalue())
        self.assertEqual(json.loads(result.summary_path.read_text())["submission_review_warning_count"], 1)
        self.assertEqual((result.final / "submission-review.tsv").read_text(), report)
        self.assertEqual(tomllib.loads((result.final / audit.name).read_text())["approvals"], approvals)

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_combined_build_uses_one_approval_snapshot_through_organelle_loading(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        approved = tomllib.loads((self.root / "review.toml").read_text())["approvals"]
        first = run_pipeline(self.config, validate=False, review_exceptions=approved)
        organelles = first.root / "organelles/final"
        active = organelles.resolve()
        audit = "submission-decisions.toml"
        before = (active / audit).read_bytes()
        self.assertEqual(before.count(b"(approved)"), 4)
        supplied = approved.copy()

        def change_during_load(*args, **kwargs):
            if supplied:
                supplied.clear()
            else:
                supplied.update(approved)
            return load_organelle_records(*args, **kwargs)

        for status in ("approved", "pending"):
            with (
                self.subTest(nuclear=status),
                patch("msspack.organelles.load_organelle_records", side_effect=change_during_load) as load,
                patch("msspack.organelles.run_validation") as official,
            ):
                with self.assertRaisesRegex(MSSPackError, "Nuclear submission published.*exceptions changed"):
                    run_pipeline(self.config, validate=False, review_exceptions=supplied)
                load.assert_called_once()
                official.assert_not_called()
                self.assertEqual((first.final / audit).read_text().count(f"({status})"), 3)
                self.assertEqual(organelles.resolve(), active)
                self.assertEqual((active / audit).read_bytes(), before)
                publications = json.loads(first.manifest_path.read_text())["publications"]
                self.assertEqual(publications["nuclear"]["status"], "published")
                self.assertEqual(publications["organelles"]["status"], "failed")
        run_pipeline(self.config, validate=False, review_exceptions=supplied)
        self.assertEqual((organelles / audit).read_bytes(), before)

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_combined_mismatch_publishes_pending_organelle_decisions_independently(self) -> None:
        self.genbank()
        self.configure('[[organelles]]\nname="mt"\norganelle="mitochondrion"\ngenbank="annotated.gb"')
        approved = self.root / "review.toml"
        original = approved.read_bytes()
        previous = prepare_organelles(self.config, validate=False)
        generation = previous.final.resolve()
        # Only the baseline nuclear decisions have been supplied for this attempt.
        nuclear_only = Path(__file__).parent / "fixtures/minimal_pack/review.toml"
        with redirect_stderr(io.StringIO()) as stderr:
            result = run_pipeline(self.config, validate=False,
                                  review_exceptions=tomllib.loads(nuclear_only.read_text())["approvals"])
        self.assertIn("3 approved, 0 unresolved", stderr.getvalue())
        self.assertRegex(stderr.getvalue(), "0 approved, 4 unresolved.*companion_genome_coverage_mismatch=1")
        self.assertNotEqual(previous.final.resolve(), generation)
        self.assertEqual(json.loads(result.manifest_path.read_text())["publications"]["organelles"]["status"], "published")
        attempt = previous.final.resolve()
        report = (attempt / "submission-review.tsv").read_bytes()
        self.assertIn(b"companion_assembly_name_mismatch", report)
        self.assertNotIn(b"short_wgs_entry", report)
        audit = "submission-decisions.toml"
        pending = tomllib.loads((attempt / audit).read_text())["approvals"]
        self.assertEqual(list(pending.values()), [""] * 4)
        nuclear = result.ann_path
        with (patch("sys.stdin", io.StringIO("[approvals]\n")), redirect_stderr(io.StringIO()) as stderr,
              redirect_stdout(io.StringIO()) as stdout):
            self.assertEqual(main([
                "organelles", "--config", str(self.config), "--no-validate",
                "--nuclear-annotation", str(nuclear), "--review-exceptions-stdin",
            ]), 0)
        self.assertEqual(len(stdout.getvalue().splitlines()), 4)
        self.assertIn("0 approved, 4 unresolved", stderr.getvalue())
        for path in (previous.final / audit, previous.final / "submission-review.tsv"):
            self.assertIn(str(path), stderr.getvalue())
            self.assertEqual(path.read_bytes(), (attempt / path.name).read_bytes())
        with (
            patch("sys.stdin", io.StringIO(approved.read_text())), redirect_stderr(io.StringIO()) as stderr,
            redirect_stdout(io.StringIO()) as stdout,
        ):
            self.assertEqual(main([
                "organelles", "--config", str(self.config), "--no-validate",
                "--nuclear-annotation", str(nuclear), "--review-exceptions-stdin",
            ]), 0)
        self.assertEqual(len(stdout.getvalue().splitlines()), 4)
        self.assertIn("4 approved", stderr.getvalue())
        self.assertEqual((previous.final / "submission-review.tsv").read_bytes(), report)
        self.assertTrue(all(tomllib.loads((previous.final / audit).read_text())["approvals"].values()))
        for path in (previous.ann_path, previous.fasta_path):
            self.assertEqual(path.read_bytes(), (attempt / path.name).read_bytes())
        self.assertEqual(approved.read_bytes(), original)

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_combined_review_uses_published_nuclear_ann_and_retains_failed_target(self) -> None:
        path = self.genbank()
        self.configure('''[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "annotated.gb"
[organelles.st_comment]
assembly_method = "Assembler"
assembly_name = "Fixture_1.0"
genome_coverage = "20x"
sequencing_technology = "Illumina"
''')
        first = run_pipeline(self.config, validate=False)
        organelles = first.root / "organelles/final"
        generation = organelles.resolve()
        review = (organelles / "submission-review.tsv").read_text()
        self.assertIn("companion_genome_coverage_mismatch", review)
        self.assertIn("10x", review)
        self.assertNotIn("short_wgs_entry", review)
        self.assertNotIn("companion_assembly_name_mismatch", review)
        nuclear = first.final.resolve()
        self.config.write_text(self.config.read_text().replace('"10x"', '"15x"'))
        record = SeqIO.read(path, "genbank")
        record.features.append(SeqFeature(SimpleLocation(100, 120, strand=-1), type="assembly_gap",
                                          qualifiers={"estimated_length": ["known"]}))
        SeqIO.write(record, path, "genbank")
        with self.assertRaisesRegex(MSSPackError, "Nuclear submission published.*invalid_assembly_gap_location"):
            run_pipeline(self.config, validate=False)
        self.assertNotEqual(first.final.resolve(), nuclear)
        self.assertIn("15x", first.ann_path.read_text())
        self.assertEqual(organelles.resolve(), generation)
        self.assertEqual((organelles / "submission-review.tsv").read_text(), review)
        reports = list((organelles.parent / ".msspack-work").glob("*/submission-review.tsv"))
        self.assertEqual(len(reports), 1)
        self.assertIn("invalid_assembly_gap_location", reports[0].read_text())
        self.assertIn("15x", reports[0].read_text())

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
