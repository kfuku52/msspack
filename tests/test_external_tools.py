import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from msspack.busco import BuscoSummary, _write_summary_json, run_busco_comparison
from msspack.ddbj_tools import install_component, run_parser, run_transchecker
from msspack.mss_converter import ConversionOptions, convert_gff_to_mss
from msspack.organelles import prepare_organelles
from msspack.utils import MSSPackError


def _validation_fixture(base: Path) -> tuple[Path, Path]:
    fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
    annotation = base / "official.ann.txt"
    annotation.write_text(
        (fixture / "expected.ann.txt")
        .read_text(encoding="utf-8")
        .replace("source\t1..9", "source\t1..120")
        .replace("\tCDS\t1..9", "\tCDS\t1..120"),
        encoding="utf-8",
    )
    sequence = "ATG" + "AAA" * 38 + "TAA"
    fasta = base / "official.fasta"
    fasta.write_text(f">ctg1\n{sequence}\n//\n", encoding="utf-8")
    return annotation, fasta


@unittest.skipUnless(
    os.environ.get("MSSPACK_RUN_DDBJ_EXTERNAL") == "1",
    "set MSSPACK_RUN_DDBJ_EXTERNAL=1 to run official DDBJ tools",
)
class ExternalDdbjTests(unittest.TestCase):
    def test_official_tools_accept_separate_organelle_misc_pair(self) -> None:
        from Bio import SeqIO
        from Bio.Seq import Seq
        from Bio.SeqFeature import SeqFeature, SimpleLocation
        from Bio.SeqRecord import SeqRecord

        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
            cache = base / "cache"
            install_component("parser", cache_dir=cache)
            install_component("transchecker", cache_dir=cache)
            config_text = (fixture / "config.toml").read_text().replace(
                "validate_with_parser = false", "validate_with_parser = true",
            ).replace("validate_with_transchecker = false", "validate_with_transchecker = true")
            config_text = config_text.replace("[tools]", f'[tools]\ncache_dir = "{cache.as_posix()}"')
            for name, topology, organelle in (("mt", "circular", "mitochondrion"),
                                               ("pt", "linear", "plastid:chloroplast")):
                record = SeqRecord(Seq("ATG" + "AAA" * 38 + "TAA"), id="ctg1")
                record.annotations.update(molecule_type="DNA", topology=topology)
                location = SimpleLocation(0, len(record), strand=1)
                record.features = [
                    SeqFeature(location, type="gene", qualifiers={"gene": ["test"]}),
                    SeqFeature(location, type="CDS", qualifiers={"gene": ["test"],
                               "product": ["hypothetical protein"], "transl_table": ["1"]}),
                ]
                records = [record]
                if name == "mt":
                    edited = SeqRecord(Seq("ACG" + "AAA" * 38 + "TAA"), id="edited")
                    edited.annotations.update(molecule_type="DNA", topology=topology)
                    edited.features = [SeqFeature(location, type="CDS", qualifiers={
                        "gene": ["edited"], "product": ["hypothetical protein"],
                        "transl_table": ["1"], "exception": ["RNA editing"],
                        "translation": ["M" + "K" * 38],
                    })]
                    records.append(edited)
                SeqIO.write(records, base / f"{name}.gb", "genbank")
                config_text += (f'\n[[organelles]]\nname="{name}"\norganelle="{organelle}"\n'
                                f'genbank="{name}.gb"\ncompleteness={{ctg1="complete"}}\n')
            config = base / "config.toml"
            config.write_text(config_text)
            artifacts = prepare_organelles(config)
            from msspack.validation import load_validation_summary
            summary = load_validation_summary(artifacts.final / "ddbj-validation-summary.json")
            assert summary is not None
            self.assertEqual(summary.status, "passed")
            self.assertTrue(all(check.warning_count == 0 for check in summary.checks))
            self.assertEqual(summary.checks[1].record_counts, {
                "annotation_cds": 3, "aa_fasta": 2, "nuc_fasta": 2,
                "exception_cds": 1, "expected_translated_cds": 2,
            })

    def test_official_parser_and_transchecker_accept_fixture(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            annotation, fasta = _validation_fixture(base)
            parser = install_component("parser", cache_dir=base / "cache")
            transchecker = install_component("transchecker", cache_dir=base / "cache")

            try:
                run_parser(
                    parser,
                    ann_path=annotation,
                    fasta_path=fasta,
                    heap="1G",
                    java_cmd="java",
                    log_path=base / "parser.log",
                )
            except MSSPackError as exc:
                self.fail(f"{exc}\n{(base / 'parser.log').read_text(encoding='utf-8')}")
            run_transchecker(
                transchecker,
                ann_path=annotation,
                fasta_path=fasta,
                aa_out=base / "transchecker.aa.fasta",
                nuc_out=base / "transchecker.nuc.fasta",
                heap="1G",
                java_cmd="java",
                log_path=base / "transchecker.log",
            )

            self.assertIn("jParser (Ver. 6.80) finished", (base / "parser.log").read_text())
            self.assertTrue((base / "transchecker.aa.fasta").exists())
            self.assertTrue((base / "transchecker.nuc.fasta").exists())

    def test_official_parser_accepts_mixed_feature_conversion(self) -> None:
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            fasta = base / "mixed.fasta"
            gff = base / "mixed.gff3"
            products = base / "products.tsv"
            body = base / "mixed.body.txt"
            annotation = base / "mixed.ann.txt"
            fasta.write_text(">ctg1\n" + "A" * 400 + "\n", encoding="utf-8")
            gff.write_text(
                "\n".join(
                    [
                        "##gff-version 3",
                        "ctg1\tsrc\tgene\t1\t90\t.\t+\t.\tID=g1",
                        "ctg1\tsrc\tmRNA\t1\t90\t.\t+\t.\tID=tx1;Parent=g1;Dbxref=GeneID:123,RefSeq:NM_001",
                        "ctg1\tsrc\texon\t1\t90\t.\t+\t.\tID=ex1;Parent=tx1",
                        "ctg1\tsrc\tfive_prime_UTR\t1\t9\t.\t+\t.\tID=utr1;Parent=tx1",
                        "ctg1\tsrc\tCDS\t10\t90\t.\t+\t0\tID=cds1;Parent=tx1",
                        "ctg1\tsrc\tgene\t100\t130\t.\t+\t.\tID=g2",
                        "ctg1\tsrc\tmiRNA\t100\t130\t.\t+\t.\tID=mir1;Parent=g2;Name=mir-test",
                        "ctg1\tsrc\tgene\t140\t170\t.\t-\t.\tID=g3",
                        "ctg1\tsrc\trRNA\t140\t170\t.\t-\t.\tID=rrna1;Parent=g3;Type=16S",
                        "ctg1\tsrc\tgene\t180\t210\t.\t+\t.\tID=g4",
                        "ctg1\tsrc\ttRNA\t180\t210\t.\t+\t.\tID=trna1;Parent=g4;Name=tRNA-Lys",
                        "ctg1\tsrc\tpseudogene\t220\t250\t.\t+\t.\tID=pg1;Name=abcP;pseudogene=processed",
                        "ctg1\tsrc\trepeat_region\t260\t280\t.\t+\t.\tID=rep1;rpt_type=tandem",
                        "ctg1\tsrc\tpromoter\t281\t290\t.\t+\t.\tID=prom1",
                        "ctg1\tsrc\ttransposable_element\t291\t320\t.\t+\t.\tID=te1;Name=TestTE",
                        "ctg1\tsrc\tnew_SO_feature\t321\t330\t.\t+\t.\tID=new1;Note=novel%20region",
                        "",
                    ]
                ),
                encoding="utf-8",
            )
            products.write_text(
                "ID\tDescription\n"
                "tx1\tATP synthase subunit alpha\n",
                encoding="utf-8",
            )
            convert_gff_to_mss(
                ConversionOptions(
                    fasta_path=fasta,
                    gff_path=gff,
                    annotation_path=products,
                    output_path=body,
                    locus_tag_prefix="Mix",
                    organism_name="Test organism",
                    country="Japan",
                    collection_date="2026-01-02",
                )
            )
            fasta.write_text(">ctg1\n" + "A" * 400 + "\n//\n", encoding="utf-8")
            common = (fixture / "expected.ann.txt").read_text(encoding="utf-8").split(
                "ctg1\tsource",
                1,
            )[0]
            annotation.write_text(common + body.read_text(encoding="utf-8"), encoding="utf-8")
            parser = install_component("parser", cache_dir=base / "cache")

            try:
                run_parser(
                    parser,
                    ann_path=annotation,
                    fasta_path=fasta,
                    heap="1G",
                    java_cmd="java",
                    log_path=base / "parser.log",
                )
            except MSSPackError as exc:
                self.fail(f"{exc}\n{(base / 'parser.log').read_text(encoding='utf-8')}")

            self.assertIn("jParser (Ver. 6.80) finished", (base / "parser.log").read_text())


def _busco_fixture(
    base: Path, *, lineage: str = "bacteria_odb12", download_path: str = "", offline: bool = True,
) -> Path:
    fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
    decisions = (fixture / "busco-reviews.toml").read_text().split("[approvals]")[1]
    sequence = "ATG" + "AAA" * 38 + "TAA"
    (base / "input.fa").write_text(f">ctg1\n{sequence}\n", encoding="utf-8")
    (base / "input.gff3").write_text(
        "##gff-version 3\n"
        "ctg1\tsrc\tgene\t1\t120\t.\t+\t.\tID=gene1\n"
        "ctg1\tsrc\tmRNA\t1\t120\t.\t+\t.\tID=tx1;Parent=gene1;product=test%20protein\n"
        "ctg1\tsrc\texon\t1\t120\t.\t+\t.\tID=tx1.ex1;Parent=tx1\n"
        "ctg1\tsrc\tCDS\t1\t120\t.\t+\t0\tID=tx1.cds1;Parent=tx1\n",
        encoding="utf-8",
    )
    config_text = (fixture / "config.toml").read_text(encoding="utf-8")
    config_text = config_text.replace("[project.approvals]", "[project.approvals]" + decisions)
    config_text += (
        "\n[busco]\n"
        'command = "busco"\n'
        "run_cds = true\n"
        "run_genome = false\n"
        'cds_mode = "transcriptome"\n'
        f'lineage_dataset = "{lineage}"\n'
        "auto_lineage = false\n"
        "threads = 2\n"
        f'download_path = "{download_path}"\n'
        f'offline = {"true" if offline else "false"}\n'
    )
    config_path = base / "config.toml"
    config_path.write_text(config_text, encoding="utf-8")
    return config_path


class OfflineBuscoFixtureTests(unittest.TestCase):
    @patch.dict(os.environ, MSSPACK_DB_DIR="")
    def test_external_fixture_passes_review_before_both_busco_comparisons(self) -> None:
        def synthetic_summary(*, label, input_fasta, summary_json_path, lineage_dataset, **kwargs):
            summary = BuscoSummary(
                label, input_fasta, "transcriptome", lineage_dataset, "fixture", 0, 0, 0, 0, 100, 1,
            )
            _write_summary_json(summary, summary_json_path)
            return summary

        with tempfile.TemporaryDirectory() as tmp_dir, patch(
            "msspack.busco._run_busco_once", side_effect=synthetic_summary,
        ) as compare:
            base = Path(tmp_dir)
            config = _busco_fixture(base)
            artifacts = run_busco_comparison(config)
            self.assertEqual([call.kwargs["label"] for call in compare.call_args_list], ["input", "processed"])
            self.assertIsNotNone(artifacts.cds)
            self.assertTrue(artifacts.cds.comparison_json.is_file())
            final = base / "build/Fixture/final"
            report = (final / "submission-review.tsv").read_text()
            self.assertIn("short_wgs_entry", report)
            self.assertIn("mrna_cds_exact_match", report)
            self.assertNotIn("short_cds", report)
            self.assertEqual((final / "submission-decisions.toml").read_text().count("(approved)"), 2)


@unittest.skipUnless(
    os.environ.get("MSSPACK_RUN_BUSCO_EXTERNAL") == "1",
    "set MSSPACK_RUN_BUSCO_EXTERNAL=1 to run BUSCO",
)
class ExternalBuscoTests(unittest.TestCase):
    def test_busco_comparison_completes_with_real_binary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            config_path = _busco_fixture(
                Path(tmp_dir), lineage=os.environ.get("MSSPACK_BUSCO_LINEAGE", "bacteria_odb12"),
                download_path=os.environ.get("MSSPACK_BUSCO_DOWNLOAD_PATH", ""),
                offline=os.environ.get("MSSPACK_BUSCO_OFFLINE") == "1",
            )
            artifacts = run_busco_comparison(config_path)

            self.assertIsNotNone(artifacts.cds)
            assert artifacts.cds is not None
            self.assertTrue(artifacts.cds.comparison_json.exists())
            self.assertTrue(artifacts.cds.comparison_svg.exists())


if __name__ == "__main__":
    unittest.main()
