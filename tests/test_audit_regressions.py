import copy
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from contextvars import copy_context
from pathlib import Path
from unittest.mock import patch

from fixture_reviews import include_fixture_variants
from msspack import output_state, pipeline, workflow
from msspack.annotation_taxonomy import discover_busco_summary_paths
from msspack.busco_state import busco_input_provenance, busco_results_available
from msspack.config import ConfigError, load_config, writing_config
from msspack.config_loading import read_config_data
from msspack.doctor import _input_checks
from msspack.execution import run_if_needed
from msspack.fasta import iter_fasta, reverse_complement
from msspack.functional_annotation import (
    _materialize_database_file,
    _prepare_diamond_database,
    write_translated_protein_fasta,
)
from msspack.gff import child_ids, iter_gff_records, parse_attributes
from msspack.gff_cleanup import drop_duplicate_coordinate_genes
from msspack.manifest_io import read_build_manifest, read_cached_object, write_build_manifest
from msspack.output_state import output_directory_lock, publish_submission
from msspack.padding_tools import write_spliced_cds_fasta
from msspack.pipeline import run_pipeline
from msspack.pipeline_plot_data import (
    load_annotation_consistency_summary,
    load_functional_annotation_summary,
)
from msspack.pipeline_plot_render import load_sankey_busco_summaries
from msspack.report import run_html_report
from msspack.submission_update import prepare_update
from msspack.utils import MSSPackError
from msspack.workflow import run_all

FIXTURE = Path(__file__).parent / "fixtures" / "minimal_pack"
DUPLICATE_KEY_RECORDS = (
    b'{"status":"failed","status":"completed"}',
    rb'{"custom":[{"status":null,"sta\u0074us":null}]}',
)
INVALID_RECORDS = (
    b'{"truncated":', b'{"bad":"\xff"}', b"[]", b'{"extra": NaN}', b'{"extra": [1e9999]}',
    *DUPLICATE_KEY_RECORDS,
)


@patch.dict("os.environ", MSSPACK_DB_DIR="")
class AuditRegressionTests(unittest.TestCase):
    def setUp(self) -> None:
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        shutil.copytree(FIXTURE, self.base, dirs_exist_ok=True)
        include_fixture_variants(self.base)
        self.config = self.base / "config.toml"

    def test_crlf_config_returns_dict_and_records_original_bytes(self) -> None:
        raw = self.config.read_text(encoding="utf-8").replace("\n", "\r\n").encode("utf-8")
        self.config.write_bytes(raw)
        data = read_config_data(self.config)
        self.assertIsInstance(data, dict)
        self.assertEqual(data["project"]["name"], "Fixture")

        outputs = run_pipeline(self.config, validate=False)
        manifest = read_build_manifest(outputs.manifest_path)
        self.assertEqual(manifest["config"]["sha256"], hashlib.sha256(raw).hexdigest())

    def test_writer_repr_omits_config_contents(self) -> None:
        self.config.write_bytes(b"# private comment\n" + self.config.read_bytes())
        with writing_config(self.config) as writer:
            self.assertNotIn("private comment", repr(writer))
            self.assertNotIn(writer.config.sample.scientific_name, repr(writer))

    def test_pack_checks_resolved_output_before_locking(self) -> None:
        home = self.base / "home"
        home.mkdir()
        alias = self.base / "alias"
        alias.symlink_to(home, target_is_directory=True)
        targets = [self.base.anchor, str(alias), "alias"]
        case_alias = self.base / "HOME"
        if case_alias.exists() and case_alias.samefile(home):
            targets.append(case_alias.name)
        original = self.config.read_text()
        with patch.dict(os.environ, HOME=str(home), USERPROFILE=str(home)):
            for target in targets:
                with (
                    self.subTest(target=target),
                    patch.object(
                        output_state, "output_directory_lock",
                        side_effect=AssertionError("attempted output lock"),
                    ),
                ):
                    self.config.write_text(original.replace('"build/Fixture"', json.dumps(target)))
                    with self.assertRaisesRegex(ConfigError, "project.output_dir"):
                        run_pipeline(self.config, validate=False)
            self.assertEqual(list(home.iterdir()), [])

            self.config.write_text(original.replace("build/Fixture", "~/project"))
            outputs = run_pipeline(self.config, validate=False)
            self.assertEqual(outputs.root.resolve(), (home / "project").resolve())
            self.assertTrue(outputs.ann_path.is_file())

    def test_config_switch_under_output_lock_never_enters_new_root(self) -> None:
        original = self.config.read_bytes()
        replacement = self.base / "replacement.toml"
        replacement.write_bytes(original.replace(b"build/Fixture", b"build/Changed"))
        root = load_config(self.config).output_dir
        other = load_config(replacement).output_dir
        lock = output_state.try_file_lock

        @contextmanager
        def switch(path):
            with lock(path) as acquired:
                self.assertTrue(acquired)
                replacement.replace(self.config)
                yield acquired

        with patch("msspack.output_state.try_file_lock", switch), self.assertRaisesRegex(
            MSSPackError, "config.*changed.*rerun"
        ):
            run_pipeline(config_file=self.config, validate=False)
        self.assertFalse(other.exists())
        self.assertFalse((root / "intermediate").exists())
        self.assertEqual(run_pipeline(self.config, validate=False).root, other)

    def test_config_switch_after_preflight_keeps_forced_run_in_checked_root(self) -> None:
        original = self.config.read_bytes()
        good = run_all(self.config, run_busco=False, validate=False).pipeline
        records = {p: p.read_bytes() for p in (good.intermediate / ".msspack-cache").glob("*.json")}
        self.assertTrue(records)
        preflight = workflow._preflight

        def switch(*args, **kwargs):
            preflight(*args, **kwargs)
            self.config.write_bytes(original.replace(b"build/Fixture", b"build/Changed"))
            self.assertEqual(load_config(self.config).output_dir.name, "Changed")

        with patch("msspack.workflow._preflight", switch), self.assertRaisesRegex(
            MSSPackError, "config.*changed.*rerun"
        ):
            run_all(self.config, run_busco=False, validate=False, force_compute=True)
        self.assertFalse((good.root.parent / "Changed").exists())
        manifest = read_build_manifest(good.manifest_path)
        self.assertEqual(manifest["run"]["status"], "failed")
        self.assertTrue(manifest["run"]["force_compute"])
        self.assertEqual(manifest["publications"]["nuclear"]["status"], "not_run")
        for path, saved in records.items():
            self.assertEqual(path.read_bytes(), saved)
        self.config.write_bytes(original)
        run_all(self.config, run_busco=False, validate=False)
        manifest = read_build_manifest(good.manifest_path)
        self.assertEqual(manifest["run"]["status"], "completed")
        self.assertEqual(manifest["stage_summary"]["ran"], 0)

    def test_config_switch_between_pack_and_plots_fails_in_original_manifest(self) -> None:
        root = load_config(self.config).output_dir
        original = self.config.read_bytes()

        def switch(*args, **kwargs):
            outputs = run_pipeline(*args, **kwargs)
            self.config.write_bytes(original.replace(b"build/Fixture", b"build/Changed"))
            return outputs

        with patch("msspack.workflow.run_pipeline", switch), self.assertRaisesRegex(
            MSSPackError, "config.*changed.*rerun"
        ):
            run_all(self.config, run_busco=False, validate=False)
        self.assertFalse((root.parent / "Changed").exists())
        manifest = read_build_manifest(root / "build-manifest.json")
        self.assertEqual(manifest["status"], "completed")
        self.assertEqual(manifest["publications"]["nuclear"]["status"], "published")
        self.assertEqual(manifest["run"]["status"], "failed")
        self.assertEqual(manifest["config"]["sha256"], hashlib.sha256(original).hexdigest())

    def test_config_link_retargeted_before_nested_plots_changes_base_even_with_same_bytes(self) -> None:
        link = self.base / "link.toml"
        link.symlink_to(self.config)
        other = self.base / "other"
        shutil.copytree(FIXTURE, other)
        run_pipeline(link, validate=False)
        contexts = []

        def switch(*args, **kwargs):
            contexts.append(copy_context())
            link.unlink()
            link.symlink_to(other / "config.toml")
            return workflow.run_pipeline_plots(*args, **kwargs)

        with patch("msspack.report.run_pipeline_plots", switch), self.assertRaisesRegex(
            MSSPackError, "config.*changed.*rerun"
        ):
            run_html_report(link)
        self.assertFalse((other / "build").exists())
        result = contexts[0].run(run_pipeline, link, validate=False)
        self.assertEqual(result.root, (other / "build/Fixture").resolve())

    def test_config_edit_between_stages_cannot_cache_old_header_under_new_bytes(self) -> None:
        good = run_pipeline(self.config, validate=False)
        published = good.ann_path.read_bytes()
        original = self.config.read_bytes().replace(b"10x", b"20x")
        self.config.write_bytes(original)
        edited = original.replace(b"20x", b"30x")
        build = pipeline._build_annotation_artifacts

        def switch(*args, **kwargs):
            artifacts = build(*args, **kwargs)
            info = self.config.stat()
            self.config.write_bytes(edited)
            os.utime(self.config, ns=(info.st_atime_ns, info.st_mtime_ns))
            return artifacts

        with patch("msspack.pipeline._build_annotation_artifacts", switch), self.assertRaisesRegex(
            MSSPackError, "config.*changed.*rerun"
        ):
            run_pipeline(self.config, validate=False)
        self.assertEqual(good.ann_path.read_bytes(), published)
        failed = read_build_manifest(good.manifest_path)
        self.assertEqual(failed["status"], "failed")
        self.assertEqual(failed["config"]["sha256"], hashlib.sha256(original).hexdigest())
        for record in good.root.rglob(".msspack-cache/*.json"):
            self.assertNotIn(hashlib.sha256(edited).hexdigest(), record.read_text())
        updated = run_pipeline(self.config, validate=False)
        self.assertIn("\tGenome Coverage\t30x\n", updated.ann_path.read_text())
        expected = updated.ann_path.read_bytes()
        self.assertEqual(run_pipeline(self.config, validate=False).ann_path.read_bytes(), expected)
        self.assertEqual(read_build_manifest(good.manifest_path)["stage_summary"]["ran"], 0)

    def test_config_disappearing_before_publication_preserves_original_failure(self) -> None:
        good = run_pipeline(self.config, validate=False)
        published = good.ann_path.read_bytes()
        original = self.config.read_bytes().replace(b"10x", b"20x")
        summary = pipeline.write_validation_not_run_summary
        for error in (None, RuntimeError("original error")):
            with self.subTest(error=error):
                self.config.write_bytes(original)

                def remove(*, failure=error, **kwargs):
                    summary(**kwargs)
                    self.config.unlink()
                    if failure:
                        raise failure

                with patch("msspack.pipeline.write_validation_not_run_summary", remove), self.assertRaisesRegex(
                    RuntimeError if error else MSSPackError, "original error" if error else "config.*changed.*rerun"
                ):
                    run_pipeline(self.config, validate=False)
                self.assertEqual(good.ann_path.read_bytes(), published)
                failed = read_build_manifest(good.manifest_path)
                self.assertEqual(failed["status"], "failed")
                self.assertEqual(failed["config"]["sha256"], hashlib.sha256(original).hexdigest())
                self.assertEqual(failed["publications"]["nuclear"]["status"], "failed")

    def test_path_valued_locus_tag_is_rejected_before_creating_outputs(self) -> None:
        victim = self.base / "victim.fasta"
        victim.write_text("sentinel\n")
        self.config.write_text(self.config.read_text().replace(
            'locus_tag = "Fix"', f'locus_tag = "{self.base / "victim"}"',
        ))
        with self.assertRaisesRegex(ConfigError, "sample.locus_tag"):
            run_pipeline(self.config, validate=False)
        self.assertEqual(victim.read_text(), "sentinel\n")
        self.assertFalse((self.base / "build").exists())

    def test_exonless_utrs_survive_the_full_pack_pipeline(self) -> None:
        (self.base / "input.fa").write_text(">ctg1\nCCCATGAAATAACCC\n")
        (self.base / "input.gff3").write_text(
            "ctg1\t.\tgene\t1\t15\t.\t+\t.\tID=g1\n"
            "ctg1\t.\tmRNA\t1\t15\t.\t+\t.\tID=t1;Parent=g1\n"
            "ctg1\t.\tfive_prime_UTR\t1\t3\t.\t+\t.\tParent=t1\n"
            "ctg1\t.\tCDS\t4\t12\t.\t+\t0\tParent=t1\n"
            "ctg1\t.\tthree_prime_UTR\t13\t15\t.\t+\t.\tParent=t1\n"
        )
        outputs = run_pipeline(self.config, validate=False)
        records = list(iter_gff_records(outputs.intermediate / "12.gff.final-sorted.gff"))
        self.assertEqual([(r.start, r.end) for r in records if r.type == "mRNA"], [(1, 15)])
        self.assertEqual({r.type for r in records},
                         {"gene", "mRNA", "CDS", "five_prime_UTR", "three_prime_UTR"})
        self.assertIn("\tmRNA\t1..15\t", outputs.ann_path.read_text())
        self.assertIn("\tCDS\t4..12\t", outputs.ann_path.read_text())

    def test_gene_direct_discontinuous_cds_remains_joined_through_pack(self) -> None:
        (self.base / "input.fa").write_text(">ctg1\nATGAAA" + "A" * 24 + "CCCTAA\n")
        (self.base / "input.gff3").write_text(
            "ctg1\t.\tgene\t1\t36\t.\t+\t.\tID=g1\n"
            "ctg1\t.\tCDS\t1\t6\t.\t+\t0\tID=c1;Parent=g1\n"
            "ctg1\t.\tCDS\t31\t36\t.\t+\t0\tID=c1;Parent=g1\n"
        )
        outputs = run_pipeline(self.config, validate=False)
        text = outputs.ann_path.read_text()
        self.assertEqual(text.count("\tCDS\t"), 1)
        self.assertIn("\tCDS\tjoin(1..6,31..36)\t", text)

    def test_distinct_gene_direct_cds_are_extracted_and_adjusted_independently(self) -> None:
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                sequences = ["ATGAAATAAC", "ATGCCCTAAC"]
                if strand == "-":
                    sequences = [reverse_complement(sequence) for sequence in sequences]
                (self.base / "input.fa").write_text(
                    ">ctg1\n" + sequences[0] + "A" * 20 + sequences[1] + "\n",
                )
                gff = self.base / "input.gff3"
                gff.write_text(
                    f"ctg1\t.\tgene\t1\t40\t.\t{strand}\t.\tID=g1\n"
                    f"ctg1\t.\tCDS\t1\t10\t.\t{strand}\t0\tID=c1;Parent=g1;product=first protein\n"
                    f"ctg1\t.\tCDS\t31\t40\t.\t{strand}\t0\tID=c2;Parent=g1;product=second protein\n"
                )
                write_spliced_cds_fasta(
                    fasta_path=self.base / "input.fa", gff_path=gff,
                    output_path=self.base / "cds.fa", log_path=self.base / "cds.log",
                )
                self.assertEqual([(row.id, len(row.sequence)) for row in iter_fasta(self.base / "cds.fa")],
                                 [("c1", 10), ("c2", 10)])
                artifacts = run_all(self.config, run_busco=False, validate=False)
                final_gff = artifacts.pipeline.intermediate / "12.gff.final-sorted.gff"
                cdss = [record for record in iter_gff_records(final_gff) if record.type == "CDS"]
                expected = [(1, 9), (31, 39)] if strand == "+" else [(2, 10), (32, 40)]
                self.assertEqual([(record.start, record.end) for record in cdss], expected)
                write_translated_protein_fasta(
                    fasta_path=artifacts.pipeline.intermediate / "02.gap-normalized.genome.fasta",
                    gff_path=final_gff, output_path=self.base / "protein.fa", genetic_code="1",
                    log_path=self.base / "protein.log", metrics_path=self.base / "protein.json",
                )
                self.assertEqual([(row.id, row.sequence) for row in iter_fasta(self.base / "protein.fa")],
                                 [("c1", "MK"), ("c2", "MP")])
                ann = artifacts.pipeline.ann_path.read_text()
                self.assertEqual(ann.count("\tCDS\t"), 2)
                self.assertIn("product\tfirst protein", ann)
                self.assertIn("product\tsecond protein", ann)

    def test_escaped_comma_identifier_receives_padding_in_full_run(self) -> None:
        self._write_coding_model("ATGTAATAA", [(1, 9, 0)])
        gff = self.base / "input.gff3"
        gff.write_text(gff.read_text().replace("tx1", "tx%2Cone"))
        artifacts = run_all(self.config, run_busco=False, validate=False)
        cdss = [record for record in iter_gff_records(
            artifacts.pipeline.intermediate / "12.gff.final-sorted.gff",
        ) if record.type == "CDS"]
        self.assertEqual([(record.start, record.end) for record in cdss], [(3, 8)])

    def test_multiple_standalone_cds_conversions_count_one_gene(self) -> None:
        (self.base / "input.fa").write_text(">ctg1\nTAAATAAATAAAAAA" + "A" * 15 + "ATGTAATAA\n")
        (self.base / "input.gff3").write_text(
            "ctg1\t.\tgene\t1\t39\t.\t+\t.\tID=g1\n"
            "ctg1\t.\tCDS\t1\t15\t.\t+\t0\tID=c1;Parent=g1\n"
            "ctg1\t.\tCDS\t31\t39\t.\t+\t0\tID=c2;Parent=g1\n",
        )
        artifacts = run_all(self.config, run_busco=False, validate=False)
        self.assertEqual(artifacts.pipeline.ann_path.read_text().count("\tmisc_feature\t"), 2)
        summary = json.loads(artifacts.plots.summary_json.read_text())["metrics"]
        self.assertEqual(summary["converted_to_misc_genes"], 1)
        self.assertEqual(summary["final_cds_genes"], 0)

    def test_multiple_gene_direct_proteins_reach_annotation_and_gene_level_plots(self) -> None:
        (self.base / "input.fa").write_text(">ctg1\nATGAAATAA" + "A" * 21 + "ATGCCCTAA\n")
        (self.base / "input.gff3").write_text(
            "ctg1\t.\tgene\t1\t39\t.\t+\t.\tID=g1\n"
            "ctg1\t.\tCDS\t1\t9\t.\t+\t0\tID=c1;Parent=g1\n"
            "ctg1\t.\tCDS\t31\t39\t.\t+\t0\tID=c2;Parent=g1\n",
        )
        diamond = self.base / "fake-diamond.py"
        diamond.write_text(f"#!{sys.executable}\n" + """
import sys
from pathlib import Path
args = sys.argv[1:]
if args[0] == 'makedb':
    Path(args[args.index('--db') + 1] + '.dmnd').write_bytes(b'fake database')
elif args[0] == 'blastp':
    text = ''
    if 'stitle' in args:
        text = ('c1\\tref1\\t100\\t2\\t2\\t100\\t100\\t1e-30\\t100\\tref1 ATP synthase subunit alpha\\n'
                'c2\\tref2\\t100\\t2\\t2\\t100\\t100\\t1e-30\\t100\\tref2 DNA polymerase\\n')
    Path(args[args.index('--out') + 1]).write_text(text)
else:
    raise SystemExit(2)
""")
        diamond.chmod(0o755)
        (self.base / "reference.faa").write_text(
            ">ref1 ATP synthase subunit alpha\nMK\n>ref2 DNA polymerase\nMP\n",
        )
        self.config.write_text(self.config.read_text() + (
            f'\n[functional_annotation]\nenabled = true\ndiamond_command = "{diamond}"\n'
            'swissprot_enabled = false\npfam_enabled = false\nreference_proteins = "reference.faa"\n'
            '[functional_annotation.taxonomy]\nenabled = false\n'
            '[functional_annotation.consistency]\nenabled = true\n'
        ))
        artifacts = run_all(self.config, run_busco=False, validate=False)
        ann = artifacts.pipeline.ann_path.read_text()
        self.assertIn("product\tATP synthase subunit alpha", ann)
        self.assertIn("product\tDNA polymerase", ann)
        summary = load_functional_annotation_summary(artifacts.pipeline.root)
        consistency = load_annotation_consistency_summary(artifacts.pipeline.root)
        assert summary is not None and consistency is not None
        self.assertEqual(summary.total, 1)
        self.assertEqual(consistency.total, 1)
        self.assertTrue(artifacts.report.index_html.is_file())

    def _configure_fake_busco(self) -> None:
        executable = self.base / "fake-busco.py"
        executable.write_text(f"#!{sys.executable}\n" + """
import json
import sys
from pathlib import Path
args = sys.argv[1:]
fasta = Path(args[args.index('-i') + 1])
mode = args[args.index('-m') + 1]
out = Path(args[args.index('--out_path') + 1]) / args[args.index('-o') + 1]
out.mkdir(parents=True, exist_ok=True)
(out / 'short_summary.specific.fixture.txt').write_text(
    '# BUSCO version is: test-stub\\n'
    '# The lineage dataset is: fixture_odb12\\n'
    f'# BUSCO was run in mode: {mode}\\n'
    'C:100.0%[S:100.0%,D:0.0%],F:0.0%,M:0.0%,n:10\\n'
    '10 Complete BUSCOs (C)\\n10 Complete and single-copy BUSCOs (S)\\n'
    '0 Complete and duplicated BUSCOs (D)\\n0 Fragmented BUSCOs (F)\\n0 Missing BUSCOs (M)\\n'
)
with (Path(__file__).parent / 'captured.jsonl').open('a') as handle:
    handle.write(json.dumps({'mode': mode, 'fasta': fasta.read_text()}) + '\\n')
""")
        executable.chmod(0o755)
        self.config.write_text(self.config.read_text() + (
            f'\n[busco]\ncommand = "{executable}"\ncds_mode = "proteins"\n'
            'auto_lineage = false\nlineage_dataset = "fixture_odb12"\noffline = true\n'
        ))

    def test_busco_uses_repaired_gff_and_passes_protein_input(self) -> None:
        self._write_coding_model("ATGAAATAA", [(1, 9, 0)])
        gff = self.base / "input.gff3"
        gff.write_text(gff.read_text().replace("Parent=tx1", "Parent=tx1;Note=alpha;beta"))
        self._configure_fake_busco()
        artifacts = run_all(self.config, validate=False)
        invocations = [json.loads(line) for line in (self.base / "captured.jsonl").read_text().splitlines()]
        self.assertEqual(invocations, [
            {"mode": "proteins", "fasta": ">tx1\nMK\n"},
            {"mode": "proteins", "fasta": ">tx1\nMK\n"},
        ])
        self.assertTrue(busco_results_available(artifacts.pipeline.root))

    def test_config_change_during_busco_provenance_cannot_stamp_comparison(self) -> None:
        self._configure_fake_busco()
        root = load_config(self.config).output_dir
        edited = self.config.read_bytes() + b"\n# edited\n"

        def switch(paths):
            self.config.write_bytes(edited)
            return busco_input_provenance(paths)

        with patch("msspack.busco.busco_input_provenance", switch), self.assertRaisesRegex(
            MSSPackError, "config.*changed.*rerun"
        ):
            run_all(self.config, validate=False)
        manifest = read_build_manifest(root / "build-manifest.json")
        self.assertEqual(manifest["run"]["status"], "failed")
        self.assertNotIn("busco", manifest)
        run_all(self.config, validate=False)
        manifest = read_build_manifest(root / "build-manifest.json")
        self.assertEqual(manifest["busco"]["input_provenance"][str(self.config.resolve())],
                         hashlib.sha256(edited).hexdigest())

    def test_stale_and_skipped_busco_results_are_excluded_from_all_consumers(self) -> None:
        self._write_coding_model("ATGAAATAA", [(1, 9, 0)])
        self._configure_fake_busco()
        first = run_all(self.config, validate=False)
        root = first.pipeline.root
        self.assertEqual(len(load_sankey_busco_summaries(root)), 2)
        summary_paths = discover_busco_summary_paths(root)
        historical = {path: path.read_bytes() for path in summary_paths}
        self.assertTrue(historical)
        (self.base / "input.fa").write_text(">ctg1\nATGCCCTAA\n")
        run_pipeline(self.config, validate=False)
        self.assertFalse(busco_results_available(root))
        self.assertEqual(load_sankey_busco_summaries(root), ())
        self.assertEqual(discover_busco_summary_paths(root), [])
        report = run_html_report(self.config)
        self.assertNotIn("BUSCO cds", report.index_html.read_text())
        second = run_all(self.config, run_busco=False, validate=False)
        manifest = json.loads(second.pipeline.manifest_path.read_text())
        self.assertFalse(manifest["busco"]["enabled"])
        self.assertEqual(manifest["busco"]["status"], "skipped")
        self.assertNotIn("BUSCO results (CDS;", second.plots.gene_flow_svg.read_text())
        self.assertEqual({path: path.read_bytes() for path in summary_paths}, historical)
        # Visibility changes must invalidate the plot even when its inputs do not change.
        run_all(self.config, validate=False)
        third = run_all(self.config, run_busco=False, validate=False)
        self.assertNotIn("BUSCO results (CDS;", third.plots.gene_flow_svg.read_text())
        self.config.write_text(self.config.read_text() + 'run_cds = false\nrun_genome = true\n')
        fourth = run_all(self.config, validate=False)
        self.assertEqual(load_sankey_busco_summaries(root), ())
        self.assertEqual({path.parent.name for path in discover_busco_summary_paths(root)}, {"genome"})
        self.assertNotIn("BUSCO cds", fourth.report.index_html.read_text())

    def _write_coding_model(
        self,
        sequence: str,
        spans: list[tuple[int, int, int]],
        *,
        strand: str = "+",
        with_gene: bool = True,
    ) -> None:
        (self.base / "input.fa").write_text(f">ctg1\n{sequence}\n")
        start, end = spans[0][0], spans[-1][1]
        rows = [f"ctg1\t.\tmRNA\t{start}\t{end}\t.\t{strand}\t.\tID=tx1"
                + (";Parent=g1" if with_gene else "")]
        if with_gene:
            rows.insert(0, f"ctg1\t.\tgene\t{start}\t{end}\t.\t{strand}\t.\tID=g1")
        for index, (left, right, phase) in enumerate(spans):
            rows.extend([
                f"ctg1\t.\texon\t{left}\t{right}\t.\t{strand}\t.\tID=e{index};Parent=tx1",
                f"ctg1\t.\tCDS\t{left}\t{right}\t.\t{strand}\t{phase}\tParent=tx1",
            ])
        (self.base / "input.gff3").write_text("\n".join(rows) + "\n")

    def test_gap_shrink_inside_feature_preserves_submission_annotation(self) -> None:
        self._write_coding_model("ATG" + "N" * 120 + "AAA", [(1, 15, 0)])
        self.config.write_text(self.config.read_text().replace("run_gapjust = false", "run_gapjust = true"))
        outputs = run_pipeline(self.config, validate=False)
        final_records = list(iter_gff_records(outputs.intermediate / "12.gff.final-sorted.gff"))
        self.assertEqual([(r.start, r.end) for r in final_records if r.type == "CDS"], [(1, 15)])
        self.assertIn("\tmisc_feature\t", outputs.ann_path.read_text())
        self.assertIn("Fix_g1", outputs.ann_path.read_text())
        self.assertNotIn("\tmRNA\t", outputs.ann_path.read_text())
        self.assertIn("Predicted coding region interrupted by ambiguous genomic sequence.", outputs.ann_path.read_text())
        self.assertEqual(json.loads(outputs.manifest_path.read_text())["status"], "completed")

    def test_orphan_minus_padding_preserves_translation_and_completes_full_run(self) -> None:
        self._write_coding_model(
            "TTATTA" + "A" * 6 + "TTATTA" + "A" * 22,
            [(1, 6, 0), (13, 18, 0)], strand="-", with_gene=False,
        )
        self.config.write_text(self.config.read_text().replace("min_artificial_intron_size = 10",
                                                             "min_artificial_intron_size = 0"))
        artifacts = run_all(self.config, run_busco=False, validate=False)
        outputs = artifacts.pipeline
        final_gff = outputs.intermediate / "12.gff.final-sorted.gff"
        self.assertEqual([(r.start, r.end) for r in iter_gff_records(final_gff) if r.type == "CDS"],
                         [(2, 6), (13, 16)])
        write_translated_protein_fasta(
            fasta_path=outputs.intermediate / "02.gap-normalized.genome.fasta", gff_path=final_gff,
            output_path=self.base / "protein.fa", genetic_code="1", log_path=self.base / "protein.log",
            metrics_path=self.base / "protein.json",
        )
        self.assertEqual([r.sequence for r in iter_fasta(self.base / "protein.fa")], ["III"])
        for stage in ("06.drop-duplicate-coordinate-gene", "07.select-one-mrna",
                      "09.update-gff-to-inframe", "11.update-gff-with-padding"):
            metrics = json.loads((outputs.logs / f"{stage}.metrics.json").read_text())
            self.assertEqual((metrics["input_total"], metrics["output_total"]), (1, 1))
        manifest = json.loads(outputs.manifest_path.read_text())
        self.assertEqual(manifest["run"]["status"], "completed")
        self.assertTrue(artifacts.plots.gene_flow_svg.is_file())
        self.assertIsNotNone(artifacts.report)
        self.assertTrue((outputs.root / "report" / "index.html").is_file())

    def test_wholly_gap_cds_segment_completes_pack_with_gap_policy_applied(self) -> None:
        self._write_coding_model("ATG" + "A" * 6 + "NNN" + "A" * 7 + "AAATAA",
                                 [(1, 3, 0), (10, 12, 0), (20, 25, 0)])
        outputs = run_pipeline(self.config, validate=False)
        text = outputs.ann_path.read_text()
        self.assertIn("\tmisc_feature\tjoin(1..3,10..12,20..25)", text)
        self.assertNotIn("\tCDS\t", text)
        self.assertEqual(json.loads(outputs.manifest_path.read_text())["status"], "completed")

    def test_orphan_functional_hit_reaches_mss_and_full_report(self) -> None:
        self._write_coding_model("ATGAAATAA", [(1, 9, 0)], with_gene=False)
        diamond = self.base / "fake-diamond.py"
        diamond.write_text(
            "#!/usr/bin/env python3\nimport sys\nfrom pathlib import Path\n"
            "args = sys.argv[1:]\n"
            "if args[0] == 'makedb':\n"
            "    Path(args[args.index('--db') + 1] + '.dmnd').write_bytes(b'fake database')\n"
            "elif args[0] == 'blastp':\n"
            "    Path(args[args.index('--out') + 1]).write_text('tx1\\tref1\\t100\\t2\\t2\\t100\\t100\\t1e-30\\t100\\tref1 ATP synthase subunit alpha\\n')\n"
            "else:\n    raise SystemExit(2)\n"
        )
        diamond.chmod(0o755)
        (self.base / "reference.faa").write_text(">ref1 ATP synthase subunit alpha\nMK\n")
        self.config.write_text(self.config.read_text() + (
            f'\n[functional_annotation]\nenabled = true\ndiamond_command = "{diamond}"\n'
            'swissprot_enabled = false\npfam_enabled = false\nreference_proteins = "reference.faa"\n'
            '[functional_annotation.taxonomy]\nenabled = false\n'
        ))
        for parent_type in ("mRNA", "gene"):
            with self.subTest(parent_type=parent_type):
                if parent_type == "gene":
                    gff = self.base / "input.gff3"
                    gff.write_text(gff.read_text().replace("\tmRNA\t", "\tgene\t"))
                artifacts = run_all(self.config, run_busco=False, validate=False)
                self.assertIn("\t\t\tproduct\tATP synthase subunit alpha", artifacts.pipeline.ann_path.read_text())
                self.assertIn("\tlocus_tag\tFix_tx1", artifacts.pipeline.ann_path.read_text())
                self.assertTrue(artifacts.plots.gene_flow_svg.is_file())
                self.assertEqual(json.loads(artifacts.pipeline.manifest_path.read_text())["run"]["status"],
                                 "completed")

    def test_shared_descendants_survive_coordinate_deduplication(self) -> None:
        gff = self.base / "input.gff3"
        gff.write_text(
            "ctg1\t.\tgene\t1\t9\t.\t+\t.\tID=g1\n"
            "ctg1\t.\tgene\t1\t9\t.\t+\t.\tID=g2\n"
            "ctg1\t.\tmRNA\t1\t9\t.\t+\t.\tID=t%2C1;Parent=g1\n"
            "ctg1\t.\tmRNA\t1\t9\t.\t+\t.\tID=t2;Parent=g2\n"
            "ctg1\t.\tCDS\t1\t9\t.\t+\t0\tID=shared;Parent=t%2C1,t2\n"
            "ctg1\t.\texon\t1\t9\t.\t+\t.\tParent=t%2C1,t2\n"
            "ctg1\t.\tmisc_feature\t2\t3\t.\t+\t.\tParent=shared\n"
        )
        for policy in ("first", "longest_valid_cds"):
            with self.subTest(policy=policy):
                target = self.base / "dedup.gff"
                drop_duplicate_coordinate_genes(
                    input_path=gff, fasta_path=self.base / "input.fa", output_path=target,
                    log_path=self.base / "dedup.log", selection_policy=policy,
                )
                result = target.read_text()
                self.assertIn("ID=shared;Parent=t%2C1\n", result)
                self.assertIn("\texon\t1\t9\t.\t+\t.\tParent=t%2C1\n", result)
                self.assertIn("Parent=shared", result)
                self.assertNotIn("ID=g2", result)

    def test_parent_lists_keep_escaped_delimiters(self) -> None:
        attrs = parse_attributes("ID=a%3Bb;Parent=tx%2C1,tx%253B2;Alias=x%3Dy,z")
        self.assertEqual(attrs["ID"], "a;b")
        self.assertEqual(child_ids(attrs["Parent"]), ["tx,1", "tx%3B2"])
        self.assertEqual(child_ids(attrs["Alias"]), ["x=y", "z"])
        self.assertEqual(child_ids(copy.deepcopy(attrs)["Parent"]), ["tx,1", "tx%3B2"])

    def test_rootless_and_gene_direct_models_preserve_translation_and_emit_one_cds(self) -> None:
        for parent_type in ("mRNA", "gene"):
            for strand in ("+", "-"):
                for phase in (0, 1, 2):
                    with self.subTest(parent_type=parent_type, strand=strand, phase=phase):
                        coding = "A" * phase + "ATGAAATAA"
                        sequence = coding if strand == "+" else reverse_complement(coding)
                        (self.base / "input.fa").write_text(f">ctg1\n{sequence}\n")
                        # Deliberately put the child before its parent.
                        (self.base / "input.gff3").write_text(
                            f"ctg1\t.\tCDS\t1\t{len(sequence)}\t.\t{strand}\t{phase}\tParent=t\n"
                            f"ctg1\t.\t{parent_type}\t1\t{len(sequence)}\t.\t{strand}\t.\tID=t\n"
                        )
                        outputs = run_pipeline(self.config, validate=False)
                        cds_rows = [row for row in outputs.ann_path.read_text().splitlines()
                                    if "\tCDS\t" in row]
                        self.assertEqual(len(cds_rows), 1, cds_rows)
                        protein = self.base / "protein.fa"
                        write_translated_protein_fasta(
                            fasta_path=outputs.intermediate / "02.gap-normalized.genome.fasta",
                            gff_path=outputs.intermediate / "12.gff.final-sorted.gff",
                            output_path=protein, genetic_code="1", log_path=self.base / "protein.log",
                            metrics_path=self.base / "protein.json",
                        )
                        self.assertEqual([record.sequence for record in iter_fasta(protein)], ["MK"])

    def test_extractors_handle_child_first_and_spliced_phase_on_both_strands(self) -> None:
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                coding = "AATG" + "CCCC" + "AAATAA"
                sequence = coding if strand == "+" else reverse_complement(coding)
                cds = [(1, 4, 1), (9, 14, 0)] if strand == "+" else [(1, 6, 0), (11, 14, 1)]
                gff = self.base / "input.gff3"
                gff.write_text("".join(
                    f"ctg1\t.\tCDS\t{start}\t{end}\t.\t{strand}\t{phase}\tParent=t%2C1\n"
                    for start, end, phase in cds
                ) + f"ctg1\t.\tmRNA\t1\t14\t.\t{strand}\t.\tID=t%2C1\n")
                fasta = self.base / "input.fa"
                fasta.write_text(f">ctg1\n{sequence}\n")
                write_spliced_cds_fasta(fasta_path=fasta, gff_path=gff, output_path=self.base / "cds.fa",
                                       log_path=self.base / "extract.log")
                records = list(iter_fasta(self.base / "cds.fa"))
                self.assertEqual([(row.id, row.sequence) for row in records], [("t,1", "ATGAAATAA")])
                write_translated_protein_fasta(
                    fasta_path=fasta, gff_path=gff, output_path=self.base / "protein.fa",
                    genetic_code="1", log_path=self.base / "protein.log", metrics_path=self.base / "metrics.json",
                )
                self.assertEqual([(row.id, row.sequence) for row in iter_fasta(self.base / "protein.fa")],
                                 [("t,1", "MK")])

    def test_invalid_manifest_blocks_pack_and_run_before_changing_outputs(self) -> None:
        outputs = run_pipeline(self.config, validate=False)
        generation = outputs.final.resolve()
        prepared = outputs.intermediate / "00.input.genome.fasta"
        files = (prepared, outputs.ann_path, outputs.fasta_path)
        original = [path.read_bytes() for path in files]
        manifest = json.loads(outputs.manifest_path.read_text())
        (self.base / "input.fa").write_text(">ctg1\nATGAATTAA\n")
        for data in INVALID_RECORDS:
            for command in ("pack", "run"):
                with self.subTest(data=data, command=command):
                    outputs.manifest_path.write_bytes(data)
                    with self.assertRaisesRegex(MSSPackError, "move the file aside") as error:
                        if command == "pack":
                            run_pipeline(self.config, validate=False)
                        else:
                            run_all(self.config, run_busco=False, validate=False, force_compute=True)
                    self.assertIn(str(outputs.manifest_path), str(error.exception))
                    self.assertEqual(outputs.manifest_path.read_bytes(), data)
                    self.assertEqual(outputs.final.resolve(), generation)
                    self.assertEqual([path.read_bytes() for path in files], original)

        manifest["custom"] = {"notes": ["keep"], "status": "one", "Status": "two"}
        outputs.manifest_path.write_text(json.dumps(manifest))
        run_all(self.config, run_busco=False, validate=False)
        updated = json.loads(outputs.manifest_path.read_text())
        self.assertEqual(updated["custom"], manifest["custom"])
        self.assertEqual(updated["config"], manifest["config"])
        self.assertEqual(updated["run"]["status"], "completed")
        self.assertNotEqual(outputs.fasta_path.read_bytes(), original[-1])

    def test_duplicate_manifest_keys_stop_forced_report_before_plots(self) -> None:
        root = load_config(self.config).output_dir
        (root / "logs").mkdir(parents=True)
        manifest = root / "build-manifest.json"
        for data in DUPLICATE_KEY_RECORDS:
            with self.subTest(data=data), patch("msspack.report.run_pipeline_plots") as plots:
                manifest.write_bytes(data)
                with self.assertRaisesRegex(MSSPackError, "Duplicate JSON key.*status") as error:
                    run_html_report(self.config, force=True)
                self.assertIn(str(manifest), str(error.exception))
                plots.assert_not_called()
                self.assertEqual(manifest.read_bytes(), data)

    def test_nonfinite_manifest_write_preserves_previous_bytes(self) -> None:
        path = self.base / "build-manifest.json"
        original = b'{"custom": [1e300]}\n'
        path.write_bytes(original)
        for value in (float("nan"), float("inf"), float("-inf")):
            with self.subTest(value=value):
                with self.assertRaisesRegex(MSSPackError, "build-manifest.json") as error:
                    write_build_manifest(path, {"custom": [value]})
                self.assertIn(str(path), str(error.exception))
                self.assertEqual(path.read_bytes(), original)

    def test_only_missing_manifest_can_be_initialized(self) -> None:
        path = self.base / "build-manifest.json"
        self.assertEqual(read_build_manifest(path), {})
        with self.assertRaisesRegex(MSSPackError, "not found"):
            read_build_manifest(path, required=True)
        target = self.base / "target.json"
        path.symlink_to(target)
        with self.assertRaisesRegex(MSSPackError, "move the file aside"):
            read_build_manifest(path)
        self.assertEqual(path.readlink(), target)
        target.write_bytes(b'{"custom": [-1.25e300]}')
        self.assertEqual(read_build_manifest(path), {"custom": [-1.25e300]})

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFOs")
    def test_state_readers_never_open_fifos(self) -> None:
        fifo = self.base / "build-manifest.json"
        os.mkfifo(fifo)
        link = self.base / "link.json"
        link.symlink_to(fifo)
        # Fail immediately instead of blocking if the reader tries to open the pipe.
        with patch("builtins.open", side_effect=AssertionError("opened FIFO")) as opened, patch(
            "io.open", opened,
        ):
            for path in (fifo, link):
                with self.subTest(path=path):
                    self.assertIsNone(read_cached_object(path))
                    with self.assertRaisesRegex(MSSPackError, "regular file"):
                        read_build_manifest(path)

    def test_failed_rebuild_preserves_published_pair_including_validation_failure(self) -> None:
        outputs = run_pipeline(self.config, validate=False)
        original = (outputs.ann_path.read_bytes(), outputs.fasta_path.read_bytes())
        original_fasta = (self.base / "input.fa").read_bytes()
        (self.base / "input.fa").write_text(">different_contig\nATGAAATAA\n")
        with self.assertRaisesRegex(MSSPackError, "missing from the FASTA"):
            run_pipeline(self.config, validate=False)
        self.assertEqual((outputs.ann_path.read_bytes(), outputs.fasta_path.read_bytes()), original)
        (self.base / "input.fa").write_bytes(original_fasta)
        for error in (MSSPackError("validation failed"), KeyboardInterrupt()):
            with self.subTest(error=type(error).__name__):
                with patch("msspack.pipeline.run_validation", side_effect=error):
                    with self.assertRaises(type(error)):
                        run_pipeline(self.config)
                self.assertEqual((outputs.ann_path.read_bytes(), outputs.fasta_path.read_bytes()), original)

    def test_empty_after_trimming_never_publishes(self) -> None:
        (self.base / "input.fa").write_text(">ctg1\nNNN\n\nNNN\n")
        with self.assertRaisesRegex(MSSPackError, "No sequence remains"):
            run_pipeline(self.config, validate=False)
        self.assertFalse((self.base / "build/Fixture/final/Fix.fasta").exists())

    def test_database_reuse_repairs_corrupt_object_and_materialized_file(self) -> None:
        source = self.base / "reference.fa"
        source.write_text(">ref\nMKK\n")
        kwargs = dict(local_value=str(source), url="", base_dir=self.base,
                      cache_dir=self.base / "db", stem="reference", expected_suffix=".fasta",
                      content_addressed=True)
        first, _, digest, _ = _materialize_database_file(**kwargs)
        for target in (first, self.base / "db/reference.fasta"):
            target.write_text(">bad\nXXX\n")
            restored, _, new_digest, _ = _materialize_database_file(**kwargs)
            self.assertEqual(restored.read_bytes(), source.read_bytes())
            self.assertEqual(digest, new_digest)

    def test_diamond_index_checks_content_and_builder_identity(self) -> None:
        source = self.base / "reference.fa"
        source.write_text(">ref\nMKK\n")
        builder = self.base / "diamond"
        builder.write_text("builder version one")
        builder.chmod(0o755)
        kwargs = dict(name="ref", fasta_path=source, weight=1.0, origin=str(source),
                      sha256=hashlib.sha256(source.read_bytes()).hexdigest(), source_provenance={},
                      cache_dir=self.base / "db", database_root=self.base / "db", command=str(builder))
        def build(command: list[str], **kwargs: object) -> None:
            Path(command[-1] + ".dmnd").write_text("valid index")
        with patch("msspack.functional_annotation.run_command", side_effect=build) as invoked:
            first = _prepare_diamond_database(**kwargs)
            _prepare_diamond_database(**kwargs)
            self.assertEqual(invoked.call_count, 1)
            first.database_path.write_text("broken index")
            _prepare_diamond_database(**kwargs)
            self.assertEqual(invoked.call_count, 2)
            self.assertEqual(first.database_path.read_text(), "valid index")
            builder.write_text("builder version two")
            second = _prepare_diamond_database(**kwargs)
            self.assertEqual(invoked.call_count, 3)
            self.assertNotEqual(first.database_path, second.database_path)
            self.assertEqual(first.database_path.read_text(), "valid index")

    def test_update_rejects_common_entry_macros_without_partial_output(self) -> None:
        ann = self.base / "input.ann"
        ann.write_text("COMMON\tmisc_feature\t1..9\tnote\tsequence @@[entry]@@\n"
                       "ctg1\tsource\t1..9\torganism\tTest organism\n")
        mapping = self.base / "mapping.tsv"
        mapping.write_text("entry\taccession\tsubmitter_seqid\nctg1\tAB123456\tctg1\n")
        with self.assertRaisesRegex(MSSPackError, "COMMON entry macros"):
            prepare_update(ann_path=ann, fasta_path=self.base / "input.fa", mapping_path=mapping,
                           output_dir=self.base / "update")
        self.assertFalse((self.base / "update").exists())

    def test_semicolon_repair_precedes_doctor_and_gap_normalization(self) -> None:
        gff = self.base / "input.gff3"
        gff.write_text(gff.read_text().replace("ID=gene1", "ID=gene1;Note=alpha;beta"))
        original = self.config.read_text()
        for enabled in (False, True):
            with self.subTest(gapjust=enabled):
                self.config.write_text(original.replace("run_gapjust = false", f"run_gapjust = {str(enabled).lower()}"))
                self.assertTrue(all(check.ok for check in _input_checks(load_config(self.config))))
                result = run_all(self.config, run_busco=False, validate=False, write_report=False)
                repaired = result.pipeline.intermediate / "04.gff.semicolons-fixed.gff"
                self.assertIn("Note=alpha.beta", repaired.read_text())

    def test_pack_rejects_dangling_output_lock_without_creating_target(self) -> None:
        output = self.base.resolve() / "build/Fixture"
        output.mkdir(parents=True)
        lock = output / ".msspack-output.lock"
        target = self.base / "unrelated"
        lock.symlink_to(target)
        with self.assertRaises(MSSPackError) as error:
            run_pipeline(self.config, validate=False)
        self.assertIn(str(lock), str(error.exception))
        self.assertFalse(target.exists())
        self.assertTrue(lock.is_symlink())
        self.assertEqual(list(output.iterdir()), [lock])

    def test_output_lock_excludes_threads_across_nested_alias_and_releases_on_error(self) -> None:
        root = self.base.resolve()
        alias = root / "alias"
        alias.symlink_to(root, target_is_directory=True)

        def write(path: Path) -> None:
            with output_directory_lock(path):
                pass

        with ThreadPoolExecutor(1) as worker:
            with self.assertRaisesRegex(RuntimeError, "writer failed"):
                with output_directory_lock(root):
                    with patch.object(output_state, "try_file_lock") as os_lock:
                        write(alias)
                        with self.assertRaisesRegex(MSSPackError, "Another operation"):
                            worker.submit(write, alias).result(timeout=5)
                        os_lock.assert_not_called()
                    worker.submit(write, root / "independent").result(timeout=5)
                    raise RuntimeError("writer failed")
            self.assertNotIn(root, output_state._locks)
            worker.submit(write, alias).result(timeout=5)
        self.assertNotIn(root, output_state._locks)
        self.assertNotIn(root / "independent", output_state._locks)

    def test_output_lock_discards_reservation_if_setup_fails(self) -> None:
        root = self.config.resolve()
        with self.assertRaises(FileExistsError), output_directory_lock(root):
            self.fail("A file cannot be an output directory")
        self.assertNotIn(root, output_state._locks)

    def test_output_lock_excludes_other_process_and_releases_on_failure(self) -> None:
        code = (
            "from pathlib import Path; from msspack.output_state import output_directory_lock; "
            f"guard=output_directory_lock(Path({str(self.base)!r})); guard.__enter__()"
        )
        with output_directory_lock(self.base), output_directory_lock(self.base):
            result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=10)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("Another operation", result.stderr)
        result = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=10)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_publication_pointer_failure_retains_legacy_directory(self) -> None:
        final = self.base / "final"
        final.mkdir()
        (final / "old").write_text("old generation")
        source = self.base / "new"
        source.write_text("new generation")
        if sys.platform == "win32":
            self.skipTest("POSIX pointer failure; Windows uses directory rename")
        symlink = Path.symlink_to

        def interrupt(pointer: Path, target: Path, target_is_directory: bool) -> None:
            symlink(pointer, target, target_is_directory=target_is_directory)
            raise InterruptedError("publish failure")

        for fault in (
            patch("msspack.output_state.os.replace", side_effect=OSError("publish failure")),
            patch.object(Path, "symlink_to", interrupt),
        ):
            with fault, self.assertRaisesRegex(OSError, "publish failure"):
                publish_submission(self.base, [source])
            self.assertEqual((final / "old").read_text(), "old generation")
            self.assertFalse((self.base / ".msspack-previous-final").exists())
            self.assertEqual(list(self.base.glob(".msspack-final-*")), [])
            self.assertEqual(list((self.base / ".msspack-generations").iterdir()), [])

    def test_publication_directory_swap_restores_backup_and_allows_retry(self) -> None:
        root = self.base.resolve()
        backup = root / ".msspack-previous-final"
        generations = root / ".msspack-generations"
        source = root / "summary.json"
        source.write_text(json.dumps({"path": str(root / "old")}))
        rename = Path.rename

        def fail_install(directory: Path, target: Path) -> Path:
            if directory.parent == generations and target == root / "final":
                raise OSError("install failed")
            return rename(directory, target)

        with patch.object(output_state, "sys", platform="win32"):
            final = publish_submission(root, [source])
            self.assertFalse(final.is_symlink())
            summary = final / source.name
            self.assertEqual(json.loads(summary.read_text()), {"path": str(final / "old")})
            original = summary.read_bytes()
            final.rename(backup)  # Interrupted between directory renames.
            source.write_text("{}")
            with patch.object(Path, "rename", fail_install), self.assertRaisesRegex(
                OSError, "install failed",
            ):
                publish_submission(root, [source])
            self.assertEqual(summary.read_bytes(), original)
            self.assertFalse(backup.exists())
            self.assertEqual(list(generations.iterdir()), [])
            publish_submission(root, [source])
            self.assertEqual(json.loads(summary.read_text()), {})
            archived, = generations.iterdir()
            self.assertEqual((archived / source.name).read_bytes(), original)

    def test_publication_rejects_invalid_sources_before_reuse_or_replacement(self) -> None:
        source = self.base / "input.fa"
        other = self.base / "other"
        other.mkdir()
        duplicate = other / source.name
        duplicate.write_text("different")
        reserved = other / ".msspack-generation.json"
        reserved.write_text("{}")
        link = other / "linked"
        link.symlink_to(source)
        for label, files in (
            ("empty", []), ("repeated", [source, source]), ("duplicate", [duplicate, source]),
            ("reserved", [reserved]), ("missing", [other / "absent"]), ("directory", [other]),
            ("symlink", [link]),
        ):
            with self.subTest(label=label):
                root = self.base / label
                final = publish_submission(root, [source])
                generation = final.resolve()
                with self.assertRaises(MSSPackError):
                    publish_submission(root, files)
                self.assertEqual(final.resolve(), generation)
                self.assertEqual((final / source.name).read_bytes(), source.read_bytes())

    def test_publication_uses_destination_filesystem_for_name_collisions(self) -> None:
        source = self.base / "input.fa"
        other = self.base / "other"
        other.mkdir()
        alias = other / source.name.upper()
        alias.write_text("different")
        stamp_alias = other / ".MSSPACK-GENERATION.JSON"
        stamp_alias.write_text("{}")
        final = publish_submission(self.base, [source])
        if (final / alias.name).exists():
            generation = final.resolve()
            for files in ([source, alias], [stamp_alias]):
                with self.subTest(files=files), self.assertRaises(MSSPackError):
                    publish_submission(self.base, files)
            self.assertEqual(final.resolve(), generation)
            self.assertEqual((final / source.name).read_bytes(), source.read_bytes())
            self.assertEqual(list((final.parent / ".msspack-generations").iterdir()),
                             [] if sys.platform == "win32" else [generation])
        else:
            publish_submission(self.base, [source, alias, stamp_alias])
            for path in (source, alias, stamp_alias):
                self.assertEqual((final / path.name).read_bytes(), path.read_bytes())

    def test_publication_aborts_on_source_drift_or_incomplete_copy(self) -> None:
        copy = shutil.copy2

        def exercise(fault: str) -> None:
            root = self.base / fault
            old = self.base / "input.fa"
            final = publish_submission(root, [old])
            generation = final.resolve()
            source = root / "data"
            source.write_text("before")
            summary = root / "summary.json"
            summary.write_text('{"valid": true}')

            def faulty_copy(src: Path, dst: Path) -> None:
                copy(src, dst)
                if fault == "earlier-json" and src == source:
                    (dst.parent / summary.name).write_text("{}")
                elif src == summary:
                    if fault == "source":
                        source.write_text("edited")
                    elif fault == "truncated":
                        (dst.parent / source.name).write_bytes(b"")
                    elif fault == "missing":
                        (dst.parent / source.name).unlink()
                    elif fault == "json":
                        dst.write_text("{}")

            files = [summary, source] if fault == "earlier-json" else [source, summary]
            with patch("msspack.output_state.shutil.copy2", side_effect=faulty_copy):
                with self.assertRaises(MSSPackError):
                    publish_submission(root, files)
            self.assertEqual(final.resolve(), generation)
            self.assertEqual((final / old.name).read_bytes(), old.read_bytes())
            self.assertEqual(list(root.glob(".msspack-final-*")), [])
            self.assertEqual(list((root.resolve() / ".msspack-generations").iterdir()),
                             [] if sys.platform == "win32" else [generation])

        for fault in ("source", "truncated", "missing", "json", "earlier-json"):
            with self.subTest(fault=fault):
                exercise(fault)

    def test_publication_rebuilds_missing_or_linked_members_including_stamp(self) -> None:
        source = self.base / "input.fa"
        for name in (source.name, ".msspack-generation.json"):
            for damage in ("missing", "symlink", "hardlink"):
                with self.subTest(name=name, damage=damage):
                    root = self.base / f"{name}-{damage}"
                    final = publish_submission(root, [source])
                    member = final / name
                    original = member.read_bytes()
                    external = root / "external"
                    member.rename(external)
                    if damage == "symlink":
                        member.symlink_to(external)
                    elif damage == "hardlink":
                        member.hardlink_to(external)
                    publish_submission(root, [source])
                    self.assertFalse(member.is_symlink())
                    self.assertEqual(member.stat().st_nlink, 1)
                    self.assertEqual(member.read_bytes(), original)
                    self.assertEqual(external.read_bytes(), original)

    def test_publication_reuses_intact_generation_and_repairs_changed_public_file(self) -> None:
        source = self.base / "input.fa"
        final = publish_submission(self.base, [source])
        generation = final.resolve()
        publish_submission(self.base, [source])
        self.assertEqual(final.resolve(), generation)
        (final / source.name).write_text("changed by consumer")
        publish_submission(self.base, [source])
        self.assertEqual((final / source.name).read_bytes(), source.read_bytes())

    def test_publication_relocates_json_paths_without_changing_other_strings(self) -> None:
        for name in ('plain', 'quoted"path', 'back\\slash', '\u65e5\u672c\u8a9e'):
            with self.subTest(name=name):
                root = self.base / name
                work = root / "work"
                work.mkdir(parents=True)
                source = work / "summary.json"
                payload = {
                    "outputs": {"ann": str(work / "input.ann.txt")},
                    "nested": [str(work / "input.fasta"), None, 3],
                    "sibling": str(root / "work-other" / "result"),
                    "message": f"Read {work} for diagnostics",
                }
                source.write_text(json.dumps(payload), encoding="utf-8")
                final = publish_submission(root, [source])
                actual = json.loads((final / source.name).read_text())
                self.assertEqual(actual["outputs"]["ann"], str(final.resolve() / "input.ann.txt"))
                self.assertEqual(actual["nested"], [str(final.resolve() / "input.fasta"), None, 3])
                self.assertEqual(actual["sibling"], payload["sibling"])
                self.assertEqual(actual["message"], payload["message"])
                self.assertEqual(json.loads(source.read_text()), payload)
                generation = final.resolve()
                publish_submission(root, [source])
                self.assertEqual(final.resolve(), generation)

    def test_invalid_generation_stamp_is_rebuilt_then_reused(self) -> None:
        source = self.base / "input.fa"
        final = publish_submission(self.base, [source])
        stamp = final / ".msspack-generation.json"
        valid = stamp.read_bytes()
        # Keeping only the last schema_version would make this stamp reusable.
        ambiguous = b'{"schema_version":0,' + valid[1:]
        for data in (*INVALID_RECORDS, ambiguous):
            with self.subTest(data=data):
                stamp.write_bytes(data)
                publish_submission(self.base, [source])
                self.assertEqual(stamp.read_bytes(), valid)
                generation = final.resolve()
                publish_submission(self.base, [source])
                self.assertEqual(final.resolve(), generation)

    def test_publication_rebuilds_generations_with_legacy_json_relocation(self) -> None:
        source = self.base / "input.fa"
        final = publish_submission(self.base, [source])
        generation = final.resolve()
        stamp = final / ".msspack-generation.json"
        payload = json.loads(stamp.read_text())
        payload.pop("schema_version")
        stamp.write_text(json.dumps(payload))
        publish_submission(self.base, [source])
        if sys.platform != "win32":
            self.assertNotEqual(final.resolve(), generation)
        self.assertEqual(json.loads((final / stamp.name).read_text())["schema_version"], 1)

    def test_pack_rejects_duplicate_fasta_without_replacing_published_submission(self) -> None:
        outputs = run_pipeline(self.config, validate=False)
        original = outputs.fasta_path.read_bytes()
        fasta = self.base / "input.fa"
        fasta.write_text(fasta.read_text() + fasta.read_text())
        with self.assertRaisesRegex(MSSPackError, "Duplicate.*ctg1"):
            run_pipeline(self.config, validate=False)
        self.assertEqual(outputs.fasta_path.read_bytes(), original)

    def test_invalid_stage_record_is_rebuilt_then_reused(self) -> None:
        output = self.base / "output"

        def run() -> bool:
            return run_if_needed(
                outputs=[output], dependencies=[], action=lambda: output.write_text("ok"),
            )

        self.assertTrue(run())
        (record,) = (self.base / ".msspack-cache").glob("*.json")
        for data in INVALID_RECORDS:
            with self.subTest(data=data):
                record.write_bytes(data)
                self.assertIsNone(read_cached_object(record))
                self.assertTrue(run())
                self.assertFalse(run())

    def test_nonfinite_cache_key_leaves_previous_record_and_output_alone(self) -> None:
        output = self.base / "output"

        def run(value: float) -> bool:
            return run_if_needed(
                outputs=[output], dependencies=[], cache_key={"value": value},
                action=lambda: output.write_text(str(value)),
            )

        self.assertTrue(run(1.0))
        (record,) = (self.base / ".msspack-cache").glob("*.json")
        original = record.read_bytes()
        output.write_text("changed")  # Force a miss before the key comparison.
        with self.assertRaisesRegex(MSSPackError, "Cache key"):
            run(float("inf"))
        self.assertEqual(record.read_bytes(), original)
        self.assertEqual(output.read_text(), "changed")

    def test_invalid_manifest_excludes_retained_busco_results(self) -> None:
        self.assertTrue(busco_results_available(self.base))
        for data in INVALID_RECORDS:
            with self.subTest(data=data):
                (self.base / "build-manifest.json").write_bytes(data)
                self.assertFalse(busco_results_available(self.base))

    def test_transitive_source_change_invalidates_cache_without_version_bump(self) -> None:
        package = self.base / "package"
        package.mkdir()
        helper = package / "helper.py"
        helper.write_text("value = 1\n")
        output = self.base / "result"
        def action() -> None:
            output.write_text(helper.read_text())
        with patch("msspack.execution.__file__", str(package / "execution.py")):
            self.assertTrue(run_if_needed(outputs=[output], dependencies=[], action=action))
            self.assertFalse(run_if_needed(outputs=[output], dependencies=[], action=action))
            stat = helper.stat()
            helper.write_text("value = 2\n")
            os.utime(helper, ns=(stat.st_atime_ns, stat.st_mtime_ns))
            self.assertTrue(run_if_needed(outputs=[output], dependencies=[], action=action))
        self.assertEqual(output.read_text(), "value = 2\n")
