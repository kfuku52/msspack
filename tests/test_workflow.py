import contextlib
import gzip
import io
import json
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from contextvars import copy_context
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from msspack.busco import BuscoArtifacts
from msspack.cli import main
from msspack.config import load_config
from msspack.databases import DatabaseStatus
from msspack.demo import write_demo_dataset
from msspack.execution import (
    _cache_state_path,
    append_job_if_needed,
    recompute_stages,
    run_if_needed,
    run_named_jobs,
)
from msspack.pipeline import PipelineOutputs, prepare_pipeline_for_busco, run_pipeline
from msspack.pipeline_plots import PipelinePlotArtifacts, run_pipeline_plots
from msspack.report import ReportArtifacts
from msspack.utils import MSSPackError
from msspack.workflow import _check_force_compute_root, _preflight, run_all


@patch.dict("os.environ", MSSPACK_DB_DIR="")
class WorkflowTests(unittest.TestCase):
    def test_changed_approvals_during_preflight_cannot_authorize_pack(self) -> None:
        base = write_demo_dataset(Path(self.enterContext(tempfile.TemporaryDirectory())) / "demo")
        config = base / "config.toml"
        settings = load_config(config)
        supplied = {}

        def add_decisions(*args, **kwargs):
            supplied.update(settings.project.approvals)

        with (
            patch("msspack.workflow._preflight", side_effect=add_decisions),
            self.assertRaisesRegex(MSSPackError, "exceptions changed.*0 approved, 13 unresolved"),
        ):
            run_all(config, validate=False, run_busco=False, review_exceptions=supplied)
        self.assertFalse((settings.output_dir / "final").exists())
        manifest = json.loads((settings.output_dir / "build-manifest.json").read_text())
        self.assertEqual(manifest["run"]["status"], "failed")
        self.assertEqual(manifest["publications"]["nuclear"]["status"], "failed")

    def test_busco_preparation_does_not_require_the_annotation_database(self) -> None:
        base = write_demo_dataset(Path(self.enterContext(tempfile.TemporaryDirectory())) / "demo")
        config = base / "config.toml"
        config.write_text(config.read_text().replace("[functional_annotation]\nenabled = false",
                          '[functional_annotation]\nenabled=true\nswissprot_enabled=false\n'
                          'pfam_enabled=false\ncdd_enabled=true\ncdd_database="missing/Cdd"'))
        out = prepare_pipeline_for_busco(config)
        for name in ("02.gap-normalized.genome.fasta", "12.gff.final-sorted.gff"):
            self.assertGreater((out.intermediate / name).stat().st_size, 0)
        with self.assertRaisesRegex(MSSPackError, "No complete CDD database prefix.*missing/Cdd"):
            run_pipeline(config, validate=False)
        self.assertFalse((out.root / "final").exists())

    def test_busco_lineage_input_is_untouched_by_review_even_with_a_reverse_link(self) -> None:
        base = write_demo_dataset(Path(self.enterContext(tempfile.TemporaryDirectory())) / "demo")
        config = base / "config.toml"
        with config.open("a") as handle:
            handle.write('\n[busco]\nrun_cds=true\nlineage_dataset="synthetic_odb10"\n')
        settings = load_config(config)
        dataset = settings.busco_database_dir / "lineages/synthetic_odb10/dataset.cfg"
        dataset.parent.mkdir(parents=True)
        target = settings.output_dir / ".msspack-work/final/submission-decisions.toml"
        target.parent.mkdir(parents=True)
        original = b"name=synthetic_odb10\n"
        target.write_bytes(original)
        dataset.symlink_to(target)

        def compare(*args, **kwargs):
            self.assertEqual(dataset.read_bytes(), original)

        with patch("msspack.workflow._preflight"), patch("msspack.workflow.run_busco_comparison", compare):
            # An actual clash must fail before either review artifact is published.
            with patch("msspack.pipeline.review_directory", return_value=target.parent):
                with self.assertRaisesRegex(MSSPackError, "overwrite.*submission-decisions"):
                    run_all(config, validate=False)
            self.assertEqual(dataset.read_bytes(), original)
            self.assertFalse(target.with_name("submission-review.tsv").exists())
            self.assertFalse((settings.output_dir / "final").exists())
            with contextlib.redirect_stderr(io.StringIO()) as err:
                pending = run_all(config, validate=False, review_exceptions={}).pipeline
            self.assertIn("0 approved, 13 unresolved", err.getvalue())
            self.assertEqual(json.loads(pending.manifest_path.read_text())["run"]["status"], "completed")
            self.assertEqual((pending.final / target.name).read_text().count("(pending)"), 13)
            original_pair = pending.ann_path.read_bytes(), pending.fasta_path.read_bytes()
            review = (pending.final / "submission-review.tsv").read_bytes()
            result = run_all(config, validate=False)
        self.assertTrue(dataset.is_symlink())
        self.assertEqual(dataset.read_bytes(), original)
        self.assertEqual((result.pipeline.final / target.name).read_text().count("(approved)"), 13)
        self.assertEqual((result.pipeline.ann_path.read_bytes(), result.pipeline.fasta_path.read_bytes()), original_pair)
        self.assertEqual((result.pipeline.final / "submission-review.tsv").read_bytes(), review)

    def test_ordinary_run_refuses_staging_redirected_into_active_generation(self) -> None:
        base = write_demo_dataset(Path(self.enterContext(tempfile.TemporaryDirectory())) / "demo")
        config = base / "config.toml"
        out = run_pipeline(config, validate=False)
        active = out.final.resolve()
        original = {p.name: p.read_bytes() for p in active.iterdir()}
        with (base / "genome.fa").open("a") as handle:
            handle.write("ACGT\n")
        staged = out.root / ".msspack-work/final"
        staged.rename(staged.with_name("saved"))
        staged.symlink_to(active, target_is_directory=True)
        for command, options in ((run_all, {"run_busco": False, "validate": False}), (prepare_pipeline_for_busco, {})):
            with self.subTest(command=command.__name__), self.assertRaisesRegex(MSSPackError, "symlink"):
                command(config, **options)
            self.assertTrue(staged.is_symlink())
            self.assertEqual(out.final.resolve(), active)
            self.assertEqual({p.name: p.read_bytes() for p in active.iterdir()}, original)

    def test_force_compute_is_local_to_run_and_expires_on_parallel_failure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(max_workers=1) as pool:
            base = write_demo_dataset(Path(tmp) / "demo")
            root = base / "build/MSSPackDemo"
            logs = root / "logs"
            logs.mkdir(parents=True)
            other = Path(tmp) / "other"
            untouched = logs / "untouched"

            def stage(path: Path) -> bool:
                return run_if_needed(outputs=[path], dependencies=[], action=lambda: path.write_text("ok"))

            for path in (other, untouched, logs / "parser", logs / "transchecker"):
                self.assertTrue(stage(path))
            self.assertFalse(pool.submit(stage, untouched).result())
            completed = []
            contexts = []

            def validate(*args, **kwargs):
                contexts.append(copy_context())
                self.assertFalse(pool.submit(stage, untouched).result())
                self.assertFalse(stage(other))

                def check(path: Path) -> None:
                    completed.append(path.name)
                    if path.name == "parser":
                        raise MSSPackError("parser failed")
                    path.write_text("ok")

                jobs = []
                for name in ("parser", "transchecker"):
                    append_job_if_needed(
                        jobs, name=name, outputs=[logs / name], dependencies=[],
                        action=lambda path=logs / name: check(path),
                    )
                run_named_jobs(jobs, parallel=True)

            with patch("msspack.workflow.run_pipeline", side_effect=validate), self.assertRaisesRegex(
                MSSPackError, "parser failed"
            ):
                run_all(base / "config.toml", force_compute=True, run_busco=False, validate=False)
            self.assertCountEqual(completed, ["parser", "transchecker"])
            self.assertFalse(stage(untouched))
            self.assertFalse(contexts[0].run(stage, untouched))
            self.assertFalse(stage(logs / "transchecker"))
            self.assertTrue(stage(logs / "parser"))

    def test_force_checks_sibling_cache_when_output_is_the_refresh_root(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        root = base / "output"
        root.mkdir()
        (base / ".msspack-cache").symlink_to(root, target_is_directory=True)
        with recompute_stages(root), self.assertRaisesRegex(MSSPackError, r"symlink.*\.msspack-cache"):
            _cache_state_path([root])
        self.assertEqual(list(root.iterdir()), [])

    def test_force_checks_actual_stage_outputs_and_cache_before_mutation(self) -> None:
        for relative in ("owner", "owner/.msspack-cache", "owner/secondary", "record"):
            with self.subTest(relative=relative), tempfile.TemporaryDirectory() as tmp:
                base = write_demo_dataset(Path(tmp) / "demo")
                root = base / "build/MSSPackDemo"
                owner = root / "owner"
                owner.mkdir(parents=True)
                outputs = [owner / "primary", owner / "secondary"]
                for output in outputs:
                    output.write_text("keep")
                run_if_needed(outputs=outputs, dependencies=[], action=lambda: None)
                (record,) = (owner / ".msspack-cache").iterdir()
                original = record.read_bytes()
                link = record if relative == "record" else root / relative
                target = link.rename(Path(tmp) / "target")
                link.symlink_to(target, target_is_directory=target.is_dir())

                def pack(*args, paths=outputs, **kwargs):
                    run_if_needed(outputs=paths, dependencies=[], action=lambda: self.fail("unsafe write"))

                with patch("msspack.workflow.run_pipeline", side_effect=pack), self.assertRaisesRegex(
                    MSSPackError, "symlink"
                ):
                    run_all(base / "config.toml", force_compute=True, run_busco=False, validate=False)
                self.assertEqual(record.read_bytes(), original)
                self.assertTrue(link.is_symlink())

    def test_force_preserves_linked_plot_and_target(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = write_demo_dataset(Path(tmp) / "demo")
            config = base / "config.toml"
            plot = run_all(config, run_busco=False, validate=False).plots.summary_json
            target = plot.rename(Path(tmp) / "saved")
            saved = target.read_bytes()
            plot.symlink_to(target)
            with self.assertRaisesRegex(MSSPackError, "symlink"):
                run_all(config, force_compute=True, run_busco=False, validate=False)
            self.assertTrue(plot.is_symlink())
            self.assertEqual(target.read_bytes(), saved)

    def test_force_checks_expanded_root_and_allows_inactive_links(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = write_demo_dataset(Path(tmp) / "demo")
            config = base / "config.toml"
            config.write_text(config.read_text().replace("build/MSSPackDemo", "~/build/demo"))
            home = Path(tmp).resolve()
            if sys.platform == "darwin" and home.is_relative_to("/private/tmp"):
                home = Path("/tmp") / home.relative_to("/private/tmp")
            target = Path(tmp) / "target"
            target.mkdir()
            with patch.dict("os.environ", HOME=str(home), USERPROFILE=str(home)):
                self.assertEqual(Path("~").expanduser(), home)
                parent = home / "build"
                parent.symlink_to(target, target_is_directory=True)
                with self.assertRaisesRegex(MSSPackError, "symlink"):
                    run_all(config, force_compute=True, run_busco=False, validate=False)
                self.assertEqual(list(target.iterdir()), [])
                parent.unlink()
                root = parent / "demo"
                root.mkdir(parents=True)
                (root / "report").symlink_to(target, target_is_directory=True)
                (root / "busco").symlink_to(target, target_is_directory=True)
                result = run_all(
                    config, force_compute=True, run_busco=False, validate=False, write_report=False,
                )
                self.assertEqual(result.pipeline.root.resolve(), root.resolve())
                self.assertEqual(list(target.iterdir()), [])

    def test_force_checks_default_output_before_resolving_project_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = write_demo_dataset(Path(tmp) / "demo")
            config = base / "config.toml"
            target = base / "build/other"
            target.mkdir(parents=True)
            alias = base / "build/alias"
            alias.symlink_to(target, target_is_directory=True)
            config.write_text(config.read_text().replace(
                'name = "MSSPackDemo"\noutput_dir = "build/MSSPackDemo"',
                f'name = {json.dumps(str(alias))}',
            ))
            with self.assertRaisesRegex(MSSPackError, "symlink"):
                run_all(config, force_compute=True, run_busco=False, validate=False)
            self.assertEqual(list(target.iterdir()), [])

    def test_force_compute_rebuilds_only_active_stages_and_preserves_inputs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = write_demo_dataset(Path(tmp) / "demo")
            config = base / "config.toml"
            root = base / "build/MSSPackDemo"
            # Even a real cache directory may contain files the workflow doesn't own.
            genome = root / "intermediate/.msspack-cache/genome.fa"
            genome.parent.mkdir(parents=True)
            original = (base / "genome.fa").read_bytes()
            genome.write_bytes(original)
            config.write_text(config.read_text().replace('"genome.fa"', f'"{genome.relative_to(base)}"'))

            def run(force: bool) -> dict:
                result = run_all(config, run_busco=False, validate=False, force_compute=force)
                return json.loads(result.pipeline.manifest_path.read_text())["stage_summary"]

            first = run(False)
            self.assertGreater(first["count"], 0)
            generation = (root / "final").resolve()
            published = {p: p.read_bytes() for p in generation.iterdir() if p.is_file()}
            keep = [
                parent / ".msspack-cache/other.json" for parent in (
                    root / "nested/intermediate", root / "logs", root / "busco/cds",
                    root / "organelles/logs/candidate-old", root / ".msspack-generations/old",
                    root / ".msspack-work/final", root / "plots",
                )
            ]
            for path in keep:
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("keep")
            link = root / "nested/.msspack-cache"
            link.symlink_to(genome.parent, target_is_directory=True)

            forced = run(True)
            self.assertEqual(forced["ran"], first["count"])
            self.assertEqual(forced["reused"], 0)
            self.assertEqual(genome.read_bytes(), original)
            self.assertTrue(link.is_symlink())
            for path in keep:
                self.assertEqual(path.read_text(), "keep")
            for path, contents in published.items():
                self.assertEqual(path.read_bytes(), contents)
            normal = run(False)
            self.assertEqual(normal["ran"], 0)
            self.assertEqual(normal["reused"], first["count"])

    def test_force_compute_keeps_good_cache_on_failed_preflight(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = write_demo_dataset(Path(tmp) / "demo")
            config = base / "config.toml"
            with config.open("a") as handle:
                handle.write('\n[busco]\ncommand = "msspack-test-missing-busco"\n')
            result = run_all(config, run_busco=False, validate=False)
            records = list((result.pipeline.intermediate / ".msspack-cache").glob("*.json"))
            self.assertTrue(records)
            saved = {path: path.read_bytes() for path in records}
            with self.assertRaisesRegex(MSSPackError, "Preflight checks failed"):
                run_all(config, force_compute=True, validate=False)
            manifest = json.loads(result.pipeline.manifest_path.read_text())
            self.assertEqual(manifest["run"]["status"], "failed")
            for path, contents in saved.items():
                self.assertEqual(path.read_bytes(), contents)

    def test_force_compute_rejects_linked_cache_directories_and_parents(self) -> None:
        for relative in (
            "..", ".", "intermediate/.msspack-cache", "logs", "logs/.msspack-cache", ".msspack-work",
            ".msspack-work/final", ".msspack-generations", "plots", "report",
            "busco", "busco/cds", "busco/cds/logs/input.log", "busco/genome/.msspack-cache",
        ):
            with self.subTest(relative=relative), tempfile.TemporaryDirectory() as tmp:
                base = write_demo_dataset(Path(tmp) / "demo")
                config = base / "config.toml"
                with config.open("a") as handle:
                    handle.write('\n[busco]\nrun_genome = true\ncommand = "msspack-test-missing-busco"\n')
                root = base / "build/MSSPackDemo"
                target = Path(tmp) / "other-project"
                marker = target / ".msspack-cache/keep.json"
                marker.parent.mkdir(parents=True)
                marker.write_text("keep")
                link = (root / relative).resolve()
                link.parent.mkdir(parents=True, exist_ok=True)
                link.symlink_to(target, target_is_directory=True)
                with patch("msspack.workflow._preflight"), patch(
                    "msspack.workflow.run_busco_comparison", side_effect=AssertionError("unsafe path")
                ), self.assertRaisesRegex(MSSPackError, "symlink"):
                    run_all(config, force_compute=True, validate=False)
                self.assertTrue(link.is_symlink())
                self.assertEqual(marker.read_text(), "keep")
                self.assertEqual(list(target.iterdir()), [marker.parent])

    def test_full_demo_reuses_prepared_plots_for_html_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config = write_demo_dataset(Path(tmp) / "demo") / "config.toml"
            with patch("msspack.workflow.run_pipeline_plots", wraps=run_pipeline_plots) as plots:
                with patch("msspack.report.run_pipeline_plots",
                           side_effect=AssertionError("plots were already prepared")):
                    artifacts = run_all(config, run_busco=False, validate=False)
            plots.assert_called_once()
            self.assertTrue(artifacts.plots.gene_flow_svg.is_file())
            self.assertTrue(artifacts.report.index_html.is_file())
            self.assertIn("pipeline-gene-flow.sankey.svg", artifacts.report.index_html.read_text())
            manifest = json.loads(artifacts.pipeline.manifest_path.read_text())
            self.assertEqual(manifest["run"]["status"], "completed")
            self.assertEqual(manifest["databases"]["root"], str(config.parent / "msspack_db"))
            snapshot = json.loads((config.parent / "msspack_db/manifest.json").read_bytes())
            self.assertEqual(snapshot["resources"], manifest["databases"]["resources"])

    def test_shared_database_snapshots_belong_to_each_run(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            shared = base / "shared-db"
            configs = [write_demo_dataset(base / name) / "config.toml" for name in ("a", "b")]
            def run(config: Path) -> dict:
                artifacts = run_all(config, database_dir=str(shared), run_busco=False, validate=False)
                return json.loads(artifacts.pipeline.manifest_path.read_text())["databases"]
            first = run(configs[0])
            self.assertEqual(first["mode"], "shared")
            self.assertTrue(first["resources"])
            legacy = shared / "manifest.json"
            self.assertFalse(legacy.exists())
            shared.mkdir(exist_ok=True)
            legacy.write_text("{}")
            configs[1].write_text(configs[1].read_text() + '\n[busco]\nrun_cds=false\nrun_genome=false\n')
            second = run(configs[1])
            self.assertNotEqual(first["resources"], second["resources"])
            self.assertEqual(json.loads(legacy.read_text())["resources"], second["resources"])
            shared = shared.rename(base / "moved-db")
            moved = run(configs[1])
            self.assertEqual(moved["root"], str(shared))
            refreshed = json.loads((shared / "manifest.json").read_bytes())
            self.assertEqual(refreshed["root"], str(shared))
            self.assertEqual(refreshed["resources"], moved["resources"])
            first_manifest = configs[0].parent / "build/MSSPackDemo/build-manifest.json"
            self.assertEqual(json.loads(first_manifest.read_text())["databases"], first)

    def test_preflight_does_not_reread_manifests_checked_by_run(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory()))
        root = write_demo_dataset(base / "demo")
        config = load_config(root / "config.toml")
        config.tools.cache_dir = "tool-cache"
        with (
            patch.dict("os.environ", HOME=str(base), USERPROFILE=str(base)),
            patch("msspack.doctor.read_build_manifest") as read_build,
            patch("msspack.doctor.check_database_manifest") as check_database,
        ):
            _preflight(config, validate=False, run_busco=False)
            read_build.assert_not_called()
            check_database.assert_not_called()

    def test_invalid_database_manifest_stops_run_before_pack_even_on_force(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            base = write_demo_dataset(Path(tmp) / "demo")
            output = base / "build/MSSPackDemo"
            for root in (base / "local", Path(tmp) / "shared"):
                root.mkdir()
                path = root / "manifest.json"
                for force, data in ((False, b'{"owner":"another app"}'), (True, b'{"root":')):
                    with self.subTest(root=root, force=force):
                        path.write_bytes(data)
                        with (
                            patch("msspack.workflow.run_pipeline", side_effect=AssertionError("pack")),
                            self.assertRaises(MSSPackError) as error,
                        ):
                            run_all(
                                base / "config.toml", database_dir=str(root),
                                run_busco=False, validate=False, force_compute=force,
                            )
                        self.assertIn(str(path), str(error.exception))
                        self.assertIn("--db-dir", str(error.exception))
                        self.assertEqual(path.read_bytes(), data)
                        self.assertFalse((output / "final").exists())
                        run = json.loads((output / "build-manifest.json").read_bytes())["run"]
                        self.assertEqual(run["status"], "failed")

    def test_run_rechecks_shared_database_manifest_after_pipeline(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config = write_demo_dataset(Path(tmp) / "demo") / "config.toml"
            shared = Path(tmp) / "shared"
            shared.mkdir()
            path = shared / "manifest.json"
            path.write_text("{}")
            edit = b'{"owner":"another app"}'

            def edit_after_plots(config: Path) -> PipelinePlotArtifacts:
                plots = run_pipeline_plots(config)
                path.write_bytes(edit)
                return plots

            with patch("msspack.workflow.run_pipeline_plots", side_effect=edit_after_plots):
                with self.assertRaisesRegex(MSSPackError, r"manifest\.json"):
                    run_all(config, database_dir=str(shared), run_busco=False, validate=False)
            self.assertEqual(path.read_bytes(), edit)

    def test_run_all_orders_full_workflow_and_preserves_databases_on_force(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(tmp_dir)
            config_path = root / "config.toml"
            config_path.write_text(
                config_path.read_text().replace("MSSPackDemo", "Demo")
                .replace("validate_with_parser = false", "validate_with_parser = true")
                .replace("validate_with_transchecker = false", "validate_with_transchecker = true")
            )
            output_root = root / "build" / "Demo"
            prepared = output_root / "intermediate" / "prepared"
            prepared.parent.mkdir(parents=True)
            log_dir = output_root / "logs"
            log_dir.mkdir()

            def prepare() -> bool:
                return run_if_needed(outputs=[prepared], dependencies=[],
                                     action=lambda: prepared.write_text("ready"))

            validated = []

            def check(path: Path) -> None:
                validated.append(path.name)
                path.write_text("done")

            def validate() -> None:
                jobs = []
                for name in ("parser", "transchecker"):
                    log = log_dir / name
                    append_job_if_needed(
                        jobs, name=name, outputs=[log], dependencies=[prepared],
                        action=lambda path=log: check(path),
                    )
                run_named_jobs(jobs, parallel=True)

            self.assertTrue(prepare())
            validate()
            self.assertCountEqual(validated, ["parser", "transchecker"])
            validated.clear()
            self.assertFalse(prepare())
            database_root = root / "shared-db"
            database_root.mkdir()
            (database_root / "keep.db").write_text("keep\n", encoding="utf-8")
            manifest_path = output_root / "build-manifest.json"
            manifest_path.parent.mkdir(parents=True, exist_ok=True)
            manifest_path.write_text("{}\n", encoding="utf-8")
            pipeline = PipelineOutputs(
                root=output_root,
                intermediate=output_root / "intermediate",
                logs=output_root / "logs",
                final=output_root / "final",
                ann_path=output_root / "final" / "Demo.ann.txt",
                fasta_path=output_root / "final" / "Demo.fasta",
                manifest_path=manifest_path,
            )
            plots = PipelinePlotArtifacts(
                root=output_root / "plots",
                summary_json=output_root / "plots" / "summary.json",
                summary_tsv=output_root / "plots" / "summary.tsv",
                gene_flow_tsv=output_root / "plots" / "flow.tsv",
                gene_flow_svg=output_root / "plots" / "flow.svg",
                gene_flow_pdf=output_root / "plots" / "flow.pdf",
                event_counts_tsv=output_root / "plots" / "events.tsv",
                event_counts_svg=output_root / "plots" / "events.svg",
                event_counts_pdf=output_root / "plots" / "events.pdf",
                coordinate_duplicates_tsv=output_root / "plots" / "duplicates.tsv",
                coordinate_duplicates_svg=output_root / "plots" / "duplicates.svg",
                coordinate_duplicates_pdf=output_root / "plots" / "duplicates.pdf",
                name_consistency_tsv=output_root / "plots" / "names.tsv",
                name_consistency_svg=output_root / "plots" / "names.svg",
                name_consistency_pdf=output_root / "plots" / "names.pdf",
                source_consistency_tsv=output_root / "plots" / "sources.tsv",
                source_consistency_svg=output_root / "plots" / "sources.svg",
                source_consistency_pdf=output_root / "plots" / "sources.pdf",
            )
            busco = BuscoArtifacts(root=output_root / "busco", cds=None, genome=None)
            report = ReportArtifacts(
                root=output_root / "report",
                index_html=output_root / "report" / "index.html",
            )
            status = DatabaseStatus(root=database_root, mode="shared", resources=())
            calls: list[str] = []

            def run_busco(*args, **kwargs):
                calls.append("busco")
                self.assertTrue(prepare())
                return busco

            def pack(*args, **kwargs):
                calls.append("pipeline")
                self.assertFalse(prepare())
                validate()
                self.assertCountEqual(validated, ["parser", "transchecker"])
                return pipeline

            with patch("msspack.workflow._preflight"), patch(
                "msspack.workflow.run_busco_comparison",
                side_effect=run_busco,
            ) as busco_mock, patch(
                "msspack.workflow.run_pipeline",
                side_effect=pack,
            ), patch(
                "msspack.workflow.run_pipeline_plots",
                side_effect=lambda *_args, **_kwargs: calls.append("plots") or plots,
            ), patch(
                "msspack.workflow.collect_database_status",
                return_value=status,
            ), patch(
                "msspack.workflow.write_database_manifest",
            ), patch(
                "msspack.workflow._write_html_report",
                side_effect=lambda *_args, **_kwargs: calls.append("report") or report,
            ):
                artifacts = run_all(
                    root / "config.toml",
                    database_dir=str(database_root),
                    force_compute=True,
                )

            self.assertEqual(calls, ["busco", "pipeline", "plots", "report"])
            busco_mock.assert_called_once_with(
                root / "config.toml",
                force=True,
                prepare_only=True,
            )
            self.assertFalse(prepare())
            self.assertEqual((database_root / "keep.db").read_text(encoding="utf-8"), "keep\n")
            self.assertEqual(artifacts.report, report)
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(manifest["run"]["status"], "completed")
            self.assertEqual(manifest["run"]["database_mode"], "shared")
            self.assertTrue(manifest["run"]["force_compute"])
            self.assertTrue(manifest["run"]["validation_enabled"])
            self.assertIsNone(manifest["run"]["error"])

    def test_force_compute_refuses_output_root_containing_protected_paths(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            cache_dir = root / "project" / "intermediate" / ".msspack-cache"
            cache_dir.mkdir(parents=True)
            (cache_dir / "cached.json").write_text("{}\n", encoding="utf-8")

            with self.assertRaises(MSSPackError):
                _check_force_compute_root(
                    root,
                    protected_paths=(root / "project",),
                )

            with self.assertRaises(MSSPackError):
                _check_force_compute_root(
                    root / "project", protected_paths=(), protected_trees=(root,),
                )
            self.assertTrue(cache_dir.is_dir())

    def test_force_compute_refuses_system_temporary_root(self) -> None:
        with self.assertRaises(MSSPackError):
            _check_force_compute_root(
                Path(tempfile.gettempdir()),
                protected_paths=(),
            )

    def test_failed_run_updates_run_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(tmp_dir)
            output_root = root / "build" / "MSSPackDemo"
            manifest_path = output_root / "build-manifest.json"
            pipeline = SimpleNamespace(manifest_path=manifest_path)
            status = DatabaseStatus(root=root / "database", mode="project", resources=())
            with patch("msspack.workflow._preflight"), patch(
                "msspack.workflow.run_pipeline",
                return_value=pipeline,
            ), patch(
                "msspack.workflow.run_pipeline_plots",
                side_effect=RuntimeError("injected plot failure"),
            ), patch(
                "msspack.workflow.collect_database_status",
                return_value=status,
            ):
                with self.assertRaisesRegex(RuntimeError, "injected plot failure"):
                    run_all(
                        root / "config.toml",
                        run_busco=False,
                        validate=False,
                        write_report=False,
                    )

            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(manifest["run"]["status"], "failed")
            self.assertEqual(manifest["run"]["error"], "injected plot failure")
            self.assertIsNotNone(manifest["run"]["finished_at"])
            self.assertFalse(manifest["run"]["busco_enabled"])
            self.assertFalse(manifest["run"]["validation_enabled"])

    def test_run_all_skips_busco_when_config_disables_both_modes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config_path = root / "config.toml"
            with config_path.open("a", encoding="utf-8") as handle:
                handle.write(
                    '\n[busco]\nrun_cds = false\nrun_genome = false\n'
                    'command = "msspack-test-missing-busco"\n'
                )
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(["doctor", "--config", str(config_path)]), 0)
                self.assertEqual(main(["run", "--config", str(config_path)]), 0)
            output_root = root / "build" / "MSSPackDemo"
            manifest = json.loads((output_root / "build-manifest.json").read_text())
            self.assertEqual(manifest["run"]["status"], "completed")
            self.assertFalse(manifest["run"]["busco_enabled"])
            self.assertTrue((output_root / "final" / "MSSPACK_TEST_GENE.ann.txt").is_file())
            self.assertTrue((output_root / "report" / "index.html").is_file())
            self.assertFalse((output_root / "busco").exists())
            # Explicit BUSCO still requires a mode after resolving CLI overrides.
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr), patch(
                "msspack.busco._prepare_busco_lineage_database"
            ) as prepare:
                self.assertEqual(main(["busco", "--config", str(config_path)]), 1)
                prepare.assert_not_called()
                self.assertIn("--cds", stderr.getvalue())
                prepare.side_effect = MSSPackError("reached enabled BUSCO preparation")
                self.assertEqual(main(["busco", "--config", str(config_path), "--cds"]), 1)
                prepare.assert_called_once()
                self.assertTrue(prepare.call_args.kwargs["busco"].run_cds)

    def test_doctor_and_run_report_truncated_gff_in_preflight(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = root / "config.toml"
            damaged = root / "annotation.gff3.gz"
            damaged.write_bytes(gzip.compress((root / "annotation.gff3").read_bytes())[:-1])
            config.write_text(
                config.read_text().replace('gff = "annotation.gff3"', f'gff = "{damaged.name}"')
                + "\n[busco]\nrun_cds = false\nrun_genome = false\n"
            )
            for command in ("doctor", "run"):
                with self.subTest(command=command):
                    output = io.StringIO()
                    with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
                        self.assertEqual(main([command, "--config", str(config)]), 1)
                    self.assertIn(f"[MISSING] input format: {damaged}", output.getvalue())
                    self.assertNotIn("Traceback", output.getvalue())
            manifest = json.loads((root / "build/MSSPackDemo/build-manifest.json").read_text())
            self.assertEqual(manifest["run"]["status"], "failed")
            self.assertIn("Preflight checks failed", manifest["run"]["error"])

    def test_doctor_and_run_require_busco_but_no_busco_overrides_preflight(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = write_demo_dataset(Path(tmp_dir) / "demo")
            config_path = root / "config.toml"
            with config_path.open("a", encoding="utf-8") as handle:
                handle.write(
                    '\n[busco]\ncommand = "msspack-test-missing-busco"\n'
                    'download_path = "blocked-busco-cache"\n'
                )
            (root / "blocked-busco-cache").write_text("not a directory")
            for command in ("doctor", "run"):
                with self.subTest(command=command):
                    output = io.StringIO()
                    with contextlib.redirect_stdout(output), contextlib.redirect_stderr(output):
                        self.assertEqual(main([command, "--config", str(config_path)]), 1)
                    self.assertIn("[MISSING] BUSCO:", output.getvalue())
                    self.assertIn("[MISSING] BUSCO database root:", output.getvalue())
            with contextlib.redirect_stdout(io.StringIO()):
                self.assertEqual(main(["run", "--config", str(config_path), "--no-busco"]), 0)
            manifest_path = root / "build" / "MSSPackDemo" / "build-manifest.json"
            manifest = json.loads(manifest_path.read_text())
            self.assertEqual(manifest["run"]["status"], "completed")
            self.assertFalse(manifest["run"]["busco_enabled"])
