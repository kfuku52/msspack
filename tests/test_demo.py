import contextlib
import io
import json
import os
import tempfile
import tomllib
import unittest
from pathlib import Path
from unittest.mock import patch

from msspack.cli import main
from msspack.config import load_config
from msspack.demo import DEMO_FILENAMES, write_demo_dataset
from msspack.fasta import iter_fasta
from msspack.pipeline import run_pipeline
from msspack.report import run_html_report
from msspack.utils import MSSPackError


class DemoDatasetTests(unittest.TestCase):
    def test_write_demo_dataset_copies_all_files_and_requires_force(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            destination = Path(tmp_dir) / "demo"

            output = write_demo_dataset(destination)

            self.assertEqual(output, destination.resolve())
            self.assertEqual(
                {path.name for path in destination.iterdir()},
                set(DEMO_FILENAMES),
            )
            marker = destination / "config.toml"
            marker.write_text("do not overwrite\n", encoding="utf-8")
            with self.assertRaisesRegex(MSSPackError, "Refusing to overwrite"):
                write_demo_dataset(destination)
            self.assertEqual(marker.read_text(encoding="utf-8"), "do not overwrite\n")

            write_demo_dataset(destination, force=True)
            self.assertIn("[project]", marker.read_text(encoding="utf-8"))

    def test_demo_force_replaces_only_the_named_link(self) -> None:
        for dangling in (False, True):
            with self.subTest(dangling=dangling), tempfile.TemporaryDirectory() as tmp:
                root = Path(tmp).resolve()
                destination = root / "demo"
                destination.mkdir()
                alias = root / "alias"
                alias.symlink_to(destination, target_is_directory=True)
                target = destination / "unrelated"
                if not dangling:
                    target.write_bytes(b"keep me")
                link = destination / "config.toml"
                link.symlink_to(target)

                with self.assertRaisesRegex(MSSPackError, "config.toml"):
                    write_demo_dataset(alias)
                self.assertEqual(link.readlink(), target)
                self.assertFalse((destination / "README.md").exists())

                self.assertEqual(write_demo_dataset(alias, force=True), destination)
                self.assertTrue(alias.is_symlink())
                self.assertFalse(link.is_symlink())
                self.assertIn("[project]", link.read_text(encoding="utf-8"))
                if dangling:
                    self.assertFalse(target.exists())
                else:
                    self.assertEqual(target.read_bytes(), b"keep me")

    def test_demo_refuses_a_dangling_destination_directory_link(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            destination = Path(tmp) / "demo"
            target = Path(tmp) / "missing"
            destination.symlink_to(target, target_is_directory=True)
            for force in (False, True):
                with self.assertRaisesRegex(MSSPackError, "not a directory"):
                    write_demo_dataset(destination, force=force)
                self.assertEqual(destination.readlink(), target)
                self.assertFalse(target.exists())

    def test_demo_preflights_invalid_targets_before_overwriting(self) -> None:
        targets = [(Path.mkdir, Path.is_dir)]
        if hasattr(os, "mkfifo"):
            targets.append((os.mkfifo, Path.is_fifo))
        for create, check in targets:
            with self.subTest(create=create), tempfile.TemporaryDirectory() as tmp:
                destination = Path(tmp)
                previous = destination / DEMO_FILENAMES[0]
                previous.write_bytes(b"previous version")
                invalid = destination / DEMO_FILENAMES[-1]
                create(invalid)
                with self.assertRaisesRegex(MSSPackError, invalid.name):
                    write_demo_dataset(destination, force=True)
                self.assertTrue(check(invalid))
                self.assertEqual(previous.read_bytes(), b"previous version")
                self.assertEqual(set(destination.iterdir()), {previous, invalid})

    def test_missing_last_resource_leaves_demo_untouched(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            resources = root / "demo_data"
            resources.mkdir()
            for name in DEMO_FILENAMES[:-1]:
                (resources / name).write_bytes(b"new version")
            destination = root / "demo"
            destination.mkdir()
            previous = destination / DEMO_FILENAMES[0]
            previous.write_bytes(b"previous version")
            with patch("msspack.demo.importlib.resources.files", return_value=root):
                with self.assertRaisesRegex(MSSPackError, DEMO_FILENAMES[-1]):
                    write_demo_dataset(destination, force=True)
            self.assertEqual(previous.read_bytes(), b"previous version")
            self.assertEqual(list(destination.iterdir()), [previous])

    def test_demo_metadata_is_deliberately_non_submittable_and_pseudonymized(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            destination = write_demo_dataset(Path(tmp_dir) / "demo")
            text = "\n".join(
                (destination / filename).read_text(encoding="utf-8") for filename in DEMO_FILENAMES
            )

            for forbidden in (
                "Pluau",
                "Plumbago",
                "ptg000",
                "PRJDB42760",
                "SAMD01944293",
                "DRR1076161",
            ):
                self.assertNotIn(forbidden, text)
            self.assertIn("Msspackia fictitia", text)
            self.assertIn("NOT_FOR_SUBMISSION", text)

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_demo_core_pipeline_plot_and_report_match_expected_events(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            destination = write_demo_dataset(Path(tmp_dir) / "demo")
            config_path = destination / "config.toml"

            outputs = run_pipeline(config_path, validate=False)
            plots_dir = outputs.root / "plots"
            plots_dir.mkdir()
            legacy_paths = [
                plots_dir / f"pipeline-gene-overlap.{ext}" for ext in ("tsv", "svg", "pdf")
            ]
            for path in legacy_paths:
                path.write_text("obsolete plot\n", encoding="utf-8")
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                self.assertEqual(main(["plot", "--config", str(config_path), "--force"]), 0)
                self.assertEqual(main(["report", "--config", str(config_path)]), 0)
            manifest = json.loads(outputs.manifest_path.read_text(encoding="utf-8"))
            plots = manifest["plots"]["pipeline"]
            for key in (
                "summary_json",
                "summary_tsv",
                "gene_flow_tsv",
                "gene_flow_svg",
                "gene_flow_pdf",
                "event_counts_tsv",
                "event_counts_svg",
                "event_counts_pdf",
            ):
                self.assertTrue(Path(plots[key]).is_file(), key)
            for extension in ("tsv", "svg", "pdf"):
                self.assertTrue(Path(plots["coordinate_duplicates"][extension]).is_file())
            self.assertEqual(plots["coordinate_duplicates"]["total_removed_genes"], 1)
            self.assertTrue(all(not path.exists() for path in legacy_paths))
            self.assertIn(plots["gene_flow_svg"], stdout.getvalue())
            self.assertIn(manifest["report"]["index_html"], stdout.getvalue())

            expected = json.loads(
                (destination / "expected-summary.json").read_text(encoding="utf-8")
            )["metrics"]
            actual = json.loads(Path(plots["summary_json"]).read_text(encoding="utf-8"))["metrics"]
            for metric, value in expected.items():
                self.assertEqual(actual[metric], value, metric)
            self.assertTrue(outputs.ann_path.is_file())
            self.assertTrue(outputs.fasta_path.is_file())
            self.assertTrue(Path(manifest["report"]["index_html"]).is_file())
            duplicate_svg = Path(plots["coordinate_duplicates"]["svg"]).read_text(encoding="utf-8")
            self.assertIn("MSSPACK_TEST_GENE_0006", duplicate_svg)
            self.assertIn("MSSPACK_TEST_GENE_0007", duplicate_svg)
            self.assertIn(
                "MSSPACK_TEST_GENE_0010",
                (outputs.logs / "16.mss-cds-to-misc.changed-gene-ids.txt").read_text(
                    encoding="utf-8"
                ),
            )
            self.assertIn(
                "\tmisc_feature\t",
                outputs.ann_path.read_text(encoding="utf-8"),
            )

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_demo_report_groups_metrics_by_pack_stage_on_first_build_and_reuse(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            config = write_demo_dataset(Path(tmp_dir) / "demo") / "config.toml"
            for execution in ("Ran", "Reused"):
                with self.subTest(execution=execution):
                    outputs = run_pipeline(config, validate=False)
                    html = run_html_report(config).index_html.read_text(encoding="utf-8")
                    manifest = json.loads(outputs.manifest_path.read_text(encoding="utf-8"))
                    stages = manifest["stages"]
                    self.assertTrue(all(s["ran"] == (execution == "Ran") for s in stages))
                    table = html.split('aria-label="Stage metrics"', 1)[1].split("</table>")[0]
                    groups = table.split("<tbody>")[1:]
                    self.assertEqual(len(groups), len(stages))
                    for stage, group in zip(stages, groups, strict=True):
                        self.assertIn(stage["name"], group)
                        self.assertEqual(group.count(execution), 1)
                        metrics = [Path(p).name for p in stage["outputs"] if p.endswith(".metrics.json")]
                        self.assertEqual(group.count(".metrics.json"), len(metrics))
                        for name in metrics:
                            self.assertIn(f'href="../logs/{name}"', group)
                    self.assertIn("02.gapjust-skip", table)
                    self.assertIn("skipped", table)
                    self.assertIn('scope="rowgroup" rowspan="2"', table)
                    self.assertIn("18.review-submission", table)
                    self.assertIn("No metrics recorded", table)

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_exact_demo_reviews_cover_core_and_five_local_reference_hits(self) -> None:
        destination = write_demo_dataset(Path(self.enterContext(tempfile.TemporaryDirectory())) / "demo")
        reference = {r.sequence: r for r in iter_fasta(destination / "reference.faa")}

        def mock_search(args, **kwargs):
            if args[1] == "makedb":
                Path(args[args.index("--db") + 1] + ".dmnd").touch()
                return
            hits = []
            if "--id" not in args:  # No close-family peers in this synthetic case.
                for query in iter_fasta(Path(args[args.index("--query") + 1])):
                    if query.sequence in reference:
                        ref = reference[query.sequence]
                        hits.append(
                            f"{query.id}\t{ref.id}\t100\t{len(query.sequence)}\t{len(ref.sequence)}\t100\t100\t1e-50"
                            f"\t300\t{ref.description}\n"
                        )
                self.assertEqual(len(hits), 5)
            Path(args[args.index("--out") + 1]).write_text("".join(hits))

        core = run_pipeline(destination / "config.toml", validate=False)
        with (
            patch("msspack.functional_annotation.run_command", mock_search),
            patch("msspack.annotation_consistency.run_command", mock_search),
            patch("msspack.annotation_consistency._diamond_version", return_value="test"),
        ):
            functional = run_pipeline(destination / "config.functional.toml", validate=False)
        recorded = {}
        for result, count, name in ((core, 13, "config.toml"), (functional, 14, "config.functional.toml")):
            audit = tomllib.loads((result.final / "submission-decisions.toml").read_text())
            self.assertEqual(len(audit["approvals"]), count)
            self.assertTrue(all(audit["approvals"].values()))
            self.assertEqual(audit["approvals"], load_config(destination / name).project.approvals)
            recorded.update(audit["approvals"])
        self.assertEqual(len(recorded), 27)
        self.assertEqual(recorded, tomllib.loads((destination / "review.toml").read_text())["approvals"])

    def test_functional_config_uses_only_the_local_reference(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            destination = write_demo_dataset(Path(tmp_dir) / "demo")

            config = load_config(destination / "config.functional.toml")

            annotation = config.functional_annotation
            self.assertTrue(annotation.enabled)
            self.assertEqual(annotation.reference_proteins, "reference.faa")
            self.assertTrue((destination / annotation.reference_proteins).is_file())
            self.assertFalse(annotation.swissprot_enabled)
            self.assertFalse(annotation.uniref90_enabled)
            self.assertFalse(annotation.pfam_enabled)
            self.assertFalse(annotation.cdd_enabled)
            self.assertFalse(annotation.taxonomy.enabled)


if __name__ == "__main__":
    unittest.main()
