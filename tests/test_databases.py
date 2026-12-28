import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from msspack.config import load_config
from msspack.databases import (
    collect_database_status,
    render_database_status,
    require_cdd_prefix,
    write_database_manifest,
)
from msspack.demo import write_demo_dataset
from msspack.doctor import run_doctor
from msspack.functional_annotation import _prepare_pfam_database
from msspack.utils import MSSPackError


@patch.dict("os.environ", MSSPACK_DB_DIR="")
class DatabaseStatusTests(unittest.TestCase):
    def test_detects_pfam_indexes_created_by_current_database_builder(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            demo_root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(demo_root / "config.toml")
            source = demo_root / "pfam.hmm"
            source.write_text("HMMER3/f\nNAME Demo\nACC PF00001.1\nDESC Test domain\n//\n")
            config.functional_annotation.pfam_hmm = str(source)
            config.functional_annotation.hmmpress_command = "/usr/bin/true"

            def press(command: list[str], **kwargs: object) -> None:
                for suffix in (".h3f", ".h3i", ".h3m", ".h3p"):
                    Path(command[-1] + suffix).write_bytes(b"index")

            with patch("msspack.functional_annotation.run_command", side_effect=press):
                indexed, _, _ = _prepare_pfam_database(
                    config=config.functional_annotation, base_dir=demo_root,
                    cache_dir=config.database_dir,
                )
            pfam = next(item for item in collect_database_status(config).resources if item.name == "Pfam")
            self.assertTrue(pfam.ready)
            Path(str(indexed) + ".h3p").unlink()
            pfam = next(item for item in collect_database_status(config).resources if item.name == "Pfam")
            self.assertFalse(pfam.ready)

    def test_cdd_discovery_skips_incomplete_indexes_and_mismatched_volumes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            first, second = root / "a", root / "b"
            first.mkdir()
            second.mkdir()
            (first / "Cdd.aux").touch()
            (second / "Cdd.pal").write_text('DBLIST "Cdd.00" Cdd.01\n')
            for name in ("Cdd.00.aux", "Cdd.00.freq", "Cdd.00.loo", "Cdd.01.rps"):
                (second / name).touch()
            with self.assertRaises(MSSPackError):
                require_cdd_prefix(root)
            (second / "Cdd.01.rps").rename(second / "Cdd.00.rps")
            with self.assertRaisesRegex(MSSPackError, r"Cdd\.01\.rps"):
                require_cdd_prefix(root)
            demo = write_demo_dataset(root / "demo")
            config = load_config(demo / "config.toml")
            annotation = config.functional_annotation
            annotation.enabled = annotation.cdd_enabled = True
            annotation.cdd_database = str(second)
            self.assertIn("Cdd.01.rps", render_database_status(collect_database_status(config)))
            check = next(check for check in run_doctor(config) if check.name == "functional annotation CDD database")
            self.assertFalse(check.ok)
            self.assertIn("Cdd.01.rps", check.detail)
            for suffix in (".aux", ".freq", ".loo", ".rps"):
                (second / ("Cdd.01" + suffix)).touch()
            self.assertEqual(require_cdd_prefix(root), second / "Cdd")
            for suffix in (".aux", ".freq", ".loo", ".rps"):
                (second / ("Cdd" + suffix)).touch()
            (second / "Cdd.pal").unlink()
            self.assertEqual(require_cdd_prefix(root), second / "Cdd")

    def test_reports_project_database_root_and_writes_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            demo_root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(demo_root / "config.toml")
            status = collect_database_status(config)

            self.assertEqual(status.root, demo_root / "msspack_db")
            self.assertEqual(status.mode, "project")
            self.assertIn(f"Database root: {demo_root / 'msspack_db'}", render_database_status(status))

            manifest_path = write_database_manifest(config)
            payload = json.loads(manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(payload["root"], str(demo_root / "msspack_db"))
            self.assertEqual(payload["mode"], "project")
            self.assertTrue(payload["resources"])

    def test_explicit_write_creates_shared_database_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_demo_dataset(Path(tmp) / "demo") / "config.toml")
            shared = Path(tmp).resolve() / "shared"
            with patch.dict("os.environ", MSSPACK_DB_DIR=str(shared)):
                path = write_database_manifest(config)
            self.assertEqual(path, shared / "manifest.json")
            snapshot = json.loads(path.read_bytes())
            self.assertEqual(snapshot["mode"], "shared")
            self.assertEqual(snapshot["root"], str(shared))
            self.assertTrue(snapshot["resources"])

    def test_database_manifest_writer_preserves_unrecognized_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_demo_dataset(Path(tmp) / "demo") / "config.toml")
            path = write_database_manifest(config)
            snapshot = {"schema_version": 1, "root": "old", "mode": "shared", "resources": []}
            invalid = [b'{"owner":"another app"}', b'{"root":', b'[]', b'\xff']
            for change in (
                {"schema_version": 2}, {"schema_version": True}, {"root": ""},
                {"mode": "other"}, {"resources": {}}, {"resources": [{"owner": "other"}]},
                {"owner": "other"},
            ):
                invalid.append(json.dumps({**snapshot, **change}).encode())
            for data in invalid:
                with self.subTest(data=data):
                    path.write_bytes(data)
                    with self.assertRaises(MSSPackError) as error:
                        write_database_manifest(config)
                    self.assertIn(str(path), str(error.exception))
                    self.assertEqual(path.read_bytes(), data)
            ambiguous = b'{"mode":"project",' + json.dumps(snapshot).encode()[1:]
            for data, diagnostic in (
                (b'{"x":1e9999}', "finite"),
                (ambiguous, "Duplicate JSON key.*mode"),
            ):
                with self.subTest(data=data):
                    path.write_bytes(data)
                    with self.assertRaisesRegex(MSSPackError, diagnostic) as error:
                        write_database_manifest(config)
                    self.assertIn(str(path), str(error.exception))
                    self.assertEqual(path.read_bytes(), data)

    def test_database_manifest_writer_rejects_links_and_special_files_before_open(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config = load_config(write_demo_dataset(Path(tmp) / "demo") / "config.toml")
            status = collect_database_status(config)
            status.root.mkdir()
            path = status.root / "manifest.json"
            target = status.root / "other.json"

            def rejected() -> None:
                before = path.lstat()
                with patch("builtins.open", side_effect=AssertionError("opened manifest")):
                    with self.assertRaisesRegex(MSSPackError, r"manifest\.json"):
                        write_database_manifest(config, status=status)
                self.assertTrue(os.path.samestat(before, path.lstat()))

            path.symlink_to(target)
            rejected()
            target.write_text("{}")
            rejected()
            path.unlink()
            path.hardlink_to(target)
            rejected()
            path.unlink()
            self.assertEqual(target.read_text(), "{}")
            if hasattr(os, "mkfifo"):
                os.mkfifo(path)
                rejected()
                path.unlink()
            path.mkdir()
            rejected()

    def test_detects_prepared_annotation_databases(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            demo_root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(demo_root / "config.toml")
            root = config.database_dir
            swissprot = root / "diamond" / "swissprot" / "swissprot.dmnd"
            swissprot.parent.mkdir(parents=True)
            swissprot.write_bytes(b"database")
            pfam = root / "pfam" / "objects" / "digest.hmm"
            pfam.parent.mkdir(parents=True)
            pfam.write_text("HMMER3/f\n", encoding="utf-8")
            for suffix in (".h3f", ".h3i", ".h3m", ".h3p"):
                Path(str(pfam) + suffix).write_bytes(b"index")

            status = collect_database_status(config)
            swissprot_resource = next(
                item for item in status.resources if item.name == "Swiss-Prot"
            )
            pfam_resource = next(item for item in status.resources if item.name == "Pfam")

            self.assertFalse(swissprot_resource.enabled)
            self.assertTrue(swissprot_resource.ready)
            self.assertFalse(pfam_resource.enabled)
            self.assertTrue(pfam_resource.ready)
            rendered = render_database_status(status)
            self.assertIn("Swiss-Prot: disabled (cached)", rendered)
            self.assertIn("Pfam: disabled (cached)", rendered)

    def test_requires_complete_busco_lineage_and_finds_versioned_cdd(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            demo_root = write_demo_dataset(Path(tmp_dir) / "demo")
            config = load_config(demo_root / "config.toml")
            config.busco.lineage_dataset = "eukaryota_odb12"
            lineage = config.busco_database_dir / "lineages" / "eukaryota_odb12"
            lineage.mkdir(parents=True)
            (lineage / "ancestral").write_text("partial\n", encoding="utf-8")

            cdd_prefix = (
                config.database_dir
                / "cdd"
                / "database-versions"
                / ("a" * 64)
                / "little_endian"
                / "Cdd"
            )
            cdd_prefix.parent.mkdir(parents=True)
            for suffix in (".aux", ".freq", ".loo", ".rps"):
                Path(str(cdd_prefix) + suffix).write_text(
                    f"{suffix}\n",
                    encoding="utf-8",
                )
            cdd_data = (
                config.database_dir
                / "cdd"
                / "data-versions"
                / ("b" * 64)
            )
            cdd_data.mkdir(parents=True)
            for name in (
                "cddid.tbl",
                "cdtrack.txt",
                "family_superfamily_links",
                "cddannot.dat",
                "cddannot_generic.dat",
                "bitscore_specific.txt",
            ):
                (cdd_data / name).write_text(f"{name}\n", encoding="utf-8")
            (cdd_data / "provenance.json").write_text("{}\n", encoding="utf-8")

            status = collect_database_status(config)
            busco = next(item for item in status.resources if item.name.startswith("BUSCO "))
            cdd = next(item for item in status.resources if item.name == "CDD")
            self.assertFalse(busco.ready)
            self.assertTrue(cdd.ready)

            (lineage / "dataset.cfg").write_text("[busco]\n", encoding="utf-8")
            status = collect_database_status(config)
            busco = next(item for item in status.resources if item.name.startswith("BUSCO "))
            self.assertTrue(busco.ready)
