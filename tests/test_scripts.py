import io
import runpy
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


class ScriptSafetyTests(unittest.TestCase):
    def test_distribution_check_requires_sdist_test_data(self) -> None:
        namespace = runpy.run_path(
            str(Path(__file__).parents[1] / "scripts" / "check_distribution.py")
        )
        verify_distribution = namespace["verify_distribution"]
        with tempfile.TemporaryDirectory() as tmp_dir:
            archive_path = Path(tmp_dir) / "msspack-0.3.0.tar.gz"
            with tarfile.open(archive_path, "w:gz") as archive:
                for name in (
                    "msspack-0.3.0/LICENSE",
                    "msspack-0.3.0/THIRD_PARTY_NOTICES.md",
                ):
                    info = tarfile.TarInfo(name)
                    info.size = 0
                    archive.addfile(info, io.BytesIO())

            with self.assertRaisesRegex(ValueError, "tests/fixtures/minimal_pack/config.toml"):
                verify_distribution(archive_path)

    def test_cleanup_unlinks_artifact_alias_without_removing_its_target(self) -> None:
        script = Path(__file__).parents[1] / "scripts" / "clean_artifacts.py"
        main = runpy.run_path(str(script))["main"]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            keep = root / "data"
            keep.mkdir()
            (keep / "keep").write_text("input")
            (root / "build").symlink_to(keep, target_is_directory=True)
            with patch.dict(main.__globals__, {"ROOT": root}), patch("sys.argv", [str(script)]):
                main()
            self.assertFalse((root / "build").is_symlink())
            self.assertEqual((keep / "keep").read_text(), "input")

    def test_benchmark_refuses_to_remove_config_directory(self) -> None:
        namespace = runpy.run_path(str(Path(__file__).parents[1] / "scripts" / "benchmark_pack.py"))
        remove_output_dir = namespace["remove_output_dir"]
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack"
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = base / "config.toml"
            config_path.write_text(
                (fixture / "config.toml")
                .read_text(encoding="utf-8")
                .replace('output_dir = "build/Fixture"', 'output_dir = "."'),
                encoding="utf-8",
            )

            with self.assertRaisesRegex(ValueError, "protected"):
                remove_output_dir(config_path)

            self.assertTrue(config_path.exists())

    def test_benchmark_preserves_symlink_target_and_configured_resources(self) -> None:
        script = Path(__file__).parents[1] / "scripts" / "benchmark_pack.py"
        remove_output_dir = runpy.run_path(str(script))["remove_output_dir"]
        fixture = Path(__file__).parent / "fixtures/minimal_pack/config.toml"
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            data = base / "data"
            data.mkdir()
            sentinel = data / "reference.faa"
            sentinel.touch()
            (data / "volumes").mkdir()
            (base / "alias").symlink_to(data, target_is_directory=True)
            config = base / "config.toml"
            for output, extra in [
                ("alias", ""),
                ("data", '[databases]\nroot = "data"'),
                ("data", '[functional_annotation]\nreference_proteins = "data/reference.faa"'),
                ("data/volumes", '[functional_annotation]\ncdd_database = "data"'),
            ]:
                with self.subTest(output=output, extra=extra):
                    config.write_text(fixture.read_text().replace("build/Fixture", output) + "\n" + extra)
                    with self.assertRaises(ValueError):
                        remove_output_dir(config)
                    self.assertTrue(sentinel.is_file())
                    self.assertTrue((data / "volumes").is_dir())


if __name__ == "__main__":
    unittest.main()
