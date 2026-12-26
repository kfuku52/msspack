import io
import runpy
import shutil
import stat
import tarfile
import tempfile
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"


class DistributionTests(unittest.TestCase):
    def setUp(self) -> None:
        root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        scripts = root / "scripts"
        scripts.mkdir()
        script = shutil.copy(SCRIPTS / "check_distribution.py", scripts)
        checker = runpy.run_path(str(script))
        self.verify = checker["verify_distribution"]
        self.package_files = set(checker["_PACKAGE_FILES"])
        self.sdist_files = checker["_SDIST_FILES"]
        self.wheel = root / "msspack-0.3.0-py3-none-any.whl"
        self.sdist = root / "msspack-0.3.0.tar.gz"

    def _write_wheel(self, omit: str = "", extra: str | zipfile.ZipInfo | None = None) -> None:
        with zipfile.ZipFile(self.wheel, "w") as archive:
            for name in (
                *sorted(self.package_files),
                "msspack-0.3.0.dist-info/licenses/LICENSE",
                "msspack-0.3.0.dist-info/licenses/THIRD_PARTY_NOTICES.md",
            ):
                if name != omit:
                    archive.writestr(name, b"")
            if extra is not None:
                archive.writestr(extra, b"target")

    def _write_sdist(self, omit: str = "", extra: tarfile.TarInfo | None = None) -> None:
        with tarfile.open(self.sdist, "w:gz") as archive:
            package = (f"src/{name}" for name in sorted(self.package_files))
            for name in ("LICENSE", "THIRD_PARTY_NOTICES.md", *self.sdist_files, *package):
                if name != omit:
                    archive.addfile(tarfile.TarInfo(f"msspack-0.3.0/{name}"))
            if extra is not None:
                archive.addfile(extra)

    def test_setuptools_layouts(self) -> None:
        self._write_wheel()
        self._write_sdist()
        self.verify(self.wheel)
        self.verify(self.sdist)

    def test_both_layouts_require_source_modules_and_runtime_files(self) -> None:
        modules = (
            "msspack/__init__.py",
            "msspack/cli.py",
            "msspack/report_html.py",
            "msspack/mss_converter/render.py",
            "msspack/new_package/future.py",
        )
        for name in modules:
            source = self.wheel.parent / "src" / name
            source.parent.mkdir(parents=True, exist_ok=True)
            source.write_text("raise AssertionError('must not import')\n")
        self.package_files.update(modules)
        self._write_wheel()
        self._write_sdist()
        self.verify(self.wheel)
        self.verify(self.sdist)

        for name in (
            *modules,
            "msspack/submission_update.py",
            "msspack/py.typed",
            "msspack/templates/msspack.example.toml",
            "msspack/demo_data/config.toml",
        ):
            with self.subTest(wheel=name):
                self._write_wheel(omit=name)
                with self.assertRaisesRegex(ValueError, name):
                    self.verify(self.wheel)
            with self.subTest(sdist=name):
                self._write_sdist(omit=f"src/{name}")
                with self.assertRaisesRegex(ValueError, f"msspack-0.3.0/src/{name}"):
                    self.verify(self.sdist)

    def test_later_link_cannot_replace_a_required_file(self) -> None:
        link = zipfile.ZipInfo("msspack/py.typed")
        link.create_system = 3
        link.external_attr = stat.S_IFLNK << 16
        with self.assertWarnsRegex(UserWarning, "Duplicate name"):
            self._write_wheel(extra=link)
        alias = tarfile.TarInfo("msspack-0.3.0/LICENSE")
        alias.type = tarfile.SYMTYPE
        alias.linkname = "THIRD_PARTY_NOTICES.md"
        self._write_sdist(extra=alias)
        for path, required in ((self.wheel, "msspack/py.typed"), (self.sdist, "LICENSE")):
            with self.subTest(path=path), self.assertRaisesRegex(ValueError, required):
                self.verify(path)

    def test_wheel_requires_package_and_license_paths(self) -> None:
        module = "msspack/workflow.py"
        license_path = "msspack-0.3.0.dist-info/licenses/LICENSE"
        for required, misplaced in (
            (module, "src/" + module),
            (module, "../" + module),
            (license_path, "LICENSE"),
            (license_path, "msspack-0.4.0.dist-info/licenses/LICENSE"),
            (license_path, "other/" + license_path),
        ):
            with self.subTest(misplaced=misplaced):
                self._write_wheel(required, misplaced)
                with self.assertRaisesRegex(ValueError, Path(required).name):
                    self.verify(self.wheel)

    def test_wheel_requires_regular_files(self) -> None:
        for mode, flags in ((stat.S_IFLNK, 0), (stat.S_IFDIR, 0), (0, stat.FILE_ATTRIBUTE_DIRECTORY)):
            with self.subTest(mode=mode, flags=flags):
                entry = zipfile.ZipInfo("msspack/py.typed")
                entry.create_system = 3
                entry.external_attr = (mode << 16) | flags
                self._write_wheel(entry.filename, entry)
                with self.assertRaisesRegex(ValueError, "msspack/py.typed"):
                    self.verify(self.wheel)

    def test_distribution_check_requires_sdist_test_data(self) -> None:
        required = "tests/fixtures/minimal_pack/config.toml"
        for prefix in (None, "", "other-0.3.0/", "msspack-0.3.0/extra/", "msspack-0.3.0/../"):
            with self.subTest(prefix=prefix):
                extra = tarfile.TarInfo(prefix + required) if prefix is not None else None
                self._write_sdist(required, extra)
                with self.assertRaisesRegex(ValueError, required):
                    self.verify(self.sdist)

    def test_sdist_requires_regular_files(self) -> None:
        for kind in (tarfile.DIRTYPE, tarfile.SYMTYPE, tarfile.LNKTYPE, tarfile.FIFOTYPE):
            with self.subTest(kind=kind):
                entry = tarfile.TarInfo("msspack-0.3.0/LICENSE")
                entry.type = kind
                entry.linkname = "THIRD_PARTY_NOTICES.md"
                self._write_sdist("LICENSE", entry)
                with self.assertRaisesRegex(ValueError, "LICENSE"):
                    self.verify(self.sdist)


class CleanupTests(unittest.TestCase):
    def setUp(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.root = base / "repo"
        scripts = self.root / "scripts"
        scripts.mkdir(parents=True)
        script = shutil.copy(SCRIPTS / "clean_artifacts.py", scripts)
        self.main = runpy.run_path(str(script))["main"]

    def _clean(self, *args: str) -> list[str]:
        output = io.StringIO()
        with patch("sys.argv", ["clean_artifacts.py", *args]), redirect_stdout(output):
            self.assertEqual(self.main(), 0)
        return output.getvalue().splitlines()

    def test_cleanup_unlinks_artifact_alias_without_removing_its_target(self) -> None:
        keep = self.root.parent / "data"
        keep.mkdir()
        (keep / "keep").write_text("input")
        (keep / "other.egg-info").mkdir()
        (keep / "__pycache__").mkdir()
        (self.root / "src").symlink_to(keep, target_is_directory=True)
        (self.root / "build").symlink_to(keep, target_is_directory=True)
        (self.root / "dist").symlink_to(keep / "missing")
        (self.root / "busco_run.log").symlink_to(keep / "keep")
        aliases = ["build", "dist", "busco_run.log"]
        self.assertCountEqual(self._clean("--dry-run"), aliases)
        self.assertCountEqual(self._clean(), aliases)
        for name in aliases:
            self.assertFalse((self.root / name).is_symlink())
        self.assertTrue((self.root / "src").is_symlink())
        self.assertEqual((keep / "keep").read_text(), "input")
        self.assertTrue((keep / "other.egg-info").is_dir())
        self.assertTrue((keep / "__pycache__").is_dir())

    def test_wrong_artifact_types_survive_cleanup(self) -> None:
        for name in ("build", "src/data.egg-info", "src/__pycache__", "busco_run.log/keep"):
            path = self.root / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("input")
            with self.subTest(name=name):
                preview = self._clean("--dry-run")
                removed = self._clean()
                self.assertTrue(path.is_file())
                self.assertEqual(preview, ["nothing to remove"])
                self.assertEqual(removed, preview)

    def test_virtual_environments_survive_recursive_cleanup(self) -> None:
        for name in (".venv", "tools/.venv", "venv", "tools/custom", "build/env", "dist"):
            env = self.root / name
            cache = env / "lib/__pycache__"
            cache.mkdir(parents=True)
            if env.name not in {".venv", "venv"}:
                (env / "pyvenv.cfg").touch()
            with self.subTest(name=name):
                preview = self._clean("--dry-run")
                removed = self._clean()
                self.assertTrue(cache.is_dir())
                self.assertEqual(preview, ["nothing to remove"])
                self.assertEqual(removed, preview)

    def test_preview_and_cleanup_report_only_outermost_artifacts(self) -> None:
        directories = ["build", "busco_downloads", "src/pkg.egg-info", "src/pkg/__pycache__"]
        for name in directories:
            (self.root / name / "nested/__pycache__").mkdir(parents=True)
        log = self.root / "busco_run.log"
        log.touch()
        preview = self._clean("--dry-run")
        self.assertTrue(log.is_file())
        for name in directories:
            self.assertTrue((self.root / name / "nested/__pycache__").is_dir())
        self.assertEqual(self._clean(), preview)
        self.assertCountEqual(preview, [*directories, log.name])
        self.assertFalse(log.exists())
        for name in directories:
            self.assertFalse((self.root / name).exists())
        self.assertEqual(self._clean(), ["nothing to remove"])


class BenchmarkTests(unittest.TestCase):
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
