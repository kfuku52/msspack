import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from msspack.utils import default_cache_dir, link_or_copy, which


class UtilsTests(unittest.TestCase):
    def test_republishing_a_hard_link_leaves_no_temporary_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source, output = root / "source", root / "output"
            source.write_text("current")
            output.hardlink_to(source)
            link_or_copy(source, output)
            self.assertEqual(output.read_text(), "current")
            self.assertEqual(set(root.iterdir()), {source, output})

    @unittest.skipIf(os.name == "nt", "POSIX executable permissions")
    def test_interpreter_sibling_must_be_executable(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tool = Path(tmp) / "msspack-test-tool"
            tool.touch(mode=0o600)
            with patch("sys.executable", str(tool.parent / "python")), patch.dict(os.environ, {"PATH": ""}):
                self.assertIsNone(which(tool.name))
                tool.chmod(0o700)
                self.assertEqual(which(tool.name), str(tool))

    def test_default_cache_dir_respects_xdg_cache_home(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir, patch(
            "msspack.utils.platform.system", return_value="Linux"
        ), patch.dict(os.environ, {"XDG_CACHE_HOME": tmp_dir}):
            cache_dir = default_cache_dir()

        self.assertEqual(cache_dir, Path(tmp_dir) / "msspack")

    def test_default_cache_dir_uses_local_app_data_on_windows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir, patch(
            "msspack.utils.platform.system", return_value="Windows"
        ), patch.dict(os.environ, {"LOCALAPPDATA": tmp_dir}):
            cache_dir = default_cache_dir()

        self.assertEqual(cache_dir, Path(tmp_dir) / "msspack" / "Cache")


if __name__ == "__main__":
    unittest.main()
