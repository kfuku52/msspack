import errno
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from msspack.utils import (
    MSSPackError,
    atomic_binary_writer,
    atomic_text_writer,
    default_cache_dir,
    expand_path,
    link_or_copy,
    try_file_lock,
    which,
)


class FileLockTests(unittest.TestCase):
    def setUp(self) -> None:
        self.lock = Path(self.enterContext(tempfile.TemporaryDirectory())) / "writer.lock"

    def test_contention_and_reuse_preserve_existing_lock_file(self) -> None:
        self.lock.write_bytes(b"existing")
        original = self.lock.stat()
        with try_file_lock(self.lock) as acquired:
            self.assertTrue(acquired)
            with try_file_lock(self.lock) as competing:
                self.assertFalse(competing)
        with try_file_lock(self.lock) as acquired:
            self.assertTrue(acquired)
        self.assertTrue(os.path.samestat(original, self.lock.stat()))
        self.assertEqual(self.lock.read_bytes(), b"existing")

    def test_open_permission_error_is_not_contention(self) -> None:
        with (
            patch("msspack.utils.os.open", side_effect=PermissionError(errno.EACCES, "denied")),
            self.assertRaises(MSSPackError) as error,
            try_file_lock(self.lock),
        ):
            self.fail("entered with an inaccessible lock")
        self.assertIn(str(self.lock), str(error.exception))

    def test_rejects_special_entries_before_open(self) -> None:
        self.lock.mkdir()
        if hasattr(os, "mkfifo"):
            os.mkfifo(self.lock.with_suffix(".fifo"))
        for lock in self.lock.parent.iterdir():
            with self.subTest(lock=lock):
                with (
                    patch("msspack.utils.os.open", side_effect=AssertionError("opened special file")),
                    self.assertRaises(MSSPackError) as error,
                    try_file_lock(lock),
                ):
                    self.fail("entered with a special lock file")
                self.assertIn(str(lock), str(error.exception))

    @unittest.skipIf(os.name == "nt", "POSIX flock")
    def test_rechecks_identity_after_locking_and_releases_original(self) -> None:
        import fcntl

        original = self.lock.with_suffix(".original")
        flock = fcntl.flock

        def replace_after_lock(fd, flags):
            flock(fd, flags)
            self.lock.rename(original)
            self.lock.write_bytes(b"replacement")

        with (
            patch("fcntl.flock", side_effect=replace_after_lock),
            self.assertRaises(MSSPackError) as error,
            try_file_lock(self.lock),
        ):
            self.fail("entered with a replaced lock")
        self.assertIn(str(self.lock), str(error.exception))
        self.assertEqual(self.lock.read_bytes(), b"replacement")
        with try_file_lock(original) as acquired:
            self.assertTrue(acquired)


class UtilsTests(unittest.TestCase):
    def test_path_resolution_reports_legacy_pathlib_loop_errors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "loop"
            with (
                patch.object(Path, "resolve", side_effect=RuntimeError("Symlink loop")),
                self.assertRaises(MSSPackError) as raised,
            ):
                expand_path(path.name, path.parent)
            self.assertIn(str(path), str(raised.exception))
            self.assertIn("resolve", str(raised.exception))

    def test_exclusive_writers_work_without_hard_links(self) -> None:
        for writer, data, code in (
            (atomic_text_writer, "café", errno.EPERM),
            (atomic_binary_writer, b"\x00\xff\r\n", errno.EOPNOTSUPP),
        ):
            with self.subTest(writer=writer), tempfile.TemporaryDirectory() as tmp:
                output = Path(tmp) / "output"
                with patch.object(Path, "hardlink_to", side_effect=OSError(code, "no links")):
                    with writer(output, overwrite="never") as handle:
                        handle.write(data)
                expected = data.encode() if isinstance(data, str) else data
                self.assertEqual(output.read_bytes(), expected)
                self.assertEqual(list(output.parent.iterdir()), [output])

    def test_exclusive_copy_refuses_a_competing_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "output"

            def race(_source):
                output.write_bytes(b"theirs")
                raise OSError(errno.ENOTSUP, "no links")

            with patch.object(Path, "hardlink_to", side_effect=race):
                with self.assertRaisesRegex(MSSPackError, "Refusing to overwrite"):
                    with atomic_binary_writer(output, overwrite="never") as handle:
                        handle.write(b"ours")
            self.assertEqual(output.read_bytes(), b"theirs")
            self.assertEqual(list(output.parent.iterdir()), [output])

    def test_failed_exclusive_copy_only_removes_its_own_file(self) -> None:
        for replaced in (False, True):
            with self.subTest(replaced=replaced), tempfile.TemporaryDirectory() as tmp:
                output = Path(tmp) / "output"

                def fail_copy(_source, destination, *, replace=replaced, target=output):
                    destination.write(b"partial")
                    if replace:
                        other = target.with_name("other")
                        other.write_bytes(b"theirs")
                        other.replace(target)
                    raise OSError(errno.ENOSPC, "out of space")

                with (
                    patch.object(Path, "hardlink_to", side_effect=OSError(errno.ENOTSUP, "no links")),
                    patch("msspack.utils.shutil.copyfileobj", side_effect=fail_copy),
                    self.assertRaisesRegex(OSError, "out of space"),
                ):
                    with atomic_binary_writer(output, overwrite="never") as handle:
                        handle.write(b"ours")
                if replaced:
                    self.assertEqual(output.read_bytes(), b"theirs")
                self.assertEqual(list(output.parent.iterdir()), [output] if replaced else [])

    def test_exclusive_writer_propagates_other_link_errors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "output"
            with (
                patch.object(Path, "hardlink_to", side_effect=OSError(errno.EIO, "I/O error")),
                self.assertRaisesRegex(OSError, "I/O error"),
            ):
                with atomic_text_writer(output, overwrite="never") as handle:
                    handle.write("ours")
            self.assertEqual(list(output.parent.iterdir()), [])

    def test_exclusive_writers_preserve_a_concurrently_created_file(self) -> None:
        for writer, data in ((atomic_text_writer, "ours"), (atomic_binary_writer, b"ours")):
            with self.subTest(writer=writer), tempfile.TemporaryDirectory() as tmp:
                output = Path(tmp) / "output"
                with self.assertRaisesRegex(MSSPackError, "Refusing to overwrite"):
                    with writer(output, overwrite="never") as handle:
                        handle.write(data)
                        output.write_bytes(b"theirs")
                self.assertEqual(output.read_bytes(), b"theirs")
                self.assertEqual(list(output.parent.iterdir()), [output])

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFOs")
    def test_file_replacement_rechecks_the_target_before_publication(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            output = Path(tmp) / "output"
            output.write_bytes(b"previous")
            with self.assertRaisesRegex(MSSPackError, "regular file"):
                with atomic_text_writer(output, overwrite="files") as handle:
                    handle.write("ours")
                    output.unlink()
                    os.mkfifo(output)
            self.assertTrue(output.is_fifo())
            self.assertEqual(list(output.parent.iterdir()), [output])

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
