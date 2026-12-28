import json
import os
import socket
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from unittest.mock import patch

from msspack.database_lock import (
    DatabaseLockSettings,
    _assert_regular_file_or_absent,
    acquire_database_lock,
)
from msspack.utils import MSSPackError


class DatabaseLockTests(unittest.TestCase):
    def test_failed_setup_releases_lock_for_retry(self) -> None:
        for operation, failure in (
            ("os.fdopen", OSError("wrap failed")),
            ("json.dump", TypeError("serialization failed")),
            ("os.fsync", OSError("sync failed")),
            ("threading.Thread.start", RuntimeError("start failed")),
            ("threading.Thread.start", KeyboardInterrupt()),
        ):
            with (
                self.subTest(operation=operation, failure=failure),
                tempfile.TemporaryDirectory() as tmp,
            ):
                lock = Path(tmp) / "resource.lock"
                with (
                    patch(f"msspack.database_lock.{operation}", side_effect=failure),
                    patch("msspack.database_lock.os.close", wraps=os.close) as close,
                    self.assertRaises(type(failure)) as raised,
                    acquire_database_lock(lock, label="database"),
                ):
                    self.fail("entered after failed setup")
                self.assertIs(raised.exception, failure)
                close.assert_called_once()
                self.assertFalse(os.path.lexists(lock))

                with acquire_database_lock(lock, label="retry"):
                    metadata = json.loads(lock.read_text(encoding="utf-8"))
                    self.assertEqual(metadata["format"], "msspack-database-lock-v1")
                    self.assertEqual(metadata["pid"], os.getpid())
                self.assertFalse(lock.exists())

    def test_cleanup_error_does_not_mask_setup_failure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "resource.lock"
            failure = KeyboardInterrupt()
            with (
                patch("msspack.database_lock.os.fsync", side_effect=failure),
                patch.object(Path, "unlink", side_effect=PermissionError("unlink failed")),
                self.assertRaises(KeyboardInterrupt) as raised,
                acquire_database_lock(lock, label="database"),
            ):
                self.fail("entered after failed setup")
            self.assertIs(raised.exception, failure)
            self.assertIn("unlink failed", failure.__notes__[0])

    def test_failed_setup_leaves_replacement_intact(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "resource.lock"
            failure = KeyboardInterrupt()

            def replace_and_interrupt(descriptor: int) -> None:
                lock.rename(lock.with_suffix(".old"))
                lock.write_text("another owner")
                raise failure

            with patch("msspack.database_lock.os.fsync", side_effect=replace_and_interrupt):
                with self.assertRaises(KeyboardInterrupt) as raised:
                    with acquire_database_lock(lock, label="database"):
                        self.fail("entered after interruption")
            self.assertIs(raised.exception, failure)
            self.assertEqual(lock.read_text(), "another owner")

    def test_replacement_during_setup_is_never_acquired(self) -> None:
        settings = DatabaseLockSettings(0.001, 0.01, 1, 2)
        with tempfile.TemporaryDirectory() as tmp:
            lock = Path(tmp) / "resource.lock"
            replacement = Path(tmp) / "replacement"
            fsync = os.fsync
            start = threading.Thread.start

            def replace_after_setup(arg: int | threading.Thread) -> None:
                if isinstance(arg, int):
                    fsync(arg)
                else:
                    start(arg)
                replacement.replace(lock)

            for operation in ("os.fsync", "threading.Thread.start"):
                with self.subTest(operation=operation):
                    replacement.write_text("another owner")
                    with (
                        patch(f"msspack.database_lock.{operation}", new=replace_after_setup),
                        self.assertRaises(TimeoutError),
                    ):
                        with acquire_database_lock(lock, label="database", settings=settings):
                            self.fail("entered with another owner's lock")
                    self.assertEqual(lock.read_text(), "another owner")
                    lock.unlink()

    def test_heartbeat_and_release_leave_replacements_untouched(self) -> None:
        for symlink in (False, True):
            with self.subTest(symlink=symlink), tempfile.TemporaryDirectory() as tmp:
                lock = Path(tmp) / "resource.lock"
                original = Path(tmp) / "original"
                with patch("msspack.database_lock.threading.Thread") as thread:
                    with acquire_database_lock(lock, label="database"):
                        heartbeat = thread.call_args.kwargs["target"]
                        os.utime(lock, (1, 1))
                        with patch.object(threading.Event, "wait", side_effect=[False, True]):
                            heartbeat()
                        self.assertGreater(lock.stat().st_mtime, 1)
                        lock.rename(original)
                        if symlink:
                            lock.symlink_to(original)
                        else:
                            lock.write_text("another owner")
                        os.utime(lock, (1, 1))
                        with patch.object(threading.Event, "wait", side_effect=[False, True]):
                            heartbeat()
                        self.assertEqual(lock.stat().st_mtime, 1)
                self.assertTrue(lock.exists())
                self.assertEqual(lock.is_symlink(), symlink)

    def test_disappearing_path_is_treated_as_absent(self) -> None:
        path = Path("/does/not/matter")
        with patch("msspack.database_lock.os.path.lexists", return_value=True), patch.object(
            Path,
            "lstat",
            side_effect=FileNotFoundError,
        ):
            _assert_regular_file_or_absent(path, label="racing lock")

    def test_repeated_thread_handoffs_do_not_raise(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            lock_path = Path(tmp_dir) / "locks" / "resource.lock"
            settings = DatabaseLockSettings(
                poll_seconds=0.001,
                timeout_seconds=10,
                heartbeat_seconds=0.01,
                stale_seconds=1,
            )
            counter = 0

            def worker() -> None:
                nonlocal counter
                for _ in range(25):
                    with acquire_database_lock(
                        lock_path,
                        label="thread stress database",
                        settings=settings,
                    ):
                        counter += 1

            with patch("builtins.print"), ThreadPoolExecutor(max_workers=8) as executor:
                futures = [executor.submit(worker) for _ in range(8)]
                for future in futures:
                    future.result()

            self.assertEqual(counter, 200)
            self.assertFalse(lock_path.exists())

    def test_waiter_times_out_while_owner_is_alive(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            lock_path = Path(tmp_dir) / "locks" / "resource.lock"
            owner_settings = DatabaseLockSettings(
                poll_seconds=0.01,
                timeout_seconds=1.0,
                heartbeat_seconds=0.01,
                stale_seconds=1.0,
            )
            waiter_settings = DatabaseLockSettings(
                poll_seconds=0.01,
                timeout_seconds=0.03,
                heartbeat_seconds=0.01,
                stale_seconds=1.0,
            )

            with acquire_database_lock(
                lock_path,
                label="owner",
                settings=owner_settings,
            ):
                with self.assertRaises(TimeoutError):
                    with acquire_database_lock(
                        lock_path,
                        label="waiter",
                        settings=waiter_settings,
                    ):
                        self.fail("waiter unexpectedly acquired the live lock")

    def test_expired_heartbeat_preserves_live_and_unreachable_owners(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            lock = Path(tmp_dir) / "resource.lock"
            settings = DatabaseLockSettings(0.005, 0.015, 0.1, 1)
            for host in (socket.gethostname(), "unreachable.invalid"):
                with self.subTest(host=host):
                    payload = json.dumps({"hostname": host, "pid": os.getpid()})
                    lock.write_text(payload)
                    os.utime(lock, (1, 1))
                    with self.assertRaisesRegex(TimeoutError, "last_update=1970-01-01T00:00:01.*heartbeat=stale") as error:
                        with acquire_database_lock(lock, label="database", settings=settings):
                            self.fail("a second writer acquired the lock")
                    self.assertIn(host, str(error.exception))
                    self.assertIn(str(os.getpid()), str(error.exception))
                    self.assertEqual(lock.read_text(), payload)

    def test_recovers_same_host_lock_whose_owner_is_dead(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            lock_path = Path(tmp_dir) / "locks" / "resource.lock"
            lock_path.parent.mkdir()
            lock_path.write_text(
                '{"format":"msspack-database-lock-v1","hostname":"test","pid":123}\n',
                encoding="utf-8",
            )
            settings = DatabaseLockSettings(
                poll_seconds=0.01,
                timeout_seconds=1.0,
                heartbeat_seconds=0.01,
                stale_seconds=60.0,
            )

            with patch("msspack.database_lock.socket.gethostname", return_value="test"), patch(
                "msspack.database_lock._process_alive",
                return_value=False,
            ):
                with acquire_database_lock(
                    lock_path,
                    label="stale database",
                    settings=settings,
                ):
                    self.assertTrue(lock_path.is_file())

            self.assertFalse(lock_path.exists())

    def test_rejects_symlink_lock_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            target = root / "target"
            target.write_text("do not replace\n", encoding="utf-8")
            lock_path = root / "resource.lock"
            lock_path.symlink_to(target)

            with self.assertRaises(IsADirectoryError):
                with acquire_database_lock(lock_path, label="unsafe lock"):
                    self.fail("symlink lock was accepted")

            self.assertEqual(target.read_text(encoding="utf-8"), "do not replace\n")

    def test_heartbeat_does_not_recreate_removed_lock(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            lock_path = Path(tmp_dir) / "resource.lock"
            settings = DatabaseLockSettings(
                poll_seconds=0.01,
                timeout_seconds=1.0,
                heartbeat_seconds=0.01,
                stale_seconds=1.0,
            )

            with acquire_database_lock(
                lock_path,
                label="removed lock",
                settings=settings,
            ):
                lock_path.unlink()
                time.sleep(0.03)
                self.assertFalse(lock_path.exists())


class DatabaseLockRecoveryTests(unittest.TestCase):
    boot = "18dc602d-10e5-4b36-b955-956879ea202a"
    old_boot = "071b6848-6eb4-4bd3-82e6-0219f11128ed"
    owner = {"format": "msspack-database-lock-v1", "hostname": "test", "pid": 123}

    def setUp(self) -> None:
        self.lock = Path(self.enterContext(tempfile.TemporaryDirectory())) / "resource.lock"
        self.settings = DatabaseLockSettings(0.001, 0.005, 1, 2)
        self.enterContext(patch("msspack.database_lock.socket.gethostname", return_value="test"))
        self.local_boot = self.enterContext(patch("msspack.database_lock._local_boot_id"))
        self.local_boot.return_value = self.boot
        self.alive = self.enterContext(patch("msspack.database_lock._process_alive"))
        self.alive.return_value = True

    def _assert_waits(self, contents: bytes, diagnostic: str) -> str:
        self.lock.write_bytes(contents)
        with (
            patch("builtins.print") as report,
            self.assertRaises(TimeoutError) as error,
            acquire_database_lock(self.lock, label="database", settings=self.settings),
        ):
            self.fail("waiter displaced the owner")
        self.assertEqual(self.lock.read_bytes(), contents)
        report.assert_called_once()
        timeout = str(error.exception)
        for message in (report.call_args.args[0], timeout):
            self.assertIn(diagnostic, message)
            self.assertTrue(message.isprintable())
            self.assertLess(len(message) - len(str(self.lock)), 512)
        self.assertIn("last_update=", timeout)
        return timeout

    def test_reboot_requires_two_distinct_valid_boot_ids(self) -> None:
        for stored, local in (
            ([self.old_boot], self.boot),
            ("broken", self.boot),
            ("-" + self.old_boot, self.boot),
            (self.old_boot, "broken"),
            (self.boot.upper(), self.boot),
        ):
            with self.subTest(stored=stored, local=local):
                self.local_boot.return_value = local
                owner = dict(self.owner, boot_id=stored)
                self._assert_waits(json.dumps(owner).encode(), "host=test, pid=123")

    def test_unknown_format_and_remote_owner_are_not_recoverable(self) -> None:
        for fields in ({"format": "unrelated"}, {"format": None}, {"hostname": "remote"}):
            with self.subTest(fields=fields):
                owner = {**self.owner, "boot_id": self.old_boot, **fields}
                self._assert_waits(json.dumps(owner).encode(), "pid=123")
                self.alive.assert_not_called()

    def test_conflicting_owner_fields_cannot_prove_exit(self) -> None:
        self.alive.return_value = False
        self._assert_waits(b'{"hostname":"remote","hostname":"test","pid":123}', "owner=unknown")

    def test_damaged_metadata_keeps_wait_and_timeout_diagnostics_safe(self) -> None:
        for contents, diagnostic in (
            (json.dumps(dict(self.owner, created_at=10**400)).encode(), "host=test, pid=123"),
            (json.dumps({"hostname": "x" * 2000, "pid": [123]}).encode(), "owner=unknown"),
            (b'{"hostname":"bad\\n\\ud800","pid":123}', "pid=123"),
            (b'{"created_at":1e9999,"pid":true}', "owner=unknown"),
            (b'{"nested":' + b"[" * 65536 + b"]" * 65536 + b"}", "owner=unknown"),
            (b"\xff", "owner=unknown"),
        ):
            with self.subTest(diagnostic=diagnostic, size=len(contents)):
                self._assert_waits(contents, diagnostic)

    def test_out_of_range_file_time_still_reports_timeout(self) -> None:
        with patch("msspack.database_lock.datetime") as clock:
            clock.fromtimestamp.side_effect = OverflowError
            timeout = self._assert_waits(json.dumps(self.owner).encode(), "host=test, pid=123")
            self.assertIn("last_update=unknown", timeout)

    def test_hard_linked_recovery_guard_leaves_dead_owner_in_place(self) -> None:
        self.alive.return_value = False
        record = json.dumps(self.owner)
        self.lock.write_text(record)
        guard = self.lock.with_name(self.lock.name + ".recovery")
        guard.hardlink_to(self.lock)
        with (
            self.assertRaises(MSSPackError) as error,
            acquire_database_lock(self.lock, label="database", settings=self.settings),
        ):
            self.fail("recovered using an aliased guard")
        self.assertIn(str(guard), str(error.exception))
        self.assertTrue(guard.samefile(self.lock))
        self.assertEqual(self.lock.read_text(), record)

    def test_recovers_legacy_dead_pid_and_reused_pid_after_reboot(self) -> None:
        for owner, alive in (
            ({"hostname": "test", "pid": 123}, False),
            (dict(self.owner, boot_id=self.old_boot), True),
        ):
            with self.subTest(owner=owner):
                self.alive.return_value = alive
                self.lock.write_text(json.dumps(owner))
                with acquire_database_lock(self.lock, label="database", settings=self.settings):
                    self.assertEqual(json.loads(self.lock.read_text())["pid"], os.getpid())
                self.assertFalse(self.lock.exists())
