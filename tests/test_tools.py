import hashlib
import io
import json
import os
import shutil
import tarfile
import tempfile
import unittest
import zipfile
from contextlib import redirect_stdout
from pathlib import Path
from unittest.mock import patch

from msspack.cli import main
from msspack.ddbj_tools import (
    MSSPackError,
    ToolInstallation,
    _download,
    _installation_tree_sha256,
    _unpack,
    describe_installation,
    install_component,
    list_installed,
    read_installation_metadata,
    require_installed,
    resolve_latest_archives,
    run_parser,
    run_transchecker,
)

FAKE_ARCHIVE_SHA256 = hashlib.sha256(b"archive").hexdigest()


class ToolInstallTests(unittest.TestCase):
    def setUp(self) -> None:
        self.cache = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.archive = "UME_unix_V9.99.zip"
        self.enterContext(patch("msspack.ddbj_tools.fetch_index_html", return_value=self.archive))
        data = io.BytesIO()
        with zipfile.ZipFile(data, "w") as archive:
            archive.writestr("UME/UME.sh", "#!/bin/sh\n")
            archive.writestr("UME/helper", "fixture")
        self.digest = hashlib.sha256(data.getvalue()).hexdigest()
        self.enterContext(
            patch.dict("msspack.ddbj_tools.TRUSTED_ARCHIVE_SHA256", {self.archive: self.digest})
        )
        self.download = self.enterContext(
            patch("urllib.request.urlopen", side_effect=lambda *a, **kw: io.BytesIO(data.getvalue()))
        )
        self.original = install_component("uMe", cache_dir=self.cache)

    def test_damaged_metadata_does_not_hide_another_component(self) -> None:
        root = self.cache / "ddbj-tools" / "parser" / "6.80"
        root.mkdir(parents=True)
        (root / "jParser.sh").write_bytes(b"fixture")
        metadata = root / ".msspack-install.json"
        self.download.reset_mock()
        for label, data in (
            ("encoding", b'{"bad":"\xff"}'),
            ("integer", b'{"bad":' + b"9" * 5000 + b"}"),
            ("nesting", b'{"bad":' + b"[" * 100_000 + b"]" * 100_000 + b"}"),
            ("nonfinite", b'{"bad":1e9999}'),
            ("duplicate", rb'{"download":{"sha256":"old","sha\u003256":"new"}}'),
        ):
            with self.subTest(label=label):
                metadata.write_bytes(data)
                with redirect_stdout(io.StringIO()) as output:
                    self.assertEqual(main(["tools", "list", "--cache-dir", str(self.cache)]), 0)
                self.assertEqual(output.getvalue(), f"ume\t9.99\t{self.original.root}\n")
                self.assertIsNone(read_installation_metadata(root))
        self.download.assert_not_called()

    def test_excessive_metadata_nesting_after_successful_decode(self) -> None:
        metadata = read_installation_metadata(self.original)
        nested = []
        for _ in range(128):
            nested = [{"items": nested}]
        metadata["extra"] = nested
        # Simulate a permissive decoder without depending on the platform's stack limit.
        with patch("msspack.ddbj_tools.read_cached_object", return_value=metadata):
            self.assertIsNone(read_installation_metadata(self.original))
            self.assertNotIn("ume", list_installed(self.cache))

    def test_metadata_nesting_ignores_brackets_in_strings(self) -> None:
        metadata = read_installation_metadata(self.original)
        metadata["extra"] = [{"note": '"\\' + "[{" * 100_000}]
        self.original.metadata_path.write_text(json.dumps(metadata), encoding="utf-8")
        self.assertEqual(read_installation_metadata(self.original), metadata)
        self.assertEqual(list_installed(self.cache)["ume"].metadata, metadata)

    def test_discovery_isolates_directory_and_executable_errors(self) -> None:
        (self.cache / "ddbj-tools" / "parser").touch()
        self.assertEqual(list_installed(self.cache), {"ume": self.original})
        with patch("msspack.ddbj_tools.file_digest", side_effect=PermissionError):
            self.assertEqual(list_installed(self.cache), {})

    def test_damaged_newer_version_does_not_enable_an_older_one(self) -> None:
        newer = self.original.root.with_name("10.0")
        newer.symlink_to(self.cache / "missing", target_is_directory=True)
        self.assertEqual(list_installed(self.cache), {})
        newer.unlink()
        newer.mkdir()
        (newer / "UME.sh").write_bytes(b"fixture")
        (newer / ".msspack-install.json").write_bytes(b"\xff")
        self.assertEqual(list_installed(self.cache), {})

    def test_present_download_must_prove_the_trusted_checksum(self) -> None:
        metadata = read_installation_metadata(self.original)
        download = metadata["download"]
        for invalid in (
            None, [], "bad", {},
            {**download, "checksum_verified": 1},
            {**download, "sha256": "0" * 64},
            {**download, "expected_sha256": None},
        ):
            with self.subTest(download=invalid):
                metadata["download"] = invalid
                self.original.metadata_path.write_text(json.dumps(metadata), encoding="utf-8")
                self.assertNotIn("ume", list_installed(self.cache))

    def test_reinstall_does_not_discard_damaged_download_metadata(self) -> None:
        sidecar = self.cache / "downloads" / f"{self.archive}.json"
        sidecar.write_bytes(b"\xff")
        with patch("msspack.ddbj_tools._download"), self.assertRaisesRegex(
            MSSPackError, "download metadata"
        ):
            install_component("ume", cache_dir=self.cache, reinstall=True)
        self.assertEqual(list_installed(self.cache), {"ume": self.original})

    def test_discovery_rejects_linked_directories_and_metadata(self) -> None:
        link = self.original.root / "extra"
        link.symlink_to(self.cache, target_is_directory=True)
        self.assertNotIn("ume", list_installed(self.cache))
        link.unlink()
        metadata = self.original.metadata_path
        target = metadata.rename(self.cache / "metadata")
        metadata.symlink_to(target)
        self.assertNotIn("ume", list_installed(self.cache))

    @unittest.skipUnless(hasattr(os, "mkfifo"), "requires FIFOs")
    def test_discovery_does_not_open_metadata_fifo(self) -> None:
        self.original.metadata_path.unlink()
        os.mkfifo(self.original.metadata_path)
        with patch("builtins.open", side_effect=AssertionError("opened FIFO")) as opened, patch(
            "io.open", opened,
        ):
            self.assertEqual(list_installed(self.cache), {})

    def test_reinstall_preserves_previous_install_on_preparation_failure(self) -> None:
        for step in ("_download", "_unpack", "_write_installation_metadata"):
            with self.subTest(step=step):
                with (
                    patch(f"msspack.ddbj_tools.{step}", side_effect=OSError("failed")),
                    self.assertRaisesRegex(OSError, "failed"),
                ):
                    install_component("ume", cache_dir=self.cache, reinstall=True)
                self.assertEqual(list_installed(self.cache).get("ume"), self.original)

    def test_reinstall_rechecks_cached_archive_before_replacement(self) -> None:
        (self.cache / "downloads" / self.archive).write_bytes(b"changed")
        with patch("msspack.ddbj_tools._download"), self.assertRaisesRegex(
            MSSPackError, "Checksum mismatch for cached archive"
        ):
            install_component("ume", cache_dir=self.cache, reinstall=True)
        self.assertEqual(list_installed(self.cache).get("ume"), self.original)

    def test_missing_executable_never_publishes_a_partial_install(self) -> None:
        def incomplete(archive: Path, destination: Path) -> Path:
            extracted = _unpack(archive, destination)
            (extracted / "UME.sh").unlink()
            return extracted

        empty = self.cache / "empty"
        with patch("msspack.ddbj_tools._unpack", side_effect=incomplete):
            for cache in (empty, self.cache):
                with self.assertRaisesRegex(MSSPackError, "UME.sh"):
                    install_component("ume", cache_dir=cache, reinstall=True)
        self.assertFalse((empty / self.original.root.relative_to(self.cache)).exists())
        self.assertEqual(list_installed(self.cache).get("ume"), self.original)

    def test_failed_switch_restores_previous_install_and_allows_retry(self) -> None:
        root = self.original.root
        rename = Path.rename

        def fail_switch(source: Path, target: Path) -> Path:
            if target == root and source.parent != root.parent:
                self.assertTrue(source.is_relative_to(root.parent))
                self.assertIsNotNone(read_installation_metadata(source))
                raise OSError("switch failed")
            return rename(source, target)

        with patch.object(Path, "rename", fail_switch), self.assertRaisesRegex(
            OSError, "switch failed"
        ):
            install_component("ume", cache_dir=self.cache, reinstall=True)
        self.assertEqual(list_installed(self.cache).get("ume"), self.original)
        replacement = install_component("ume", cache_dir=self.cache, reinstall=True)
        self.assertEqual(replacement, list_installed(self.cache)["ume"])
        self.assertEqual([p for p in root.parent.iterdir() if p.is_dir()], [root])

    def test_failed_rollback_leaves_previous_install_recoverable(self) -> None:
        root = self.original.root
        rename = Path.rename

        def fail_publication_and_rollback(source: Path, target: Path) -> Path:
            if target == root:
                raise OSError("cannot rename")
            return rename(source, target)

        with patch.object(Path, "rename", fail_publication_and_rollback), self.assertRaisesRegex(
            OSError, "cannot rename"
        ):
            install_component("ume", cache_dir=self.cache, reinstall=True)
        self.download.reset_mock()
        self.assertEqual(install_component("ume", cache_dir=self.cache), self.original)
        self.download.assert_not_called()

    def test_reinstall_after_interrupted_backup_cleanup(self) -> None:
        root = self.original.root
        previous = root.with_name(f".previous-{root.name}")
        shutil.copytree(root, previous)
        replacement = install_component("ume", cache_dir=self.cache, reinstall=True)
        self.assertEqual(replacement, list_installed(self.cache)["ume"])
        self.assertFalse(previous.exists())

    def test_reinstall_rejects_symlink_lock_before_download(self) -> None:
        lock = self.original.root.parent / ".install.lock"
        target = self.cache / "unrelated"
        target.write_bytes(b"existing")
        lock.unlink()
        lock.symlink_to(target)
        self.download.reset_mock()
        with self.assertRaises(MSSPackError) as error:
            install_component("ume", cache_dir=self.cache, reinstall=True)
        self.assertIn(str(lock), str(error.exception))
        self.download.assert_not_called()
        self.assertTrue(lock.is_symlink())
        self.assertEqual(target.read_bytes(), b"existing")

    def test_reinstall_excludes_other_writers_and_keeps_old_install_visible(self) -> None:
        def unpack(archive: Path, destination: Path) -> Path:
            self.assertEqual(list_installed(self.cache).get("ume"), self.original)
            with self.assertRaisesRegex(MSSPackError, "Another"):
                install_component("UME", cache_dir=self.cache)
            return _unpack(archive, destination)

        self.assertEqual(install_component("ume", cache_dir=self.cache), self.original)
        self.assertEqual(self.download.call_count, 1)
        with patch("msspack.ddbj_tools._unpack", side_effect=unpack):
            installed = install_component("ume", cache_dir=self.cache, reinstall=True)
        self.assertEqual(self.download.call_count, 2)
        self.assertEqual(installed, require_installed(["UME"], cache_dir=self.cache)["ume"])
        metadata = read_installation_metadata(installed)
        self.assertEqual(metadata["root"], str(self.original.root))
        self.assertEqual(metadata["executable"], str(self.original.executable))
        self.assertEqual(metadata["download"]["sha256"], self.digest)
        self.assertTrue(metadata["download"]["checksum_verified"])


class ToolResolutionTests(unittest.TestCase):
    def test_install_component_rejects_native_windows(self) -> None:
        with patch("msspack.ddbj_tools.platform.system", return_value="Windows"):
            with self.assertRaisesRegex(MSSPackError, "Linux and macOS only"):
                install_component("parser")

    def test_resolve_latest_archives(self) -> None:
        html = """
        <a href="Parser_V6.75.tar.gz">Parser_V6.75.tar.gz</a>
        <a href="Parser_V6.80.tar.gz">Parser_V6.80.tar.gz</a>
        <a href="UME_unix_V1.61.zip">UME_unix_V1.61.zip</a>
        <a href="UME_unix_V1.66.zip">UME_unix_V1.66.zip</a>
        <a href="transChecker_V2.20.tar.gz">transChecker_V2.20.tar.gz</a>
        <a href="transChecker_V2.26.tar.gz">transChecker_V2.26.tar.gz</a>
        """
        resolved = resolve_latest_archives(html)
        self.assertEqual(resolved["parser"], ("6.80", "Parser_V6.80.tar.gz"))
        self.assertEqual(resolved["ume"], ("1.66", "UME_unix_V1.66.zip"))
        self.assertEqual(
            resolved["transchecker"],
            ("2.26", "transChecker_V2.26.tar.gz"),
        )

    def test_unpack_rejects_path_traversal_in_zip(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            archive_path = base / "bad.zip"
            with zipfile.ZipFile(archive_path, "w") as archive:
                archive.writestr("../escape.txt", "bad")

            with self.assertRaises(MSSPackError):
                _unpack(archive_path, base / "out")

    def test_unpack_rejects_path_traversal_in_tar(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            archive_path = base / "bad.tar.gz"
            payload = base / "payload.txt"
            payload.write_text("bad", encoding="utf-8")
            with tarfile.open(archive_path, "w:gz") as archive:
                archive.add(payload, arcname="../escape.txt")

            with self.assertRaises(MSSPackError):
                _unpack(archive_path, base / "out")

    def test_list_installed_ignores_invalid_installation_root(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir) / "ddbj-tools" / "parser" / "9.99"
            root.mkdir(parents=True)
            self.assertNotIn("parser", list_installed(tmp_dir))

    def test_list_installed_rejects_legacy_install_without_integrity_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir) / "ddbj-tools" / "parser" / "6.80"
            root.mkdir(parents=True)
            (root / "jParser.sh").write_text("#!/bin/sh\n", encoding="utf-8")

            self.assertNotIn("parser", list_installed(tmp_dir))

    def test_require_installed_does_not_download_missing_tools(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir, patch(
            "msspack.ddbj_tools.install_component"
        ) as install:
            with self.assertRaisesRegex(MSSPackError, "msspack tools install parser"):
                require_installed(["parser"], cache_dir=tmp_dir)

        install.assert_not_called()

    def test_list_installed_rejects_tampered_tool_tree(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir) / "ddbj-tools" / "parser" / "6.80"
            root.mkdir(parents=True)
            executable = root / "jParser.sh"
            helper = root / "parser.jar"
            executable.write_text("#!/bin/sh\n", encoding="utf-8")
            helper.write_bytes(b"original")
            (root / ".msspack-install.json").write_text(
                json.dumps(
                    {
                        "component": "parser",
                        "version": "6.80",
                        "archive_name": "Parser_V6.80.tar.gz",
                        "executable_sha256": hashlib.sha256(executable.read_bytes()).hexdigest(),
                        "installation_tree_sha256": _installation_tree_sha256(root),
                    }
                ),
                encoding="utf-8",
            )
            self.assertIn("parser", list_installed(tmp_dir))

            helper.write_bytes(b"tampered")

            self.assertNotIn("parser", list_installed(tmp_dir))

    def test_install_component_repairs_incomplete_root_and_writes_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            cache_dir = Path(tmp_dir)
            (cache_dir / "ddbj-tools" / "parser" / "9.99").mkdir(parents=True)

            def fake_unpack(_archive_path: Path, destination: Path) -> Path:
                extracted = destination / "Parser"
                extracted.mkdir()
                (extracted / "jParser.sh").write_text("#!/bin/sh\n", encoding="utf-8")
                return extracted

            def fake_download(_url: str, destination: Path, **_kwargs) -> Path:
                destination.parent.mkdir(parents=True, exist_ok=True)
                destination.write_text("archive", encoding="utf-8")
                return destination

            with patch(
                "msspack.ddbj_tools.fetch_index_html",
                return_value="<html></html>",
            ), patch(
                "msspack.ddbj_tools.resolve_latest_archives",
                return_value={"parser": ("9.99", "Parser_V9.99.tar.gz")},
            ), patch(
                "msspack.ddbj_tools._download",
                side_effect=fake_download,
            ), patch(
                "msspack.ddbj_tools._unpack",
                side_effect=fake_unpack,
            ), patch.dict(
                "msspack.ddbj_tools.TRUSTED_ARCHIVE_SHA256",
                {"Parser_V9.99.tar.gz": FAKE_ARCHIVE_SHA256},
            ):
                installation = install_component("parser", cache_dir=cache_dir)

            self.assertTrue(installation.executable.is_file())
            metadata = read_installation_metadata(installation)
            self.assertIsNotNone(metadata)
            assert metadata is not None
            self.assertEqual(metadata["component"], "parser")
            self.assertEqual(metadata["version"], "9.99")
            self.assertEqual(metadata["archive_name"], "Parser_V9.99.tar.gz")
            self.assertEqual(
                describe_installation(installation)["metadata"]["version"],
                "9.99",
            )

    def test_download_writes_sidecar_metadata(self) -> None:
        class FakeResponse(io.BytesIO):
            def __enter__(self) -> "FakeResponse":
                return self

            def __exit__(self, exc_type, exc, tb) -> None:
                self.close()

        with tempfile.TemporaryDirectory() as tmp_dir:
            destination = Path(tmp_dir) / "Parser_V9.99.tar.gz"
            with patch(
                "urllib.request.urlopen",
                return_value=FakeResponse(b"archive-bytes"),
            ):
                _download("https://example.test/Parser_V9.99.tar.gz", destination)

            metadata = json.loads(
                Path(f"{destination}.json").read_text(encoding="utf-8")
            )
            self.assertEqual(metadata["url"], "https://example.test/Parser_V9.99.tar.gz")
            self.assertEqual(metadata["size"], len(b"archive-bytes"))
            self.assertIn("sha256", metadata)

    def test_download_rejects_checksum_mismatch_without_publishing_archive(self) -> None:
        cache = Path(self.enterContext(tempfile.TemporaryDirectory()))
        destination = cache / "Parser_V9.99.tar.gz"
        for existing in (False, True):
            with self.subTest(existing=existing):
                if existing:
                    destination.write_bytes(b"original")
                with (
                    patch("urllib.request.urlopen", return_value=io.BytesIO(b"tampered")),
                    self.assertRaisesRegex(MSSPackError, "Checksum mismatch"),
                ):
                    _download(
                        "https://example.test/Parser_V9.99.tar.gz",
                        destination,
                        expected_sha256="0" * 64,
                    )
                if existing:
                    self.assertEqual(destination.read_bytes(), b"original")
                else:
                    self.assertFalse(destination.exists())
                self.assertEqual(list(cache.iterdir()), [destination] if existing else [])

    def test_failed_download_closes_descriptor_once_and_preserves_cache(self) -> None:
        cache = Path(self.enterContext(tempfile.TemporaryDirectory()))
        destination = cache / "tool.zip"
        sidecar = cache / "tool.zip.json"
        destination.write_bytes(b"original")
        sidecar.write_bytes(b"original metadata")
        close = os.close

        def close_live_descriptor(fd: int) -> None:
            # An already closed number could now identify an unrelated open file.
            try:
                os.fstat(fd)
            except OSError:
                self.fail("second close of a released descriptor")
            close(fd)

        for step, error in (
            ("urllib.request.urlopen", OSError("connection failed")),
            ("os.fdopen", KeyboardInterrupt()),
            ("shutil.copyfileobj", OSError("copy failed")),
            ("file_digest", KeyboardInterrupt()),
            ("os.replace", OSError("replace failed")),
        ):
            with self.subTest(step=step):
                fd, name = tempfile.mkstemp(dir=cache, suffix=".part")
                response = io.BytesIO(b"replacement")
                with (
                    patch("msspack.ddbj_tools.mkstemp", return_value=(fd, name)),
                    patch("urllib.request.urlopen", return_value=response),
                    patch(f"msspack.ddbj_tools.{step}", side_effect=error),
                    patch("os.close", close_live_descriptor),
                    self.assertRaises(type(error)) as raised,
                ):
                    _download("https://example.test/tool.zip", destination)
                self.assertIs(raised.exception, error)
                with self.assertRaises(OSError):
                    os.fstat(fd)
                self.assertCountEqual(cache.iterdir(), [destination, sidecar])
                self.assertEqual(destination.read_bytes(), b"original")
                self.assertEqual(sidecar.read_bytes(), b"original metadata")

    def test_install_rejects_unreviewed_archive_version(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir, patch(
            "msspack.ddbj_tools.fetch_index_html",
            return_value="<html></html>",
        ), patch(
            "msspack.ddbj_tools.resolve_latest_archives",
            return_value={"parser": ("9.99", "Parser_V9.99.tar.gz")},
        ):
            with self.assertRaisesRegex(MSSPackError, "trusted checksum"):
                install_component("parser", cache_dir=tmp_dir)

    def test_run_parser_uses_configured_java_binary_directory_when_named_java(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            installation = ToolInstallation(
                component="parser",
                version="1.0",
                archive_name="",
                root=base,
            )
            executable = installation.executable
            executable.write_text("#!/bin/sh\n", encoding="utf-8")
            ann = base / "sample.ann.txt"
            fasta = base / "sample.fasta"
            ann.write_text("", encoding="utf-8")
            fasta.write_text("", encoding="utf-8")

            with patch("msspack.ddbj_tools.run_command") as mocked:
                run_parser(
                    installation,
                    ann_path=ann,
                    fasta_path=fasta,
                    heap="1G",
                    java_cmd="/opt/custom/bin/java",
                    log_path=base / "parser.log",
                )

            env = mocked.call_args.kwargs["env"]
            self.assertTrue(env["PATH"].startswith("/opt/custom/bin"))
            self.assertNotIn(" ", env["err"])

    def test_run_parser_creates_java_shim_for_non_java_command_name(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            installation = ToolInstallation(
                component="parser",
                version="1.0",
                archive_name="",
                root=base,
            )
            executable = installation.executable
            executable.write_text("#!/bin/sh\n", encoding="utf-8")
            ann = base / "sample.ann.txt"
            fasta = base / "sample.fasta"
            ann.write_text("", encoding="utf-8")
            fasta.write_text("", encoding="utf-8")

            captured = {}

            def fake_run_command(*_args, **kwargs) -> None:
                env = kwargs["env"]
                shim_dir = env["PATH"].split(":")[0]
                shim_path = Path(shim_dir) / "java"
                captured["shim_path"] = shim_path
                captured["shim_text"] = shim_path.read_text(encoding="utf-8")

            with patch("msspack.ddbj_tools.run_command", side_effect=fake_run_command):
                run_parser(
                    installation,
                    ann_path=ann,
                    fasta_path=fasta,
                    heap="1G",
                    java_cmd="java17",
                    log_path=base / "parser.log",
                )

            self.assertIn('exec java17 "$@"', captured["shim_text"])

    def test_ddbj_wrappers_stage_paths_without_spaces(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            input_dir = base / "input with spaces"
            input_dir.mkdir()
            ann = input_dir / "sample.ann.txt"
            fasta = input_dir / "sample.fasta"
            ann.write_text("COMMON\n", encoding="utf-8")
            fasta.write_text(">x\nATG\n", encoding="utf-8")
            parser = ToolInstallation("parser", "1", "", base)
            transchecker = ToolInstallation("transchecker", "1", "", base)
            parser.executable.write_text("#!/bin/sh\n", encoding="utf-8")
            transchecker.executable.write_text("#!/bin/sh\n", encoding="utf-8")
            captured_commands: list[list[str]] = []

            def fake_run_with_java(*, command: list[str], **_kwargs: object) -> None:
                captured_commands.append(command)
                for flag in ("-x", "-s"):
                    staged = Path(command[command.index(flag) + 1])
                    self.assertNotIn(" ", str(staged))
                    self.assertTrue(staged.is_symlink())
                if "-o" in command:
                    Path(command[command.index("-o") + 1]).write_text(
                        ">x\nM\n", encoding="utf-8"
                    )
                    Path(command[command.index("-t") + 1]).write_text(
                        ">x\nATG\n", encoding="utf-8"
                    )

            with patch(
                "msspack.ddbj_tools._run_with_java",
                side_effect=fake_run_with_java,
            ):
                run_parser(
                    parser,
                    ann_path=ann,
                    fasta_path=fasta,
                    heap="1G",
                    java_cmd="java",
                    log_path=base / "parser.log",
                )
                run_transchecker(
                    transchecker,
                    ann_path=ann,
                    fasta_path=fasta,
                    aa_out=input_dir / "translated.aa.fasta",
                    nuc_out=input_dir / "translated.nuc.fasta",
                    heap="1G",
                    java_cmd="java",
                    log_path=base / "transchecker.log",
                )

            self.assertEqual(len(captured_commands), 2)
            self.assertTrue((input_dir / "translated.aa.fasta").is_file())
            self.assertTrue((input_dir / "translated.nuc.fasta").is_file())
