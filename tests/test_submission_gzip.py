import gzip
import hashlib
import io
import json
import os
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from msspack.cli import main
from msspack.fasta_steps import write_mss_fasta
from msspack.output_state import publish_submission
from msspack.utils import MSSPackError


class GzipFastaTests(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.source = self.root / "input.fa.gz"
        self.source.write_bytes(gzip.compress(b">one description\n" + b"A" * 61 + b"\n>two\nTn\n"))
        self.output = self.root / "out.fasta.gz"
        self.log = self.root / "convert.log"
        self.command = ["internal", "fasta-to-mss", "--input", str(self.source), "--output"]

    def test_explicit_gzip_matches_plain_mss_bytes_and_metrics(self) -> None:
        with redirect_stdout(io.StringIO()) as stdout:
            self.assertEqual(main([*self.command, str(self.output), "--log", str(self.log)]), 0)
        self.assertEqual(stdout.getvalue().splitlines(), [str(self.output), str(self.log.resolve())])
        self.assertIn("Entries written: 2", self.log.read_text())
        compressed = self.output.read_bytes()
        self.assertTrue(compressed.startswith(b"\x1f\x8b"))
        plain = self.output.with_suffix("")
        metrics = self.root / "metrics.json"
        for target in (plain, self.output):
            write_mss_fasta(input_path=self.source, output_path=target, log_path=self.log,
                            metrics_path=metrics)
            self.assertEqual(json.loads(metrics.read_text())["details"], {"entries_written": 2})
        self.assertEqual(plain.read_text(), ">one\n" + "A" * 60 + "\nA\n//\n>two\nTn\n//\n")
        self.assertEqual(gzip.decompress(compressed), plain.read_bytes())
        self.assertEqual(self.output.read_bytes(), compressed)

    def test_conversion_and_commit_failures_preserve_previous_output(self) -> None:
        self.output.write_bytes(b"previous")
        before = set(self.root.iterdir())
        with patch("os.replace", side_effect=OSError("cannot replace")), self.assertRaisesRegex(
            OSError, "cannot replace",
        ):
            write_mss_fasta(input_path=self.source, output_path=self.output, log_path=self.log)
        self.assertEqual(self.output.read_bytes(), b"previous")
        self.assertEqual(set(self.root.iterdir()), before)
        self.source.write_bytes(gzip.compress(b">first\nAC\n>empty\n"))
        with self.assertRaisesRegex(MSSPackError, "empty submission sequence"):
            write_mss_fasta(input_path=self.source, output_path=self.output, log_path=self.log)
        self.assertEqual(self.output.read_bytes(), b"previous")
        self.assertEqual(set(self.root.iterdir()), before)

    def test_cli_refuses_redirected_or_special_outputs(self) -> None:
        protected = self.root / "keep"
        protected.write_bytes(b"original")
        self.output.symlink_to(protected)
        alias = self.root / "redirect"
        alias.symlink_to(self.root, target_is_directory=True)
        dangling = self.root / "dangling.gz"
        dangling.symlink_to(self.root / "missing")
        targets = [self.output, dangling, alias / "out.gz", self.root / "missing/../redirect/out.gz"]
        if hasattr(os, "mkfifo"):
            fifo = self.root / "pipe.gz"
            os.mkfifo(fifo)
            targets.append(fifo)
        before = set(self.root.iterdir())
        for target in targets:
            with self.subTest(path=target), redirect_stderr(io.StringIO()) as errors:
                self.assertEqual(main([*self.command, str(target)]), 1)
                self.assertIn("Refusing", errors.getvalue())
        self.assertTrue(self.output.is_symlink())
        self.assertTrue(dangling.is_symlink())
        self.assertEqual(protected.read_bytes(), b"original")
        self.assertEqual(set(self.root.iterdir()), before)


class GzipPublicationTests(unittest.TestCase):
    def setUp(self) -> None:
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory())).resolve()
        self.generations = self.root / ".msspack-generations"
        self.ann = self.root / "test.ann.txt"
        self.fasta = self.root / "test.fasta"
        self.ann.write_bytes("entry\tsource\t1..2\tnote\tcafé\r\n".encode())
        self.fasta.write_bytes(b">entry\r\nAC\r\n//\r\n")
        self.pair = self.ann, self.fasta
        translation = self.root / "transChecker.aa.fasta"
        translation.write_bytes(b">protein\nM\n")
        self.files = [*self.pair, translation]

    def publish(self) -> Path:
        return publish_submission(self.root, self.files, gzip_sources=self.pair)

    def test_stamped_copies_reuse_repair_source_change_and_opt_out(self) -> None:
        final = self.publish()
        copies = [final / (path.name + ".gz") for path in self.pair]
        self.assertCountEqual(final.glob("*.gz"), copies)
        stamp = json.loads((final / ".msspack-generation.json").read_text())
        for source, copy in zip(self.pair, copies, strict=True):
            data = copy.read_bytes()
            self.assertEqual(gzip.decompress(data), source.read_bytes())
            self.assertEqual((final / source.name).read_bytes(), source.read_bytes())
            self.assertEqual(stamp["published"][copy.name]["sha256"], hashlib.sha256(data).hexdigest())
        generation = final.resolve()
        with patch("msspack.output_state.atomic_gzip_writer", side_effect=AssertionError):
            self.publish()
        self.assertEqual(final.resolve(), generation)

        member = copies[1]
        original = member.read_bytes()
        info = member.stat()
        member.write_bytes(original[:-1] + bytes([original[-1] ^ 1]))
        os.utime(member, ns=(info.st_atime_ns, info.st_mtime_ns))
        self.publish()
        self.assertEqual(member.read_bytes(), original)
        member.unlink()
        member.symlink_to(self.fasta)
        self.publish()
        self.assertFalse(member.is_symlink())
        self.assertEqual(member.read_bytes(), original)
        member.unlink()
        self.publish()
        self.assertEqual(member.read_bytes(), original)
        self.fasta.write_bytes(b">entry\nGT\n//\n")
        self.publish()
        self.assertEqual(gzip.decompress(member.read_bytes()), self.fasta.read_bytes())
        publish_submission(self.root, self.files)
        self.assertFalse(list(final.glob("*.gz")))
        self.assertEqual((final / self.fasta.name).read_bytes(), self.fasta.read_bytes())

    def test_stamped_gzip_must_still_expand_to_reviewed_bytes(self) -> None:
        final = self.publish()
        member = final / "test.ann.txt.gz"
        changed = gzip.compress(b"different annotation")
        member.write_bytes(changed)
        stamp = final / ".msspack-generation.json"
        record = json.loads(stamp.read_text())
        record["published"][member.name].update(size=len(changed), sha256=hashlib.sha256(changed).hexdigest())
        stamp.write_text(json.dumps(record))
        self.publish()
        self.assertEqual(gzip.decompress(member.read_bytes()), self.ann.read_bytes())

    def test_partial_or_silently_short_write_leaves_no_new_generation(self) -> None:
        final = publish_submission(self.root, self.files)
        active = final.resolve()
        before = set(self.generations.iterdir())
        write = gzip.GzipFile.write

        def fail_second(stream, data):
            if data.startswith(b">entry"):
                write(stream, data[:3])
                raise OSError("disk full")
            return write(stream, data)

        with patch.object(gzip.GzipFile, "write", fail_second), self.assertRaisesRegex(OSError, "disk full"):
            self.publish()
        with (
            patch.object(gzip.GzipFile, "write", return_value=0),
            self.assertRaisesRegex(MSSPackError, "differs from source"),
        ):
            self.publish()
        self.assertEqual(final.resolve(), active)
        self.assertEqual(set(self.generations.iterdir()), before)
        self.assertFalse(list(final.glob("*.gz")))
        self.assertEqual((final / self.ann.name).read_bytes(), self.ann.read_bytes())

    def test_rejects_collisions_and_redirected_generations(self) -> None:
        collision = self.root / "test.fasta.gz"
        collision.write_bytes(b"keep")
        with self.assertRaises(MSSPackError):
            publish_submission(self.root, [*self.files, collision], gzip_sources=self.pair)
        for invalid in ((self.ann, self.ann), (collision,)):
            with self.subTest(invalid=invalid), self.assertRaises(MSSPackError):
                publish_submission(self.root, self.files, gzip_sources=invalid)
        self.assertEqual(collision.read_bytes(), b"keep")
        other = self.root / "other"
        other.mkdir()
        self.generations.symlink_to(other, target_is_directory=True)
        with self.assertRaisesRegex(MSSPackError, "symlink"):
            self.publish()
        self.assertFalse((self.root / "final").exists())
        self.assertEqual(list(other.iterdir()), [])
