import csv
import io
import json
import tempfile
import unittest
from contextlib import chdir, redirect_stderr, redirect_stdout
from pathlib import Path
from unittest.mock import patch

from msspack import submission_update
from msspack.cli import main
from msspack.utils import MSSPackError


class SubmissionUpdateTests(unittest.TestCase):
    def setUp(self) -> None:
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.base = Path(self.tmp.name)
        self.ann = self.base / "input.ann.txt"
        self.fasta = self.base / "input.fasta"
        self.mapping = self.base / "mapping.tsv"
        self.output = self.base / "update"
        self.ann.write_text(
            "COMMON\tDBLINK\t\tproject\tPRJDB1\n"
            "scaffold1\tsource\t1..12\torganism\tTest species\n"
            "\t\t\tsubmitter_seqid\t@@[entry]@@\n"
            "\tmRNA\tjoin(1..6,10..12)\tlocus_tag\tTest_1\n"
            "\texon\t1..6\tlocus_tag\tTest_1\n"
            "\t\t\tnote\tremove this exon qualifier too\n"
            "\t5'UTR\t1..3\tlocus_tag\tTest_1\n"
            "\tCDS\tjoin(4..6,10..12)\tlocus_tag\tTest_1\n"
            "\t\t\tprotein_id\tGAB2236588.1\n"
            "\t\t\tproduct\thypothetical protein\n"
            "\texon\t7..9\tlocus_tag\tTest_1\n"
            "\texon\tcomplement(1..6)\tlocus_tag\tTest_1\n"
            "\t3'UTR\t10..12\tlocus_tag\tOther_1\n",
            encoding="utf-8",
        )
        self.fasta.write_text(">scaffold1 original header\nacgTNN\nACGTNN\n//\n", encoding="utf-8")
        self.mapping.write_text(
            "entry\taccession\tsubmitter_seqid\nscaffold1\tBAAGII010000001\tscaffold1\n",
            encoding="utf-8",
        )

    def run_update(self, **kwargs: bool) -> Path:
        return submission_update.prepare_update(
            ann_path=self.ann, fasta_path=self.fasta, mapping_path=self.mapping,
            output_dir=self.output, **kwargs,
        )

    def test_preserves_bases_cds_protein_id_and_explicit_seqid(self) -> None:
        original = self.ann.read_text()
        self.run_update()
        ann = (self.output / "update.ann.txt").read_text()
        self.assertIn("BAAGII010000001\tsource", ann)
        self.assertIn("\tsubmitter_seqid\tscaffold1\n", ann)
        self.assertIn("\tprotein_id\tGAB2236588.1\n", ann)
        self.assertIn("\tCDS\tjoin(4..6,10..12)", ann)
        self.assertNotIn("remove this exon qualifier", ann)
        self.assertNotIn("\t5'UTR\t", ann)
        self.assertIn("\texon\t7..9", ann)
        self.assertIn("\texon\tcomplement(1..6)", ann)
        self.assertIn("\t3'UTR\t10..12\tlocus_tag\tOther_1", ann)
        self.assertEqual((self.output / "update.fasta").read_text(),
                         ">BAAGII010000001\nacgTNN\nACGTNN\n//\n")
        self.assertEqual(self.ann.read_text(), original)
        manifest = json.loads((self.output / "update-manifest.json").read_text())
        self.assertEqual(manifest["sequences"]["scaffold1"]["length"], 12)
        self.assertEqual(manifest["feature_counts"]["omitted_exon"], 1)

    def test_utr_opt_in(self) -> None:
        self.run_update(retain_utr_features=True)
        ann = (self.output / "update.ann.txt").read_text()
        self.assertIn("\t5'UTR\t1..3", ann)
        self.assertNotIn("\texon\t1..6", ann)

    def test_review_warns_about_invalid_update_without_extra_output(self) -> None:
        self.ann.write_text("COMMON\tDATE\t\thold_date\t20300229\n" + self.ann.read_text())
        with self.assertLogs("msspack.submission_checks", level="WARNING") as messages:
            self.run_update()
        message, = messages.output
        self.assertIn(str(self.output / "update.ann.txt"), message)
        self.assertIn("invalid_hold_date=1", message)
        self.assertIn("short_cds=1", message)
        self.assertCountEqual([p.name for p in self.output.iterdir()],
                              ["update.ann.txt", "update.fasta", "update-manifest.json"])
        self.assertIn("20300229", (self.output / "update.ann.txt").read_text())

    def test_review_failure_discards_staged_directory(self) -> None:
        with patch.object(submission_update, "review_edits", side_effect=MSSPackError("review failed")):
            with self.assertRaisesRegex(MSSPackError, "review failed"):
                self.run_update()
        self.assertCountEqual(self.base.iterdir(), [self.ann, self.fasta, self.mapping])

    def test_refuses_overwrite(self) -> None:
        self.run_update()
        with self.assertRaisesRegex(MSSPackError, "already exists"):
            self.run_update()

    def test_refuses_dangling_output_link_before_reading_mapping(self) -> None:
        target = self.base / "missing"
        self.output.symlink_to(target, target_is_directory=True)
        self.mapping.unlink()
        with self.assertRaisesRegex(MSSPackError, "already exists"):
            self.run_update()
        self.assertEqual(self.output.readlink(), target)
        self.assertFalse(target.exists())

    def test_refuses_output_created_during_staging(self) -> None:
        rewrite = submission_update._rewrite_fasta

        def create_output(*args, **kwargs):
            result = rewrite(*args, **kwargs)
            self.output.mkdir()
            return result

        with patch.object(submission_update, "_rewrite_fasta", create_output):
            with self.assertRaisesRegex(MSSPackError, "already exists"):
                self.run_update()
        self.assertEqual(list(self.output.iterdir()), [])
        self.assertEqual(list(self.base.glob(".msspack-update-*")), [])

    def test_quoted_mapping_with_crlf_and_no_final_newline(self) -> None:
        text = self.mapping.read_text().replace('\tscaffold1\n', '\t"scaff""oldé"')
        self.mapping.write_text(text, encoding="utf-8", newline="\r\n")
        self.run_update()
        ann = (self.output / "update.ann.txt").read_text(encoding="utf-8")
        self.assertIn('\tsubmitter_seqid\tscaff"oldé\n', ann)

    def test_mapping_errors_identify_file_without_publishing(self) -> None:
        prefix = self.mapping.read_bytes().rsplit(b"\t", 1)[0] + b"\t"
        for case, data, line in (
            ("header", b'"entry"x', 1),
            ("unterminated", prefix + b'"scaffold1', 2),
            ("trailing-junk", prefix + b'"scaffold"1', 2),
            ("multiline", prefix + b'"scaffold\n1', 3),
            ("nul", prefix + b"scaff\x00old1", 2),
            ("delete", prefix + b"scaffold\x7f", 2),
            ("quoted-tab", prefix + b'"scaff\told1"', 2),
            ("oversized", prefix + b"x" * (csv.field_size_limit() + 1), 2),
            ("bad-accession", prefix.replace(b"BAAGII010000001", b"x" * 4096) + b"id", 2),
            ("encoding", prefix + b"x" * 9000 + b"\n\xff", None),
        ):
            with self.subTest(case=case):
                self.output = self.base / case
                self.mapping.write_bytes(data)
                with self.assertRaises(MSSPackError) as caught:
                    self.run_update()
                message = str(caught.exception)
                self.assertLess(len(message), len(str(self.mapping)) + 200)
                self.assertIn(str(self.mapping), message)
                if line is None:
                    self.assertIn("UTF-8", message)
                    self.assertNotIn("line ", message)
                else:
                    self.assertIn(f"line {line}", message)
                self.assertFalse(self.output.exists())

    def test_rejects_incomplete_or_duplicate_mapping(self) -> None:
        for extra in (
            "scaffold2\tBAAGII010000002\tscaffold2\n",
            "scaffold1\tBAAGII010000002\tscaffold2\n",
            "scaffold2\tBAAGII010000001\tscaffold2\n",
        ):
            with self.subTest(extra=extra):
                initial = self.mapping.read_text()
                self.mapping.write_text(initial + extra)
                with self.assertRaises(MSSPackError):
                    self.run_update()
                self.assertFalse(self.output.exists())
                self.mapping.write_text(initial)

    def test_rejects_mismatched_fasta_without_partial_outputs(self) -> None:
        self.fasta.write_text(">wrong\nACGT\n//\n")
        with self.assertRaisesRegex(MSSPackError, "FASTA entry"):
            self.run_update()
        self.assertFalse(self.output.exists())

    def test_rejects_conflicting_submitter_seqid(self) -> None:
        self.ann.write_text(self.ann.read_text().replace("@@[entry]@@", "different"))
        with self.assertRaisesRegex(MSSPackError, "conflicts"):
            self.run_update()
        self.assertFalse(self.output.exists())

    def test_cli(self) -> None:
        self.assertEqual(main([
            "prepare-update", "--ann", str(self.ann), "--fasta", str(self.fasta),
            "--mapping", str(self.mapping), "--output-dir", str(self.output),
        ]), 0)
        self.assertTrue((self.output / "update-manifest.json").is_file())

    def test_cli_expands_home_and_keeps_literal_tilde_relative(self) -> None:
        work = self.base / "work"
        work.mkdir()
        args = [
            "prepare-update", "--ann", "~/input.ann.txt", "--fasta", "~/input.fasta",
            "--mapping", "~/mapping.tsv", "--output-dir",
        ]
        with chdir(work), patch.dict("os.environ", HOME=str(self.base), USERPROFILE=str(self.base)):
            for value, expected in (("~/update", self.output), ("./~literal", Path("~literal"))):
                with self.subTest(value=value), redirect_stdout(io.StringIO()) as stdout:
                    self.assertEqual(main([*args, value]), 0)
                    self.assertEqual(stdout.getvalue().splitlines()[0], str(expected))
                    self.assertTrue((expected / "update-manifest.json").is_file())
            self.assertFalse(Path("~").exists())

    def test_cli_rejects_unknown_home_and_dangling_output_link(self) -> None:
        target = self.base / "missing"
        self.output.symlink_to(target, target_is_directory=True)
        bad = f"~msspack-missing-{self.base.name}/update"
        with (
            chdir(self.base),
            patch.dict("os.environ", HOME=str(self.base), USERPROFILE=str(self.base), USERNAME="fixture"),
        ):
            for value, message in ((bad, "home directory"), ("~/update", "already exists")):
                with self.subTest(value=value), redirect_stderr(io.StringIO()) as stderr:
                    self.assertEqual(main([
                        "prepare-update", "--ann", self.ann.name, "--fasta", self.fasta.name,
                        "--mapping", self.mapping.name, "--output-dir", value,
                    ]), 1)
                    self.assertIn(message, stderr.getvalue())
                    self.assertFalse(Path(value).parent.exists())
            self.assertEqual(self.output.readlink(), target)
            self.assertFalse(target.exists())

    def test_writes_mss_terminators_for_plain_fasta(self) -> None:
        self.mapping.write_text(self.mapping.read_text() + "scaffold2\tBAAGII010000002\tscaffold2\n")
        self.ann.write_text(self.ann.read_text() + "scaffold2\tsource\t1..3\n")
        self.fasta.write_text(">scaffold1\nacgTNNACGTNN\n>scaffold2\nATG")
        self.run_update()
        self.assertEqual((self.output / "update.fasta").read_text(),
                         ">BAAGII010000001\nacgTNNACGTNN\n//\n>BAAGII010000002\nATG\n//\n")

    def test_rejects_source_length_mismatch(self) -> None:
        self.ann.write_text(self.ann.read_text().replace("source\t1..12", "source\t1..13"))
        with self.assertRaisesRegex(MSSPackError, "lengths differ"):
            self.run_update()
        self.assertFalse(self.output.exists())

    def test_retains_fuzzy_and_unrepresented_locations(self) -> None:
        self.ann.write_text(self.ann.read_text() + "\texon\t<1..6\tlocus_tag\tTest_1\n")
        self.run_update()
        self.assertIn("\texon\t<1..6", (self.output / "update.ann.txt").read_text())

    def test_multiple_entries_and_duplicate_fasta(self) -> None:
        self.mapping.write_text(self.mapping.read_text()
                                + "scaffold2\tBAAGII010000002\tscaffold2\n")
        self.ann.write_text(self.ann.read_text()
                            + "scaffold2\tsource\t1..4\torganism\tTest species\n")
        self.fasta.write_text(self.fasta.read_text() + ">scaffold2\nACGT\n//\n")
        self.run_update()
        self.assertIn(">BAAGII010000002", (self.output / "update.fasta").read_text())
        self.assertIn("\tsubmitter_seqid\tscaffold2", (self.output / "update.ann.txt").read_text())
        self.output = self.base / "duplicate"
        self.fasta.write_text(self.fasta.read_text() + ">scaffold2\nACGT\n//\n")
        with self.assertRaisesRegex(MSSPackError, "duplicate FASTA"):
            self.run_update()
        self.assertFalse(self.output.exists())

    def test_accepts_feature_headers_without_qualifiers(self) -> None:
        self.ann.write_text(self.ann.read_text() + "\tmisc_feature\t7..9\n")
        self.run_update()
        self.assertIn("\tmisc_feature\t7..9\t\t\n",
                      (self.output / "update.ann.txt").read_text())
