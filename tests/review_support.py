"""Local mock tool jobs shared by validation and mandatory review tests."""

import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

from msspack.validation import (
    ValidationArtifacts,
    ValidationCheckResult,
    load_validation_summary,
)


class ValidationJobCase(unittest.TestCase):
    def setUp(self) -> None:
        base = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.files = ValidationArtifacts(base / "a.ann", base / "a.fa", base / "logs", base / "results")
        self.files.ann_path.write_text("COMMON\n")
        self.files.fasta_path.write_text(">demo\nATG\n")
        self.tools = {
            name: SimpleNamespace(version="1", root=base / name)
            for name in ("parser", "transchecker")
        }
        for tool in self.tools.values():
            tool.root.mkdir()
        self.enterContext(patch("msspack.validation.require_installed", return_value=self.tools))
        self.parser = self.enterContext(patch("msspack.validation.run_parser"))
        self.checker = self.enterContext(patch("msspack.validation.run_transchecker"))
        self.parser.side_effect = lambda *args, **kwargs: self.files.parser_log.touch()
        self.checker.side_effect = self.fake_transchecker

    def fake_transchecker(self, *args: object, **kwargs: object) -> None:
        self.files.transchecker_log.touch()
        self.files.aa_fasta.touch()
        self.files.nuc_fasta.touch()

    def failed_checks(self) -> tuple[ValidationCheckResult, ...]:
        summary = load_validation_summary(self.files.validation_summary)
        assert summary is not None
        self.assertEqual(summary.status, "failed")
        return summary.checks
