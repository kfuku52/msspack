import os
import sys
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from threading import Barrier
from unittest.mock import patch

from msspack.config import ConfigError, load_config, writing_config
from msspack.workflow import database_directory_override


class ConfigTests(unittest.TestCase):
    def setUp(self) -> None:
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.base = Path(temporary.name)
        self.config_path = self.base / "msspack.toml"
        fixture = Path(__file__).parent / "fixtures" / "minimal_pack" / "config.toml"
        self.original = fixture.read_text(encoding="utf-8")
        self.config_path.write_text(self.original, encoding="utf-8")

    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_load_config_populates_defaults_and_resolves_paths(self) -> None:
        self.config_path.write_text(
            self.original.replace("run_gapjust = false\n", "")
            .replace("locus_tag_digits = 6\n", "")
            .replace('datatype = "WGS"\n', ""),
            encoding="utf-8",
        )
        config = load_config(self.config_path)

        self.assertEqual(config.project.name, "Fixture")
        self.assertEqual(config.sample.locus_tag_digits, 6)
        self.assertEqual(config.submission.datatype, "WGS")
        self.assertEqual(config.submission.hold_date, "20271231")
        self.assertTrue(config.pipeline.run_gapjust)
        self.assertEqual(config.pipeline.coordinate_duplicate_policy, "longest_valid_cds")
        self.assertEqual(config.plots.coordinate_duplicate_limit, 50)
        self.assertEqual(config.tools.java, "java")
        self.assertEqual(config.busco.command, "busco")
        self.assertTrue(config.busco.auto_lineage)
        self.assertTrue(config.busco.run_cds)
        self.assertFalse(config.busco.run_genome)
        self.assertEqual(config.busco.cds_mode, "transcriptome")
        self.assertFalse(config.functional_annotation.enabled)
        self.assertTrue(config.functional_annotation.swissprot_enabled)
        self.assertTrue(config.functional_annotation.pfam_enabled)
        self.assertEqual(config.fasta_path, (self.base / "input.fa").resolve())
        self.assertEqual(config.gff_path, (self.base / "input.gff3").resolve())
        self.assertEqual(config.output_dir, (self.base / "build" / "Fixture").resolve())
        self.assertEqual(config.database_dir, (self.base / "msspack_db").resolve())
        self.assertEqual(config.busco_database_dir, (self.base / "msspack_db" / "busco").resolve())

        shared_root = self.base / "shared-databases"
        with patch.dict("os.environ", {"MSSPACK_DB_DIR": str(shared_root)}):
            self.assertEqual(config.database_dir, shared_root)
            self.assertEqual(config.busco_database_dir, shared_root / "busco")

    def test_tilde_paths_preserve_config_values_and_absolute_links(self) -> None:
        home = self.base / "home"
        home.symlink_to(self.base, target_is_directory=True)
        self.config_path.write_text(
            self.original.replace("input.fa", "~/input.fa").replace("build/Fixture", "~/output")
        )
        with patch.dict("os.environ", HOME=str(home), USERPROFILE=str(home)):
            config = load_config("~/msspack.toml")
            self.assertEqual(config.base_dir, self.base.resolve())
            self.assertEqual(config.inputs.fasta, "~/input.fa")
            self.assertEqual(config.project.output_dir, "~/output")
            self.assertEqual(config.fasta_path, home / "input.fa")
            self.assertEqual(config.output_dir, home / "output")
            self.assertEqual(config.gff_path, self.base.resolve() / "input.gff3")

    def test_concurrent_database_overrides_are_isolated(self) -> None:
        config = load_config(self.config_path)
        barrier = Barrier(2, timeout=10)

        def database_for(directory: str) -> Path:
            with database_directory_override(directory):
                barrier.wait()
                root = config.database_dir
                barrier.wait()
                return root

        with patch.dict("os.environ", {"MSSPACK_DB_DIR": "shared"}), ThreadPoolExecutor(2) as pool:
            self.assertEqual(list(pool.map(database_for, ["a", "b"])),
                             [(self.base / name).resolve() for name in ("a", "b")])
            self.assertEqual(config.database_dir, (self.base / "shared").resolve())

    def test_default_output_accepts_nested_project_names(self) -> None:
        self.config_path.write_text(self.original.replace(
            'name = "Fixture"\noutput_dir = "build/Fixture"', 'name = "group/Fixture"'
        ))
        self.assertEqual(load_config(self.config_path).output_dir,
                         (self.base / "build/group/Fixture").resolve())

    def test_load_config_preserves_explicit_settings(self) -> None:
        text = self.original.replace('locus_tag = "Fix"', 'locus_tag = "Test_123-demo.v1"')
        text = text.replace(
            'collection_date = "2026-01-02"',
            'collection_date = "2020-06-10/2020-10-14"',
        ).replace("run_gapjust = false", 'run_gapjust = false\ncoordinate_duplicate_policy = "first"')
        self.config_path.write_text(
            text + """
[plots]
coordinate_duplicate_limit = 125
[functional_annotation]
enabled = true
threads = 3
min_identity = 30
[functional_annotation.consistency]
enabled = true
harmonize_safe_equivalents = true
auto_resolve_conflicts = false
family_identity = 72.0
source_pair_min_pairs = 7
[functional_annotation.taxonomy]
enabled = true
target_taxon_id = 45172
resolve_scientific_name = false
offline = true
busco_crosscheck = false
strict = true
distant_specificity_identity = 55.0
""",
            encoding="utf-8",
        )
        config = load_config(self.config_path)

        self.assertEqual(config.sample.locus_tag, "Test_123-demo.v1")
        self.assertEqual(config.sample.collection_date, "2020-06-10/2020-10-14")
        self.assertEqual(config.pipeline.coordinate_duplicate_policy, "first")
        self.assertEqual(config.plots.coordinate_duplicate_limit, 125)
        annotation = config.functional_annotation
        self.assertTrue(annotation.enabled)
        self.assertEqual(annotation.threads, 3)
        self.assertEqual(annotation.min_identity, 30.0)
        self.assertIsInstance(annotation.min_identity, float)
        self.assertTrue(annotation.consistency.enabled)
        self.assertTrue(annotation.consistency.harmonize_safe_equivalents)
        self.assertFalse(annotation.consistency.auto_resolve_conflicts)
        self.assertEqual(annotation.consistency.family_identity, 72.0)
        self.assertEqual(annotation.consistency.source_pair_min_pairs, 7)
        self.assertTrue(annotation.taxonomy.enabled)
        self.assertEqual(annotation.taxonomy.target_taxon_id, 45172)
        self.assertFalse(annotation.taxonomy.resolve_scientific_name)
        self.assertTrue(annotation.taxonomy.offline)
        self.assertFalse(annotation.taxonomy.busco_crosscheck)
        self.assertTrue(annotation.taxonomy.strict)
        self.assertEqual(annotation.taxonomy.distant_specificity_identity, 55.0)

    def test_load_config_allows_omitting_hold_date_for_immediate_release(self) -> None:
        self.config_path.write_text(
            self.original.replace('hold_date = "20271231"\n', ""), encoding="utf-8",
        )
        self.assertEqual(load_config(self.config_path).submission.hold_date, "")

    def _config_error(self) -> str:
        with self.assertRaises(ConfigError) as raised:
            load_config(self.config_path)
        message = str(raised.exception)
        self.assertIn(str(self.config_path.resolve()), message)
        return message

    def test_missing_config_and_directory_have_distinct_errors(self) -> None:
        self.config_path.unlink()
        self.assertIn("Could not read config file", self._config_error())
        self.config_path.mkdir()
        self.assertIn("regular file", self._config_error())

    @unittest.skipUnless(
        hasattr(os, "mkfifo") and hasattr(os, "O_NONBLOCK"), "requires nonblocking FIFOs"
    )
    def test_config_replaced_by_fifo_between_stat_and_open(self) -> None:
        fifo = self.base / "pipe"
        os.mkfifo(fifo)
        real_open = os.open

        def open_fifo(_name: str, flags: int) -> int:
            # Simulate replacement without letting a blocking open reach the pipe.
            self.assertTrue(flags & os.O_NONBLOCK)
            return real_open(fifo, flags)

        with writing_config(self.config_path) as writer, patch("os.open", open_fifo):
            self.assertIn("regular file", self._config_error())
            with self.assertRaisesRegex(ConfigError, "config.*changed.*rerun[.]$"):
                writer.check()

    def test_read_errors_identify_the_file_without_echoing_input(self) -> None:
        depth = sys.getrecursionlimit() + 1
        for payload, reason in (
            (b"# hidden\xff", "UTF-8"),
            (b'name = "hidden', "Invalid TOML"),
            (b"hidden = " + b"[" * depth + b"]" * depth, "nesting"),
        ):
            with self.subTest(reason=reason):
                self.config_path.write_bytes(payload)
                message = self._config_error()
                self.assertIn(reason, message)
                self.assertNotIn("hidden", message)

    def test_oversized_decimal_is_a_config_error_even_if_tomllib_rejects_it(self) -> None:
        huge = "9" * 5000
        self.config_path.write_text(
            self.original + f"\n[databases]\nlock_poll_seconds = {huge}", encoding="utf-8",
        )
        message = self._config_error()
        self.assertNotIn(huge, message)

    def test_integer_overflow_identifies_the_float_setting(self) -> None:
        huge = "9" * 350
        for section, key in (
            ("databases", "lock_poll_seconds"),
            ("functional_annotation", "evalue"),
            ("functional_annotation.taxonomy", "distant_specificity_identity"),
            ("functional_annotation.consistency", "family_identity"),
        ):
            with self.subTest(section=section):
                self.config_path.write_text(
                    self.original + f"\n[{section}]\n{key} = {huge}\n", encoding="utf-8",
                )
                message = self._config_error()
                self.assertIn(f"{section}.{key}", message)
                self.assertIn("finite", message)
                self.assertNotIn(huge, message)

    def test_nested_setting_errors_identify_the_table_and_field(self) -> None:
        organelles = """
[[organelles]]
name = "pt"
organelle = "plastid"
genbank = "pt.gb"
[[organelles]]
name = "mt"
organelle = "mitochondrion"
genbank = "mt.gb"
"""
        for setting, key, reason in (
            ("st_comment.assembly_method = false", "st_comment.assembly_method", "str"),
            (r'st_comment.assembly_name = "hidden\tdata"', "st_comment.assembly_name", "control"),
            ('st_comment.genome_coverage = "hidden"', "st_comment.genome_coverage", "positive"),
            (r'ff_definition.ctg = "hidden\u0000"', "ff_definition.ctg", "control"),
            (r'topology."hidden\nid" = "linear"', "topology", "control"),
            ('completeness.ctg = "hidden"', "completeness.ctg", "one of"),
            ('omit_features = ["exon", true]', "omit_features[1]", "str"),
            (r'omit_features = ["exon", "hidden\r"]', "omit_features[1]", "control"),
            (r'trna_overrides."hidden\ntag" = {}', "trna_overrides", "control"),
            (r'trna_overrides.t = {gene = "trnI", product = "hidden\t"}',
             "trna_overrides.t.product", "control"),
            ('trna_overrides.t = {gene = false, product = "hidden"}',
             "trna_overrides.t.gene", "str"),
            ('typo = "hidden"', "typo", "Unknown"),
        ):
            with self.subTest(key=key):
                self.config_path.write_text(self.original + organelles + setting, encoding="utf-8")
                message = self._config_error()
                self.assertIn(f"organelles[1].{key}", message)
                self.assertIn(reason, message)
                self.assertNotIn("hidden", message)

    def test_regex_errors_identify_the_pattern_without_echoing_it(self) -> None:
        depth = sys.getrecursionlimit() + 1
        for pattern, reason in (
            ("hidden(", "position"),
            ("(?P<hidden-name>x)", "position"),
            ("hidden{4294967296}", "number"),
            ("(" * depth + "hidden" + ")" * depth, "nesting"),
        ):
            with self.subTest(length=len(pattern)):
                self.config_path.write_text(self.original.replace(
                    "replace_product_patterns = []",
                    f'replace_product_patterns = ["ok", "{pattern}"]',
                ), encoding="utf-8")
                message = self._config_error()
                self.assertIn("pipeline.replace_product_patterns[1]", message)
                self.assertIn(reason, message)
                self.assertNotIn("hidden", message)

    def test_load_config_rejects_invalid_settings(self) -> None:
        cases = (
            (self.original[self.original.index("[project.approvals]"):self.original.index("[inputs]")],
             "approvals = true\n", "project.approvals"),
            ("[project.approvals]", "[project.approvals]\nshort_cds = 'all'", "exact"),
            ("[project.approvals]", "[project.approvals]\n" + "a" * 64 + " = ' '", "justification"),
            ('name = "Fixture"\noutput_dir = "build/Fixture"', 'name = "../other"', "project.name"),
            ("", '\n[[organelles]]\nname = "pt"\nfasta = "pt.fa"\n', "organelle"),
            (
                self.original.split("[inputs]")[0],
                'project = "oops"\n',
                "project",
            ),
            ("", '\n[busco]\nauto_lineage = false\nlineage_dataset = ""\n', "lineage_dataset"),
            ('locus_tag = "Fix"', "locus_tag = '../victim'", "sample.locus_tag"),
            ('locus_tag = "Fix"', r"locus_tag = '..\victim'", "sample.locus_tag"),
            ('locus_tag = "Fix"', "locus_tag = 'C:victim'", "sample.locus_tag"),
            ('hold_date = "20271231"', 'hold_date = "2026-12-31"', "hold_date"),
            ('hold_date = "20271231"', 'hold_date = "20271399"', "hold_date"),
            ('collection_date = "2026-01-02"', 'collection_date = "2026/01/01"', "collection_date"),
            (
                'collection_date = "2026-01-02"',
                'collection_date = "2020-10-14/2020-06-10"',
                "collection_date",
            ),
            (
                'feature_with_gap = "misc_feature"',
                'feature_with_gap = "bad-value"',
                "feature_with_gap",
            ),
            (
                "run_gapjust = false",
                'run_gapjust = false\ncoordinate_duplicate_policy = "unsupported"',
                "coordinate_duplicate_policy",
            ),
            ("", "\n[plots]\ncoordinate_duplicate_limit = 0\n", "plots.coordinate_duplicate_limit"),
            ("", "\n[databases]\nlock_poll_seconds = 0\n", "databases.lock_poll_seconds"),
            ("", "\n[databases]\nlock_poll_seconds = nan\n", "databases.lock_poll_seconds"),
            ("", "\n[databases]\nlock_poll_seconds = inf\n", "databases.lock_poll_seconds"),
            (
                "", "\n[databases]\nlock_heartbeat_seconds = 60\nlock_stale_seconds = 60\n",
                "databases.lock_stale_seconds",
            ),
            ('genome_coverage = "10x"', 'genome_coverage = "tenfold"', "genome_coverage"),
            ("run_gapjust = false", 'run_gapjust = "false"', "pipeline.run_gapjust"),
            (
                "run_gapjust = false",
                "run_gapjust = false\nvalidate_with_parsr = false",
                "pipeline.validate_with_parsr",
            ),
            (
                "replace_product_patterns = []",
                'replace_product_patterns = ["("]',
                "replace_product_patterns",
            ),
            ('genetic_code = "1"', 'genetic_code = "999"', "genetic code"),
            (
                'title = "Fixture genome sequencing"',
                'title = """Fixture genome\nsequencing"""',
                "control characters",
            ),
            ("", "\n[functional_annotation]\nthreads = true\n", "functional_annotation.threads"),
            ("", "\n[functional_annotation]\nthreads = 3.0\n", "functional_annotation.threads"),
            ("", "\n[functional_annotation]\nmin_identity = false\n", "functional_annotation.min_identity"),
            ("", '\n[functional_annotation]\nmin_identity = "3"\n', "functional_annotation.min_identity"),
            ("", "\n[functional_annotation]\nenabled = 0\n", "functional_annotation.enabled"),
            ("", "\n[functional_annotation]\nevalue = nan\n", "functional_annotation.evalue"),
            ("", "\n[functional_annotation]\nevalue = inf\n", "functional_annotation.evalue"),
            ("", "\n[functional_annotation]\nevalue = -inf\n", "functional_annotation.evalue"),
            (
                "", "\n[functional_annotation.taxonomy]\ntarget_taxon_id = true\n",
                "functional_annotation.taxonomy.target_taxon_id",
            ),
            (
                "", "\n[functional_annotation.taxonomy]\ndistant_specificity_identity = nan\n",
                "functional_annotation.taxonomy.distant_specificity_identity",
            ),
            (
                "", "\n[functional_annotation.consistency]\nfamily_identity = false\n",
                "functional_annotation.consistency.family_identity",
            ),
            (
                "", "\n[functional_annotation.consistency]\nfamily_identity = inf\n",
                "functional_annotation.consistency.family_identity",
            ),
            (
                "", "\n[functional_annotation.taxonomy]\nunknown_taxonomy_option = true\n",
                "functional_annotation.taxonomy.unknown_taxonomy_option",
            ),
            (
                "", "\n[functional_annotation.consistency]\nunknown_threshold = 1\n",
                "functional_annotation.consistency.unknown_threshold",
            ),
        )
        for old, new, message in cases:
            with self.subTest(setting=message, value=new):
                text = self.original.replace(old, new) if old else self.original + new
                self.config_path.write_text(text, encoding="utf-8")
                with self.assertRaisesRegex(ConfigError, message):
                    load_config(self.config_path)


if __name__ == "__main__":
    unittest.main()
