import json
import os
import shutil
import tempfile
import unittest
from html.parser import HTMLParser
from pathlib import Path
from unittest.mock import patch
from urllib.parse import unquote, urljoin, urlsplit

from msspack.config import load_config
from msspack.demo import write_demo_dataset
from msspack.pipeline_plot_data import load_pipeline_validation_summary
from msspack.report import _render_html, _render_pipeline_plots, _write_html_report, run_html_report
from msspack.utils import MSSPackError
from msspack.workflow import run_all


class _ReportLinks(HTMLParser):
    def __init__(self, html: str) -> None:
        super().__init__()
        self.urls: list[tuple[str, str]] = []
        self.feed(html)
        self.close()

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        for key, value in attrs:
            if key in ("href", "src"):
                self.urls.append((key, value or ""))


def _write_minimal_config(base: Path) -> Path:
    config_path = base / "demo.toml"
    fixture = Path(__file__).parent / "fixtures" / "minimal_pack" / "config.toml"
    config_path.write_text(
        fixture.read_text(encoding="utf-8").replace("Fixture", "Demo"),
        encoding="utf-8",
    )
    return config_path


class ReportTests(unittest.TestCase):
    @patch.dict("os.environ", MSSPACK_DB_DIR="")
    def test_copied_demo_uses_local_artifacts_with_and_without_original(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            original = write_demo_dataset(Path(tmp) / "original")
            pack = run_all(original / "config.toml", run_busco=False, validate=False).pipeline
            copy = shutil.copytree(original, original.parent / "日本語 # %", symlinks=True)
            root = copy / pack.root.relative_to(original)
            for present in (True, False):
                with self.subTest(original_present=present):
                    if not present:
                        original.rename(original.with_name("moved"))
                    report = run_html_report(copy / "config.toml")
                    self.assertEqual(report.root, root / "report")
                    html = report.index_html.read_text(encoding="utf-8")
                    urls = [url for _, url in _ReportLinks(html).urls]
                    for name in (
                        pack.ann_path.name, pack.fasta_path.name, "ddbj-validation-summary.json",
                    ):
                        self.assertIn(f"../final/{name}", urls)
                    for url in urls:
                        target = (report.root / unquote(url)).resolve(strict=True)
                        self.assertTrue(target.is_relative_to(root), url)
                    manifest = json.loads((root / "build-manifest.json").read_text(encoding="utf-8"))
                    self.assertEqual(manifest["outputs"]["root"], str(pack.root))
                    for group in manifest["plots"]["pipeline"]["gene_sets"].values():
                        self.assertTrue(Path(group["path"]).is_relative_to(root), group)

    def test_copied_validation_uses_local_summary_and_check_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            old = Path(tmp) / "old"
            root = Path(tmp) / "copy"
            (old / "final").mkdir(parents=True)
            (root / "logs").mkdir(parents=True)
            (root / "final/validation").mkdir(parents=True)
            summary = "final/validation/ddbj-validation-summary.json"
            message = str(old / "logs/parser.log")
            checks = {
                "parser": {
                    "component": "parser", "label": "Parser", "status": "passed",
                    "log_path": message, "message": message,
                },
                "transchecker": {
                    "component": "transchecker", "label": "transChecker", "status": "passed",
                    "outputs": {"aa": str(old / "final/aa.fa")},
                },
            }
            (root / summary).write_text(json.dumps({
                "schema_version": 1, "status": "passed", "attempted": True, "checks": checks,
            }), encoding="utf-8")
            (root / "logs/parser.log").touch()
            (root / "final/aa.fa").touch()
            stale = old / "final/ddbj-validation-summary.json"
            stale.write_text("broken", encoding="utf-8")
            (old / "final/missing.fa").touch()
            external = Path(tmp) / "old-other" / "logs" / "parser.log"
            external.parent.mkdir(parents=True)
            external.touch()
            payload = {
                "outputs": {"root": str(old), "fasta": {"path": str(old / "final/missing.fa")}},
                "validation": {"outputs": {"validation_summary": str(stale), "external": str(external)}},
                "plots": {"pipeline": {"ddbj_validation": {"summary_json": str(old / summary)}}},
            }
            (root / "build-manifest.json").write_text(json.dumps(payload), encoding="utf-8")
            html = _render_html(root / "report", payload, root / "logs")
            self.assertCountEqual(_ReportLinks(html).urls, [
                ("href", "../" + summary), ("href", "../logs/parser.log"),
                ("href", "../final/aa.fa"), ("href", "../../old-other/logs/parser.log"),
            ])
            plotted = load_pipeline_validation_summary(root)
            assert plotted is not None
            self.assertEqual(plotted.checks[0].message, message)
            self.assertEqual(plotted.checks[0].log_path, root / "logs/parser.log")
            self.assertEqual(plotted.checks[1].output_paths["aa"], root / "final/aa.fa")

    def test_pack_stages_select_local_metrics_by_output_in_manifest_order(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            logs = root / "logs"
            logs.mkdir()
            old = root / "previous" / "logs"
            old.mkdir(parents=True)
            (old / "9.old.metrics.json").write_text("broken", encoding="utf-8")
            (logs / "9.old.metrics.json").write_text(
                '{"step":"old & useful","status":"skipped","changed_total":1234}', encoding="utf-8"
            )
            (logs / "9.old.log").touch()
            (logs / "1.new #.metrics.json").write_text('{"step":"second"}', encoding="utf-8")
            (logs / "manual.metrics.json").write_text('{"step":"obsolete"}', encoding="utf-8")
            (logs / "orphan.metrics.json").write_text("{", encoding="utf-8")
            payload = {
                "status": "completed",
                "run": {"status": "failed"},
                "outputs": {"root": str(old.parent)},
                "stages": [
                    {
                        "name": "first <&>",
                        "ran": False,
                        "duration_seconds": 0.25,
                        "outputs": [
                            str(old / "9.old.metrics.json"), "logs/9.old.metrics.json",
                            "logs/9.old.log",
                        ],
                    },
                    {
                        "name": "next",
                        "ran": True,
                        "duration_seconds": 1.5,
                        "outputs": ["./logs/1.new #.metrics.json"],
                    },
                ],
            }
            html = _render_html(root / "report", payload, logs)

        self.assertIn("Pack summary", html)
        self.assertIn("<h3>Status</h3><p>completed</p>", html)
        self.assertNotIn("Run summary", html)
        self.assertIn("first &lt;&amp;&gt;", html)
        self.assertLess(html.index("old &amp; useful"), html.index(">second<"))
        self.assertIn("Reused", html)
        self.assertIn("0.25s", html)
        self.assertIn("Ran", html)
        self.assertIn("1.50s", html)
        self.assertIn("skipped", html)
        self.assertIn("1,234", html)
        self.assertNotIn("obsolete", html)
        self.assertEqual(
            _ReportLinks(html).urls,
            [
                ("href", "../logs/9.old.metrics.json"),
                ("href", "../logs/9.old.log"),
                ("href", "../logs/1.new%20%23.metrics.json"),
            ],
        )

    def test_empty_or_non_metric_outputs_never_fall_back_to_scanning_logs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            logs = root / "logs"
            logs.mkdir()
            outside = root / "manual.metrics.json"
            outside.write_text("broken", encoding="utf-8")
            (logs / outside.name).write_text("also broken", encoding="utf-8")
            (logs / "linked.metrics.json").symlink_to(outside)
            unrelated = [
                "final/review.tsv", str(outside), "../logs/manual.metrics.json",
                "logs/linked.metrics.json",
            ]
            for stages in ([], [{"outputs": []}], [{"name": "review", "outputs": unrelated}]):
                with self.subTest(stages=stages):
                    html = _render_html(root / "report", {"stages": stages}, logs)
                    self.assertEqual(_ReportLinks(html).urls, [])

    def test_unavailable_metrics_keep_stage_execution_without_broken_links(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            logs = root / "logs"
            logs.mkdir()
            stage = {
                "name": "stage",
                "ran": False,
                "duration_seconds": 0.001,
                "outputs": ["logs/missing.metrics.json"],
            }
            html = _render_html(root / "report", {"stages": [stage]}, logs)
            self.assertIn("Reused", html)
            self.assertIn("&lt;0.01s", html)
            self.assertIn("missing.metrics.json", html)
            self.assertNotIn("No metrics recorded", html)
            self.assertEqual(_ReportLinks(html).urls, [])

    def test_legacy_metrics_use_numeric_file_order_without_guessing_execution(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            for name in ("10.tail", "2.early"):
                (root / f"{name}.metrics.json").write_text("{}", encoding="utf-8")
            for payload in ({}, {"stages": [{"name": "2.early", "ran": False}]}):
                with self.subTest(payload=payload):
                    html = _render_html(root / "report", payload, root)
                    self.assertLess(html.index("2.early"), html.index("10.tail"))
                    self.assertNotIn("Reused", html)
                    self.assertIn("unverified", html)

    def test_malformed_recorded_metrics_identify_the_local_file(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            logs = root / "logs"
            logs.mkdir()
            path = logs / "current.metrics.json"
            payload = {"stages": [{"name": "current", "outputs": [str(path)]}]}
            for invalid in (b"{", b"\xff", b"[]", b'{"input_total":1e9999}'):
                with self.subTest(invalid=invalid):
                    path.write_bytes(invalid)
                    with self.assertRaises(MSSPackError) as raised:
                        _render_html(root / "report", payload, logs)
                    self.assertIn(str(path), str(raised.exception))

    def test_bad_report_fields_stop_before_plot_refresh_and_html_write(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config_path = _write_minimal_config(Path(tmp))
            config = load_config(config_path)
            root = config.output_dir
            (root / "logs").mkdir(parents=True)
            manifest = root / "build-manifest.json"
            index = root / "report/index.html"
            index.parent.mkdir()
            index.write_bytes(b"previous report")
            comparisons = {"cds": {"metrics": {"input": None}}}
            for field, payload in (
                ("stage_summary", {"stage_summary": None}),
                ("runtime", {"runtime": []}),
                ("duration_seconds", {"duration_seconds": 10**400}),
                ("stages[1].duration_seconds", {
                    "stages": [None, {"outputs": [], "duration_seconds": 10**400}],
                }),
                ("busco.comparisons.cds.metrics.input", {
                    "busco": {"enabled": True, "comparisons": comparisons},
                }),
            ):
                with self.subTest(field=field), patch("msspack.report.run_pipeline_plots") as plots:
                    original = json.dumps(payload).encode()
                    manifest.write_bytes(original)
                    with self.assertRaises(MSSPackError) as raised:
                        run_html_report(config_path, force=True)
                    plots.assert_not_called()
                    self.assertIn(str(manifest), str(raised.exception))
                    self.assertIn(field, str(raised.exception))
                    with self.assertRaises(MSSPackError) as direct:
                        _write_html_report(config)
                    self.assertEqual(str(direct.exception), str(raised.exception))
                    self.assertEqual(manifest.read_bytes(), original)
                    self.assertEqual(index.read_bytes(), b"previous report")

    def test_report_ignores_unused_legacy_timings_and_inactive_busco_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            config = _write_minimal_config(Path(tmp))
            root = Path(tmp) / "build/Demo"
            (root / "logs").mkdir(parents=True)
            (root / "logs/early.metrics.json").write_text("{}")
            payload = {
                "stages": [{"duration_seconds": 10**400}],
                "run": {"busco_enabled": False},
                "busco": {"enabled": True, "comparisons": {"cds": {"metrics": {"input": None}}}},
            }
            (root / "build-manifest.json").write_text(json.dumps(payload))
            with patch("msspack.report.run_pipeline_plots"):
                html = run_html_report(config).index_html.read_text(encoding="utf-8")
            self.assertIn("early.metrics.json", html)
            self.assertIn("unverified", html)
            self.assertNotIn("BUSCO cds", html)

    def test_report_identifies_bad_metrics_even_when_plots_read_them_first(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = _write_minimal_config(base)
            root = base / "build" / "Demo"
            logs = root / "logs"
            logs.mkdir(parents=True)
            path = logs / "06.drop-duplicate-coordinate-gene.metrics.json"
            (root / "build-manifest.json").write_text(
                json.dumps({"stages": [{"name": "dedup", "outputs": [str(path)]}]}),
                encoding="utf-8",
            )
            for invalid in (
                "{",
                '{"step":"dedup","input_total":1e9999}',
                '{"step":"dedup","input_total":"bad"}',
            ):
                with self.subTest(invalid=invalid):
                    path.write_text(invalid, encoding="utf-8")
                    with self.assertRaises(MSSPackError) as raised:
                        run_html_report(config_path)
                    self.assertIn(str(path), str(raised.exception))

    def test_unrelated_metrics_cannot_mask_a_plot_failure(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = _write_minimal_config(base)
            logs = base / "build" / "Demo" / "logs"
            logs.mkdir(parents=True)
            (logs / "unrelated.metrics.json").write_text("{", encoding="utf-8")
            with patch("msspack.report.run_pipeline_plots", side_effect=ValueError("plot failed")):
                with self.assertRaisesRegex(ValueError, "plot failed"):
                    run_html_report(config_path)

    def test_offline_report_preserves_long_values_in_scrollable_tables(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            identifier = "sample" * 50
            (root / "01.stage.metrics.json").write_text(
                json.dumps({"count_unit": "sequences", "details": {"id": identifier + "<end>"}}),
                encoding="utf-8",
            )
            (root / "01.stage.log").touch()
            payload = {
                "project": identifier + "&run",
                "busco": {"enabled": True, "comparisons": {"cds": {"metrics": {}}}},
            }
            html = _render_html(root / "report", payload, root)

        self.assertIn(f"<h1>{identifier}&amp;run packaging report</h1>", html)
        self.assertIn(f"<td>id={identifier}&lt;end&gt;</td>", html)
        stage = html.split('aria-label="Stage metrics"')[1].split("</table>")[0]
        self.assertIn(">sequences<", stage)
        self.assertIn(">metrics</a>", stage)
        self.assertIn(">log</a>", stage)
        self.assertNotIn("|", stage)
        self.assertIn("overflow-wrap:anywhere", html)
        self.assertIn("max-width:100%;height:auto", html)
        self.assertIn(".table-scroll{overflow-x:auto", html)
        self.assertIn(".table-scroll:focus-visible", html)
        self.assertIn("@media print", html)
        self.assertIn("overflow:visible", html.split("@media print")[1])
        for label in ("Stage metrics", "BUSCO cds"):
            self.assertIn(f'role="region" aria-label="{label}" tabindex="0"><table>', html)
        self.assertIn('<th scope="col">Details</th>', html)
        self.assertIn('<th scope="row">01.stage</th>', html)
        self.assertIn('<th scope="row">complete</th>', html)

    def test_offline_report_distinguishes_disabled_and_missing_validation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            cases = ((False, "Validation was not run."), (True, "No validation summary is available."))
            for enabled, message in cases:
                with self.subTest(enabled=enabled):
                    html = _render_html(root, {"validation": {"enabled": enabled}}, root)
                    self.assertIn(message, html)
                    self.assertNotIn("<table", html)
                    self.assertNotIn("PASSED", html)

    def test_malformed_validation_summary_reports_its_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            path = root / "ddbj-validation-summary.json"
            payload = {"validation": {"enabled": True, "outputs": {"validation_summary": str(path)}}}
            valid = (
                b'{"schema_version":1,"status":"passed","attempted":true,"checks":{'
                b'"parser":{"component":"parser","label":"Parser","status":"passed"},'
                b'"transchecker":{"component":"transchecker","label":"transChecker","status":"passed"}}}'
            )
            for invalid in (
                valid.replace(b'"passed"', b'[]', 1),
                valid.replace(b'"Parser","status":"passed"', b'"Parser","status":{}'),
                valid.replace(b'"schema_version":1', b'"schema_version":true'),
                valid.replace(b'"schema_version":1', b'"schema_version":1.0'),
                valid.replace(b'"attempted"', b'"extra":1e9999,"attempted"'),
                b"\xff",
            ):
                with self.subTest(invalid=invalid):
                    path.write_bytes(invalid)
                    with self.assertRaises(MSSPackError) as raised:
                        _render_html(root / "report", payload, root)
                    self.assertIn(str(path), str(raised.exception))

    def test_local_urls_resolve_to_original_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            report = root / "report"
            logs = root / "logs"
            plots = root / "plots #1"
            for directory in (report, logs, plots):
                directory.mkdir()
            name = "sample:雪 +%23#?&'\""
            annotation = root / f"{name}.txt"
            validation = root / f"{name}.log"
            svg = plots / f"{name}.svg"
            functions = plots / f"{name}.pdf"
            evidence = plots / f"{name}.tsv"
            genes = report / f"{name}.pdf"
            swissprot = plots / "Swiss-Prot #1.tsv"
            comparison = report / f"{name}.svg"
            taxonomy = root / f"{name}.json"
            metrics = logs / f"{name}.metrics.json"
            log = logs / f"{name}.log"
            files = (annotation, validation, svg, functions, evidence, genes, swissprot,
                     comparison, taxonomy, metrics, log)
            for path in files:
                path.write_text("{}", encoding="utf-8")
            chart = plots / "chart #?雪.svg"
            chart.write_text("<svg><title>Functional classes</title></svg>", encoding="utf-8")

            payload = {
                "outputs": {"annotation": {"path": annotation.name}},
                "validation": {"outputs": {"a & b": str(validation)}},
                "plots": {"pipeline": {
                    "gene_flow_svg": str(svg.relative_to(root)),
                    "organelle_gene_flows": [{"title": "Plastid", "assessment": {
                        "functional_svg": str(chart), "functional_pdf": str(functions),
                        "gene_content_svg": str(plots / "missing.svg"),
                        "gene_content_pdf": genes.name,
                        "gene_content_tsv": str(evidence.relative_to(root)),
                        "swissprot_tsv": os.path.relpath(swissprot, report),
                        "complete_percent": None, "detected_percent": None, "markers": [],
                    }}],
                }},
                "busco": {
                    "enabled": True,
                    "taxonomy_crosscheck": taxonomy.name,
                    "comparisons": {"cds": {"comparison_svg": str(comparison)}},
                },
            }
            html = _render_html(report, payload, logs)
            self.assertIn("a &amp; b</a>", html)
            self.assertIn("<title>Functional classes</title>", html)
            self.assertIn("Reference gene-set recovery figure unavailable", html)
            index_url = (report / "index.html").as_uri()
            targets = []
            for attr, url in _ReportLinks(html).urls:
                with self.subTest(url=url):
                    self.assertFalse(url.startswith("/"))
                    self.assertTrue(url.isascii())
                    self.assertNotRegex(url, r"""[:+ ?#'"&]""")
                    resolved = urlsplit(urljoin(index_url, url))
                    self.assertEqual(resolved.scheme, "file")
                    self.assertFalse(resolved.query or resolved.fragment)
                    target = Path(unquote(resolved.path))
                    self.assertTrue(target.is_file(), target)
                    targets.append((attr, target))
            self.assertCountEqual(
                targets,
                [("href", path) for path in files] + [("src", svg), ("src", comparison)],
            )

    def test_missing_artifacts_preserve_available_files_and_comparison_data(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            logs = root / "logs"
            logs.mkdir()
            (logs / "stage.metrics.json").write_text("{}", encoding="utf-8")
            (logs / "stage.log").mkdir()
            (logs / "directory.metrics.json").mkdir()
            for name in ("run.fasta", "flow.pdf", "comparison.tsv"):
                (root / name).touch()
            payload = {
                "outputs": {
                    "annotation": {"path": "missing.txt"},
                    "fasta": {"path": "run.fasta"},
                },
                "validation": {"outputs": {"parser_log": "logs"}},
                "plots": {"pipeline": {
                    "gene_flow_svg": "missing.svg",
                    "gene_flow_pdf": "flow.pdf",
                    "gene_flow_tsv": "logs",
                    "event_counts_svg": "missing.svg",
                }},
                "busco": {
                    "enabled": True,
                    "taxonomy_crosscheck": "missing.json",
                    "comparisons": {
                        "cds": {
                            "comparison_tsv": "comparison.tsv",
                            "comparison_svg": "logs",
                            "comparison_pdf": None,
                            "metrics": {"input": {"complete": 123}},
                        },
                        "genome": {"counts": {"processed": {"complete": 456}}},
                    },
                },
            }
            html = _render_html(root / "report", payload, logs)
            self.assertCountEqual(
                _ReportLinks(html).urls,
                [
                    ("href", "../run.fasta"),
                    ("href", "../flow.pdf"),
                    ("href", "../comparison.tsv"),
                    ("href", "../logs/stage.metrics.json"),
                ],
            )
            self.assertNotIn("<img", html)
            self.assertNotIn("Pipeline event counts", html)
            self.assertNotIn("BUSCO taxonomy cross-check", html)
            self.assertIn("BUSCO cds", html)
            self.assertIn("<td>123</td>", html)
            self.assertIn("BUSCO genome", html)
            self.assertIn("&quot;complete&quot;: 456", html)

    def test_configured_organelle_requires_an_existing_report_to_link(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = _write_minimal_config(base)
            with config_path.open("a", encoding="utf-8") as config:
                config.write('\n[[organelles]]\nname = "pt"\norganelle = "plastid"\nfasta = "pt.fa"\n')
            root = base / "build" / "Demo"
            (root / "logs").mkdir(parents=True)
            (root / "build-manifest.json").write_text("{}", encoding="utf-8")
            with patch("msspack.report.run_pipeline_plots"):
                report = run_html_report(config_path)
            self.assertNotIn("organelles/final/index.html", report.index_html.read_text(encoding="utf-8"))

    def test_gene_flow_stacks_nuclear_then_each_organelle_before_other_plots(self):
        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            (root / "plots").mkdir()
            for name in ("nuclear", "events", "mt", "mt-map", "pt"):
                (root / "plots" / f"{name}.svg").touch()
            html = _render_pipeline_plots(root / "report", {"plots": {"pipeline": {
                "gene_flow_svg": "plots/nuclear.svg", "event_counts_svg": "plots/events.svg",
                "organelle_gene_flows": [
                    {"title": "Mitochondrion (mt)", "svg": "plots/mt.svg", "gene_maps": [
                        {"title": "Mitochondrion gene map", "svg": "plots/mt-map.svg"},
                    ]},
                    {"title": "Plastid (pt)", "svg": "plots/pt.svg"},
                ],
            }}})
        self.assertEqual(html.count("<h3>Pipeline gene flow</h3>"), 1)
        self.assertLess(html.index("Nuclear genome"), html.index("Mitochondrion (mt)"))
        self.assertLess(html.index("Mitochondrion (mt)"), html.index("Plastid (pt)"))
        self.assertLess(html.index("Plastid (pt)"), html.index("Pipeline event counts"))
        self.assertIn("Each panel uses its own scale", html)
        self.assertIn("Circular organelle gene maps", html)
        self.assertIn('src="../plots/mt-map.svg"', html)

    def test_validation_section_uses_newest_available_summary(self) -> None:
        from msspack.report import _render_validation_section

        with tempfile.TemporaryDirectory() as tmp_dir:
            root = Path(tmp_dir)
            report_root = root / "report"
            report_root.mkdir()
            old_summary = root / "old-summary.json"
            new_summary = root / "new-summary.json"

            def write_summary(path: Path, status: str, warnings: int) -> None:
                path.write_text(
                    json.dumps(
                        {
                            "schema_version": 1,
                            "status": status,
                            "attempted": True,
                            "checks": {
                                "parser": {
                                    "component": "parser",
                                    "label": "Parser",
                                    "status": status,
                                    "version": "6.80",
                                    "log_path": None,
                                    "outputs": {},
                                    "warning_count": warnings,
                                    "error_count": 0,
                                    "record_counts": {},
                                    "message": None,
                                },
                                "transchecker": {
                                    "component": "transchecker",
                                    "label": "transChecker",
                                    "status": status,
                                    "version": "2.26",
                                    "log_path": None,
                                    "outputs": {},
                                    "warning_count": 0,
                                    "error_count": 0,
                                    "record_counts": {},
                                    "message": None,
                                },
                            },
                        }
                    )
                    + "\n",
                    encoding="utf-8",
                )

            write_summary(old_summary, "failed", 1)
            write_summary(new_summary, "passed", 0)
            os.utime(old_summary, ns=(1_000_000_000, 1_000_000_000))
            os.utime(new_summary, ns=(2_000_000_000, 2_000_000_000))

            html = _render_validation_section(
                report_root,
                {
                    "validation": {
                        "enabled": True,
                        "outputs": {"validation_summary": str(old_summary)},
                    },
                    "plots": {
                        "pipeline": {
                            "ddbj_validation": {"summary_json": str(new_summary)}
                        }
                    },
                },
            )

        self.assertIn("PASSED", html)
        self.assertIn("0 errors / 0 warnings", html)
        self.assertNotIn("FAILED", html)
        self.assertNotIn("Validation was not run.", html)
        self.assertIn('role="region" aria-label="Validation" tabindex="0"><table>', html)
        self.assertIn('<th scope="col">Result</th>', html)
        self.assertIn('<th scope="row">Parser</th>', html)

    def test_summary_cards_escape_project_html(self) -> None:
        from msspack.report import _render_summary_cards

        html = _render_summary_cards(
            Path("/tmp/report"),
            {
                "project": "<img src=x onerror=alert(1)>",
                "outputs": {},
                "stage_summary": {},
                "runtime": {},
            },
        )

        self.assertNotIn("<img src=x", html)
        self.assertIn("&lt;img src=x", html)

    def test_run_html_report_writes_index_and_updates_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp_dir:
            base = Path(tmp_dir)
            config_path = _write_minimal_config(base)
            output_root = base / "build" / "Demo"
            logs_dir = output_root / "logs"
            plots_dir = output_root / "plots"
            busco_dir = output_root / "busco" / "cds"
            final_dir = output_root / "final"
            logs_dir.mkdir(parents=True)
            plots_dir.mkdir(parents=True)
            busco_dir.mkdir(parents=True)
            final_dir.mkdir(parents=True)

            metrics_path = logs_dir / "00.copy-input-fasta.metrics.json"
            metrics_path.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "step": "copy-input-fasta",
                        "status": "completed",
                        "count_unit": "sequences",
                        "input_total": 1,
                        "changed_total": 0,
                        "output_total": 1,
                        "details": {"source_file": str(base / "input.fa")},
                    },
                    indent=2,
                    sort_keys=True,
                )
                + "\n",
                encoding="utf-8",
            )
            (logs_dir / "00.copy-input-fasta.log").write_text("$ demo\n", encoding="utf-8")

            for relative in (
                "pipeline-flow-summary.json",
                "pipeline-flow-summary.tsv",
                "pipeline-gene-flow.tsv",
                "pipeline-gene-flow.sankey.svg",
                "pipeline-gene-flow.sankey.pdf",
                "pipeline-event-counts.tsv",
                "pipeline-event-counts.svg",
                "pipeline-event-counts.pdf",
                "functional-annotation-name-consistency.tsv",
                "functional-annotation-name-consistency.svg",
                "functional-annotation-name-consistency.pdf",
                "functional-annotation-source-consistency.tsv",
                "functional-annotation-source-consistency.svg",
                "functional-annotation-source-consistency.pdf",
            ):
                (plots_dir / relative).write_text("demo\n", encoding="utf-8")

            for relative in (
                "comparison.tsv",
                "comparison.svg",
                "comparison.pdf",
                "input.summary.json",
                "processed.summary.json",
                "comparison.json",
            ):
                (busco_dir / relative).write_text("demo\n", encoding="utf-8")

            ann_path = final_dir / "Demo.ann.txt"
            fasta_path = final_dir / "Demo.fasta"
            evidence_path = final_dir / "functional-annotation.tsv"
            name_standardization_path = (
                final_dir / "functional-annotation-name-standardization.tsv"
            )
            taxonomy_path = final_dir / "functional-annotation-taxonomy.json"
            taxonomy_crosscheck_path = busco_dir / "taxonomy-crosscheck.json"
            validation_summary_path = final_dir / "ddbj-validation-summary.json"
            validated_aa_path = final_dir / "validation" / "transChecker.aa.fasta"
            ann_path.write_text("COMMON\n", encoding="utf-8")
            fasta_path.write_text(">chr1\nACGT\n//\n", encoding="utf-8")
            evidence_path.write_text("ID\tassigned_product\n", encoding="utf-8")
            name_standardization_path.write_text(
                "kind\tcode\tcount\n",
                encoding="utf-8",
            )
            taxonomy_path.write_text('{"status": "resolved"}\n', encoding="utf-8")
            taxonomy_crosscheck_path.write_text(
                '{"busco_crosschecks": []}\n',
                encoding="utf-8",
            )
            validated_aa_path.parent.mkdir(parents=True)
            validated_aa_path.write_text(">cds1\nM\n", encoding="utf-8")
            validation_summary_path.write_text(
                json.dumps(
                    {
                        "schema_version": 1,
                        "status": "passed",
                        "attempted": True,
                        "checks": {
                            "parser": {
                                "component": "parser",
                                "label": "Parser",
                                "status": "passed",
                                "version": "6.80",
                                "log_path": str(logs_dir / "parser.log"),
                                "outputs": {},
                                "warning_count": 0,
                                "error_count": 0,
                                "record_counts": {},
                                "message": None,
                            },
                            "transchecker": {
                                "component": "transchecker",
                                "label": "transChecker",
                                "status": "passed",
                                "version": "2.26",
                                "log_path": str(logs_dir / "transchecker.log"),
                                "outputs": {"aa_fasta": str(validated_aa_path)},
                                "warning_count": 0,
                                "error_count": 0,
                                "record_counts": {"aa_fasta": 2, "nuc_fasta": 2},
                                "message": None,
                            },
                        },
                    },
                    indent=2,
                    sort_keys=True,
                )
                + "\n",
                encoding="utf-8",
            )

            manifest_path = output_root / "build-manifest.json"
            manifest_path.write_text(
                json.dumps(
                    {
                        "project": "Demo",
                        "status": "completed",
                        "started_at": "2026-04-14T00:00:00+00:00",
                        "finished_at": "2026-04-14T00:01:00+00:00",
                        "duration_seconds": 60.0,
                        "runtime": {"python_version": "3.12.0"},
                        "outputs": {
                            "annotation": {"path": str(ann_path)},
                            "fasta": {"path": str(fasta_path)},
                            "functional_annotation_evidence": {"path": str(evidence_path)},
                            "functional_annotation_name_standardization": {
                                "path": str(name_standardization_path)
                            },
                            "functional_annotation_taxonomy": {
                                "path": str(taxonomy_path)
                            },
                        },
                        "stage_summary": {"count": 18, "ran": 18, "reused": 0},
                        "validation": {
                            "enabled": True,
                            "outputs": {
                                "validation_summary": str(validation_summary_path),
                                "parser_log": str(logs_dir / "missing-parser.log"),
                                "transchecker_log": str(
                                    logs_dir / "missing-transchecker.log"
                                ),
                                "aa_fasta": str(final_dir / "missing-aa.fasta"),
                                "nuc_fasta": str(final_dir / "missing-nuc.fasta"),
                            },
                        },
                        "plots": {
                            "pipeline": {
                                "summary_json": str(plots_dir / "pipeline-flow-summary.json"),
                                "summary_tsv": str(plots_dir / "pipeline-flow-summary.tsv"),
                                "gene_flow_tsv": str(plots_dir / "pipeline-gene-flow.tsv"),
                                "gene_flow_svg": str(plots_dir / "pipeline-gene-flow.sankey.svg"),
                                "gene_flow_pdf": str(plots_dir / "pipeline-gene-flow.sankey.pdf"),
                                "event_counts_tsv": str(plots_dir / "pipeline-event-counts.tsv"),
                                "event_counts_svg": str(plots_dir / "pipeline-event-counts.svg"),
                                "event_counts_pdf": str(plots_dir / "pipeline-event-counts.pdf"),
                                "annotation_consistency": {
                                    "name_consistency_tsv": str(
                                        plots_dir / "functional-annotation-name-consistency.tsv"
                                    ),
                                    "name_consistency_svg": str(
                                        plots_dir / "functional-annotation-name-consistency.svg"
                                    ),
                                    "name_consistency_pdf": str(
                                        plots_dir / "functional-annotation-name-consistency.pdf"
                                    ),
                                    "source_consistency_tsv": str(
                                        plots_dir / "functional-annotation-source-consistency.tsv"
                                    ),
                                    "source_consistency_svg": str(
                                        plots_dir / "functional-annotation-source-consistency.svg"
                                    ),
                                    "source_consistency_pdf": str(
                                        plots_dir / "functional-annotation-source-consistency.pdf"
                                    ),
                                },
                            }
                        },
                        "busco": {
                            "enabled": True,
                            "taxonomy_crosscheck": str(taxonomy_crosscheck_path),
                            "comparisons": {
                                "cds": {
                                    "comparison_tsv": str(busco_dir / "comparison.tsv"),
                                    "comparison_svg": str(busco_dir / "comparison.svg"),
                                    "comparison_pdf": str(busco_dir / "comparison.pdf"),
                                    "lineage_dataset": "embryophyta_odb12",
                                    "mode": "transcriptome",
                                    "metrics": {
                                        "input": {"complete": 95.0},
                                        "processed": {"complete": 96.0},
                                        "delta": {"complete": 1.0},
                                    },
                                    "counts": {"input": {"complete": 950}, "processed": {"complete": 960}},
                                }
                            },
                        },
                    },
                    indent=2,
                    sort_keys=True,
                )
                + "\n",
                encoding="utf-8",
            )

            with patch("msspack.report.run_pipeline_plots", return_value=None) as mocked:
                artifacts = run_html_report(config_path)

            mocked.assert_called_once_with(config_path, force=False)
            self.assertTrue(artifacts.index_html.exists())
            html = artifacts.index_html.read_text(encoding="utf-8")
            self.assertIn("Demo packaging report", html)
            self.assertIn("Pipeline gene flow", html)
            self.assertIn("BUSCO cds", html)
            self.assertIn("00.copy-input-fasta", html)
            self.assertIn("functional annotation evidence", html)
            self.assertIn("functional annotation taxonomy", html)
            self.assertIn("product-name standardization", html)
            self.assertIn("BUSCO taxonomy cross-check", html)
            self.assertIn("Functional annotation name consistency", html)
            self.assertIn("Name review rate by evidence source", html)
            self.assertIn("Parser", html)
            self.assertIn("6.80", html)
            self.assertIn("AA 2 / nucleotide 2 records", html)
            self.assertIn("validation_summary</a>", html)
            self.assertIn("validation/transChecker.aa.fasta", html)
            self.assertNotIn("missing-parser.log", html)
            self.assertNotIn("missing-transchecker.log", html)
            self.assertNotIn("missing-aa.fasta", html)
            self.assertNotIn("missing-nuc.fasta", html)
            updated_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            self.assertEqual(updated_manifest["report"]["index_html"], str(artifacts.index_html))


if __name__ == "__main__":
    unittest.main()
