from __future__ import annotations

import json
import re
from collections.abc import Mapping
from dataclasses import dataclass
from html import escape
from pathlib import Path
from typing import Any

from .busco_state import busco_results_available
from .config import MSSPackConfig
from .manifest_io import read_build_manifest, read_json_object, write_build_manifest
from .organelle_assessment import render_assessment_html
from .output_state import locked_config, locked_output
from .pipeline_plot_data import ArtifactPaths
from .pipeline_plots import run_pipeline_plots
from .report_html import (
    REPORT_LAYOUT_CSS,
    _attachment_path,
    _file_links,
    _relative_href,
    _render_table,
)
from .utils import MSSPackError, ensure_dir, write_text
from .validation import load_validation_summary

_BUSCO_COMPARISONS = ("cds", "genome")


@dataclass(frozen=True)
class ReportArtifacts:
    root: Path
    index_html: Path


def _format_int(value: object) -> str:
    if isinstance(value, bool):
        return str(value)
    if isinstance(value, int):
        return f"{value:,}"
    if isinstance(value, float) and value.is_integer():
        return f"{int(value):,}"
    if value in (None, "", "n/a"):
        return "n/a"
    return escape(str(value))


def _format_seconds(value: object) -> str:
    if isinstance(value, int | float):
        return f"{value:.2f}s"
    return "n/a"


def _render_link_list(
    report_root: Path, paths: ArtifactPaths, entries: Mapping[str, object],
) -> str:
    items = _file_links(report_root, {key: paths.target(value) for key, value in entries.items()})
    if not items:
        return "<p class='muted'>No files recorded.</p>"
    return "<ul>" + "".join(f"<li>{item}</li>" for item in items) + "</ul>"


def _render_plot_files(
    report_root: Path, paths: ArtifactPaths, title: str, entries: Mapping[str, object],
) -> str:
    links = []
    image = ""
    for label, path in entries.items():
        href = _relative_href(report_root, paths.target(path))
        if href is None:
            continue
        links.append(f'<a href="{escape(href)}">{escape(label)}</a>')
        if label == "SVG":
            image = f'<div class="figure"><img src="{escape(href)}" alt="{escape(title)}"></div>'
    if not links:
        return ""
    return f"<p class='links'>{' | '.join(links)}</p>{image}"


def _render_plot_block(
    report_root: Path, paths: ArtifactPaths, title: str,
    svg_path: str | None, pdf_path: str | None, tsv_path: str | None,
) -> str:
    files = _render_plot_files(
        report_root, paths, title, {"SVG": svg_path, "PDF": pdf_path, "TSV": tsv_path}
    )
    if not files:
        return ""
    return f'<section class="card"><h3>{escape(title)}</h3>{files}</section>'


def _stage_sort_key(path: Path) -> tuple[int, str]:
    match = re.match(r"(?P<num>\d+)", path.name)
    if match is None:
        return (9999, path.name)
    return (int(match.group("num")), path.name)


@dataclass(frozen=True)
class _StageMetrics:
    name: str
    execution: str | None
    files: dict[Path, dict[str, Any] | None]


def _stage_duration(stage: dict[str, Any]) -> int | float | None:
    seconds = stage.get("duration_seconds")
    if isinstance(seconds, bool) or not isinstance(seconds, int | float) or seconds < 0:
        return None
    return seconds


def _stage_execution(stage: dict[str, Any]) -> str:
    ran = stage.get("ran")
    action = "Ran" if ran is True else "Reused" if ran is False else "Execution unknown"
    seconds = _stage_duration(stage)
    if seconds is None:
        return action
    elapsed = "<0.01s" if 0 < seconds < 0.01 else _format_seconds(seconds)
    return f"{action} · {elapsed}"


def _read_stage_metric(path: Path) -> dict[str, Any] | None:
    if path.is_symlink() or not path.is_file():
        return None
    return read_json_object(path, description="stage metrics")


def _recorded_stages(
    logs_dir: Path, payload: dict[str, Any],
) -> list[tuple[int, dict[str, Any]]] | None:
    """Keep manifest indices for diagnostics. None selects the legacy log scan."""
    stages = payload.get("stages")
    # An empty stage list is an explicit record, even after a failed pack.
    if stages == [] or logs_dir.is_symlink():
        return []
    if not isinstance(stages, list):
        return None
    records = [(i, s) for i, s in enumerate(stages) if isinstance(s, dict)]
    return records if any("outputs" in stage for _, stage in records) else None


def _load_stage_metrics(
    logs_dir: Path, payload: dict[str, Any], paths: ArtifactPaths,
) -> list[_StageMetrics]:
    records = _recorded_stages(logs_dir, payload)
    groups: list[_StageMetrics] = []
    if records is None:
        for path in sorted(logs_dir.glob("*.metrics.json"), key=_stage_sort_key):
            metrics = _read_stage_metric(path)
            if metrics is not None:
                name = path.name.removesuffix(".metrics.json")
                groups.append(_StageMetrics(name, None, {path: metrics}))
        return groups

    seen: set[Path] = set()
    for _, stage in records:
        files: dict[Path, dict[str, Any] | None] = {}
        outputs = stage.get("outputs")
        for output in outputs if isinstance(outputs, list) else ():
            if not isinstance(output, str) or not output.endswith(".metrics.json"):
                continue
            recorded = Path(output)
            if recorded.parent.name != "logs" or ".." in recorded.parts:
                continue
            # Legacy stage lists select local log basenames even without outputs.root.
            if paths.recorded and recorded.is_absolute() and paths.path(recorded).parent != logs_dir:
                continue
            path = logs_dir / recorded.name
            if path not in seen:
                seen.add(path)
                files[path] = _read_stage_metric(path)
        groups.append(_StageMetrics(str(stage.get("name", "n/a")), _stage_execution(stage), files))
    return groups


def _render_metric_cells(
    report_root: Path, path: Path, metrics: dict[str, Any], paths: ArtifactPaths,
) -> str:
    log = path.with_name(path.name.removesuffix(".metrics.json") + ".log")
    links = _file_links(report_root, {"metrics": path, "log": None if log.is_symlink() else log})
    details = metrics.get("details")
    pairs = []
    if isinstance(details, dict):
        details = paths.stage_details(details)
        pairs = [
            escape(f"{key}={details[key]}") for key in sorted(details)[:4]
            if not isinstance(details[key], list | dict)
        ]
    preview = pairs[0] if pairs else ""
    if len(pairs) > 1:
        preview = f"<details><summary>{pairs[0]}</summary>{'<br>'.join(pairs[1:])}</details>"
    return (
        f"<td>{escape(str(metrics.get('step', '')))}</td>"
        f'<td class="metric-unit">{escape(str(metrics.get("count_unit", "")))}</td>'
        f"<td>{_format_int(metrics.get('input_total'))}</td>"
        f"<td>{_format_int(metrics.get('changed_total'))}</td>"
        f"<td>{_format_int(metrics.get('output_total'))}</td>"
        f"<td>{escape(str(metrics.get('status', '')))}</td>"
        f"<td>{preview}</td>"
        f'<td class="metric-files">{" ".join(links)}</td>'
    )


def _render_stage_table(report_root: Path, logs_dir: Path, payload: dict[str, Any]) -> str:
    logs_dir = logs_dir.absolute()
    paths = ArtifactPaths(logs_dir.parent, payload)
    groups = _load_stage_metrics(logs_dir, payload, paths)
    if not groups:
        return "<section class='card'><h2>Stage metrics</h2><p class='muted'>No stage metrics were found.</p></section>"
    columns = (
        "Stage", "Step", "Unit", "Input", "Changed", "Output", "Metric status", "Details", "Files",
    )
    empty_cell = f'<td colspan="{len(columns) - 1}" class="muted">'
    bodies = []
    for group in groups:
        label = escape(group.name)
        if group.execution is not None:
            label += f'<br><span class="muted">{escape(group.execution)}</span>'
        rows = []
        for path, metrics in group.files.items():
            if metrics is None:
                rows.append(f"{empty_cell}{escape(path.name)} is unavailable</td>")
            else:
                rows.append(_render_metric_cells(report_root, path, metrics, paths))
        if not rows:
            rows.append(f"{empty_cell}No metrics recorded</td>")
        scope = 'scope="row"' if len(rows) == 1 else f'scope="rowgroup" rowspan="{len(rows)}"'
        rows[0] = f"<th {scope}>{label}</th>" + rows[0]
        bodies.append("".join(f"<tr>{row}</tr>" for row in rows))
    if groups[0].execution is None:
        note = "Stage membership is unverified. Files in logs/ may be left over from earlier packs."
    else:
        note = (
            "Time is shown once per stage. For reused stages, time covers the cache check "
            "and metrics come from the original computation."
        )
    table = _render_table("Stage metrics", columns, *bodies)
    return (
        "<section class='card stage-metrics'><h2>Stage metrics</h2>"
        f"<p class='muted'>{note}</p>{table}</section>"
    )


def _render_busco_section(report_root: Path, payload: dict[str, Any]) -> str:
    if not busco_results_available(report_root.parent, payload):
        return ""
    busco = payload.get("busco")
    if not isinstance(busco, dict) or not busco.get("enabled"):
        return ""
    comparisons = busco.get("comparisons")
    if not isinstance(comparisons, dict):
        return ""
    paths = ArtifactPaths(report_root.parent, payload)
    blocks: list[str] = []
    taxonomy_crosscheck = _relative_href(report_root, paths.target(busco.get("taxonomy_crosscheck")))
    if taxonomy_crosscheck:
        blocks.append(
            "<section class='card'>"
            "<h3>BUSCO taxonomy cross-check</h3>"
            f"<p class='links'><a href='{escape(taxonomy_crosscheck)}'>JSON</a></p>"
            "</section>"
        )
    for name in _BUSCO_COMPARISONS:
        comparison = comparisons.get(name)
        if not isinstance(comparison, dict):
            continue
        metrics = comparison.get("metrics")
        counts = comparison.get("counts")
        table_html = ""
        if isinstance(metrics, dict):
            input_metrics = metrics.get("input", {})
            processed_metrics = metrics.get("processed", {})
            delta_metrics = metrics.get("delta", {})
            rows = []
            for metric_name in ("complete", "single_copy", "duplicated", "fragmented", "missing"):
                rows.append(
                    "<tr>"
                    f'<th scope="row">{escape(metric_name)}</th>'
                    f"<td>{_format_int(input_metrics.get(metric_name))}</td>"
                    f"<td>{_format_int(processed_metrics.get(metric_name))}</td>"
                    f"<td>{_format_int(delta_metrics.get(metric_name))}</td>"
                    "</tr>"
                )
            table_html = _render_table(
                f"BUSCO {name}", ("Metric", "Input", "Processed", "Delta"), "".join(rows)
            )
        count_html = ""
        if isinstance(counts, dict):
            count_html = (
                "<p class='muted'>"
                f"Counts: input={escape(json.dumps(counts.get('input', {}), sort_keys=True))}, "
                f"processed={escape(json.dumps(counts.get('processed', {}), sort_keys=True))}"
                "</p>"
            )
        files = _render_plot_files(
            report_root,
            paths,
            f"BUSCO {name}",
            {
                "TSV": comparison.get("comparison_tsv"),
                "SVG": comparison.get("comparison_svg"),
                "PDF": comparison.get("comparison_pdf"),
            },
        )
        blocks.append(
            "<section class='card'>"
            f"<h3>BUSCO {escape(name)}</h3>"
            f"<p>Lineage: <strong>{escape(str(comparison.get('lineage_dataset', 'n/a')))}</strong> | Mode: {escape(str(comparison.get('mode', 'n/a')))}</p>"
            f"{files}"
            f"{table_html}"
            f"{count_html}"
            "</section>"
        )
    if not blocks:
        return ""
    return "<section><h2>BUSCO</h2>" + "".join(blocks) + "</section>"


def _render_validation_section(report_root: Path, payload: dict[str, Any]) -> str:
    validation = payload.get("validation")
    if not isinstance(validation, dict):
        return ""
    options = validation.get("options")
    outputs = validation.get("outputs")
    parts = ["<section class='card'><h2>Validation</h2>"]
    parts.append(f"<p>Status: <strong>{'enabled' if validation.get('enabled') else 'disabled'}</strong></p>")
    if isinstance(options, dict):
        parts.append(
            "<p class='muted'>"
            f"parser={escape(str(options.get('run_parser', 'n/a')))}, "
            f"transChecker={escape(str(options.get('run_transchecker', 'n/a')))}, "
            f"parallel={escape(str(options.get('parallel', 'n/a')))}, "
            f"heap={escape(str(options.get('heap', 'n/a')))}"
            "</p>"
        )
    summary_path_values: list[str] = []
    if isinstance(outputs, dict):
        manifest_summary = outputs.get("validation_summary")
        if isinstance(manifest_summary, str):
            summary_path_values.append(manifest_summary)
    plots = payload.get("plots")
    pipeline_plots = plots.get("pipeline") if isinstance(plots, dict) else None
    plotted_validation = (
        pipeline_plots.get("ddbj_validation")
        if isinstance(pipeline_plots, dict)
        else None
    )
    if isinstance(plotted_validation, dict):
        plotted_summary = plotted_validation.get("summary_json")
        if isinstance(plotted_summary, str):
            summary_path_values.append(plotted_summary)

    paths = ArtifactPaths(report_root.parent, payload)
    summary = None
    summary_candidates: list[Path] = []
    for value in dict.fromkeys(summary_path_values):
        path = (report_root.parent / paths.path(Path(value))).absolute()
        if path.is_file():
            summary_candidates.append(path)
    for path in sorted(
        summary_candidates,
        key=lambda candidate: candidate.stat().st_mtime_ns,
        reverse=True,
    ):
        summary = load_validation_summary(path)
        if summary is not None:
            break

    current_outputs: dict[str, object] = dict(outputs) if isinstance(outputs, dict) else {}
    not_run = summary.status == "not_run" if summary is not None else validation.get("enabled") is False
    if not_run:
        parts.append("<p>Validation was not run.</p>")
    elif summary is None:
        parts.append("<p>No validation summary is available.</p>")
    if summary is not None:
        current_outputs["validation_summary"] = str(summary.path)
        rows: list[str] = []
        for check in summary.checks:
            if check.log_path is not None:
                current_outputs[f"{check.component}_log"] = str(check.log_path)
            current_outputs.update(
                {key: str(path) for key, path in check.output_paths.items()}
            )
            records = check.record_counts or {}
            if check.component == "transchecker" and records:
                detail = (
                    f"annotation CDS {_format_int(records.get('annotation_cds'))} / "
                    f"AA {_format_int(records.get('aa_fasta'))} / "
                    f"nucleotide {_format_int(records.get('nuc_fasta'))} records"
                )
            else:
                detail = (
                    f"{check.error_count:,} errors / "
                    f"{check.warning_count:,} warnings"
                )
            rows.append(
                "<tr>"
                f'<th scope="row">{escape(check.label)}</th>'
                f"<td>{escape(check.version or 'n/a')}</td>"
                f"<td><strong>{escape(check.status.upper().replace('_', ' '))}</strong></td>"
                f"<td>{escape(detail)}</td>"
                "</tr>"
            )
        if rows:
            columns = ("Tool", "Version", "Result", "Details")
            parts.append(_render_table("Validation", columns, "".join(rows)))
    if current_outputs:
        parts.append(_render_link_list(report_root, paths, current_outputs))
    parts.append("</section>")
    return "".join(parts)


def _render_summary_cards(report_root: Path, payload: dict[str, Any]) -> str:
    outputs = payload.get("outputs", {})
    stage_summary = payload.get("stage_summary", {})
    runtime = payload.get("runtime", {})
    cards = [
        ("Project", payload.get("project", "n/a")),
        ("Status", payload.get("status", "n/a")),
        ("Started", payload.get("started_at", "n/a")),
        ("Finished", payload.get("finished_at", "n/a")),
        ("Duration", _format_seconds(payload.get("duration_seconds"))),
        ("Stages", f"{_format_int(stage_summary.get('count'))} total / {_format_int(stage_summary.get('ran'))} ran / {_format_int(stage_summary.get('reused'))} reused"),
        ("Python", runtime.get("python_version", "n/a")),
    ]
    output_links = ""
    if isinstance(outputs, dict):
        link_targets = {}
        annotation = outputs.get("annotation")
        fasta = outputs.get("fasta")
        functional_taxonomy = outputs.get("functional_annotation_taxonomy")
        functional_evidence = outputs.get("functional_annotation_evidence")
        name_standardization = outputs.get(
            "functional_annotation_name_standardization"
        )
        domain_comparison = outputs.get("functional_domain_search_comparison")
        consistency_audit = outputs.get("functional_annotation_consistency")
        consistency_families = outputs.get("functional_annotation_families")
        consistency_review = outputs.get("functional_annotation_conflicts") or outputs.get(
            "functional_annotation_review"
        )
        if isinstance(annotation, dict) and annotation.get("path"):
            link_targets["annotation"] = str(annotation["path"])
        if isinstance(fasta, dict) and fasta.get("path"):
            link_targets["fasta"] = str(fasta["path"])
        organelles = payload.get("organelles")
        for name in ("annotation", "fasta"):
            key = name + "_gz"
            compressed = outputs.get(key)
            if isinstance(compressed, dict) and compressed.get("path"):
                link_targets[f"{name} (gzip)"] = str(compressed["path"])
            if isinstance(organelles, dict) and organelles.get(key):
                link_targets[f"organelle {name} (gzip)"] = str(organelles[key])
        if isinstance(functional_taxonomy, dict) and functional_taxonomy.get("path"):
            link_targets["functional annotation taxonomy"] = str(
                functional_taxonomy["path"]
            )
        if isinstance(functional_evidence, dict) and functional_evidence.get("path"):
            link_targets["functional annotation evidence"] = str(functional_evidence["path"])
        if isinstance(name_standardization, dict) and name_standardization.get("path"):
            link_targets["product-name standardization"] = str(
                name_standardization["path"]
            )
        if isinstance(domain_comparison, dict) and domain_comparison.get("path"):
            link_targets["Pfam/CDD search comparison"] = str(domain_comparison["path"])
        if isinstance(consistency_audit, dict) and consistency_audit.get("path"):
            link_targets["annotation name consistency"] = str(consistency_audit["path"])
        if isinstance(consistency_families, dict) and consistency_families.get("path"):
            link_targets["annotation family summary"] = str(consistency_families["path"])
        if isinstance(consistency_review, dict) and consistency_review.get("path"):
            link_targets["annotation conflict diagnostics"] = str(consistency_review["path"])
        paths = ArtifactPaths(report_root.parent, payload)
        output_links = _render_link_list(report_root, paths, link_targets)
    body = "".join(
        f"<div class='summary-card'><h3>{escape(str(label))}</h3><p>{escape(str(value))}</p></div>"
        for label, value in cards
    )
    return "<section><h2>Pack summary</h2><div class='summary-grid'>" + body + "</div>" + output_links + "</section>"


def _render_manifest_assessment(
    report_root: Path, paths: ArtifactPaths, assessment: dict[str, Any],
) -> str:
    # Keep assessment paths relative to index.html when valid. Plot manifests can
    # also name attachments relative to the output directory, like other plots.
    data = assessment.copy()
    for key in (
        "functional_svg", "functional_pdf", "gene_content_svg", "gene_content_pdf",
        "gene_content_tsv", "swissprot_tsv",
    ):
        value = data.get(key)
        if not isinstance(value, str | Path) or not value:
            continue
        path = Path(value)
        if path.is_absolute():
            data[key] = paths.path(path)
            continue
        if ".." in path.parts:
            continue
        if _attachment_path(report_root, path) is None:
            data[key] = report_root.parent.absolute() / path
    return render_assessment_html(data, report_root)


def _render_pipeline_plots(report_root: Path, payload: dict[str, Any]) -> str:
    plots = payload.get("plots")
    if not isinstance(plots, dict):
        return ""
    pipeline = plots.get("pipeline")
    if not isinstance(pipeline, dict):
        return ""
    paths = ArtifactPaths(report_root.parent, payload)
    organelles = pipeline.get("organelle_gene_flows", [])
    gene_flow = _render_plot_block(
        report_root, paths,
        "Nuclear genome" if organelles else "Pipeline gene flow",
        pipeline.get("gene_flow_svg"),
        pipeline.get("gene_flow_pdf"),
        pipeline.get("gene_flow_tsv"),
    )
    if organelles:
        for flow in organelles:
            gene_flow += _render_plot_block(
                report_root, paths, str(flow["title"]),
                flow.get("svg"), flow.get("pdf"), flow.get("tsv"),
            )
            if isinstance(flow.get("assessment"), dict):
                gene_flow += _render_manifest_assessment(report_root, paths, flow["assessment"])
        gene_flow = ('<section class="pipeline-gene-flows"><h3>Pipeline gene flow</h3>'
                     '<p class="muted">Nuclear: genes. Organelles: supplied CDS/RNA features, '
                     'without double-counting gene rows. Each panel uses its own scale.</p>'
                     + gene_flow + '</section>')
    blocks = [
        gene_flow,
        _render_plot_block(
            report_root,
            paths,
            "Pipeline event counts",
            pipeline.get("event_counts_svg"),
            pipeline.get("event_counts_pdf"),
            pipeline.get("event_counts_tsv"),
        ),
    ]
    maps = "".join(
        _render_plot_block(report_root, paths, item["title"], item.get("svg"), item.get("pdf"), None)
        for flow in organelles for item in flow.get("gene_maps", [])
    )
    if maps:
        blocks.append('<section><h3>Circular organelle gene maps</h3>' + maps + '</section>')
    coordinate_duplicates = pipeline.get("coordinate_duplicates")
    if isinstance(coordinate_duplicates, dict):
        blocks.append(
            _render_plot_block(
                report_root,
                paths,
                "Coordinate duplicate gene models",
                coordinate_duplicates.get("svg"),
                coordinate_duplicates.get("pdf"),
                coordinate_duplicates.get("tsv"),
            )
        )
    annotation_consistency = pipeline.get("annotation_consistency")
    if isinstance(annotation_consistency, dict):
        blocks.extend(
            [
                _render_plot_block(
                    report_root,
                    paths,
                    "Functional annotation name consistency",
                    annotation_consistency.get("name_consistency_svg"),
                    annotation_consistency.get("name_consistency_pdf"),
                    annotation_consistency.get("name_consistency_tsv"),
                ),
                _render_plot_block(
                    report_root,
                    paths,
                    "Name review rate by evidence source",
                    annotation_consistency.get("source_consistency_svg"),
                    annotation_consistency.get("source_consistency_pdf"),
                    annotation_consistency.get("source_consistency_tsv"),
                ),
            ]
        )
    return "<section><h2>Plots</h2>" + "".join(block for block in blocks if block) + "</section>"


def _render_html(report_root: Path, payload: dict[str, Any], logs_dir: Path) -> str:
    return "\n".join(
        [
            "<!DOCTYPE html>",
            "<html lang='en'>",
            "<head>",
            "<meta charset='utf-8'>",
            "<meta name='viewport' content='width=device-width, initial-scale=1'>",
            f"<title>{escape(str(payload.get('project', 'msspack')))} report</title>",
            "<style>",
            "body{font-family:Helvetica,Arial,sans-serif;margin:0;background:#f8fafc;color:#0f172a;line-height:1.5}",
            "main{max-width:1320px;margin:0 auto;padding:32px 24px 64px}",
            "h1,h2,h3{margin:0 0 12px}",
            "h1{font-size:32px} h2{font-size:22px;margin-top:28px} h3{font-size:18px}",
            "p{margin:0 0 12px} .muted{color:#475569}",
            ".summary-grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(180px,100%),1fr));gap:16px;margin-bottom:18px}",
            ".summary-card,.card{background:white;border:1px solid #dbe3ee;border-radius:14px;padding:18px;box-shadow:0 1px 2px rgba(15,23,42,.05)}",
            ".card{margin-bottom:18px}",
            "table{width:100%;border-collapse:collapse;font-size:14px;background:white}",
            "th,td{padding:10px 12px;border-bottom:1px solid #e2e8f0;text-align:left;vertical-align:top}",
            "th{background:#f1f5f9;font-size:13px;color:#334155}",
            ".links{font-size:14px;color:#1d4ed8}",
            ".figure{margin-top:12px;border:1px solid #e2e8f0;border-radius:10px;overflow:hidden;background:#fff}",
            ".figure img{display:block}",
            "ul{margin:8px 0 0 18px;padding:0}",
            "code{background:#e2e8f0;padding:2px 6px;border-radius:6px}",
            "section{margin-bottom:20px}",
            REPORT_LAYOUT_CSS,
            "</style>",
            "</head>",
            "<body>",
            "<main>",
            f"<h1>{escape(str(payload.get('project', 'msspack')))} packaging report</h1>",
            "<p class='muted'>The summary describes the recorded pack. Check <code>run.status</code> "
            "in <code>build-manifest.json</code> for the full workflow outcome.</p>",
            _render_summary_cards(report_root, payload),
            _render_validation_section(report_root, payload),
            _render_pipeline_plots(report_root, payload),
            _render_busco_section(report_root, payload),
            _render_stage_table(report_root, logs_dir, payload),
            "</main>",
            "</body>",
            "</html>",
        ]
    ) + "\n"


def _invalid_busco_metric_group(payload: dict[str, Any]) -> str | None:
    busco = payload.get("busco")
    comparisons = busco.get("comparisons") if isinstance(busco, dict) else None
    if not isinstance(comparisons, dict):
        return None
    for name in _BUSCO_COMPARISONS:
        comparison = comparisons.get(name)
        metrics = comparison.get("metrics") if isinstance(comparison, dict) else None
        if not isinstance(metrics, dict):
            continue
        for group in ("input", "processed", "delta"):
            if not isinstance(metrics.get(group, {}), dict):
                return f"busco.comparisons.{name}.metrics.{group}"
    return None


def _read_report_manifest(path: Path, *, required: bool = False) -> dict[str, Any]:
    """Check only fields the report will dereference or format as seconds."""
    payload = read_build_manifest(path, required=required)

    def invalid(field: str, reason: str) -> MSSPackError:
        return MSSPackError(
            f"Invalid build manifest {path}: {field} {reason}. Restore a valid backup."
        )

    def check_duration(field: str, seconds: object) -> None:
        # JSON integers can exceed the range of fixed-point formatting.
        if isinstance(seconds, int):
            try:
                float(seconds)
            except OverflowError as exc:
                raise invalid(field, "is too large to display") from exc

    for field in ("stage_summary", "runtime"):
        if not isinstance(payload.get(field, {}), dict):
            raise invalid(field, "must be a JSON object")
    check_duration("duration_seconds", payload.get("duration_seconds"))
    for index, stage in _recorded_stages(path.parent / "logs", payload) or ():
        check_duration(f"stages[{index}].duration_seconds", _stage_duration(stage))

    # Avoid hashing BUSCO inputs again unless a malformed group could be displayed.
    group = _invalid_busco_metric_group(payload)
    if group is not None and busco_results_available(path.parent, payload):
        raise invalid(group, "must be a JSON object")
    return payload


def _update_report_manifest(manifest_path: Path, artifacts: ReportArtifacts) -> None:
    payload = read_build_manifest(manifest_path, required=True)
    payload["report"] = {
        "enabled": True,
        "root": str(artifacts.root),
        "index_html": str(artifacts.index_html),
    }
    write_build_manifest(manifest_path, payload)


@locked_output
def run_html_report(
    config_file: str | Path,
    *,
    force: bool = False,
) -> ReportArtifacts:
    writer = locked_config(config_file)
    config = writer.config
    output_root = config.output_dir
    logs_dir = output_root / "logs"
    if not logs_dir.exists():
        raise MSSPackError(
            f"Build logs are missing under {logs_dir}. Run 'msspack pack --config {config_file}' first."
        )
    _read_report_manifest(output_root / "build-manifest.json")
    run_pipeline_plots(config_file, force=force)
    writer.check()
    return _write_html_report(config)


def _write_html_report(config: MSSPackConfig) -> ReportArtifacts:
    """Render under the caller's output lock after current plots are prepared."""
    output_root = config.output_dir
    logs_dir = output_root / "logs"
    manifest_path = output_root / "build-manifest.json"
    payload = _read_report_manifest(manifest_path, required=True)
    artifacts = ReportArtifacts(
        root=ensure_dir(output_root / "report"),
        index_html=output_root / "report" / "index.html",
    )
    html = _render_html(artifacts.root, payload, logs_dir)
    if config.organelles and (output_root / "organelles" / "final" / "index.html").is_file():
        html = html.replace(
            "</main>",
            '<section><h2>Organelle MISC submission</h2>'
            '<p><a href="../organelles/final/index.html">Organelle sequences, annotations, '
            'and DDBJ validation</a>. Prepared separately from the nuclear submission.</p>'
            '</section></main>',
        )
    write_text(artifacts.index_html, html)
    _update_report_manifest(manifest_path, artifacts)
    return artifacts
