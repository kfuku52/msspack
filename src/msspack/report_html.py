"""Shared HTML fragments for the offline reports."""

from __future__ import annotations

import os
import stat
from collections.abc import Mapping
from html import escape
from pathlib import Path
from urllib.parse import quote

REPORT_LAYOUT_CSS = """
body{overflow-wrap:anywhere}
svg,img{max-width:100%;height:auto}
.table-scroll{overflow-x:auto}
.table-scroll:focus-visible{outline:3px solid #1d4ed8;outline-offset:2px}
@media screen{
  th[scope=col]{min-width:6rem;white-space:nowrap}
  .stage-metrics th[scope=col]{min-width:auto}
  .stage-metrics th:first-child,.stage-metrics th:nth-child(2){min-width:10rem}
  .stage-metrics thead th:nth-last-child(2){width:30%}
  .stage-metrics th,.stage-metrics td{padding:6px 8px}
  .metric-unit,.short-label{overflow-wrap:normal}
  .metric-files{white-space:nowrap}
  .metric-files a+a{margin-left:.5em}
  .stage-metrics summary{cursor:pointer}
}
@media screen and (max-width:600px){
  main{padding:16px}
  .card,.summary-card{padding:12px}
}
@media print{
  body{background:white;color:black}
  main{padding:0}
  .card,.summary-card{box-shadow:none;padding:4pt}
  .table-scroll{overflow:visible}
  table{width:100%}
  th,td{font-size:9pt;padding:3pt}
  tr,.figure,svg,img{break-inside:avoid}
  details::details-content{content-visibility:visible}
}
"""


def _attachment_path(base: Path, target: object) -> Path | None:
    if not isinstance(target, str | Path) or not target:
        return None
    path = base / target
    try:
        return path if stat.S_ISREG(path.stat().st_mode) else None
    except (FileNotFoundError, NotADirectoryError):
        return None


def _relative_href(report_root: Path, target: object, *, base: Path | None = None) -> str | None:
    # Manifest paths start at the output directory. Standalone files sit beside index.html.
    path = _attachment_path(report_root.parent if base is None else base, target)
    if path is None:
        return None
    # Keep published symlinks like final/ in the URL, even when the generation changes.
    return quote(os.path.relpath(path, report_root).replace(os.sep, "/"))


def _file_links(
    report_root: Path, entries: Mapping[str, object], *, base: Path | None = None,
) -> list[str]:
    return [
        f'<a href="{escape(href)}">{escape(label)}</a>'
        for label, path in entries.items()
        if (href := _relative_href(report_root, path, base=base)) is not None
    ]


def _render_downloads(report_root: Path, entries: Mapping[str, object]) -> str:
    links = _file_links(report_root, entries, base=report_root)
    return "<p>" + " | ".join(links) + "</p>" if links else ""


def _render_table(label: str, columns: tuple[str, ...], *row_groups: str) -> str:
    bodies = "".join(f"<tbody>{rows}</tbody>" for rows in row_groups)
    headings = "".join(f'<th scope="col">{escape(column)}</th>' for column in columns)
    return (
        f'<div class="table-scroll" role="region" aria-label="{escape(label)}" tabindex="0">'
        f"<table><thead><tr>{headings}</tr></thead>{bodies}</table></div>"
    )
