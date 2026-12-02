"""Draw circular maps from the coordinates recorded in the MSS feature audit."""

from __future__ import annotations

import math
from collections import defaultdict
from dataclasses import dataclass
from functools import partial
from pathlib import Path
from typing import Any, TypedDict

from Bio.SeqFeature import Location
from reportlab.graphics import renderPDF, renderSVG  # type: ignore[import-untyped]
from reportlab.graphics.shapes import (  # type: ignore[import-untyped]
    Circle,
    Drawing,
    Group,
    Line,
    PolyLine,
    Rect,
    String,
)
from reportlab.lib.colors import HexColor  # type: ignore[import-untyped]

from .chart_primitives import pdf_embedded_text_width, pdf_italic_font
from .execution import run_if_needed
from .utils import atomic_binary_writer, write_text

_INK = HexColor("#142238")
_MUTED = HexColor("#52637a")
_AXIS = HexColor("#94a3b8")
_LEADER = HexColor("#b7c2d0")
_REPEAT = "Inverted repeat"
_COLORS = {
    "CDS": "#197859",
    "tRNA": "#2166a2",
    "rRNA": "#8d4ba0",
    "ncRNA": "#a55418",
    "misc_RNA": "#a55418",
    "tmRNA": "#a55418",
    _REPEAT: "#d9a031",
}
_LABEL_SIZE = 8
_LABEL_STEP = 12
_PDF_WIDTH = 7.2 * 72
_PDF_MARGIN = 5  # Points on the printed page.


class OrganelleGeneMap(TypedDict):
    title: str
    svg: str
    pdf: str


@dataclass(frozen=True)
class Feature:
    kind: str
    label: str
    parts: tuple[tuple[int, int, int], ...]
    is_gene_symbol: bool


def _features(rows: list[dict[str, Any]], length: int) -> list[Feature]:
    result = []
    for row in rows:
        kind = row["type"]
        if kind not in _COLORS and kind != "repeat_region":
            continue
        if row.get("representation"):
            continue
        qualifiers = row["output_qualifiers"]
        label = ""
        is_gene_symbol = False
        if kind == "repeat_region":
            if "inverted" not in qualifiers.get("rpt_type", []):
                continue
            kind = _REPEAT
        else:
            tags = qualifiers.get("locus_tag", [])
            names = qualifiers.get("gene") or tags
            label = names[0] if names else ""
            is_gene_symbol = bool(label and label not in tags)
        location = Location.fromstring(row["location"], length=length, circular=True)
        parts = tuple((int(part.start), int(part.end), part.strand) for part in location.parts)
        result.append(Feature(kind, label, parts, is_gene_symbol))
    return result


def _point(cx: float, cy: float, radius: float, turn: float) -> tuple[float, float]:
    angle = math.tau * turn
    return cx + radius * math.sin(angle), cy + radius * math.cos(angle)


def _arc(cx: float, cy: float, radius: float, start: float, end: float, color: str) -> Any:
    # Small steps keep the arc smooth in print while retaining its exact endpoints.
    steps = max(1, math.ceil((end - start) * 120))
    points = [
        coord for index in range(steps + 1)
        for coord in _point(cx, cy, radius, start + (end - start) * index / steps)
    ]
    return PolyLine(points, strokeColor=HexColor(color), strokeWidth=9)


def _label_positions(anchors: list[float], low: float, high: float) -> list[float]:
    """Keep vertical order while fitting labels between the title and legend."""
    positions: list[float] = []
    for index, desired in enumerate(anchors):
        floor = positions[-1] + _LABEL_STEP if positions else low
        ceiling = high - (len(anchors) - 1 - index) * _LABEL_STEP
        positions.append(min(max(desired, floor), ceiling))
    return positions


def _drawing(
    *, title: str, organism: str, length: int, completeness: str, features: list[Feature],
) -> Any:
    labels: dict[int, list[tuple[float, int, Feature]]] = {-1: [], 1: []}
    for feature in features:
        if not feature.label:
            continue
        start, end, strand = max(feature.parts, key=lambda part: part[1] - part[0])
        turn = (start + end) / (2 * length)
        side = 1 if turn < 0.5 else -1
        labels[side].append((turn, strand, feature))

    max_labels = max(map(len, labels.values()))
    label_width = max(
        (pdf_embedded_text_width(f.label, size=_LABEL_SIZE) for f in features), default=0,
    )
    width = math.ceil(max(820, 540 + 2 * label_width))
    height = max(690, 138 + _LABEL_STEP * max_labels)
    cx, cy = width / 2, height / 2 + 7
    radius = 194
    drawing = Drawing(width, height)
    drawing.background = Rect(0, 0, width, height, fillColor=HexColor("#ffffff"), strokeColor=None)
    drawing.add(String(25, height - 32, title, fontName="Helvetica-Bold",
                       fontSize=17, fillColor=_INK))
    drawing.add(String(25, height - 50, "Outer track: forward strand   |   Inner track: reverse strand",
                       fontSize=10, fillColor=_MUTED))
    drawing.add(Circle(cx, cy, radius, fillColor=None, strokeColor=_AXIS, strokeWidth=0.85))

    # The axis starts at bp 1 at the top, and increases clockwise.
    for index in range(8):
        turn = index / 8
        inner = _point(cx, cy, radius - 23, turn)
        outer = _point(cx, cy, radius - 17, turn)
        drawing.add(Line(*inner, *outer, strokeColor=_AXIS, strokeWidth=0.8))
        if index % 2 == 0:
            tx, ty = _point(cx, cy, radius - 39, turn)
            coordinate = "1 bp" if index == 0 else f"{length * turn / 1000:g} kb"
            if index and length >= 10_000:
                coordinate = f"{length * turn / 1000:.1f} kb"
            drawing.add(String(tx, ty - 3, coordinate, textAnchor="middle",
                               fontSize=8, fillColor=_MUTED))
    for offset, value, font, size in (
        (14, organism, pdf_italic_font(), 15),
        (-7, f"{length:,} bp  |  Circular topology", "Helvetica-Bold", 11),
    ):
        drawing.add(String(cx, cy + offset, value, textAnchor="middle", fontName=font,
                           fontSize=size, fillColor=_INK))
    if completeness != "unknown":
        drawing.add(String(cx, cy - 25, f"Completeness: {completeness}", textAnchor="middle",
                           fontName="Helvetica", fontSize=9, fillColor=_INK))

    for side, entries in labels.items():
        entries.sort(key=lambda entry: math.cos(math.tau * entry[0]))
        anchors = [_point(cx, cy, radius + 20, turn)[1] for turn, _, _ in entries]
        positions = _label_positions(anchors, 55, height - 77)
        for (turn, strand, feature), y in zip(entries, positions, strict=True):
            anchor = _point(cx, cy, radius + strand * 10, turn)
            elbow = _point(cx, cy, radius + 22, turn)
            end_x = cx + side * (radius + 69)
            # The outer part of each leader ends at its own label row.
            drawing.add(PolyLine((*anchor, *elbow, end_x, y), strokeColor=_LEADER, strokeWidth=0.55))
            drawing.add(String(end_x + side * 4, y - 2.5, feature.label,
                               textAnchor="start" if side > 0 else "end", fontSize=_LABEL_SIZE,
                               fontName=pdf_italic_font() if feature.is_gene_symbol else "Helvetica",
                               fillColor=HexColor(_COLORS[feature.kind])))

    active = {feature.kind for feature in features}
    for feature in features:
        for start, end, strand in feature.parts:
            track = radius - 63 if feature.kind == _REPEAT else radius + strand * 10
            drawing.add(_arc(cx, cy, track, start / length, end / length, _COLORS[feature.kind]))
    x = 25.0
    for kind, color in _COLORS.items():
        if kind in active:
            drawing.add(Rect(x, 21, 11, 8, fillColor=HexColor(color), strokeColor=None))
            drawing.add(String(x + 16, 21, kind, fontSize=9, fillColor=_INK))
            x += 34 + pdf_embedded_text_width(kind, size=9)

    return drawing


def _pdf_page(drawing: Drawing) -> Drawing:
    # Fit only the artwork. The SVG background covers the entire layout canvas.
    artwork = Group(*drawing.contents)
    left, bottom, right, top = artwork.getBounds()
    scale = (_PDF_WIDTH - 2 * _PDF_MARGIN) / (right - left)
    height = scale * (top - bottom) + 2 * _PDF_MARGIN
    artwork.transform = (scale, 0, 0, scale, _PDF_MARGIN - scale * left, _PDF_MARGIN - scale * bottom)
    page = Drawing(_PDF_WIDTH, height)
    page.background = Rect(0, 0, _PDF_WIDTH, height, fillColor=drawing.background.fillColor, strokeColor=None)
    page.add(artwork)
    return page


def _write_map(
    svg: Path, pdf: Path, *, title: str, organism: str, length: int, completeness: str,
    rows: list[dict[str, Any]],
) -> None:
    drawing = _drawing(title=title, organism=organism, length=length,
                       completeness=completeness, features=_features(rows, length))
    # SVG viewers select italic faces through CSS. The PDF embeds the actual font.
    svg_fonts = {pdf_italic_font(): {"family": "Verdana, sans-serif", "style": "italic"}}
    write_text(svg, renderSVG.drawToString(drawing, title=title, fontHacks=svg_fonts))
    with atomic_binary_writer(pdf) as handle:
        handle.write(renderPDF.drawToString(_pdf_page(drawing), invariant=1, title=title))


def write_organelle_gene_maps(
    records: list[dict[str, Any]], audit: list[dict[str, Any]], *, name: str, organism: str,
    destination: Path, dependencies: list[Path], force: bool,
) -> list[OrganelleGeneMap]:
    """Render one map for each annotated entry declared circular."""
    grouped: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in audit:
        if row["organelle"] == name:
            grouped[row["source_record"]].append(row)
    maps: list[OrganelleGeneMap] = []
    for record in records:
        rows = grouped[record["input_id"]]
        if record.get("topology") != "circular" or not any(
            row["type"] in _COLORS and not row.get("representation") for row in rows
        ):
            continue
        entry = record["entry"]
        # Entry is the validated MSS identifier. The record prefix distinguishes organelles.
        svg = destination / f"organelle-{entry}-gene-map.svg"
        pdf = svg.with_suffix(".pdf")
        title = f"{record['organelle'].split(':')[-1].capitalize()} gene map ({entry})"
        options = dict(title=title, organism=organism, length=record["length"],
                       completeness=record["completeness"], rows=rows)
        if force:
            for path in (svg, pdf):
                path.unlink(missing_ok=True)
        run_if_needed(outputs=[svg, pdf], dependencies=dependencies, cache_key=options,
                      action=partial(_write_map, svg, pdf, **options))
        maps.append({"title": title, "svg": svg.name, "pdf": pdf.name})
    return maps
