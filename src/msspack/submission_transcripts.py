"""Advisory comparisons of ordinary, local transcript models in final MSS entries."""
from __future__ import annotations

import re
from collections import defaultdict
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from .submission_metadata import WarningRow
    from .submission_review import _Block

# One-based, inclusive intervals in genomic order, including on the reverse strand.
_Interval = tuple[int, int]
_SPAN = re.compile(r"(<)?([1-9][0-9]*)(?:\.\.(>)?([1-9][0-9]*))?")
_NOTE_ID_LABEL = re.compile(r"\btranscript_id\s*[:=]", re.IGNORECASE)
_EXCEPTIONAL = {
    "artificial_location", "circular_RNA", "exception", "pseudo", "pseudogene",
    "ribosomal_slippage", "trans_splicing", "transl_except",
}
_OTHER_MODELS = {
    "misc_feature", "misc_RNA", "ncRNA", "precursor_RNA", "prim_transcript",
    "rRNA", "tmRNA", "tRNA",
}
_UTR_KEYS = {"5'UTR", "3'UTR"}


@dataclass(frozen=True, slots=True)
class ExonChain:
    exons: tuple[_Interval, ...]
    reverse: bool
    marked_left: bool
    marked_right: bool

    def junctions(self) -> Iterator[_Interval]:
        for left, right in zip(self.exons, self.exons[1:], strict=False):
            yield left[1] + 1, right[0] - 1

    def covers_cds(self, cds: ExonChain) -> bool:
        """Clip each mRNA exon separately so no internal junction is lost."""
        if self.reverse != cds.reverse:
            return False
        low, high = cds.exons[0][0], cds.exons[-1][1]
        clipped = tuple(
            (max(start, low), min(end, high))
            for start, end in self.exons if start <= high and end >= low
        )
        return clipped == cds.exons


def exon_chain(text: str) -> ExonChain | None:
    """Read emitted points/ranges and joins without sorting or repairing locations."""
    reverse = text.startswith("complement(") and text.endswith(")")
    if reverse:
        text = text.removeprefix("complement(").removesuffix(")")
    if text.startswith("join(") and text.endswith(")"):
        parts = text.removeprefix("join(").removesuffix(")").split(",")
        if len(parts) < 2:
            return None
    else:
        parts = [text]

    exons: list[_Interval] = []
    for index, part in enumerate(parts):
        match = _SPAN.fullmatch(part)
        if not match:
            return None
        before, first, after, last = match.groups()
        # A fuzzy point cannot supply an exact splice boundary.
        if (before and (index != 0 or not last)) or (after and index != len(parts) - 1):
            return None
        try:
            start, end = int(first), int(last or first)
        except ValueError:
            return None
        if start > end or (exons and start <= exons[-1][1] + 1):
            return None
        exons.append((start, end))
    return ExonChain(tuple(exons), reverse, parts[0].startswith("<"), ">" in parts[-1])


def _end_warning(rna: ExonChain, cds: ExonChain, cds_location: str) -> tuple[str, str] | None:
    left = rna.exons[0][0] == cds.exons[0][0]
    right = rna.exons[-1][1] == cds.exons[-1][1]
    if not (left or right):
        return None
    if left and right:
        code = "mrna_cds_exact_match"
        details = [f"The mRNA covers the same intervals as CDS {cds_location}."]
    else:
        code = "mrna_cds_shared_end"
        details = [f"The mRNA shares one end with CDS {cds_location}."]
    for shared, side, marker, marked in (
        (left, "left (low, 3')" if rna.reverse else "left (low, 5')", "<", rna.marked_left),
        (right, "right (high, 5')" if rna.reverse else "right (high, 3')", ">", rna.marked_right),
    ):
        if shared or marked:
            status = f"already marked {marker}" if marked else f"unmarked (partial marker {marker})"
            label = "shared" if shared else "extended"
            details.append(f"The {label} {side} mRNA end is {status}.")
    details.append("Use a marker only if transcript evidence confirms that the mRNA end is partial.")
    return code, " ".join(details)


@dataclass(slots=True)
class TranscriptCandidate:
    """Original model blocks and chains keyed by feature, with eligible intron matches."""

    locus: str
    models: dict[str, _Block]
    chains: dict[str, ExonChain]
    introns: list[tuple[_Block, list[str]]]


def _utr_segments(chains: dict[str, ExonChain]) -> Iterator[tuple[_Interval, ...]]:
    """Compare whole exons and, for a pair, each separate mRNA flank."""
    for chain in chains.values():
        yield chain.exons
    if len(chains) != 2:
        return
    rna, cds = chains["mRNA"], chains["CDS"]
    low, high = cds.exons[0][0], cds.exons[-1][1]
    yield tuple((start, min(end, low - 1)) for start, end in rna.exons if start < low)
    yield tuple((max(start, high + 1), end) for start, end in rna.exons if end > high)


def _matching_parts(
    chains: dict[str, ExonChain], parts: list[_Block],
) -> Iterator[tuple[_Block, list[str] | None]]:
    """Yield exact matches with model names, or None for a contradictory UTR label."""
    model = chains.get("mRNA") or chains["CDS"]
    index: dict[tuple[str, _Interval], list[str]] = defaultdict(list)
    needed = {part.feature for part in parts}
    for feature, chain in chains.items():
        if "exon" in needed:
            for interval in chain.exons:
                index["exon", interval].append(feature)
        if "intron" in needed:
            for interval in chain.junctions():
                index["intron", interval].append(feature)

    # Index each segment once per chain across at most two models and two flanks.
    utr_index = []
    if not _UTR_KEYS.isdisjoint(needed):
        for segments in _utr_segments(chains):
            utr_index.append((segments, {interval: i for i, interval in enumerate(segments)}))
    cds = chains.get("CDS")
    low_label = "3'UTR" if model.reverse else "5'UTR"
    last_low, first_high = 0, model.exons[-1][1] + 1
    for part in parts:
        span = exon_chain(part.location)
        if span is None or span.reverse != model.reverse or span.marked_left or span.marked_right:
            continue
        if part.feature in _UTR_KEYS:
            if not any(
                (offset := starts.get(span.exons[0])) is not None
                and segments[offset:offset + len(span.exons)] == span.exons
                for segments, starts in utr_index
            ):
                continue
            # The innermost bases determine order, independent of row order or
            # whether the UTRs are joined. Never infer a missing CDS boundary.
            if part.feature == low_label:
                last_low = max(last_low, span.exons[-1][1])
            else:
                first_high = min(first_high, span.exons[0][0])
            if cds is None:
                consistent = last_low < first_high
            else:
                consistent = last_low < cds.exons[0][0] and cds.exons[-1][1] < first_high
            yield part, ["mRNA"] if consistent else None
        elif len(span.exons) == 1:
            if features := index.get((part.feature, span.exons[0])):
                yield part, features


def _consistent_evidence(blocks: Iterable[_Block]) -> bool:
    ids: set[str] = set()
    genes: set[str] = set()
    for block in blocks:
        for value in block.qualifiers.get("gene", ()):
            genes.add(value.strip())
        for value in block.qualifiers.get("transcript_id", ()):
            ids.add(value.strip())
        for note in block.qualifiers.get("note", []):
            # References and free text can mention transcript_id without naming this model.
            note = note.lstrip()
            label = _NOTE_ID_LABEL.match(note)
            if label is None:
                continue
            # The converter writes one decoded ID per note. A second label
            # could be part of the ID itself, so its meaning is ambiguous.
            if _NOTE_ID_LABEL.search(note, label.end()):
                return False
            ids.add(note[label.end():].strip())
    genes.discard("")
    ids.discard("")
    return len(genes) <= 1 and len(ids) <= 1


def transcript_candidates(blocks: Iterable[_Block]) -> Iterator[TranscriptCandidate]:
    """Yield compatible pairs and lone models with matching introns in one entry."""
    models: dict[str, dict[str, _Block]] = defaultdict(dict)
    parts: dict[str, list[_Block]] = defaultdict(list)
    gene_blocks: dict[str, list[_Block]] = defaultdict(list)
    ambiguous: set[str] = set()
    for block in blocks:
        feature = block.feature
        tags = block.qualifiers.get("locus_tag", [])
        if not tags:
            continue
        if feature in {"exon", "intron"} or feature in _UTR_KEYS:
            # Defer ambiguity until we know which models the part actually matches.
            for tag in set(tags):
                parts[tag].append(block)
            continue
        locus = tags[0]
        ordinary = len(tags) == 1 and bool(locus.strip()) and _EXCEPTIONAL.isdisjoint(block.qualifiers)
        if feature in _OTHER_MODELS or (feature == "gene" and not ordinary):
            ambiguous.update(tags)
        elif feature == "gene":
            gene_blocks[locus].append(block)
        elif feature in {"mRNA", "CDS"}:
            # A duplicate or exceptional partner must never look absent.
            if not ordinary or feature in models[locus]:
                ambiguous.update(tags)
            else:
                models[locus][feature] = block

    for locus, candidates in models.items():
        if locus in ambiguous or (len(candidates) == 1 and locus not in parts):
            continue
        chains: dict[str, ExonChain] = {}
        for feature, block in candidates.items():
            if chain := block.review_chain or exon_chain(block.location):
                chains[feature] = chain
        if len(chains) != len(candidates):
            continue
        if len(chains) == 2 and not chains["mRNA"].covers_cds(chains["CDS"]):
            continue

        # Even a part that cannot itself be reported may contradict the model
        # or another part. Resolve all evidence before yielding the locus.
        evidence = [*candidates.values(), *gene_blocks.get(locus, ())]
        introns = []
        if locus in parts:
            for part, features in _matching_parts(chains, parts[locus]):
                if features is None or len(part.qualifiers["locus_tag"]) != 1:
                    ambiguous.add(locus)
                    break
                evidence.append(part)
                if part.feature == "intron" and _EXCEPTIONAL.isdisjoint(part.qualifiers):
                    introns.append((part, features))
            if locus in ambiguous:
                continue
        if (len(chains) == 2 or introns) and _consistent_evidence(evidence):
            yield TranscriptCandidate(locus, candidates, chains, introns)


def transcript_warnings(entry: str, blocks: Iterable[_Block]) -> Iterator[WarningRow]:
    for candidate in transcript_candidates(blocks):
        locus, chains, models = candidate.locus, candidate.chains, candidate.models
        if "mRNA" in chains and "CDS" in chains:
            if warning := _end_warning(chains["mRNA"], chains["CDS"], models["CDS"].location):
                code, detail = warning
                yield code, entry, "mRNA", locus, models["mRNA"].location, detail
        for intron, features in candidate.introns:
            detail = (f"Exact junction in {' and '.join(features)}. "
                      "Keep any unique annotation if omitting this intron.")
            yield "redundant_intron", entry, "intron", locus, intron.location, detail
