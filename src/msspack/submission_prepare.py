"""Apply reviewed edits to a new copy of a grouped final MSS annotation."""
from __future__ import annotations

import re
from collections import Counter
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from io import TextIOWrapper
from pathlib import Path
from typing import TextIO

from Bio.SeqFeature import AfterPosition, BeforePosition, ExactPosition

from .submission_checks import report_edits, review_edits
from .submission_products import fix_cds_product
from .submission_review import _ambiguous_row, _Block, _entries, _local_location, _simple_length
from .submission_transcripts import TranscriptCandidate, exon_chain, transcript_candidates
from .trna_annotations import trna_amino_acids
from .utils import MSSPackError, atomic_text_writer, replaceable_file_exists

_METADATA = {
    "COMMENT", "DATATYPE", "DATE", "DBLINK", "KEYWORD", "REFERENCE", "ST_COMMENT",
    "SUBMITTER", "TOPOLOGY",
}


@dataclass(slots=True)
class PreparationCounts:
    omitted_introns: int = 0
    retained_introns: int = 0
    omitted_mrnas: int = 0
    marked_mrna_ends: int = 0
    simplified_trna_genes: int = 0
    fixed_cds_products: int = 0


def _checked_rows(lines: Iterable[str], dst: TextIO) -> Iterator[str]:
    """Reject data that the advisory reader could silently ignore or misattribute."""
    started = False
    for number, line in enumerate(lines, 1):
        if line.startswith("\ufeff"):
            raise MSSPackError(f"Unexpected UTF-8 BOM at line {number}")
        if not line.strip():
            if started:
                yield line
            else:
                dst.write(line)  # _entries only keeps blanks following a feature.
            continue
        started = True
        fields = line.rstrip("\r\n").split("\t")
        if not 3 <= len(fields) <= 5:
            raise MSSPackError(f"Expected three to five MSS annotation columns at line {number}")
        name, feature, location, qualifier, value = fields + [""] * (5 - len(fields))
        if _ambiguous_row(name, feature, location, qualifier, value):
            raise MSSPackError(f"Ambiguous MSS annotation row at line {number}")
        yield line


def _check_entry(entry: str, blocks: list[_Block]) -> int:
    """Return the sequence length, or zero for the optional COMMON header."""
    common = entry == "COMMON"
    length = None
    for block in blocks:
        if block.feature in _METADATA:
            if block.location:
                raise MSSPackError(f"Unexpected location on {block.feature} in {entry}")
        elif block.feature == "source":
            if length is not None:
                raise MSSPackError(f"Duplicate source for {entry}")
            if common and not block.location:
                length = 0
            elif not common and block.location.startswith("1.."):
                length = _simple_length(block.location)
            if length is None:
                raise MSSPackError(f"Invalid source for {entry}")
        elif common or length is None:
            raise MSSPackError(f"Expected a sequence source before {block.feature} in {entry}")
        elif not block.location:
            raise MSSPackError(f"Missing location on {block.feature} in {entry}")
    if not common and length is None:
        raise MSSPackError(f"Missing source for {entry}")
    return length or 0


def _edit_problem(candidate: TranscriptCandidate, length: int) -> str | None:
    for feature, chain in candidate.chains.items():
        # Candidate exons are positive and in genomic order on either strand.
        if chain.exons[-1][1] > length:
            return f"{feature} extends beyond source 1..{length}"
        if candidate.models[feature].codon_start() is None:
            return f"Invalid or repeated codon_start on {feature}"
    return None


def _redundant_mrna(pair: TranscriptCandidate) -> bool:
    rna, cds = pair.chains["mRNA"], pair.chains["CDS"]
    qualifiers = pair.models["mRNA"].qualifiers
    return (
        not rna.marked_left and not rna.marked_right
        and rna.exons == cds.exons  # The candidate already guarantees the same strand.
        and "product" not in qualifiers
        and all(
            Counter(values) <= Counter(pair.models["CDS"].qualifiers.get(key, []))
            for key, values in qualifiers.items()
        )
    )


def _mark_ends(entry: str, pair: TranscriptCandidate, ends: set[str]) -> int:
    rna, cds = pair.chains["mRNA"], pair.chains["CDS"]
    block = pair.models["mRNA"]
    location = block.location
    low, high = ("3", "5") if rna.reverse else ("5", "3")
    added = 0
    for end, index, marker, marked in (
        (low, 0, "<", rna.marked_left), (high, -1, ">", rna.marked_right),
    ):
        if end not in ends:
            continue
        exon, coding = rna.exons[index], cds.exons[index]
        coordinate = exon[index]
        if coordinate != coding[index] or exon[0] == exon[1] or coding[0] == coding[1]:
            raise MSSPackError(f"Expected a shared, non-singleton {end}' end at {entry}/{pair.locus}")
        if not marked:
            # The candidate has parsed the location in increasing genomic order.
            pos = location.index(str(coordinate)) if end == low else location.rindex(str(coordinate))
            location = location[:pos] + marker + location[pos:]
            added += 1
    block.lines[0] = block.lines[0].replace(f"\tmRNA\t{block.location}", f"\tmRNA\t{location}", 1)
    block.location = location
    return added


def _check_trna_location(
    target: _Block, blocks: list[_Block], length: int, label: str, proposed: dict[str, str],
) -> None:
    chain = exon_chain(target.location)
    if chain is None or chain.marked_left or chain.marked_right or chain.exons[-1][1] > length:
        raise MSSPackError(f"Expected an exact local tRNA within source 1..{length} at {label}")

    start, end = chain.exons[0][0], chain.exons[-1][1]
    strand = -1 if chain.reverse else 1
    names = {target.value("gene"), proposed[target.value("locus_tag")]}
    for block in blocks:
        if block is target or (
            block.feature != "gene" and {"gene", "gene_synonym"}.isdisjoint(block.qualifiers)
        ):
            continue
        # Related features can use other local forms such as order(...).
        try:
            other = _local_location(block.location)
        except AssertionError:  # Biopython can assert on malformed interval lists.
            other = None
        # The location reader can collapse a double complement to a single reversal.
        if other is None or "complement(complement(" in block.location:
            raise MSSPackError(f"Cannot rule out a related {block.feature} at {label}")

        # A child can inherit its parent's gene while retaining a different tag.
        tags = block.qualifiers.get("locus_tag", [])
        same_name = proposed.get(block.value("locus_tag")) in names or any(
            name.strip() in names
            for key in ("gene", "gene_synonym")
            for value in block.qualifiers.get(key, [])
            for name in re.split("[;,]", value)
        )
        if len(tags) == 1 and tags[0] and not same_name:
            # Require a distinct, exact boundary. An internal partial interval
            # can extend past the apparent outer coordinate of a compound feature.
            if int(other.start) + 1 != start and all(
                type(part.start) is ExactPosition for part in other.parts
            ):
                continue
            if int(other.end) != end and all(type(part.end) is ExactPosition for part in other.parts):
                continue

        # A compound location can straddle the locus without touching it.
        # Include the possible reach of partial ends on either strand.
        for part in other.parts:
            if part.strand != strand:
                continue
            low = 1 if isinstance(part.start, BeforePosition) else int(part.start) + 1
            high = length if isinstance(part.end, AfterPosition) else int(part.end)
            if low <= end and start <= high:
                raise MSSPackError(f"Another feature carries gene information at {label}")


def _replace_qualifier(block: _Block, key: str, value: str) -> None:
    """Replace a unique qualifier, keeping its original columns and line ending."""
    original, = block.qualifiers[key]
    for index, line in enumerate(block.lines):
        row = line.rstrip("\r\n")
        if row.split("\t")[3:] == [key, original]:
            block.lines[index] = row.removesuffix(original) + value + line[len(row):]
            block.qualifiers[key] = [value]
            return
    raise MSSPackError(f"Missing {key} row on {block.feature} at {block.location}")


def _simplify_trna_genes(
    entry: str, blocks: list[_Block], length: int, selections: dict[str, str],
) -> None:
    # _check_entry established a single local source. Do not inherit from COMMON.
    source = next(block for block in blocks if block.feature == "source")
    organelles = source.qualifiers.get("organelle", [])
    supported = {"mitochondrion", "plastid", "plastid:chloroplast"}
    if len(organelles) != 1 or organelles[0] not in supported:
        raise MSSPackError(f"Expected one supported organelle on the local source for {entry}")

    targets: dict[str, _Block] = {}
    for block in blocks:
        for tag in block.qualifiers.get("locus_tag", []):
            if tag in selections:
                if tag in targets:
                    raise MSSPackError(f"Repeated or shared locus_tag at {entry}/{tag}")
                targets[tag] = block

    # Compare all proposed names in this entry, independent of request order.
    proposed = {tag: gene.partition("-")[0] for tag, gene in selections.items()}
    for locus, original in selections.items():
        label = f"{entry}/{locus}"
        target = targets.get(locus)
        if target is None or target.feature != "tRNA":
            raise MSSPackError(f"Expected a tRNA at {label}")
        product = target.value("product")
        fields = {key: values for key, values in target.qualifiers.items() if key != "note"}
        if fields != {"locus_tag": [locus], "gene": [original], "product": [product]}:
            raise MSSPackError(
                f"Expected one locus_tag, gene={original}, product and only optional notes at {label}"
            )
        amino_acids = trna_amino_acids(original, product)
        if amino_acids is None or product != f"tRNA-{amino_acids[0]}":
            raise MSSPackError(f"Expected a recognized, matching tRNA gene and product at {label}")
        _check_trna_location(target, blocks, length, label, proposed)

    for locus in selections:
        _replace_qualifier(targets[locus], "gene", proposed[locus])


def prepare_submission(
    ann_path: Path, output_path: Path, *,
    omit_redundant_introns: bool = False,
    omit_all_introns: bool = False,
    omit_redundant_mrna: bool = False,
    mark_mrna_partial: Iterable[tuple[str, str, str]] = (),
    simplify_trna_gene: Iterable[tuple[str, str, str]] = (),
    fix_cds_products: bool = False,
) -> PreparationCounts:
    """Write only after every entry and every explicit request succeeds."""
    if omit_redundant_introns and omit_all_introns:
        raise MSSPackError("--omit-redundant-introns and --omit-all-introns are mutually exclusive")
    requested: dict[tuple[str, str], set[str]] = {}
    for entry, locus, end in mark_mrna_partial:
        if end not in {"5", "3", "both"}:
            raise MSSPackError("--mark-mrna-partial END must be 5, 3 or both")
        requested.setdefault((entry, locus), set()).update(("5", "3") if end == "both" else (end,))
    trnas: dict[str, dict[str, str]] = {}
    for entry, locus, original in simplify_trna_gene:
        if (
            entry == "COMMON" or not re.fullmatch(r"\S+", entry)
            or not re.fullmatch(r"[A-Za-z0-9_.-]+", locus)
        ):
            raise MSSPackError("--simplify-trna-gene requires a local ENTRY and a single LOCUS")
        if not re.fullmatch(r"trn(?:[A-Z]|fM)-(?:[ACGT]{3}|[ACGU]{3})", original):
            raise MSSPackError(f"Unsupported tRNA gene at {entry}/{locus}: {original}")
        selections = trnas.setdefault(entry, {})
        if locus in selections:
            raise MSSPackError(f"Duplicate tRNA selection at {entry}/{locus}")
        selections[locus] = original
    if not (requested or trnas or omit_redundant_introns or omit_all_introns or omit_redundant_mrna or fix_cds_products):
        raise MSSPackError("prepare-submission requires at least one edit flag")
    if not ann_path.is_file():
        raise MSSPackError(f"MSS annotation not found: {ann_path}")
    if replaceable_file_exists(output_path):
        raise MSSPackError(f"Refusing to overwrite existing file: {output_path}")

    counts = PreparationCounts()

    def edited_lines(src: TextIO, dst: TextIO) -> Iterator[str]:
        seen: set[str] = set()
        for entry, blocks in _entries(_checked_rows(src, dst)):
            if entry in seen or (entry == "COMMON" and seen):
                raise MSSPackError(f"Repeated or out-of-order MSS entry: {entry}")
            seen.add(entry)
            length = _check_entry(entry, blocks)
            omitted: set[int] = set()
            for candidate in transcript_candidates(blocks):
                key = (entry, candidate.locus)
                if problem := _edit_problem(candidate, length):
                    if key in requested:
                        raise MSSPackError(f"{problem} at {entry}/{candidate.locus}")
                    continue
                if len(candidate.models) == 2:
                    ends = requested.pop(key, None)
                    if ends:
                        counts.marked_mrna_ends += _mark_ends(entry, candidate, ends)
                    elif omit_redundant_mrna and _redundant_mrna(candidate):
                        omitted.add(id(candidate.models["mRNA"]))
                        counts.omitted_mrnas += 1
                if omit_redundant_introns:
                    for intron, matches in candidate.introns:
                        if intron.qualifiers == {"locus_tag": [candidate.locus]} and any(
                            id(candidate.models[feature]) not in omitted for feature in matches
                        ):
                            omitted.add(id(intron))

            # Proposed mRNA partial ends can extend into a selected tRNA's span.
            if entry in trnas:
                selections = trnas.pop(entry)
                _simplify_trna_genes(entry, blocks, length, selections)
                counts.simplified_trna_genes += len(selections)

            for block in blocks:
                if (fix_cds_products and block.feature == "CDS"
                        and {"pseudo", "pseudogene"}.isdisjoint(block.qualifiers)
                        and len(block.qualifiers.get("product", [])) == 1):
                    original = block.value("product")
                    repaired = fix_cds_product(original)
                    if repaired != original:
                        _replace_qualifier(block, "product", repaired)
                        counts.fixed_cds_products += 1
                if id(block) in omitted or (omit_all_introns and block.feature == "intron"):
                    dst.writelines(line for line in block.lines if not line.strip())
                    if block.feature == "intron":
                        counts.omitted_introns += 1
                else:
                    dst.writelines(block.lines)
                    yield from block.lines
                    if block.feature == "intron":
                        counts.retained_introns += 1
        if not seen or seen == {"COMMON"}:
            raise MSSPackError("Expected at least one MSS sequence entry")
        if requested:
            entry, locus = next(iter(requested))
            raise MSSPackError(f"No unambiguous mRNA/CDS pair for {entry}/{locus}")
        if trnas:
            entry, selections = next(iter(trnas.items()))
            raise MSSPackError(f"Missing tRNA entry for {entry}/{next(iter(selections))}")

    with ann_path.open(encoding="utf-8", newline="") as src, atomic_text_writer(
        output_path, overwrite="never",
    ) as dst:
        if isinstance(dst, TextIOWrapper):
            dst.reconfigure(newline="")

        # Reparse the emitted rows, including edits made directly to qualifier lines.
        findings = review_edits(edited_lines(src, dst))
    report_edits(output_path, findings)
    return counts
