"""Review emitted MSS features and omit mRNAs that carry no additional annotation."""
from __future__ import annotations

import csv
import os
import re
from collections import defaultdict
from collections.abc import Callable, Iterable, Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import BinaryIO

from Bio.SeqFeature import AfterPosition, BeforePosition, ExactPosition, Location

from .product_names import cds_product_review_reasons
from .submission_metadata import (
    MetadataReview,
    WarningRow,
    date_warnings,
    expectations,
    metadata_ambiguities,
)
from .submission_transcripts import transcript_warnings
from .trna_annotations import trna_amino_acids
from .utils import MSSPackError, atomic_binary_writer

SUBMISSION_REVIEW_NAME = "submission-review.tsv"
DEFAULT_MINIMUM_INTRON_SIZE = 10
REVIEW_COLUMNS = ["warning", "entry", "feature", "locus_tag", "location", "detail"]
_FEATURES_WITH_EXCEPTIONS = {"exception", "pseudo", "pseudogene", "trans_splicing"}
_RESERVED_ENTRY = "COMMON is reserved for shared metadata. Rename the sequence in the annotation and FASTA"


@dataclass(slots=True)
class _Block:
    feature: str
    location: str
    lines: list[str] = field(default_factory=list)
    qualifiers: dict[str, list[str]] = field(default_factory=dict)
    ambiguous_rows: list[int] = field(default_factory=list)

    def value(self, qualifier: str) -> str:
        values = self.qualifiers.get(qualifier)
        return values[0] if values else ""

    def codon_start(self) -> int | None:
        starts = self.qualifiers.get("codon_start")
        if starts is None:
            return 1
        if len(starts) != 1 or starts[0] not in {"1", "2", "3"}:
            return None
        return int(starts[0])


def _ambiguous_row(name: str, feature: str, location: str, qualifier: str, value: str) -> bool:
    """Detect fields that could hide a feature or misattribute a qualifier."""
    return (
        name.startswith("\ufeff")
        or any(text != text.strip() for text in (name, feature, location, qualifier))
        or (not feature and (name != "" or location != "" or not qualifier))
        or (value != "" and not qualifier)
        or (qualifier == "locus_tag" and value != value.strip())
    )


def _entries(lines: Iterable[str], *, review: bool = False) -> Iterator[tuple[str, list[_Block]]]:
    """Read up to one MSS entry at a time, retaining each original row."""
    entry = ""
    blocks: list[_Block] = []
    for number, line in enumerate(lines, 1):
        if not line.strip():
            if blocks:
                blocks[-1].lines.append(line)
            continue
        fields = line.rstrip("\r\n").split("\t")
        if not 3 <= len(fields) <= 5:
            raise MSSPackError(f"Expected three to five MSS annotation columns at line {number}")
        name, feature, location, qualifier, value = fields + [""] * (5 - len(fields))
        ambiguous = review and _ambiguous_row(name, feature, location, qualifier, value)
        if ambiguous:
            # Recognize padded labels for diagnostics only. Never repair input
            # or use a recovered row to authorize a submission.
            name = name.removeprefix("\ufeff").strip()
            feature, location, qualifier = feature.strip(), location.strip(), qualifier.strip()
        if name and name != entry:
            if blocks:
                yield entry, blocks
            entry, blocks = name, []
        if feature:
            blocks.append(_Block(feature, location))
        if not entry or not blocks:
            raise MSSPackError(f"MSS annotation row without an entry or feature at line {number}")
        blocks[-1].lines.append(line)
        if ambiguous:
            blocks[-1].ambiguous_rows.append(number)
        if qualifier:
            blocks[-1].qualifiers.setdefault(qualifier, []).append(value)
    if blocks:
        yield entry, blocks


def _local_location(text: str) -> Location | None:
    try:
        location = Location.fromstring(text)
    except (AssertionError, TypeError, ValueError):
        # Biopython can assert on malformed locations such as bare interval lists.
        return None
    if not all(
        not part.ref and part.strand in {1, -1}
        and type(part.start) in {ExactPosition, BeforePosition, AfterPosition}
        and type(part.end) in {ExactPosition, BeforePosition, AfterPosition}
        and int(part.start) < int(part.end)
        for part in location.parts
    ):
        return None
    return location


def _same_spliced_coverage(mrna: _Block, cds: _Block) -> bool:
    # Fuzzy CDS ends are retained even when the RNA has the same numeric boundaries.
    # Fuzzy mRNA ends, in contrast, are information carried only by the mRNA.
    rna_location = _local_location(mrna.location)
    cds_location = _local_location(cds.location)
    if rna_location is None or cds_location is None:
        return False
    if any(getattr(loc, "operator", "join") != "join" for loc in (rna_location, cds_location)):
        return False
    if any(
        type(part.start) is not ExactPosition or type(part.end) is not ExactPosition
        for part in rna_location.parts
    ):
        return False
    return [(int(p.start), int(p.end), p.strand) for p in rna_location.parts] == [
        (int(p.start), int(p.end), p.strand) for p in cds_location.parts
    ]


def omit_redundant_mrna(body: str) -> tuple[str, int]:
    """Omit same-locus mRNAs fully represented by one surviving CDS."""
    kept: list[str] = []
    omitted = 0
    for _entry, blocks in _entries(body.splitlines(keepends=True)):
        by_locus: dict[str, list[_Block]] = defaultdict(list)
        for block in blocks:
            locus = block.value("locus_tag")
            if locus and block.feature in {
                "mRNA", "CDS", "tRNA", "rRNA", "tmRNA", "ncRNA", "misc_RNA", "misc_feature",
            }:
                by_locus[locus].append(block)
        for block in blocks:
            if block.feature == "mRNA":
                group = by_locus.get(block.value("locus_tag"), [])
                if len(group) == 2:
                    other = group[0] if group[1] is block else group[1]
                    if (
                        other.feature == "CDS"
                        and not _FEATURES_WITH_EXCEPTIONS.intersection(other.qualifiers)
                        and all(
                            value in other.qualifiers.get(name, [])
                            for name, values in block.qualifiers.items()
                            for value in values
                        )
                        and _same_spliced_coverage(block, other)
                    ):
                        omitted += 1
                        continue
            kept.extend(block.lines)
    return "".join(kept), omitted


_GAP_CDS_NOTE = "Predicted coding region interrupted by ambiguous genomic sequence."


def consolidate_gap_mrna(body: str) -> tuple[str, int]:
    """Retain the coding-fragment misc_feature for an unambiguous gap replacement."""
    if "\tartificial_location\tlow-quality sequence region" not in body:
        return body, 0
    output: list[str] = []
    consolidated = 0
    for _entry, blocks in _entries(body.splitlines(keepends=True)):
        models: dict[str, list[_Block]] = defaultdict(list)
        for block in blocks:
            if block.feature in {"CDS", "mRNA", "misc_feature"} and (locus := block.value("locus_tag")):
                models[locus].append(block)
        omitted: set[int] = set()
        for group in models.values():
            if len(group) != 2:
                continue
            mrna, fragments = sorted(group, key=lambda item: item.feature)
            if mrna.feature != "mRNA" or fragments.feature != "misc_feature":
                continue
            if mrna.qualifiers.get("artificial_location") != ["low-quality sequence region"]:
                continue
            if mrna.qualifiers.keys() - {"locus_tag", "note", "artificial_location"}:
                continue
            notes = mrna.qualifiers.get("note", [])
            if (
                len(notes) != 1 or not notes[0].startswith("transcript_id:")
                or notes[0] not in fragments.qualifiers.get("note", [])
                or _FEATURES_WITH_EXCEPTIONS.intersection(fragments.qualifiers)
                or "artificial_location" in fragments.qualifiers
            ):
                continue
            transcript, coding = _local_location(mrna.location), _local_location(fragments.location)
            if transcript is None or coding is None or not all(
                any(
                    exon.strand == part.strand
                    and int(exon.start) <= int(part.start) < int(part.end) <= int(exon.end)
                    for exon in transcript.parts
                )
                for part in coding.parts
            ):
                continue
            omitted.add(id(mrna))
            if _GAP_CDS_NOTE not in fragments.qualifiers.get("note", []):
                fragments.lines.append(f"\t\t\tnote\t{_GAP_CDS_NOTE}\n")
        consolidated += len(omitted)
        for block in blocks:
            if id(block) not in omitted:
                output.extend(block.lines)
    return "".join(output), consolidated


def _trna_mismatch(block: _Block) -> str:
    gene, product = block.value("gene"), block.value("product")
    amino_acids = trna_amino_acids(gene, product)
    if amino_acids is not None and amino_acids[0] != amino_acids[1]:
        return f"{gene} indicates tRNA-{amino_acids[0]}; product={product}"
    return ""


def _location_label(start: int, end: int, strand: int | None) -> str:
    span = str(end) if end - start == 1 else f"{start + 1}..{end}"
    return f"complement({span})" if strand == -1 else span


@dataclass(slots=True)
class _FileReview:
    is_wgs: bool = False
    common_organelle: bool = False
    first_unknown_gap: tuple[str, str, int] | None = None
    seen_date: bool = False
    seen_entries: set[str] = field(default_factory=set)

    def format_warnings(
        self, entry: str, blocks: list[_Block], *, require_source: bool,
    ) -> Iterator[WarningRow]:
        """Check the layout needed for each entry and for a nuclear comparison."""
        common = entry == "COMMON"
        for block in blocks:
            for number in block.ambiguous_rows:
                yield ("ambiguous_annotation_row", entry, block.feature, "", block.location,
                       f"Ambiguous MSS annotation row at line {number}. Check field spacing and qualifier columns")
            is_date = common and block.feature == "DATE"
            yield from date_warnings(entry, block, repeated=is_date and self.seen_date)
            self.seen_date |= is_date
            if common and not block.location and block.feature == "DATATYPE":
                self.is_wgs |= block.value("type").strip() == "WGS"

        if common and (located := next((b for b in blocks if b.location), None)):
            yield "reserved_entry_name", entry, located.feature, "", located.location, _RESERVED_ENTRY
            return
        if not require_source:
            return  # Library diagnostics can review individual feature fragments.
        yield from metadata_ambiguities(entry, blocks)
        if entry in self.seen_entries or (common and self.seen_entries):
            yield ("ungrouped_annotation", entry, "", "", "",
                   "Put COMMON first and keep all rows for each sequence together")
        self.seen_entries.add(entry)
        sources = [b for b in blocks if b.feature == "source"]
        if len(sources) > 1:
            yield ("unreviewed_source", entry, "source", "", "",
                   "Multiple source features prevent entry-level review. Supply one source per entry")
        elif not common:
            if not entry.strip() or not any(_local_location(b.location) is not None for b in sources):
                yield ("empty_submission", entry, "source", "", "",
                       "Each sequence entry needs a name and a nonempty local source span")
            elif self.is_wgs and _source_length(sources[0]) is None:
                yield ("unreviewed_source", entry, "source", "", sources[0].location,
                       "WGS length review requires an exact source span of 1..N")


def _simple_length(text: str) -> int | None:
    """Measure only a single exact local point or interval, without location repair."""
    if text.startswith("complement(") and text.endswith(")"):
        text = text.removeprefix("complement(").removesuffix(")")
    match = re.fullmatch(r"([1-9][0-9]*)(?:\.\.([1-9][0-9]*))?", text)
    if not match:
        return None
    start, end = match.groups()
    if end is None:
        return 1
    try:
        length = int(end) - int(start) + 1
    except ValueError:
        return None
    return length if length > 0 else None


def _source_length(source: _Block) -> int | None:
    return _simple_length(source.location) if source.location.startswith("1..") else None


def _gap_warnings(entry: str, block: _Block, review: _FileReview) -> Iterator[tuple[str, str]]:
    prohibited = re.search(r"\b(?:join|order|complement)\s*\(", block.location, re.IGNORECASE)
    if prohibited:
        yield "invalid_assembly_gap_location", "Do not use join, order or complement on assembly_gap"
    values = block.qualifiers.get("estimated_length", [])
    if not values or values == [""]:
        yield "missing_estimated_length", "Specify estimated_length as known or unknown"
    elif values not in (["known"], ["unknown"]):
        yield "invalid_estimated_length", f"Expected known or unknown for estimated_length, found {', '.join(values)}"
    elif values == ["known"] and not prohibited and _local_location(block.location) is None:
        yield "invalid_assembly_gap_location", "Supply a nonempty local assembly_gap location"
    elif values == ["unknown"]:
        length = _simple_length(block.location)
        if length is None:
            if not prohibited:
                yield ("invalid_assembly_gap_location",
                       "Unknown gap length cannot be verified. Supply one exact local point or interval")
            return
        if length >= 1000:
            yield "long_unknown_gap", f"Unknown gap spans {length} bp and must be under 1000 bp"
        if review.first_unknown_gap is None:
            review.first_unknown_gap = entry, block.location, length
        else:
            first_entry, first_location, first_length = review.first_unknown_gap
            if length != first_length:
                yield ("inconsistent_unknown_gap_length",
                       f"Unknown gap spans {length} bp, compared with {first_length} bp at "
                       f"{first_entry} {first_location}. Check all unknown gaps in this file")


def _short_cds_detail(block: _Block, location: Location, coding_bp: int) -> str:
    partial = []
    if any(
        type(part.start) is not ExactPosition or type(part.end) is not ExactPosition
        for part in location.parts
    ):
        partial.append("fuzzy location")
    if (codon_start := block.value("codon_start")) in {"2", "3"}:
        partial.append(f"codon_start={codon_start}")
    exceptions = sorted(block.qualifiers.keys() & {
        "exception", "transl_except", "ribosomal_slippage", "trans_splicing", "artificial_location",
    })
    descriptions = []
    if partial:
        descriptions.append(f"partial CDS ({', '.join(partial)})")
    if exceptions:
        descriptions.append(f"exceptional CDS ({', '.join(exceptions)})")
    status = ", ".join(descriptions) or "apparently complete CDS"
    return (f"{coding_bp} coding bp, {status}. The 93 bp threshold includes any terminal stop. "
            "Check the evidence for a true short protein.")


def _entry_warnings(
    entry: str, blocks: list[_Block], minimum_intron_size: int, review: _FileReview,
) -> Iterator[tuple[str, str, str, str, str, str]]:
    exons: dict[tuple[int, int, int | None], set[str]] = defaultdict(set)
    junctions: dict[tuple[int, int, int | None], dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    sources = [block for block in blocks if block.feature == "source"]
    organelle = review.common_organelle or any("organelle" in source.qualifiers for source in sources)
    if review.is_wgs and len(sources) == 1:
        source = sources[0]
        length = _source_length(source)
        if length is not None and length < 1000:
            yield ("short_wgs_entry", entry, "source", source.value("locus_tag"), source.location,
                   f"Review this {length} bp WGS entry against the 1000 bp threshold")
    for block in blocks:
        locus = block.value("locus_tag")
        if block.feature == "tRNA" and (detail := _trna_mismatch(block)):
            yield "trna_gene_product_mismatch", entry, "tRNA", locus, block.location, detail
        if block.feature not in {"CDS", "mRNA"}:
            continue
        location = _local_location(block.location)
        if location is not None and locus and not {"trans_splicing", "circular_RNA"}.intersection(block.qualifiers):
            parts = sorted(location.parts, key=lambda part: part.start)
            for left, right in zip(parts, parts[1:], strict=False):
                start, end = int(left.end), int(right.start)
                if end <= start or left.strand != right.strand:
                    continue
                if type(left.end) is not ExactPosition or type(right.start) is not ExactPosition:
                    continue
                junctions[start, end, left.strand][locus].add(block.feature)
                if block.feature == "CDS" and end - start < minimum_intron_size:
                    yield ("short_cds_intron", entry, "CDS", locus, _location_label(start, end, left.strand),
                           f"{end - start} bp; verify the splice or review the predicted CDS")
        if block.feature != "CDS":
            continue
        pseudo = bool({"pseudo", "pseudogene"}.intersection(block.qualifiers))
        if not pseudo:
            for product in block.qualifiers.get("product", []):
                if reasons := cds_product_review_reasons(product, organelle=organelle):
                    yield ("cds_product_review", entry, "CDS", locus, block.location,
                           f"product={product} ({', '.join(reasons)})")
        codon_start = block.codon_start()
        if location is None:
            yield ("unreviewed_cds_location", entry, "CDS", locus, block.location,
                   "Review the CDS location with the DDBJ validators")
        if codon_start is None:
            yield ("unreviewed_codon_start", entry, "CDS", locus, block.location,
                   f"Unexpected codon_start={','.join(block.qualifiers['codon_start'])}")
        if pseudo or location is None or codon_start is None:
            continue
        coding_bp = len(location) - codon_start + 1
        if coding_bp < 93:
            yield "short_cds", entry, "CDS", locus, block.location, _short_cds_detail(block, location, coding_bp)
        for part in location.parts:
            start, end = int(part.start), int(part.end)
            if end - start == 1:
                yield ("single_base_cds_segment", entry, "CDS", locus,
                       _location_label(start, end, part.strand), f"CDS {block.location}")
            if (locus and type(part.start) is ExactPosition and type(part.end) is ExactPosition
                    and part.strand in {1, -1}):
                exons[start, end, part.strand].add(locus)
    for (start, end, strand), loci in exons.items():
        if len(loci) > 1:
            yield ("shared_cds_segment", entry, "CDS", ",".join(sorted(loci)),
                   _location_label(start, end, strand), "Exact same-strand segment at distinct loci")


    for (start, end, strand), loci in junctions.items():
        if len(loci) > 1:
            features = ",".join(sorted(set().union(*loci.values())))
            detail = "; ".join(f"{locus} ({'/'.join(sorted(types))})" for locus, types in sorted(loci.items()))
            yield ("shared_intron", entry, features, ",".join(sorted(loci)),
                   _location_label(start, end, strand), detail)
    yield from transcript_warnings(entry, blocks)


def submission_warnings(
    lines: Iterable[str], minimum_intron_size: int, metadata: MetadataReview, expected: dict[str, str],
    *, require_source: bool = False, require_complete: bool = False,
) -> Iterator[WarningRow]:
    review = _FileReview()
    entry_count = 0
    for entry, blocks in _entries(lines, review=True):
        yield from review.format_warnings(entry, blocks, require_source=require_source or require_complete)
        for block in blocks:
            if block.feature == "assembly_gap":
                for code, detail in _gap_warnings(entry, block, review):
                    yield code, entry, block.feature, block.value("locus_tag"), block.location, detail
        if entry == "COMMON":
            # A contig named COMMON can be grouped with the header or follow another entry.
            header = [b for b in blocks if not b.location]
            yield from metadata.review_entry(entry, header)
            review.common_organelle |= any("organelle" in b.qualifiers for b in header)
            # A locationless source supplies shared metadata. Other features
            # still need their checks, including a CDS with a missing location.
            features = [b for b in blocks if b.feature != "source" or b.location]
            yield from _entry_warnings(entry, features, minimum_intron_size, review)
            continue
        yield from metadata.review_entry(entry, blocks, is_wgs=review.is_wgs)
        entry_count += 1
        yield from _entry_warnings(entry, blocks, minimum_intron_size, review)
    # Standalone diagnostics also support reviewing individual feature fragments.
    if not entry_count:
        yield ("empty_submission", "", "source", "", "",
               "Expected at least one sequence entry with a nonempty local source span outside COMMON")
    missing_coverage = metadata.missing_coverage
    if missing_coverage and len(missing_coverage) == entry_count:
        missing_coverage = ["COMMON"]
    for entry in missing_coverage:
        yield ("missing_genome_coverage", entry, "ST_COMMENT", "", "",
               "Set Genome Coverage to a depth such as 130x or to Unknown")
    yield from metadata.warnings(expected)


def read_companion_metadata(annotation_path: Path) -> MetadataReview:
    """Collect only the effective values for a build's nuclear reference."""
    metadata = MetadataReview()
    review = _FileReview()
    with annotation_path.open(encoding="utf-8") as src:
        for entry, blocks in _entries(src, review=True):
            for code, _, _, _, _, detail in review.format_warnings(entry, blocks, require_source=True):
                raise MSSPackError(f"Cannot compare nuclear annotation {annotation_path} at {entry}: {code}. {detail}")
            metadata.observe_entry(entry, blocks)
    if not metadata.observed:
        raise MSSPackError(f"No single-source entries to compare in nuclear annotation: {annotation_path}")
    return metadata


def _fasta_warnings(path: Path) -> Iterator[WarningRow]:
    """Check each FASTA record, with or without the MSS terminator, one line at a time."""
    entry = ""
    has_bases = ended = invalid = False
    detail = "Expected a named FASTA record with nonempty IUPAC nucleotide sequence"
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            text = line.strip()
            if not text:
                continue
            if text.startswith(">"):
                if invalid or (entry and not has_bases):
                    yield "empty_submission", entry, "FASTA", "", "", detail
                entry = text[1:].strip().split(maxsplit=1)[0] if text[1:].strip() else ""
                if entry == "COMMON":
                    yield "reserved_entry_name", entry, "FASTA", "", "", _RESERVED_ENTRY
                has_bases = ended = False
                invalid = not entry
            elif text == "//" and entry and not ended:
                ended = True
            elif not entry or ended or not re.fullmatch("[ACGTURYSWKMBDHVNacgturyswkmbdhvn]+", text):
                invalid = True
            else:
                has_bases = True
    if invalid or not has_bases:
        yield "empty_submission", entry, "FASTA", "", "", detail


@dataclass
class _ReviewStream:
    """Give the gate the same bytes written to the unpublished temporary file."""

    stream: BinaryIO
    record: Callable[[bytes], None] | None

    def write(self, text: str) -> int:
        data = text.replace("\n", os.linesep).encode("utf-8")
        if self.record is not None:
            self.record(data)
        return self.stream.write(data)


def write_submission_review(
    annotation_path: Path, output_path: Path, *, minimum_intron_size: int = DEFAULT_MINIMUM_INTRON_SIZE,
    companion_ann: Path | None = None, expected_isolate: str | None = None,
    expected_strain: str | None = None, expected_hold_date: str | None = None,
    require_source: bool = False, require_complete: bool = False, nuclear_metadata: MetadataReview | None = None,
    fasta_path: Path | None = None, _record: Callable[[bytes], None] | None = None,
) -> int:
    """Write a six-column advisory TSV and return its warning count."""
    expected = expectations(expected_isolate, expected_strain, expected_hold_date)
    primary = MetadataReview()
    files = [("primary", annotation_path, primary)]
    if companion_ann is not None:
        companion = MetadataReview()
        files.append(("companion", companion_ann, companion))
    # The writer can create a missing directory in a path such as missing/../INPUT.ANN.
    target = output_path.resolve()
    inputs = [path for _, path, _ in files]
    if fasta_path is not None:
        inputs.append(fasta_path)
    for path in inputs:
        if not path.is_file():
            label = "FASTA" if path == fasta_path else "MSS annotation"
            raise MSSPackError(f"{label} not found: {path}")
        if path.resolve() == target or (target.exists() and path.samefile(target)):
            if path == fasta_path:
                raise MSSPackError("The review output must differ from the FASTA input")
            raise MSSPackError("The review output must differ from the annotation input")

    warnings = 0
    # A submission attempt records its bytes in a fresh directory. The standalone
    # diagnostic retains its existing contract for repeat writes to the selected TSV.
    with atomic_binary_writer(output_path, overwrite="never" if _record is not None else "always") as dst:
        writer = csv.writer(_ReviewStream(dst, _record), delimiter="\t", lineterminator="\n")
        writer.writerow(REVIEW_COLUMNS)
        for role, path, metadata in files:
            with path.open(encoding="utf-8") as src:
                for row in submission_warnings(
                    src, minimum_intron_size, metadata, expected,
                    require_source=require_source, require_complete=require_complete,
                ):
                    if companion_ann is not None:
                        row = (*row[:-1], f"{role}: {row[-1]}")
                    writer.writerow(row)
                    warnings += 1
        reference = companion if companion_ann is not None else nuclear_metadata
        if reference is not None:
            for row in primary.compare(reference):
                writer.writerow(row)
                warnings += 1
        if fasta_path is not None:
            for row in _fasta_warnings(fasta_path):
                writer.writerow(row)
                warnings += 1
    return warnings
