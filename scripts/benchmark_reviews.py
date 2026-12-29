"""Exact exceptions for the two synthetic pack recipes, independent of pipeline output."""

from __future__ import annotations

import hashlib
import tempfile
import tomllib
from pathlib import Path

from msspack.config import load_config
from msspack.fasta import write_fasta_record
from msspack.submission_exceptions import DECISIONS_NAME, ReviewContext
from msspack.submission_render import render_header

# Reuse the fictional header without copying contact data into the scripts.
_HEADER_SHA256 = "5ff57dd543d2ea1b771e3b579a63c8c60d9a2f9b63e96422656e55d4107486c3"
_SOURCE = (
    "{entry}\tsource\t1..{length}\tff_definition\t@@[organism]@@ @@[isolate]@@ DNA, @@[submitter_seqid]@@\n"
    "\t\t\tmol_type\tgenomic DNA\n"
    "\t\t\torganism\tMsspackia fictitia\n"
    "\t\t\tisolate\tNOT_FOR_SUBMISSION\n"
    "\t\t\tgeo_loc_name\tTest location\n"
    "\t\t\tcollection_date\t2000-01-01\n"
    "\t\t\tsubmitter_seqid\t@@[entry]@@\n"
)
_MARKER = " Use a marker only if transcript evidence confirms that the mRNA end is partial."


def _followup_location(gene: int, exons: int, *, coding: bool) -> str:
    """Alternating strands, 90 bp exons, 30 bp introns and a single 3 bp 5' UTR."""
    reverse = gene % 2 == 1
    intervals = []
    for index in range(exons):
        start = (gene * exons + index) * 120 + 1
        end = start + 89
        left, right = str(start), str(end)
        if coding and index == 0:
            left = f"<{start if reverse else start + 3}"
        if coding and index == exons - 1:
            right = f">{end - 3 if reverse else end}"
        intervals.append(f"{left}..{right}")
    location = intervals[0] if exons == 1 else f"join({','.join(intervals)})"
    return f"complement({location})" if reverse else location


def pack_approvals(base: Path, genes: int, *, exons: int | None = None) -> dict[str, str]:
    """Derive IDs before warmup solely from the reviewed synthetic pair and exact TSV rows.

    The hotspots generator has complete, unspliced genes. Only the follow-up
    generator supplies an exon count. Neither accepts a candidate or a report.
    """
    header = render_header(load_config(base / "config.toml"))
    if hashlib.sha256(header.encode()).hexdigest() != _HEADER_SHA256:
        raise RuntimeError("Synthetic pack header changed. Review the benchmark recipe.")
    if exons is None:
        entry = "synthetic_NOT_FOR_SUBMISSION"
        # Terminal Ns are trimmed and the internal 20-base runs expand to 100.
        sequence = ("N" * 100).join(["ATG" + "AAA" * 98 + "TAA"] * genes)
        product = "test protein"
    else:
        entry = "chr1"
        sequence = "A" * (genes * exons * 120)
        product = "hypothetical protein"

    length = len(sequence)
    body = [_SOURCE.format(entry=entry, length=length)]
    if exons is None:
        for gene in range(genes - 1):
            body.append(
                f"\tassembly_gap\t{gene * 400 + 301}..{gene * 400 + 400}\testimated_length\tunknown\n"
                "\t\t\tgap_type\twithin scaffold\n\t\t\tlinkage_evidence\tpaired-ends\n"
            )

    # Expected record order is source, short coding features, then transcript pairs.
    findings = []
    transcripts = []
    if length < 1000:
        findings.append((
            ["short_wgs_entry", entry, "source", "", f"1..{length}",
             f"Review this {length} bp WGS entry against the 1000 bp threshold"],
            f"{entry}: Short entry deliberately retained to exercise compact fixture assembly.",
        ))
    for gene in range(genes):
        locus = f"MSSPACK_TEST_GENE_g{gene}"
        if exons is None:
            mrna = cds = f"{gene * 400 + 1}..{gene * 400 + 300}"
            code = "mrna_cds_exact_match"
            detail = (
                f"The mRNA covers the same intervals as CDS {cds}. "
                "The shared left (low, 5') mRNA end is unmarked (partial marker <). "
                "The shared right (high, 3') mRNA end is unmarked (partial marker >)."
            )
            reason = "Shared RNA and CDS ends exercise transcript retention without invented UTRs."
        else:
            mrna = _followup_location(gene, exons, coding=False)
            cds = _followup_location(gene, exons, coding=True)
            code = "mrna_cds_shared_end"
            side, marker = ("left (low, 3')", "<") if gene % 2 else ("right (high, 3')", ">")
            detail = (
                f"The mRNA shares one end with CDS {cds}. "
                f"The shared {side} mRNA end is unmarked (partial marker {marker})."
            )
            reason = "The synthetic benchmark puts a UTR at only one end by design."
            if exons == 1:
                findings.append((
                    ["short_cds", entry, "CDS", locus, cds,
                     "87 coding bp, partial CDS (fuzzy location). The 93 bp threshold includes any "
                     "terminal stop. Check the evidence for a true short protein."],
                    f"{locus}: The single 90 bp synthetic exon reserves three bases for its UTR.",
                ))
        transcripts.append(([code, entry, "mRNA", locus, mrna, detail + _MARKER], f"{locus}: {reason}"))
        tag = f"\tlocus_tag\t{locus}\n\t\t\tnote\ttranscript_id:t{gene}\n"
        body.append(
            f"\tmRNA\t{mrna}{tag}\tCDS\t{cds}{tag}"
            f"\t\t\tproduct\t{product}\n\t\t\ttransl_table\t1\n\t\t\tcodon_start\t1\n"
        )

    with tempfile.TemporaryDirectory(dir=base) as tmp:
        ann, fasta = Path(tmp) / "expected.ann", Path(tmp) / "expected.fasta"
        ann.write_text(header + "".join(body), encoding="utf-8")
        with fasta.open("w", encoding="utf-8") as handle:
            write_fasta_record(handle, identifier=entry, sequence=sequence)
            handle.write("//\n")
        expected = ReviewContext(ann, fasta)
        return {expected.finding_id(number, row): reason
                for number, (row, reason) in enumerate(findings + transcripts, start=2)}


def check_pack_review(final: Path, approvals: dict[str, str]) -> None:
    """Reject missing, changed or pending synthetic decisions outside timing."""
    with (final / DECISIONS_NAME).open("rb") as handle:
        decisions = tomllib.load(handle)["approvals"]
    if decisions != approvals:
        approved = sum(bool(reason) for reason in decisions.values())
        raise RuntimeError(
            f"Synthetic pack review changed: {approved} approved, {len(decisions) - approved} unresolved. "
            "Check the expected findings."
        )
