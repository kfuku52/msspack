"""Time complete built-in reviews of a generated, warning-heavy MSS pair.

Run this same driver with each version's src on PYTHONPATH. For the default
workload, verify the pre-optimization output hashes as well as each repeat.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import platform
import statistics
import tempfile
import time
import tomllib
from collections import Counter
from pathlib import Path

import Bio

from msspack.submission_checks import require_submission_review, write_candidate_review
from msspack.submission_exceptions import DECISIONS_NAME, ReviewContext
from msspack.submission_review import SUBMISSION_REVIEW_NAME, write_submission_review

# Local 0.8.28 before review optimization, 48 entries. The approved decision
# record contains the ordered finding IDs, row numbers, codes and reasons.
_BASELINE_48 = {
    "ANN": "85fe7ada765452c915d5fa0eb1163eac52a54f53e0629ad4c7e67d45955d737a",
    "FASTA": "1cd364038bd6abd639d1394331b33a6d5ff62096ea0fb15afce61ae26963d2d6",
    "TSV": "c39766c8a95bd49d88a80686169ec438a6c6dd677337261ab5e7f9e884e61e84",
    "decisions": "328377c42bddc8c866de130b34066df6537669d555228d09b55bba76e9d7c0d6",
}


def synthetic_pair(base: Path, entries: int) -> tuple[Path, Path]:
    """250 six-exon genes per contig, both strands, with all five introns annotated."""
    ann, fasta = base / "synthetic.ann", base / "synthetic.fa"
    products = ("hypothetical protein", "protein kinase", "fiber", "DNA helicase")
    with ann.open("w") as features, fasta.open("w") as sequences:
        features.write("COMMON\tDATATYPE\t\ttype\tWGS\n\tST_COMMENT\t\tGenome Coverage\t20x\n")
        for entry in range(entries):
            features.write(f"seq{entry}\tsource\t1..750000\n")
            sequences.write(f">seq{entry}\n" + ("ACGT" * 15 + "\n") * 12500 + "//\n")
            for gene in range(250):
                tag = f"\tlocus_tag\tTEST_{entry}_{gene}\n"
                starts = range(3000 * gene + 1, 3000 * (gene + 1), 500)
                strand = "complement({})" if gene % 2 else "{}"
                exons = [f"{s}..{s + 149}" for s in starts]
                mrna = strand.format(f"join({','.join(exons)})")
                if gene % 4 >= 2:
                    exons[0] = f"{starts[0] + 30}..{starts[0] + 149}"
                cds = strand.format(f"join({','.join(exons)})")
                features.write(f"\tmRNA\t{mrna}{tag}\tCDS\t{cds}{tag}"
                               f"\t\t\tproduct\t{products[gene % 4]}\n\t\t\tcodon_start\t1\n")
                for start in starts[:-1]:
                    intron = strand.format(f"{start + 150}..{start + 499}")
                    features.write(f"\tintron\t{intron}{tag}")
    return ann, fasta


def benchmark(base: Path, entries: int, repeats: int) -> None:
    ann, fasta = synthetic_pair(base, entries)
    report = base / SUBMISSION_REVIEW_NAME
    decisions = base / DECISIONS_NAME
    # Only this generated workload has synthetic decisions. Check its recipe
    # independently of the timed reviews, including the exact finding IDs.
    write_submission_review(ann, report, fasta_path=fasta, require_complete=True)
    pair = (ann.read_bytes(), fasta.read_bytes())
    digests = [hashlib.sha256(data).hexdigest() for data in pair]
    approvals = {}
    codes: Counter[str] = Counter()
    with report.open(newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        next(rows)
        for number, row in enumerate(rows, 2):
            codes[row[0]] += 1
            payload = json.dumps(["msspack-review-v1", digests, number, row])
            approvals[hashlib.sha256(payload.encode()).hexdigest()] = f"Synthetic {row[0]} benchmark"
    if len(approvals) != codes.total() or codes != {
        "redundant_intron": 1250 * entries, "mrna_cds_exact_match": 126 * entries,
        "mrna_cds_shared_end": 124 * entries, "cds_product_review": 62 * entries,
    }:
        raise RuntimeError(f"Unexpected synthetic findings: {codes}")
    tsv = report.read_bytes()
    report.unlink()
    wall, cpu = [], []
    for iteration in range(repeats + 1):
        started, cpu_started = time.perf_counter(), time.process_time()
        candidate = ReviewContext(ann, fasta, approvals)
        write_candidate_review(ann, report, fasta_path=fasta, candidate=candidate)
        count = require_submission_review(report, candidate)
        elapsed, used = time.perf_counter() - started, time.process_time() - cpu_started
        if iteration:
            wall.append(elapsed)
            cpu.append(used)
        else:
            audit = decisions.read_bytes()
            recorded = tomllib.loads(audit.decode())["approvals"]
            if recorded != approvals or list(recorded) != list(approvals):
                raise RuntimeError("Synthetic decisions changed")
            ids = hashlib.sha256()
            for key in recorded:
                ids.update(f"{key}\n".encode("ascii"))
            digests.extend([hashlib.sha256(tsv).hexdigest(), hashlib.sha256(audit).hexdigest()])
            if entries == 48:
                for (name, expected), actual in zip(_BASELINE_48.items(), digests, strict=True):
                    if actual != expected:
                        raise RuntimeError(f"{name} SHA-256 differs from baseline: {actual} != {expected}")
        if (count != codes.total() or report.read_bytes() != tsv or decisions.read_bytes() != audit
                or (ann.read_bytes(), fasta.read_bytes()) != pair):
            raise RuntimeError("Review output or input pair changed")
        if iteration < repeats:
            report.unlink()
            decisions.unlink()
    print(json.dumps({"entries": entries, "warnings": codes.total(), "codes": codes,
                      "python": platform.python_version(), "biopython": Bio.__version__,
                      "platform": platform.platform(), "hash_seed": os.environ.get("PYTHONHASHSEED"),
                      "warmups": 1, "repeats": repeats, "wall": wall, "cpu": cpu,
                      "median_wall": statistics.median(wall), "median_cpu": statistics.median(cpu),
                      "sha256": digests, "ids_sha256": ids.hexdigest()}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--entries", type=int, default=48)
    parser.add_argument("--repeats", type=int, default=5)
    args = parser.parse_args()
    if min(args.entries, args.repeats) < 1:
        parser.error("entries and repeats must be positive")
    with tempfile.TemporaryDirectory() as directory:
        benchmark(Path(directory), args.entries, args.repeats)
