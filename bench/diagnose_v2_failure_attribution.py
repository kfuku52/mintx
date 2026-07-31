#!/usr/bin/env python3
"""Attribute MinTx-v2 recovery gaps to graph, path, or output-selection stages.

The three PAF inputs must use assembly records as queries and truth/reference
transcripts as targets, for example::

    minimap2 -x asm5 -c --secondary=yes -N 20 truth.fa assembly.fa > assembly.paf

By default, the diagnostic examines expressed transcripts recovered bi90 by
the SOTA comparator but not by MinTx.  A candidate PAF should be generated
from the post-inference ``tier.all.fa`` sidecar.  When a MinTx-v2 GFA is
supplied, only k-mers and (k+1)-mer transitions needed by that target set are
retained in memory.  Use ``--graph-scope`` to label whether that GFA is the
primary graph, a low-k graph, or another explicitly named graph surface.

This is an offline, truth-assisted diagnostic.  It does not prove biological
identifiability.  The candidate and graph scopes are written explicitly to
both output files.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Iterator, TextIO


CANDIDATE_POOL = "post_infer_sidecar"
DEFAULT_GRAPH_SCOPE = "primary"
IDENTIFIABILITY_SCOPE = "not_measured"
BASE_CODES = {"A": 0, "C": 1, "G": 2, "T": 3}
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")

DETAIL_FIELDS = [
    "transcript",
    "length",
    "tpm",
    "mintx_bi90",
    "sota_bi90",
    "candidate_bi90",
    "stage_failure",
    "geometry",
    "geometry_source",
    "best_target_coverage",
    "best_query_coverage",
    "best_identity",
    "best_query",
    "left_terminal_gap_bases",
    "right_terminal_gap_bases",
    "internal_target_gap_bases",
    "graph_kmer_windows",
    "graph_kmer_hits",
    "graph_kmer_fraction",
    "graph_transition_windows",
    "graph_transition_hits",
    "graph_transition_fraction",
    "graph_longest_path_bases",
    "graph_longest_path_fraction",
    "graph_path_full",
    "identifiability",
    "candidate_pool",
    "graph_scope",
]

SUMMARY_FIELDS = [
    "truth_transcripts",
    "population_transcripts",
    "mintx_bi90",
    "sota_bi90",
    "candidate_bi90",
    "intersection",
    "sota_only",
    "mintx_only",
    "net_gap",
    "sota_only_candidate_bi90",
    "stage_candidate_present_selection_absent",
    "stage_path_present_candidate_absent",
    "stage_graph_disconnected",
    "stage_graph_absent",
    "stage_graph_unmeasured",
    "candidate_pool",
    "graph_scope",
    "identifiability_scope",
    "limitations",
    "k",
    "min_identity",
    "full_threshold",
    "min_block_bases",
    "truth",
    "mintx_paf",
    "sota_paf",
    "candidate_paf",
    "quant",
    "gfa",
]


@dataclass(frozen=True)
class PafHit:
    query: str
    query_length: int
    query_start: int
    query_end: int
    target: str
    target_length: int
    target_start: int
    target_end: int
    identity: float
    block_length: int
    cigar: str

    @property
    def query_coverage(self) -> float:
        return ratio(self.query_end - self.query_start, self.query_length)

    @property
    def target_coverage(self) -> float:
        return ratio(self.target_end - self.target_start, self.target_length)

    @property
    def score(self) -> float:
        return min(self.query_coverage, self.target_coverage) * self.identity


@dataclass
class PafEvidence:
    bi90: set[str]
    best: dict[str, PafHit]


@dataclass(frozen=True)
class GraphMetrics:
    kmer_windows: int
    kmer_hits: int
    transition_windows: int
    transition_hits: int
    longest_path_bases: int
    transcript_bases: int

    @property
    def measurable(self) -> bool:
        return self.kmer_windows > 0

    @property
    def kmer_fraction(self) -> float:
        return ratio(self.kmer_hits, self.kmer_windows)

    @property
    def transition_fraction(self) -> float:
        return ratio(self.transition_hits, self.transition_windows)

    @property
    def longest_path_fraction(self) -> float:
        return ratio(self.longest_path_bases, self.transcript_bases)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--truth",
        required=True,
        type=Path,
        help="truth/reference transcript FASTA; .gz is supported",
    )
    parser.add_argument(
        "--mintx-paf",
        required=True,
        type=Path,
        help="MinTx primary assembly-to-truth PAF",
    )
    parser.add_argument(
        "--sota-paf",
        required=True,
        type=Path,
        help="comparator assembly-to-truth PAF",
    )
    parser.add_argument(
        "--candidate-paf",
        required=True,
        type=Path,
        help="MinTx tier.all.fa-to-truth PAF (post-inference candidate sidecar)",
    )
    parser.add_argument(
        "--quant",
        type=Path,
        help="optional Salmon quant.sf used to restrict the comparison by TPM",
    )
    parser.add_argument(
        "--min-tpm",
        type=float,
        default=1.0,
        help="minimum TPM when --quant is supplied",
    )
    parser.add_argument(
        "--gfa",
        type=Path,
        help="optional MinTx-v2 GFA for targeted graph checks",
    )
    parser.add_argument(
        "--graph-scope",
        default=DEFAULT_GRAPH_SCOPE,
        help="reader-facing label for the supplied GFA graph surface",
    )
    parser.add_argument("-k", type=int, default=27, help="GFA graph k-mer length")
    parser.add_argument(
        "--min-identity",
        type=float,
        default=0.95,
        help="minimum PAF match identity",
    )
    parser.add_argument(
        "--full-threshold",
        type=float,
        default=0.90,
        help="minimum reciprocal query and target coverage for bi90",
    )
    parser.add_argument(
        "--min-block-bases",
        type=int,
        default=100,
        help="minimum aligned PAF block length",
    )
    parser.add_argument(
        "--out",
        required=True,
        type=Path,
        help="per-SOTA-only-transcript attribution TSV",
    )
    parser.add_argument(
        "--summary-out",
        required=True,
        type=Path,
        help="single-row comparison and attribution summary TSV",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    validate_args(parser, args)

    truth = read_fasta(args.truth)
    population, tpm = comparison_population(truth, args.quant, args.min_tpm)
    known = set(truth)
    mintx = read_paf_evidence(
        args.mintx_paf,
        known,
        min_identity=args.min_identity,
        full_threshold=args.full_threshold,
        min_block_bases=args.min_block_bases,
    )
    sota = read_paf_evidence(
        args.sota_paf,
        known,
        min_identity=args.min_identity,
        full_threshold=args.full_threshold,
        min_block_bases=args.min_block_bases,
    )
    candidates = read_paf_evidence(
        args.candidate_paf,
        known,
        min_identity=args.min_identity,
        full_threshold=args.full_threshold,
        min_block_bases=args.min_block_bases,
    )

    mintx_bi90 = mintx.bi90 & population
    sota_bi90 = sota.bi90 & population
    candidate_bi90 = candidates.bi90 & population
    target_names = sorted(sota_bi90 - mintx_bi90)
    graph_metrics = (
        inspect_primary_gfa(
            args.gfa,
            {name: truth[name] for name in target_names},
            args.k,
        )
        if args.gfa
        else {}
    )

    detail_rows = [
        build_detail_row(
            name=name,
            sequence=truth[name],
            tpm=tpm.get(name),
            mintx=mintx,
            sota=sota,
            candidates=candidates,
            graph=graph_metrics.get(name),
            graph_scope=args.graph_scope,
            full_threshold=args.full_threshold,
        )
        for name in target_names
    ]
    summary = build_summary(
        args=args,
        truth_count=len(truth),
        population_count=len(population),
        mintx_bi90=mintx_bi90,
        sota_bi90=sota_bi90,
        candidate_bi90=candidate_bi90,
        detail_rows=detail_rows,
    )
    write_tsv(args.out, DETAIL_FIELDS, detail_rows)
    write_tsv(args.summary_out, SUMMARY_FIELDS, [summary])
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if not 1 <= args.k <= 63:
        parser.error("-k must be in 1..=63")
    if not 0.0 < args.min_identity <= 1.0:
        parser.error("--min-identity must be in (0, 1]")
    if not 0.0 < args.full_threshold <= 1.0:
        parser.error("--full-threshold must be in (0, 1]")
    if args.min_block_bases <= 0:
        parser.error("--min-block-bases must be positive")
    if args.min_tpm < 0:
        parser.error("--min-tpm must be non-negative")
    if not args.graph_scope.strip() or any(
        separator in args.graph_scope for separator in "\t\r\n"
    ):
        parser.error("--graph-scope must be a non-empty single-line TSV value")


def open_text(path: Path) -> TextIO:
    return gzip.open(path, "rt") if path.suffix.lower() == ".gz" else path.open()


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = ""
    parts: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    if name in records:
                        raise ValueError(f"duplicate FASTA record: {name}")
                    records[name] = "".join(parts).upper()
                name = line[1:].split()[0]
                parts = []
            elif name:
                parts.append(line)
    if name:
        if name in records:
            raise ValueError(f"duplicate FASTA record: {name}")
        records[name] = "".join(parts).upper()
    return records


def comparison_population(
    truth: dict[str, str], quant: Path | None, min_tpm: float
) -> tuple[set[str], dict[str, float]]:
    if quant is None:
        return set(truth), {}
    values: dict[str, float] = {}
    with quant.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not {"Name", "TPM"} <= set(reader.fieldnames):
            raise ValueError(f"{quant} must contain Name and TPM columns")
        for row in reader:
            try:
                values[row["Name"]] = float(row.get("TPM", "0") or 0.0)
            except ValueError:
                values[row["Name"]] = 0.0
    return {
        name for name in truth if values.get(name, 0.0) >= min_tpm
    }, values


def read_paf_evidence(
    path: Path,
    known_targets: set[str],
    *,
    min_identity: float,
    full_threshold: float,
    min_block_bases: int,
) -> PafEvidence:
    bi90: set[str] = set()
    best: dict[str, PafHit] = {}
    with open_text(path) as handle:
        for raw in handle:
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 12 or fields[5] not in known_targets:
                continue
            try:
                block = int(fields[10])
                matches = int(fields[9])
                hit = PafHit(
                    query=fields[0],
                    query_length=int(fields[1]),
                    query_start=int(fields[2]),
                    query_end=int(fields[3]),
                    target=fields[5],
                    target_length=int(fields[6]),
                    target_start=int(fields[7]),
                    target_end=int(fields[8]),
                    identity=ratio(matches, block),
                    block_length=block,
                    cigar=paf_tag(fields[12:], "cg"),
                )
            except ValueError:
                continue
            if (
                hit.identity < min_identity
                or hit.block_length < min_block_bases
                or hit.query_length <= 0
                or hit.target_length <= 0
            ):
                continue
            previous = best.get(hit.target)
            if previous is None or hit_rank(hit) > hit_rank(previous):
                best[hit.target] = hit
            if (
                hit.target_coverage >= full_threshold
                and hit.query_coverage >= full_threshold
            ):
                bi90.add(hit.target)
    return PafEvidence(bi90=bi90, best=best)


def paf_tag(fields: Iterable[str], name: str) -> str:
    for field in fields:
        parts = field.split(":", 2)
        if len(parts) == 3 and parts[0] == name:
            return parts[2]
    return ""


def hit_rank(hit: PafHit) -> tuple[float, float, float, float, int]:
    return (
        hit.score,
        min(hit.query_coverage, hit.target_coverage),
        hit.target_coverage,
        hit.identity,
        hit.block_length,
    )


def canonical_windows(sequence: str, k: int) -> Iterator[tuple[int, int]]:
    if k <= 0:
        return
    mask = (1 << (2 * k)) - 1
    high_shift = 2 * (k - 1)
    forward = 0
    reverse = 0
    valid = 0
    for offset, base in enumerate(sequence.upper()):
        code = BASE_CODES.get(base)
        if code is None:
            forward = 0
            reverse = 0
            valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << high_shift)
        valid += 1
        if valid >= k:
            yield offset - k + 1, min(forward, reverse)


def inspect_primary_gfa(
    path: Path, targets: dict[str, str], k: int
) -> dict[str, GraphMetrics]:
    required_kmers = {
        value
        for sequence in targets.values()
        for _, value in canonical_windows(sequence, k)
    }
    required_transitions = {
        value
        for sequence in targets.values()
        for _, value in canonical_windows(sequence, k + 1)
    }
    found_kmers: set[int] = set()
    found_transitions: set[int] = set()
    with open_text(path) as handle:
        for raw in handle:
            if not raw.startswith("S\t"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) < 3 or fields[2] == "*":
                continue
            sequence = fields[2].upper()
            for _, value in canonical_windows(sequence, k):
                if value in required_kmers:
                    found_kmers.add(value)
            for _, value in canonical_windows(sequence, k + 1):
                if value in required_transitions:
                    found_transitions.add(value)
            if (
                len(found_kmers) == len(required_kmers)
                and len(found_transitions) == len(required_transitions)
            ):
                break
    return {
        name: graph_metrics_for_sequence(
            sequence,
            k,
            found_kmers,
            found_transitions,
        )
        for name, sequence in targets.items()
    }


def graph_metrics_for_sequence(
    sequence: str,
    k: int,
    found_kmers: set[int],
    found_transitions: set[int],
) -> GraphMetrics:
    kmer_values = list(canonical_windows(sequence, k))
    transition_values = list(canonical_windows(sequence, k + 1))
    kmer_hits = sum(value in found_kmers for _, value in kmer_values)
    transition_hits = sum(value in found_transitions for _, value in transition_values)

    transition_presence = [False] * max(0, len(sequence) - k)
    for offset, value in transition_values:
        transition_presence[offset] = value in found_transitions
    longest_transition_run = longest_true_run(transition_presence)
    longest_path_bases = (
        longest_transition_run + k
        if longest_transition_run
        else (k if kmer_hits else 0)
    )
    longest_path_bases = min(len(sequence), longest_path_bases)
    return GraphMetrics(
        kmer_windows=len(kmer_values),
        kmer_hits=kmer_hits,
        transition_windows=len(transition_values),
        transition_hits=transition_hits,
        longest_path_bases=longest_path_bases,
        transcript_bases=len(sequence),
    )


def longest_true_run(values: Iterable[bool]) -> int:
    longest = 0
    current = 0
    for value in values:
        if value:
            current += 1
            longest = max(longest, current)
        else:
            current = 0
    return longest


def build_detail_row(
    *,
    name: str,
    sequence: str,
    tpm: float | None,
    mintx: PafEvidence,
    sota: PafEvidence,
    candidates: PafEvidence,
    graph: GraphMetrics | None,
    graph_scope: str,
    full_threshold: float,
) -> dict[str, object]:
    candidate_complete = name in candidates.bi90
    if candidate_complete:
        stage_failure = "candidate_present_selection_absent"
    elif graph is None or not graph.measurable:
        stage_failure = "graph_unmeasured"
    elif graph.longest_path_fraction >= full_threshold:
        stage_failure = "path_present_candidate_absent"
    elif graph.kmer_fraction >= full_threshold:
        stage_failure = "graph_disconnected"
    else:
        stage_failure = "graph_absent"

    geometry_source, best = best_geometry_hit(name, candidates, mintx)
    geometry = classify_geometry(best, name in candidates.bi90, full_threshold)
    internal_gap = internal_target_gap_bases(best.cigar) if best else 0
    graph_values = graph_columns(graph, full_threshold)
    return {
        "transcript": name,
        "length": len(sequence),
        "tpm": "" if tpm is None else format_float(tpm),
        "mintx_bi90": int(name in mintx.bi90),
        "sota_bi90": int(name in sota.bi90),
        "candidate_bi90": int(candidate_complete),
        "stage_failure": stage_failure,
        "geometry": geometry,
        "geometry_source": geometry_source,
        "best_target_coverage": format_float(best.target_coverage) if best else "",
        "best_query_coverage": format_float(best.query_coverage) if best else "",
        "best_identity": format_float(best.identity) if best else "",
        "best_query": best.query if best else "",
        "left_terminal_gap_bases": best.target_start if best else "",
        "right_terminal_gap_bases": (
            best.target_length - best.target_end if best else ""
        ),
        "internal_target_gap_bases": internal_gap if best else "",
        **graph_values,
        "identifiability": "unknown",
        "candidate_pool": CANDIDATE_POOL,
        "graph_scope": graph_scope,
    }


def best_geometry_hit(
    name: str, candidates: PafEvidence, mintx: PafEvidence
) -> tuple[str, PafHit | None]:
    candidate = candidates.best.get(name)
    mintx_hit = mintx.best.get(name)
    if candidate is not None and (
        mintx_hit is None or hit_rank(candidate) >= hit_rank(mintx_hit)
    ):
        return "candidate", candidate
    if mintx_hit is not None:
        return "mintx", mintx_hit
    return "", None


def classify_geometry(
    hit: PafHit | None, candidate_complete: bool, full_threshold: float
) -> str:
    if candidate_complete:
        return "candidate_complete"
    if hit is None:
        return "no_hit"
    if hit.target_coverage >= full_threshold and hit.query_coverage < full_threshold:
        return "overextended_or_fused"
    terminal_gap = hit.target_start + hit.target_length - hit.target_end
    internal_gap = internal_target_gap_bases(hit.cigar)
    if terminal_gap > 0 and internal_gap > 0:
        return "mixed"
    if internal_gap > 0:
        return "internal_deficit"
    if terminal_gap > 0:
        return "terminal_deficit"
    return "alignment_or_reciprocal_deficit"


def internal_target_gap_bases(cigar: str) -> int:
    return sum(
        int(length)
        for length, operation in CIGAR_RE.findall(cigar)
        if operation in {"D", "N"}
    )


def graph_columns(
    graph: GraphMetrics | None, full_threshold: float
) -> dict[str, object]:
    if graph is None:
        return {
            "graph_kmer_windows": "",
            "graph_kmer_hits": "",
            "graph_kmer_fraction": "",
            "graph_transition_windows": "",
            "graph_transition_hits": "",
            "graph_transition_fraction": "",
            "graph_longest_path_bases": "",
            "graph_longest_path_fraction": "",
            "graph_path_full": "",
        }
    return {
        "graph_kmer_windows": graph.kmer_windows,
        "graph_kmer_hits": graph.kmer_hits,
        "graph_kmer_fraction": format_float(graph.kmer_fraction),
        "graph_transition_windows": graph.transition_windows,
        "graph_transition_hits": graph.transition_hits,
        "graph_transition_fraction": format_float(graph.transition_fraction),
        "graph_longest_path_bases": graph.longest_path_bases,
        "graph_longest_path_fraction": format_float(graph.longest_path_fraction),
        "graph_path_full": int(graph.longest_path_fraction >= full_threshold),
    }


def build_summary(
    *,
    args: argparse.Namespace,
    truth_count: int,
    population_count: int,
    mintx_bi90: set[str],
    sota_bi90: set[str],
    candidate_bi90: set[str],
    detail_rows: list[dict[str, object]],
) -> dict[str, object]:
    intersection = mintx_bi90 & sota_bi90
    sota_only = sota_bi90 - mintx_bi90
    mintx_only = mintx_bi90 - sota_bi90
    stage_counts: dict[str, int] = {}
    for row in detail_rows:
        stage = str(row["stage_failure"])
        stage_counts[stage] = stage_counts.get(stage, 0) + 1
    return {
        "truth_transcripts": truth_count,
        "population_transcripts": population_count,
        "mintx_bi90": len(mintx_bi90),
        "sota_bi90": len(sota_bi90),
        "candidate_bi90": len(candidate_bi90),
        "intersection": len(intersection),
        "sota_only": len(sota_only),
        "mintx_only": len(mintx_only),
        "net_gap": len(sota_bi90) - len(mintx_bi90),
        "sota_only_candidate_bi90": len(sota_only & candidate_bi90),
        "stage_candidate_present_selection_absent": stage_counts.get(
            "candidate_present_selection_absent", 0
        ),
        "stage_path_present_candidate_absent": stage_counts.get(
            "path_present_candidate_absent", 0
        ),
        "stage_graph_disconnected": stage_counts.get("graph_disconnected", 0),
        "stage_graph_absent": stage_counts.get("graph_absent", 0),
        "stage_graph_unmeasured": stage_counts.get("graph_unmeasured", 0),
        "candidate_pool": CANDIDATE_POOL,
        "graph_scope": args.graph_scope,
        "identifiability_scope": IDENTIFIABILITY_SCOPE,
        "limitations": (
            f"candidate_pool={CANDIDATE_POOL};"
            f"graph_scope={args.graph_scope};"
            f"identifiability={IDENTIFIABILITY_SCOPE}"
        ),
        "k": args.k,
        "min_identity": format_float(args.min_identity),
        "full_threshold": format_float(args.full_threshold),
        "min_block_bases": args.min_block_bases,
        "truth": str(args.truth),
        "mintx_paf": str(args.mintx_paf),
        "sota_paf": str(args.sota_paf),
        "candidate_paf": str(args.candidate_paf),
        "quant": str(args.quant) if args.quant else "",
        "gfa": str(args.gfa) if args.gfa else "",
    }


def write_tsv(
    path: Path, fields: list[str], rows: Iterable[dict[str, object]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
