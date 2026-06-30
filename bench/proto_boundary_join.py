#!/usr/bin/env python3
"""Prototype truth-free unitig-boundary prefix/suffix joins.

The candidate generator is intentionally conservative and diagnostic-only. It
maps component-path record unitigs back onto each record sequence, enumerates
prefix/suffix cuts at those unitig boundaries, trims any short exact
suffix-prefix overlap, and keeps candidates whose unitig path has strong
component-normalized pair-link consistency. Truth, when provided, is used only
to label candidate rows.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


BASES = {"A", "C", "G", "T"}
UNITIG_RE = re.compile(r"MinTx_u\d+")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, help="MinTx component-path FASTA")
    parser.add_argument("--components", required=True, help="MinTx components TSV")
    parser.add_argument(
        "--unitigs",
        required=True,
        help="MinTx unitig FASTA with internal unitigs retained, e.g. a -l 0 diagnostic run",
    )
    parser.add_argument("--pair-links", required=True, help="MinTx pair-link TSV")
    parser.add_argument("--out", required=True, help="candidate detail TSV")
    parser.add_argument("--truth", help="optional truth FASTA for labels")
    parser.add_argument("--summary", help="optional summary TSV")
    parser.add_argument("--fasta", help="optional candidate FASTA")
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--min-prefix-bases", type=int, default=200)
    parser.add_argument("--min-suffix-bases", type=int, default=120)
    parser.add_argument("--min-output-bases", type=int, default=500)
    parser.add_argument("--max-output-bases", type=int, default=1800)
    parser.add_argument("--max-exact-overlap", type=int, default=80)
    parser.add_argument("--boundary-slop", type=int, default=0)
    parser.add_argument("--pair-prefilter-fraction", type=float, default=0.95)
    parser.add_argument("--min-pair-consistency-fraction", type=float, default=1.05)
    parser.add_argument("--min-long-pair-fraction", type=float, default=1.10)
    parser.add_argument("--min-cross-pair-support-max", type=int, default=100)
    parser.add_argument("--kmer-metrics", action="store_true")
    parser.add_argument("--left-reads", help="optional left/single FASTQ for cut-local support")
    parser.add_argument("--right-reads", help="optional right paired FASTQ for cut-local support")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("--abundance-fit", action="store_true")
    parser.add_argument("--anchor-bases", type=int, default=160)
    parser.add_argument("--max-marker-records", type=int, default=8)
    parser.add_argument("--min-fragment-support", type=int, default=0)
    parser.add_argument("--rank-by-fragment-support", action="store_true")
    parser.add_argument("--max-candidates-per-pair", type=int, default=8)
    parser.add_argument("--max-candidates-per-component", type=int, default=16)
    parser.add_argument("--max-total", type=int, default=512)
    args = parser.parse_args()

    records = parse_records(Path(args.assembly))
    component_stats, unitig_components = parse_components(Path(args.components))
    unitig_seq = dict(read_fasta(Path(args.unitigs), split_name=True))
    pair_links = parse_pair_links(Path(args.pair_links))
    truth = dict(read_fasta(Path(args.truth), split_name=True)) if args.truth else None
    record_kmer_counts = count_record_kmers(records, args.k)
    existing_sequences = [record.seq for record in records]

    by_component: dict[str, list[Record]] = defaultdict(list)
    for record in records:
        record.component = assign_component(record, unitig_components)
        record.coords = map_unitigs_to_record(record, unitig_seq, args.k)
        record.cutpoints = record_cutpoints(record, args.boundary_slop)
        if record.component is not None:
            by_component[record.component].append(record)

    component_pair_medians, component_long_medians = component_pair_medians_for(
        by_component,
        pair_links,
    )
    candidates = []
    stats: dict[str, int] = defaultdict(int)
    duplicate_candidates = 0
    seen = set()

    for component, component_records in by_component.items():
        component_candidates = []
        for left in component_records:
            for right in component_records:
                if left.name == right.name:
                    continue
                pair_median = component_pair_medians.get(component, 0.0)
                long_median = component_long_medians.get(component, 0.0)
                full_unitigs = collapse_adjacent_duplicates(left.unitigs + right.unitigs)
                full_pair_rate = pair_consistency_rate(full_unitigs, pair_links)
                full_long_rate = long_pair_rate(full_unitigs, pair_links)
                full_pair_fraction = safe_fraction(
                    full_pair_rate,
                    pair_median,
                )
                full_long_fraction = safe_fraction(full_long_rate, long_median)
                full_cross = cross_pair_metrics(left.unitigs, right.unitigs, pair_links)
                if full_pair_fraction < args.pair_prefilter_fraction:
                    stats["record_pair_filtered_candidates"] += 1
                    continue
                if (
                    full_pair_fraction < args.min_pair_consistency_fraction
                    or full_long_fraction < args.min_long_pair_fraction
                    or int(full_cross["support_max"]) < args.min_cross_pair_support_max
                ):
                    stats["record_pair_filtered_candidates"] += 1
                    continue
                for candidate in collect_pair_candidates(
                    left,
                    right,
                    component_stats.get(component, {}),
                    pair_links,
                    pair_median,
                    long_median,
                    full_cross,
                    full_pair_rate,
                    full_long_rate,
                    record_kmer_counts,
                    existing_sequences,
                    args,
                    stats,
                ):
                    if candidate.seq in seen:
                        duplicate_candidates += 1
                        continue
                    seen.add(candidate.seq)
                    component_candidates.append(candidate)
        component_candidates.sort(key=candidate_rank, reverse=True)
        candidates.extend(component_candidates[: args.max_candidates_per_component])

    candidates.sort(key=candidate_rank, reverse=True)
    candidates = candidates[: args.max_total]
    if args.left_reads:
        collect_fragment_support(candidates, record_kmer_counts, args)
    if args.min_fragment_support > 0:
        candidates = [
            candidate
            for candidate in candidates
            if candidate.fragment_support >= args.min_fragment_support
        ]
    if args.rank_by_fragment_support:
        candidates.sort(key=fragment_candidate_rank, reverse=True)
    if args.abundance_fit:
        annotate_abundance_fit(candidates, by_component, parse_unitig_coverages(Path(args.unitigs)))
    annotate_truth(candidates, truth)
    write_details(Path(args.out), candidates)
    if args.fasta:
        write_fasta(Path(args.fasta), candidates)
    if args.summary:
        write_summary(
            Path(args.summary),
            candidates,
            stats["raw_cut_candidates"],
            stats["record_pair_filtered_candidates"],
            stats["length_filtered_candidates"],
            stats["pair_filtered_candidates"],
            stats["assembly_contained_candidates"],
            duplicate_candidates,
            by_component,
            truth is not None,
        )
    return 0


class Record:
    def __init__(self, header: str, seq: str):
        self.header = header
        self.name = header.split()[0]
        self.seq = seq
        self.unitigs = UNITIG_RE.findall(header)
        self.component: str | None = None
        self.coords: list[UnitigCoord] = []
        self.cutpoints: list[int] = []
        self.graph_fill_edges = int_field(header, "graph_fill_edges")
        self.min_bridge_support = int_field(header, "min_bridge_support")
        self.bridge_support_sum = int_field(header, "bridge_support_sum")
        self.component_anchor_parts = int_field(header, "component_anchor_parts")
        self.mean_cov = float_field(header, "mean_cov")


class UnitigCoord:
    def __init__(self, name: str, start: int, end: int, orient: str):
        self.name = name
        self.start = start
        self.end = end
        self.orient = orient


class Candidate:
    def __init__(
        self,
        seq: str,
        component: str,
        component_stats: dict[str, str],
        left: Record,
        right: Record,
        left_cut: int,
        right_start: int,
        overlap: int,
        unitigs: list[str],
        cross: dict[str, int | float],
        pair_consistency: float,
        long_pair: float,
        pair_median: float,
        long_median: float,
        distinct_kmers: int,
        novel_kmers: int,
        singleton_kmers: int,
        existing_kmer_fraction: float,
    ):
        self.seq = seq
        self.component = component
        self.component_stats = component_stats
        self.left = left
        self.right = right
        self.left_cut = left_cut
        self.right_start = right_start
        self.overlap = overlap
        self.unitigs = unitigs
        self.cross_pair_links = int(cross["links"])
        self.cross_pair_support_sum = int(cross["support_sum"])
        self.cross_pair_support_max = int(cross["support_max"])
        self.cross_pair_support_rate = float(cross["support_rate"])
        self.pair_consistency_rate = pair_consistency
        self.long_pair_rate = long_pair
        self.component_pair_consistency_median = pair_median
        self.component_long_pair_rate_median = long_median
        self.pair_consistency_fraction = safe_fraction(pair_consistency, pair_median)
        self.long_pair_rate_fraction = safe_fraction(long_pair, long_median)
        self.join_novel_kmers = 0
        self.distinct_kmers = distinct_kmers
        self.novel_record_kmers = novel_kmers
        self.singleton_record_kmers = singleton_kmers
        self.existing_kmer_fraction = existing_kmer_fraction
        self.fragment_support = 0
        self.single_read_support = 0
        self.left_marker_count = 0
        self.right_marker_count = 0
        self.abundance_baseline_error = 0.0
        self.abundance_candidate_error = 0.0
        self.abundance_fit_improvement_fraction = 0.0
        self.abundance_candidate = 0.0
        self.abundance_candidate_fraction = 0.0
        self.abundance_local_baseline_error = 0.0
        self.abundance_local_candidate_error = 0.0
        self.abundance_local_fit_improvement_fraction = 0.0
        self.abundance_local_candidate = 0.0
        self.abundance_local_candidate_fraction = 0.0
        self.truth_status = "unknown"
        self.truth_hits = []
        self.target_relation = "unknown"

    @property
    def name(self) -> str:
        return (
            f"boundary_join:{self.component}:{self.left.name}:{self.right.name}:"
            f"lc={self.left_cut}:rs={self.right_start}:ov={self.overlap}"
        )


def collect_pair_candidates(
    left: Record,
    right: Record,
    component_stats: dict[str, str],
    pair_links: dict[tuple[str, str], int],
    pair_median: float,
    long_median: float,
    full_cross: dict[str, int | float],
    full_pair_rate: float,
    full_long_rate: float,
    record_kmer_counts: dict[str, int],
    existing_sequences: list[str],
    args: argparse.Namespace,
    stats: dict[str, int],
) -> list[Candidate]:
    if left.component is None or left.component != right.component:
        return []
    if left.component_anchor_parts == 0 or right.component_anchor_parts == 0:
        return []
    pending = []
    for left_cut in left.cutpoints:
        prefix_bases = left_cut
        if prefix_bases < args.min_prefix_bases:
            continue
        left_prefix_unitigs = unitigs_before_cut(left, left_cut)
        if not left_prefix_unitigs:
            continue
        for right_start in right.cutpoints:
            suffix_bases = len(right.seq) - right_start
            if suffix_bases < args.min_suffix_bases:
                continue
            right_suffix_unitigs = unitigs_after_cut(right, right_start)
            if not right_suffix_unitigs:
                continue
            stats["raw_cut_candidates"] += 1
            if left.name == right.name and right_start <= left_cut:
                continue
            unitigs = collapse_adjacent_duplicates(left_prefix_unitigs + right_suffix_unitigs)
            if len(unitigs) < 2:
                continue
            overlap = suffix_prefix_overlap_capped(
                left.seq[:left_cut],
                right.seq[right_start:],
                args.max_exact_overlap,
            )
            right_join_start = right_start + overlap
            seq = left.seq[:left_cut] + right.seq[right_join_start:]
            if len(seq) < args.min_output_bases or (
                args.max_output_bases > 0 and len(seq) > args.max_output_bases
            ):
                stats["length_filtered_candidates"] += 1
                continue
            join_novel = crossing_novel_kmers(
                left.seq,
                left_cut,
                right.seq,
                right_join_start,
                record_kmer_counts,
                args.k,
            )
            pending.append(
                (join_novel, len(seq), -overlap, left_cut, right_start, overlap, seq, unitigs)
            )
    pending.sort()
    if args.max_candidates_per_pair > 0:
        pending = pending[: args.max_candidates_per_pair]

    candidates = []
    for join_novel, _seq_len, _neg_overlap, left_cut, right_start, overlap, seq, unitigs in pending:
        if contained_in_any(seq, existing_sequences):
            stats["assembly_contained_candidates"] += 1
            continue
        if args.kmer_metrics:
            distinct, novel, singleton, existing_fraction = kmer_metrics(
                seq,
                record_kmer_counts,
                args.k,
            )
        else:
            distinct, novel, singleton, existing_fraction = 0, 0, 0, 0.0
        candidate = Candidate(
            seq,
            left.component,
            component_stats,
            left,
            right,
            left_cut,
            right_start,
            overlap,
            unitigs,
            full_cross,
            full_pair_rate,
            full_long_rate,
            pair_median,
            long_median,
            distinct,
            novel,
            singleton,
            existing_fraction,
        )
        candidate.join_novel_kmers = join_novel
        candidates.append(candidate)
    return candidates


def candidate_rank(candidate: Candidate) -> tuple[float, float, int, int, int, int, int]:
    return (
        candidate.pair_consistency_fraction,
        candidate.long_pair_rate_fraction,
        candidate.cross_pair_support_max,
        candidate.cross_pair_support_sum,
        -candidate.join_novel_kmers,
        -len(candidate.seq),
        candidate.left_cut,
    )


def fragment_candidate_rank(candidate: Candidate) -> tuple[int, int, float, float, int, int, int]:
    return (
        candidate.fragment_support,
        candidate.single_read_support,
        candidate.pair_consistency_fraction,
        candidate.long_pair_rate_fraction,
        -candidate.join_novel_kmers,
        -len(candidate.seq),
        candidate.left_cut,
    )


class UnitigCoverage:
    def __init__(self, mean_cov: float, kmers: int):
        self.mean_cov = mean_cov
        self.kmers = max(1, kmers)


class ComponentFit:
    def __init__(
        self,
        unitig_index: dict[str, int],
        observed: list[float],
        weights: list[float],
        columns: list[dict[int, float]],
        abundances: list[float],
        error: float,
    ):
        self.unitig_index = unitig_index
        self.observed = observed
        self.weights = weights
        self.columns = columns
        self.abundances = abundances
        self.error = error
        self.median_abundance = median_positive(abundances)


def parse_unitig_coverages(path: Path) -> dict[str, UnitigCoverage]:
    coverages = {}
    for header, _seq in read_fasta(path, split_name=False):
        name = header.split()[0]
        coverages[name] = UnitigCoverage(
            float_field(header, "mean_cov"),
            int_field(header, "kmers"),
        )
    return coverages


def annotate_abundance_fit(
    candidates: list[Candidate],
    by_component: dict[str, list[Record]],
    unitig_coverages: dict[str, UnitigCoverage],
) -> None:
    fits = {
        component: component_abundance_fit(records, unitig_coverages)
        for component, records in by_component.items()
    }
    local_fits: dict[tuple[str, tuple[str, str], tuple[str, ...]], ComponentFit | None] = {}
    for candidate in candidates:
        fit = fits.get(candidate.component)
        if fit is not None and fit.columns:
            candidate_column = unitig_column(candidate.unitigs, fit.unitig_index)
            if candidate_column:
                abundances, error = fit_nnls(
                    fit.columns + [candidate_column],
                    fit.observed,
                    fit.weights,
                    fit.abundances + [0.0],
                )
                candidate.abundance_baseline_error = fit.error
                candidate.abundance_candidate_error = error
                if fit.error > 1e-9:
                    candidate.abundance_fit_improvement_fraction = max(
                        0.0,
                        (fit.error - error) / fit.error,
                    )
                candidate.abundance_candidate = abundances[-1] if abundances else 0.0
                candidate.abundance_candidate_fraction = safe_fraction(
                    candidate.abundance_candidate,
                    fit.median_abundance,
                )

        excluded = tuple(sorted([candidate.left.name, candidate.right.name]))
        extra_unitigs = tuple(sorted(set(candidate.unitigs)))
        local_key = (candidate.component, excluded, extra_unitigs)
        if local_key not in local_fits:
            local_records = [
                record
                for record in by_component.get(candidate.component, [])
                if record.name not in excluded
            ]
            local_fits[local_key] = component_abundance_fit(
                local_records,
                unitig_coverages,
                extra_unitigs=set(candidate.unitigs),
            )
        local_fit = local_fits[local_key]
        if local_fit is None or not local_fit.columns:
            continue
        local_candidate_column = unitig_column(candidate.unitigs, local_fit.unitig_index)
        if not local_candidate_column:
            continue
        local_abundances, local_error = fit_nnls(
            local_fit.columns + [local_candidate_column],
            local_fit.observed,
            local_fit.weights,
            local_fit.abundances + [0.0],
        )
        candidate.abundance_local_baseline_error = local_fit.error
        candidate.abundance_local_candidate_error = local_error
        if local_fit.error > 1e-9:
            candidate.abundance_local_fit_improvement_fraction = max(
                0.0,
                (local_fit.error - local_error) / local_fit.error,
            )
        candidate.abundance_local_candidate = local_abundances[-1] if local_abundances else 0.0
        candidate.abundance_local_candidate_fraction = safe_fraction(
            candidate.abundance_local_candidate,
            local_fit.median_abundance,
        )


def component_abundance_fit(
    records: list[Record],
    unitig_coverages: dict[str, UnitigCoverage],
    extra_unitigs: set[str] | None = None,
) -> ComponentFit | None:
    unitig_names = {
        unitig
        for record in records
        for unitig in record.unitigs
        if unitig in unitig_coverages
    }
    if extra_unitigs is not None:
        unitig_names.update(unitig for unitig in extra_unitigs if unitig in unitig_coverages)
    unitig_names = sorted(unitig_names)
    if not unitig_names:
        return None
    unitig_index = {unitig: idx for idx, unitig in enumerate(unitig_names)}
    observed = [unitig_coverages[unitig].mean_cov for unitig in unitig_names]
    weights = [float(unitig_coverages[unitig].kmers) for unitig in unitig_names]
    columns = [
        column
        for column in (unitig_column(record.unitigs, unitig_index) for record in records)
        if column
    ]
    abundances, error = fit_nnls(columns, observed, weights)
    return ComponentFit(unitig_index, observed, weights, columns, abundances, error)


def unitig_column(unitigs: list[str], unitig_index: dict[str, int]) -> dict[int, float]:
    column: dict[int, float] = defaultdict(float)
    for unitig in unitigs:
        idx = unitig_index.get(unitig)
        if idx is not None:
            column[idx] += 1.0
    return dict(column)


def fit_nnls(
    columns: list[dict[int, float]],
    observed: list[float],
    weights: list[float],
    init: list[float] | None = None,
    iterations: int = 80,
) -> tuple[list[float], float]:
    if not columns:
        return [], weighted_sse(observed, weights, [0.0] * len(observed))
    abundances = [0.0] * len(columns)
    if init is not None:
        for idx, value in enumerate(init[: len(columns)]):
            abundances[idx] = max(0.0, value)
    predicted = [0.0] * len(observed)
    for abundance, column in zip(abundances, columns):
        if abundance == 0.0:
            continue
        for idx, coeff in column.items():
            predicted[idx] += coeff * abundance

    denominators = [
        sum(weights[idx] * coeff * coeff for idx, coeff in column.items())
        for column in columns
    ]
    for _ in range(iterations):
        max_delta = 0.0
        for col_idx, column in enumerate(columns):
            denom = denominators[col_idx]
            if denom <= 0.0:
                continue
            current = abundances[col_idx]
            numerator = 0.0
            for idx, coeff in column.items():
                without_current = observed[idx] - predicted[idx] + coeff * current
                numerator += weights[idx] * coeff * without_current
            next_value = max(0.0, numerator / denom)
            delta = next_value - current
            if abs(delta) <= 1e-9:
                continue
            abundances[col_idx] = next_value
            max_delta = max(max_delta, abs(delta))
            for idx, coeff in column.items():
                predicted[idx] += coeff * delta
        if max_delta < 1e-6:
            break
    return abundances, weighted_sse(observed, weights, predicted)


def weighted_sse(observed: list[float], weights: list[float], predicted: list[float]) -> float:
    total_weight = sum(weights)
    if total_weight <= 0.0:
        return 0.0
    return (
        sum(
            weight * (obs - pred) * (obs - pred)
            for obs, weight, pred in zip(observed, weights, predicted)
        )
        / total_weight
    )


def parse_records(path: Path) -> list[Record]:
    return [Record(header, seq) for header, seq in read_fasta(path, split_name=False)]


def read_fasta(path: Path, split_name: bool) -> list[tuple[str, str]]:
    records = []
    name = None
    seq: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq).upper()))
                name = line[1:].split()[0] if split_name else line[1:]
                seq = []
            elif name is not None:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq).upper()))
    return records


def parse_components(path: Path) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    components = {}
    unitig_components = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            component = row["component"]
            components[component] = row
            for unitig in row["unitig_ids"].split(","):
                if unitig:
                    unitig_components[unitig] = component
    return components, unitig_components


def assign_component(record: Record, unitig_components: dict[str, str]) -> str | None:
    counts: dict[str, int] = defaultdict(int)
    for unitig in record.unitigs:
        component = unitig_components.get(unitig)
        if component is not None:
            counts[component] += 1
    if not counts:
        return None
    return max(counts.items(), key=lambda item: (item[1], item[0]))[0]


def map_unitigs_to_record(
    record: Record,
    unitig_seq: dict[str, str],
    k: int,
) -> list[UnitigCoord]:
    coords = []
    expected = 0
    for name in record.unitigs:
        seq = unitig_seq.get(name)
        start, end, orient = find_unitig_near(record.seq, seq, expected)
        coords.append(UnitigCoord(name, start, end, orient))
        if end >= 0:
            expected = max(0, end - k)
    return coords


def find_unitig_near(record_seq: str, unitig_seq: str | None, expected: int) -> tuple[int, int, str]:
    if not unitig_seq:
        return -1, -1, "?"
    candidates = []
    for orient, seq in [("+", unitig_seq), ("-", revcomp(unitig_seq))]:
        lower = max(0, expected - 200)
        upper = expected + 500
        pos = record_seq.find(seq, lower)
        while pos != -1 and pos <= upper:
            candidates.append((abs(pos - expected), pos, orient, len(seq)))
            pos = record_seq.find(seq, pos + 1)
        pos = record_seq.find(seq)
        if pos != -1:
            candidates.append((abs(pos - expected), pos, orient, len(seq)))
    if not candidates:
        return -1, -1, "?"
    _, start, orient, length = min(candidates)
    return start, start + length, orient


def record_cutpoints(record: Record, slop: int) -> list[int]:
    bases = {0, len(record.seq)}
    for coord in record.coords:
        if coord.start >= 0:
            bases.add(coord.start)
        if coord.end >= 0:
            bases.add(coord.end)
    cutpoints = set()
    for point in bases:
        for delta in range(-slop, slop + 1):
            cut = point + delta
            if 0 <= cut <= len(record.seq):
                cutpoints.add(cut)
    return sorted(cutpoints)


def unitigs_before_cut(record: Record, cut: int) -> list[str]:
    return [
        coord.name
        for coord in record.coords
        if coord.start >= 0 and coord.start < cut and coord.end <= cut + 5
    ]


def unitigs_after_cut(record: Record, cut: int) -> list[str]:
    return [
        coord.name
        for coord in record.coords
        if coord.end >= 0 and coord.end > cut and coord.start >= cut - 5
    ]


def collapse_adjacent_duplicates(unitigs: list[str]) -> list[str]:
    out = []
    for unitig in unitigs:
        if not out or out[-1] != unitig:
            out.append(unitig)
    return out


def parse_pair_links(path: Path) -> dict[tuple[str, str], int]:
    links: dict[tuple[str, str], int] = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            links[(row["from_unitig"], row["to_unitig"])] = int(row.get("pair_support", "0") or 0)
    return links


def component_pair_medians_for(
    by_component: dict[str, list[Record]],
    pair_links: dict[tuple[str, str], int],
) -> tuple[dict[str, float], dict[str, float]]:
    pair_medians = {}
    long_medians = {}
    for component, records in by_component.items():
        pair_medians[component] = median_positive(
            [pair_consistency_rate(record.unitigs, pair_links) for record in records]
        )
        long_medians[component] = median_positive(
            [long_pair_rate(record.unitigs, pair_links) for record in records]
        )
    return pair_medians, long_medians


def cross_pair_metrics(
    left_unitigs: list[str],
    right_unitigs: list[str],
    pair_links: dict[tuple[str, str], int],
) -> dict[str, int | float]:
    left_window = left_unitigs[-64:]
    right_window = right_unitigs[:64]
    links = 0
    support_sum = 0
    support_max = 0
    for left in left_window:
        for right in right_window:
            support = pair_links.get((left, right), 0)
            if support > 0:
                links += 1
                support_sum += support
                support_max = max(support_max, support)
    pairs = max(1, len(left_window) * len(right_window))
    return {
        "links": links,
        "support_sum": support_sum,
        "support_max": support_max,
        "support_rate": support_sum / pairs,
    }


def pair_consistency_rate(unitigs: list[str], pair_links: dict[tuple[str, str], int]) -> float:
    edges = max(1, len(unitigs) - 1)
    support = 0
    for idx, from_unitig in enumerate(unitigs):
        for to_unitig in unitigs[idx + 1 : min(idx + 65, len(unitigs))]:
            support += pair_links.get((from_unitig, to_unitig), 0)
    return support / edges


def long_pair_rate(unitigs: list[str], pair_links: dict[tuple[str, str], int]) -> float:
    edges = max(1, len(unitigs) - 1)
    support = 0
    for idx, from_unitig in enumerate(unitigs):
        for to_unitig in unitigs[idx + 9 : min(idx + 65, len(unitigs))]:
            support += pair_links.get((from_unitig, to_unitig), 0)
    return support / edges


def count_record_kmers(records: list[Record], k: int) -> dict[str, int]:
    counts: dict[str, int] = defaultdict(int)
    for record in records:
        seen = {canonical_kmer(kmer) for kmer in iter_kmers(record.seq, k)}
        for kmer in seen:
            counts[kmer] += 1
    return counts


def kmer_metrics(
    seq: str,
    record_kmer_counts: dict[str, int],
    k: int,
) -> tuple[int, int, int, float]:
    kmers = {canonical_kmer(kmer) for kmer in iter_kmers(seq, k)}
    distinct = len(kmers)
    novel = sum(1 for kmer in kmers if record_kmer_counts.get(kmer, 0) == 0)
    singleton = sum(1 for kmer in kmers if record_kmer_counts.get(kmer, 0) == 1)
    existing_fraction = (distinct - novel) / distinct if distinct else 0.0
    return distinct, novel, singleton, existing_fraction


def crossing_novel_kmers(
    left_seq: str,
    left_cut: int,
    right_seq: str,
    right_start: int,
    record_kmer_counts: dict[str, int],
    k: int,
) -> int:
    if k <= 1:
        return 0
    left_context = left_seq[max(0, left_cut - k + 1) : left_cut]
    right_context = right_seq[right_start : min(len(right_seq), right_start + k - 1)]
    context = left_context + right_context
    if len(context) < k:
        return 0
    left_len = len(left_context)
    novel = 0
    seen = set()
    for idx, kmer in enumerate(iter_kmers(context, k)):
        if idx >= left_len or idx + k <= left_len:
            continue
        canonical = canonical_kmer(kmer)
        if canonical in seen:
            continue
        seen.add(canonical)
        if record_kmer_counts.get(canonical, 0) == 0:
            novel += 1
    return novel


def collect_fragment_support(
    candidates: list[Candidate],
    record_kmer_counts: dict[str, int],
    args: argparse.Namespace,
) -> None:
    marker_to_left: dict[str, list[int]] = defaultdict(list)
    marker_to_right: dict[str, list[int]] = defaultdict(list)
    for idx, candidate in enumerate(candidates):
        left_markers = candidate_left_markers(candidate, args.k, args.anchor_bases)
        right_markers = candidate_right_markers(candidate, args.k, args.anchor_bases)
        left_markers = filter_markers(
            left_markers,
            record_kmer_counts,
            args.max_marker_records,
        )
        right_markers = filter_markers(
            right_markers,
            record_kmer_counts,
            args.max_marker_records,
        )
        candidate.left_marker_count = len(left_markers)
        candidate.right_marker_count = len(right_markers)
        for marker in left_markers:
            marker_to_left[marker].append(idx)
        for marker in right_markers:
            marker_to_right[marker].append(idx)

    if not marker_to_left or not marker_to_right:
        return

    right_path = Path(args.right_reads) if args.right_reads else None
    for left_read, right_read in iter_read_pairs(Path(args.left_reads), right_path):
        if args.revcomp_right and right_read is not None:
            right_read = revcomp(right_read)
        left_hits = set()
        right_hits = set()
        per_read_hits = []
        for read in [left_read, right_read]:
            if read is None:
                continue
            read_left = set()
            read_right = set()
            for kmer in iter_kmers(read, args.k):
                marker = canonical_kmer(kmer)
                for idx in marker_to_left.get(marker, []):
                    left_hits.add(idx)
                    read_left.add(idx)
                for idx in marker_to_right.get(marker, []):
                    right_hits.add(idx)
                    read_right.add(idx)
            per_read_hits.append((read_left, read_right))
        for idx in left_hits & right_hits:
            candidates[idx].fragment_support += 1
        for read_left, read_right in per_read_hits:
            for idx in read_left & read_right:
                candidates[idx].single_read_support += 1


def candidate_left_markers(candidate: Candidate, k: int, anchor_bases: int) -> set[str]:
    start = max(0, candidate.left_cut - anchor_bases)
    end = candidate.left_cut
    return {canonical_kmer(kmer) for kmer in iter_kmers(candidate.left.seq[start:end], k)}


def candidate_right_markers(candidate: Candidate, k: int, anchor_bases: int) -> set[str]:
    start = min(len(candidate.right.seq), candidate.right_start + candidate.overlap)
    end = min(len(candidate.right.seq), start + anchor_bases)
    return {canonical_kmer(kmer) for kmer in iter_kmers(candidate.right.seq[start:end], k)}


def filter_markers(
    markers: set[str],
    record_kmer_counts: dict[str, int],
    max_marker_records: int,
) -> set[str]:
    if max_marker_records <= 0:
        return markers
    return {marker for marker in markers if record_kmer_counts.get(marker, 0) <= max_marker_records}


def iter_read_pairs(left_path: Path, right_path: Path | None):
    with left_path.open() as left_handle:
        if right_path is None:
            for seq in iter_fastq_seqs(left_handle):
                yield seq, None
        else:
            with right_path.open() as right_handle:
                for left_seq, right_seq in zip(
                    iter_fastq_seqs(left_handle),
                    iter_fastq_seqs(right_handle),
                ):
                    yield left_seq, right_seq


def iter_fastq_seqs(handle):
    while True:
        name = handle.readline()
        if not name:
            return
        seq = handle.readline().strip().upper()
        handle.readline()
        handle.readline()
        yield seq


def iter_kmers(seq: str, k: int):
    if k <= 0 or len(seq) < k:
        return
    for idx in range(len(seq) - k + 1):
        kmer = seq[idx : idx + k]
        if set(kmer) <= BASES:
            yield kmer


def suffix_prefix_overlap_capped(left: str, right: str, max_overlap: int) -> int:
    max_overlap = min(max_overlap, len(left), len(right))
    for length in range(max_overlap, 0, -1):
        if left[-length:] == right[:length]:
            return length
    return 0


def contained_in_any(seq: str, records: list[str]) -> bool:
    reverse = revcomp(seq)
    return any(seq in record or reverse in record for record in records)


def annotate_truth(candidates: list[Candidate], truth: dict[str, str] | None) -> None:
    for candidate in candidates:
        if truth is None:
            candidate.truth_status = "unknown"
            candidate.target_relation = "unknown"
            candidate.truth_hits = []
            continue
        reverse = revcomp(candidate.seq)
        hits = []
        relation = "uncontained"
        for name, truth_seq in truth.items():
            if candidate.seq == truth_seq or reverse == truth_seq:
                hits.append(name)
                relation = "exact"
            elif candidate.seq in truth_seq or reverse in truth_seq:
                hits.append(name)
                if relation != "exact":
                    relation = "candidate_in_target"
            elif truth_seq in candidate.seq or truth_seq in reverse:
                hits.append(name)
                if relation not in ("exact", "candidate_in_target"):
                    relation = "target_in_candidate"
        candidate.truth_hits = hits
        candidate.truth_status = "contained" if hits else "uncontained"
        candidate.target_relation = relation


def int_field(header: str, field: str) -> int:
    marker = f"{field}="
    start = header.find(marker)
    if start < 0:
        return 0
    start += len(marker)
    end = start
    while end < len(header) and header[end].isdigit():
        end += 1
    if end == start:
        return 0
    return int(header[start:end])


def float_field(header: str, field: str) -> float:
    marker = f"{field}="
    start = header.find(marker)
    if start < 0:
        return 0.0
    start += len(marker)
    end = start
    while end < len(header) and (header[end].isdigit() or header[end] == "."):
        end += 1
    if end == start:
        return 0.0
    return float(header[start:end])


def median_positive(values: list[float]) -> float:
    values = sorted(value for value in values if value > 0.0)
    if not values:
        return 0.0
    return values[len(values) // 2]


def safe_fraction(value: float, denominator: float) -> float:
    if denominator <= 0.0:
        return 0.0
    return value / denominator


def canonical_kmer(kmer: str) -> str:
    reverse = revcomp(kmer)
    return min(kmer, reverse)


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


DETAIL_FIELDS = [
    "name",
    "component",
    "left",
    "right",
    "length",
    "truth_status",
    "truth_hits",
    "target_relation",
    "left_cut",
    "right_start",
    "overlap",
    "left_discard_bases",
    "right_discard_bases",
    "unitigs",
    "component_unitigs",
    "component_branch_points",
    "component_sources",
    "component_sinks",
    "component_internal_pair_links",
    "left_graph_fill_edges",
    "right_graph_fill_edges",
    "left_min_bridge_support",
    "right_min_bridge_support",
    "left_bridge_support_sum",
    "right_bridge_support_sum",
    "left_mean_cov",
    "right_mean_cov",
    "fragment_support",
    "single_read_support",
    "left_markers",
    "right_markers",
    "cross_pair_links",
    "cross_pair_support_sum",
    "cross_pair_support_max",
    "cross_pair_support_rate",
    "pair_consistency_rate",
    "long_pair_rate",
    "component_pair_consistency_median",
    "component_long_pair_rate_median",
    "pair_consistency_fraction",
    "long_pair_rate_fraction",
    "join_novel_kmers",
    "distinct_kmers",
    "novel_record_kmers",
    "singleton_record_kmers",
    "existing_kmer_fraction",
    "abundance_baseline_error",
    "abundance_candidate_error",
    "abundance_fit_improvement_fraction",
    "abundance_candidate",
    "abundance_candidate_fraction",
    "abundance_local_baseline_error",
    "abundance_local_candidate_error",
    "abundance_local_fit_improvement_fraction",
    "abundance_local_candidate",
    "abundance_local_candidate_fraction",
]


def write_details(path: Path, candidates: list[Candidate]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("\t".join(DETAIL_FIELDS) + "\n")
        for candidate in candidates:
            row = candidate_row(candidate)
            handle.write("\t".join(row[field] for field in DETAIL_FIELDS) + "\n")


def candidate_row(candidate: Candidate) -> dict[str, str]:
    return {
        "name": candidate.name,
        "component": candidate.component,
        "left": candidate.left.name,
        "right": candidate.right.name,
        "length": str(len(candidate.seq)),
        "truth_status": candidate.truth_status,
        "truth_hits": ",".join(candidate.truth_hits),
        "target_relation": candidate.target_relation,
        "left_cut": str(candidate.left_cut),
        "right_start": str(candidate.right_start),
        "overlap": str(candidate.overlap),
        "left_discard_bases": str(len(candidate.left.seq) - candidate.left_cut),
        "right_discard_bases": str(candidate.right_start),
        "unitigs": str(len(candidate.unitigs)),
        "component_unitigs": candidate.component_stats.get("unitigs", ""),
        "component_branch_points": candidate.component_stats.get("branch_points", ""),
        "component_sources": candidate.component_stats.get("sources", ""),
        "component_sinks": candidate.component_stats.get("sinks", ""),
        "component_internal_pair_links": candidate.component_stats.get("internal_pair_links", ""),
        "left_graph_fill_edges": str(candidate.left.graph_fill_edges),
        "right_graph_fill_edges": str(candidate.right.graph_fill_edges),
        "left_min_bridge_support": str(candidate.left.min_bridge_support),
        "right_min_bridge_support": str(candidate.right.min_bridge_support),
        "left_bridge_support_sum": str(candidate.left.bridge_support_sum),
        "right_bridge_support_sum": str(candidate.right.bridge_support_sum),
        "left_mean_cov": f"{candidate.left.mean_cov:.6g}",
        "right_mean_cov": f"{candidate.right.mean_cov:.6g}",
        "fragment_support": str(candidate.fragment_support),
        "single_read_support": str(candidate.single_read_support),
        "left_markers": str(candidate.left_marker_count),
        "right_markers": str(candidate.right_marker_count),
        "cross_pair_links": str(candidate.cross_pair_links),
        "cross_pair_support_sum": str(candidate.cross_pair_support_sum),
        "cross_pair_support_max": str(candidate.cross_pair_support_max),
        "cross_pair_support_rate": f"{candidate.cross_pair_support_rate:.6g}",
        "pair_consistency_rate": f"{candidate.pair_consistency_rate:.6g}",
        "long_pair_rate": f"{candidate.long_pair_rate:.6g}",
        "component_pair_consistency_median": (
            f"{candidate.component_pair_consistency_median:.6g}"
        ),
        "component_long_pair_rate_median": f"{candidate.component_long_pair_rate_median:.6g}",
        "pair_consistency_fraction": f"{candidate.pair_consistency_fraction:.6g}",
        "long_pair_rate_fraction": f"{candidate.long_pair_rate_fraction:.6g}",
        "join_novel_kmers": str(candidate.join_novel_kmers),
        "distinct_kmers": str(candidate.distinct_kmers),
        "novel_record_kmers": str(candidate.novel_record_kmers),
        "singleton_record_kmers": str(candidate.singleton_record_kmers),
        "existing_kmer_fraction": f"{candidate.existing_kmer_fraction:.6g}",
        "abundance_baseline_error": f"{candidate.abundance_baseline_error:.6g}",
        "abundance_candidate_error": f"{candidate.abundance_candidate_error:.6g}",
        "abundance_fit_improvement_fraction": (
            f"{candidate.abundance_fit_improvement_fraction:.6g}"
        ),
        "abundance_candidate": f"{candidate.abundance_candidate:.6g}",
        "abundance_candidate_fraction": f"{candidate.abundance_candidate_fraction:.6g}",
        "abundance_local_baseline_error": f"{candidate.abundance_local_baseline_error:.6g}",
        "abundance_local_candidate_error": f"{candidate.abundance_local_candidate_error:.6g}",
        "abundance_local_fit_improvement_fraction": (
            f"{candidate.abundance_local_fit_improvement_fraction:.6g}"
        ),
        "abundance_local_candidate": f"{candidate.abundance_local_candidate:.6g}",
        "abundance_local_candidate_fraction": (
            f"{candidate.abundance_local_candidate_fraction:.6g}"
        ),
    }


def write_fasta(path: Path, candidates: list[Candidate]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for idx, candidate in enumerate(candidates, 1):
            handle.write(f">MinTx_boundary_join{idx} {candidate.name}\n")
            for start in range(0, len(candidate.seq), 80):
                handle.write(candidate.seq[start : start + 80] + "\n")


def write_summary(
    path: Path,
    candidates: list[Candidate],
    raw_candidates: int,
    filtered_record_pair: int,
    filtered_len: int,
    filtered_pair: int,
    filtered_contained: int,
    duplicate_candidates: int,
    by_component: dict[str, list[Record]],
    has_truth: bool,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"records_considered\t{sum(len(records) for records in by_component.values())}\n")
        handle.write(f"components_considered\t{len(by_component)}\n")
        handle.write(f"raw_candidates\t{raw_candidates}\n")
        handle.write(f"record_pair_filtered_candidates\t{filtered_record_pair}\n")
        handle.write(f"length_filtered_candidates\t{filtered_len}\n")
        handle.write(f"pair_filtered_candidates\t{filtered_pair}\n")
        handle.write(f"assembly_contained_candidates\t{filtered_contained}\n")
        handle.write(f"duplicate_candidates\t{duplicate_candidates}\n")
        handle.write(f"emitted_candidates\t{len(candidates)}\n")
        handle.write(
            "fragment_supported_candidates\t"
            f"{sum(candidate.fragment_support > 0 for candidate in candidates)}\n"
        )
        if has_truth:
            contained = [candidate for candidate in candidates if candidate.truth_status == "contained"]
            uncontained = [
                candidate for candidate in candidates if candidate.truth_status != "contained"
            ]
            handle.write(f"truth_contained_candidates\t{len(contained)}\n")
            handle.write(f"truth_uncontained_candidates\t{len(candidates) - len(contained)}\n")
            handle.write(
                "truth_contained_fragment_supported\t"
                f"{sum(candidate.fragment_support > 0 for candidate in contained)}\n"
            )
            handle.write(
                "truth_uncontained_fragment_supported\t"
                f"{sum(candidate.fragment_support > 0 for candidate in uncontained)}\n"
            )
            hits = sorted({hit for candidate in contained for hit in candidate.truth_hits})
            handle.write(f"truth_hit_transcripts\t{len(hits)}\n")
            handle.write(f"truth_hit_names\t{','.join(hits)}\n")
        if candidates:
            handle.write(f"max_pair_consistency_fraction\t{max(c.pair_consistency_fraction for c in candidates):.6g}\n")
            handle.write(f"min_pair_consistency_fraction\t{min(c.pair_consistency_fraction for c in candidates):.6g}\n")
            handle.write(f"max_long_pair_rate_fraction\t{max(c.long_pair_rate_fraction for c in candidates):.6g}\n")
            handle.write(f"min_long_pair_rate_fraction\t{min(c.long_pair_rate_fraction for c in candidates):.6g}\n")
            handle.write(f"max_len\t{max(len(candidate.seq) for candidate in candidates)}\n")
            handle.write(f"min_len\t{min(len(candidate.seq) for candidate in candidates)}\n")
            handle.write(
                "max_abundance_local_fit_improvement_fraction\t"
                f"{max(candidate.abundance_local_fit_improvement_fraction for candidate in candidates):.6g}\n"
            )
            handle.write(
                "max_abundance_local_candidate_fraction\t"
                f"{max(candidate.abundance_local_candidate_fraction for candidate in candidates):.6g}\n"
            )


if __name__ == "__main__":
    raise SystemExit(main())
