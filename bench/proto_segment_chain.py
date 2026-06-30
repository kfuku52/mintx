#!/usr/bin/env python3
"""Prototype truth-free exact-overlap segment-chain candidates.

This is an experimental diagnostic generator. It recombines component-path
records from the same component when a prefix of one record and a suffix of
another share a long exact internal overlap, then reports k-mer, fragment-span,
and reciprocal-candidate ambiguity. The output is intentionally a candidate
FASTA, not a production assembly mode.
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
    parser.add_argument("--assembly", required=True, help="component-path FASTA")
    parser.add_argument("--components", required=True, help="component TSV")
    parser.add_argument("--out", required=True, help="candidate FASTA")
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--min-overlap", type=int, default=200)
    parser.add_argument("--min-prefix-bases", type=int, default=200)
    parser.add_argument("--min-suffix-bases", type=int, default=120)
    parser.add_argument("--min-discard-bases", type=int, default=80)
    parser.add_argument("--max-graph-fill-edges", type=int, default=0)
    parser.add_argument("--min-bridge-support", type=int, default=3)
    parser.add_argument("--max-per-component", type=int, default=4)
    parser.add_argument("--max-total", type=int, default=256)
    parser.add_argument("--left-reads", help="optional left FASTQ for fragment support")
    parser.add_argument("--right-reads", help="optional right FASTQ for fragment support")
    parser.add_argument("--pair-links", help="optional MinTx pair-link TSV for path support rates")
    parser.add_argument("--unitigs", help="optional MinTx unitig FASTA for abundance-fit diagnostics")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("--anchor-bases", type=int, default=160)
    parser.add_argument("--max-marker-records", type=int, default=8)
    parser.add_argument("--min-fragment-support", type=int, default=0)
    parser.add_argument("--rank-by-support", action="store_true")
    parser.add_argument("--read-len", type=int, default=100)
    parser.add_argument("--frag-mean", type=int, default=260)
    parser.add_argument(
        "--frag-jitter",
        type=int,
        help="maximum fragment-length jitter above --frag-mean; defaults to --read-len",
    )
    parser.add_argument("--details", help="optional candidate detail TSV")
    parser.add_argument("--truth", help="optional truth FASTA for candidate labels")
    parser.add_argument("--summary", help="optional summary TSV")
    args = parser.parse_args()

    records = parse_records(Path(args.assembly))
    index_record_kmers(records, args.k)
    record_kmer_counts = count_record_kmers(records, args.k)
    unitig_components = parse_unitig_components(Path(args.components))
    existing = [record.seq for record in records]
    by_component: dict[str, list[Record]] = defaultdict(list)
    skipped_no_component = 0
    skipped_graph_fill = 0
    skipped_bridge = 0

    for record in records:
        record.component = assign_component(record, unitig_components)
        if record.component is None:
            skipped_no_component += 1
            continue
        if record.graph_fill_edges > args.max_graph_fill_edges:
            skipped_graph_fill += 1
            continue
        if record.min_bridge_support < args.min_bridge_support:
            skipped_bridge += 1
            continue
        by_component[record.component].append(record)

    candidates = []
    raw_candidates = 0
    duplicate_candidates = 0
    contained_candidates = 0
    seen_seq = set()
    for component, component_records in by_component.items():
        component_candidates = []
        for left in component_records:
            for right in component_records:
                if left.name == right.name:
                    continue
                for candidate in collect_pair_candidates(left, right, args):
                    raw_candidates += 1
                    if candidate.seq in seen_seq:
                        duplicate_candidates += 1
                        continue
                    if contained_in_any(candidate.seq, existing):
                        contained_candidates += 1
                        continue
                    seen_seq.add(candidate.seq)
                    component_candidates.append(candidate)
        component_candidates.sort(key=candidate_rank, reverse=True)
        candidates.extend(component_candidates[: args.max_per_component])

    for candidate in candidates:
        annotate_candidate(candidate, record_kmer_counts, args)
    annotate_reciprocal_candidates(candidates)
    if args.pair_links:
        annotate_pair_support(candidates, by_component, parse_pair_links(Path(args.pair_links)))
    if args.unitigs:
        annotate_abundance_fit(candidates, by_component, parse_unitig_coverages(Path(args.unitigs)))
    if args.left_reads:
        collect_fragment_support(candidates, record_kmer_counts, args)
    if args.min_fragment_support > 0:
        candidates = [
            candidate
            for candidate in candidates
            if candidate.fragment_support >= args.min_fragment_support
        ]
    rank_key = support_candidate_rank if args.rank_by_support else candidate_rank
    candidates.sort(key=rank_key, reverse=True)
    candidates = candidates[: args.max_total]
    truth = dict(read_fasta(Path(args.truth), split_name=True)) if args.truth else None
    write_fasta(Path(args.out), candidates)
    if args.details:
        write_details(Path(args.details), candidates, truth)
    if args.summary:
        write_summary(
            Path(args.summary),
            candidates,
            raw_candidates,
            duplicate_candidates,
            contained_candidates,
            skipped_no_component,
            skipped_graph_fill,
            skipped_bridge,
            by_component,
            truth,
        )
    return 0


class Record:
    def __init__(self, header: str, seq: str):
        self.header = header
        self.name = header.split()[0]
        self.seq = seq
        self.unitigs = UNITIG_RE.findall(header)
        self.component: str | None = None
        self.len = int_field(header, "len")
        self.graph_fill_edges = int_field(header, "graph_fill_edges")
        self.min_bridge_support = int_field(header, "min_bridge_support")
        self.bridge_support_sum = int_field(header, "bridge_support_sum")
        self.component_anchor_parts = int_field(header, "component_anchor_parts")
        self.mean_cov = float_field(header, "mean_cov")
        self.kmer_positions: dict[str, list[int]] = {}
        self.kmer_items: list[tuple[int, str]] = []


class Candidate:
    def __init__(
        self,
        seq: str,
        component: str,
        left: Record,
        right: Record,
        left_end: int,
        right_start: int,
        right_end: int,
        overlap: int,
    ):
        self.seq = seq
        self.component = component
        self.left = left
        self.right = right
        self.left_end = left_end
        self.right_start = right_start
        self.right_end = right_end
        self.overlap = overlap
        self.prefix_bases = left_end
        self.suffix_bases = len(right.seq) - right_end
        self.left_discard_bases = len(left.seq) - left_end
        self.right_discard_bases = right_start
        self.graph_fill_edges = left.graph_fill_edges + right.graph_fill_edges
        self.min_bridge_support = min(left.min_bridge_support, right.min_bridge_support)
        self.bridge_support_sum = left.bridge_support_sum + right.bridge_support_sum
        self.fragment_support = 0
        self.single_read_support = 0
        self.left_marker_count = 0
        self.right_marker_count = 0
        self.coverage_ratio = coverage_ratio(left.mean_cov, right.mean_cov)
        self.distinct_kmers = 0
        self.novel_record_kmers = 0
        self.singleton_record_kmers = 0
        self.existing_kmer_fraction = 0.0
        self.min_marker_span_bases = 0
        self.fragment_mean_margin = 0
        self.fragment_max_margin = 0
        self.fragment_mean_spannable = False
        self.fragment_max_spannable = False
        self.reciprocal_candidates = 0
        self.adjacent_pair_rate = 0.0
        self.pair_consistency_rate = 0.0
        self.long_pair_rate = 0.0
        self.component_pair_consistency_median = 0.0
        self.component_long_pair_rate_median = 0.0
        self.pair_consistency_fraction = 0.0
        self.long_pair_rate_fraction = 0.0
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

    @property
    def name(self) -> str:
        return (
            f"segment_chain:{self.component}:{self.left.name}:{self.right.name}:"
            f"le={self.left_end}:rs={self.right_start}:re={self.right_end}:ov={self.overlap}"
        )

    @property
    def header(self) -> str:
        return (
            f"{self.name} len={len(self.seq)} overlap={self.overlap} "
            f"prefix={self.prefix_bases} suffix={self.suffix_bases} "
            f"left_discard={self.left_discard_bases} right_discard={self.right_discard_bases} "
            f"graph_fill_edges={self.graph_fill_edges} "
            f"min_bridge_support={self.min_bridge_support} "
            f"bridge_support_sum={self.bridge_support_sum} "
            f"coverage_ratio={self.coverage_ratio:.6g} "
            f"distinct_kmers={self.distinct_kmers} "
            f"novel_record_kmers={self.novel_record_kmers} "
            f"singleton_record_kmers={self.singleton_record_kmers} "
            f"existing_kmer_fraction={self.existing_kmer_fraction:.6g} "
            f"min_marker_span_bases={self.min_marker_span_bases} "
            f"fragment_mean_margin={self.fragment_mean_margin} "
            f"fragment_max_margin={self.fragment_max_margin} "
            f"fragment_mean_spannable={int(self.fragment_mean_spannable)} "
            f"fragment_max_spannable={int(self.fragment_max_spannable)} "
            f"reciprocal_candidates={self.reciprocal_candidates} "
            f"adjacent_pair_rate={self.adjacent_pair_rate:.6g} "
            f"pair_consistency_rate={self.pair_consistency_rate:.6g} "
            f"long_pair_rate={self.long_pair_rate:.6g} "
            f"component_pair_consistency_median={self.component_pair_consistency_median:.6g} "
            f"component_long_pair_rate_median={self.component_long_pair_rate_median:.6g} "
            f"pair_consistency_fraction={self.pair_consistency_fraction:.6g} "
            f"long_pair_rate_fraction={self.long_pair_rate_fraction:.6g} "
            f"abundance_fit_improvement_fraction={self.abundance_fit_improvement_fraction:.6g} "
            f"abundance_candidate={self.abundance_candidate:.6g} "
            f"abundance_candidate_fraction={self.abundance_candidate_fraction:.6g} "
            f"abundance_local_fit_improvement_fraction={self.abundance_local_fit_improvement_fraction:.6g} "
            f"abundance_local_candidate={self.abundance_local_candidate:.6g} "
            f"abundance_local_candidate_fraction={self.abundance_local_candidate_fraction:.6g} "
            f"fragment_support={self.fragment_support} "
            f"single_read_support={self.single_read_support} "
            f"left_markers={self.left_marker_count} "
            f"right_markers={self.right_marker_count}"
        )


def parse_records(path: Path) -> list[Record]:
    return [Record(header, seq) for header, seq in read_fasta(path, split_name=False)]


def index_record_kmers(records: list[Record], k: int) -> None:
    for record in records:
        positions: dict[str, list[int]] = defaultdict(list)
        items = []
        if k > 0 and len(record.seq) >= k:
            for idx in range(len(record.seq) - k + 1):
                kmer = record.seq[idx : idx + k]
                if set(kmer) <= BASES:
                    positions[kmer].append(idx)
                    items.append((idx, kmer))
        record.kmer_positions = positions
        record.kmer_items = items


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


def parse_unitig_components(path: Path) -> dict[str, str]:
    unitig_components = {}
    with path.open() as handle:
        header = handle.readline().rstrip("\n").split("\t")
        indexes = {name: idx for idx, name in enumerate(header)}
        for raw in handle:
            fields = raw.rstrip("\n").split("\t")
            component = fields[indexes["component"]]
            for unitig in fields[indexes["unitig_ids"]].split(","):
                if unitig:
                    unitig_components[unitig] = component
    return unitig_components


def assign_component(record: Record, unitig_components: dict[str, str]) -> str | None:
    counts: dict[str, int] = defaultdict(int)
    for unitig in record.unitigs:
        component = unitig_components.get(unitig)
        if component is not None:
            counts[component] += 1
    if not counts:
        return None
    return max(counts.items(), key=lambda item: (item[1], item[0]))[0]


def collect_pair_candidates(left: Record, right: Record, args: argparse.Namespace) -> list[Candidate]:
    if len(left.seq) < args.min_prefix_bases or len(right.seq) < args.min_suffix_bases:
        return []
    if left.component is None or right.component is None or left.component != right.component:
        return []

    candidates = []
    seen = set()
    seen_segments = set()
    for left_pos, kmer in left.kmer_items:
        for right_pos in right.kmer_positions.get(kmer, []):
            if (
                left_pos > 0
                and right_pos > 0
                and left.seq[left_pos - 1] == right.seq[right_pos - 1]
            ):
                continue
            left_start, right_start, left_end, right_end = extend_exact_match(
                left.seq,
                left_pos,
                right.seq,
                right_pos,
                args.k,
            )
            segment_key = (left_start, right_start, left_end, right_end)
            if segment_key in seen_segments:
                continue
            seen_segments.add(segment_key)
            overlap = left_end - left_start
            if overlap < args.min_overlap:
                continue
            if left_end < args.min_prefix_bases:
                continue
            suffix_bases = len(right.seq) - right_end
            if suffix_bases < args.min_suffix_bases:
                continue
            if len(left.seq) - left_end < args.min_discard_bases:
                continue
            if right_start < args.min_discard_bases:
                continue
            key = (left_end, right_start, right_end)
            if key in seen:
                continue
            seen.add(key)
            seq = left.seq[:left_end] + right.seq[right_end:]
            candidates.append(
                Candidate(
                    seq,
                    left.component,
                    left,
                    right,
                    left_end,
                    right_start,
                    right_end,
                    overlap,
                )
            )
    return candidates


def count_record_kmers(records: list[Record], k: int) -> dict[str, int]:
    counts: dict[str, int] = defaultdict(int)
    for record in records:
        seen = set(canonical_kmer(kmer) for kmer in iter_kmers(record.seq, k))
        for kmer in seen:
            counts[kmer] += 1
    return counts


def annotate_candidate(
    candidate: Candidate,
    record_kmer_counts: dict[str, int],
    args: argparse.Namespace,
) -> None:
    kmers = {canonical_kmer(kmer) for kmer in iter_kmers(candidate.seq, args.k)}
    candidate.distinct_kmers = len(kmers)
    candidate.novel_record_kmers = sum(1 for kmer in kmers if record_kmer_counts.get(kmer, 0) == 0)
    candidate.singleton_record_kmers = sum(
        1 for kmer in kmers if record_kmer_counts.get(kmer, 0) == 1
    )
    if candidate.distinct_kmers:
        candidate.existing_kmer_fraction = (
            candidate.distinct_kmers - candidate.novel_record_kmers
        ) / candidate.distinct_kmers
    else:
        candidate.existing_kmer_fraction = 0.0

    candidate.min_marker_span_bases = candidate.overlap + 2 * args.k
    frag_mean = max(0, args.frag_mean)
    frag_max = frag_mean + max(0, fragment_jitter(args))
    candidate.fragment_mean_margin = frag_mean - candidate.min_marker_span_bases
    candidate.fragment_max_margin = frag_max - candidate.min_marker_span_bases
    candidate.fragment_mean_spannable = frag_mean >= candidate.min_marker_span_bases
    candidate.fragment_max_spannable = frag_max >= candidate.min_marker_span_bases


def fragment_jitter(args: argparse.Namespace) -> int:
    if args.frag_jitter is not None:
        return args.frag_jitter
    return args.read_len


def annotate_reciprocal_candidates(candidates: list[Candidate]) -> None:
    index: dict[tuple[str, str, str, int], int] = defaultdict(int)
    for candidate in candidates:
        index[
            (
                candidate.component,
                candidate.left.name,
                candidate.right.name,
                candidate.overlap,
            )
        ] += 1
    for candidate in candidates:
        candidate.reciprocal_candidates = index.get(
            (
                candidate.component,
                candidate.right.name,
                candidate.left.name,
                candidate.overlap,
            ),
            0,
        )


def parse_pair_links(path: Path) -> dict[tuple[str, str], int]:
    links: dict[tuple[str, str], int] = {}
    with path.open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            support = int(row.get("pair_support", "0") or "0")
            links[(row["from_unitig"], row["to_unitig"])] = support
    return links


def annotate_pair_support(
    candidates: list[Candidate],
    by_component: dict[str, list[Record]],
    pair_links: dict[tuple[str, str], int],
) -> None:
    component_pair_medians = {}
    component_long_medians = {}
    for component, records in by_component.items():
        pair_rates = [
            pair_consistency_rate(record.unitigs, pair_links)
            for record in records
            if len(record.unitigs) > 1
        ]
        long_rates = [
            long_pair_rate(record.unitigs, pair_links)
            for record in records
            if len(record.unitigs) > 1
        ]
        component_pair_medians[component] = median_positive(pair_rates)
        component_long_medians[component] = median_positive(long_rates)

    for candidate in candidates:
        unitigs = candidate.left.unitigs + candidate.right.unitigs
        pair_median = component_pair_medians.get(candidate.component, 0.0)
        long_median = component_long_medians.get(candidate.component, 0.0)
        candidate.adjacent_pair_rate = adjacent_pair_rate(unitigs, pair_links)
        candidate.pair_consistency_rate = pair_consistency_rate(unitigs, pair_links)
        candidate.long_pair_rate = long_pair_rate(unitigs, pair_links)
        candidate.component_pair_consistency_median = pair_median
        candidate.component_long_pair_rate_median = long_median
        candidate.pair_consistency_fraction = safe_fraction(
            candidate.pair_consistency_rate,
            pair_median,
        )
        candidate.long_pair_rate_fraction = safe_fraction(
            candidate.long_pair_rate,
            long_median,
        )


def adjacent_pair_rate(unitigs: list[str], pair_links: dict[tuple[str, str], int]) -> float:
    edges = max(1, len(unitigs) - 1)
    support = sum(pair_links.get((left, right), 0) for left, right in zip(unitigs, unitigs[1:]))
    return support / edges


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


def median_positive(values: list[float]) -> float:
    values = sorted(value for value in values if value > 0.0)
    if not values:
        return 0.0
    return values[len(values) // 2]


def safe_fraction(value: float, denominator: float) -> float:
    if denominator <= 0.0:
        return 0.0
    return value / denominator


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
    local_fits: dict[tuple[str, tuple[str, str]], ComponentFit | None] = {}
    for candidate in candidates:
        fit = fits.get(candidate.component)
        if fit is None or not fit.columns:
            continue
        candidate_column = unitig_column(candidate.left.unitigs + candidate.right.unitigs, fit.unitig_index)
        if not candidate_column:
            continue
        abundances, error = fit_nnls(
            fit.columns + [candidate_column],
            fit.observed,
            fit.weights,
            fit.abundances + [0.0],
        )
        candidate.abundance_baseline_error = fit.error
        candidate.abundance_candidate_error = error
        if fit.error > 1e-9:
            candidate.abundance_fit_improvement_fraction = max(0.0, (fit.error - error) / fit.error)
        candidate.abundance_candidate = abundances[-1] if abundances else 0.0
        candidate.abundance_candidate_fraction = safe_fraction(
            candidate.abundance_candidate,
            fit.median_abundance,
        )

        excluded = tuple(sorted([candidate.left.name, candidate.right.name]))
        local_key = (candidate.component, excluded)
        if local_key not in local_fits:
            local_records = [
                record
                for record in by_component.get(candidate.component, [])
                if record.name not in excluded
            ]
            local_fits[local_key] = component_abundance_fit(local_records, unitig_coverages)
        local_fit = local_fits[local_key]
        if local_fit is None or not local_fit.columns:
            continue
        local_candidate_column = unitig_column(
            candidate.left.unitigs + candidate.right.unitigs,
            local_fit.unitig_index,
        )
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
) -> ComponentFit | None:
    unitig_names = sorted(
        {
            unitig
            for record in records
            for unitig in record.unitigs
            if unitig in unitig_coverages
        }
    )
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
        sum(weight * (obs - pred) * (obs - pred) for obs, weight, pred in zip(observed, weights, predicted))
        / total_weight
    )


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
    left_start = candidate.left_end - candidate.overlap
    start = max(0, left_start - anchor_bases)
    end = left_start
    if end - start < k:
        start = max(0, candidate.left_end - anchor_bases)
        end = candidate.left_end
    return {canonical_kmer(kmer) for kmer in iter_kmers(candidate.left.seq[start:end], k)}


def candidate_right_markers(candidate: Candidate, k: int, anchor_bases: int) -> set[str]:
    start = candidate.right_end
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


def extend_exact_match(
    left: str,
    left_pos: int,
    right: str,
    right_pos: int,
    seed_len: int,
) -> tuple[int, int, int, int]:
    left_start = left_pos
    right_start = right_pos
    while left_start > 0 and right_start > 0 and left[left_start - 1] == right[right_start - 1]:
        left_start -= 1
        right_start -= 1
    left_end = left_pos + seed_len
    right_end = right_pos + seed_len
    while left_end < len(left) and right_end < len(right) and left[left_end] == right[right_end]:
        left_end += 1
        right_end += 1
    return left_start, right_start, left_end, right_end


def iter_kmers(seq: str, k: int):
    if k <= 0 or len(seq) < k:
        return
    for idx in range(len(seq) - k + 1):
        kmer = seq[idx : idx + k]
        if set(kmer) <= BASES:
            yield kmer


def canonical_kmer(kmer: str) -> str:
    reverse = revcomp(kmer)
    return min(kmer, reverse)


def contained_in_any(seq: str, records: list[str]) -> bool:
    rc = revcomp(seq)
    return any(seq in record or rc in record for record in records)


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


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


def coverage_ratio(left_cov: float, right_cov: float) -> float:
    high = max(left_cov, right_cov)
    if high <= 0.0:
        return 0.0
    return min(left_cov, right_cov) / high


def candidate_rank(candidate: Candidate) -> tuple[int, int, int, int, int, int, int]:
    return (
        int(candidate.graph_fill_edges == 0),
        candidate.min_bridge_support,
        candidate.overlap,
        candidate.suffix_bases,
        candidate.prefix_bases,
        candidate.bridge_support_sum,
        len(candidate.seq),
    )


def support_candidate_rank(candidate: Candidate) -> tuple[int, int, int, int, int, int, int, int]:
    return (
        candidate.fragment_support,
        candidate.single_read_support,
        int(candidate.graph_fill_edges == 0),
        candidate.min_bridge_support,
        candidate.overlap,
        candidate.suffix_bases,
        candidate.prefix_bases,
        len(candidate.seq),
    )


def write_fasta(path: Path, candidates: list[Candidate]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for idx, candidate in enumerate(candidates, 1):
            handle.write(f">MinTx_segchain{idx} {candidate.header}\n")
            for start in range(0, len(candidate.seq), 80):
                handle.write(candidate.seq[start : start + 80] + "\n")


def write_details(
    path: Path,
    candidates: list[Candidate],
    truth: dict[str, str] | None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "name",
        "component",
        "left",
        "right",
        "length",
        "truth_status",
        "truth_hits",
        "fragment_support",
        "single_read_support",
        "left_markers",
        "right_markers",
        "overlap",
        "prefix_bases",
        "suffix_bases",
        "left_discard_bases",
        "right_discard_bases",
        "graph_fill_edges",
        "min_bridge_support",
        "bridge_support_sum",
        "left_mean_cov",
        "right_mean_cov",
        "coverage_ratio",
        "distinct_kmers",
        "novel_record_kmers",
        "singleton_record_kmers",
        "existing_kmer_fraction",
        "min_marker_span_bases",
        "fragment_mean_margin",
        "fragment_max_margin",
        "fragment_mean_spannable",
        "fragment_max_spannable",
        "reciprocal_candidates",
        "adjacent_pair_rate",
        "pair_consistency_rate",
        "long_pair_rate",
        "component_pair_consistency_median",
        "component_long_pair_rate_median",
        "pair_consistency_fraction",
        "long_pair_rate_fraction",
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
    with path.open("w") as handle:
        handle.write("\t".join(fields) + "\n")
        for candidate in candidates:
            hits = truth_hits(candidate.seq, truth) if truth is not None else []
            row = {
                "name": candidate.name,
                "component": candidate.component,
                "left": candidate.left.name,
                "right": candidate.right.name,
                "length": str(len(candidate.seq)),
                "truth_status": "contained" if hits else "uncontained",
                "truth_hits": ",".join(hits),
                "fragment_support": str(candidate.fragment_support),
                "single_read_support": str(candidate.single_read_support),
                "left_markers": str(candidate.left_marker_count),
                "right_markers": str(candidate.right_marker_count),
                "overlap": str(candidate.overlap),
                "prefix_bases": str(candidate.prefix_bases),
                "suffix_bases": str(candidate.suffix_bases),
                "left_discard_bases": str(candidate.left_discard_bases),
                "right_discard_bases": str(candidate.right_discard_bases),
                "graph_fill_edges": str(candidate.graph_fill_edges),
                "min_bridge_support": str(candidate.min_bridge_support),
                "bridge_support_sum": str(candidate.bridge_support_sum),
                "left_mean_cov": f"{candidate.left.mean_cov:.6g}",
                "right_mean_cov": f"{candidate.right.mean_cov:.6g}",
                "coverage_ratio": f"{candidate.coverage_ratio:.6g}",
                "distinct_kmers": str(candidate.distinct_kmers),
                "novel_record_kmers": str(candidate.novel_record_kmers),
                "singleton_record_kmers": str(candidate.singleton_record_kmers),
                "existing_kmer_fraction": f"{candidate.existing_kmer_fraction:.6g}",
                "min_marker_span_bases": str(candidate.min_marker_span_bases),
                "fragment_mean_margin": str(candidate.fragment_mean_margin),
                "fragment_max_margin": str(candidate.fragment_max_margin),
                "fragment_mean_spannable": str(int(candidate.fragment_mean_spannable)),
                "fragment_max_spannable": str(int(candidate.fragment_max_spannable)),
                "reciprocal_candidates": str(candidate.reciprocal_candidates),
                "adjacent_pair_rate": f"{candidate.adjacent_pair_rate:.6g}",
                "pair_consistency_rate": f"{candidate.pair_consistency_rate:.6g}",
                "long_pair_rate": f"{candidate.long_pair_rate:.6g}",
                "component_pair_consistency_median": (
                    f"{candidate.component_pair_consistency_median:.6g}"
                ),
                "component_long_pair_rate_median": f"{candidate.component_long_pair_rate_median:.6g}",
                "pair_consistency_fraction": f"{candidate.pair_consistency_fraction:.6g}",
                "long_pair_rate_fraction": f"{candidate.long_pair_rate_fraction:.6g}",
                "abundance_baseline_error": f"{candidate.abundance_baseline_error:.6g}",
                "abundance_candidate_error": f"{candidate.abundance_candidate_error:.6g}",
                "abundance_fit_improvement_fraction": (
                    f"{candidate.abundance_fit_improvement_fraction:.6g}"
                ),
                "abundance_candidate": f"{candidate.abundance_candidate:.6g}",
                "abundance_candidate_fraction": f"{candidate.abundance_candidate_fraction:.6g}",
                "abundance_local_baseline_error": (
                    f"{candidate.abundance_local_baseline_error:.6g}"
                ),
                "abundance_local_candidate_error": (
                    f"{candidate.abundance_local_candidate_error:.6g}"
                ),
                "abundance_local_fit_improvement_fraction": (
                    f"{candidate.abundance_local_fit_improvement_fraction:.6g}"
                ),
                "abundance_local_candidate": f"{candidate.abundance_local_candidate:.6g}",
                "abundance_local_candidate_fraction": (
                    f"{candidate.abundance_local_candidate_fraction:.6g}"
                ),
            }
            handle.write("\t".join(row[field] for field in fields) + "\n")


def truth_hits(seq: str, truth: dict[str, str] | None) -> list[str]:
    if truth is None:
        return []
    reverse = revcomp(seq)
    return [name for name, truth_seq in truth.items() if seq in truth_seq or reverse in truth_seq]


def write_summary(
    path: Path,
    candidates: list[Candidate],
    raw_candidates: int,
    duplicate_candidates: int,
    contained_candidates: int,
    skipped_no_component: int,
    skipped_graph_fill: int,
    skipped_bridge: int,
    by_component: dict[str, list[Record]],
    truth: dict[str, str] | None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"records_considered\t{sum(len(records) for records in by_component.values())}\n")
        handle.write(f"components_considered\t{len(by_component)}\n")
        handle.write(f"skipped_no_component\t{skipped_no_component}\n")
        handle.write(f"skipped_graph_fill\t{skipped_graph_fill}\n")
        handle.write(f"skipped_bridge\t{skipped_bridge}\n")
        handle.write(f"raw_candidates\t{raw_candidates}\n")
        handle.write(f"duplicate_candidates\t{duplicate_candidates}\n")
        handle.write(f"assembly_contained_candidates\t{contained_candidates}\n")
        handle.write(f"contained_candidates\t{contained_candidates}\n")
        handle.write(f"emitted_candidates\t{len(candidates)}\n")
        if truth is not None:
            truth_contained = sum(1 for candidate in candidates if truth_hits(candidate.seq, truth))
            handle.write(f"truth_contained_candidates\t{truth_contained}\n")
            handle.write(f"truth_uncontained_candidates\t{len(candidates) - truth_contained}\n")
        if candidates:
            handle.write(f"max_overlap\t{max(candidate.overlap for candidate in candidates)}\n")
            handle.write(f"min_overlap\t{min(candidate.overlap for candidate in candidates)}\n")
            handle.write(f"max_len\t{max(len(candidate.seq) for candidate in candidates)}\n")
            handle.write(f"min_len\t{min(len(candidate.seq) for candidate in candidates)}\n")
            handle.write(
                "all_existing_kmer_candidates\t"
                f"{sum(candidate.novel_record_kmers == 0 for candidate in candidates)}\n"
            )
            handle.write(
                "fragment_mean_spannable_candidates\t"
                f"{sum(candidate.fragment_mean_spannable for candidate in candidates)}\n"
            )
            handle.write(
                "fragment_max_spannable_candidates\t"
                f"{sum(candidate.fragment_max_spannable for candidate in candidates)}\n"
            )
            handle.write(
                "max_min_marker_span_bases\t"
                f"{max(candidate.min_marker_span_bases for candidate in candidates)}\n"
            )
            handle.write(
                "reciprocal_ambiguous_candidates\t"
                f"{sum(candidate.reciprocal_candidates > 0 for candidate in candidates)}\n"
            )
            handle.write(
                "max_pair_consistency_rate\t"
                f"{max(candidate.pair_consistency_rate for candidate in candidates):.6g}\n"
            )
            handle.write(
                "max_pair_consistency_fraction\t"
                f"{max(candidate.pair_consistency_fraction for candidate in candidates):.6g}\n"
            )
            handle.write(
                "max_long_pair_rate\t"
                f"{max(candidate.long_pair_rate for candidate in candidates):.6g}\n"
            )
            handle.write(
                "max_abundance_fit_improvement_fraction\t"
                f"{max(candidate.abundance_fit_improvement_fraction for candidate in candidates):.6g}\n"
            )
            handle.write(
                "max_abundance_candidate_fraction\t"
                f"{max(candidate.abundance_candidate_fraction for candidate in candidates):.6g}\n"
            )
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
