#!/usr/bin/env python3
"""Calibrate structural boundary-join signals on segment-cover misses.

This is a truth-assisted diagnostic, not an assembler. It consumes
``diagnose_segment_cover.py`` output, reconstructs the local boundary join
implied by each selected cover-chain transition, and reports only features that
could plausibly be computed from MinTx records, components, pair links, and
record k-mers. Truth is used only to label the diagnostic rows.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


BASES = {"A", "C", "G", "T"}
TRANSITION_RE = re.compile(
    r"(?P<left>[^;:]+)->(?P<right>[^:]+):"
    r"gap=(?P<gap>\d+):ov=(?P<overlap>\d+):"
    r"left_suffix=(?P<left_suffix>\d+):right_prefix=(?P<right_prefix>\d+):"
    r"(?P<classes>[^;]+)"
)
UNITIG_RE = re.compile(r"MinTx_u\d+")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--diagnostic", required=True, help="diagnose_segment_cover TSV")
    parser.add_argument("--assembly", required=True, help="MinTx component-path FASTA")
    parser.add_argument("--components", required=True, help="MinTx components TSV")
    parser.add_argument("--out", required=True, help="transition detail TSV")
    parser.add_argument("--truth", help="optional truth FASTA for labels")
    parser.add_argument("--pair-links", help="optional MinTx pair-link TSV")
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--summary", help="optional summary TSV")
    args = parser.parse_args()

    records = parse_records(Path(args.assembly))
    record_by_name = {record.name: record for record in records}
    record_kmer_counts = count_record_kmers(records, args.k)
    component_stats, unitig_components = parse_components(Path(args.components))
    by_component: dict[str, list[Record]] = defaultdict(list)
    for record in records:
        record.component = assign_component(record, unitig_components)
        if record.component is not None:
            by_component[record.component].append(record)

    pair_links = parse_pair_links(Path(args.pair_links)) if args.pair_links else {}
    component_pair_medians, component_long_medians = component_pair_medians_for(
        by_component,
        pair_links,
    )
    truth = dict(read_fasta(Path(args.truth), split_name=True)) if args.truth else None

    rows = []
    for diagnostic in csv.DictReader(open(args.diagnostic), delimiter="\t"):
        rows.extend(
            transition_rows(
                diagnostic,
                record_by_name,
                record_kmer_counts,
                component_stats,
                pair_links,
                component_pair_medians,
                component_long_medians,
                truth,
                args.k,
            )
        )

    write_rows(Path(args.out), rows)
    if args.summary:
        write_summary(Path(args.summary), rows, truth is not None)
    return 0


class Record:
    def __init__(self, header: str, seq: str):
        self.header = header
        self.name = header.split()[0]
        self.seq = seq
        self.unitigs = UNITIG_RE.findall(header)
        self.component: str | None = None
        self.len = int_field(header, "len")
        self.parts = int_field(header, "parts")
        self.component_anchor_parts = int_field(header, "component_anchor_parts")
        self.junction_parts = int_field(header, "junction_parts")
        self.stitch_edges = int_field(header, "stitch_edges")
        self.stitch_overlaps = int_field(header, "stitch_overlaps")
        self.bridge_edges = int_field(header, "bridge_edges")
        self.graph_fill_edges = int_field(header, "graph_fill_edges")
        self.min_bridge_support = int_field(header, "min_bridge_support")
        self.bridge_support_sum = int_field(header, "bridge_support_sum")
        self.mean_cov = float_field(header, "mean_cov")


def transition_rows(
    diagnostic: dict[str, str],
    record_by_name: dict[str, Record],
    record_kmer_counts: dict[str, int],
    component_stats: dict[str, dict[str, str]],
    pair_links: dict[tuple[str, str], int],
    component_pair_medians: dict[str, float],
    component_long_medians: dict[str, float],
    truth: dict[str, str] | None,
    k: int,
) -> list[dict[str, str]]:
    transitions = parse_transitions(diagnostic.get("segment_transitions", ""))
    out = []
    for ordinal, transition in enumerate(transitions, 1):
        left = record_by_name.get(transition["left"])
        right = record_by_name.get(transition["right"])
        if left is None or right is None:
            out.append(missing_record_row(diagnostic, transition, ordinal, left, right))
            continue

        left_suffix = int(transition["left_suffix"])
        right_prefix = int(transition["right_prefix"])
        overlap = int(transition["overlap"])
        left_cut = len(left.seq) - left_suffix
        right_start = right_prefix + overlap
        valid_cut = 0 <= left_cut <= len(left.seq) and 0 <= right_start <= len(right.seq)
        candidate_seq = left.seq[:left_cut] + right.seq[right_start:] if valid_cut else ""
        component = left.component if left.component == right.component else ""
        unitigs = left.unitigs + right.unitigs
        distinct_kmers, novel_kmers, singleton_kmers, existing_fraction = kmer_metrics(
            candidate_seq,
            record_kmer_counts,
            k,
        )
        cross = cross_pair_metrics(left.unitigs, right.unitigs, pair_links)
        pair_consistency = pair_consistency_rate(unitigs, pair_links)
        long_pair = long_pair_rate(unitigs, pair_links)
        pair_median = component_pair_medians.get(component, 0.0)
        long_median = component_long_medians.get(component, 0.0)
        direct_pair_support = (
            pair_links.get((left.unitigs[-1], right.unitigs[0]), 0)
            if left.unitigs and right.unitigs
            else 0
        )
        target = truth.get(diagnostic["transcript"]) if truth is not None else None
        truth_hits_list = truth_hits(candidate_seq, truth)
        target_relation = relation_to_target(candidate_seq, target)
        component_row = component_stats.get(component, {})

        out.append(
            {
                "transcript": diagnostic.get("transcript", ""),
                "transcript_length": diagnostic.get("length", ""),
                "diagnostic_status": diagnostic.get("status", ""),
                "diagnostic_category": diagnostic.get("category", ""),
                "boundary_chain_status": diagnostic.get("segment_boundary_chain_status", ""),
                "boundary_chain_extra_bases": diagnostic.get(
                    "segment_boundary_chain_extra_bases",
                    "",
                ),
                "transition_index": str(ordinal),
                "transition_count": diagnostic.get("segment_transition_count", ""),
                "left": left.name,
                "right": right.name,
                "left_class": transition["left_class"],
                "right_class": transition["right_class"],
                "truth_gap": transition["gap"],
                "truth_overlap": transition["overlap"],
                "left_suffix_bases": transition["left_suffix"],
                "right_prefix_bases": transition["right_prefix"],
                "left_cut": str(left_cut),
                "right_start": str(right_start),
                "valid_cut": str(int(valid_cut)),
                "candidate_len": str(len(candidate_seq)),
                "target_relation": target_relation,
                "truth_status": "contained" if truth_hits_list else "uncontained",
                "truth_hits": ",".join(truth_hits_list),
                "same_component": str(int(left.component is not None and left.component == right.component)),
                "component": component,
                "component_unitigs": component_row.get("unitigs", ""),
                "component_branch_points": component_row.get("branch_points", ""),
                "component_sources": component_row.get("sources", ""),
                "component_sinks": component_row.get("sinks", ""),
                "component_internal_pair_links": component_row.get("internal_pair_links", ""),
                "left_len": str(len(left.seq)),
                "right_len": str(len(right.seq)),
                "left_unitigs": str(len(left.unitigs)),
                "right_unitigs": str(len(right.unitigs)),
                "shared_unitigs": str(len(set(left.unitigs) & set(right.unitigs))),
                "left_graph_fill_edges": str(left.graph_fill_edges),
                "right_graph_fill_edges": str(right.graph_fill_edges),
                "left_stitch_edges": str(left.stitch_edges),
                "right_stitch_edges": str(right.stitch_edges),
                "left_junction_parts": str(left.junction_parts),
                "right_junction_parts": str(right.junction_parts),
                "left_min_bridge_support": str(left.min_bridge_support),
                "right_min_bridge_support": str(right.min_bridge_support),
                "min_bridge_support": str(min(left.min_bridge_support, right.min_bridge_support)),
                "left_bridge_support_sum": str(left.bridge_support_sum),
                "right_bridge_support_sum": str(right.bridge_support_sum),
                "left_mean_cov": f"{left.mean_cov:.6g}",
                "right_mean_cov": f"{right.mean_cov:.6g}",
                "coverage_ratio": f"{coverage_ratio(left.mean_cov, right.mean_cov):.6g}",
                "direct_boundary_pair_support": str(direct_pair_support),
                "cross_pair_links": str(cross["links"]),
                "cross_pair_support_sum": str(cross["support_sum"]),
                "cross_pair_support_max": str(cross["support_max"]),
                "cross_pair_support_rate": f"{cross['support_rate']:.6g}",
                "adjacent_pair_rate": f"{adjacent_pair_rate(unitigs, pair_links):.6g}",
                "pair_consistency_rate": f"{pair_consistency:.6g}",
                "long_pair_rate": f"{long_pair:.6g}",
                "component_pair_consistency_median": f"{pair_median:.6g}",
                "component_long_pair_rate_median": f"{long_median:.6g}",
                "pair_consistency_fraction": f"{safe_fraction(pair_consistency, pair_median):.6g}",
                "long_pair_rate_fraction": f"{safe_fraction(long_pair, long_median):.6g}",
                "distinct_kmers": str(distinct_kmers),
                "novel_record_kmers": str(novel_kmers),
                "singleton_record_kmers": str(singleton_kmers),
                "existing_kmer_fraction": f"{existing_fraction:.6g}",
            }
        )
    return out


def parse_transitions(raw: str) -> list[dict[str, str]]:
    transitions = []
    for item in raw.split(";"):
        item = item.strip()
        if not item:
            continue
        match = TRANSITION_RE.fullmatch(item)
        if match is None:
            continue
        fields = match.groupdict()
        left_class, _, right_class = fields["classes"].partition("/")
        transitions.append(
            {
                "left": fields["left"],
                "right": fields["right"],
                "gap": fields["gap"],
                "overlap": fields["overlap"],
                "left_suffix": fields["left_suffix"],
                "right_prefix": fields["right_prefix"],
                "left_class": left_class,
                "right_class": right_class,
            }
        )
    return transitions


def missing_record_row(
    diagnostic: dict[str, str],
    transition: dict[str, str],
    ordinal: int,
    left: Record | None,
    right: Record | None,
) -> dict[str, str]:
    return {
        "transcript": diagnostic.get("transcript", ""),
        "transition_index": str(ordinal),
        "left": transition.get("left", ""),
        "right": transition.get("right", ""),
        "missing_left": str(int(left is None)),
        "missing_right": str(int(right is None)),
    }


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
) -> dict[str, float | int]:
    left_window = left_unitigs[-64:]
    right_window = right_unitigs[:64]
    support_sum = 0
    support_max = 0
    links = 0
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


def iter_kmers(seq: str, k: int):
    if k <= 0 or len(seq) < k:
        return
    for idx in range(len(seq) - k + 1):
        kmer = seq[idx : idx + k]
        if set(kmer) <= BASES:
            yield kmer


def truth_hits(seq: str, truth: dict[str, str] | None) -> list[str]:
    if truth is None or not seq:
        return []
    reverse = revcomp(seq)
    return [name for name, truth_seq in truth.items() if seq in truth_seq or reverse in truth_seq]


def relation_to_target(seq: str, target: str | None) -> str:
    if target is None or not seq:
        return "unknown"
    reverse = revcomp(seq)
    if seq == target or reverse == target:
        return "exact"
    if seq in target or reverse in target:
        return "candidate_in_target"
    if target in seq or target in reverse:
        return "target_in_candidate"
    return "uncontained"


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


def coverage_ratio(left: float, right: float) -> float:
    high = max(left, right)
    low = min(left, right)
    if high <= 0.0:
        return 0.0
    return low / high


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


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "transcript",
        "transcript_length",
        "diagnostic_status",
        "diagnostic_category",
        "boundary_chain_status",
        "boundary_chain_extra_bases",
        "transition_index",
        "transition_count",
        "left",
        "right",
        "left_class",
        "right_class",
        "truth_gap",
        "truth_overlap",
        "left_suffix_bases",
        "right_prefix_bases",
        "left_cut",
        "right_start",
        "valid_cut",
        "candidate_len",
        "target_relation",
        "truth_status",
        "truth_hits",
        "same_component",
        "component",
        "component_unitigs",
        "component_branch_points",
        "component_sources",
        "component_sinks",
        "component_internal_pair_links",
        "left_len",
        "right_len",
        "left_unitigs",
        "right_unitigs",
        "shared_unitigs",
        "left_graph_fill_edges",
        "right_graph_fill_edges",
        "left_stitch_edges",
        "right_stitch_edges",
        "left_junction_parts",
        "right_junction_parts",
        "left_min_bridge_support",
        "right_min_bridge_support",
        "min_bridge_support",
        "left_bridge_support_sum",
        "right_bridge_support_sum",
        "left_mean_cov",
        "right_mean_cov",
        "coverage_ratio",
        "direct_boundary_pair_support",
        "cross_pair_links",
        "cross_pair_support_sum",
        "cross_pair_support_max",
        "cross_pair_support_rate",
        "adjacent_pair_rate",
        "pair_consistency_rate",
        "long_pair_rate",
        "component_pair_consistency_median",
        "component_long_pair_rate_median",
        "pair_consistency_fraction",
        "long_pair_rate_fraction",
        "distinct_kmers",
        "novel_record_kmers",
        "singleton_record_kmers",
        "existing_kmer_fraction",
    ]
    with path.open("w") as handle:
        handle.write("\t".join(fields) + "\n")
        for row in rows:
            handle.write("\t".join(row.get(field, "") for field in fields) + "\n")


def write_summary(path: Path, rows: list[dict[str, str]], has_truth: bool) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        handle.write("metric\tvalue\n")
        handle.write(f"transition_rows\t{len(rows)}\n")
        handle.write(f"same_component_rows\t{sum(row.get('same_component') == '1' for row in rows)}\n")
        for status in sorted({row.get("boundary_chain_status", "") for row in rows}):
            if status:
                count = sum(row.get("boundary_chain_status") == status for row in rows)
                handle.write(f"boundary_chain_status_{status}\t{count}\n")
        if has_truth:
            contained = [row for row in rows if row.get("truth_status") == "contained"]
            uncontained = [row for row in rows if row.get("truth_status") == "uncontained"]
            handle.write(f"truth_contained_rows\t{len(contained)}\n")
            handle.write(f"truth_uncontained_rows\t{len(uncontained)}\n")
            for label, subset in [("contained", contained), ("uncontained", uncontained)]:
                handle.write(
                    f"{label}_zero_novel_rows\t"
                    f"{sum(int(row.get('novel_record_kmers', '0') or 0) == 0 for row in subset)}\n"
                )
                handle.write(
                    f"{label}_positive_direct_pair_rows\t"
                    f"{sum(int(row.get('direct_boundary_pair_support', '0') or 0) > 0 for row in subset)}\n"
                )
                handle.write(
                    f"{label}_positive_cross_pair_rows\t"
                    f"{sum(int(row.get('cross_pair_support_sum', '0') or 0) > 0 for row in subset)}\n"
                )
                handle.write(
                    f"{label}_min_overlap\t{min_numeric(subset, 'truth_overlap')}\n"
                )
                handle.write(
                    f"{label}_max_left_suffix_bases\t"
                    f"{max_numeric(subset, 'left_suffix_bases')}\n"
                )


def min_numeric(rows: list[dict[str, str]], field: str) -> str:
    values = [float(row[field]) for row in rows if row.get(field) not in (None, "")]
    return f"{min(values):.6g}" if values else ""


def max_numeric(rows: list[dict[str, str]], field: str) -> str:
    values = [float(row[field]) for row in rows if row.get(field) not in (None, "")]
    return f"{max(values):.6g}" if values else ""


if __name__ == "__main__":
    raise SystemExit(main())
