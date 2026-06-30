#!/usr/bin/env python3
"""Classify high-k-mer assembly records by their best truth structural relation."""

from __future__ import annotations

import argparse
import csv
import difflib
from collections.abc import Callable
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True, help="truth transcript FASTA")
    parser.add_argument("--assembly", required=True, help="assembly/component FASTA")
    parser.add_argument("--confidence-truth", required=True, help="joined confidence/truth TSV")
    parser.add_argument("--out", required=True, help="per-record structural diagnostics TSV")
    parser.add_argument("--summary-out", help="optional structure-class summary TSV")
    parser.add_argument(
        "--filter-summary-out",
        help="optional truth-labeled summary of simple truth-free structural filters",
    )
    parser.add_argument("--min-truth-kmer-precision", type=float, default=0.95)
    parser.add_argument("--terminal-gap-min-bases", type=int, default=25)
    parser.add_argument("--internal-gap-min-bases", type=int, default=25)
    parser.add_argument("--only-uncontained", action="store_true")
    args = parser.parse_args()

    truth = read_fasta(Path(args.truth))
    assembly = read_fasta(Path(args.assembly))
    rows = read_tsv(Path(args.confidence_truth))
    diagnostics = [
        diagnose_row(
            row,
            assembly,
            truth,
            args.terminal_gap_min_bases,
            args.internal_gap_min_bases,
        )
        for row in rows
        if include_row(row, args.min_truth_kmer_precision, args.only_uncontained)
    ]
    fields = diagnostic_fields()
    write_tsv(Path(args.out), diagnostics, fields)
    if args.summary_out:
        write_tsv(Path(args.summary_out), summarize(diagnostics), summary_fields())
    if args.filter_summary_out:
        write_tsv(
            Path(args.filter_summary_out),
            summarize_filter_candidates(diagnostics),
            filter_summary_fields(),
        )
    return 0


def include_row(row: dict[str, str], min_precision: float, only_uncontained: bool) -> bool:
    if only_uncontained and row.get("truth_status") != "uncontained":
        return False
    precision = numeric(row.get("truth_truth_kmer_precision"))
    return precision is not None and precision >= min_precision


def diagnose_row(
    row: dict[str, str],
    assembly: dict[str, str],
    truth: dict[str, str],
    terminal_gap_min_bases: int,
    internal_gap_min_bases: int,
) -> dict[str, str]:
    record_id = row.get("record_id", "")
    truth_id = row.get("truth_best_truth_kmer_transcript", "")
    record_seq = assembly.get(record_id, "")
    exact_hit = pick_exact_hit(row, truth_id, truth)
    if exact_hit is not None:
        truth_id = exact_hit.truth_id
        truth_seq = truth.get(truth_id, "")
        alignment = exact_hit_alignment(record_seq, truth_seq, exact_hit)
    else:
        truth_seq = truth.get(truth_id, "")
        alignment = best_orientation_alignment(record_seq, truth_seq)
    missing_truth_side = classify_missing_truth_side(alignment, terminal_gap_min_bases)
    terminal_truth_gap = alignment.left_truth_gap + alignment.right_truth_gap
    max_terminal_truth_gap = max(alignment.left_truth_gap, alignment.right_truth_gap)
    internal_gaps = summarize_internal_gaps(alignment.blocks, internal_gap_min_bases)
    internal_edit_bases = max(
        alignment.internal_record_unaligned,
        alignment.internal_truth_unaligned,
    )
    result = {
        "record_id": record_id,
        "tier": row.get("tier", ""),
        "truth_status": row.get("truth_status", ""),
        "score": row.get("score", ""),
        "component_id": row.get("component_id", ""),
        "component_record_len": row.get("len", ""),
        "unitigs": row.get("unitigs", ""),
        "parts": row.get("parts", ""),
        "bridge_edges": row.get("bridge_edges", ""),
        "graph_fill_edges": row.get("graph_fill_edges", ""),
        "graph_fill_fraction": row.get("graph_fill_fraction", ""),
        "min_bridge_support": row.get("min_bridge_support", ""),
        "bridge_support_sum": row.get("bridge_support_sum", ""),
        "bridge_support_density": row.get("bridge_support_density", ""),
        "junction_edges": row.get("junction_edges", ""),
        "direct_junction_pair_support_sum": row.get("direct_junction_pair_support_sum", ""),
        "min_direct_junction_pair_support": row.get("min_direct_junction_pair_support", ""),
        "zero_direct_junction_pair_edges": row.get("zero_direct_junction_pair_edges", ""),
        "low_direct_junction_pair_edges": row.get("low_direct_junction_pair_edges", ""),
        "spanning_junction_pair_support_sum": row.get("spanning_junction_pair_support_sum", ""),
        "min_spanning_junction_pair_support": row.get("min_spanning_junction_pair_support", ""),
        "zero_spanning_junction_pair_edges": row.get("zero_spanning_junction_pair_edges", ""),
        "low_spanning_junction_pair_edges": row.get("low_spanning_junction_pair_edges", ""),
        "exact_internal_delete_sources": row.get("exact_internal_delete_sources", ""),
        "best_exact_internal_delete_source_record_id": row.get(
            "best_exact_internal_delete_source_record_id", ""
        ),
        "best_exact_internal_delete_source_target_records": row.get(
            "best_exact_internal_delete_source_target_records", ""
        ),
        "best_exact_internal_delete_source_target_abundance_fraction_sum": row.get(
            "best_exact_internal_delete_source_target_abundance_fraction_sum", ""
        ),
        "exact_internal_delete_source_target_to_source_abundance_fraction_ratio": row.get(
            "exact_internal_delete_source_target_to_source_abundance_fraction_ratio", ""
        ),
        "exact_internal_delete_target_fraction_of_source_targets": row.get(
            "exact_internal_delete_target_fraction_of_source_targets", ""
        ),
        "exact_internal_delete_source_target_abundance_fraction_rank": row.get(
            "exact_internal_delete_source_target_abundance_fraction_rank", ""
        ),
        "max_exact_internal_delete_bases": row.get("max_exact_internal_delete_bases", ""),
        "best_exact_internal_delete_anchor_bases": row.get(
            "best_exact_internal_delete_anchor_bases", ""
        ),
        "best_exact_internal_delete_source_len": row.get(
            "best_exact_internal_delete_source_len", ""
        ),
        "best_exact_internal_delete_source_abundance": row.get(
            "best_exact_internal_delete_source_abundance", ""
        ),
        "best_exact_internal_delete_source_abundance_fraction": row.get(
            "best_exact_internal_delete_source_abundance_fraction", ""
        ),
        "exact_internal_delete_abundance_ratio": row.get(
            "exact_internal_delete_abundance_ratio", ""
        ),
        "exact_internal_delete_abundance_fraction_ratio": row.get(
            "exact_internal_delete_abundance_fraction_ratio", ""
        ),
        "best_exact_internal_delete_segment_kmers": row.get(
            "best_exact_internal_delete_segment_kmers", ""
        ),
        "best_exact_internal_delete_segment_component_unique_kmers": row.get(
            "best_exact_internal_delete_segment_component_unique_kmers", ""
        ),
        "best_exact_internal_delete_segment_component_shared_kmers": row.get(
            "best_exact_internal_delete_segment_component_shared_kmers", ""
        ),
        "best_exact_internal_delete_segment_target_shared_kmers": row.get(
            "best_exact_internal_delete_segment_target_shared_kmers", ""
        ),
        "best_exact_internal_delete_segment_component_unique_fraction": row.get(
            "best_exact_internal_delete_segment_component_unique_fraction", ""
        ),
        "best_exact_internal_delete_segment_target_shared_fraction": row.get(
            "best_exact_internal_delete_segment_target_shared_fraction", ""
        ),
        "best_exact_internal_delete_segment_unitigs": row.get(
            "best_exact_internal_delete_segment_unitigs", ""
        ),
        "best_exact_internal_delete_segment_left_pair_support": row.get(
            "best_exact_internal_delete_segment_left_pair_support", ""
        ),
        "best_exact_internal_delete_segment_right_pair_support": row.get(
            "best_exact_internal_delete_segment_right_pair_support", ""
        ),
        "best_exact_internal_delete_segment_min_pair_support": row.get(
            "best_exact_internal_delete_segment_min_pair_support", ""
        ),
        "best_exact_internal_delete_segment_pair_support_sum": row.get(
            "best_exact_internal_delete_segment_pair_support_sum", ""
        ),
        "best_exact_internal_delete_skip_pair_support": row.get(
            "best_exact_internal_delete_skip_pair_support", ""
        ),
        "exact_internal_delete_skip_to_segment_pair_support_ratio": row.get(
            "exact_internal_delete_skip_to_segment_pair_support_ratio", ""
        ),
        "exact_internal_delete_fit_error": row.get(
            "exact_internal_delete_fit_error", ""
        ),
        "exact_internal_delete_without_target_fit_error": row.get(
            "exact_internal_delete_without_target_fit_error", ""
        ),
        "exact_internal_delete_without_source_fit_error": row.get(
            "exact_internal_delete_without_source_fit_error", ""
        ),
        "exact_internal_delete_without_target_fit_error_ratio": row.get(
            "exact_internal_delete_without_target_fit_error_ratio", ""
        ),
        "exact_internal_delete_without_source_fit_error_ratio": row.get(
            "exact_internal_delete_without_source_fit_error_ratio", ""
        ),
        "exact_internal_delete_source_to_target_fit_error_ratio": row.get(
            "exact_internal_delete_source_to_target_fit_error_ratio", ""
        ),
        "mean_cov": row.get("mean_cov", ""),
        "truth_kmer_precision": row.get("truth_truth_kmer_precision", ""),
        "best_truth_kmer_coverage": row.get("truth_best_truth_kmer_coverage", ""),
        "best_truth_transcript": truth_id,
        "orientation": alignment.orientation,
        "record_len": str(len(record_seq)),
        "truth_len": str(len(truth_seq)),
        "aligned_bases": str(alignment.aligned_bases),
        "record_aligned_fraction": format_float(ratio(alignment.aligned_bases, len(record_seq))),
        "truth_aligned_fraction": format_float(ratio(alignment.aligned_bases, len(truth_seq))),
        "left_record_overhang": str(alignment.left_record_overhang),
        "right_record_overhang": str(alignment.right_record_overhang),
        "left_truth_gap": str(alignment.left_truth_gap),
        "right_truth_gap": str(alignment.right_truth_gap),
        "missing_truth_side": missing_truth_side,
        "terminal_truth_gap_bases": str(terminal_truth_gap),
        "max_terminal_truth_gap_bases": str(max_terminal_truth_gap),
        "internal_record_unaligned": str(alignment.internal_record_unaligned),
        "internal_truth_unaligned": str(alignment.internal_truth_unaligned),
        "internal_edit_bases": str(internal_edit_bases),
        "internal_record_gap_count": str(internal_gaps.record_gap_count),
        "internal_truth_gap_count": str(internal_gaps.truth_gap_count),
        "large_internal_record_gap_count": str(internal_gaps.large_record_gap_count),
        "large_internal_truth_gap_count": str(internal_gaps.large_truth_gap_count),
        "max_internal_record_gap_bases": str(internal_gaps.max_record_gap_bases),
        "max_internal_truth_gap_bases": str(internal_gaps.max_truth_gap_bases),
        "internal_gap_class": internal_gaps.gap_class,
        "alignment_blocks": str(len(alignment.blocks)),
        "max_block_bases": str(max((block.size for block in alignment.blocks), default=0)),
        "structure_class": structure_class(row, alignment, len(record_seq), len(truth_seq)),
        "pair_consistency_rate": row.get("pair_consistency_rate", ""),
        "long_pair_rate": row.get("long_pair_rate", ""),
        "fit_abundance_fraction": row.get("fit_abundance_fraction", ""),
        "fit_residual_fraction": row.get("fit_residual_fraction", ""),
        "patch_class": row.get("patch_class", ""),
        "path": row.get("path", ""),
    }
    return result


class AlignmentSummary:
    def __init__(
        self,
        orientation: str,
        blocks: list[difflib.Match],
        aligned_bases: int,
        left_record_overhang: int,
        right_record_overhang: int,
        left_truth_gap: int,
        right_truth_gap: int,
        internal_record_unaligned: int,
        internal_truth_unaligned: int,
    ):
        self.orientation = orientation
        self.blocks = blocks
        self.aligned_bases = aligned_bases
        self.left_record_overhang = left_record_overhang
        self.right_record_overhang = right_record_overhang
        self.left_truth_gap = left_truth_gap
        self.right_truth_gap = right_truth_gap
        self.internal_record_unaligned = internal_record_unaligned
        self.internal_truth_unaligned = internal_truth_unaligned


class TruthHit:
    def __init__(self, truth_id: str, start: int, end: int, orientation: str):
        self.truth_id = truth_id
        self.start = start
        self.end = end
        self.orientation = orientation


class InternalGapSummary:
    def __init__(
        self,
        record_gap_count: int,
        truth_gap_count: int,
        large_record_gap_count: int,
        large_truth_gap_count: int,
        max_record_gap_bases: int,
        max_truth_gap_bases: int,
        gap_class: str,
    ):
        self.record_gap_count = record_gap_count
        self.truth_gap_count = truth_gap_count
        self.large_record_gap_count = large_record_gap_count
        self.large_truth_gap_count = large_truth_gap_count
        self.max_record_gap_bases = max_record_gap_bases
        self.max_truth_gap_bases = max_truth_gap_bases
        self.gap_class = gap_class


def pick_exact_hit(
    row: dict[str, str], preferred_truth_id: str, truth: dict[str, str]
) -> TruthHit | None:
    if row.get("truth_status") != "truth_contained":
        return None
    hits = parse_truth_hits(row.get("truth_hits", ""))
    if not hits:
        return None
    for hit in hits:
        if hit.truth_id == preferred_truth_id and hit.truth_id in truth:
            return hit
    for hit in hits:
        if hit.truth_id in truth:
            return hit
    return None


def parse_truth_hits(raw: str) -> list[TruthHit]:
    hits = []
    for item in raw.split(";"):
        if not item:
            continue
        try:
            truth_id, interval, orientation = item.rsplit(":", 2)
            start_raw, end_raw = interval.split("-", 1)
            start = int(start_raw)
            end = int(end_raw)
        except ValueError:
            continue
        hits.append(TruthHit(truth_id, start, end, orientation))
    return hits


def summarize_internal_gaps(
    blocks: list[difflib.Match], min_large_gap_bases: int
) -> InternalGapSummary:
    record_gaps = []
    truth_gaps = []
    for left, right in zip(blocks, blocks[1:]):
        record_gap = max(0, right.a - (left.a + left.size))
        truth_gap = max(0, right.b - (left.b + left.size))
        if record_gap:
            record_gaps.append(record_gap)
        if truth_gap:
            truth_gaps.append(truth_gap)
    record_gap_count = len(record_gaps)
    truth_gap_count = len(truth_gaps)
    max_record_gap = max(record_gaps, default=0)
    max_truth_gap = max(truth_gaps, default=0)
    if not record_gaps and not truth_gaps:
        gap_class = "no_internal_gap"
    elif truth_gaps and not record_gaps:
        gap_class = "truth_deletion_like"
    elif record_gaps and not truth_gaps:
        gap_class = "record_insertion_like"
    else:
        gap_class = "mixed_internal_gaps"
    return InternalGapSummary(
        record_gap_count,
        truth_gap_count,
        sum(1 for gap in record_gaps if gap >= min_large_gap_bases),
        sum(1 for gap in truth_gaps if gap >= min_large_gap_bases),
        max_record_gap,
        max_truth_gap,
        gap_class,
    )


def exact_hit_alignment(
    record_seq: str, truth_seq: str, hit: TruthHit
) -> AlignmentSummary:
    record_len = len(record_seq)
    truth_len = len(truth_seq)
    start = min(max(hit.start, 0), truth_len)
    end = min(max(hit.end, start), truth_len)
    aligned_bases = min(record_len, end - start)
    blocks = [difflib.Match(0, start, aligned_bases)] if aligned_bases else []
    return AlignmentSummary(
        hit.orientation,
        blocks,
        aligned_bases,
        0,
        max(0, record_len - aligned_bases),
        start,
        truth_len - end,
        max(0, record_len - aligned_bases),
        max(0, (end - start) - aligned_bases),
    )


def best_orientation_alignment(record_seq: str, truth_seq: str) -> AlignmentSummary:
    forward = summarize_alignment(record_seq, truth_seq, "+")
    reverse = summarize_alignment(revcomp(record_seq), truth_seq, "-")
    forward_score = (forward.aligned_bases, -forward.internal_record_unaligned)
    reverse_score = (reverse.aligned_bases, -reverse.internal_record_unaligned)
    return reverse if reverse_score > forward_score else forward


def summarize_alignment(record_seq: str, truth_seq: str, orientation: str) -> AlignmentSummary:
    if not record_seq or not truth_seq:
        return AlignmentSummary(orientation, [], 0, 0, 0, 0, 0, 0, 0)
    matcher = difflib.SequenceMatcher(None, record_seq, truth_seq, autojunk=False)
    blocks = [block for block in matcher.get_matching_blocks() if block.size > 0]
    if not blocks:
        return AlignmentSummary(
            orientation,
            [],
            0,
            len(record_seq),
            len(record_seq),
            len(truth_seq),
            len(truth_seq),
            len(record_seq),
            len(truth_seq),
        )
    aligned = sum(block.size for block in blocks)
    first = blocks[0]
    last = blocks[-1]
    left_record = first.a
    right_record = len(record_seq) - (last.a + last.size)
    left_truth = first.b
    right_truth = len(truth_seq) - (last.b + last.size)
    span_record = (last.a + last.size) - first.a
    span_truth = (last.b + last.size) - first.b
    return AlignmentSummary(
        orientation,
        blocks,
        aligned,
        left_record,
        right_record,
        left_truth,
        right_truth,
        max(0, span_record - aligned),
        max(0, span_truth - aligned),
    )


def structure_class(
    row: dict[str, str], alignment: AlignmentSummary, record_len: int, truth_len: int
) -> str:
    if row.get("truth_status") == "truth_contained":
        return "exact_truth_contained"
    if row.get("truth_status") == "contains_truth":
        return "contains_truth_with_extra"
    record_fraction = ratio(alignment.aligned_bases, record_len)
    truth_fraction = ratio(alignment.aligned_bases, truth_len)
    terminal_only = (
        alignment.internal_record_unaligned == 0 and alignment.internal_truth_unaligned == 0
    )
    if record_fraction >= 0.95 and truth_fraction >= 0.95 and terminal_only:
        return "terminal_overhang_or_truncation"
    if record_fraction >= 0.90 and truth_fraction >= 0.90:
        return "near_full_internal_variant"
    if record_fraction >= 0.90 and truth_fraction < 0.90:
        return "truth_fragment"
    if record_fraction >= 0.75 and truth_fraction >= 0.75:
        return "partial_internal_variant"
    return "low_structural_similarity"


def classify_missing_truth_side(
    alignment: AlignmentSummary, terminal_gap_min_bases: int
) -> str:
    left_missing = alignment.left_truth_gap >= terminal_gap_min_bases
    right_missing = alignment.right_truth_gap >= terminal_gap_min_bases
    if left_missing and right_missing:
        return "both"
    if left_missing:
        return "left"
    if right_missing:
        return "right"
    return "none"


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups: dict[tuple[str, str, str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        groups.setdefault(
            (
                row["truth_status"],
                row["tier"],
                row["structure_class"],
                row["missing_truth_side"],
                row["internal_gap_class"],
            ),
            [],
        ).append(row)
    summary = []
    for (truth_status, tier, structure, missing_side, gap_class), items in sorted(
        groups.items()
    ):
        summary.append(
            {
                "truth_status": truth_status,
                "tier": tier,
                "structure_class": structure,
                "missing_truth_side": missing_side,
                "internal_gap_class": gap_class,
                "records": str(len(items)),
                "truth_kmer_precision_median": format_float(
                    median_numeric(items, "truth_kmer_precision")
                ),
                "record_aligned_fraction_median": format_float(
                    median_numeric(items, "record_aligned_fraction")
                ),
                "truth_aligned_fraction_median": format_float(
                    median_numeric(items, "truth_aligned_fraction")
                ),
                "internal_record_unaligned_median": format_float(
                    median_numeric(items, "internal_record_unaligned")
                ),
                "internal_truth_unaligned_median": format_float(
                    median_numeric(items, "internal_truth_unaligned")
                ),
                "terminal_truth_gap_bases_median": format_float(
                    median_numeric(items, "terminal_truth_gap_bases")
                ),
                "max_terminal_truth_gap_bases_median": format_float(
                    median_numeric(items, "max_terminal_truth_gap_bases")
                ),
                "internal_edit_bases_median": format_float(
                    median_numeric(items, "internal_edit_bases")
                ),
                "internal_truth_gap_count_median": format_float(
                    median_numeric(items, "internal_truth_gap_count")
                ),
                "large_internal_truth_gap_count_median": format_float(
                    median_numeric(items, "large_internal_truth_gap_count")
                ),
                "max_internal_truth_gap_bases_median": format_float(
                    median_numeric(items, "max_internal_truth_gap_bases")
                ),
                "fit_residual_fraction_median": format_float(
                    median_numeric(items, "fit_residual_fraction")
                ),
            }
        )
    return summary


def summarize_filter_candidates(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    summaries = []
    records = len(rows)
    target = sum(1 for row in rows if is_target_deletion_like(row))
    truth_supported = sum(1 for row in rows if is_truth_supported(row))
    other_uncontained = sum(1 for row in rows if is_other_uncontained(row))
    for name, predicate in structural_filter_candidates():
        dropped = [row for row in rows if predicate(row)]
        if not dropped:
            continue
        dropped_records = len(dropped)
        dropped_target = sum(1 for row in dropped if is_target_deletion_like(row))
        dropped_truth_supported = sum(1 for row in dropped if is_truth_supported(row))
        dropped_other_uncontained = sum(1 for row in dropped if is_other_uncontained(row))
        summaries.append(
            {
                "filter": name,
                "records": str(records),
                "dropped_records": str(dropped_records),
                "kept_records": str(records - dropped_records),
                "target_records": str(target),
                "dropped_target_records": str(dropped_target),
                "target_drop_rate": format_float(ratio(dropped_target, target)),
                "truth_supported_records": str(truth_supported),
                "dropped_truth_supported_records": str(dropped_truth_supported),
                "truth_supported_drop_rate": format_float(
                    ratio(dropped_truth_supported, truth_supported)
                ),
                "other_uncontained_records": str(other_uncontained),
                "dropped_other_uncontained_records": str(dropped_other_uncontained),
                "other_uncontained_drop_rate": format_float(
                    ratio(dropped_other_uncontained, other_uncontained)
                ),
                "drop_precision": format_float(ratio(dropped_target, dropped_records)),
                "score": format_float(
                    ratio(dropped_target, target)
                    - ratio(dropped_truth_supported, truth_supported)
                ),
            }
        )
    summaries.sort(
        key=lambda row: (
            -numeric_or_zero(row["score"]),
            -numeric_or_zero(row["target_drop_rate"]),
            numeric_or_zero(row["truth_supported_drop_rate"]),
            row["filter"],
        )
    )
    for rank, row in enumerate(summaries, start=1):
        row["rank"] = str(rank)
    return summaries


def structural_filter_candidates() -> list[tuple[str, Callable[[dict[str, str]], bool]]]:
    candidates = []
    tier_groups = {
        "soft": {"soft"},
        "soft_or_normal": {"soft", "normal"},
        "any": None,
    }
    for tier_name, tiers in tier_groups.items():
        for max_abundance in [0.0, 0.001, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2]:
            name = f"{tier_name}:fit_abundance_fraction<={max_abundance}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, max_abundance=max_abundance: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("fit_abundance_fraction")) <= max_abundance,
                )
            )
            for min_residual in [0.15, 0.2, 0.25, 0.3, 0.35]:
                name = (
                    f"{tier_name}:fit_abundance_fraction<={max_abundance}"
                    f"+fit_residual_fraction>={min_residual}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, max_abundance=max_abundance, min_residual=min_residual: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("fit_abundance_fraction")) <= max_abundance
                        and numeric_or_zero(row.get("fit_residual_fraction")) >= min_residual,
                    )
                )
            for min_pair_rate in [100.0, 200.0, 300.0, 500.0]:
                name = (
                    f"{tier_name}:fit_abundance_fraction<={max_abundance}"
                    f"+pair_consistency_rate>={min_pair_rate}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, max_abundance=max_abundance, min_pair_rate=min_pair_rate: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("fit_abundance_fraction")) <= max_abundance
                        and numeric_or_zero(row.get("pair_consistency_rate")) >= min_pair_rate,
                    )
                )
        for min_residual in [0.15, 0.2, 0.25, 0.3, 0.35]:
            name = f"{tier_name}:fit_residual_fraction>={min_residual}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, min_residual=min_residual: tier_matches(row, tiers)
                    and numeric_or_zero(row.get("fit_residual_fraction")) >= min_residual,
                )
            )
        for min_pair_rate in [100.0, 200.0, 300.0, 500.0]:
            name = f"{tier_name}:pair_consistency_rate>={min_pair_rate}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, min_pair_rate=min_pair_rate: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("pair_consistency_rate")) >= min_pair_rate,
                )
            )
        for max_bridge_density in [10.0, 25.0, 50.0, 100.0]:
            name = f"{tier_name}:bridge_support_density<={max_bridge_density}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, max_bridge_density=max_bridge_density: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("bridge_support_density"))
                    <= max_bridge_density,
                )
            )
        for min_graph_fill in [0.1, 0.25, 0.5, 0.75]:
            name = f"{tier_name}:graph_fill_fraction>={min_graph_fill}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, min_graph_fill=min_graph_fill: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("graph_fill_fraction")) >= min_graph_fill,
                )
            )
        for max_min_support in [0.0, 1.0, 2.0, 5.0, 10.0, 20.0]:
            name = f"{tier_name}:min_spanning_junction_pair_support<={max_min_support}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, max_min_support=max_min_support: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("min_spanning_junction_pair_support"))
                    <= max_min_support,
                )
            )
        for min_zero_edges in [1.0, 2.0, 3.0, 5.0]:
            name = f"{tier_name}:zero_spanning_junction_pair_edges>={min_zero_edges}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, min_zero_edges=min_zero_edges: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("zero_spanning_junction_pair_edges"))
                    >= min_zero_edges,
                )
            )
        for min_low_edges in [1.0, 2.0, 3.0, 5.0]:
            name = f"{tier_name}:low_spanning_junction_pair_edges>={min_low_edges}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, min_low_edges=min_low_edges: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("low_spanning_junction_pair_edges"))
                    >= min_low_edges,
                )
            )
        for max_min_direct in [0.0, 1.0, 2.0, 5.0, 10.0]:
            name = f"{tier_name}:min_direct_junction_pair_support<={max_min_direct}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, max_min_direct=max_min_direct: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("min_direct_junction_pair_support"))
                    <= max_min_direct,
                )
            )
        for min_residual in [0.15, 0.2, 0.25, 0.3, 0.35]:
            for max_min_direct in [0.0, 1.0, 2.0, 5.0, 10.0]:
                name = (
                    f"{tier_name}:fit_residual_fraction>={min_residual}"
                    f"+min_direct_junction_pair_support<={max_min_direct}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_residual=min_residual, max_min_direct=max_min_direct: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("fit_residual_fraction")) >= min_residual
                        and numeric_or_zero(row.get("min_direct_junction_pair_support"))
                        <= max_min_direct,
                    )
                )
            for max_min_support in [5.0, 10.0, 20.0]:
                name = (
                    f"{tier_name}:fit_residual_fraction>={min_residual}"
                    f"+min_spanning_junction_pair_support<={max_min_support}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_residual=min_residual, max_min_support=max_min_support: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("fit_residual_fraction")) >= min_residual
                        and numeric_or_zero(row.get("min_spanning_junction_pair_support"))
                        <= max_min_support,
                    )
                )
        for max_abundance in [0.0, 0.005, 0.02, 0.05, 0.1, 0.2]:
            for min_residual in [0.15, 0.2, 0.25]:
                for max_min_direct in [0.0, 2.0, 5.0]:
                    name = (
                        f"{tier_name}:fit_abundance_fraction<={max_abundance}"
                        f"+fit_residual_fraction>={min_residual}"
                        f"+min_direct_junction_pair_support<={max_min_direct}"
                    )
                    candidates.append(
                        (
                            name,
                            lambda row, tiers=tiers, max_abundance=max_abundance, min_residual=min_residual, max_min_direct=max_min_direct: tier_matches(
                                row, tiers
                            )
                            and numeric_or_zero(row.get("fit_abundance_fraction"))
                            <= max_abundance
                            and numeric_or_zero(row.get("fit_residual_fraction"))
                            >= min_residual
                            and numeric_or_zero(row.get("min_direct_junction_pair_support"))
                            <= max_min_direct,
                        )
                    )
                for max_min_support in [5.0, 10.0, 20.0]:
                    name = (
                        f"{tier_name}:fit_abundance_fraction<={max_abundance}"
                        f"+fit_residual_fraction>={min_residual}"
                        f"+min_spanning_junction_pair_support<={max_min_support}"
                    )
                    candidates.append(
                        (
                            name,
                            lambda row, tiers=tiers, max_abundance=max_abundance, min_residual=min_residual, max_min_support=max_min_support: tier_matches(
                                row, tiers
                            )
                            and numeric_or_zero(row.get("fit_abundance_fraction"))
                            <= max_abundance
                            and numeric_or_zero(row.get("fit_residual_fraction"))
                            >= min_residual
                            and numeric_or_zero(row.get("min_spanning_junction_pair_support"))
                            <= max_min_support,
                        )
                    )
        for min_deleted_bases in [80.0, 120.0, 160.0, 200.0, 240.0, 280.0]:
            name = f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
            candidates.append(
                (
                    name,
                    lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases: tier_matches(
                        row, tiers
                    )
                    and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                    >= min_deleted_bases,
                )
            )
            for max_abundance in [0.0, 0.005, 0.02, 0.05, 0.1, 0.2]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+fit_abundance_fraction<={max_abundance}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, max_abundance=max_abundance: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(row.get("fit_abundance_fraction")) <= max_abundance,
                    )
                )
            for max_ratio in [0.001, 0.005, 0.01, 0.05, 0.1, 0.2, 0.5]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+exact_internal_delete_abundance_fraction_ratio<={max_ratio}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, max_ratio=max_ratio: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(
                            row.get("exact_internal_delete_abundance_fraction_ratio")
                        )
                        <= max_ratio,
                    )
                )
            for min_source_targets in [2.0, 3.0, 5.0]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+source_target_records>={min_source_targets}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_source_targets=min_source_targets: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(
                            row.get("best_exact_internal_delete_source_target_records")
                        )
                        >= min_source_targets,
                    )
                )
                for max_target_fraction in [0.05, 0.1, 0.2, 0.5]:
                    name = (
                        f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                        f"+source_target_records>={min_source_targets}"
                        f"+target_fraction_of_source_targets<={max_target_fraction}"
                    )
                    candidates.append(
                        (
                            name,
                            lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_source_targets=min_source_targets, max_target_fraction=max_target_fraction: tier_matches(
                                row, tiers
                            )
                            and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                            >= min_deleted_bases
                            and numeric_or_zero(
                                row.get("best_exact_internal_delete_source_target_records")
                            )
                            >= min_source_targets
                            and numeric_or_zero(
                                row.get(
                                    "exact_internal_delete_target_fraction_of_source_targets"
                                )
                            )
                            <= max_target_fraction,
                        )
                    )
                for min_rank in [2.0, 3.0, 5.0]:
                    name = (
                        f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                        f"+source_target_records>={min_source_targets}"
                        f"+source_target_rank>={min_rank}"
                    )
                    candidates.append(
                        (
                            name,
                            lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_source_targets=min_source_targets, min_rank=min_rank: tier_matches(
                                row, tiers
                            )
                            and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                            >= min_deleted_bases
                            and numeric_or_zero(
                                row.get("best_exact_internal_delete_source_target_records")
                            )
                            >= min_source_targets
                            and numeric_or_zero(
                                row.get(
                                    "exact_internal_delete_source_target_abundance_fraction_rank"
                                )
                            )
                            >= min_rank,
                        )
                    )
            for max_source_targets in [1.0, 2.0]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+source_target_records<={max_source_targets}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, max_source_targets=max_source_targets: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(
                            row.get("best_exact_internal_delete_source_target_records")
                        )
                        <= max_source_targets,
                    )
                )
                for max_ratio in [0.001, 0.005, 0.01, 0.05, 0.1, 0.2, 0.5]:
                    name = (
                        f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                        f"+source_target_records<={max_source_targets}"
                        f"+exact_internal_delete_abundance_fraction_ratio<={max_ratio}"
                    )
                    candidates.append(
                        (
                            name,
                            lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, max_source_targets=max_source_targets, max_ratio=max_ratio: tier_matches(
                                row, tiers
                            )
                            and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                            >= min_deleted_bases
                            and numeric_or_zero(
                                row.get("best_exact_internal_delete_source_target_records")
                            )
                            <= max_source_targets
                            and numeric_or_zero(
                                row.get(
                                    "exact_internal_delete_abundance_fraction_ratio"
                                )
                            )
                            <= max_ratio,
                        )
                    )
            for min_unique_fraction in [0.8, 0.95, 1.0]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+deleted_segment_component_unique_fraction>={min_unique_fraction}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_unique_fraction=min_unique_fraction: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(
                            row.get(
                                "best_exact_internal_delete_segment_component_unique_fraction"
                            )
                        )
                        >= min_unique_fraction,
                    )
                )
            for max_target_shared_fraction in [0.0, 0.01, 0.05]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+deleted_segment_target_shared_fraction<={max_target_shared_fraction}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, max_target_shared_fraction=max_target_shared_fraction: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(
                            row.get("best_exact_internal_delete_segment_target_shared_fraction")
                        )
                        <= max_target_shared_fraction,
                    )
                )
            for min_segment_support in [1.0, 5.0, 10.0, 20.0, 50.0]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+deleted_segment_min_pair_support>={min_segment_support}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_segment_support=min_segment_support: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(
                            row.get("best_exact_internal_delete_segment_min_pair_support")
                        )
                        >= min_segment_support,
                    )
                )
                for max_skip_ratio in [0.0, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0]:
                    name = (
                        f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                        f"+deleted_segment_min_pair_support>={min_segment_support}"
                        f"+skip_to_segment_pair_support_ratio<={max_skip_ratio}"
                    )
                    candidates.append(
                        (
                            name,
                            lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_segment_support=min_segment_support, max_skip_ratio=max_skip_ratio: tier_matches(
                                row, tiers
                            )
                            and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                            >= min_deleted_bases
                            and numeric_or_zero(
                                row.get("best_exact_internal_delete_segment_min_pair_support")
                            )
                            >= min_segment_support
                            and numeric_or_zero(
                                row.get(
                                    "exact_internal_delete_skip_to_segment_pair_support_ratio"
                                )
                            )
                            <= max_skip_ratio,
                        )
                    )
            for min_source_target_ratio in [2.0, 5.0, 10.0, 100.0, 1000.0]:
                name = (
                    f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                    f"+source_to_target_fit_error_ratio>={min_source_target_ratio}"
                )
                candidates.append(
                    (
                        name,
                        lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_source_target_ratio=min_source_target_ratio: tier_matches(
                            row, tiers
                        )
                        and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                        >= min_deleted_bases
                        and numeric_or_zero(
                            row.get(
                                "exact_internal_delete_source_to_target_fit_error_ratio"
                            )
                        )
                        >= min_source_target_ratio,
                    )
                )
                for max_without_target_ratio in [1.01, 1.1, 2.0, 10.0]:
                    name = (
                        f"{tier_name}:max_exact_internal_delete_bases>={min_deleted_bases}"
                        f"+source_to_target_fit_error_ratio>={min_source_target_ratio}"
                        f"+without_target_fit_error_ratio<={max_without_target_ratio}"
                    )
                    candidates.append(
                        (
                            name,
                            lambda row, tiers=tiers, min_deleted_bases=min_deleted_bases, min_source_target_ratio=min_source_target_ratio, max_without_target_ratio=max_without_target_ratio: tier_matches(
                                row, tiers
                            )
                            and numeric_or_zero(row.get("max_exact_internal_delete_bases"))
                            >= min_deleted_bases
                            and numeric_or_zero(
                                row.get(
                                    "exact_internal_delete_source_to_target_fit_error_ratio"
                                )
                            )
                            >= min_source_target_ratio
                            and numeric_or_zero(
                                row.get(
                                    "exact_internal_delete_without_target_fit_error_ratio"
                                )
                            )
                            <= max_without_target_ratio,
                        )
                    )
    for patch_class in ["graph_delete", "internal_merge", "junction_delete", "record_delete"]:
        name = f"patch_class={patch_class}"
        candidates.append(
            (
                name,
                lambda row, patch_class=patch_class: row.get("patch_class") == patch_class,
            )
        )
    return candidates


def filter_summary_fields() -> list[str]:
    return [
        "rank",
        "filter",
        "records",
        "dropped_records",
        "kept_records",
        "target_records",
        "dropped_target_records",
        "target_drop_rate",
        "truth_supported_records",
        "dropped_truth_supported_records",
        "truth_supported_drop_rate",
        "other_uncontained_records",
        "dropped_other_uncontained_records",
        "other_uncontained_drop_rate",
        "drop_precision",
        "score",
    ]


def tier_matches(row: dict[str, str], tiers: set[str] | None) -> bool:
    return tiers is None or row.get("tier", "") in tiers


def is_target_deletion_like(row: dict[str, str]) -> bool:
    return row.get("truth_status") == "uncontained" and row.get(
        "internal_gap_class"
    ) == "truth_deletion_like"


def is_other_uncontained(row: dict[str, str]) -> bool:
    return row.get("truth_status") == "uncontained" and not is_target_deletion_like(row)


def is_truth_supported(row: dict[str, str]) -> bool:
    status = row.get("truth_status", "")
    return bool(status) and status != "uncontained"


def diagnostic_fields() -> list[str]:
    return [
        "record_id",
        "tier",
        "truth_status",
        "score",
        "component_id",
        "component_record_len",
        "unitigs",
        "parts",
        "bridge_edges",
        "graph_fill_edges",
        "graph_fill_fraction",
        "min_bridge_support",
        "bridge_support_sum",
        "bridge_support_density",
        "junction_edges",
        "direct_junction_pair_support_sum",
        "min_direct_junction_pair_support",
        "zero_direct_junction_pair_edges",
        "low_direct_junction_pair_edges",
        "spanning_junction_pair_support_sum",
        "min_spanning_junction_pair_support",
        "zero_spanning_junction_pair_edges",
        "low_spanning_junction_pair_edges",
        "exact_internal_delete_sources",
        "best_exact_internal_delete_source_record_id",
        "best_exact_internal_delete_source_target_records",
        "best_exact_internal_delete_source_target_abundance_fraction_sum",
        "exact_internal_delete_source_target_to_source_abundance_fraction_ratio",
        "exact_internal_delete_target_fraction_of_source_targets",
        "exact_internal_delete_source_target_abundance_fraction_rank",
        "max_exact_internal_delete_bases",
        "best_exact_internal_delete_anchor_bases",
        "best_exact_internal_delete_source_len",
        "best_exact_internal_delete_source_abundance",
        "best_exact_internal_delete_source_abundance_fraction",
        "exact_internal_delete_abundance_ratio",
        "exact_internal_delete_abundance_fraction_ratio",
        "best_exact_internal_delete_segment_kmers",
        "best_exact_internal_delete_segment_component_unique_kmers",
        "best_exact_internal_delete_segment_component_shared_kmers",
        "best_exact_internal_delete_segment_target_shared_kmers",
        "best_exact_internal_delete_segment_component_unique_fraction",
        "best_exact_internal_delete_segment_target_shared_fraction",
        "best_exact_internal_delete_segment_unitigs",
        "best_exact_internal_delete_segment_left_pair_support",
        "best_exact_internal_delete_segment_right_pair_support",
        "best_exact_internal_delete_segment_min_pair_support",
        "best_exact_internal_delete_segment_pair_support_sum",
        "best_exact_internal_delete_skip_pair_support",
        "exact_internal_delete_skip_to_segment_pair_support_ratio",
        "exact_internal_delete_fit_error",
        "exact_internal_delete_without_target_fit_error",
        "exact_internal_delete_without_source_fit_error",
        "exact_internal_delete_without_target_fit_error_ratio",
        "exact_internal_delete_without_source_fit_error_ratio",
        "exact_internal_delete_source_to_target_fit_error_ratio",
        "mean_cov",
        "truth_kmer_precision",
        "best_truth_kmer_coverage",
        "best_truth_transcript",
        "orientation",
        "record_len",
        "truth_len",
        "aligned_bases",
        "record_aligned_fraction",
        "truth_aligned_fraction",
        "left_record_overhang",
        "right_record_overhang",
        "left_truth_gap",
        "right_truth_gap",
        "missing_truth_side",
        "terminal_truth_gap_bases",
        "max_terminal_truth_gap_bases",
        "internal_record_unaligned",
        "internal_truth_unaligned",
        "internal_edit_bases",
        "internal_record_gap_count",
        "internal_truth_gap_count",
        "large_internal_record_gap_count",
        "large_internal_truth_gap_count",
        "max_internal_record_gap_bases",
        "max_internal_truth_gap_bases",
        "internal_gap_class",
        "alignment_blocks",
        "max_block_bases",
        "structure_class",
        "pair_consistency_rate",
        "long_pair_rate",
        "fit_abundance_fraction",
        "fit_residual_fraction",
        "patch_class",
        "path",
    ]


def summary_fields() -> list[str]:
    return [
        "truth_status",
        "tier",
        "structure_class",
        "missing_truth_side",
        "internal_gap_class",
        "records",
        "truth_kmer_precision_median",
        "record_aligned_fraction_median",
        "truth_aligned_fraction_median",
        "internal_record_unaligned_median",
        "internal_truth_unaligned_median",
        "terminal_truth_gap_bases_median",
        "max_terminal_truth_gap_bases_median",
        "internal_edit_bases_median",
        "internal_truth_gap_count_median",
        "large_internal_truth_gap_count_median",
        "max_internal_truth_gap_bases_median",
        "fit_residual_fraction_median",
    ]


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line.upper())
    return {name: "".join(parts) for name, parts in records.items()}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def numeric(value: str | None) -> float | None:
    if value in {None, ""}:
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    return parsed if parsed == parsed else None


def numeric_or_zero(value: str | None) -> float:
    parsed = numeric(value)
    return parsed if parsed is not None else 0.0


def median_numeric(rows: list[dict[str, str]], key: str) -> float:
    values = sorted(value for row in rows if (value := numeric(row.get(key))) is not None)
    if not values:
        return 0.0
    mid = len(values) // 2
    if len(values) % 2:
        return values[mid]
    return (values[mid - 1] + values[mid]) / 2.0


def ratio(num: int, den: int) -> float:
    return num / den if den else 0.0


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
