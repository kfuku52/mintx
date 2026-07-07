#!/usr/bin/env python3
"""Stitch guarded support-rejected suffix replays into exact-overlap records."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


SUMMARY_FIELDS = [
    "input_records",
    "selected_rows",
    "candidate_rows",
    "eligible_rows",
    "stitched_rows",
    "patched_records",
    "added_bases",
    "min_overlap_bases",
    "max_overlap_bases",
    "max_added_bases",
    "min_junction_read_support",
    "min_junction_pair_support",
    "min_junction_anchor",
    "max_junction_anchor",
    "min_junction_supported_max_anchor",
    "min_junction_pair_supported_max_anchor",
    "min_consolidated_records",
    "min_consolidated_extra_records",
    "min_consolidated_read_pair_bridge_score",
    "source_extension_copy_sources",
    "require_overlap_covers_source_extension",
    "source_extension_copy_source_rows",
    "source_extension_copy_source_candidate_rows",
    "source_extension_copy_source_stitched_rows",
    "source_extension_copy_source_added_bases",
    "contained_source_copy_sources",
    "contained_source_copy_source_rows",
    "contained_source_copy_source_candidate_rows",
    "contained_source_copy_source_stitched_rows",
    "contained_source_copy_source_added_bases",
    "allow_prefix_stitches",
    "prefix_stitched_rows",
    "prefix_stitched_added_bases",
    "suffix_stitched_rows",
    "suffix_stitched_added_bases",
    "drop_targets",
    "dropped_target_records",
    "junction_read_supported_rows",
    "junction_pair_supported_rows",
    "selected_junction_read_support_sum",
    "selected_junction_read_support_max",
    "selected_junction_pair_support_sum",
    "selected_junction_pair_support_max",
    "selected_junction_supported_anchor_count_sum",
    "selected_junction_supported_max_anchor_max",
    "selected_junction_pair_supported_anchor_count_sum",
    "selected_junction_pair_supported_max_anchor_max",
    "selected_consolidated_record_rows",
    "selected_consolidated_records_sum",
    "selected_consolidated_bases_sum",
    "selected_consolidated_extra_records_sum",
    "selected_consolidated_extra_bases_sum",
    "selected_consolidated_read_pair_bridge_score_sum",
    "selected_consolidated_read_pair_bridge_score_max",
    "selected_source_context_rows",
    "selected_source_context_truth_supported_rows",
    "selected_source_context_truth_uncontained_rows",
    "selected_source_context_boundary_container_rows",
    "selected_source_context_same_component_shared_rows",
    "selected_source_context_max_same_component_shared_fraction_max",
    "selected_source_context_terminal_same_component_shared_fraction_max",
    "rejected_rows",
    "rejected_side",
    "rejected_record_idx",
    "rejected_overlap",
    "rejected_added_bases",
    "rejected_junction_read_support",
    "rejected_junction_supported_max_anchor",
    "rejected_junction_pair_support",
    "rejected_junction_pair_supported_max_anchor",
    "rejected_consolidated_records",
    "rejected_consolidated_extra_records",
    "rejected_consolidated_read_pair_bridge_score",
    "rejected_source_extension_copy_source",
    "rejected_source_extension_overlap",
    "rejected_conflict",
]

SOURCE_CONTEXT_MAP = [
    ("source_context_truth_class", "truth_class"),
    (
        "source_context_truth_best_truth_kmer_coverage",
        "truth_best_truth_kmer_coverage",
    ),
    ("source_context_boundary_container_records", "boundary_container_records"),
    (
        "source_context_boundary_container_truth_supported_records",
        "boundary_container_truth_supported_records",
    ),
    (
        "source_context_boundary_container_truth_uncontained_records",
        "boundary_container_truth_uncontained_records",
    ),
    (
        "source_context_candidate_contains_same_component_records",
        "candidate_contains_same_component_records",
    ),
    (
        "source_context_candidate_contained_by_same_component_records",
        "candidate_contained_by_same_component_records",
    ),
    (
        "source_context_candidate_max_same_component_shared_fraction",
        "candidate_max_same_component_shared_fraction",
    ),
    (
        "source_context_candidate_terminal_same_component_shared_fraction",
        "candidate_terminal_same_component_shared_fraction",
    ),
    (
        "source_context_candidate_max_same_component_shared_path_relation",
        "candidate_max_same_component_shared_path_relation",
    ),
    (
        "source_context_candidate_terminal_same_component_shared_path_relation",
        "candidate_terminal_same_component_shared_path_relation",
    ),
]

SOURCE_CONTEXT_FIELDS = [out for out, _src in SOURCE_CONTEXT_MAP]

SELECTED_FIELDS = [
    "candidate_id",
    "source_record_idx",
    "target_record_idx",
    "source_record_kind",
    "stitch_direction",
    "source_record_path",
    "target_record_name",
    "overlap_bases",
    "added_bases",
    "junction_read_support",
    "junction_anchor",
    "junction_bridge_sequence",
    "junction_supported_anchor_count",
    "junction_min_supported_anchor",
    "junction_max_supported_anchor",
    "junction_support_profile",
    "junction_pair_support",
    "junction_pair_anchor",
    "junction_pair_supported_anchor_count",
    "junction_pair_min_supported_anchor",
    "junction_pair_max_supported_anchor",
    "junction_pair_support_profile",
    "target_consolidated",
    "consolidated_records",
    "consolidated_bases",
    "consolidated_extra_records",
    "consolidated_extra_bases",
    "consolidated_read_pair_bridge_score",
    "source_extension_bases",
    "source_mean_cov",
    "component_introduced_novel_kmers",
    *SOURCE_CONTEXT_FIELDS,
    "source_header",
    "target_header",
]

CANDIDATE_FIELDS = [
    "candidate_id",
    "status",
    "selected",
    "source_record_idx",
    "target_record_idx",
    "source_record_kind",
    "stitch_direction",
    "source_record_path",
    "target_record_name",
    "overlap_bases",
    "added_bases",
    "junction_read_support",
    "junction_anchor",
    "junction_bridge_sequence",
    "junction_supported_anchor_count",
    "junction_min_supported_anchor",
    "junction_max_supported_anchor",
    "junction_support_profile",
    "junction_pair_support",
    "junction_pair_anchor",
    "junction_pair_supported_anchor_count",
    "junction_pair_min_supported_anchor",
    "junction_pair_max_supported_anchor",
    "junction_pair_support_profile",
    "target_consolidated",
    "consolidated_records",
    "consolidated_bases",
    "consolidated_extra_records",
    "consolidated_extra_bases",
    "consolidated_read_pair_bridge_score",
    "source_extension_bases",
    "source_mean_cov",
    "component_introduced_novel_kmers",
    *SOURCE_CONTEXT_FIELDS,
    "source_header",
    "target_header",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class StitchCandidate:
    row: dict[str, str]
    source_idx: int
    target_idx: int
    source_kind: str
    stitch_direction: str
    overlap: int
    added_bases: int
    junction_read_support: int
    junction_anchor: int
    junction_bridge_sequence: str
    junction_supported_anchor_count: int
    junction_min_supported_anchor: int
    junction_max_supported_anchor: int
    junction_support_profile: str
    junction_pair_support: int
    junction_pair_anchor: int
    junction_pair_supported_anchor_count: int
    junction_pair_min_supported_anchor: int
    junction_pair_max_supported_anchor: int
    junction_pair_support_profile: str
    target_consolidated: bool
    consolidated_records: int
    consolidated_bases: int
    consolidated_extra_records: int
    consolidated_extra_bases: int
    consolidated_read_pair_bridge_score: int
    source_context: dict[str, str]

    @property
    def candidate_id(self) -> str:
        return self.row.get("candidate_id", "")


@dataclass(frozen=True)
class JunctionSupport:
    read_support: int
    anchor: int
    bridge_sequence: str
    supported_anchor_count: int
    min_supported_anchor: int
    max_supported_anchor: int
    support_profile: str


@dataclass(frozen=True)
class ConsolidationStats:
    target_consolidated: bool
    records: int
    bases: int
    extra_records: int
    extra_bases: int


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--selected", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument(
        "--candidates-out",
        type=Path,
        help="write accepted and rejected stitch candidate diagnostics",
    )
    parser.add_argument(
        "--source-context",
        type=Path,
        help=(
            "optional read-terminal candidate records TSV joined by candidate_id "
            "to annotate the source replay row"
        ),
    )
    parser.add_argument("--min-overlap-bases", type=int, default=8)
    parser.add_argument(
        "--max-overlap-bases",
        type=int,
        default=0,
        help="maximum exact suffix-prefix overlap; zero disables this ceiling",
    )
    parser.add_argument(
        "--max-added-bases",
        type=int,
        default=0,
        help="maximum target-only bases added by the stitch; zero disables this ceiling",
    )
    parser.add_argument("--left", type=Path, help="left/single-end FASTQ/FASTA reads")
    parser.add_argument("--right", type=Path, help="right paired FASTQ/FASTA reads")
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument(
        "--min-junction-read-support",
        type=int,
        default=0,
        help=(
            "minimum reads containing a source-anchor plus target-anchor stitch "
            "bridge; zero disables this guard"
        ),
    )
    parser.add_argument("--min-junction-anchor", type=int, default=10)
    parser.add_argument("--max-junction-anchor", type=int, default=60)
    parser.add_argument(
        "--min-junction-supported-max-anchor",
        type=int,
        default=0,
        help=(
            "minimum largest anchor length with nonzero stitch read support; "
            "zero disables this profile guard"
        ),
    )
    parser.add_argument(
        "--min-junction-pair-support",
        type=int,
        default=0,
        help=(
            "minimum oriented read pairs spanning source and target stitch anchors; "
            "zero disables this guard"
        ),
    )
    parser.add_argument(
        "--min-junction-pair-supported-max-anchor",
        type=int,
        default=0,
        help=(
            "minimum largest anchor length with nonzero stitch pair support; "
            "zero disables this profile guard"
        ),
    )
    parser.add_argument(
        "--min-consolidated-records",
        type=int,
        default=0,
        help=(
            "minimum input records newly contained by the stitched sequence; "
            "the target record counts, zero disables this guard"
        ),
    )
    parser.add_argument(
        "--min-consolidated-extra-records",
        type=int,
        default=0,
        help=(
            "minimum input records newly contained beyond the stitch target; "
            "zero disables this guard"
        ),
    )
    parser.add_argument(
        "--min-consolidated-read-pair-bridge-score",
        type=int,
        default=0,
        help=(
            "minimum consolidated_records * min(junction_read_support, "
            "junction_pair_support); zero disables this guard"
        ),
    )
    parser.add_argument(
        "--source-extension-copy-sources",
        action="store_true",
        help=(
            "when a selected row emitted a source_extension_copy_* record, stitch "
            "from that copy instead of the original source record"
        ),
    )
    parser.add_argument(
        "--contained-source-copy-sources",
        action="store_true",
        help=(
            "when a selected row emitted a contained_source_copy_* record, stitch "
            "from that copy instead of the original source record"
        ),
    )
    parser.add_argument(
        "--allow-prefix-stitches",
        action="store_true",
        help=(
            "also try target-suffix/source-prefix exact overlaps, prepending "
            "target-only sequence to the source record"
        ),
    )
    parser.add_argument(
        "--require-overlap-covers-source-extension",
        action="store_true",
        help=(
            "for source-extension-copy sources, require the exact target overlap "
            "to cover the copied terminal extension bases"
        ),
    )
    parser.add_argument(
        "--drop-targets",
        action="store_true",
        help="drop target records fully contained by the stitched source record",
    )
    args = parser.parse_args()

    records = read_fasta(args.component_fasta)
    selected_rows = read_tsv(args.selected)
    source_context = read_source_context(args.source_context) if args.source_context else {}
    left_reads = read_oriented_read_file(args.left, args.revcomp_left) if args.left else []
    right_reads = read_oriented_read_file(args.right, args.revcomp_right) if args.right else []
    reads = left_reads + right_reads
    read_pairs = list(zip(left_reads, right_reads)) if left_reads and right_reads else []
    candidates: list[StitchCandidate] = []
    candidate_reports: list[dict[str, str]] = []
    rejected = Counter()
    for row in selected_rows:
        row_candidates, row_rejected, row_reports = candidates_from_selected_row(
            row, records, reads, read_pairs, source_context, args
        )
        rejected.update(row_rejected)
        candidates.extend(row_candidates)
        candidate_reports.extend(row_reports)

    stitched = select_nonconflicting(candidates, rejected)
    patched = apply_stitches(records, stitched, args.drop_targets)
    write_fasta(args.out, patched)
    if args.selected_out:
        write_selected(args.selected_out, records, stitched)
    if args.candidates_out:
        write_candidate_report(args.candidates_out, candidate_reports, stitched)
    write_summary(args.summary_out, records, selected_rows, candidates, stitched, rejected, args)
    return 0


def candidates_from_selected_row(
    row: dict[str, str],
    records: list[FastaRecord],
    reads: list[str],
    read_pairs: list[tuple[str, str]],
    source_context: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> tuple[list[StitchCandidate], Counter[str], list[dict[str, str]]]:
    rejected = Counter()
    if row.get("side", "") != "suffix":
        rejected["side"] += 1
        return [], rejected, []
    source_idx, source_kind = resolve_source_idx(row, records, args)
    if source_idx < 0 or source_idx >= len(records):
        if wants_contained_source_copy_source(row, args):
            key = "contained_source_copy_source"
        elif wants_source_extension_copy_source(row, args):
            key = "source_extension_copy_source"
        else:
            key = "record_idx"
        rejected[key] += 1
        return [], rejected, []
    context = source_context_for(row, source_context)
    out: list[StitchCandidate] = []
    reports: list[dict[str, str]] = []
    for target_idx, target in enumerate(records):
        if target_idx == source_idx:
            continue
        directions = ["suffix"]
        if args.allow_prefix_stitches:
            directions.append("prefix")
        for direction in directions:
            candidate, reject_key, report = evaluate_stitch_candidate(
                row,
                records,
                source_idx,
                target_idx,
                source_kind,
                direction,
                reads,
                read_pairs,
                context,
                args,
            )
            if candidate is None:
                if reject_key != "overlap":
                    rejected[reject_key] += 1
                    reports.append(report)
            else:
                reports.append(report)
                out.append(candidate)
    if not out and not any(parse_int(report.get("overlap_bases", "0")) > 0 for report in reports):
        rejected["overlap"] += 1
    return out, rejected, reports


def evaluate_stitch_candidate(
    row: dict[str, str],
    records: list[FastaRecord],
    source_idx: int,
    target_idx: int,
    source_kind: str,
    stitch_direction: str,
    reads: list[str],
    read_pairs: list[tuple[str, str]],
    context: dict[str, str],
    args: argparse.Namespace,
) -> tuple[StitchCandidate | None, str, dict[str, str]]:
    source = records[source_idx].seq
    target = records[target_idx].seq
    overlap = stitch_overlap(source, target, args.max_overlap_bases, stitch_direction)
    added_bases = max(0, len(target) - overlap)
    support_source, support_target = oriented_stitch_sequences(
        source, target, stitch_direction
    )
    consolidation = consolidation_stats(
        records, source_idx, target_idx, overlap, stitch_direction
    )
    support = (
        junction_read_support(
            support_source,
            support_target,
            overlap,
            reads,
            args.min_junction_anchor,
            args.max_junction_anchor,
        )
        if overlap >= args.min_overlap_bases
        else empty_junction_support()
    )
    pair_support = (
        junction_pair_support(
            support_source,
            support_target,
            overlap,
            read_pairs,
            args.min_junction_anchor,
            args.max_junction_anchor,
        )
        if overlap >= args.min_overlap_bases
        else empty_junction_support()
    )
    bridge_score = consolidated_read_pair_bridge_score(
        consolidation, support, pair_support
    )
    status = stitch_reject_status(
        row,
        source_kind,
        overlap,
        added_bases,
        consolidation,
        support,
        pair_support,
        bridge_score,
        args,
    )
    report = candidate_report_row(
        row,
        records,
        source_idx,
        target_idx,
        source_kind,
        stitch_direction,
        overlap,
        added_bases,
        support,
        pair_support,
        consolidation,
        bridge_score,
        context,
        status or "candidate",
    )
    if status:
        return None, status.removeprefix("rejected_"), report
    return (
        StitchCandidate(
            row=row,
            source_idx=source_idx,
            target_idx=target_idx,
            source_kind=source_kind,
            stitch_direction=stitch_direction,
            overlap=overlap,
            added_bases=added_bases,
            junction_read_support=support.read_support,
            junction_anchor=support.anchor,
            junction_bridge_sequence=support.bridge_sequence,
            junction_supported_anchor_count=support.supported_anchor_count,
            junction_min_supported_anchor=support.min_supported_anchor,
            junction_max_supported_anchor=support.max_supported_anchor,
            junction_support_profile=support.support_profile,
            junction_pair_support=pair_support.read_support,
            junction_pair_anchor=pair_support.anchor,
            junction_pair_supported_anchor_count=pair_support.supported_anchor_count,
            junction_pair_min_supported_anchor=pair_support.min_supported_anchor,
            junction_pair_max_supported_anchor=pair_support.max_supported_anchor,
            junction_pair_support_profile=pair_support.support_profile,
            target_consolidated=consolidation.target_consolidated,
            consolidated_records=consolidation.records,
            consolidated_bases=consolidation.bases,
            consolidated_extra_records=consolidation.extra_records,
            consolidated_extra_bases=consolidation.extra_bases,
            consolidated_read_pair_bridge_score=bridge_score,
            source_context=context,
        ),
        "",
        report,
    )


def stitch_reject_status(
    row: dict[str, str],
    source_kind: str,
    overlap: int,
    added_bases: int,
    consolidation: ConsolidationStats,
    support: JunctionSupport,
    pair_support: JunctionSupport,
    bridge_score: int,
    args: argparse.Namespace,
) -> str:
    if overlap < args.min_overlap_bases:
        return "rejected_overlap"
    if added_bases <= 0:
        return "rejected_added_bases"
    if args.max_added_bases > 0 and added_bases > args.max_added_bases:
        return "rejected_added_bases"
    if (
        args.require_overlap_covers_source_extension
        and source_kind == "source_extension_copy"
        and overlap < parse_int(row.get("added_bases", "0"))
    ):
        return "rejected_source_extension_overlap"
    if consolidation.records < args.min_consolidated_records:
        return "rejected_consolidated_records"
    if consolidation.extra_records < args.min_consolidated_extra_records:
        return "rejected_consolidated_extra_records"
    if support.read_support < args.min_junction_read_support:
        return "rejected_junction_read_support"
    if (
        args.min_junction_supported_max_anchor > 0
        and support.max_supported_anchor < args.min_junction_supported_max_anchor
    ):
        return "rejected_junction_supported_max_anchor"
    if pair_support.read_support < args.min_junction_pair_support:
        return "rejected_junction_pair_support"
    if (
        args.min_junction_pair_supported_max_anchor > 0
        and pair_support.max_supported_anchor
        < args.min_junction_pair_supported_max_anchor
    ):
        return "rejected_junction_pair_supported_max_anchor"
    if bridge_score < args.min_consolidated_read_pair_bridge_score:
        return "rejected_consolidated_read_pair_bridge_score"
    return ""


def candidate_report_row(
    row: dict[str, str],
    records: list[FastaRecord],
    source_idx: int,
    target_idx: int,
    source_kind: str,
    stitch_direction: str,
    overlap: int,
    added_bases: int,
    support: JunctionSupport,
    pair_support: JunctionSupport,
    consolidation: ConsolidationStats,
    bridge_score: int,
    source_context: dict[str, str],
    status: str,
) -> dict[str, str]:
    source = records[source_idx]
    target = records[target_idx]
    return {
        "candidate_id": row.get("candidate_id", ""),
        "status": status,
        "selected": "false",
        "source_record_idx": str(source_idx),
        "target_record_idx": str(target_idx),
        "source_record_kind": source_kind,
        "stitch_direction": stitch_direction,
        "source_record_path": row.get("record_path", ""),
        "target_record_name": target.name,
        "overlap_bases": str(overlap),
        "added_bases": str(added_bases),
        "junction_read_support": str(support.read_support),
        "junction_anchor": str(support.anchor),
        "junction_bridge_sequence": support.bridge_sequence,
        "junction_supported_anchor_count": str(support.supported_anchor_count),
        "junction_min_supported_anchor": str(support.min_supported_anchor),
        "junction_max_supported_anchor": str(support.max_supported_anchor),
        "junction_support_profile": support.support_profile,
        "junction_pair_support": str(pair_support.read_support),
        "junction_pair_anchor": str(pair_support.anchor),
        "junction_pair_supported_anchor_count": str(
            pair_support.supported_anchor_count
        ),
        "junction_pair_min_supported_anchor": str(pair_support.min_supported_anchor),
        "junction_pair_max_supported_anchor": str(pair_support.max_supported_anchor),
        "junction_pair_support_profile": pair_support.support_profile,
        "target_consolidated": "true" if consolidation.target_consolidated else "false",
        "consolidated_records": str(consolidation.records),
        "consolidated_bases": str(consolidation.bases),
        "consolidated_extra_records": str(consolidation.extra_records),
        "consolidated_extra_bases": str(consolidation.extra_bases),
        "consolidated_read_pair_bridge_score": str(bridge_score),
        "source_extension_bases": row.get("added_bases", ""),
        "source_mean_cov": row.get("source_mean_cov", ""),
        "component_introduced_novel_kmers": row.get(
            "component_introduced_novel_kmers", ""
        ),
        **source_context_fields(source_context),
        "source_header": source.header,
        "target_header": target.header,
    }


def resolve_source_idx(
    row: dict[str, str],
    records: list[FastaRecord],
    args: argparse.Namespace,
) -> tuple[int, str]:
    if wants_contained_source_copy_source(row, args):
        return contained_source_copy_record_idx(row, records), "contained_source_copy"
    if wants_source_extension_copy_source(row, args):
        return source_extension_copy_record_idx(row, records), "source_extension_copy"
    return parse_int(row.get("record_idx", "-1")), "record_idx"


def wants_source_extension_copy_source(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return bool(args.source_extension_copy_sources) and row.get(
        "sequence_mode", ""
    ) == "copy_source_extension"


def wants_contained_source_copy_source(
    row: dict[str, str],
    args: argparse.Namespace,
) -> bool:
    return bool(args.contained_source_copy_sources) and row.get(
        "sequence_mode", ""
    ) == "copy_contained_source"


def source_extension_copy_record_idx(
    row: dict[str, str],
    records: list[FastaRecord],
) -> int:
    name = f"source_extension_copy_{row.get('candidate_id', '')}"
    for idx, record in enumerate(records):
        if record.name == name:
            return idx
    return -1


def contained_source_copy_record_idx(
    row: dict[str, str],
    records: list[FastaRecord],
) -> int:
    name = f"contained_source_copy_{row.get('candidate_id', '')}"
    for idx, record in enumerate(records):
        if record.name == name:
            return idx
    return -1


def junction_read_support(
    source: str,
    target: str,
    overlap: int,
    reads: list[str],
    min_anchor: int,
    max_anchor: int,
) -> JunctionSupport:
    if not reads:
        return empty_junction_support()
    best_support = 0
    best_anchor = 0
    best_bridge = ""
    supported: list[tuple[int, int]] = []
    for anchor in range(max(1, min_anchor), max(1, max_anchor) + 1):
        if len(source) < anchor or len(target) < overlap + anchor:
            continue
        bridge = source[-anchor:] + target[overlap : overlap + anchor]
        support = sum(1 for read in reads if bridge in read)
        if support > 0:
            supported.append((anchor, support))
        if support > best_support or (support == best_support and anchor > best_anchor):
            best_support = support
            best_anchor = anchor
            best_bridge = bridge
    anchors = [anchor for anchor, support in supported]
    return JunctionSupport(
        read_support=best_support,
        anchor=best_anchor,
        bridge_sequence=best_bridge,
        supported_anchor_count=len(supported),
        min_supported_anchor=min(anchors, default=0),
        max_supported_anchor=max(anchors, default=0),
        support_profile=";".join(f"{anchor}:{support}" for anchor, support in supported),
    )


def junction_pair_support(
    source: str,
    target: str,
    overlap: int,
    read_pairs: list[tuple[str, str]],
    min_anchor: int,
    max_anchor: int,
) -> JunctionSupport:
    if not read_pairs:
        return empty_junction_support()
    best_support = 0
    best_anchor = 0
    best_bridge = ""
    supported: list[tuple[int, int]] = []
    for anchor in range(max(1, min_anchor), max(1, max_anchor) + 1):
        if len(source) < anchor or len(target) < overlap + anchor:
            continue
        source_anchor = source[-anchor:]
        target_anchor = target[overlap : overlap + anchor]
        support = sum(
            1
            for left, right in read_pairs
            if (
                (source_anchor in left and target_anchor in right)
                or (source_anchor in right and target_anchor in left)
            )
        )
        if support > 0:
            supported.append((anchor, support))
        if support > best_support or (support == best_support and anchor > best_anchor):
            best_support = support
            best_anchor = anchor
            best_bridge = f"{source_anchor}|{target_anchor}"
    anchors = [anchor for anchor, support in supported]
    return JunctionSupport(
        read_support=best_support,
        anchor=best_anchor,
        bridge_sequence=best_bridge,
        supported_anchor_count=len(supported),
        min_supported_anchor=min(anchors, default=0),
        max_supported_anchor=max(anchors, default=0),
        support_profile=";".join(f"{anchor}:{support}" for anchor, support in supported),
    )


def consolidation_stats(
    records: list[FastaRecord],
    source_idx: int,
    target_idx: int,
    overlap: int,
    stitch_direction: str = "suffix",
) -> ConsolidationStats:
    source = records[source_idx].seq
    target = records[target_idx].seq
    stitched = stitched_sequence(source, target, overlap, stitch_direction)
    consolidated_records = 0
    consolidated_bases = 0
    extra_records = 0
    extra_bases = 0
    target_consolidated = False
    for idx, record in enumerate(records):
        if idx == source_idx:
            continue
        if record.seq not in stitched or record.seq in source:
            continue
        consolidated_records += 1
        consolidated_bases += len(record.seq)
        if idx == target_idx:
            target_consolidated = True
        else:
            extra_records += 1
            extra_bases += len(record.seq)
    return ConsolidationStats(
        target_consolidated=target_consolidated,
        records=consolidated_records,
        bases=consolidated_bases,
        extra_records=extra_records,
        extra_bases=extra_bases,
    )


def consolidated_read_pair_bridge_score(
    consolidation: ConsolidationStats,
    support: JunctionSupport,
    pair_support: JunctionSupport,
) -> int:
    return consolidation.records * min(support.read_support, pair_support.read_support)


def empty_junction_support() -> JunctionSupport:
    return JunctionSupport(
        read_support=0,
        anchor=0,
        bridge_sequence="",
        supported_anchor_count=0,
        min_supported_anchor=0,
        max_supported_anchor=0,
        support_profile="",
    )


def suffix_prefix_overlap(source: str, target: str, max_overlap_bases: int) -> int:
    limit = min(len(source), len(target))
    if max_overlap_bases > 0:
        limit = min(limit, max_overlap_bases)
    for overlap in range(limit, 0, -1):
        if source[-overlap:] == target[:overlap]:
            return overlap
    return 0


def prefix_suffix_overlap(source: str, target: str, max_overlap_bases: int) -> int:
    limit = min(len(source), len(target))
    if max_overlap_bases > 0:
        limit = min(limit, max_overlap_bases)
    for overlap in range(limit, 0, -1):
        if target[-overlap:] == source[:overlap]:
            return overlap
    return 0


def stitch_overlap(
    source: str,
    target: str,
    max_overlap_bases: int,
    stitch_direction: str,
) -> int:
    if stitch_direction == "prefix":
        return prefix_suffix_overlap(source, target, max_overlap_bases)
    return suffix_prefix_overlap(source, target, max_overlap_bases)


def stitched_sequence(
    source: str,
    target: str,
    overlap: int,
    stitch_direction: str,
) -> str:
    if stitch_direction == "prefix":
        return target[: len(target) - overlap] + source
    return source + target[overlap:]


def oriented_stitch_sequences(
    source: str,
    target: str,
    stitch_direction: str,
) -> tuple[str, str]:
    if stitch_direction == "prefix":
        return target, source
    return source, target


def empty_consolidation_stats() -> ConsolidationStats:
    return ConsolidationStats(False, 0, 0, 0, 0)


def select_nonconflicting(
    candidates: list[StitchCandidate],
    rejected: Counter[str],
) -> list[StitchCandidate]:
    candidates = sorted(
        candidates,
        key=lambda item: (
            item.overlap,
            item.consolidated_read_pair_bridge_score,
            item.consolidated_records,
            item.junction_max_supported_anchor,
            item.junction_read_support,
            item.added_bases,
            item.candidate_id,
            -item.source_idx,
            -item.target_idx,
        ),
        reverse=True,
    )
    used_sources: set[int] = set()
    used_targets: set[int] = set()
    selected: list[StitchCandidate] = []
    for candidate in candidates:
        if (
            candidate.source_idx in used_sources
            or candidate.source_idx in used_targets
            or candidate.target_idx in used_sources
            or candidate.target_idx in used_targets
        ):
            rejected["conflict"] += 1
            continue
        selected.append(candidate)
        used_sources.add(candidate.source_idx)
        used_targets.add(candidate.target_idx)
    return sorted(selected, key=lambda item: (item.source_idx, item.target_idx))


def apply_stitches(
    records: list[FastaRecord],
    stitched: list[StitchCandidate],
    drop_targets: bool,
) -> list[FastaRecord]:
    by_source = {candidate.source_idx: candidate for candidate in stitched}
    target_indexes = {candidate.target_idx for candidate in stitched}
    out: list[FastaRecord] = []
    for idx, record in enumerate(records):
        if drop_targets and idx in target_indexes:
            continue
        candidate = by_source.get(idx)
        if candidate is None:
            out.append(record)
            continue
        target = records[candidate.target_idx]
        seq = stitched_sequence(
            record.seq,
            target.seq,
            candidate.overlap,
            candidate.stitch_direction,
        )
        header = update_header(
            record.header,
            len(seq),
            candidate.target_idx,
            candidate.stitch_direction,
            candidate.overlap,
            candidate.added_bases,
        )
        out.append(FastaRecord(header, seq))
    return out


def update_header(
    header: str,
    seq_len: int,
    target_idx: int,
    stitch_direction: str,
    overlap: int,
    added_bases: int,
) -> str:
    if re.search(r"\blen=\d+", header):
        header = re.sub(r"\blen=\d+", f"len={seq_len}", header, count=1)
    else:
        header = f"{header} len={seq_len}"
    return (
        f"{header}|support_rejected_stitch_target={target_idx}"
        f"|support_rejected_stitch_direction={stitch_direction}"
        f"|support_rejected_stitch_overlap={overlap}"
        f"|support_rejected_stitch_added={added_bases}"
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_source_context(path: Path) -> dict[str, dict[str, str]]:
    return {row.get("candidate_id", ""): row for row in read_tsv(path)}


def source_context_for(
    row: dict[str, str],
    source_context: dict[str, dict[str, str]],
) -> dict[str, str]:
    return source_context.get(row.get("candidate_id", ""), row)


def source_context_fields(context: dict[str, str]) -> dict[str, str]:
    return {out: context.get(src, "") for out, src in SOURCE_CONTEXT_MAP}


def context_int(context: dict[str, str], key: str) -> int:
    return parse_int(context.get(key, "0"))


def context_float(context: dict[str, str], key: str) -> float:
    value = str(context.get(key, "")).strip()
    return float(value) if value else 0.0


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(FastaRecord(header, "".join(parts).upper()))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records.append(FastaRecord(header, "".join(parts).upper()))
    return records


def read_oriented_read_file(path: Path, revcomp: bool) -> list[str]:
    return [orient_read(seq, revcomp) for seq in read_fastx(path) if is_acgt(seq)]


def read_fastx(path: Path) -> list[str]:
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_sequences(handle)
        return read_fasta_sequences(handle)


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fastq_sequences(handle) -> list[str]:
    reads: list[str] = []
    while True:
        name = handle.readline()
        if not name:
            return reads
        seq = handle.readline().strip().upper()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            raise ValueError("truncated FASTQ record")
        reads.append(seq)


def read_fasta_sequences(handle) -> list[str]:
    records: list[str] = []
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if parts:
                records.append("".join(parts).upper())
                parts = []
        else:
            parts.append(line)
    if parts:
        records.append("".join(parts).upper())
    return records


def orient_read(seq: str, revcomp: bool) -> str:
    seq = seq.upper()
    return reverse_complement(seq) if revcomp else seq


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def is_acgt(seq: str) -> bool:
    return set(seq.upper()) <= {"A", "C", "G", "T", "N"}


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


def write_selected(
    path: Path,
    records: list[FastaRecord],
    stitched: list[StitchCandidate],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SELECTED_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for candidate in stitched:
            source = records[candidate.source_idx]
            target = records[candidate.target_idx]
            row = candidate.row
            writer.writerow(
                {
                    "candidate_id": candidate.candidate_id,
                    "source_record_idx": candidate.source_idx,
                    "target_record_idx": candidate.target_idx,
                    "source_record_kind": candidate.source_kind,
                    "stitch_direction": candidate.stitch_direction,
                    "source_record_path": row.get("record_path", ""),
                    "target_record_name": target.name,
                    "overlap_bases": candidate.overlap,
                    "added_bases": candidate.added_bases,
                    "junction_read_support": candidate.junction_read_support,
                    "junction_anchor": candidate.junction_anchor,
                    "junction_bridge_sequence": candidate.junction_bridge_sequence,
                    "junction_supported_anchor_count": candidate.junction_supported_anchor_count,
                    "junction_min_supported_anchor": candidate.junction_min_supported_anchor,
                    "junction_max_supported_anchor": candidate.junction_max_supported_anchor,
                    "junction_support_profile": candidate.junction_support_profile,
                    "junction_pair_support": candidate.junction_pair_support,
                    "junction_pair_anchor": candidate.junction_pair_anchor,
                    "junction_pair_supported_anchor_count": (
                        candidate.junction_pair_supported_anchor_count
                    ),
                    "junction_pair_min_supported_anchor": (
                        candidate.junction_pair_min_supported_anchor
                    ),
                    "junction_pair_max_supported_anchor": (
                        candidate.junction_pair_max_supported_anchor
                    ),
                    "junction_pair_support_profile": (
                        candidate.junction_pair_support_profile
                    ),
                    "target_consolidated": (
                        "true" if candidate.target_consolidated else "false"
                    ),
                    "consolidated_records": candidate.consolidated_records,
                    "consolidated_bases": candidate.consolidated_bases,
                    "consolidated_extra_records": (
                        candidate.consolidated_extra_records
                    ),
                    "consolidated_extra_bases": candidate.consolidated_extra_bases,
                    "consolidated_read_pair_bridge_score": (
                        candidate.consolidated_read_pair_bridge_score
                    ),
                    "source_extension_bases": row.get("added_bases", ""),
                    "source_mean_cov": row.get("source_mean_cov", ""),
                    "component_introduced_novel_kmers": row.get(
                        "component_introduced_novel_kmers", ""
                    ),
                    **source_context_fields(candidate.source_context),
                    "source_header": source.header,
                    "target_header": target.header,
                }
            )


def write_candidate_report(
    path: Path,
    candidate_reports: list[dict[str, str]],
    stitched: list[StitchCandidate],
) -> None:
    selected_keys = {
        (candidate.candidate_id, str(candidate.source_idx), str(candidate.target_idx))
        for candidate in stitched
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=CANDIDATE_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for report in candidate_reports:
            out = dict(report)
            key = (
                out.get("candidate_id", ""),
                out.get("source_record_idx", ""),
                out.get("target_record_idx", ""),
            )
            if out.get("status") == "candidate" and key in selected_keys:
                out["status"] = "selected"
                out["selected"] = "true"
            elif out.get("status") == "candidate":
                out["status"] = "rejected_conflict"
            writer.writerow({field: out.get(field, "") for field in CANDIDATE_FIELDS})


def write_summary(
    path: Path,
    records: list[FastaRecord],
    selected_rows: list[dict[str, str]],
    candidates: list[StitchCandidate],
    stitched: list[StitchCandidate],
    rejected: Counter[str],
    args: argparse.Namespace,
) -> None:
    row = {
        "input_records": str(len(records)),
        "selected_rows": str(len(selected_rows)),
        "candidate_rows": str(len(candidates)),
        "eligible_rows": str(len(candidates)),
        "stitched_rows": str(len(stitched)),
        "patched_records": str(len({candidate.source_idx for candidate in stitched})),
        "added_bases": str(sum(candidate.added_bases for candidate in stitched)),
        "min_overlap_bases": str(args.min_overlap_bases),
        "max_overlap_bases": str(args.max_overlap_bases),
        "max_added_bases": str(args.max_added_bases),
        "min_junction_read_support": str(args.min_junction_read_support),
        "min_junction_pair_support": str(args.min_junction_pair_support),
        "min_junction_anchor": str(args.min_junction_anchor),
        "max_junction_anchor": str(args.max_junction_anchor),
        "min_junction_supported_max_anchor": str(
            args.min_junction_supported_max_anchor
        ),
        "min_junction_pair_supported_max_anchor": str(
            args.min_junction_pair_supported_max_anchor
        ),
        "min_consolidated_records": str(args.min_consolidated_records),
        "min_consolidated_extra_records": str(args.min_consolidated_extra_records),
        "min_consolidated_read_pair_bridge_score": str(
            args.min_consolidated_read_pair_bridge_score
        ),
        "source_extension_copy_sources": (
            "true" if args.source_extension_copy_sources else "false"
        ),
        "require_overlap_covers_source_extension": (
            "true" if args.require_overlap_covers_source_extension else "false"
        ),
        "source_extension_copy_source_rows": str(
            sum(
                1
                for row_item in selected_rows
                if wants_source_extension_copy_source(row_item, args)
            )
        ),
        "source_extension_copy_source_candidate_rows": str(
            sum(
                1
                for candidate in candidates
                if candidate.source_kind == "source_extension_copy"
            )
        ),
        "source_extension_copy_source_stitched_rows": str(
            sum(
                1
                for candidate in stitched
                if candidate.source_kind == "source_extension_copy"
            )
        ),
        "source_extension_copy_source_added_bases": str(
            sum(
                candidate.added_bases
                for candidate in stitched
                if candidate.source_kind == "source_extension_copy"
            )
        ),
        "contained_source_copy_sources": (
            "true" if args.contained_source_copy_sources else "false"
        ),
        "contained_source_copy_source_rows": str(
            sum(
                1
                for row_item in selected_rows
                if wants_contained_source_copy_source(row_item, args)
            )
        ),
        "contained_source_copy_source_candidate_rows": str(
            sum(
                1
                for candidate in candidates
                if candidate.source_kind == "contained_source_copy"
            )
        ),
        "contained_source_copy_source_stitched_rows": str(
            sum(
                1
                for candidate in stitched
                if candidate.source_kind == "contained_source_copy"
            )
        ),
        "contained_source_copy_source_added_bases": str(
            sum(
                candidate.added_bases
                for candidate in stitched
                if candidate.source_kind == "contained_source_copy"
            )
        ),
        "allow_prefix_stitches": "true" if args.allow_prefix_stitches else "false",
        "prefix_stitched_rows": str(
            sum(1 for candidate in stitched if candidate.stitch_direction == "prefix")
        ),
        "prefix_stitched_added_bases": str(
            sum(
                candidate.added_bases
                for candidate in stitched
                if candidate.stitch_direction == "prefix"
            )
        ),
        "suffix_stitched_rows": str(
            sum(1 for candidate in stitched if candidate.stitch_direction == "suffix")
        ),
        "suffix_stitched_added_bases": str(
            sum(
                candidate.added_bases
                for candidate in stitched
                if candidate.stitch_direction == "suffix"
            )
        ),
        "drop_targets": "true" if args.drop_targets else "false",
        "dropped_target_records": (
            str(len({candidate.target_idx for candidate in stitched}))
            if args.drop_targets
            else "0"
        ),
        "junction_read_supported_rows": str(
            sum(1 for candidate in stitched if candidate.junction_read_support > 0)
        ),
        "junction_pair_supported_rows": str(
            sum(1 for candidate in stitched if candidate.junction_pair_support > 0)
        ),
        "selected_junction_read_support_sum": str(
            sum(candidate.junction_read_support for candidate in stitched)
        ),
        "selected_junction_read_support_max": str(
            max((candidate.junction_read_support for candidate in stitched), default=0)
        ),
        "selected_junction_pair_support_sum": str(
            sum(candidate.junction_pair_support for candidate in stitched)
        ),
        "selected_junction_pair_support_max": str(
            max((candidate.junction_pair_support for candidate in stitched), default=0)
        ),
        "selected_junction_supported_anchor_count_sum": str(
            sum(candidate.junction_supported_anchor_count for candidate in stitched)
        ),
        "selected_junction_supported_max_anchor_max": str(
            max(
                (candidate.junction_max_supported_anchor for candidate in stitched),
                default=0,
            )
        ),
        "selected_junction_pair_supported_anchor_count_sum": str(
            sum(candidate.junction_pair_supported_anchor_count for candidate in stitched)
        ),
        "selected_junction_pair_supported_max_anchor_max": str(
            max(
                (
                    candidate.junction_pair_max_supported_anchor
                    for candidate in stitched
                ),
                default=0,
            )
        ),
        "selected_consolidated_record_rows": str(
            sum(1 for candidate in stitched if candidate.consolidated_records > 0)
        ),
        "selected_consolidated_records_sum": str(
            sum(candidate.consolidated_records for candidate in stitched)
        ),
        "selected_consolidated_bases_sum": str(
            sum(candidate.consolidated_bases for candidate in stitched)
        ),
        "selected_consolidated_extra_records_sum": str(
            sum(candidate.consolidated_extra_records for candidate in stitched)
        ),
        "selected_consolidated_extra_bases_sum": str(
            sum(candidate.consolidated_extra_bases for candidate in stitched)
        ),
        "selected_consolidated_read_pair_bridge_score_sum": str(
            sum(candidate.consolidated_read_pair_bridge_score for candidate in stitched)
        ),
        "selected_consolidated_read_pair_bridge_score_max": str(
            max(
                (
                    candidate.consolidated_read_pair_bridge_score
                    for candidate in stitched
                ),
                default=0,
            )
        ),
        "selected_source_context_rows": str(
            sum(1 for candidate in stitched if candidate.source_context)
        ),
        "selected_source_context_truth_supported_rows": str(
            sum(
                1
                for candidate in stitched
                if candidate.source_context.get("truth_class") == "truth_supported"
            )
        ),
        "selected_source_context_truth_uncontained_rows": str(
            sum(
                1
                for candidate in stitched
                if candidate.source_context.get("truth_class") == "truth_uncontained"
            )
        ),
        "selected_source_context_boundary_container_rows": str(
            sum(
                1
                for candidate in stitched
                if context_int(candidate.source_context, "boundary_container_records") > 0
            )
        ),
        "selected_source_context_same_component_shared_rows": str(
            sum(
                1
                for candidate in stitched
                if context_float(
                    candidate.source_context,
                    "candidate_max_same_component_shared_fraction",
                )
                > 0
                or context_float(
                    candidate.source_context,
                    "candidate_terminal_same_component_shared_fraction",
                )
                > 0
            )
        ),
        "selected_source_context_max_same_component_shared_fraction_max": (
            f"{max((context_float(candidate.source_context, 'candidate_max_same_component_shared_fraction') for candidate in stitched), default=0.0):.6f}"
        ),
        "selected_source_context_terminal_same_component_shared_fraction_max": (
            f"{max((context_float(candidate.source_context, 'candidate_terminal_same_component_shared_fraction') for candidate in stitched), default=0.0):.6f}"
        ),
        "rejected_rows": str(sum(rejected.values())),
    }
    for field in SUMMARY_FIELDS:
        if field.startswith("rejected_") and field != "rejected_rows":
            row[field] = str(rejected.get(field.removeprefix("rejected_"), 0))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SUMMARY_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(row)


def parse_int(text: str) -> int:
    text = str(text).strip()
    if not text:
        return 0
    return int(float(text))


if __name__ == "__main__":
    raise SystemExit(main())
