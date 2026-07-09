#!/usr/bin/env python3
"""Materialize selected partial-internal bridges into a replay FASTA."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path


APPLIED_FIELDS = [
    "applied_id",
    "status",
    "selected_id",
    "label",
    "gene_id",
    "left_record",
    "right_record",
    "left_orientation",
    "right_orientation",
    "left_materialized_endpoint",
    "right_materialized_endpoint",
    "left_materialized_endpoint_extension_bases",
    "right_materialized_endpoint_extension_bases",
    "left_record_reused",
    "right_record_reused",
    "bridge_sequence",
    "bridge_bases",
    "gap_bases",
    "anchor_bases",
    "read_support",
    "pair_support",
    "candidate_rows",
    "safe_rows",
    "regression_review_rows",
    "calibration_rows",
    "read_kmer_safety_promoted_rows",
    "bridge_read_kmers",
    "bridge_novel_read_kmers",
    "bridge_read_kmer_support_fraction",
    "component_novel_kmer_status",
    "component_novel_kmer_k",
    "component_novel_kmers",
    "component_novel_pair_supported_kmers",
    "component_novel_pair_supported_fraction",
    "junction_read_kmer_safety_status",
    "junction_read_kmer_safety_k",
    "junction_context_kmers",
    "novel_junction_context_kmers",
    "junction_read_kmer_support_fraction",
    "transcripts",
    "bridged_len",
    "output_record_name",
    "reject_reason",
]

SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "selected_rows",
    "applied_rows",
    "output_records",
    "output_bases",
    "added_records",
    "added_bases",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "existing_sequence_rows",
    "conflict_rows",
    "applied_record_reuse_rows",
    "rejected_record_reuse_rows",
    "filtered_pair_support_rows",
    "filtered_low_pair_bridge_read_kmers_rows",
    "component_novel_pair_support_rejected_rows",
    "materialized_endpoint_rejected_rows",
    "materialized_endpoint_extension_rejected_rows",
    "junction_read_kmer_safety_rejected_rows",
    "selected_safe_rows",
    "selected_regression_review_rows",
    "selected_calibration_rows",
    "selected_read_kmer_safety_promoted_rows",
    "applied_safe_rows",
    "applied_regression_review_rows",
    "applied_calibration_rows",
    "applied_read_kmer_safety_promoted_rows",
    "top_gene",
    "top_left_record",
    "top_right_record",
    "top_bridge_sequence",
    "top_read_support",
    "top_pair_support",
    "min_selected_pair_support",
    "low_pair_support_below",
    "min_low_pair_bridge_read_kmers",
    "low_pair_component_novel_pair_support_below",
    "component_novel_kmer_k",
    "min_component_novel_pair_support",
    "min_low_pair_component_novel_pair_supported_kmers",
    "min_low_pair_component_novel_pair_supported_fraction",
    "allow_record_reuse",
    "reject_materialized_endpoints",
    "min_materialized_endpoint_extension_bases",
    "junction_read_kmer_safety_enabled",
    "junction_read_kmer_safety_k",
    "max_junction_novel_read_kmers",
    "min_junction_read_kmer_support_fraction",
    "output_name_mode",
    "out",
    "applied_out",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class ReadKmerSafety:
    status: str
    k: int
    context_kmers: int
    novel_kmers: int
    support_fraction: float

    @property
    def passes(self) -> bool:
        return self.status in {"disabled", "pass"}


@dataclass(frozen=True)
class ReadRecord:
    name: str
    seq: str


@dataclass(frozen=True)
class ComponentNovelPairEvidence:
    status: str
    k: int
    novel_kmers: int
    pair_supported_kmers: int
    pair_supported_fraction: float

    @property
    def passes(self) -> bool:
        return self.status in {"disabled", "pass"}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--selected", required=True, type=Path)
    parser.add_argument("--left", type=Path, help="left/single-end FASTQ/FASTA reads for final-junction safety")
    parser.add_argument("--right", type=Path, help="right paired FASTQ/FASTA reads for final-junction safety")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument(
        "--reject-materialized-endpoints",
        action="store_true",
        help="reject bridges that immediately reuse a materialized partial record as either endpoint",
    )
    parser.add_argument(
        "--allow-record-reuse",
        action="store_true",
        help="allow multiple accepted bridge records to share an input left/right endpoint record",
    )
    parser.add_argument(
        "--min-selected-pair-support",
        type=int,
        default=0,
        help="reject selected bridge rows whose pair_support is below this value",
    )
    parser.add_argument(
        "--low-pair-support-below",
        type=int,
        default=0,
        help=(
            "apply --min-low-pair-bridge-read-kmers to selected rows with "
            "pair_support below this value; 0 disables the low-pair branch"
        ),
    )
    parser.add_argument(
        "--min-low-pair-bridge-read-kmers",
        type=int,
        default=0,
        help=(
            "for selected rows with pair_support below --low-pair-support-below, "
            "reject rows whose bridge_read_kmers is below this value"
        ),
    )
    parser.add_argument(
        "--low-pair-component-novel-pair-support-below",
        type=int,
        default=0,
        help=(
            "when positive, apply component-novel pair-support gates to selected "
            "rows whose pair_support is below this value"
        ),
    )
    parser.add_argument(
        "--component-novel-kmer-k",
        type=int,
        default=0,
        help="k-mer size for bridged-record component-novel pair-support checks; 0 disables",
    )
    parser.add_argument(
        "--min-component-novel-pair-support",
        type=int,
        default=2,
        help="minimum distinct read pairs required for a component-novel k-mer to count as supported",
    )
    parser.add_argument(
        "--min-low-pair-component-novel-pair-supported-kmers",
        type=int,
        default=0,
        help=(
            "for low-pair rows, require at least this many component-novel k-mers "
            "to meet --min-component-novel-pair-support; ignored when no component-novel k-mers exist"
        ),
    )
    parser.add_argument(
        "--min-low-pair-component-novel-pair-supported-fraction",
        type=float,
        default=0.0,
        help=(
            "for low-pair rows, require this fraction of component-novel k-mers "
            "to meet --min-component-novel-pair-support"
        ),
    )
    parser.add_argument(
        "--min-materialized-endpoint-extension-bases",
        type=int,
        default=0,
        help=(
            "when reusing a materialized terminal-extension endpoint, reject rows "
            "whose endpoint extension_bases is below this threshold; 0 disables"
        ),
    )
    parser.add_argument(
        "--junction-read-kmer-safety-k",
        type=int,
        default=0,
        help="check final left/bridge/right junction-context k-mers of this length; 0 disables",
    )
    parser.add_argument("--max-junction-novel-read-kmers", type=int, default=0)
    parser.add_argument("--min-junction-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="include observed and reverse-complement read orientations in final-junction safety",
    )
    parser.add_argument(
        "--output-name-mode",
        choices=["legacy", "endpoint-gene-majority"],
        default="legacy",
        help=(
            "naming policy for added bridge records; endpoint-gene-majority emits "
            "a MinTx_c*_g*_i* ID in the larger endpoint gene-like group"
        ),
    )
    args = parser.parse_args()

    if args.junction_read_kmer_safety_k < 0:
        parser.error("--junction-read-kmer-safety-k must be non-negative")
    if args.max_junction_novel_read_kmers < 0:
        parser.error("--max-junction-novel-read-kmers must be non-negative")
    if args.min_selected_pair_support < 0:
        parser.error("--min-selected-pair-support must be non-negative")
    if args.low_pair_support_below < 0:
        parser.error("--low-pair-support-below must be non-negative")
    if args.min_low_pair_bridge_read_kmers < 0:
        parser.error("--min-low-pair-bridge-read-kmers must be non-negative")
    if args.min_low_pair_bridge_read_kmers > 0 and args.low_pair_support_below <= 0:
        parser.error("--min-low-pair-bridge-read-kmers requires --low-pair-support-below > 0")
    if args.low_pair_component_novel_pair_support_below < 0:
        parser.error("--low-pair-component-novel-pair-support-below must be non-negative")
    if args.component_novel_kmer_k < 0:
        parser.error("--component-novel-kmer-k must be non-negative")
    if args.min_component_novel_pair_support < 1:
        parser.error("--min-component-novel-pair-support must be positive")
    if args.min_low_pair_component_novel_pair_supported_kmers < 0:
        parser.error("--min-low-pair-component-novel-pair-supported-kmers must be non-negative")
    if args.min_low_pair_component_novel_pair_supported_fraction < 0:
        parser.error(
            "--min-low-pair-component-novel-pair-supported-fraction must be non-negative"
        )
    if (
        args.component_novel_kmer_k > 0
        and args.low_pair_component_novel_pair_support_below <= 0
    ):
        parser.error(
            "--component-novel-kmer-k requires "
            "--low-pair-component-novel-pair-support-below > 0"
        )
    if args.min_materialized_endpoint_extension_bases < 0:
        parser.error("--min-materialized-endpoint-extension-bases must be non-negative")
    if args.junction_read_kmer_safety_k > 0 and not args.left and not args.right:
        parser.error("--junction-read-kmer-safety-k requires --left or --right reads")
    if args.component_novel_kmer_k > 0 and not args.left and not args.right:
        parser.error("--component-novel-kmer-k requires --left or --right reads")

    records = read_fasta(args.component_fasta)
    selected_rows = read_tsv(args.selected)
    read_records: list[ReadRecord] = []
    if args.left:
        read_records.extend(read_fastx_records(args.left))
    if args.right:
        read_records.extend(read_fastx_records(args.right))
    read_sequences = [record.seq for record in read_records]
    read_kmers = build_read_kmer_set(
        read_sequences, args.junction_read_kmer_safety_k, args.scan_revcomp_reads
    )
    component_kmers = build_component_kmer_set(records, args.component_novel_kmer_k, args.scan_revcomp_reads)
    read_kmer_pair_counts = build_read_kmer_pair_counts(
        read_records, args.component_novel_kmer_k, args.scan_revcomp_reads
    )
    materialized, applied_rows = materialize(
        records, selected_rows, read_kmers, component_kmers, read_kmer_pair_counts, args
    )
    write_fasta(args.out, materialized)
    write_tsv(args.applied_out, applied_rows, APPLIED_FIELDS)
    write_tsv(
        args.summary_out,
        [summary_row(records, selected_rows, materialized, applied_rows, args)],
        SUMMARY_FIELDS,
    )
    return 0


def materialize(
    records: list[FastaRecord],
    selected_rows: list[dict[str, str]],
    read_kmers: set[str],
    component_kmers: set[str],
    read_kmer_pair_counts: dict[str, int],
    args: argparse.Namespace,
) -> tuple[list[FastaRecord], list[dict[str, str]]]:
    by_name = {record.name: record for record in records}
    existing_sequences = {record.seq for record in records}
    selected_by_left: dict[str, list[dict[str, str]]] = {}
    reports: list[dict[str, str]] = []
    used_records: set[str] = set()
    used_output_names = set(by_name)
    mintx_gene_group_counts = count_mintx_gene_groups(records)
    applied_count = 0
    for row in selected_rows:
        left = row.get("left_record", "")
        right = row.get("right_record", "")
        left_record = by_name.get(left)
        right_record = by_name.get(right)
        if left_record is None or right_record is None:
            reports.append(
                report_row(row, "", "missing_record", "missing_record", left_record, right_record)
            )
            continue
        if parse_int(row.get("pair_support", "0")) < args.min_selected_pair_support:
            reports.append(
                report_row(
                    row,
                    "",
                    "filtered_pair_support",
                    "min_selected_pair_support",
                    left_record,
                    right_record,
                )
            )
            continue
        if low_pair_bridge_read_kmers_too_low(row, args):
            reports.append(
                report_row(
                    row,
                    "",
                    "filtered_low_pair_bridge_read_kmers",
                    "min_low_pair_bridge_read_kmers",
                    left_record,
                    right_record,
                )
            )
            continue
        if args.reject_materialized_endpoints and (
            is_materialized_partial_record(left_record) or is_materialized_partial_record(right_record)
        ):
            reports.append(
                report_row(
                    row,
                    "",
                    "materialized_endpoint",
                    "materialized_endpoint_rejected",
                    left_record,
                    right_record,
                )
            )
            continue
        if materialized_endpoint_extension_too_short(left_record, right_record, args):
            reports.append(
                report_row(
                    row,
                    "",
                    "materialized_endpoint_extension",
                    "min_materialized_endpoint_extension_bases",
                    left_record,
                    right_record,
                )
            )
            continue
        left_seq = orient_sequence(left_record.seq, row.get("left_orientation", "+"))
        right_seq = orient_sequence(right_record.seq, row.get("right_orientation", "+"))
        if left_seq is None or right_seq is None:
            reports.append(
                report_row(
                    row,
                    "",
                    "unsupported_orientation",
                    "unsupported_orientation",
                    left_record,
                    right_record,
                )
            )
            continue
        seq = left_seq + row.get("bridge_sequence", "") + right_seq
        safety = junction_read_kmer_safety(left_seq, row.get("bridge_sequence", ""), right_seq, read_kmers, args)
        component_novel_evidence = component_novel_pair_evidence(
            seq,
            component_kmers,
            read_kmer_pair_counts,
            args,
        )
        if component_novel_pair_support_too_low(row, component_novel_evidence, args):
            reports.append(
                report_row(
                    row,
                    "",
                    "component_novel_pair_support_unsafe",
                    "component_novel_pair_support_failed",
                    left_record,
                    right_record,
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if seq in existing_sequences:
            reports.append(
                report_row(
                    row,
                    "",
                    "existing_sequence",
                    "materialized_sequence_already_present",
                    left_record,
                    right_record,
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        if not safety.passes:
            reports.append(
                report_row(
                    row,
                    "",
                    "junction_read_kmer_unsafe",
                    "junction_read_kmer_safety_failed",
                    left_record,
                    right_record,
                    safety,
                    component_novel_evidence,
                )
            )
            continue
        left_reused = left in used_records
        right_reused = right in used_records
        if not args.allow_record_reuse and (left_reused or right_reused):
            reports.append(
                report_row(
                    row,
                    "",
                    "conflict",
                    "record_reused",
                    left_record,
                    right_record,
                    safety,
                    component_novel_evidence,
                    left_reused,
                    right_reused,
                )
            )
            continue
        used_records.add(left)
        used_records.add(right)
        applied_count += 1
        output_name = next_output_name(
            applied_count,
            used_output_names,
            args.output_name_mode,
            left,
            right,
            mintx_gene_group_counts,
        )
        used_output_names.add(output_name)
        output_gene = mintx_gene_prefix(output_name)
        if output_gene:
            mintx_gene_group_counts[output_gene] = mintx_gene_group_counts.get(output_gene, 0) + 1
        existing_sequences.add(seq)
        reports.append(
            report_row(
                row,
                output_name,
                "applied",
                "",
                left_record,
                right_record,
                safety,
                component_novel_evidence,
                left_reused,
                right_reused,
            )
        )
        selected_by_left.setdefault(left, []).append(row | {"output_record_name": output_name})

    out: list[FastaRecord] = []
    for record in records:
        out.append(record)
        for row in selected_by_left.get(record.name, []):
            right = by_name[row["right_record"]]
            left_seq = orient_sequence(record.seq, row.get("left_orientation", "+")) or ""
            right_seq = orient_sequence(right.seq, row.get("right_orientation", "+")) or ""
            seq = left_seq + row.get("bridge_sequence", "") + right_seq
            out.append(FastaRecord(materialized_header(row, len(seq)), seq))
    return out, reports


def next_output_name(
    start_index: int,
    used_names: set[str],
    output_name_mode: str = "legacy",
    left_record: str = "",
    right_record: str = "",
    mintx_gene_group_counts: dict[str, int] | None = None,
) -> str:
    if output_name_mode == "endpoint-gene-majority":
        name = next_endpoint_gene_majority_name(
            used_names,
            left_record,
            right_record,
            mintx_gene_group_counts or {},
        )
        if name:
            return name
    idx = start_index
    while True:
        name = f"partial_internal_bridge_{idx}"
        if name not in used_names:
            return name
        idx += 1


def next_endpoint_gene_majority_name(
    used_names: set[str],
    left_record: str,
    right_record: str,
    mintx_gene_group_counts: dict[str, int],
) -> str:
    prefixes = [
        prefix
        for prefix in [mintx_gene_prefix(left_record), mintx_gene_prefix(right_record)]
        if prefix
    ]
    if not prefixes:
        return ""
    prefix = max(prefixes, key=lambda item: (mintx_gene_group_counts.get(item, 0), item))
    idx = 1
    while f"{prefix}_i{idx}" in used_names:
        idx += 1
    return f"{prefix}_i{idx}"


def count_mintx_gene_groups(records: list[FastaRecord]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for record in records:
        prefix = mintx_gene_prefix(record.name)
        if prefix:
            counts[prefix] = counts.get(prefix, 0) + 1
    return counts


def mintx_gene_prefix(record_name: str) -> str:
    match = re.match(r"^(MinTx_c\d+_g\d+)_i\d+(?:\b|$)", record_name)
    return match.group(1) if match else ""


def report_row(
    row: dict[str, str],
    output_name: str,
    status: str,
    reject_reason: str,
    left_record: FastaRecord | None = None,
    right_record: FastaRecord | None = None,
    safety: ReadKmerSafety | None = None,
    component_novel_evidence: ComponentNovelPairEvidence | None = None,
    left_reused: bool = False,
    right_reused: bool = False,
) -> dict[str, str]:
    safety = safety or ReadKmerSafety("not_evaluated", 0, 0, 0, 1.0)
    component_novel_evidence = component_novel_evidence or ComponentNovelPairEvidence(
        "not_evaluated", 0, 0, 0, 1.0
    )
    return {
        "applied_id": output_name,
        "status": status,
        "selected_id": row.get("selected_id", ""),
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "left_record": row.get("left_record", ""),
        "right_record": row.get("right_record", ""),
        "left_orientation": row.get("left_orientation", "+") or "+",
        "right_orientation": row.get("right_orientation", "+") or "+",
        "left_materialized_endpoint": "true" if is_materialized_partial_record(left_record) else "false",
        "right_materialized_endpoint": "true" if is_materialized_partial_record(right_record) else "false",
        "left_materialized_endpoint_extension_bases": str(materialized_terminal_extension_bases(left_record)),
        "right_materialized_endpoint_extension_bases": str(materialized_terminal_extension_bases(right_record)),
        "left_record_reused": "true" if left_reused else "false",
        "right_record_reused": "true" if right_reused else "false",
        "bridge_sequence": row.get("bridge_sequence", ""),
        "bridge_bases": row.get("bridge_bases", ""),
        "gap_bases": row.get("gap_bases", ""),
        "anchor_bases": row.get("anchor_bases", ""),
        "read_support": row.get("read_support", ""),
        "pair_support": row.get("pair_support", ""),
        "candidate_rows": row.get("candidate_rows", ""),
        "safe_rows": row.get("safe_rows", ""),
        "regression_review_rows": row.get("regression_review_rows", ""),
        "calibration_rows": row.get("calibration_rows", ""),
        "read_kmer_safety_promoted_rows": row.get("read_kmer_safety_promoted_rows", ""),
        "bridge_read_kmers": row.get("bridge_read_kmers", ""),
        "bridge_novel_read_kmers": row.get("bridge_novel_read_kmers", ""),
        "bridge_read_kmer_support_fraction": row.get("bridge_read_kmer_support_fraction", ""),
        "component_novel_kmer_status": component_novel_evidence.status,
        "component_novel_kmer_k": str(component_novel_evidence.k),
        "component_novel_kmers": str(component_novel_evidence.novel_kmers),
        "component_novel_pair_supported_kmers": str(
            component_novel_evidence.pair_supported_kmers
        ),
        "component_novel_pair_supported_fraction": (
            f"{component_novel_evidence.pair_supported_fraction:.12g}"
        ),
        "junction_read_kmer_safety_status": safety.status,
        "junction_read_kmer_safety_k": str(safety.k),
        "junction_context_kmers": str(safety.context_kmers),
        "novel_junction_context_kmers": str(safety.novel_kmers),
        "junction_read_kmer_support_fraction": f"{safety.support_fraction:.12g}",
        "transcripts": row.get("transcripts", ""),
        "bridged_len": row.get("bridged_len", ""),
        "output_record_name": output_name,
        "reject_reason": reject_reason,
    }


def materialized_header(row: dict[str, str], seq_len: int) -> str:
    return (
        f"{row['output_record_name']} len={seq_len}"
        f" materialized_partial_internal_bridge=true"
        f" selected_id={row.get('selected_id', '')}"
        f" label={row.get('label', '')}"
        f" gene_id={row.get('gene_id', '')}"
        f" left={row.get('left_record', '')}"
        f" left_orientation={row.get('left_orientation', '+') or '+'}"
        f" right={row.get('right_record', '')}"
        f" right_orientation={row.get('right_orientation', '+') or '+'}"
        f" bridge_bases={row.get('bridge_bases', '')}"
        f" read_support={row.get('read_support', '')}"
        f" pair_support={row.get('pair_support', '')}"
        f" transcripts={row.get('transcripts', '')}"
    )


def summary_row(
    input_records: list[FastaRecord],
    selected_rows: list[dict[str, str]],
    output_records: list[FastaRecord],
    applied_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    counts = Counter(row.get("status", "") for row in applied_rows)
    applied = [row for row in applied_rows if row.get("status") == "applied"]
    applied_record_reuse = sum(
        row.get("status") == "applied"
        and (row.get("left_record_reused") == "true" or row.get("right_record_reused") == "true")
        for row in applied_rows
    )
    rejected_record_reuse = sum(
        row.get("status") == "conflict"
        and row.get("reject_reason") == "record_reused"
        for row in applied_rows
    )
    top = applied[0] if applied else {}
    return {
        "input_records": str(len(input_records)),
        "input_bases": str(sum(len(record.seq) for record in input_records)),
        "selected_rows": str(len(selected_rows)),
        "applied_rows": str(counts.get("applied", 0)),
        "output_records": str(len(output_records)),
        "output_bases": str(sum(len(record.seq) for record in output_records)),
        "added_records": str(len(output_records) - len(input_records)),
        "added_bases": str(
            sum(len(record.seq) for record in output_records)
            - sum(len(record.seq) for record in input_records)
        ),
        "missing_record_rows": str(counts.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counts.get("unsupported_orientation", 0)),
        "existing_sequence_rows": str(counts.get("existing_sequence", 0)),
        "conflict_rows": str(counts.get("conflict", 0)),
        "applied_record_reuse_rows": str(applied_record_reuse),
        "rejected_record_reuse_rows": str(rejected_record_reuse),
        "filtered_pair_support_rows": str(counts.get("filtered_pair_support", 0)),
        "filtered_low_pair_bridge_read_kmers_rows": str(
            counts.get("filtered_low_pair_bridge_read_kmers", 0)
        ),
        "component_novel_pair_support_rejected_rows": str(
            counts.get("component_novel_pair_support_unsafe", 0)
        ),
        "materialized_endpoint_rejected_rows": str(counts.get("materialized_endpoint", 0)),
        "materialized_endpoint_extension_rejected_rows": str(
            counts.get("materialized_endpoint_extension", 0)
        ),
        "junction_read_kmer_safety_rejected_rows": str(counts.get("junction_read_kmer_unsafe", 0)),
        "selected_safe_rows": str(sum(parse_int(row.get("safe_rows", "0")) > 0 for row in selected_rows)),
        "selected_regression_review_rows": str(
            sum(parse_int(row.get("regression_review_rows", "0")) > 0 for row in selected_rows)
        ),
        "selected_calibration_rows": str(
            sum(parse_int(row.get("calibration_rows", "0")) > 0 for row in selected_rows)
        ),
        "selected_read_kmer_safety_promoted_rows": str(
            sum(
                parse_int(row.get("read_kmer_safety_promoted_rows", "0")) > 0
                for row in selected_rows
            )
        ),
        "applied_safe_rows": str(sum(parse_int(row.get("safe_rows", "0")) > 0 for row in applied)),
        "applied_regression_review_rows": str(
            sum(parse_int(row.get("regression_review_rows", "0")) > 0 for row in applied)
        ),
        "applied_calibration_rows": str(
            sum(parse_int(row.get("calibration_rows", "0")) > 0 for row in applied)
        ),
        "applied_read_kmer_safety_promoted_rows": str(
            sum(
                parse_int(row.get("read_kmer_safety_promoted_rows", "0")) > 0
                for row in applied
            )
        ),
        "top_gene": top.get("gene_id", ""),
        "top_left_record": top.get("left_record", ""),
        "top_right_record": top.get("right_record", ""),
        "top_bridge_sequence": top.get("bridge_sequence", ""),
        "top_read_support": top.get("read_support", ""),
        "top_pair_support": top.get("pair_support", ""),
        "min_selected_pair_support": str(args.min_selected_pair_support),
        "low_pair_support_below": str(args.low_pair_support_below),
        "min_low_pair_bridge_read_kmers": str(args.min_low_pair_bridge_read_kmers),
        "low_pair_component_novel_pair_support_below": str(
            args.low_pair_component_novel_pair_support_below
        ),
        "component_novel_kmer_k": str(args.component_novel_kmer_k),
        "min_component_novel_pair_support": str(args.min_component_novel_pair_support),
        "min_low_pair_component_novel_pair_supported_kmers": str(
            args.min_low_pair_component_novel_pair_supported_kmers
        ),
        "min_low_pair_component_novel_pair_supported_fraction": str(
            args.min_low_pair_component_novel_pair_supported_fraction
        ),
        "allow_record_reuse": "true" if args.allow_record_reuse else "false",
        "reject_materialized_endpoints": "true" if args.reject_materialized_endpoints else "false",
        "min_materialized_endpoint_extension_bases": str(
            args.min_materialized_endpoint_extension_bases
        ),
        "junction_read_kmer_safety_enabled": "true" if args.junction_read_kmer_safety_k > 0 else "false",
        "junction_read_kmer_safety_k": str(args.junction_read_kmer_safety_k),
        "max_junction_novel_read_kmers": str(args.max_junction_novel_read_kmers),
        "min_junction_read_kmer_support_fraction": str(args.min_junction_read_kmer_support_fraction),
        "output_name_mode": args.output_name_mode,
        "out": str(args.out),
        "applied_out": str(args.applied_out),
    }


def is_materialized_partial_record(record: FastaRecord | None) -> bool:
    if record is None:
        return False
    return any(
        token.startswith("materialized_partial_") and token.endswith("=true")
        for token in record.header.split()
    )


def low_pair_bridge_read_kmers_too_low(row: dict[str, str], args: argparse.Namespace) -> bool:
    if args.low_pair_support_below <= 0 or args.min_low_pair_bridge_read_kmers <= 0:
        return False
    pair_support = parse_int(row.get("pair_support", "0"))
    bridge_read_kmers = parse_int(row.get("bridge_read_kmers", "0"))
    return (
        pair_support < args.low_pair_support_below
        and bridge_read_kmers < args.min_low_pair_bridge_read_kmers
    )


def materialized_endpoint_extension_too_short(
    left_record: FastaRecord | None,
    right_record: FastaRecord | None,
    args: argparse.Namespace,
) -> bool:
    threshold = args.min_materialized_endpoint_extension_bases
    if threshold <= 0:
        return False
    return any(
        is_materialized_terminal_extension(record)
        and materialized_terminal_extension_bases(record) < threshold
        for record in (left_record, right_record)
    )


def is_materialized_terminal_extension(record: FastaRecord | None) -> bool:
    return header_value(record, "materialized_partial_terminal_extension") == "true"


def materialized_terminal_extension_bases(record: FastaRecord | None) -> int:
    if not is_materialized_terminal_extension(record):
        return 0
    return parse_int(header_value(record, "extension_bases") or "0")


def component_novel_pair_support_too_low(
    row: dict[str, str],
    evidence: ComponentNovelPairEvidence,
    args: argparse.Namespace,
) -> bool:
    if args.low_pair_component_novel_pair_support_below <= 0:
        return False
    if args.component_novel_kmer_k <= 0:
        return False
    if parse_int(row.get("pair_support", "0")) >= args.low_pair_component_novel_pair_support_below:
        return False
    return not evidence.passes


def component_novel_pair_evidence(
    seq: str,
    component_kmers: set[str],
    read_kmer_pair_counts: dict[str, int],
    args: argparse.Namespace,
) -> ComponentNovelPairEvidence:
    k = args.component_novel_kmer_k
    if k <= 0:
        return ComponentNovelPairEvidence("disabled", 0, 0, 0, 1.0)
    novel_kmers = kmers(seq, k) - component_kmers
    if not novel_kmers:
        return ComponentNovelPairEvidence("pass", k, 0, 0, 1.0)
    supported = sum(
        1
        for mer in novel_kmers
        if read_kmer_pair_counts.get(mer, 0) >= args.min_component_novel_pair_support
    )
    fraction = supported / len(novel_kmers)
    min_supported = args.min_low_pair_component_novel_pair_supported_kmers
    status = (
        "pass"
        if supported >= min_supported
        and fraction >= args.min_low_pair_component_novel_pair_supported_fraction
        else "fail"
    )
    return ComponentNovelPairEvidence(status, k, len(novel_kmers), supported, fraction)


def header_value(record: FastaRecord | None, key: str) -> str:
    if record is None:
        return ""
    prefix = key + "="
    for token in record.header.split():
        if token.startswith(prefix):
            return token[len(prefix) :]
    return ""


def junction_read_kmer_safety(
    left_seq: str,
    bridge: str,
    right_seq: str,
    read_kmers: set[str],
    args: argparse.Namespace,
) -> ReadKmerSafety:
    k = args.junction_read_kmer_safety_k
    if k <= 0:
        return ReadKmerSafety("disabled", 0, 0, 0, 1.0)
    context = junction_context(left_seq, bridge, right_seq, k)
    context_kmers = kmers(context, k)
    if not context_kmers:
        return ReadKmerSafety("pass", k, 0, 0, 1.0)
    supported = len(context_kmers & read_kmers)
    novel = len(context_kmers) - supported
    fraction = supported / len(context_kmers)
    status = (
        "pass"
        if novel <= args.max_junction_novel_read_kmers
        and fraction >= args.min_junction_read_kmer_support_fraction
        else "fail"
    )
    return ReadKmerSafety(status, k, len(context_kmers), novel, fraction)


def junction_context(left_seq: str, bridge: str, right_seq: str, k: int) -> str:
    flank = max(0, k - 1)
    return left_seq[-flank:] + bridge.upper() + right_seq[:flank]


def build_read_kmer_set(reads: list[str], k: int, scan_revcomp: bool) -> set[str]:
    if k <= 0:
        return set()
    out: set[str] = set()
    for read in reads:
        for seq in oriented_reads(read, scan_revcomp):
            out.update(kmers(seq, k))
    return out


def build_component_kmer_set(records: Iterable[FastaRecord], k: int, scan_revcomp: bool) -> set[str]:
    if k <= 0:
        return set()
    out: set[str] = set()
    for record in records:
        for seq in oriented_reads(record.seq, scan_revcomp):
            out.update(kmers(seq, k))
    return out


def build_read_kmer_pair_counts(
    reads: Iterable[ReadRecord],
    k: int,
    scan_revcomp: bool,
) -> dict[str, int]:
    if k <= 0:
        return {}
    pair_sets: dict[str, set[str]] = {}
    for read in reads:
        pair_id = read_pair_id(read.name)
        observed: set[str] = set()
        for seq in oriented_reads(read.seq, scan_revcomp):
            observed.update(kmers(seq, k))
        for mer in observed:
            pair_sets.setdefault(mer, set()).add(pair_id)
    return {mer: len(pair_ids) for mer, pair_ids in pair_sets.items()}


def read_pair_id(name: str) -> str:
    first = name.split()[0] if name.split() else name
    for suffix in ("/1", "/2"):
        if first.endswith(suffix):
            return first[: -len(suffix)]
    return first


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if k <= 0 or len(seq) < k:
        return set()
    return {
        seq[idx : idx + k]
        for idx in range(0, len(seq) - k + 1)
        if "N" not in seq[idx : idx + k]
    }


def oriented_reads(seq: str, scan_revcomp: bool) -> list[str]:
    seq = seq.upper()
    if not scan_revcomp:
        return [seq]
    rc = reverse_complement(seq)
    return [seq] if rc == seq else [seq, rc]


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


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    if orientation == "+":
        return seq.upper()
    if orientation == "-":
        return reverse_complement(seq.upper())
    return None


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fastx(path: Path) -> list[str]:
    return [record.seq for record in read_fastx_records(path)]


def read_fastx_records(path: Path) -> list[ReadRecord]:
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_records(handle)
        return read_fasta_sequence_records(handle)


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fastq_records(handle) -> list[ReadRecord]:
    reads: list[ReadRecord] = []
    while True:
        name = handle.readline().strip()
        if not name:
            return reads
        seq = handle.readline().strip().upper()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            raise ValueError("truncated FASTQ record")
        reads.append(ReadRecord(name[1:].split()[0] if name.startswith("@") else name, seq))


def read_fasta_sequence_records(handle) -> list[ReadRecord]:
    records: list[ReadRecord] = []
    header: str | None = None
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append(ReadRecord(header.split()[0], "".join(parts).upper()))
            header = line[1:]
            parts = []
        else:
            parts.append(line)
    if header is not None:
        records.append(ReadRecord(header.split()[0], "".join(parts).upper()))
    return records


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
