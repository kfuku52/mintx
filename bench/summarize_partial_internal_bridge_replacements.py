#!/usr/bin/env python3
"""Summarize internal-bridge endpoint replacement/suppression candidates."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


FIELDS = [
    "endpoint_record",
    "endpoint_len",
    "endpoint_sides",
    "materialized_endpoint_sides",
    "materialized_endpoint",
    "endpoint_kmers",
    "redundant_kmers",
    "kmer_redundant_fraction",
    "kmer_redundant",
    "containing_records",
    "containing_record_count",
    "containing_bridge_records",
    "containing_bridge_record_count",
    "containing_nonbridge_records",
    "containing_nonbridge_record_count",
    "applied_bridge_rows",
    "applied_bridge_records",
    "selected_rows",
    "existing_sequence_rows",
    "conflict_rows",
    "filtered_pair_support_rows",
    "filtered_low_pair_bridge_read_kmers_rows",
    "materialized_endpoint_extension_rows",
    "max_applied_bridge_component_novel_kmers",
    "max_applied_bridge_component_novel_pair_supported_kmers",
    "max_applied_bridge_component_novel_pair_supported_fraction",
    "bridge_pair_validated_suppression_ready",
    "bridge_pair_count_validated_suppression_ready",
    "recommendation",
    "recommendation_reason",
]

SUMMARY_FIELDS = [
    "endpoint_rows",
    "missing_endpoint_rows",
    "kmer_redundant_rows",
    "contained_endpoint_rows",
    "contained_by_bridge_rows",
    "contained_by_nonbridge_rows",
    "automatic_suppression_rows",
    "bridge_pair_validated_suppression_rows",
    "bridge_pair_count_validated_suppression_rows",
    "guarded_suppression_rows",
    "requires_interval_guard_rows",
    "keep_unique_kmer_rows",
    "min_bridge_component_novel_kmers",
    "min_bridge_component_novel_pair_supported_kmers",
    "min_bridge_component_novel_pair_supported_fraction",
    "min_bridge_component_novel_pair_supported_kmers_for_count",
    "min_bridge_component_novel_pair_supported_count_fraction",
    "k",
    "assembly",
    "applied",
    "out",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--applied", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", "--kmer-size", type=int, default=25)
    parser.add_argument("--min-bridge-component-novel-kmers", type=int, default=1)
    parser.add_argument("--min-bridge-component-novel-pair-supported-kmers", type=int, default=1)
    parser.add_argument(
        "--min-bridge-component-novel-pair-supported-fraction",
        type=float,
        default=0.6,
    )
    parser.add_argument(
        "--min-bridge-component-novel-pair-supported-kmers-for-count",
        type=int,
        default=0,
        help=(
            "opt-in absolute pair-supported component-novel k-mer floor for bridge endpoint "
            "suppression; 0 disables the count-backed gate"
        ),
    )
    parser.add_argument(
        "--min-bridge-component-novel-pair-supported-count-fraction",
        type=float,
        default=0.0,
        help="minimum support fraction for the opt-in count-backed bridge endpoint gate",
    )
    args = parser.parse_args()

    if args.kmer_size < 1:
        parser.error("--kmer-size must be positive")
    if args.min_bridge_component_novel_kmers < 0:
        parser.error("--min-bridge-component-novel-kmers must be non-negative")
    if args.min_bridge_component_novel_pair_supported_kmers < 0:
        parser.error("--min-bridge-component-novel-pair-supported-kmers must be non-negative")
    if not 0 <= args.min_bridge_component_novel_pair_supported_fraction <= 1:
        parser.error("--min-bridge-component-novel-pair-supported-fraction must be in [0, 1]")
    if args.min_bridge_component_novel_pair_supported_kmers_for_count < 0:
        parser.error(
            "--min-bridge-component-novel-pair-supported-kmers-for-count must be non-negative"
        )
    if not 0 <= args.min_bridge_component_novel_pair_supported_count_fraction <= 1:
        parser.error(
            "--min-bridge-component-novel-pair-supported-count-fraction must be in [0, 1]"
        )

    records = read_fasta(args.assembly)
    applied_rows = read_tsv(args.applied)
    rows = replacement_rows(records, applied_rows, args)
    write_tsv(args.out, rows, FIELDS)
    write_tsv(args.summary_out, [summary_row(rows, args)], SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def replacement_rows(
    records: list[FastaRecord],
    applied_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    k = args.kmer_size
    by_name = {record.name: record for record in records}
    applied_bridge_records = {
        row.get("output_record_name", "") or row.get("applied_id", "")
        for row in applied_rows
        if row.get("status") == "applied"
    }
    endpoints = endpoint_records(applied_rows)
    rows = []
    for endpoint in endpoints:
        record = by_name.get(endpoint)
        if record is None:
            rows.append(missing_endpoint_row(endpoint, applied_rows, k))
            continue
        endpoint_kmers = kmers(record.seq, k)
        redundant = endpoint_kmers & kmers_without(records, endpoint, k)
        containing = containing_records(records, endpoint, record.seq)
        containing_bridge = [name for name in containing if name in applied_bridge_records]
        containing_nonbridge = [name for name in containing if name not in applied_bridge_records]
        status_counts = Counter(
            row.get("status", "")
            for row in applied_rows
            if row.get("left_record", "") == endpoint or row.get("right_record", "") == endpoint
        )
        applied_for_endpoint = [
            row
            for row in applied_rows
            if row.get("status") == "applied"
            and (row.get("left_record", "") == endpoint or row.get("right_record", "") == endpoint)
        ]
        materialized_sides = materialized_endpoint_sides(endpoint, applied_for_endpoint)
        bridge_evidence = bridge_pair_evidence(applied_for_endpoint)
        bridge_pair_validated_ready = bridge_pair_validated(bridge_evidence, args)
        bridge_pair_count_validated_ready = bridge_pair_count_validated(bridge_evidence, args)
        recommendation, reason = recommendation_for(
            endpoint_kmers=endpoint_kmers,
            redundant_kmers=redundant,
            containing=containing,
            containing_bridge=containing_bridge,
            containing_nonbridge=containing_nonbridge,
            filtered_pair_support_rows=status_counts.get("filtered_pair_support", 0),
            filtered_low_pair_bridge_read_kmers_rows=status_counts.get(
                "filtered_low_pair_bridge_read_kmers", 0
            ),
            materialized_endpoint=bool(materialized_sides),
            bridge_pair_validated=bridge_pair_validated_ready,
            bridge_pair_count_validated=bridge_pair_count_validated_ready,
        )
        rows.append(
            {
                "endpoint_record": endpoint,
                "endpoint_len": str(len(record.seq)),
                "endpoint_sides": endpoint_sides(endpoint, applied_for_endpoint),
                "materialized_endpoint_sides": ";".join(materialized_sides),
                "materialized_endpoint": "true" if materialized_sides else "false",
                "endpoint_kmers": str(len(endpoint_kmers)),
                "redundant_kmers": str(len(redundant)),
                "kmer_redundant_fraction": format_fraction(len(redundant), len(endpoint_kmers)),
                "kmer_redundant": "true" if len(redundant) == len(endpoint_kmers) else "false",
                "containing_records": ";".join(containing),
                "containing_record_count": str(len(containing)),
                "containing_bridge_records": ";".join(containing_bridge),
                "containing_bridge_record_count": str(len(containing_bridge)),
                "containing_nonbridge_records": ";".join(containing_nonbridge),
                "containing_nonbridge_record_count": str(len(containing_nonbridge)),
                "applied_bridge_rows": str(len(applied_for_endpoint)),
                "applied_bridge_records": ";".join(
                    row.get("output_record_name", "") or row.get("applied_id", "")
                    for row in applied_for_endpoint
                ),
                "selected_rows": str(sum(status_counts.values())),
                "existing_sequence_rows": str(status_counts.get("existing_sequence", 0)),
                "conflict_rows": str(status_counts.get("conflict", 0)),
                "filtered_pair_support_rows": str(status_counts.get("filtered_pair_support", 0)),
                "filtered_low_pair_bridge_read_kmers_rows": str(
                    status_counts.get("filtered_low_pair_bridge_read_kmers", 0)
                ),
                "materialized_endpoint_extension_rows": str(
                    status_counts.get("materialized_endpoint_extension", 0)
                ),
                "max_applied_bridge_component_novel_kmers": str(bridge_evidence[0]),
                "max_applied_bridge_component_novel_pair_supported_kmers": str(
                    bridge_evidence[1]
                ),
                "max_applied_bridge_component_novel_pair_supported_fraction": format_fraction_float(
                    bridge_evidence[2]
                ),
                "bridge_pair_validated_suppression_ready": (
                    "true" if bridge_pair_validated_ready else "false"
                ),
                "bridge_pair_count_validated_suppression_ready": (
                    "true" if bridge_pair_count_validated_ready else "false"
                ),
                "recommendation": recommendation,
                "recommendation_reason": reason,
            }
        )
    rows.sort(key=replacement_sort_key)
    return rows


def endpoint_records(applied_rows: list[dict[str, str]]) -> list[str]:
    endpoints: list[str] = []
    for row in applied_rows:
        if row.get("status") != "applied":
            continue
        for field in ("left_record", "right_record"):
            name = row.get(field, "")
            if name and name not in endpoints:
                endpoints.append(name)
    return endpoints


def missing_endpoint_row(endpoint: str, applied_rows: list[dict[str, str]], k: int) -> dict[str, str]:
    selected = sum(
        row.get("left_record", "") == endpoint or row.get("right_record", "") == endpoint
        for row in applied_rows
    )
    return {
        "endpoint_record": endpoint,
        "endpoint_len": "0",
        "endpoint_sides": "",
        "materialized_endpoint_sides": "",
        "materialized_endpoint": "false",
        "endpoint_kmers": "0",
        "redundant_kmers": "0",
        "kmer_redundant_fraction": "1",
        "kmer_redundant": "true",
        "containing_records": "",
        "containing_record_count": "0",
        "containing_bridge_records": "",
        "containing_bridge_record_count": "0",
        "containing_nonbridge_records": "",
        "containing_nonbridge_record_count": "0",
        "applied_bridge_rows": "0",
        "applied_bridge_records": "",
        "selected_rows": str(selected),
        "existing_sequence_rows": "0",
        "conflict_rows": "0",
        "filtered_pair_support_rows": "0",
        "filtered_low_pair_bridge_read_kmers_rows": "0",
        "materialized_endpoint_extension_rows": "0",
        "max_applied_bridge_component_novel_kmers": "0",
        "max_applied_bridge_component_novel_pair_supported_kmers": "0",
        "max_applied_bridge_component_novel_pair_supported_fraction": "0",
        "bridge_pair_validated_suppression_ready": "false",
        "bridge_pair_count_validated_suppression_ready": "false",
        "recommendation": "missing_endpoint",
        "recommendation_reason": f"endpoint record not found in assembly for k={k}",
    }


def recommendation_for(
    endpoint_kmers: set[str],
    redundant_kmers: set[str],
    containing: list[str],
    containing_bridge: list[str],
    containing_nonbridge: list[str],
    filtered_pair_support_rows: int = 0,
    filtered_low_pair_bridge_read_kmers_rows: int = 0,
    materialized_endpoint: bool = False,
    bridge_pair_validated: bool = False,
    bridge_pair_count_validated: bool = False,
) -> tuple[str, str]:
    if len(redundant_kmers) != len(endpoint_kmers):
        return "keep_unique_kmers", "endpoint has k-mers not represented by the remaining assembly"
    if not containing:
        return "kmer_redundant_not_contained", "endpoint k-mers are redundant but no full containing record exists"
    if materialized_endpoint and containing_bridge:
        return "requires_interval_guard", "materialized bridge endpoint may carry alternate interval evidence"
    if containing_bridge and bridge_pair_validated:
        return (
            "bridge_pair_validated_suppression_candidate",
            "endpoint is redundant and contained by a bridge with pair-supported component-novel sequence",
        )
    if containing_bridge and bridge_pair_count_validated:
        return (
            "bridge_pair_count_validated_suppression_candidate",
            "endpoint is redundant and contained by a bridge with enough pair-supported component-novel k-mers",
        )
    if containing_bridge:
        if (
            not materialized_endpoint
            and filtered_pair_support_rows + filtered_low_pair_bridge_read_kmers_rows > 0
        ):
            return (
                "guarded_suppression_candidate",
                "endpoint is bridge-contained, non-materialized, and has filtered bridge-support evidence",
            )
        return "requires_interval_guard", "endpoint is bridge-contained but may carry alternate interval evidence"
    if containing_nonbridge:
        return "automatic_suppression_candidate", "endpoint is k-mer redundant and contained by a non-bridge record"
    return "review", "endpoint requires manual replacement review"


def bridge_pair_evidence(applied_rows: list[dict[str, str]]) -> tuple[int, int, float]:
    novel = 0
    supported = 0
    fraction = 0.0
    for row in applied_rows:
        novel = max(novel, parse_int(row.get("component_novel_kmers", "0")))
        supported = max(
            supported,
            parse_int(row.get("component_novel_pair_supported_kmers", "0")),
        )
        fraction = max(
            fraction,
            parse_float(row.get("component_novel_pair_supported_fraction", "0")),
        )
    return novel, supported, fraction


def bridge_pair_validated(
    evidence: tuple[int, int, float],
    args: argparse.Namespace,
) -> bool:
    novel, supported, fraction = evidence
    return (
        novel >= args.min_bridge_component_novel_kmers
        and supported >= args.min_bridge_component_novel_pair_supported_kmers
        and fraction >= args.min_bridge_component_novel_pair_supported_fraction
    )


def bridge_pair_count_validated(
    evidence: tuple[int, int, float],
    args: argparse.Namespace,
) -> bool:
    novel, supported, fraction = evidence
    count_floor = args.min_bridge_component_novel_pair_supported_kmers_for_count
    return (
        count_floor > 0
        and novel >= args.min_bridge_component_novel_kmers
        and supported >= count_floor
        and fraction >= args.min_bridge_component_novel_pair_supported_count_fraction
    )


def endpoint_sides(endpoint: str, applied_rows: list[dict[str, str]]) -> str:
    sides = []
    if any(row.get("left_record", "") == endpoint for row in applied_rows):
        sides.append("left")
    if any(row.get("right_record", "") == endpoint for row in applied_rows):
        sides.append("right")
    return ";".join(sides)


def materialized_endpoint_sides(endpoint: str, applied_rows: list[dict[str, str]]) -> list[str]:
    sides = []
    if any(
        row.get("left_record", "") == endpoint
        and parse_bool(row.get("left_materialized_endpoint", ""))
        for row in applied_rows
    ):
        sides.append("left")
    if any(
        row.get("right_record", "") == endpoint
        and parse_bool(row.get("right_materialized_endpoint", ""))
        for row in applied_rows
    ):
        sides.append("right")
    return sides


def containing_records(records: list[FastaRecord], endpoint: str, seq: str) -> list[str]:
    rc = reverse_complement(seq)
    out = []
    for record in records:
        if record.name == endpoint:
            continue
        if seq in record.seq or rc in record.seq:
            out.append(record.name)
    return out


def kmers_without(records: list[FastaRecord], omitted: str, k: int) -> set[str]:
    out: set[str] = set()
    for record in records:
        if record.name == omitted:
            continue
        out.update(kmers(record.seq, k))
    return out


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {
        seq[idx : idx + k]
        for idx in range(0, len(seq) - k + 1)
        if "N" not in seq[idx : idx + k]
    }


def summary_row(rows: list[dict[str, str]], args: argparse.Namespace) -> dict[str, str]:
    counts = Counter(row.get("recommendation", "") for row in rows)
    return {
        "endpoint_rows": str(len(rows)),
        "missing_endpoint_rows": str(counts.get("missing_endpoint", 0)),
        "kmer_redundant_rows": str(sum(row.get("kmer_redundant") == "true" for row in rows)),
        "contained_endpoint_rows": str(sum(parse_int(row.get("containing_record_count", "0")) > 0 for row in rows)),
        "contained_by_bridge_rows": str(sum(parse_int(row.get("containing_bridge_record_count", "0")) > 0 for row in rows)),
        "contained_by_nonbridge_rows": str(sum(parse_int(row.get("containing_nonbridge_record_count", "0")) > 0 for row in rows)),
        "automatic_suppression_rows": str(counts.get("automatic_suppression_candidate", 0)),
        "bridge_pair_validated_suppression_rows": str(
            counts.get("bridge_pair_validated_suppression_candidate", 0)
        ),
        "bridge_pair_count_validated_suppression_rows": str(
            counts.get("bridge_pair_count_validated_suppression_candidate", 0)
        ),
        "guarded_suppression_rows": str(counts.get("guarded_suppression_candidate", 0)),
        "requires_interval_guard_rows": str(counts.get("requires_interval_guard", 0)),
        "keep_unique_kmer_rows": str(counts.get("keep_unique_kmers", 0)),
        "min_bridge_component_novel_kmers": str(args.min_bridge_component_novel_kmers),
        "min_bridge_component_novel_pair_supported_kmers": str(
            args.min_bridge_component_novel_pair_supported_kmers
        ),
        "min_bridge_component_novel_pair_supported_fraction": format_fraction_float(
            args.min_bridge_component_novel_pair_supported_fraction
        ),
        "min_bridge_component_novel_pair_supported_kmers_for_count": str(
            args.min_bridge_component_novel_pair_supported_kmers_for_count
        ),
        "min_bridge_component_novel_pair_supported_count_fraction": format_fraction_float(
            args.min_bridge_component_novel_pair_supported_count_fraction
        ),
        "k": str(args.kmer_size),
        "assembly": str(args.assembly),
        "applied": str(args.applied),
        "out": str(args.out),
    }


def replacement_sort_key(row: dict[str, str]) -> tuple[int, int, str]:
    rank = {
        "automatic_suppression_candidate": 0,
        "bridge_pair_validated_suppression_candidate": 1,
        "bridge_pair_count_validated_suppression_candidate": 2,
        "guarded_suppression_candidate": 3,
        "requires_interval_guard": 4,
        "kmer_redundant_not_contained": 5,
        "keep_unique_kmers": 6,
        "missing_endpoint": 7,
    }.get(row.get("recommendation", ""), 9)
    return (
        rank,
        -parse_int(row.get("endpoint_len", "0")),
        row.get("endpoint_record", ""),
    )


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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def format_fraction(numerator: int, denominator: int) -> str:
    if denominator == 0:
        return "1"
    return f"{numerator / denominator:.12g}"


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except ValueError:
        return 0.0


def format_fraction_float(value: float) -> str:
    return f"{value:.12g}"


def parse_bool(raw: str) -> bool:
    return raw.strip().lower() in {"1", "true", "yes"}


if __name__ == "__main__":
    raise SystemExit(main())
