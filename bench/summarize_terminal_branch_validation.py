#!/usr/bin/env python3
"""Validate terminal branch proxy rows with read/novel-kmer evidence."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


OUT_FIELDS = [
    "applied_id",
    "bridge_id",
    "validation_recommendation",
    "validation_reason",
    "proxy_recommendation",
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "output_record",
    "extension_bases",
    "selected_terminal_extension_bases",
    "unvalidated_tail_bases",
    "branch_novel_kmers",
    "branch_novel_kmer_fraction",
    "selected_read_kmers",
    "selected_read_supported_kmers",
    "selected_read_unsupported_kmers",
    "selected_read_support_fraction",
    "selected_read_internal_unsupported_base_span_count",
    "selected_read_longest_unsupported_base_span_bases",
    "selected_read_unsupported_base_spans",
    "selected_terminal_extension_read_unsupported_kmers",
    "selected_terminal_extension_read_support_fraction",
    "carrier_duplicate_extension",
]

SUMMARY_FIELDS = [
    "proxy_rows",
    "reject_existing_carrier_branch_rows",
    "requires_branch_validation_rows",
    "reject_unsupported_novel_tail_rows",
    "validated_branch_rows",
    "missing_bridge_rows",
    "branch_novel_kmer_rows",
    "read_unsupported_rows",
    "max_unvalidated_tail_bases",
    "max_branch_novel_kmers",
    "max_selected_read_unsupported_kmers",
    "proxy",
    "bridges",
    "out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--proxy", required=True, type=Path)
    parser.add_argument("--bridges", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--max-selected-read-unsupported-kmers", type=int, default=0)
    parser.add_argument("--max-unvalidated-tail-bases", type=int, default=0)
    args = parser.parse_args()

    if args.max_selected_read_unsupported_kmers < 0:
        parser.error("--max-selected-read-unsupported-kmers must be non-negative")
    if args.max_unvalidated_tail_bases < 0:
        parser.error("--max-unvalidated-tail-bases must be non-negative")

    proxy_rows = read_tsv(args.proxy)
    bridges_by_id = keyed_rows(read_tsv(args.bridges), "bridge_id")
    out_rows = [validation_row(row, bridges_by_id.get(row.get("bridge_id", ""), {}), args) for row in proxy_rows]
    write_tsv(args.out, out_rows, OUT_FIELDS)
    write_tsv(args.summary_out, [summary_row(out_rows, args)], SUMMARY_FIELDS)
    return 0


def validation_row(
    proxy: dict[str, str],
    bridge: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str]:
    extension_bases = parse_int(proxy.get("extension_bases", "0"))
    selected_terminal_extension_bases = parse_int(
        proxy.get("selected_terminal_extension_bases", "0")
    )
    unvalidated_tail_bases = max(0, extension_bases - selected_terminal_extension_bases)
    selected_read_unsupported_kmers = parse_int(
        bridge.get("selected_read_unsupported_kmers", "0")
    )
    branch_novel_kmers = parse_int(proxy.get("branch_novel_kmers", "0"))
    recommendation, reason = recommendation_for_row(
        proxy,
        bridge,
        branch_novel_kmers,
        selected_read_unsupported_kmers,
        unvalidated_tail_bases,
        args,
    )
    return {
        "applied_id": proxy.get("applied_id", ""),
        "bridge_id": proxy.get("bridge_id", ""),
        "validation_recommendation": recommendation,
        "validation_reason": reason,
        "proxy_recommendation": proxy.get("proxy_recommendation", ""),
        "gene_id": proxy.get("gene_id", ""),
        "transcripts": proxy.get("transcripts", ""),
        "terminal_record": proxy.get("terminal_record", ""),
        "terminal_side": proxy.get("terminal_side", ""),
        "output_record": proxy.get("output_record", ""),
        "extension_bases": proxy.get("extension_bases", ""),
        "selected_terminal_extension_bases": proxy.get("selected_terminal_extension_bases", ""),
        "unvalidated_tail_bases": str(unvalidated_tail_bases),
        "branch_novel_kmers": proxy.get("branch_novel_kmers", ""),
        "branch_novel_kmer_fraction": proxy.get("branch_novel_kmer_fraction", ""),
        "selected_read_kmers": bridge.get("selected_read_kmers", ""),
        "selected_read_supported_kmers": bridge.get("selected_read_supported_kmers", ""),
        "selected_read_unsupported_kmers": bridge.get("selected_read_unsupported_kmers", ""),
        "selected_read_support_fraction": bridge.get("selected_read_support_fraction", ""),
        "selected_read_internal_unsupported_base_span_count": bridge.get(
            "selected_read_internal_unsupported_base_span_count", ""
        ),
        "selected_read_longest_unsupported_base_span_bases": bridge.get(
            "selected_read_longest_unsupported_base_span_bases", ""
        ),
        "selected_read_unsupported_base_spans": bridge.get(
            "selected_read_unsupported_base_spans", ""
        ),
        "selected_terminal_extension_read_unsupported_kmers": bridge.get(
            "selected_terminal_extension_read_unsupported_kmers", ""
        ),
        "selected_terminal_extension_read_support_fraction": bridge.get(
            "selected_terminal_extension_read_support_fraction", ""
        ),
        "carrier_duplicate_extension": proxy.get("carrier_duplicate_extension", ""),
    }


def recommendation_for_row(
    proxy: dict[str, str],
    bridge: dict[str, str],
    branch_novel_kmers: int,
    selected_read_unsupported_kmers: int,
    unvalidated_tail_bases: int,
    args: argparse.Namespace,
) -> tuple[str, str]:
    proxy_recommendation = proxy.get("proxy_recommendation", "")
    if proxy_recommendation == "reject_existing_carrier_branch":
        return "reject_existing_carrier_branch", "carrier_duplicate_extension"
    if not bridge:
        return "missing_bridge_row", "bridge_id_not_found"
    reasons = []
    if branch_novel_kmers > 0:
        reasons.append("branch_novel_kmers")
    if selected_read_unsupported_kmers > args.max_selected_read_unsupported_kmers:
        reasons.append("selected_read_unsupported_kmers")
    if unvalidated_tail_bases > args.max_unvalidated_tail_bases:
        reasons.append("unvalidated_tail_bases")
    if reasons:
        return "reject_unsupported_novel_tail", ";".join(reasons)
    return "validated_branch", "passes_read_novel_tail_validation"


def summary_row(rows: list[dict[str, str]], args: argparse.Namespace) -> dict[str, str]:
    return {
        "proxy_rows": str(len(rows)),
        "reject_existing_carrier_branch_rows": count(rows, "reject_existing_carrier_branch"),
        "requires_branch_validation_rows": str(
            sum(row.get("proxy_recommendation", "") == "requires_branch_validation" for row in rows)
        ),
        "reject_unsupported_novel_tail_rows": count(rows, "reject_unsupported_novel_tail"),
        "validated_branch_rows": count(rows, "validated_branch"),
        "missing_bridge_rows": count(rows, "missing_bridge_row"),
        "branch_novel_kmer_rows": str(
            sum(parse_int(row.get("branch_novel_kmers", "0")) > 0 for row in rows)
        ),
        "read_unsupported_rows": str(
            sum(parse_int(row.get("selected_read_unsupported_kmers", "0")) > 0 for row in rows)
        ),
        "max_unvalidated_tail_bases": str(
            max((parse_int(row.get("unvalidated_tail_bases", "0")) for row in rows), default=0)
        ),
        "max_branch_novel_kmers": str(
            max((parse_int(row.get("branch_novel_kmers", "0")) for row in rows), default=0)
        ),
        "max_selected_read_unsupported_kmers": str(
            max((parse_int(row.get("selected_read_unsupported_kmers", "0")) for row in rows), default=0)
        ),
        "proxy": str(args.proxy),
        "bridges": str(args.bridges),
        "out": str(args.out),
    }


def count(rows: list[dict[str, str]], recommendation: str) -> str:
    return str(sum(row.get("validation_recommendation", "") == recommendation for row in rows))


def keyed_rows(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row.get(key, ""): row for row in rows if row.get(key, "")}


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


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


if __name__ == "__main__":
    raise SystemExit(main())
