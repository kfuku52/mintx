#!/usr/bin/env python3
"""Build a truth-free worklist for terminal branch fullification candidates."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


OUT_FIELDS = [
    "bridge_id",
    "next_action",
    "next_reason",
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "target_record",
    "source_kind",
    "target_kind",
    "materialization_ready",
    "selected_terminal_extension_bases",
    "selected_terminal_extension_read_unsupported_kmers",
    "selected_terminal_extension_read_support_fraction",
    "selected_component_contained",
    "selected_component_novel_kmers",
    "selected_component_containing_records",
    "selected_proxy_recommendation",
    "full_validation_recommendation",
    "full_validation_reason",
    "full_validation_unvalidated_tail_bases",
    "full_validation_branch_novel_kmers",
    "full_validation_selected_read_unsupported_kmers",
]

SUMMARY_FIELDS = [
    "bridge_rows",
    "worklist_rows",
    "ready_rows",
    "not_ready_rows",
    "replay_validated_branch_rows",
    "drop_unsupported_novel_tail_rows",
    "drop_existing_carrier_branch_rows",
    "drop_terminal_extension_unsupported_rows",
    "drop_not_component_contained_rows",
    "drop_component_novel_rows",
    "audit_full_bridge_validation_rows",
    "audit_missing_branch_proxy_rows",
    "max_selected_terminal_extension_bases",
    "max_full_validation_unvalidated_tail_bases",
    "max_full_validation_branch_novel_kmers",
    "max_full_validation_selected_read_unsupported_kmers",
    "gene_id_filter",
    "terminal_record_filter",
    "transcript_filter",
    "bridges",
    "selected_proxy",
    "full_validation",
    "out",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridges", required=True, type=Path)
    parser.add_argument("--selected-proxy", type=Path)
    parser.add_argument("--full-validation", type=Path)
    parser.add_argument("--gene-id", action="append", default=[])
    parser.add_argument("--terminal-record", action="append", default=[])
    parser.add_argument("--transcript", action="append", default=[])
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    bridge_rows = read_tsv(args.bridges)
    selected_proxy = keyed_rows(read_tsv(args.selected_proxy), "bridge_id") if args.selected_proxy else {}
    full_validation = (
        keyed_rows(read_tsv(args.full_validation), "bridge_id") if args.full_validation else {}
    )

    out_rows = [
        worklist_row(row, selected_proxy.get(row.get("bridge_id", "")), full_validation.get(row.get("bridge_id", "")))
        for row in bridge_rows
        if row_matches_filters(row, args)
    ]
    write_tsv(args.out, out_rows, OUT_FIELDS)
    write_tsv(args.summary_out, [summary_row(bridge_rows, out_rows, args)], SUMMARY_FIELDS)
    return 0


def worklist_row(
    bridge: dict[str, str],
    selected_proxy: dict[str, str] | None,
    full_validation: dict[str, str] | None,
) -> dict[str, str]:
    action, reason = classify_candidate(bridge, selected_proxy, full_validation)
    return {
        "bridge_id": bridge.get("bridge_id", ""),
        "next_action": action,
        "next_reason": reason,
        "gene_id": bridge.get("gene_id", ""),
        "transcripts": bridge.get("transcripts", ""),
        "terminal_record": terminal_component_record(bridge),
        "terminal_side": bridge.get("terminal_boundary_side", ""),
        "target_record": mate_component_record(bridge),
        "source_kind": bridge.get("source_kind", ""),
        "target_kind": bridge.get("target_kind", ""),
        "materialization_ready": bridge.get("materialization_ready", ""),
        "selected_terminal_extension_bases": bridge.get("selected_terminal_extension_bases", ""),
        "selected_terminal_extension_read_unsupported_kmers": bridge.get(
            "selected_terminal_extension_read_unsupported_kmers", ""
        ),
        "selected_terminal_extension_read_support_fraction": bridge.get(
            "selected_terminal_extension_read_support_fraction", ""
        ),
        "selected_component_contained": bridge.get("selected_component_contained", ""),
        "selected_component_novel_kmers": bridge.get("selected_component_novel_kmers", ""),
        "selected_component_containing_records": bridge.get("selected_component_containing_records", ""),
        "selected_proxy_recommendation": (selected_proxy or {}).get("proxy_recommendation", ""),
        "full_validation_recommendation": (full_validation or {}).get(
            "validation_recommendation", ""
        ),
        "full_validation_reason": (full_validation or {}).get("validation_reason", ""),
        "full_validation_unvalidated_tail_bases": (full_validation or {}).get(
            "unvalidated_tail_bases", ""
        ),
        "full_validation_branch_novel_kmers": (full_validation or {}).get(
            "branch_novel_kmers", ""
        ),
        "full_validation_selected_read_unsupported_kmers": (full_validation or {}).get(
            "selected_read_unsupported_kmers", ""
        ),
    }


def classify_candidate(
    bridge: dict[str, str],
    selected_proxy: dict[str, str] | None,
    full_validation: dict[str, str] | None,
) -> tuple[str, str]:
    if bridge.get("materialization_ready", "") != "true":
        return "not_ready", "materialization_ready_false"

    full_recommendation = (full_validation or {}).get("validation_recommendation", "")
    if full_recommendation == "validated_branch":
        return "replay_validated_branch", "passes_full_branch_validation"
    if full_recommendation == "reject_unsupported_novel_tail":
        return "drop_unsupported_novel_tail", (full_validation or {}).get(
            "validation_reason", "full_branch_validation_reject"
        )
    if full_recommendation == "reject_existing_carrier_branch":
        return "drop_existing_carrier_branch", "full_branch_validation_carrier_duplicate"

    selected_recommendation = (selected_proxy or {}).get("proxy_recommendation", "")
    if selected_recommendation == "reject_existing_carrier_branch":
        return "drop_existing_carrier_branch", "selected_terminal_carrier_duplicate"
    if selected_recommendation == "requires_branch_validation":
        return "audit_full_bridge_validation", "selected_terminal_requires_full_validation"

    if parse_int(bridge.get("selected_terminal_extension_read_unsupported_kmers", "0")) > 0:
        return "drop_terminal_extension_unsupported", "terminal_extension_read_unsupported_kmers"
    if bridge.get("selected_component_contained", "") != "true":
        return "drop_not_component_contained", "selected_component_not_contained"
    if parse_int(bridge.get("selected_component_novel_kmers", "0")) > 0:
        return "drop_component_novel", "selected_component_novel_kmers"
    return "audit_missing_branch_proxy", "ready_without_proxy_or_validation"


def row_matches_filters(row: dict[str, str], args: argparse.Namespace) -> bool:
    if args.gene_id and row.get("gene_id", "") not in set(args.gene_id):
        return False
    terminal_record = terminal_component_record(row)
    if args.terminal_record and terminal_record not in set(args.terminal_record):
        return False
    if args.transcript:
        transcripts = set(split_semicolon(row.get("transcripts", "")))
        if not transcripts.intersection(args.transcript):
            return False
    return True


def summary_row(
    bridge_rows: list[dict[str, str]],
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        "bridge_rows": str(len(bridge_rows)),
        "worklist_rows": str(len(rows)),
        "ready_rows": str(
            sum(row.get("materialization_ready", "") == "true" for row in rows)
        ),
        "not_ready_rows": count_action(rows, "not_ready"),
        "replay_validated_branch_rows": count_action(rows, "replay_validated_branch"),
        "drop_unsupported_novel_tail_rows": count_action(rows, "drop_unsupported_novel_tail"),
        "drop_existing_carrier_branch_rows": count_action(rows, "drop_existing_carrier_branch"),
        "drop_terminal_extension_unsupported_rows": count_action(
            rows, "drop_terminal_extension_unsupported"
        ),
        "drop_not_component_contained_rows": count_action(rows, "drop_not_component_contained"),
        "drop_component_novel_rows": count_action(rows, "drop_component_novel"),
        "audit_full_bridge_validation_rows": count_action(rows, "audit_full_bridge_validation"),
        "audit_missing_branch_proxy_rows": count_action(rows, "audit_missing_branch_proxy"),
        "max_selected_terminal_extension_bases": str(
            max((parse_int(row.get("selected_terminal_extension_bases", "0")) for row in rows), default=0)
        ),
        "max_full_validation_unvalidated_tail_bases": str(
            max((parse_int(row.get("full_validation_unvalidated_tail_bases", "0")) for row in rows), default=0)
        ),
        "max_full_validation_branch_novel_kmers": str(
            max((parse_int(row.get("full_validation_branch_novel_kmers", "0")) for row in rows), default=0)
        ),
        "max_full_validation_selected_read_unsupported_kmers": str(
            max(
                (
                    parse_int(row.get("full_validation_selected_read_unsupported_kmers", "0"))
                    for row in rows
                ),
                default=0,
            )
        ),
        "gene_id_filter": ";".join(args.gene_id),
        "terminal_record_filter": ";".join(args.terminal_record),
        "transcript_filter": ";".join(args.transcript),
        "bridges": str(args.bridges),
        "selected_proxy": str(args.selected_proxy or ""),
        "full_validation": str(args.full_validation or ""),
        "out": str(args.out),
    }


def count_action(rows: list[dict[str, str]], action: str) -> str:
    return str(sum(row.get("next_action", "") == action for row in rows))


def terminal_component_record(row: dict[str, str]) -> str:
    if row.get("source_kind", "") == "terminal":
        return row.get("source_component_record", "")
    if row.get("target_kind", "") == "terminal":
        return row.get("target_component_record", "")
    return ""


def mate_component_record(row: dict[str, str]) -> str:
    if row.get("source_kind", "") == "terminal":
        return row.get("target_component_record", "")
    if row.get("target_kind", "") == "terminal":
        return row.get("source_component_record", "")
    return ""


def split_semicolon(raw: str) -> list[str]:
    return [part for part in raw.split(";") if part]


def keyed_rows(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row.get(key, ""): row for row in rows if row.get(key, "")}


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def read_tsv(path: Path | None) -> list[dict[str, str]]:
    if path is None:
        return []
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
