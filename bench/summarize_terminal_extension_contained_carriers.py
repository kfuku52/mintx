#!/usr/bin/env python3
"""Summarize component-contained terminal-extension bridge carriers."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


OUT_FIELDS = [
    "bridge_id",
    "gene_id",
    "transcripts",
    "terminal_side",
    "terminal_record",
    "target_record",
    "selected_terminal_extension_bases",
    "selected_terminal_extension_read_unsupported_kmers",
    "selected_terminal_extension_read_support_fraction",
    "containing_record",
    "containing_orientation",
    "containing_offset",
    "containing_relation",
    "source_record_status",
    "carrier_record_status",
    "source_best_truth_kmer_transcript",
    "carrier_best_truth_kmer_transcript",
    "carrier_best_truth_kmer_coverage",
    "carrier_contains_truth",
    "same_transcript_compared",
    "best_shared_transcript",
    "source_left_gap_bases",
    "source_right_gap_bases",
    "carrier_left_gap_bases",
    "carrier_right_gap_bases",
    "terminal_side_gap_delta",
    "total_gap_delta",
    "recommendation",
]

SUMMARY_FIELDS = [
    "bridge_rows",
    "candidate_bridge_rows",
    "containing_rows",
    "unique_containing_records",
    "same_transcript_compared_rows",
    "terminal_gap_improved_rows",
    "terminal_gap_unchanged_rows",
    "terminal_gap_worsened_rows",
    "carrier_contains_truth_rows",
    "recommended_rows",
    "min_terminal_side_gap_delta",
    "max_terminal_side_gap_delta",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridges", required=True, type=Path)
    parser.add_argument("--per-record", required=True, type=Path)
    parser.add_argument("--per-transcript", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--min-terminal-extension-bases", type=int, default=1)
    parser.add_argument("--max-extension-unsupported-kmers", type=int, default=0)
    args = parser.parse_args()

    if args.min_terminal_extension_bases < 0:
        parser.error("--min-terminal-extension-bases must be non-negative")
    if args.max_extension_unsupported_kmers < 0:
        parser.error("--max-extension-unsupported-kmers must be non-negative")

    bridge_rows = read_tsv(args.bridges)
    per_record = {row.get("record", ""): row for row in read_tsv(args.per_record)}
    per_transcript = {row.get("transcript", ""): row for row in read_tsv(args.per_transcript)}
    out_rows = summarize_carriers(bridge_rows, per_record, per_transcript, args)
    write_tsv(args.out, out_rows, OUT_FIELDS)
    write_tsv(args.summary_out, [summary_row(bridge_rows, out_rows, args)], SUMMARY_FIELDS)
    return 0


def summarize_carriers(
    bridge_rows: list[dict[str, str]],
    per_record: dict[str, dict[str, str]],
    per_transcript: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for bridge in bridge_rows:
        if not candidate_bridge(bridge, args):
            continue
        terminal_record = terminal_component_record(bridge)
        source_truth = per_record.get(terminal_record, {})
        source_hits = parse_record_hits(source_truth.get("hits", ""), per_transcript)
        for hit in parse_containing_records(bridge.get("selected_component_containing_records", "")):
            carrier_truth = per_record.get(hit["record"], {})
            carrier_hits = parse_record_hits(carrier_truth.get("hits", ""), per_transcript)
            comparison = best_gap_comparison(
                source_hits,
                carrier_hits,
                bridge.get("terminal_boundary_side", ""),
            )
            recommendation = carrier_recommendation(comparison, carrier_truth)
            rows.append(
                {
                    "bridge_id": bridge.get("bridge_id", ""),
                    "gene_id": bridge.get("gene_id", ""),
                    "transcripts": bridge.get("transcripts", ""),
                    "terminal_side": bridge.get("terminal_boundary_side", ""),
                    "terminal_record": terminal_record,
                    "target_record": mate_component_record(bridge),
                    "selected_terminal_extension_bases": bridge.get(
                        "selected_terminal_extension_bases", "0"
                    ),
                    "selected_terminal_extension_read_unsupported_kmers": bridge.get(
                        "selected_terminal_extension_read_unsupported_kmers", "0"
                    ),
                    "selected_terminal_extension_read_support_fraction": bridge.get(
                        "selected_terminal_extension_read_support_fraction", "0"
                    ),
                    "containing_record": hit["record"],
                    "containing_orientation": hit["orientation"],
                    "containing_offset": hit["offset"],
                    "containing_relation": containing_relation(bridge, hit["record"]),
                    "source_record_status": source_truth.get("status", ""),
                    "carrier_record_status": carrier_truth.get("status", ""),
                    "source_best_truth_kmer_transcript": source_truth.get(
                        "best_truth_kmer_transcript", ""
                    ),
                    "carrier_best_truth_kmer_transcript": carrier_truth.get(
                        "best_truth_kmer_transcript", ""
                    ),
                    "carrier_best_truth_kmer_coverage": carrier_truth.get(
                        "best_truth_kmer_coverage", ""
                    ),
                    "carrier_contains_truth": carrier_truth.get("contains_truth", "0"),
                    "same_transcript_compared": "true" if comparison else "false",
                    "best_shared_transcript": comparison.get("transcript", ""),
                    "source_left_gap_bases": comparison.get("source_left_gap_bases", ""),
                    "source_right_gap_bases": comparison.get("source_right_gap_bases", ""),
                    "carrier_left_gap_bases": comparison.get("carrier_left_gap_bases", ""),
                    "carrier_right_gap_bases": comparison.get("carrier_right_gap_bases", ""),
                    "terminal_side_gap_delta": comparison.get("terminal_side_gap_delta", ""),
                    "total_gap_delta": comparison.get("total_gap_delta", ""),
                    "recommendation": recommendation,
                }
            )
    return rows


def candidate_bridge(row: dict[str, str], args: argparse.Namespace) -> bool:
    if row.get("materialization_ready", "") != "true":
        return False
    if row.get("selected_component_contained", "") != "true":
        return False
    if parse_int(row.get("selected_terminal_extension_bases", "0")) < args.min_terminal_extension_bases:
        return False
    return (
        parse_int(row.get("selected_terminal_extension_read_unsupported_kmers", "0"))
        <= args.max_extension_unsupported_kmers
    )


def parse_containing_records(raw: str) -> list[dict[str, str]]:
    hits = []
    for part in raw.split(";"):
        if not part:
            continue
        try:
            record, orientation, offset = part.rsplit(":", 2)
        except ValueError:
            continue
        hits.append({"record": record, "orientation": orientation, "offset": offset})
    return hits


def parse_record_hits(
    raw: str,
    per_transcript: dict[str, dict[str, str]],
) -> list[dict[str, int | str]]:
    hits: list[dict[str, int | str]] = []
    for part in raw.split(";"):
        if not part:
            continue
        try:
            transcript_range, orientation = part.rsplit(":", 1)
            transcript, interval = transcript_range.rsplit(":", 1)
            start_raw, end_raw = interval.split("-", 1)
        except ValueError:
            continue
        length = parse_int(per_transcript.get(transcript, {}).get("length", "0"))
        if length <= 0:
            continue
        start = parse_int(start_raw)
        end = parse_int(end_raw)
        hits.append(
            {
                "transcript": transcript,
                "orientation": orientation,
                "left_gap_bases": start,
                "right_gap_bases": max(0, length - end),
                "total_gap_bases": start + max(0, length - end),
            }
        )
    return hits


def best_gap_comparison(
    source_hits: list[dict[str, int | str]],
    carrier_hits: list[dict[str, int | str]],
    terminal_side: str,
) -> dict[str, str]:
    best: dict[str, str] = {}
    best_key: tuple[int, int, str] | None = None
    for source in source_hits:
        for carrier in carrier_hits:
            if source["transcript"] != carrier["transcript"]:
                continue
            side_key = "left_gap_bases" if terminal_side == "left" else "right_gap_bases"
            side_delta = int(carrier[side_key]) - int(source[side_key])
            total_delta = int(carrier["total_gap_bases"]) - int(source["total_gap_bases"])
            key = (side_delta, total_delta, str(source["transcript"]))
            if best_key is not None and key >= best_key:
                continue
            best_key = key
            best = {
                "transcript": str(source["transcript"]),
                "source_left_gap_bases": str(source["left_gap_bases"]),
                "source_right_gap_bases": str(source["right_gap_bases"]),
                "carrier_left_gap_bases": str(carrier["left_gap_bases"]),
                "carrier_right_gap_bases": str(carrier["right_gap_bases"]),
                "terminal_side_gap_delta": str(side_delta),
                "total_gap_delta": str(total_delta),
            }
    return best


def carrier_recommendation(
    comparison: dict[str, str],
    carrier_truth: dict[str, str],
) -> str:
    if carrier_truth.get("contains_truth", "0") == "1":
        return "carrier_contains_truth"
    if not comparison:
        return "no_same_truth_hit"
    side_delta = parse_int(comparison.get("terminal_side_gap_delta", "0"))
    if side_delta < 0:
        return "carrier_improves_terminal_gap"
    if side_delta == 0:
        return "duplicate_no_terminal_gap_gain"
    return "carrier_worsens_terminal_gap"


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


def containing_relation(row: dict[str, str], record: str) -> str:
    roles = []
    if record == row.get("source_component_record", ""):
        roles.append("source")
    if record == row.get("target_component_record", ""):
        roles.append("target")
    return ";".join(roles) if roles else "other"


def summary_row(
    bridge_rows: list[dict[str, str]],
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    side_deltas = [
        parse_int(row["terminal_side_gap_delta"])
        for row in rows
        if row.get("terminal_side_gap_delta", "") != ""
    ]
    return {
        "bridge_rows": str(len(bridge_rows)),
        "candidate_bridge_rows": str(sum(candidate_bridge(row, args) for row in bridge_rows)),
        "containing_rows": str(len(rows)),
        "unique_containing_records": str(len({row["containing_record"] for row in rows})),
        "same_transcript_compared_rows": str(
            sum(row.get("same_transcript_compared", "") == "true" for row in rows)
        ),
        "terminal_gap_improved_rows": str(sum(delta < 0 for delta in side_deltas)),
        "terminal_gap_unchanged_rows": str(sum(delta == 0 for delta in side_deltas)),
        "terminal_gap_worsened_rows": str(sum(delta > 0 for delta in side_deltas)),
        "carrier_contains_truth_rows": str(
            sum(row.get("carrier_contains_truth", "0") == "1" for row in rows)
        ),
        "recommended_rows": str(
            sum(
                row.get("recommendation", "")
                in {"carrier_contains_truth", "carrier_improves_terminal_gap"}
                for row in rows
            )
        ),
        "min_terminal_side_gap_delta": str(min(side_deltas)) if side_deltas else "",
        "max_terminal_side_gap_delta": str(max(side_deltas)) if side_deltas else "",
    }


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
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
