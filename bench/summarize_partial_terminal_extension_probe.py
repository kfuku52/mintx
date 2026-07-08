#!/usr/bin/env python3
"""Summarize partial-terminal extension probe rows against terminal targets."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


DETAIL_FIELDS = [
    "label",
    "source_target_row",
    "transcript",
    "gene_id",
    "terminal_side",
    "gap_bases",
    "terminal_record",
    "target_priority_score",
    "candidate_id",
    "probe_status",
    "probe_bucket",
    "extension_bases",
    "gap_after_extension_bases",
    "gap_closed_fraction",
    "read_support",
    "support_margin",
    "distant_support_margin",
    "mate_containment_support",
    "extension_sequence",
]

SUMMARY_FIELDS = [
    "target_rows",
    "probe_rows",
    "missing_probe_rows",
    "candidate_rows",
    "positive_margin_rows",
    "gap_closed_rows",
    "near_closed_rows",
    "short_signal_rows",
    "unsupported_rows",
    "max_extension_bases",
    "max_gap_closed_fraction",
    "total_extension_bases",
    "left_candidate_rows",
    "right_candidate_rows",
    "top_label",
    "top_transcript",
    "top_terminal_side",
    "top_extension_bases",
    "top_gap_after_extension_bases",
    "top_gap_closed_fraction",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terminal-targets", required=True, type=Path)
    parser.add_argument(
        "--probe-candidates",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="probe_partial_terminal_extensions.py candidates TSV, labeled by target label",
    )
    parser.add_argument("--near-closed-fraction", type=float, default=0.5)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    if not 0.0 <= args.near_closed_fraction <= 1.0:
        parser.error("--near-closed-fraction must be between 0 and 1")

    target_rows = indexed_targets(read_tsv(args.terminal_targets))
    probe_rows = indexed_probe_rows(args.probe_candidates)
    details = []
    for key, target in target_rows.items():
        probe = probe_rows.get(key, {})
        details.append(detail_row(key, target, probe, args.near_closed_fraction))
    details.sort(key=detail_sort_key)
    write_tsv(args.out, DETAIL_FIELDS, details)
    write_tsv(args.summary_out, SUMMARY_FIELDS, [summary_row(details)])
    return 0


def indexed_targets(rows: list[dict[str, str]]) -> dict[tuple[str, str], dict[str, str]]:
    counters: Counter[str] = Counter()
    out = {}
    for row in rows:
        label = row.get("label", "")
        counters[label] += 1
        out[(label, str(counters[label]))] = row
    return out


def indexed_probe_rows(specs: list[str]) -> dict[tuple[str, str], dict[str, str]]:
    out = {}
    for label, path in labeled_paths(specs):
        for row in read_tsv(path):
            source_target_row = row.get("source_target_row", "")
            if source_target_row:
                out[(label, source_target_row)] = row
    return out


def labeled_paths(specs: list[str]) -> list[tuple[str, Path]]:
    out = []
    for spec in specs:
        if "=" in spec:
            label, path = spec.split("=", 1)
        else:
            path = spec
            label = Path(path).parent.name or Path(path).stem
        out.append((label, Path(path)))
    return out


def detail_row(
    key: tuple[str, str],
    target: dict[str, str],
    probe: dict[str, str],
    near_closed_fraction: float,
) -> dict[str, str]:
    label, source_target_row = key
    gap_closed_fraction = parse_float(probe.get("gap_closed_fraction", "0"))
    extension_bases = parse_int(probe.get("extension_bases", "0"))
    status = probe.get("status", "missing_probe")
    bucket = probe_bucket(status, extension_bases, gap_closed_fraction, near_closed_fraction)
    return {
        "label": label,
        "source_target_row": source_target_row,
        "transcript": target.get("transcript", ""),
        "gene_id": target.get("gene_id", ""),
        "terminal_side": target.get("terminal_side", ""),
        "gap_bases": target.get("gap_bases", ""),
        "terminal_record": target.get("terminal_record", ""),
        "target_priority_score": target.get("terminal_priority_score", ""),
        "candidate_id": probe.get("candidate_id", ""),
        "probe_status": status,
        "probe_bucket": bucket,
        "extension_bases": str(extension_bases),
        "gap_after_extension_bases": probe.get("gap_after_extension_bases", target.get("gap_bases", "")),
        "gap_closed_fraction": format_float(gap_closed_fraction),
        "read_support": probe.get("read_support", "0"),
        "support_margin": probe.get("support_margin", "0"),
        "distant_support_margin": probe.get("distant_support_margin", "0"),
        "mate_containment_support": probe.get("mate_containment_support", "0"),
        "extension_sequence": probe.get("extension_sequence", ""),
    }


def probe_bucket(
    status: str,
    extension_bases: int,
    gap_closed_fraction: float,
    near_closed_fraction: float,
) -> str:
    if status == "missing_probe":
        return "missing_probe"
    if status != "candidate":
        return "unsupported"
    if gap_closed_fraction >= 1.0:
        return "gap_closed"
    if gap_closed_fraction >= near_closed_fraction:
        return "near_closed"
    if extension_bases > 0:
        return "short_signal"
    return "unsupported"


def summary_row(rows: list[dict[str, str]]) -> dict[str, str]:
    candidate_rows = [row for row in rows if row["probe_status"] == "candidate"]
    positive_margin_rows = [row for row in candidate_rows if parse_int(row["support_margin"]) > 0]
    top = candidate_rows[0] if candidate_rows else {}
    return {
        "target_rows": str(len(rows)),
        "probe_rows": str(sum(row["probe_status"] != "missing_probe" for row in rows)),
        "missing_probe_rows": str(sum(row["probe_status"] == "missing_probe" for row in rows)),
        "candidate_rows": str(len(candidate_rows)),
        "positive_margin_rows": str(len(positive_margin_rows)),
        "gap_closed_rows": str(count_bucket(rows, "gap_closed")),
        "near_closed_rows": str(count_bucket(rows, "near_closed")),
        "short_signal_rows": str(count_bucket(rows, "short_signal")),
        "unsupported_rows": str(count_bucket(rows, "unsupported")),
        "max_extension_bases": str(max((parse_int(row["extension_bases"]) for row in rows), default=0)),
        "max_gap_closed_fraction": format_float(
            max((parse_float(row["gap_closed_fraction"]) for row in rows), default=0.0)
        ),
        "total_extension_bases": str(sum(parse_int(row["extension_bases"]) for row in rows)),
        "left_candidate_rows": str(
            sum(row["probe_status"] == "candidate" and row["terminal_side"] == "left" for row in rows)
        ),
        "right_candidate_rows": str(
            sum(row["probe_status"] == "candidate" and row["terminal_side"] == "right" for row in rows)
        ),
        "top_label": top.get("label", ""),
        "top_transcript": top.get("transcript", ""),
        "top_terminal_side": top.get("terminal_side", ""),
        "top_extension_bases": top.get("extension_bases", ""),
        "top_gap_after_extension_bases": top.get("gap_after_extension_bases", ""),
        "top_gap_closed_fraction": top.get("gap_closed_fraction", ""),
    }


def count_bucket(rows: list[dict[str, str]], bucket: str) -> int:
    return sum(row["probe_bucket"] == bucket for row in rows)


def detail_sort_key(row: dict[str, str]) -> tuple[int, int, float, float, str, str]:
    return (
        row["probe_status"] != "candidate",
        -parse_int(row["extension_bases"]),
        -parse_float(row["gap_closed_fraction"]),
        -parse_float(row["target_priority_score"]),
        row["label"],
        row["source_target_row"],
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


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


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
