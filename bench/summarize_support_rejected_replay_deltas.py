#!/usr/bin/env python3
"""Summarize transcript-level deltas from support-rejected replay probes."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUMMARY_FIELDS = [
    "label",
    "baseline_per_transcript",
    "replay_per_transcript",
    "selected",
    "selected_rows",
    "selected_added_bases",
    "transcripts",
    "changed_transcripts",
    "interval_improved_transcripts",
    "interval_worsened_transcripts",
    "kmer_improved_transcripts",
    "kmer_worsened_transcripts",
    "status_improved_transcripts",
    "status_worsened_transcripts",
    "terminal_gap_improved_transcripts",
    "terminal_gap_worsened_transcripts",
    "largest_gap_improved_transcripts",
    "largest_gap_worsened_transcripts",
    "full_interval_before",
    "full_interval_after",
    "full_interval_delta",
    "full_kmer_before",
    "full_kmer_after",
    "full_kmer_delta",
    "interval_75_before",
    "interval_75_after",
    "interval_75_delta",
    "interval_50_before",
    "interval_50_after",
    "interval_50_delta",
    "interval_coverage_delta_sum",
    "kmer_coverage_delta_sum",
    "terminal_gap_delta_sum",
    "largest_gap_delta_sum",
    "max_interval_coverage_delta",
    "max_kmer_coverage_delta",
    "max_terminal_gap_improvement",
    "max_largest_gap_improvement",
]

RECORD_FIELDS = [
    "label",
    "transcript",
    "gene_id",
    "copy_group",
    "length",
    "status_before",
    "status_after",
    "status_delta",
    "interval_coverage_before",
    "interval_coverage_after",
    "interval_coverage_delta",
    "kmer_coverage_before",
    "kmer_coverage_after",
    "kmer_coverage_delta",
    "terminal_gap_before",
    "terminal_gap_after",
    "terminal_gap_delta",
    "largest_gap_before",
    "largest_gap_after",
    "largest_gap_delta",
    "full_interval_before",
    "full_interval_after",
    "full_kmer_before",
    "full_kmer_after",
    "covered_intervals_before",
    "covered_intervals_after",
    "hits_before",
    "hits_after",
]

STATUS_RANK = {
    "missing": 0,
    "partial": 1,
    "truth_contained": 2,
    "full": 3,
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-per-transcript", required=True, type=Path)
    parser.add_argument("--replay-per-transcript", required=True, type=Path)
    parser.add_argument(
        "--selected",
        type=Path,
        help="optional replay_selected.tsv used to report selected row/base counts",
    )
    parser.add_argument("--out", required=True, type=Path, help="summary TSV")
    parser.add_argument(
        "--records-out",
        type=Path,
        help="optional changed transcript delta TSV",
    )
    parser.add_argument("--label", default="replay")
    args = parser.parse_args()

    baseline = read_per_transcript(args.baseline_per_transcript)
    replay = read_per_transcript(args.replay_per_transcript)
    selected = read_selected(args.selected) if args.selected else []
    records = build_delta_records(args.label, baseline, replay)
    write_tsv(args.out, [summarize(args, baseline, replay, selected, records)], SUMMARY_FIELDS)
    if args.records_out:
        write_tsv(args.records_out, records, RECORD_FIELDS)
    return 0


def read_per_transcript(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as handle:
        return {
            row["transcript"]: dict(row)
            for row in csv.DictReader(handle, delimiter="\t")
            if row.get("transcript")
        }


def read_selected(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def build_delta_records(
    label: str,
    baseline: dict[str, dict[str, str]],
    replay: dict[str, dict[str, str]],
) -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for transcript in sorted(set(baseline) & set(replay)):
        before = baseline[transcript]
        after = replay[transcript]
        interval_delta = parse_float(after.get("interval_coverage")) - parse_float(
            before.get("interval_coverage")
        )
        kmer_delta = parse_float(after.get("kmer_coverage")) - parse_float(
            before.get("kmer_coverage")
        )
        terminal_gap_before = terminal_gap(before)
        terminal_gap_after = terminal_gap(after)
        terminal_gap_delta = terminal_gap_after - terminal_gap_before
        largest_gap_delta = parse_float(after.get("largest_gap_bases")) - parse_float(
            before.get("largest_gap_bases")
        )
        status_delta = compare_status(before.get("status", ""), after.get("status", ""))
        changed = (
            abs(interval_delta) > 1e-12
            or abs(kmer_delta) > 1e-12
            or abs(terminal_gap_delta) > 1e-12
            or abs(largest_gap_delta) > 1e-12
            or status_delta != 0
            or before.get("full_interval", "") != after.get("full_interval", "")
            or before.get("full_kmer", "") != after.get("full_kmer", "")
        )
        if not changed:
            continue
        records.append(
            {
                "label": label,
                "transcript": transcript,
                "gene_id": after.get("gene_id", before.get("gene_id", "")),
                "copy_group": after.get("copy_group", before.get("copy_group", "")),
                "length": after.get("length", before.get("length", "")),
                "status_before": before.get("status", ""),
                "status_after": after.get("status", ""),
                "status_delta": format_int(status_delta),
                "interval_coverage_before": format_float(
                    parse_float(before.get("interval_coverage"))
                ),
                "interval_coverage_after": format_float(
                    parse_float(after.get("interval_coverage"))
                ),
                "interval_coverage_delta": format_float(interval_delta),
                "kmer_coverage_before": format_float(parse_float(before.get("kmer_coverage"))),
                "kmer_coverage_after": format_float(parse_float(after.get("kmer_coverage"))),
                "kmer_coverage_delta": format_float(kmer_delta),
                "terminal_gap_before": format_float(terminal_gap_before),
                "terminal_gap_after": format_float(terminal_gap_after),
                "terminal_gap_delta": format_float(terminal_gap_delta),
                "largest_gap_before": format_float(parse_float(before.get("largest_gap_bases"))),
                "largest_gap_after": format_float(parse_float(after.get("largest_gap_bases"))),
                "largest_gap_delta": format_float(largest_gap_delta),
                "full_interval_before": before.get("full_interval", ""),
                "full_interval_after": after.get("full_interval", ""),
                "full_kmer_before": before.get("full_kmer", ""),
                "full_kmer_after": after.get("full_kmer", ""),
                "covered_intervals_before": before.get("covered_intervals", ""),
                "covered_intervals_after": after.get("covered_intervals", ""),
                "hits_before": before.get("hits", ""),
                "hits_after": after.get("hits", ""),
            }
        )
    records.sort(
        key=lambda row: (
            -parse_float(row["interval_coverage_delta"]),
            -parse_float(row["kmer_coverage_delta"]),
            row["transcript"],
        )
    )
    return records


def summarize(
    args: argparse.Namespace,
    baseline: dict[str, dict[str, str]],
    replay: dict[str, dict[str, str]],
    selected: list[dict[str, str]],
    records: list[dict[str, str]],
) -> dict[str, str]:
    shared = set(baseline) & set(replay)
    base_rows = [baseline[key] for key in shared]
    replay_rows = [replay[key] for key in shared]
    interval_deltas = [parse_float(row["interval_coverage_delta"]) for row in records]
    kmer_deltas = [parse_float(row["kmer_coverage_delta"]) for row in records]
    terminal_gap_deltas = [parse_float(row["terminal_gap_delta"]) for row in records]
    largest_gap_deltas = [parse_float(row["largest_gap_delta"]) for row in records]
    return {
        "label": args.label,
        "baseline_per_transcript": str(args.baseline_per_transcript),
        "replay_per_transcript": str(args.replay_per_transcript),
        "selected": str(args.selected or ""),
        "selected_rows": str(len(selected)),
        "selected_added_bases": str(sum(parse_int(row.get("added_bases")) for row in selected)),
        "transcripts": str(len(shared)),
        "changed_transcripts": str(len(records)),
        "interval_improved_transcripts": count_if(interval_deltas, lambda value: value > 0),
        "interval_worsened_transcripts": count_if(interval_deltas, lambda value: value < 0),
        "kmer_improved_transcripts": count_if(kmer_deltas, lambda value: value > 0),
        "kmer_worsened_transcripts": count_if(kmer_deltas, lambda value: value < 0),
        "status_improved_transcripts": str(
            sum(parse_int(row["status_delta"]) > 0 for row in records)
        ),
        "status_worsened_transcripts": str(
            sum(parse_int(row["status_delta"]) < 0 for row in records)
        ),
        "terminal_gap_improved_transcripts": count_if(
            terminal_gap_deltas, lambda value: value < 0
        ),
        "terminal_gap_worsened_transcripts": count_if(
            terminal_gap_deltas, lambda value: value > 0
        ),
        "largest_gap_improved_transcripts": count_if(
            largest_gap_deltas, lambda value: value < 0
        ),
        "largest_gap_worsened_transcripts": count_if(
            largest_gap_deltas, lambda value: value > 0
        ),
        "full_interval_before": str(sum(is_true(row.get("full_interval")) for row in base_rows)),
        "full_interval_after": str(sum(is_true(row.get("full_interval")) for row in replay_rows)),
        "full_interval_delta": str(
            sum(is_true(row.get("full_interval")) for row in replay_rows)
            - sum(is_true(row.get("full_interval")) for row in base_rows)
        ),
        "full_kmer_before": str(sum(is_true(row.get("full_kmer")) for row in base_rows)),
        "full_kmer_after": str(sum(is_true(row.get("full_kmer")) for row in replay_rows)),
        "full_kmer_delta": str(
            sum(is_true(row.get("full_kmer")) for row in replay_rows)
            - sum(is_true(row.get("full_kmer")) for row in base_rows)
        ),
        "interval_75_before": str(count_interval_at_least(base_rows, 0.75)),
        "interval_75_after": str(count_interval_at_least(replay_rows, 0.75)),
        "interval_75_delta": str(
            count_interval_at_least(replay_rows, 0.75)
            - count_interval_at_least(base_rows, 0.75)
        ),
        "interval_50_before": str(count_interval_at_least(base_rows, 0.50)),
        "interval_50_after": str(count_interval_at_least(replay_rows, 0.50)),
        "interval_50_delta": str(
            count_interval_at_least(replay_rows, 0.50)
            - count_interval_at_least(base_rows, 0.50)
        ),
        "interval_coverage_delta_sum": format_float(sum(interval_deltas)),
        "kmer_coverage_delta_sum": format_float(sum(kmer_deltas)),
        "terminal_gap_delta_sum": format_float(sum(terminal_gap_deltas)),
        "largest_gap_delta_sum": format_float(sum(largest_gap_deltas)),
        "max_interval_coverage_delta": format_float(max(interval_deltas, default=0.0)),
        "max_kmer_coverage_delta": format_float(max(kmer_deltas, default=0.0)),
        "max_terminal_gap_improvement": format_float(
            abs(min(terminal_gap_deltas, default=0.0))
        ),
        "max_largest_gap_improvement": format_float(
            abs(min(largest_gap_deltas, default=0.0))
        ),
    }


def terminal_gap(row: dict[str, str]) -> float:
    return parse_float(row.get("left_gap_bases")) + parse_float(row.get("right_gap_bases"))


def compare_status(before: str, after: str) -> int:
    return STATUS_RANK.get(after, 0) - STATUS_RANK.get(before, 0)


def count_interval_at_least(rows: list[dict[str, str]], threshold: float) -> int:
    return sum(parse_float(row.get("interval_coverage")) >= threshold for row in rows)


def count_if(values: list[float], predicate) -> str:
    return str(sum(predicate(value) for value in values))


def is_true(text: str | None) -> bool:
    return str(text or "").strip().lower() in {"1", "true", "yes", "y"}


def parse_float(text: str | None) -> float:
    raw = str(text or "").strip()
    if not raw:
        return 0.0
    return float(raw)


def parse_int(text: str | None) -> int:
    return int(parse_float(text))


def format_float(value: float) -> str:
    return f"{value:.6f}"


def format_int(value: int) -> str:
    return str(value)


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
            writer.writerow(row)


if __name__ == "__main__":
    raise SystemExit(main())
