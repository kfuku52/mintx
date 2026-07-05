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
    "interval_25_before",
    "interval_25_after",
    "interval_25_delta",
    "interval_coverage_delta_sum",
    "kmer_coverage_delta_sum",
    "terminal_gap_delta_sum",
    "largest_gap_delta_sum",
    "max_interval_coverage_delta",
    "max_kmer_coverage_delta",
    "max_terminal_gap_improvement",
    "max_largest_gap_improvement",
    "target_transcripts",
    "target_changed_transcripts",
    "target_interval_improved_transcripts",
    "target_interval_worsened_transcripts",
    "target_kmer_improved_transcripts",
    "target_kmer_worsened_transcripts",
    "target_terminal_gap_improved_transcripts",
    "target_terminal_gap_worsened_transcripts",
    "target_largest_gap_improved_transcripts",
    "target_largest_gap_worsened_transcripts",
    "target_recovered_converted_transcripts",
    "target_full_interval_converted_transcripts",
    "target_full_kmer_converted_transcripts",
    "target_interval_75_converted_transcripts",
    "target_interval_50_converted_transcripts",
    "target_interval_25_converted_transcripts",
    "target_completion_bucket_changed_transcripts",
    "target_completion_bucket_resolved_transcripts",
    "target_terminal_gap_delta_sum",
    "target_largest_gap_delta_sum",
    "target_uncovered_delta_sum",
]

COMPLETION_METRICS = [
    "completion_hit_partial_transcripts",
    "completion_high_coverage_partial_transcripts",
    "completion_near_full_partial_transcripts",
    "completion_extend_transcripts",
    "completion_extend_left_transcripts",
    "completion_extend_right_transcripts",
    "completion_extend_both_transcripts",
    "completion_extend_then_stitch_transcripts",
    "completion_stitch_bridge_transcripts",
    "completion_kmer_ordering_transcripts",
    "completion_low_coverage_expand_transcripts",
    "completion_no_hit_full_kmer_transcripts",
    "completion_missing_sequence_transcripts",
    "completion_terminal_gap_bases",
    "completion_internal_gap_bases",
    "completion_uncovered_bases",
]

for metric in COMPLETION_METRICS:
    SUMMARY_FIELDS.extend([f"{metric}_before", f"{metric}_after", f"{metric}_delta"])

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
    "interval_25_before",
    "interval_25_after",
    "interval_25_delta",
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
    "completion_bucket_before",
    "completion_bucket_after",
    "primary_completion_action_before",
    "primary_completion_action_after",
    "missing_side_before",
    "missing_side_after",
    "target_partial",
    "target_resolved",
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
    parser.add_argument("--full-threshold", type=float, default=0.9)
    parser.add_argument("--near-margin", type=float, default=0.1)
    parser.add_argument("--min-partial-coverage", type=float, default=0.5)
    args = parser.parse_args()

    baseline = read_per_transcript(args.baseline_per_transcript)
    replay = read_per_transcript(args.replay_per_transcript)
    selected = read_selected(args.selected) if args.selected else []
    records = build_delta_records(args.label, baseline, replay, args)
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
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    records: list[dict[str, str]] = []
    for transcript in sorted(set(baseline) & set(replay)):
        before = baseline[transcript]
        after = replay[transcript]
        before_completion = classify_completion(before, args)
        after_completion = classify_completion(after, args)
        interval_delta = parse_float(after.get("interval_coverage")) - parse_float(
            before.get("interval_coverage")
        )
        interval_25_before = parse_float(before.get("interval_coverage")) >= 0.25
        interval_25_after = parse_float(after.get("interval_coverage")) >= 0.25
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
        target_partial = is_partial_target(before_completion)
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
                "interval_25_before": "1" if interval_25_before else "0",
                "interval_25_after": "1" if interval_25_after else "0",
                "interval_25_delta": format_int(
                    int(interval_25_after) - int(interval_25_before)
                ),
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
                "completion_bucket_before": before_completion["bucket"],
                "completion_bucket_after": after_completion["bucket"],
                "primary_completion_action_before": before_completion["action"],
                "primary_completion_action_after": after_completion["action"],
                "missing_side_before": before_completion["missing_side"],
                "missing_side_after": after_completion["missing_side"],
                "target_partial": "1" if target_partial else "0",
                "target_resolved": (
                    "1"
                    if target_partial and after_completion["bucket"] == "none"
                    else "0"
                ),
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
    paired_rows = [(baseline[key], replay[key]) for key in shared]
    interval_deltas = [parse_float(row["interval_coverage_delta"]) for row in records]
    kmer_deltas = [parse_float(row["kmer_coverage_delta"]) for row in records]
    terminal_gap_deltas = [parse_float(row["terminal_gap_delta"]) for row in records]
    largest_gap_deltas = [parse_float(row["largest_gap_delta"]) for row in records]
    output = {
        "label": args.label,
        "baseline_per_transcript": str(args.baseline_per_transcript),
        "replay_per_transcript": str(args.replay_per_transcript),
        "selected": str(args.selected or ""),
        "selected_rows": str(len(selected)),
        "selected_added_bases": str(sum(selected_added_bases(row) for row in selected)),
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
        "interval_25_before": str(count_interval_at_least(base_rows, 0.25)),
        "interval_25_after": str(count_interval_at_least(replay_rows, 0.25)),
        "interval_25_delta": str(
            count_interval_at_least(replay_rows, 0.25)
            - count_interval_at_least(base_rows, 0.25)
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
    output.update(target_summary(paired_rows, args))
    output.update(completion_summary(paired_rows, args))
    return output


def selected_added_bases(row: dict[str, str]) -> int:
    if row.get("materialize_reason") == "existing_sequence_source_absorption":
        return 0
    for field in ("added_bases", "extension_bases", "selected_extension_bases"):
        if row.get(field) not in (None, ""):
            return parse_int(row.get(field))
    return 0


def target_summary(
    paired_rows: list[tuple[dict[str, str], dict[str, str]]],
    args: argparse.Namespace,
) -> dict[str, str]:
    target_pairs: list[
        tuple[dict[str, str], dict[str, str], dict[str, str | bool | int], dict[str, str | bool | int]]
    ] = []
    for before, after in paired_rows:
        before_completion = classify_completion(before, args)
        if is_partial_target(before_completion):
            target_pairs.append(
                (before, after, before_completion, classify_completion(after, args))
            )

    interval_deltas = [
        parse_float(after.get("interval_coverage"))
        - parse_float(before.get("interval_coverage"))
        for before, after, _, _ in target_pairs
    ]
    kmer_deltas = [
        parse_float(after.get("kmer_coverage"))
        - parse_float(before.get("kmer_coverage"))
        for before, after, _, _ in target_pairs
    ]
    terminal_gap_deltas = [
        terminal_gap(after) - terminal_gap(before)
        for before, after, _, _ in target_pairs
    ]
    largest_gap_deltas = [
        parse_float(after.get("largest_gap_bases"))
        - parse_float(before.get("largest_gap_bases"))
        for before, after, _, _ in target_pairs
    ]
    uncovered_deltas = [
        parse_float(after_completion["uncovered"])
        - parse_float(before_completion["uncovered"])
        for _, _, before_completion, after_completion in target_pairs
    ]
    changed_targets = sum(
        target_pair_changed(
            interval_delta,
            kmer_delta,
            terminal_delta,
            largest_delta,
            before_completion,
            after_completion,
        )
        for interval_delta, kmer_delta, terminal_delta, largest_delta, (
            _before,
            _after,
            before_completion,
            after_completion,
        ) in zip(
            interval_deltas,
            kmer_deltas,
            terminal_gap_deltas,
            largest_gap_deltas,
            target_pairs,
        )
    )
    return {
        "target_transcripts": str(len(target_pairs)),
        "target_changed_transcripts": str(changed_targets),
        "target_interval_improved_transcripts": count_if(
            interval_deltas, lambda value: value > 0
        ),
        "target_interval_worsened_transcripts": count_if(
            interval_deltas, lambda value: value < 0
        ),
        "target_kmer_improved_transcripts": count_if(kmer_deltas, lambda value: value > 0),
        "target_kmer_worsened_transcripts": count_if(kmer_deltas, lambda value: value < 0),
        "target_terminal_gap_improved_transcripts": count_if(
            terminal_gap_deltas, lambda value: value < 0
        ),
        "target_terminal_gap_worsened_transcripts": count_if(
            terminal_gap_deltas, lambda value: value > 0
        ),
        "target_largest_gap_improved_transcripts": count_if(
            largest_gap_deltas, lambda value: value < 0
        ),
        "target_largest_gap_worsened_transcripts": count_if(
            largest_gap_deltas, lambda value: value > 0
        ),
        "target_recovered_converted_transcripts": str(
            sum(
                not is_recovered(before_completion)
                and is_recovered(after_completion)
                for _, _, before_completion, after_completion in target_pairs
            )
        ),
        "target_full_interval_converted_transcripts": str(
            sum(
                not is_true(before.get("full_interval"))
                and is_true(after.get("full_interval"))
                for before, after, _, _ in target_pairs
            )
        ),
        "target_full_kmer_converted_transcripts": str(
            sum(
                not is_true(before.get("full_kmer"))
                and is_true(after.get("full_kmer"))
                for before, after, _, _ in target_pairs
            )
        ),
        "target_interval_75_converted_transcripts": str(
            sum(
                parse_float(before.get("interval_coverage")) < 0.75
                and parse_float(after.get("interval_coverage")) >= 0.75
                for before, after, _, _ in target_pairs
            )
        ),
        "target_interval_50_converted_transcripts": str(
            sum(
                parse_float(before.get("interval_coverage")) < 0.50
                and parse_float(after.get("interval_coverage")) >= 0.50
                for before, after, _, _ in target_pairs
            )
        ),
        "target_interval_25_converted_transcripts": str(
            sum(
                parse_float(before.get("interval_coverage")) < 0.25
                and parse_float(after.get("interval_coverage")) >= 0.25
                for before, after, _, _ in target_pairs
            )
        ),
        "target_completion_bucket_changed_transcripts": str(
            sum(
                before_completion["bucket"] != after_completion["bucket"]
                for _, _, before_completion, after_completion in target_pairs
            )
        ),
        "target_completion_bucket_resolved_transcripts": str(
            sum(
                before_completion["bucket"] != "none"
                and after_completion["bucket"] == "none"
                for _, _, before_completion, after_completion in target_pairs
            )
        ),
        "target_terminal_gap_delta_sum": format_float(sum(terminal_gap_deltas)),
        "target_largest_gap_delta_sum": format_float(sum(largest_gap_deltas)),
        "target_uncovered_delta_sum": format_float(sum(uncovered_deltas)),
    }


def target_pair_changed(
    interval_delta: float,
    kmer_delta: float,
    terminal_delta: float,
    largest_delta: float,
    before_completion: dict[str, str | bool | int],
    after_completion: dict[str, str | bool | int],
) -> bool:
    return (
        abs(interval_delta) > 1e-12
        or abs(kmer_delta) > 1e-12
        or abs(terminal_delta) > 1e-12
        or abs(largest_delta) > 1e-12
        or before_completion["bucket"] != after_completion["bucket"]
    )


def completion_summary(
    paired_rows: list[tuple[dict[str, str], dict[str, str]]],
    args: argparse.Namespace,
) -> dict[str, str]:
    before_counts = completion_counts([before for before, _ in paired_rows], args)
    after_counts = completion_counts([after for _, after in paired_rows], args)
    output: dict[str, str] = {}
    for metric in COMPLETION_METRICS:
        before_value = before_counts[metric]
        after_value = after_counts[metric]
        output[f"{metric}_before"] = format_float_or_int(before_value)
        output[f"{metric}_after"] = format_float_or_int(after_value)
        output[f"{metric}_delta"] = format_float_or_int(after_value - before_value)
    return output


def completion_counts(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, float]:
    counts = {metric: 0.0 for metric in COMPLETION_METRICS}
    for row in rows:
        completion = classify_completion(row, args)
        counts["completion_hit_partial_transcripts"] += int(completion["hit_partial"])
        counts["completion_high_coverage_partial_transcripts"] += int(
            completion["high_coverage_partial"]
        )
        counts["completion_near_full_partial_transcripts"] += int(
            completion["near_full_partial"]
        )
        counts["completion_missing_sequence_transcripts"] += int(
            completion["hit_partial"] and not completion["full_kmer"]
        )
        counts["completion_low_coverage_expand_transcripts"] += int(
            completion["bucket"] == "low_coverage_expand"
        )
        counts["completion_no_hit_full_kmer_transcripts"] += int(
            completion["bucket"] == "no_hit_kmer_full"
        )
        if completion["bucket"] == "terminal_extend":
            counts["completion_extend_transcripts"] += 1
            terminal_side = str(completion["terminal_side"])
            if terminal_side in {"left", "right", "both"}:
                counts[f"completion_extend_{terminal_side}_transcripts"] += 1
        if completion["bucket"] == "terminal_extend_then_stitch":
            counts["completion_extend_then_stitch_transcripts"] += 1
            counts["completion_stitch_bridge_transcripts"] += 1
        if completion["bucket"] in {"stitch_bridge", "kmer_ordering"}:
            counts["completion_stitch_bridge_transcripts"] += 1
        if completion["bucket"] == "kmer_ordering":
            counts["completion_kmer_ordering_transcripts"] += 1
        if completion["hit_partial"]:
            counts["completion_terminal_gap_bases"] += float(completion["terminal_gap"])
            counts["completion_internal_gap_bases"] += float(completion["internal_gap"])
            counts["completion_uncovered_bases"] += float(completion["uncovered"])
    return counts


def classify_completion(
    row: dict[str, str],
    args: argparse.Namespace,
) -> dict[str, str | bool | int]:
    interval_coverage = parse_float(row.get("interval_coverage"))
    kmer_coverage = parse_float(row.get("kmer_coverage"))
    left_gap = parse_int(row.get("left_gap_bases"))
    right_gap = parse_int(row.get("right_gap_bases"))
    largest_gap = parse_int(row.get("largest_gap_bases"))
    hit_contigs = parse_hit_contigs(row)
    full_interval = is_true(row.get("full_interval")) or interval_coverage >= args.full_threshold
    truth_contained = (
        is_true(row.get("truth_contained_in_assembly"))
        or row.get("status", "") == "truth_contained"
    )
    full_kmer = is_true(row.get("full_kmer")) or kmer_coverage >= args.full_threshold
    recovered = full_interval or truth_contained
    uncovered = parse_uncovered(row, interval_coverage)
    internal_gap = parse_internal_gap(row, uncovered, left_gap, right_gap)
    terminal_gap_value = left_gap + right_gap
    terminal_side = terminal_gap_side(left_gap, right_gap, largest_gap)
    missing_side = missing_side_class(left_gap, right_gap, internal_gap)
    if terminal_side and internal_gap == 0:
        missing_side = terminal_side
    hit_partial = not recovered and hit_contigs > 0
    high_coverage_partial = hit_partial and interval_coverage >= args.min_partial_coverage
    near_full_partial = hit_partial and interval_coverage >= (
        args.full_threshold - args.near_margin
    )
    bucket = "none"
    action = "none"
    if recovered:
        pass
    elif hit_contigs == 0:
        if full_kmer:
            bucket = "no_hit_kmer_full"
            action = "recover_missing_interval_from_kmer"
        else:
            bucket = "no_hit"
            action = "collect_more_sequence_evidence"
    elif interval_coverage < args.min_partial_coverage:
        bucket = "low_coverage_expand"
        action = "expand_low_coverage_partial"
    elif full_kmer:
        bucket = "kmer_ordering"
        action = "stitch_or_bridge_kmer_ordering"
    elif terminal_gap_value > 0 and internal_gap > 0:
        bucket = "terminal_extend_then_stitch"
        action = f"extend_{missing_side}_then_stitch"
    elif terminal_side:
        bucket = "terminal_extend"
        action = f"extend_{terminal_side}"
    else:
        bucket = "stitch_bridge"
        action = "stitch_or_bridge_internal"
    return {
        "bucket": bucket,
        "action": action,
        "missing_side": missing_side,
        "terminal_side": terminal_side,
        "recovered": recovered,
        "full_kmer": full_kmer,
        "hit_partial": hit_partial,
        "high_coverage_partial": high_coverage_partial,
        "near_full_partial": near_full_partial,
        "terminal_gap": terminal_gap_value,
        "internal_gap": internal_gap,
        "uncovered": uncovered,
    }


def is_partial_target(completion: dict[str, str | bool | int]) -> bool:
    return bool(completion["hit_partial"])


def is_recovered(completion: dict[str, str | bool | int]) -> bool:
    return bool(completion["recovered"])


def terminal_gap(row: dict[str, str]) -> float:
    return parse_float(row.get("left_gap_bases")) + parse_float(row.get("right_gap_bases"))


def terminal_gap_side(left_gap: int, right_gap: int, largest_gap: int) -> str:
    if largest_gap <= 0:
        return ""
    left = left_gap > 0 and left_gap == largest_gap
    right = right_gap > 0 and right_gap == largest_gap
    if left and right:
        return "both"
    if left:
        return "left"
    if right:
        return "right"
    return ""


def missing_side_class(left_gap: int, right_gap: int, internal_gap: int) -> str:
    terminal_sides = [
        side for side, gap in (("left", left_gap), ("right", right_gap)) if gap > 0
    ]
    if internal_gap > 0 and terminal_sides:
        return "mixed"
    if internal_gap > 0:
        return "internal"
    if len(terminal_sides) == 2:
        return "both"
    if terminal_sides:
        return terminal_sides[0]
    return "none"


def parse_uncovered(row: dict[str, str], interval_coverage: float) -> int:
    raw = row.get("uncovered_bases", "")
    if raw != "":
        return parse_int(raw)
    length = parse_int(row.get("length"))
    if length > 0:
        return max(0, int(round(length * (1.0 - interval_coverage))))
    return 0


def parse_internal_gap(
    row: dict[str, str], uncovered: int, left_gap: int, right_gap: int
) -> int:
    intervals = parse_intervals(row.get("covered_intervals", ""))
    if len(intervals) >= 2:
        return sum(
            max(0, next_start - previous_end)
            for (_, previous_end), (next_start, _) in zip(intervals, intervals[1:])
        )
    return max(0, uncovered - left_gap - right_gap)


def parse_intervals(raw: str) -> list[tuple[int, int]]:
    intervals = []
    for part in raw.split(";"):
        if not part or "-" not in part:
            continue
        start, end = part.split("-", 1)
        try:
            intervals.append((int(start), int(end)))
        except ValueError:
            continue
    return sorted(intervals)


def parse_hit_contigs(row: dict[str, str]) -> int:
    raw = row.get("hit_contigs", "")
    if raw != "":
        return parse_int(raw)
    hits = [part for part in row.get("hits", "").split(";") if part]
    return len(hits)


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


def format_float_or_int(value: float) -> str:
    if float(value).is_integer():
        return str(int(value))
    return format_float(value)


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
