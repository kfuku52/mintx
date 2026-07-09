#!/usr/bin/env python3
"""Guard per-transcript deltas after materialized partial-internal bridges."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


DELTA_FIELDS = [
    "transcript",
    "gene_id",
    "guard_roles",
    "before_status",
    "after_status",
    "interval_coverage_before",
    "interval_coverage_after",
    "interval_coverage_delta",
    "kmer_coverage_before",
    "kmer_coverage_after",
    "kmer_coverage_delta",
    "covered_bases_before",
    "covered_bases_after",
    "covered_bases_delta",
    "uncovered_bases_before",
    "uncovered_bases_after",
    "uncovered_bases_delta",
    "largest_gap_bases_before",
    "largest_gap_bases_after",
    "largest_gap_bases_delta",
    "covered_intervals_before",
    "covered_intervals_after",
]

SUMMARY_FIELDS = [
    "guard_status",
    "scoped_transcripts",
    "delta_rows",
    "safe_rows",
    "regression_review_rows",
    "calibration_rows",
    "interval_improved_rows",
    "interval_worsened_rows",
    "kmer_improved_rows",
    "kmer_worsened_rows",
    "largest_gap_improved_rows",
    "largest_gap_worsened_rows",
    "status_improved_rows",
    "status_worsened_rows",
    "full_gain_rows",
    "full_loss_rows",
    "max_interval_coverage_delta",
    "min_interval_coverage_delta",
    "max_kmer_coverage_delta",
    "min_kmer_coverage_delta",
    "max_largest_gap_bases_delta",
    "min_largest_gap_bases_delta",
    "required_max_interval_worsened_rows",
    "required_max_kmer_worsened_rows",
    "required_max_status_worsened_rows",
    "required_max_full_loss_rows",
    "required_min_interval_improved_rows",
    "required_min_kmer_improved_rows",
    "required_min_full_gain_rows",
    "applied_rows",
    "applied_bridge_rows",
    "applied_genes",
    "applied_transcripts",
    "delta_out",
]


STATUS_RANK = {
    "missing": 0,
    "partial": 1,
    "full_kmer": 2,
    "full_interval": 3,
    "full": 4,
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-per-transcript", required=True, type=Path)
    parser.add_argument("--current-per-transcript", required=True, type=Path)
    parser.add_argument("--applied", required=True, type=Path)
    parser.add_argument("--bridge-targets", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--gene-id", action="append", default=[])
    parser.add_argument("--transcript", action="append", default=[])
    parser.add_argument(
        "--all-transcripts",
        action="store_true",
        help="guard every transcript present in either per-transcript table",
    )
    parser.add_argument("--max-interval-worsened-rows", type=int, default=0)
    parser.add_argument("--max-kmer-worsened-rows", type=int, default=0)
    parser.add_argument("--max-status-worsened-rows", type=int, default=0)
    parser.add_argument("--max-full-loss-rows", type=int, default=0)
    parser.add_argument("--min-interval-improved-rows", type=int, default=1)
    parser.add_argument("--min-kmer-improved-rows", type=int, default=1)
    parser.add_argument("--min-full-gain-rows", type=int, default=0)
    parser.add_argument(
        "--fail-on-guard-fail",
        action="store_true",
        help="exit non-zero when the computed guard_status is fail",
    )
    args = parser.parse_args()

    baseline = keyed_rows(read_tsv(args.baseline_per_transcript), "transcript")
    current = keyed_rows(read_tsv(args.current_per_transcript), "transcript")
    applied = [row for row in read_tsv(args.applied) if row.get("status") == "applied"]
    roles = role_map(read_tsv(args.bridge_targets)) if args.bridge_targets else {}
    scoped = (
        all_transcripts(baseline, current)
        if args.all_transcripts
        else scoped_transcripts(applied, args)
    )
    deltas = [
        delta_row(transcript, baseline.get(transcript, {}), current.get(transcript, {}), roles)
        for transcript in sorted(scoped)
    ]
    summary = summary_row(deltas, applied, args, args.out)
    write_tsv(args.out, deltas, DELTA_FIELDS)
    write_tsv(args.summary_out, [summary], SUMMARY_FIELDS)
    if args.fail_on_guard_fail and summary.get("guard_status") != "pass":
        return 1
    return 0


def all_transcripts(
    baseline: dict[str, dict[str, str]],
    current: dict[str, dict[str, str]],
) -> set[str]:
    return set(baseline) | set(current)


def scoped_transcripts(applied: list[dict[str, str]], args: argparse.Namespace) -> set[str]:
    explicit = set(args.transcript)
    genes = set(args.gene_id)
    scoped: set[str] = set()
    for row in applied:
        row_gene = row.get("gene_id", "")
        if genes and row_gene not in genes:
            continue
        for transcript in split_values(row.get("transcripts", "")):
            scoped.add(transcript)
    if explicit:
        scoped = scoped & explicit if scoped else set(explicit)
    return scoped


def delta_row(
    transcript: str,
    before: dict[str, str],
    after: dict[str, str],
    roles: dict[str, str],
) -> dict[str, str]:
    before_status = before.get("status", "missing")
    after_status = after.get("status", "missing")
    return {
        "transcript": transcript,
        "gene_id": after.get("gene_id", before.get("gene_id", "")),
        "guard_roles": roles.get(transcript, ""),
        "before_status": before_status,
        "after_status": after_status,
        "interval_coverage_before": before.get("interval_coverage", "0"),
        "interval_coverage_after": after.get("interval_coverage", "0"),
        "interval_coverage_delta": format_float(
            parse_float(after.get("interval_coverage", "0"))
            - parse_float(before.get("interval_coverage", "0"))
        ),
        "kmer_coverage_before": before.get("kmer_coverage", "0"),
        "kmer_coverage_after": after.get("kmer_coverage", "0"),
        "kmer_coverage_delta": format_float(
            parse_float(after.get("kmer_coverage", "0"))
            - parse_float(before.get("kmer_coverage", "0"))
        ),
        "covered_bases_before": before.get("covered_bases", "0"),
        "covered_bases_after": after.get("covered_bases", "0"),
        "covered_bases_delta": str(
            parse_int(after.get("covered_bases", "0"))
            - parse_int(before.get("covered_bases", "0"))
        ),
        "uncovered_bases_before": before.get("uncovered_bases", "0"),
        "uncovered_bases_after": after.get("uncovered_bases", "0"),
        "uncovered_bases_delta": str(
            parse_int(after.get("uncovered_bases", "0"))
            - parse_int(before.get("uncovered_bases", "0"))
        ),
        "largest_gap_bases_before": before.get("largest_gap_bases", "0"),
        "largest_gap_bases_after": after.get("largest_gap_bases", "0"),
        "largest_gap_bases_delta": str(
            parse_int(after.get("largest_gap_bases", "0"))
            - parse_int(before.get("largest_gap_bases", "0"))
        ),
        "covered_intervals_before": before.get("covered_intervals", ""),
        "covered_intervals_after": after.get("covered_intervals", ""),
    }


def summary_row(
    deltas: list[dict[str, str]],
    applied: list[dict[str, str]],
    args: argparse.Namespace,
    delta_out: Path,
) -> dict[str, str]:
    interval_worsened = count_negative(deltas, "interval_coverage_delta")
    kmer_worsened = count_negative(deltas, "kmer_coverage_delta")
    status_worsened = sum(
        status_rank(row.get("after_status", "")) < status_rank(row.get("before_status", ""))
        for row in deltas
    )
    full_loss = sum(
        is_full(row.get("before_status", "")) and not is_full(row.get("after_status", ""))
        for row in deltas
    )
    full_gain = sum(
        not is_full(row.get("before_status", "")) and is_full(row.get("after_status", ""))
        for row in deltas
    )
    interval_improved = count_positive(deltas, "interval_coverage_delta")
    kmer_improved = count_positive(deltas, "kmer_coverage_delta")
    guard_ok = (
        interval_worsened <= args.max_interval_worsened_rows
        and kmer_worsened <= args.max_kmer_worsened_rows
        and status_worsened <= args.max_status_worsened_rows
        and full_loss <= args.max_full_loss_rows
        and interval_improved >= args.min_interval_improved_rows
        and kmer_improved >= args.min_kmer_improved_rows
        and full_gain >= args.min_full_gain_rows
    )
    return {
        "guard_status": "pass" if guard_ok else "fail",
        "scoped_transcripts": str(len({row.get("transcript", "") for row in deltas})),
        "delta_rows": str(len(deltas)),
        "safe_rows": str(count_role(deltas, "safe")),
        "regression_review_rows": str(count_role(deltas, "regression_review")),
        "calibration_rows": str(count_role(deltas, "calibration")),
        "interval_improved_rows": str(interval_improved),
        "interval_worsened_rows": str(interval_worsened),
        "kmer_improved_rows": str(kmer_improved),
        "kmer_worsened_rows": str(kmer_worsened),
        "largest_gap_improved_rows": str(count_negative(deltas, "largest_gap_bases_delta")),
        "largest_gap_worsened_rows": str(count_positive(deltas, "largest_gap_bases_delta")),
        "status_improved_rows": str(
            sum(
                status_rank(row.get("after_status", "")) > status_rank(row.get("before_status", ""))
                for row in deltas
            )
        ),
        "status_worsened_rows": str(status_worsened),
        "full_gain_rows": str(full_gain),
        "full_loss_rows": str(full_loss),
        "max_interval_coverage_delta": max_value(deltas, "interval_coverage_delta"),
        "min_interval_coverage_delta": min_value(deltas, "interval_coverage_delta"),
        "max_kmer_coverage_delta": max_value(deltas, "kmer_coverage_delta"),
        "min_kmer_coverage_delta": min_value(deltas, "kmer_coverage_delta"),
        "max_largest_gap_bases_delta": max_value(deltas, "largest_gap_bases_delta"),
        "min_largest_gap_bases_delta": min_value(deltas, "largest_gap_bases_delta"),
        "required_max_interval_worsened_rows": str(args.max_interval_worsened_rows),
        "required_max_kmer_worsened_rows": str(args.max_kmer_worsened_rows),
        "required_max_status_worsened_rows": str(args.max_status_worsened_rows),
        "required_max_full_loss_rows": str(args.max_full_loss_rows),
        "required_min_interval_improved_rows": str(args.min_interval_improved_rows),
        "required_min_kmer_improved_rows": str(args.min_kmer_improved_rows),
        "required_min_full_gain_rows": str(args.min_full_gain_rows),
        "applied_rows": str(len(applied)),
        "applied_bridge_rows": str(len(applied)),
        "applied_genes": unique_join(row.get("gene_id", "") for row in applied),
        "applied_transcripts": unique_join(
            transcript
            for row in applied
            for transcript in split_values(row.get("transcripts", ""))
        ),
        "delta_out": str(delta_out),
    }


def role_map(rows: list[dict[str, str]]) -> dict[str, str]:
    roles: dict[str, set[str]] = {}
    for row in rows:
        transcript = row.get("transcript", "")
        if not transcript:
            continue
        roles.setdefault(transcript, set()).update(split_values(row.get("guard_roles", "")))
    return {transcript: ";".join(sorted(values)) for transcript, values in roles.items()}


def keyed_rows(rows: list[dict[str, str]], key: str) -> dict[str, dict[str, str]]:
    return {row.get(key, ""): row for row in rows if row.get(key, "")}


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def count_positive(rows: list[dict[str, str]], key: str) -> int:
    return sum(parse_float(row.get(key, "0")) > 0 for row in rows)


def count_negative(rows: list[dict[str, str]], key: str) -> int:
    return sum(parse_float(row.get(key, "0")) < 0 for row in rows)


def max_value(rows: list[dict[str, str]], key: str) -> str:
    return format_float(max((parse_float(row.get(key, "0")) for row in rows), default=0.0))


def min_value(rows: list[dict[str, str]], key: str) -> str:
    return format_float(min((parse_float(row.get(key, "0")) for row in rows), default=0.0))


def status_rank(status: str) -> int:
    return STATUS_RANK.get(status, STATUS_RANK.get(status.split("_", 1)[0], 0))


def is_full(status: str) -> bool:
    return status in {"full", "full_interval", "full_kmer"}


def split_values(raw: str) -> set[str]:
    return {part for part in raw.split(";") if part}


def unique_join(values) -> str:
    return ";".join(sorted({value for value in values if value}))


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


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


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except ValueError:
        return 0.0


def format_float(value: float) -> str:
    return f"{value:.15g}"


if __name__ == "__main__":
    raise SystemExit(main())
