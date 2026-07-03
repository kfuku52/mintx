#!/usr/bin/env python3
"""Summarize read-terminal mate-union candidates against source labels."""

from __future__ import annotations

import argparse
import csv
import hashlib
import shlex
import statistics
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}

RECORD_FIELDS = [
    "candidate_id",
    "label",
    "source",
    "mate_kind",
    "alignment_mode",
    "candidate_status",
    "union_mode",
    "applied_id",
    "record_idx",
    "component_id",
    "side",
    "mate_record_id",
    "path_relation",
    "path_shared_units",
    "path_source_unique_units",
    "path_mate_unique_units",
    "path_one_ended_branch_risk",
    "path_one_ended_divergence_units",
    "source_bases",
    "mate_bases",
    "anchor_bases",
    "overlap_bases",
    "added_bases",
    "candidate_bases",
    "candidate_contains_component_records",
    "candidate_contains_extra_component_records",
    "candidate_bridge_evidence_bases",
    "candidate_contains_component_anchor_score",
    "candidate_contains_extra_anchor_score",
    "source_truth_status",
    "source_truth_class",
    "source_contains_truth",
    "source_truth_kmer_precision",
    "source_best_truth_kmer_coverage",
    "source_best_truth_record_kmer_fraction",
    "source_novel_kmers",
    "source_truth_hit_transcript",
    "source_left_truth_gap",
    "source_right_truth_gap",
    "source_terminal_truth_gap",
    "source_missing_truth_side",
    "candidate_truth_status",
    "candidate_truth_class",
    "candidate_contains_truth",
    "candidate_truth_kmer_precision",
    "candidate_best_truth_kmer_coverage",
    "candidate_best_truth_record_kmer_fraction",
    "candidate_novel_kmers",
    "candidate_uncontained_truth_kmer_supported",
    "candidate_truth_hit_transcript",
    "candidate_left_truth_gap",
    "candidate_right_truth_gap",
    "candidate_terminal_truth_gap",
    "candidate_missing_truth_side",
    "coverage_delta",
    "record_fraction_delta",
    "left_gap_delta",
    "right_gap_delta",
    "terminal_gap_delta",
    "terminal_gap_delta_class",
    "truth_class_delta",
    "candidate_sequence_key",
]

SUMMARY_FIELDS = [
    "label",
    "source",
    "mate_kind",
    "alignment_mode",
    "candidate_status",
    "rows",
    "unique_candidate_sequences",
    "source_truth_evaluated",
    "candidate_truth_evaluated",
    "source_truth_supported",
    "candidate_truth_supported",
    "source_truth_contained",
    "candidate_truth_contained",
    "source_contains_truth",
    "candidate_contains_truth",
    "source_truth_uncontained",
    "candidate_truth_uncontained",
    "candidate_uncontained_truth_kmer_supported",
    "candidate_uncontained_novel",
    "extra_candidate_rows",
    "extra_candidate_truth_evaluated",
    "extra_candidate_truth_supported",
    "extra_candidate_contains_truth",
    "extra_candidate_truth_uncontained",
    "extra_candidate_uncontained_novel",
    "extra_truth_class_improved",
    "extra_truth_class_worsened",
    "extra_truth_class_unchanged",
    "extra_terminal_gap_improved",
    "extra_terminal_gap_worsened",
    "extra_terminal_gap_unchanged",
    "extra_terminal_gap_delta_evaluated",
    "extra_terminal_path_candidate_rows",
    "extra_terminal_path_candidate_truth_evaluated",
    "extra_terminal_path_candidate_truth_supported",
    "extra_terminal_path_candidate_contains_truth",
    "extra_terminal_path_candidate_truth_uncontained",
    "extra_terminal_path_candidate_uncontained_novel",
    "extra_terminal_path_truth_class_improved",
    "extra_terminal_path_truth_class_worsened",
    "extra_terminal_path_truth_class_unchanged",
    "extra_terminal_path_terminal_gap_improved",
    "extra_terminal_path_terminal_gap_worsened",
    "extra_terminal_path_terminal_gap_unchanged",
    "extra_terminal_path_terminal_gap_delta_evaluated",
    "extra_one_ended_path_candidate_rows",
    "extra_one_ended_path_candidate_truth_evaluated",
    "extra_one_ended_path_candidate_truth_supported",
    "extra_one_ended_path_candidate_contains_truth",
    "extra_one_ended_path_candidate_truth_uncontained",
    "extra_one_ended_path_candidate_uncontained_novel",
    "extra_one_ended_path_truth_class_improved",
    "extra_one_ended_path_truth_class_worsened",
    "extra_one_ended_path_truth_class_unchanged",
    "extra_one_ended_path_terminal_gap_improved",
    "extra_one_ended_path_terminal_gap_worsened",
    "extra_one_ended_path_terminal_gap_unchanged",
    "extra_one_ended_path_terminal_gap_delta_evaluated",
    "extra_one_ended_path_coverage_improved",
    "extra_one_ended_path_coverage_worsened",
    "extra_one_ended_path_coverage_unchanged",
    "extra_one_ended_path_coverage_delta_evaluated",
    "extra_one_ended_path_same_truth_hit",
    "extra_one_ended_path_changed_truth_hit",
    "extra_one_ended_path_truth_hit_evaluated",
    "extra_one_ended_path_branch_risk_rows",
    "extra_one_ended_path_branch_risk_candidate_truth_uncontained",
    "extra_one_ended_path_branch_risk_truth_class_worsened",
    "extra_one_ended_path_branch_risk_coverage_worsened",
    "extra_one_ended_path_branch_risk_divergence_units_median",
    "extra_one_ended_path_branch_risk_divergence_units_max",
    "extra_one_ended_path_branch_risk_source_unique_units_max",
    "extra_one_ended_path_branch_risk_mate_unique_units_max",
    "extra_one_ended_path_branch_risk_extra_anchor_score_max",
    "one_ended_branch_risk_rescue_rows",
    "one_ended_branch_risk_rescue_candidate_truth_supported",
    "one_ended_branch_risk_rescue_truth_class_improved",
    "one_ended_branch_risk_rescue_truth_class_worsened",
    "one_ended_branch_risk_rescue_coverage_improved",
    "one_ended_branch_risk_rescue_coverage_worsened",
    "one_ended_branch_risk_rescue_divergence_units_median",
    "one_ended_branch_risk_rescue_divergence_units_max",
    "truth_class_improved",
    "truth_class_worsened",
    "truth_class_unchanged",
    "terminal_gap_improved",
    "terminal_gap_worsened",
    "terminal_gap_unchanged",
    "source_terminal_gap_evaluated",
    "candidate_terminal_gap_evaluated",
    "terminal_gap_delta_evaluated",
    "coverage_delta_min",
    "coverage_delta_median",
    "coverage_delta_max",
    "record_fraction_delta_median",
    "left_gap_delta_median",
    "right_gap_delta_median",
    "terminal_gap_delta_min",
    "terminal_gap_delta_median",
    "terminal_gap_delta_max",
    "source_terminal_gap_median",
    "candidate_terminal_gap_median",
    "candidate_precision_median",
    "candidate_coverage_median",
    "source_coverage_median",
    "added_bases_median",
    "anchor_bases_median",
    "candidate_bridge_evidence_bases_median",
    "candidate_bridge_evidence_bases_max",
    "candidate_contains_component_records_median",
    "candidate_contains_component_records_max",
    "candidate_contains_extra_component_records_median",
    "candidate_contains_extra_component_records_max",
    "candidate_contains_component_anchor_score_median",
    "candidate_contains_component_anchor_score_max",
    "candidate_contains_extra_anchor_score_median",
    "candidate_contains_extra_anchor_score_max",
]

PLAN_GATE_FIELDS = [
    "required_eval_sum_delta",
    "candidate_delta_gate",
    "required_summary_sum_delta",
]

DEFAULT_MATE_UNION_EVAL_SUM_DELTA = "interval_covered_75_recall>=0"

RECOMMENDATION_FIELDS = [
    "label",
    "group",
    "recommended",
    "recommendation_status",
    "recommendation_reason",
    "recommendation_rank",
    "summary_filter_args",
    "required_report_sum",
    *PLAN_GATE_FIELDS,
] + [field for field in SUMMARY_FIELDS if field != "label"]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Join read-terminal mate-union candidate TSVs with candidate and "
            "source applied per-record truth labels, then report candidate-vs-source "
            "coverage/status deltas."
        )
    )
    parser.add_argument(
        "candidate_tsvs",
        nargs="+",
        help="candidate TSV path, or LABEL=PATH to control output labels",
    )
    parser.add_argument(
        "--candidate-per-record",
        action="append",
        required=True,
        help=(
            "evaluate_sim.py --per-record-out TSV for candidate FASTA records; "
            "may be repeated and may use LABEL=PATH"
        ),
    )
    parser.add_argument(
        "--source-per-record",
        action="append",
        required=True,
        help=(
            "evaluate_sim.py --per-record-out TSV for the applied source rows; "
            "may be repeated and may use LABEL=PATH"
        ),
    )
    parser.add_argument("--out", required=True, help="summary TSV output")
    parser.add_argument("--records-out", help="optional annotated candidate TSV")
    parser.add_argument(
        "--recommendation-out",
        help="optional one-row-per-label top passing mate-union recommendation TSV",
    )
    parser.add_argument(
        "--require-recommendation",
        action="store_true",
        help="return non-zero when any label lacks a passing mate-union recommendation",
    )
    parser.add_argument("--min-rows", type=float, default=0.0)
    parser.add_argument("--min-candidate-truth-evaluated", type=float, default=0.0)
    parser.add_argument("--min-candidate-truth-supported", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-truth", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-component-records", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-extra-component-records", type=float, default=0.0)
    parser.add_argument("--min-candidate-contains-extra-anchor-score", type=float, default=0.0)
    parser.add_argument("--min-extra-terminal-path-candidate-truth-supported", type=float, default=0.0)
    parser.add_argument("--min-extra-terminal-path-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-terminal-path-terminal-gap-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-candidate-truth-supported", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-terminal-gap-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-coverage-improved", type=float, default=0.0)
    parser.add_argument("--min-extra-one-ended-path-same-truth-hit", type=float, default=0.0)
    parser.add_argument("--min-one-ended-branch-risk-rescue-rows", type=float, default=0.0)
    parser.add_argument("--min-one-ended-branch-risk-rescue-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-truth-class-improved", type=float, default=0.0)
    parser.add_argument("--min-terminal-gap-improved", type=float, default=0.0)
    parser.add_argument("--min-coverage-delta-median", type=float)
    parser.add_argument("--max-extra-terminal-path-candidate-truth-uncontained", type=float)
    parser.add_argument("--max-extra-terminal-path-truth-class-worsened", type=float)
    parser.add_argument("--max-extra-terminal-path-terminal-gap-worsened", type=float)
    parser.add_argument("--max-extra-one-ended-path-candidate-truth-uncontained", type=float)
    parser.add_argument("--max-extra-one-ended-path-truth-class-worsened", type=float)
    parser.add_argument("--max-extra-one-ended-path-terminal-gap-worsened", type=float)
    parser.add_argument("--max-extra-one-ended-path-coverage-worsened", type=float)
    parser.add_argument("--max-extra-one-ended-path-changed-truth-hit", type=float)
    parser.add_argument("--max-extra-one-ended-path-branch-risk-rows", type=float)
    parser.add_argument("--max-extra-one-ended-path-branch-risk-divergence-units", type=float)
    parser.add_argument("--max-one-ended-branch-risk-rescue-truth-class-worsened", type=float)
    parser.add_argument("--max-one-ended-branch-risk-rescue-coverage-worsened", type=float)
    parser.add_argument("--max-one-ended-branch-risk-rescue-divergence-units", type=float)
    parser.add_argument("--max-truth-class-worsened", type=float)
    parser.add_argument("--max-terminal-gap-worsened", type=float)
    parser.add_argument("--max-candidate-truth-uncontained", type=float)
    parser.add_argument("--max-candidate-uncontained-novel", type=float)
    parser.add_argument(
        "--summary-filter",
        action="append",
        default=[],
        metavar="LABEL=KEY=VALUE",
        help=(
            "summary filter attached to recommendation rows for downstream "
            "--summary-filter-groups use; may be repeated per label"
        ),
    )
    parser.add_argument(
        "--truth",
        action="append",
        default=[],
        help=(
            "optional truth FASTA for terminal gap annotation; may be repeated and "
            "may use LABEL=PATH"
        ),
    )
    args = parser.parse_args()
    summary_filters = parse_summary_filter_specs(args.summary_filter)

    candidate_truth = read_per_record_truth_specs(args.candidate_per_record)
    source_truth = read_per_record_truth_specs(args.source_per_record)
    truth_specs = read_truth_specs(args.truth) if args.truth else None

    grouped = []
    all_rows = []
    for spec in args.candidate_tsvs:
        label, path = parse_input_spec(spec)
        rows = read_candidate_tsv(path, label)
        annotate_rows(rows, candidate_truth, source_truth, truth_specs)
        grouped.append((label, path, rows))
        all_rows.extend(rows)

    summary = summary_rows(grouped)
    write_tsv(Path(args.out), summary, SUMMARY_FIELDS)
    if args.records_out:
        write_records(Path(args.records_out), all_rows)
    recommendations: list[dict[str, str]] = []
    if args.recommendation_out or args.require_recommendation:
        recommendations = recommendation_rows(summary, args, summary_filters)
    if args.recommendation_out:
        write_tsv(Path(args.recommendation_out), recommendations, RECOMMENDATION_FIELDS)
    missing_recommendations = [
        row for row in recommendations if row.get("recommended", "").lower() != "true"
    ]
    if args.require_recommendation and (not recommendations or missing_recommendations):
        if not recommendations:
            print("no mate-union recommendation available", file=sys.stderr)
        for row in missing_recommendations:
            label = row.get("label", "") or "<empty>"
            reason = row.get("recommendation_reason", "") or "no_recommendation"
            print(f"{label}: no mate-union recommendation ({reason})", file=sys.stderr)
        return 1
    return 0


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_candidate_tsv(path: Path, label: str) -> list[dict[str, str]]:
    rows = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            row = dict(row)
            row["label"] = label
            row["source"] = str(path)
            rows.append(row)
    return rows


def parse_summary_filter_specs(specs: list[str]) -> dict[str, list[str]]:
    filters: dict[str, list[str]] = defaultdict(list)
    for spec in specs:
        label, filter_text = split_labeled_filter(spec)
        filters[label].append(filter_text)
    return filters


def split_labeled_filter(spec: str) -> tuple[str, str]:
    label, sep, filter_text = spec.partition("=")
    if not sep or not label or "=" not in filter_text:
        raise SystemExit(
            f"--summary-filter must be LABEL=KEY=VALUE, got: {spec!r}"
        )
    key, value = filter_text.split("=", 1)
    if not key:
        raise SystemExit(
            f"--summary-filter has an empty key in: {spec!r}"
        )
    return label, f"{key}={value}"


def read_per_record_truth_specs(
    specs: list[str],
) -> tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]]:
    label_index: dict[tuple[str, str], dict[str, str]] = {}
    record_index: dict[str, dict[str, str] | None] = {}
    for spec in specs:
        label, path = parse_input_spec(spec)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                record_id = row.get("record", "")
                if not record_id:
                    continue
                label_index[(label, record_id)] = row
                if record_id in record_index:
                    record_index[record_id] = None
                else:
                    record_index[record_id] = row
    return label_index, record_index


def read_truth_specs(
    specs: list[str],
) -> tuple[dict[str, dict[str, str]], dict[str, str] | None]:
    label_truth: dict[str, dict[str, str]] = {}
    fallback_truth: dict[str, str] | None = None
    for spec in specs:
        label, path = parse_input_spec(spec)
        truth = read_fasta(path)
        if "=" in spec:
            label_truth[label] = truth
        else:
            fallback_truth = truth
    return label_truth, fallback_truth


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current: str | None = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0]
                records[current] = []
            elif current is not None:
                records[current].append(line.upper())
    return {name: "".join(parts) for name, parts in records.items()}


def truth_for_label(
    label: str,
    truth_specs: tuple[dict[str, dict[str, str]], dict[str, str] | None],
) -> dict[str, str] | None:
    label_truth, fallback_truth = truth_specs
    return label_truth.get(label, fallback_truth)


@dataclass
class TruthHit:
    transcript: str
    start: int
    end: int
    orientation: str


def annotate_truth_gap(
    row: dict[str, str],
    prefix: str,
    truth_row: dict[str, str] | None,
    truth: dict[str, str] | None,
) -> None:
    if truth_row is None or not truth:
        return
    hit = pick_truth_hit(truth_row, truth)
    if hit is None:
        return
    truth_len = len(truth[hit.transcript])
    left_gap = hit.start
    right_gap = max(0, truth_len - hit.end)
    row[f"{prefix}_truth_hit_transcript"] = hit.transcript
    row[f"{prefix}_left_truth_gap"] = str(left_gap)
    row[f"{prefix}_right_truth_gap"] = str(right_gap)
    row[f"{prefix}_terminal_truth_gap"] = str(left_gap + right_gap)
    row[f"{prefix}_missing_truth_side"] = missing_truth_side(left_gap, right_gap)


def pick_truth_hit(
    truth_row: dict[str, str], truth: dict[str, str]
) -> TruthHit | None:
    hits = parse_truth_hits(truth_row.get("hits", ""))
    preferred = truth_row.get("best_truth_kmer_transcript", "")
    for hit in hits:
        if hit.transcript == preferred and hit.transcript in truth:
            return hit
    for hit in hits:
        if hit.transcript in truth:
            return hit
    return None


def parse_truth_hits(raw: str) -> list[TruthHit]:
    hits = []
    for item in raw.split(";"):
        if not item:
            continue
        try:
            transcript, interval, orientation = item.rsplit(":", 2)
            start_raw, end_raw = interval.split("-", 1)
            start = int(start_raw)
            end = int(end_raw)
        except ValueError:
            continue
        hits.append(TruthHit(transcript, start, end, orientation))
    return hits


def missing_truth_side(left_gap: int, right_gap: int) -> str:
    if left_gap > 0 and right_gap > 0:
        return "both"
    if left_gap > 0:
        return "left"
    if right_gap > 0:
        return "right"
    return "none"


def lookup_truth(
    truth_rows: tuple[
        dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]
    ],
    label: str,
    record_id: str,
) -> dict[str, str] | None:
    label_index, record_index = truth_rows
    truth = label_index.get((label, record_id))
    if truth is not None:
        return truth
    return record_index.get(record_id)


def annotate_rows(
    rows: list[dict[str, str]],
    candidate_truth: tuple[
        dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]
    ],
    source_truth: tuple[
        dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]
    ],
    truth_specs: tuple[dict[str, dict[str, str]], dict[str, str] | None] | None,
) -> None:
    for row in rows:
        label = row.get("label", "")
        candidate = lookup_truth(candidate_truth, label, row.get("candidate_id", ""))
        source = lookup_truth(source_truth, label, row.get("applied_id", ""))
        apply_truth(row, "candidate", candidate)
        apply_truth(row, "source", source)
        if truth_specs is not None:
            truth = truth_for_label(label, truth_specs)
            annotate_truth_gap(row, "candidate", candidate, truth)
            annotate_truth_gap(row, "source", source, truth)
        row["coverage_delta"] = format_optional_float(
            optional_delta(
                row.get("candidate_best_truth_kmer_coverage", ""),
                row.get("source_best_truth_kmer_coverage", ""),
            )
        )
        row["record_fraction_delta"] = format_optional_float(
            optional_delta(
                row.get("candidate_best_truth_record_kmer_fraction", ""),
                row.get("source_best_truth_record_kmer_fraction", ""),
            )
        )
        row["left_gap_delta"] = format_optional_float(
            optional_delta(
                row.get("candidate_left_truth_gap", ""),
                row.get("source_left_truth_gap", ""),
            )
        )
        row["right_gap_delta"] = format_optional_float(
            optional_delta(
                row.get("candidate_right_truth_gap", ""),
                row.get("source_right_truth_gap", ""),
            )
        )
        row["terminal_gap_delta"] = format_optional_float(
            optional_delta(
                row.get("candidate_terminal_truth_gap", ""),
                row.get("source_terminal_truth_gap", ""),
            )
        )
        row["terminal_gap_delta_class"] = gap_delta_class(
            row.get("terminal_gap_delta", "")
        )
        row["truth_class_delta"] = truth_class_delta(
            row.get("source_truth_class", ""),
            row.get("candidate_truth_class", ""),
        )
        row["candidate_sequence_key"] = sequence_key(row.get("candidate_sequence", ""))


def apply_truth(row: dict[str, str], prefix: str, truth: dict[str, str] | None) -> None:
    status = truth.get("status", "") if truth else ""
    row[f"{prefix}_truth_status"] = status
    row[f"{prefix}_truth_class"] = truth_class(status) if status else ""
    row[f"{prefix}_contains_truth"] = truth.get("contains_truth", "") if truth else ""
    row[f"{prefix}_truth_kmer_precision"] = (
        truth.get("truth_kmer_precision", "") if truth else ""
    )
    row[f"{prefix}_best_truth_kmer_coverage"] = (
        truth.get("best_truth_kmer_coverage", "") if truth else ""
    )
    row[f"{prefix}_best_truth_record_kmer_fraction"] = (
        truth.get("best_truth_record_kmer_fraction", "") if truth else ""
    )
    row[f"{prefix}_novel_kmers"] = truth.get("novel_kmers", "") if truth else ""
    row[f"{prefix}_uncontained_truth_kmer_supported"] = (
        truth.get("uncontained_truth_kmer_supported", "") if truth else ""
    )


def truth_class(status: str) -> str:
    if status in TRUTH_SUPPORTED_STATUSES:
        return "truth_supported"
    if status in TRUTH_UNCONTAINED_STATUSES:
        return "truth_uncontained"
    return "unknown"


def truth_rank(value: str) -> int | None:
    if value == "truth_uncontained":
        return 1
    if value == "truth_supported":
        return 2
    if value == "unknown":
        return 0
    return None


def truth_class_delta(source_class: str, candidate_class: str) -> str:
    source_rank = truth_rank(source_class)
    candidate_rank = truth_rank(candidate_class)
    if source_rank is None or candidate_rank is None:
        return ""
    if candidate_rank > source_rank:
        return "improved"
    if candidate_rank < source_rank:
        return "worsened"
    return "unchanged"


def gap_delta_class(raw: str) -> str:
    if raw == "":
        return ""
    value = float(raw)
    if value < 0:
        return "improved"
    if value > 0:
        return "worsened"
    return "unchanged"


def optional_delta(candidate_raw: str, source_raw: str) -> float | None:
    if candidate_raw == "" or source_raw == "":
        return None
    return float(candidate_raw) - float(source_raw)


def sequence_key(sequence: str) -> str:
    if not sequence:
        return ""
    digest = hashlib.sha1(sequence.encode("ascii")).hexdigest()[:16]
    return f"{len(sequence)}:{digest}"


def summary_rows(
    grouped: list[tuple[str, Path, list[dict[str, str]]]]
) -> list[dict[str, str]]:
    rows = []
    for label, source, candidate_rows in grouped:
        for key, key_rows in summary_groups(candidate_rows):
            rows.append(summarize_group(label, source, key, key_rows))
    return rows


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows({field: row.get(field, "") for field in fieldnames} for row in rows)


def summary_groups(
    rows: list[dict[str, str]]
) -> list[tuple[tuple[str, str, str], list[dict[str, str]]]]:
    groups: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        groups[
            (
                row.get("mate_kind", ""),
                row.get("alignment_mode", ""),
                row.get("candidate_status", ""),
            )
        ].append(row)
    return sorted(groups.items())


def summarize_group(
    label: str,
    source: Path,
    key: tuple[str, str, str],
    rows: list[dict[str, str]],
) -> dict[str, str]:
    mate_kind, alignment_mode, candidate_status = key
    source_counts = Counter(row.get("source_truth_class", "") for row in rows)
    candidate_counts = Counter(row.get("candidate_truth_class", "") for row in rows)
    candidate_status_counts = Counter(
        row.get("candidate_truth_status", "") for row in rows
    )
    delta_counts = Counter(row.get("truth_class_delta", "") for row in rows)
    gap_delta_counts = Counter(
        row.get("terminal_gap_delta_class", "") for row in rows
    )
    extra_rows = extra_contained_rows(rows)
    extra_candidate_counts = Counter(
        row.get("candidate_truth_class", "") for row in extra_rows
    )
    extra_delta_counts = Counter(
        row.get("truth_class_delta", "") for row in extra_rows
    )
    extra_gap_delta_counts = Counter(
        row.get("terminal_gap_delta_class", "") for row in extra_rows
    )
    extra_terminal_path_rows = terminal_path_rows(extra_rows)
    extra_one_ended_path_rows = one_ended_path_rows(extra_rows)
    extra_terminal_path_candidate_counts = Counter(
        row.get("candidate_truth_class", "") for row in extra_terminal_path_rows
    )
    extra_one_ended_path_candidate_counts = Counter(
        row.get("candidate_truth_class", "") for row in extra_one_ended_path_rows
    )
    extra_terminal_path_delta_counts = Counter(
        row.get("truth_class_delta", "") for row in extra_terminal_path_rows
    )
    extra_one_ended_path_delta_counts = Counter(
        row.get("truth_class_delta", "") for row in extra_one_ended_path_rows
    )
    extra_terminal_path_gap_delta_counts = Counter(
        row.get("terminal_gap_delta_class", "") for row in extra_terminal_path_rows
    )
    extra_one_ended_path_gap_delta_counts = Counter(
        row.get("terminal_gap_delta_class", "") for row in extra_one_ended_path_rows
    )
    extra_one_ended_path_coverage_delta_counts = Counter(
        coverage_delta_class(row) for row in extra_one_ended_path_rows
    )
    extra_one_ended_path_truth_hit_counts = Counter(
        truth_hit_delta_class(row) for row in extra_one_ended_path_rows
    )
    extra_one_ended_path_branch_risk_rows = branch_risk_rows(
        extra_one_ended_path_rows
    )
    extra_one_ended_path_branch_risk_candidate_counts = Counter(
        row.get("candidate_truth_class", "")
        for row in extra_one_ended_path_branch_risk_rows
    )
    extra_one_ended_path_branch_risk_delta_counts = Counter(
        row.get("truth_class_delta", "")
        for row in extra_one_ended_path_branch_risk_rows
    )
    extra_one_ended_path_branch_risk_coverage_delta_counts = Counter(
        coverage_delta_class(row) for row in extra_one_ended_path_branch_risk_rows
    )
    one_ended_branch_risk_rescue_rows = branch_risk_rescue_rows(
        one_ended_path_rows(rows)
    )
    one_ended_branch_risk_rescue_candidate_counts = Counter(
        row.get("candidate_truth_class", "")
        for row in one_ended_branch_risk_rescue_rows
    )
    one_ended_branch_risk_rescue_delta_counts = Counter(
        row.get("truth_class_delta", "")
        for row in one_ended_branch_risk_rescue_rows
    )
    one_ended_branch_risk_rescue_coverage_delta_counts = Counter(
        coverage_delta_class(row) for row in one_ended_branch_risk_rescue_rows
    )
    sequences = {row.get("candidate_sequence_key", "") for row in rows}
    sequences.discard("")
    return {
        "label": label,
        "source": str(source),
        "mate_kind": mate_kind,
        "alignment_mode": alignment_mode,
        "candidate_status": candidate_status,
        "rows": str(len(rows)),
        "unique_candidate_sequences": str(len(sequences)),
        "source_truth_evaluated": str(
            sum(1 for row in rows if row.get("source_truth_status"))
        ),
        "candidate_truth_evaluated": str(
            sum(1 for row in rows if row.get("candidate_truth_status"))
        ),
        "source_truth_supported": str(source_counts.get("truth_supported", 0)),
        "candidate_truth_supported": str(candidate_counts.get("truth_supported", 0)),
        "source_truth_contained": str(
            sum(row.get("source_truth_status") == "truth_contained" for row in rows)
        ),
        "candidate_truth_contained": str(
            candidate_status_counts.get("truth_contained", 0)
        ),
        "source_contains_truth": str(
            sum(row.get("source_contains_truth") == "1" for row in rows)
        ),
        "candidate_contains_truth": str(
            sum(row.get("candidate_contains_truth") == "1" for row in rows)
        ),
        "source_truth_uncontained": str(source_counts.get("truth_uncontained", 0)),
        "candidate_truth_uncontained": str(
            candidate_counts.get("truth_uncontained", 0)
        ),
        "candidate_uncontained_truth_kmer_supported": str(
            sum_bool(rows, "candidate_uncontained_truth_kmer_supported")
        ),
        "candidate_uncontained_novel": str(
            sum(
                row.get("candidate_truth_class") == "truth_uncontained"
                and parse_int(row.get("candidate_novel_kmers", "0")) > 0
                for row in rows
            )
        ),
        "extra_candidate_rows": str(len(extra_rows)),
        "extra_candidate_truth_evaluated": str(
            sum(1 for row in extra_rows if row.get("candidate_truth_status"))
        ),
        "extra_candidate_truth_supported": str(
            extra_candidate_counts.get("truth_supported", 0)
        ),
        "extra_candidate_contains_truth": str(
            sum(row.get("candidate_contains_truth") == "1" for row in extra_rows)
        ),
        "extra_candidate_truth_uncontained": str(
            extra_candidate_counts.get("truth_uncontained", 0)
        ),
        "extra_candidate_uncontained_novel": str(
            sum(
                row.get("candidate_truth_class") == "truth_uncontained"
                and parse_int(row.get("candidate_novel_kmers", "0")) > 0
                for row in extra_rows
            )
        ),
        "extra_truth_class_improved": str(extra_delta_counts.get("improved", 0)),
        "extra_truth_class_worsened": str(extra_delta_counts.get("worsened", 0)),
        "extra_truth_class_unchanged": str(extra_delta_counts.get("unchanged", 0)),
        "extra_terminal_gap_improved": str(extra_gap_delta_counts.get("improved", 0)),
        "extra_terminal_gap_worsened": str(extra_gap_delta_counts.get("worsened", 0)),
        "extra_terminal_gap_unchanged": str(extra_gap_delta_counts.get("unchanged", 0)),
        "extra_terminal_gap_delta_evaluated": str(
            sum(1 for row in extra_rows if row.get("terminal_gap_delta"))
        ),
        **subset_truth_counts("extra_terminal_path", extra_terminal_path_rows),
        "extra_terminal_path_candidate_truth_supported": str(
            extra_terminal_path_candidate_counts.get("truth_supported", 0)
        ),
        "extra_terminal_path_candidate_truth_uncontained": str(
            extra_terminal_path_candidate_counts.get("truth_uncontained", 0)
        ),
        "extra_terminal_path_truth_class_improved": str(
            extra_terminal_path_delta_counts.get("improved", 0)
        ),
        "extra_terminal_path_truth_class_worsened": str(
            extra_terminal_path_delta_counts.get("worsened", 0)
        ),
        "extra_terminal_path_truth_class_unchanged": str(
            extra_terminal_path_delta_counts.get("unchanged", 0)
        ),
        "extra_terminal_path_terminal_gap_improved": str(
            extra_terminal_path_gap_delta_counts.get("improved", 0)
        ),
        "extra_terminal_path_terminal_gap_worsened": str(
            extra_terminal_path_gap_delta_counts.get("worsened", 0)
        ),
        "extra_terminal_path_terminal_gap_unchanged": str(
            extra_terminal_path_gap_delta_counts.get("unchanged", 0)
        ),
        "extra_terminal_path_terminal_gap_delta_evaluated": str(
            sum(1 for row in extra_terminal_path_rows if row.get("terminal_gap_delta"))
        ),
        **subset_truth_counts("extra_one_ended_path", extra_one_ended_path_rows),
        "extra_one_ended_path_candidate_truth_supported": str(
            extra_one_ended_path_candidate_counts.get("truth_supported", 0)
        ),
        "extra_one_ended_path_candidate_truth_uncontained": str(
            extra_one_ended_path_candidate_counts.get("truth_uncontained", 0)
        ),
        "extra_one_ended_path_truth_class_improved": str(
            extra_one_ended_path_delta_counts.get("improved", 0)
        ),
        "extra_one_ended_path_truth_class_worsened": str(
            extra_one_ended_path_delta_counts.get("worsened", 0)
        ),
        "extra_one_ended_path_truth_class_unchanged": str(
            extra_one_ended_path_delta_counts.get("unchanged", 0)
        ),
        "extra_one_ended_path_terminal_gap_improved": str(
            extra_one_ended_path_gap_delta_counts.get("improved", 0)
        ),
        "extra_one_ended_path_terminal_gap_worsened": str(
            extra_one_ended_path_gap_delta_counts.get("worsened", 0)
        ),
        "extra_one_ended_path_terminal_gap_unchanged": str(
            extra_one_ended_path_gap_delta_counts.get("unchanged", 0)
        ),
        "extra_one_ended_path_terminal_gap_delta_evaluated": str(
            sum(1 for row in extra_one_ended_path_rows if row.get("terminal_gap_delta"))
        ),
        "extra_one_ended_path_coverage_improved": str(
            extra_one_ended_path_coverage_delta_counts.get("improved", 0)
        ),
        "extra_one_ended_path_coverage_worsened": str(
            extra_one_ended_path_coverage_delta_counts.get("worsened", 0)
        ),
        "extra_one_ended_path_coverage_unchanged": str(
            extra_one_ended_path_coverage_delta_counts.get("unchanged", 0)
        ),
        "extra_one_ended_path_coverage_delta_evaluated": str(
            sum(1 for row in extra_one_ended_path_rows if row.get("coverage_delta"))
        ),
        "extra_one_ended_path_same_truth_hit": str(
            extra_one_ended_path_truth_hit_counts.get("same", 0)
        ),
        "extra_one_ended_path_changed_truth_hit": str(
            extra_one_ended_path_truth_hit_counts.get("changed", 0)
        ),
        "extra_one_ended_path_truth_hit_evaluated": str(
            sum(
                1
                for row in extra_one_ended_path_rows
                if truth_hit_delta_class(row) in {"same", "changed"}
            )
        ),
        "extra_one_ended_path_branch_risk_rows": str(
            len(extra_one_ended_path_branch_risk_rows)
        ),
        "extra_one_ended_path_branch_risk_candidate_truth_uncontained": str(
            extra_one_ended_path_branch_risk_candidate_counts.get(
                "truth_uncontained",
                0,
            )
        ),
        "extra_one_ended_path_branch_risk_truth_class_worsened": str(
            extra_one_ended_path_branch_risk_delta_counts.get("worsened", 0)
        ),
        "extra_one_ended_path_branch_risk_coverage_worsened": str(
            extra_one_ended_path_branch_risk_coverage_delta_counts.get(
                "worsened",
                0,
            )
        ),
        "extra_one_ended_path_branch_risk_divergence_units_median": (
            format_optional_float(
                median_float(
                    extra_one_ended_path_branch_risk_rows,
                    "path_one_ended_divergence_units",
                )
            )
        ),
        "extra_one_ended_path_branch_risk_divergence_units_max": (
            format_optional_float(
                max_float(
                    extra_one_ended_path_branch_risk_rows,
                    "path_one_ended_divergence_units",
                )
            )
        ),
        "extra_one_ended_path_branch_risk_source_unique_units_max": (
            format_optional_float(
                max_float(
                    extra_one_ended_path_branch_risk_rows,
                    "path_source_unique_units",
                )
            )
        ),
        "extra_one_ended_path_branch_risk_mate_unique_units_max": (
            format_optional_float(
                max_float(
                    extra_one_ended_path_branch_risk_rows,
                    "path_mate_unique_units",
                )
            )
        ),
        "extra_one_ended_path_branch_risk_extra_anchor_score_max": (
            format_optional_float(
                max_float(
                    extra_one_ended_path_branch_risk_rows,
                    "candidate_contains_extra_anchor_score",
                )
            )
        ),
        "one_ended_branch_risk_rescue_rows": str(
            len(one_ended_branch_risk_rescue_rows)
        ),
        "one_ended_branch_risk_rescue_candidate_truth_supported": str(
            one_ended_branch_risk_rescue_candidate_counts.get(
                "truth_supported",
                0,
            )
        ),
        "one_ended_branch_risk_rescue_truth_class_improved": str(
            one_ended_branch_risk_rescue_delta_counts.get("improved", 0)
        ),
        "one_ended_branch_risk_rescue_truth_class_worsened": str(
            one_ended_branch_risk_rescue_delta_counts.get("worsened", 0)
        ),
        "one_ended_branch_risk_rescue_coverage_improved": str(
            one_ended_branch_risk_rescue_coverage_delta_counts.get("improved", 0)
        ),
        "one_ended_branch_risk_rescue_coverage_worsened": str(
            one_ended_branch_risk_rescue_coverage_delta_counts.get("worsened", 0)
        ),
        "one_ended_branch_risk_rescue_divergence_units_median": (
            format_optional_float(
                median_float(
                    one_ended_branch_risk_rescue_rows,
                    "path_one_ended_divergence_units",
                )
            )
        ),
        "one_ended_branch_risk_rescue_divergence_units_max": (
            format_optional_float(
                max_float(
                    one_ended_branch_risk_rescue_rows,
                    "path_one_ended_divergence_units",
                )
            )
        ),
        "truth_class_improved": str(delta_counts.get("improved", 0)),
        "truth_class_worsened": str(delta_counts.get("worsened", 0)),
        "truth_class_unchanged": str(delta_counts.get("unchanged", 0)),
        "terminal_gap_improved": str(gap_delta_counts.get("improved", 0)),
        "terminal_gap_worsened": str(gap_delta_counts.get("worsened", 0)),
        "terminal_gap_unchanged": str(gap_delta_counts.get("unchanged", 0)),
        "source_terminal_gap_evaluated": str(
            sum(1 for row in rows if row.get("source_terminal_truth_gap"))
        ),
        "candidate_terminal_gap_evaluated": str(
            sum(1 for row in rows if row.get("candidate_terminal_truth_gap"))
        ),
        "terminal_gap_delta_evaluated": str(
            sum(1 for row in rows if row.get("terminal_gap_delta"))
        ),
        "coverage_delta_min": format_optional_float(min_float(rows, "coverage_delta")),
        "coverage_delta_median": format_optional_float(
            median_float(rows, "coverage_delta")
        ),
        "coverage_delta_max": format_optional_float(max_float(rows, "coverage_delta")),
        "record_fraction_delta_median": format_optional_float(
            median_float(rows, "record_fraction_delta")
        ),
        "left_gap_delta_median": format_optional_float(
            median_float(rows, "left_gap_delta")
        ),
        "right_gap_delta_median": format_optional_float(
            median_float(rows, "right_gap_delta")
        ),
        "terminal_gap_delta_min": format_optional_float(
            min_float(rows, "terminal_gap_delta")
        ),
        "terminal_gap_delta_median": format_optional_float(
            median_float(rows, "terminal_gap_delta")
        ),
        "terminal_gap_delta_max": format_optional_float(
            max_float(rows, "terminal_gap_delta")
        ),
        "source_terminal_gap_median": format_optional_float(
            median_float(rows, "source_terminal_truth_gap")
        ),
        "candidate_terminal_gap_median": format_optional_float(
            median_float(rows, "candidate_terminal_truth_gap")
        ),
        "candidate_precision_median": format_optional_float(
            median_float(rows, "candidate_truth_kmer_precision")
        ),
        "candidate_coverage_median": format_optional_float(
            median_float(rows, "candidate_best_truth_kmer_coverage")
        ),
        "source_coverage_median": format_optional_float(
            median_float(rows, "source_best_truth_kmer_coverage")
        ),
        "added_bases_median": format_optional_float(median_float(rows, "added_bases")),
        "anchor_bases_median": format_optional_float(median_float(rows, "anchor_bases")),
        "candidate_bridge_evidence_bases_median": format_optional_float(
            median_float(rows, "candidate_bridge_evidence_bases")
        ),
        "candidate_bridge_evidence_bases_max": format_optional_float(
            max_float(rows, "candidate_bridge_evidence_bases")
        ),
        "candidate_contains_component_records_median": format_optional_float(
            median_float(rows, "candidate_contains_component_records")
        ),
        "candidate_contains_component_records_max": format_optional_float(
            max_float(rows, "candidate_contains_component_records")
        ),
        "candidate_contains_extra_component_records_median": format_optional_float(
            median_float(rows, "candidate_contains_extra_component_records")
        ),
        "candidate_contains_extra_component_records_max": format_optional_float(
            max_float(rows, "candidate_contains_extra_component_records")
        ),
        "candidate_contains_component_anchor_score_median": format_optional_float(
            median_float(rows, "candidate_contains_component_anchor_score")
        ),
        "candidate_contains_component_anchor_score_max": format_optional_float(
            max_float(rows, "candidate_contains_component_anchor_score")
        ),
        "candidate_contains_extra_anchor_score_median": format_optional_float(
            median_float(rows, "candidate_contains_extra_anchor_score")
        ),
        "candidate_contains_extra_anchor_score_max": format_optional_float(
            max_float(rows, "candidate_contains_extra_anchor_score")
        ),
    }


def recommendation_rows(
    rows: list[dict[str, str]],
    args: argparse.Namespace,
    summary_filters: dict[str, list[str]],
) -> list[dict[str, str]]:
    by_label: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        by_label[row.get("label", "")].append(row)
    recommendations = []
    for label in sorted(by_label):
        label_rows = sorted(
            by_label[label],
            key=recommendation_score,
            reverse=True,
        )
        for rank, row in enumerate(label_rows, start=1):
            status, reasons = recommendation_status(row, args)
            if status == "candidate":
                recommendations.append(
                    recommendation_row(row, rank, summary_filters)
                )
                break
        else:
            top = label_rows[0]
            recommendations.append(
                rejected_recommendation_row(top, args, summary_filters)
            )
    return recommendations


def recommendation_row(
    row: dict[str, str],
    rank: int,
    summary_filters: dict[str, list[str]],
) -> dict[str, str]:
    output = {field: row.get(field, "") for field in RECOMMENDATION_FIELDS}
    output["recommended"] = "true"
    output["recommendation_status"] = "recommended"
    output["recommendation_reason"] = "passes_mate_union_constraints"
    output["recommendation_rank"] = str(rank)
    output["required_report_sum"] = mate_union_required_report_sum()
    output["required_eval_sum_delta"] = row.get(
        "required_eval_sum_delta",
        "",
    ) or mate_union_required_eval_sum_delta()
    output["candidate_delta_gate"] = row.get(
        "candidate_delta_gate",
        "",
    ) or mate_union_candidate_delta_gate()
    output["required_summary_sum_delta"] = (
        row.get("required_summary_sum_delta", "") or output["candidate_delta_gate"]
    )
    add_summary_filter_fields(output, summary_filters)
    return output


def rejected_recommendation_row(
    row: dict[str, str],
    args: argparse.Namespace,
    summary_filters: dict[str, list[str]],
) -> dict[str, str]:
    _status, reasons = recommendation_status(row, args)
    output = {field: row.get(field, "") for field in RECOMMENDATION_FIELDS}
    output["recommended"] = "false"
    output["recommendation_status"] = "rejected"
    output["recommendation_reason"] = ";".join(reasons) or "no_passing_mate_union"
    output["recommendation_rank"] = ""
    output["required_report_sum"] = ""
    for field in PLAN_GATE_FIELDS:
        output[field] = ""
    add_summary_filter_fields(output, summary_filters)
    return output


def add_summary_filter_fields(
    row: dict[str, str],
    summary_filters: dict[str, list[str]],
) -> None:
    filters = summary_filters.get(row.get("label", ""), [])
    group = ",".join(filters)
    row["group"] = group
    row["summary_filter_args"] = summary_filter_args(filters)


def summary_filter_args(filters: list[str]) -> str:
    if not filters:
        return ""
    tokens = []
    for item in filters:
        tokens.extend(["--variant-delta-summary-filter", item])
    return shlex.join(tokens)


def mate_union_required_report_sum() -> str:
    return "read_terminal_mate_union_summary_terminal_gap_improved>=1"


def mate_union_required_eval_sum_delta() -> str:
    return DEFAULT_MATE_UNION_EVAL_SUM_DELTA


def mate_union_candidate_delta_gate() -> str:
    return "recall_failure_completion_extend_then_stitch_transcripts<=-1"


def recommendation_status(
    row: dict[str, str],
    args: argparse.Namespace,
) -> tuple[str, list[str]]:
    reasons = []
    minimums = [
        ("rows", args.min_rows, "rows_below_min"),
        (
            "candidate_truth_evaluated",
            args.min_candidate_truth_evaluated,
            "candidate_truth_evaluated_below_min",
        ),
        (
            "candidate_truth_supported",
            args.min_candidate_truth_supported,
            "candidate_truth_supported_below_min",
        ),
        (
            "candidate_contains_truth",
            args.min_candidate_contains_truth,
            "candidate_contains_truth_below_min",
        ),
        (
            "candidate_contains_component_records_max",
            args.min_candidate_contains_component_records,
            "candidate_contains_component_records_below_min",
        ),
        (
            "candidate_contains_extra_component_records_max",
            args.min_candidate_contains_extra_component_records,
            "candidate_contains_extra_component_records_below_min",
        ),
        (
            "candidate_contains_extra_anchor_score_max",
            args.min_candidate_contains_extra_anchor_score,
            "candidate_contains_extra_anchor_score_below_min",
        ),
        (
            "extra_terminal_path_candidate_truth_supported",
            args.min_extra_terminal_path_candidate_truth_supported,
            "extra_terminal_path_candidate_truth_supported_below_min",
        ),
        (
            "extra_terminal_path_truth_class_improved",
            args.min_extra_terminal_path_truth_class_improved,
            "extra_terminal_path_truth_class_improved_below_min",
        ),
        (
            "extra_terminal_path_terminal_gap_improved",
            args.min_extra_terminal_path_terminal_gap_improved,
            "extra_terminal_path_terminal_gap_improved_below_min",
        ),
        (
            "extra_one_ended_path_candidate_truth_supported",
            args.min_extra_one_ended_path_candidate_truth_supported,
            "extra_one_ended_path_candidate_truth_supported_below_min",
        ),
        (
            "extra_one_ended_path_truth_class_improved",
            args.min_extra_one_ended_path_truth_class_improved,
            "extra_one_ended_path_truth_class_improved_below_min",
        ),
        (
            "extra_one_ended_path_terminal_gap_improved",
            args.min_extra_one_ended_path_terminal_gap_improved,
            "extra_one_ended_path_terminal_gap_improved_below_min",
        ),
        (
            "extra_one_ended_path_coverage_improved",
            args.min_extra_one_ended_path_coverage_improved,
            "extra_one_ended_path_coverage_improved_below_min",
        ),
        (
            "extra_one_ended_path_same_truth_hit",
            args.min_extra_one_ended_path_same_truth_hit,
            "extra_one_ended_path_same_truth_hit_below_min",
        ),
        (
            "one_ended_branch_risk_rescue_rows",
            args.min_one_ended_branch_risk_rescue_rows,
            "one_ended_branch_risk_rescue_rows_below_min",
        ),
        (
            "one_ended_branch_risk_rescue_truth_class_improved",
            args.min_one_ended_branch_risk_rescue_truth_class_improved,
            "one_ended_branch_risk_rescue_truth_class_improved_below_min",
        ),
        (
            "truth_class_improved",
            args.min_truth_class_improved,
            "truth_class_improved_below_min",
        ),
        (
            "terminal_gap_improved",
            args.min_terminal_gap_improved,
            "terminal_gap_improved_below_min",
        ),
    ]
    for field, minimum, reason in minimums:
        if number(row.get(field, "")) < minimum:
            reasons.append(reason)
    if (
        args.min_coverage_delta_median is not None
        and number(row.get("coverage_delta_median", "")) < args.min_coverage_delta_median
    ):
        reasons.append("coverage_delta_median_below_min")
    maximums = [
        (
            "extra_terminal_path_candidate_truth_uncontained",
            args.max_extra_terminal_path_candidate_truth_uncontained,
            "extra_terminal_path_candidate_truth_uncontained_above_max",
        ),
        (
            "extra_terminal_path_truth_class_worsened",
            args.max_extra_terminal_path_truth_class_worsened,
            "extra_terminal_path_truth_class_worsened_above_max",
        ),
        (
            "extra_terminal_path_terminal_gap_worsened",
            args.max_extra_terminal_path_terminal_gap_worsened,
            "extra_terminal_path_terminal_gap_worsened_above_max",
        ),
        (
            "extra_one_ended_path_candidate_truth_uncontained",
            args.max_extra_one_ended_path_candidate_truth_uncontained,
            "extra_one_ended_path_candidate_truth_uncontained_above_max",
        ),
        (
            "extra_one_ended_path_truth_class_worsened",
            args.max_extra_one_ended_path_truth_class_worsened,
            "extra_one_ended_path_truth_class_worsened_above_max",
        ),
        (
            "extra_one_ended_path_terminal_gap_worsened",
            args.max_extra_one_ended_path_terminal_gap_worsened,
            "extra_one_ended_path_terminal_gap_worsened_above_max",
        ),
        (
            "extra_one_ended_path_coverage_worsened",
            args.max_extra_one_ended_path_coverage_worsened,
            "extra_one_ended_path_coverage_worsened_above_max",
        ),
        (
            "extra_one_ended_path_changed_truth_hit",
            args.max_extra_one_ended_path_changed_truth_hit,
            "extra_one_ended_path_changed_truth_hit_above_max",
        ),
        (
            "extra_one_ended_path_branch_risk_rows",
            args.max_extra_one_ended_path_branch_risk_rows,
            "extra_one_ended_path_branch_risk_rows_above_max",
        ),
        (
            "extra_one_ended_path_branch_risk_divergence_units_max",
            args.max_extra_one_ended_path_branch_risk_divergence_units,
            "extra_one_ended_path_branch_risk_divergence_units_above_max",
        ),
        (
            "one_ended_branch_risk_rescue_truth_class_worsened",
            args.max_one_ended_branch_risk_rescue_truth_class_worsened,
            "one_ended_branch_risk_rescue_truth_class_worsened_above_max",
        ),
        (
            "one_ended_branch_risk_rescue_coverage_worsened",
            args.max_one_ended_branch_risk_rescue_coverage_worsened,
            "one_ended_branch_risk_rescue_coverage_worsened_above_max",
        ),
        (
            "one_ended_branch_risk_rescue_divergence_units_max",
            args.max_one_ended_branch_risk_rescue_divergence_units,
            "one_ended_branch_risk_rescue_divergence_units_above_max",
        ),
        (
            "truth_class_worsened",
            args.max_truth_class_worsened,
            "truth_class_worsened_above_max",
        ),
        (
            "terminal_gap_worsened",
            args.max_terminal_gap_worsened,
            "terminal_gap_worsened_above_max",
        ),
        (
            "candidate_truth_uncontained",
            args.max_candidate_truth_uncontained,
            "candidate_truth_uncontained_above_max",
        ),
        (
            "candidate_uncontained_novel",
            args.max_candidate_uncontained_novel,
            "candidate_uncontained_novel_above_max",
        ),
    ]
    for field, maximum, reason in maximums:
        if maximum is not None and number(row.get(field, "")) > maximum:
            reasons.append(reason)
    if reasons:
        return "rejected", reasons
    return "candidate", ["passes_constraints"]


def recommendation_score(row: dict[str, str]) -> tuple[float, ...]:
    return (
        number(row.get("candidate_contains_truth", "")),
        number(row.get("terminal_gap_improved", "")),
        number(row.get("truth_class_improved", "")),
        number(row.get("extra_truth_class_improved", "")),
        number(row.get("extra_terminal_path_truth_class_improved", "")),
        number(row.get("extra_one_ended_path_truth_class_improved", "")),
        number(row.get("extra_one_ended_path_coverage_improved", "")),
        number(row.get("extra_one_ended_path_same_truth_hit", "")),
        number(row.get("one_ended_branch_risk_rescue_truth_class_improved", "")),
        number(row.get("one_ended_branch_risk_rescue_coverage_improved", "")),
        number(row.get("candidate_truth_supported", "")),
        number(row.get("extra_candidate_truth_supported", "")),
        number(row.get("extra_terminal_path_candidate_truth_supported", "")),
        number(row.get("extra_one_ended_path_candidate_truth_supported", "")),
        number(row.get("coverage_delta_median", "")),
        number(row.get("candidate_contains_extra_anchor_score_max", "")),
        number(row.get("candidate_contains_extra_anchor_score_median", "")),
        number(row.get("candidate_contains_extra_component_records_max", "")),
        number(row.get("candidate_contains_extra_component_records_median", "")),
        -number(row.get("extra_terminal_path_truth_class_worsened", "")),
        -number(row.get("extra_terminal_path_candidate_truth_uncontained", "")),
        -number(row.get("extra_one_ended_path_truth_class_worsened", "")),
        -number(row.get("extra_one_ended_path_candidate_truth_uncontained", "")),
        -number(row.get("extra_one_ended_path_coverage_worsened", "")),
        -number(row.get("extra_one_ended_path_changed_truth_hit", "")),
        -number(row.get("extra_one_ended_path_branch_risk_rows", "")),
        -number(row.get("extra_one_ended_path_branch_risk_divergence_units_max", "")),
        -number(row.get("one_ended_branch_risk_rescue_truth_class_worsened", "")),
        -number(row.get("one_ended_branch_risk_rescue_coverage_worsened", "")),
        -number(row.get("one_ended_branch_risk_rescue_divergence_units_max", "")) / 4.0,
        -number(row.get("extra_truth_class_worsened", "")),
        -number(row.get("extra_candidate_truth_uncontained", "")),
        -number(row.get("truth_class_worsened", "")),
        -number(row.get("terminal_gap_worsened", "")),
        -number(row.get("candidate_truth_uncontained", "")),
        -number(row.get("candidate_uncontained_novel", "")),
        number(row.get("unique_candidate_sequences", "")),
        number(row.get("rows", "")),
    )


def write_records(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=RECORD_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in RECORD_FIELDS})


def extra_contained_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        row
        for row in rows
        if number(row.get("candidate_contains_extra_component_records", "")) > 0
    ]


def terminal_path_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        row
        for row in rows
        if terminal_path_relation(row.get("path_relation", ""))
    ]


def terminal_path_relation(relation: str) -> bool:
    return (
        relation.startswith("mate_extends_source")
        or relation.startswith("source_extends_mate")
        or relation in {
            "source_then_mate_path_overlap",
            "mate_then_source_path_overlap",
        }
    )


def one_ended_path_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [
        row
        for row in rows
        if one_ended_path_relation(row.get("path_relation", ""))
    ]


def one_ended_path_relation(relation: str) -> bool:
    return relation in {"shared_prefix", "shared_suffix"}


def branch_risk_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [row for row in rows if branch_risk_row(row)]


def branch_risk_rescue_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    return [row for row in rows if branch_risk_rescue_row(row)]


def branch_risk_rescue_row(row: dict[str, str]) -> bool:
    return (
        branch_risk_row(row)
        and row.get("candidate_status", "") in {
            "anchor_union_candidate",
            "union_candidate",
        }
        and number(row.get("path_one_ended_divergence_units", "")) <= 4
        and coverage_delta_class(row) == "improved"
        and row.get("truth_class_delta", "") != "worsened"
    )


def branch_risk_row(row: dict[str, str]) -> bool:
    raw_flag = row.get("path_one_ended_branch_risk", "")
    if raw_flag:
        return parse_int(raw_flag) > 0
    return (
        one_ended_path_relation(row.get("path_relation", ""))
        and number(row.get("path_source_unique_units", "")) > 0
        and number(row.get("path_mate_unique_units", "")) > 0
    )


def coverage_delta_class(row: dict[str, str]) -> str:
    if not row.get("coverage_delta"):
        return ""
    delta = number(row.get("coverage_delta", ""))
    if delta > 0:
        return "improved"
    if delta < 0:
        return "worsened"
    return "unchanged"


def truth_hit_delta_class(row: dict[str, str]) -> str:
    source_hit = row.get("source_truth_hit_transcript", "")
    candidate_hit = row.get("candidate_truth_hit_transcript", "")
    if not source_hit or not candidate_hit:
        return ""
    if source_hit == candidate_hit:
        return "same"
    return "changed"


def subset_truth_counts(prefix: str, rows: list[dict[str, str]]) -> dict[str, str]:
    return {
        f"{prefix}_candidate_rows": str(len(rows)),
        f"{prefix}_candidate_truth_evaluated": str(
            sum(1 for row in rows if row.get("candidate_truth_status"))
        ),
        f"{prefix}_candidate_contains_truth": str(
            sum(row.get("candidate_contains_truth") == "1" for row in rows)
        ),
        f"{prefix}_candidate_uncontained_novel": str(
            sum(
                row.get("candidate_truth_class") == "truth_uncontained"
                and parse_int(row.get("candidate_novel_kmers", "0")) > 0
                for row in rows
            )
        ),
    }


def sum_bool(rows: list[dict[str, str]], field: str) -> int:
    return sum(row.get(field, "") in {"1", "true", "True", "yes", "Y"} for row in rows)


def float_values(rows: list[dict[str, str]], field: str) -> list[float]:
    values = []
    for row in rows:
        text = row.get(field, "")
        if text == "":
            continue
        values.append(float(text))
    return values


def min_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return min(values) if values else None


def median_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return statistics.median(values) if values else None


def max_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return max(values) if values else None


def parse_int(text: str) -> int:
    if text == "":
        return 0
    return int(float(text))


def number(text: str) -> float:
    if text == "":
        return 0.0
    return float(text)


def format_optional_float(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:.6f}"


if __name__ == "__main__":
    raise SystemExit(main())
