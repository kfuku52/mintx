#!/usr/bin/env python3
"""Summarize MinTx read-terminal applied-extension TSV diagnostics."""

from __future__ import annotations

import argparse
import csv
import re
import statistics
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


TRUTH_SUPPORTED_STATUSES = {"truth_contained", "contains_truth"}
TRUTH_UNCONTAINED_STATUSES = {"uncontained"}

SUMMARY_FIELDS = [
    "label",
    "source",
    "rows",
    "records",
    "prefix_rows",
    "suffix_rows",
    "final_step_rows",
    "global_pass_rows",
    "local_pass_rows",
    "source_local_pass_rows",
    "raw_guaranteed_rows",
    "raw_recounted_rows",
    "raw_not_required_rows",
    "extension_bases_sum",
    "final_record_extension_bases_sum",
    "extension_bases_min",
    "extension_bases_median",
    "extension_bases_max",
    "sequence_after_bases_min",
    "sequence_after_bases_median",
    "sequence_after_bases_max",
    "component_introduced_novel_fraction_min",
    "component_introduced_novel_fraction_median",
    "component_introduced_novel_fraction_max",
    "sequence_after_contains_same_component_rows",
    "sequence_after_contained_by_same_component_rows",
    "final_step_sequence_after_contains_same_component_rows",
    "final_step_sequence_after_contained_by_same_component_rows",
    "final_step_source_max_same_component_shared_fraction_median",
    "final_step_sequence_after_max_same_component_shared_fraction_median",
    "final_step_sequence_after_max_same_component_shared_fraction_increase_median",
    "final_step_sequence_after_terminal_same_component_shared_fraction_median",
    "final_step_extension_same_component_shared_fraction_median",
    "introduced_novel_fraction_min",
    "introduced_novel_fraction_median",
    "introduced_novel_fraction_max",
    "source_bases_min",
    "source_bases_median",
    "source_bases_max",
    "source_min_bridge_support_min",
    "source_min_bridge_support_median",
    "source_min_bridge_support_max",
    "source_bridge_support_sum_min",
    "source_bridge_support_sum_median",
    "source_bridge_support_sum_max",
    "source_mean_cov_min",
    "source_mean_cov_median",
    "source_mean_cov_max",
    "truth_evaluated_steps",
    "truth_supported_steps",
    "truth_contained_steps",
    "contains_truth_steps",
    "truth_uncontained_steps",
    "truth_uncontained_truth_kmer_supported_steps",
    "truth_uncontained_novel_steps",
    "final_step_truth_evaluated",
    "final_step_truth_supported",
    "final_step_truth_contained",
    "final_step_contains_truth",
    "final_step_truth_uncontained",
    "final_step_truth_uncontained_truth_kmer_supported",
    "final_step_truth_uncontained_novel",
    "final_step_best_truth_kmer_coverage_min",
    "final_step_best_truth_kmer_coverage_median",
    "final_step_best_truth_kmer_coverage_max",
    "final_step_best_truth_record_kmer_fraction_min",
    "final_step_best_truth_record_kmer_fraction_median",
    "final_step_best_truth_record_kmer_fraction_max",
    "final_step_missing_truth_left",
    "final_step_missing_truth_right",
    "final_step_missing_truth_both",
    "final_step_missing_truth_none",
    "final_step_left_truth_gap_min",
    "final_step_left_truth_gap_median",
    "final_step_left_truth_gap_max",
    "final_step_right_truth_gap_min",
    "final_step_right_truth_gap_median",
    "final_step_right_truth_gap_max",
    "final_step_terminal_truth_gap_min",
    "final_step_terminal_truth_gap_median",
    "final_step_terminal_truth_gap_max",
    "record_truth_coverage_delta_min",
    "record_truth_coverage_delta_median",
    "record_truth_coverage_delta_max",
]

REPLACEMENT_SUMMARY_FIELDS = [
    "label",
    "source",
    "signal",
    "final_step_rows",
    "truth_evaluated",
    "truth_supported",
    "truth_contained",
    "contains_truth",
    "truth_uncontained",
    "truth_uncontained_truth_kmer_supported",
    "truth_uncontained_novel",
    "missing_truth_left",
    "missing_truth_right",
    "missing_truth_both",
    "missing_truth_none",
    "terminal_truth_gap_median",
    "same_component_records_median",
    "sequence_after_contains_same_component_rows",
    "sequence_after_contained_by_same_component_rows",
    "source_max_same_component_shared_fraction_median",
    "sequence_after_max_same_component_shared_fraction_median",
    "sequence_after_max_same_component_shared_fraction_increase_median",
    "sequence_after_terminal_same_component_shared_fraction_median",
    "extension_same_component_shared_fraction_median",
    "source_bridge_support_sum_median",
    "source_mean_cov_median",
    "extension_bases_median",
    "sequence_after_bases_median",
]

MATE_SUMMARY_FIELDS = [
    "label",
    "source",
    "mate_kind",
    "component_id",
    "mate_record_idx",
    "mate_record_path",
    "mate_record_id",
    "mate_truth_status",
    "mate_truth_class",
    "mate_truth_length",
    "mate_contains_truth",
    "mate_truth_kmer_precision",
    "mate_truth_novel_kmers",
    "mate_truth_uncontained_truth_kmer_supported",
    "mate_best_truth_kmer_transcript",
    "mate_best_truth_kmer_coverage",
    "mate_best_truth_record_kmer_fraction",
    "mate_truth_hit_transcript",
    "mate_left_truth_gap",
    "mate_right_truth_gap",
    "mate_terminal_truth_gap",
    "mate_missing_truth_side",
    "mate_gap_delta_evaluated",
    "mate_gap_improved_source_rows",
    "mate_gap_worsened_source_rows",
    "mate_gap_unchanged_source_rows",
    "mate_terminal_gap_delta_min",
    "mate_terminal_gap_delta_median",
    "mate_terminal_gap_delta_max",
    "mate_same_transcript_gap_delta_evaluated",
    "mate_same_transcript_gap_improved_source_rows",
    "mate_same_transcript_gap_worsened_source_rows",
    "mate_same_transcript_gap_unchanged_source_rows",
    "mate_same_transcript_terminal_gap_delta_min",
    "mate_same_transcript_terminal_gap_delta_median",
    "mate_same_transcript_terminal_gap_delta_max",
    "final_step_rows",
    "source_records",
    "source_record_idxs",
    "source_record_paths",
    "mate_path_relation_majority",
    "mate_path_relation_counts",
    "mate_path_mate_extends_source_rows",
    "mate_path_source_extends_mate_rows",
    "mate_path_internal_variant_rows",
    "mate_path_terminal_overlap_rows",
    "mate_path_shared_units_median",
    "mate_path_source_unique_units_median",
    "mate_path_mate_unique_units_median",
    "applied_ids",
    "steps",
    "sides",
    "truth_evaluated",
    "truth_supported",
    "truth_contained",
    "contains_truth",
    "truth_uncontained",
    "truth_uncontained_truth_kmer_supported",
    "truth_uncontained_novel",
    "missing_truth_left",
    "missing_truth_right",
    "missing_truth_both",
    "missing_truth_none",
    "terminal_truth_gap_median",
    "shared_bases_min",
    "shared_bases_median",
    "shared_bases_max",
    "shared_fraction_min",
    "shared_fraction_median",
    "shared_fraction_max",
    "source_max_same_component_shared_fraction_median",
    "sequence_after_max_same_component_shared_fraction_median",
    "sequence_after_terminal_same_component_shared_fraction_median",
    "extension_same_component_shared_fraction_median",
    "source_bridge_support_sum_median",
    "source_mean_cov_median",
    "extension_bases_median",
    "sequence_after_bases_median",
]

MATE_RELATION_SUMMARY_FIELDS = [
    "label",
    "source",
    "mate_kind",
    "mate_path_relation",
    "mate_rows",
    "final_step_rows",
    "source_records",
    "source_record_idxs",
    "source_record_paths",
    "truth_evaluated",
    "truth_supported",
    "truth_contained",
    "contains_truth",
    "truth_uncontained",
    "truth_uncontained_truth_kmer_supported",
    "truth_uncontained_novel",
    "missing_truth_left",
    "missing_truth_right",
    "missing_truth_both",
    "missing_truth_none",
    "terminal_truth_gap_median",
    "mate_path_shared_units_median",
    "mate_path_source_unique_units_median",
    "mate_path_mate_unique_units_median",
    "shared_bases_median",
    "shared_fraction_median",
    "source_bridge_support_sum_median",
    "source_mean_cov_median",
    "extension_bases_median",
    "sequence_after_bases_median",
]

TRUTH_SUBSET_FIELDS = [
    "truth_evaluated",
    "truth_supported",
    "truth_contained",
    "contains_truth",
    "truth_uncontained",
    "truth_uncontained_truth_kmer_supported",
    "truth_uncontained_novel",
    "missing_truth_left",
    "missing_truth_right",
    "missing_truth_both",
    "missing_truth_none",
    "terminal_truth_gap_median",
]

MATE_RELATION_GUARDS = [
    "any",
    "non-internal-variant",
    "terminal-extension",
    "terminal-overlap",
    "terminal-extension-or-overlap",
]

MATE_RELATION_GUARD_SUMMARY_FIELDS = [
    "label",
    "source",
    "mate_kind",
    "guard",
    "final_step_rows",
    "mate_evaluated_rows",
    "no_mate_rows",
    "guard_pass_rows",
    "guard_fail_rows",
    "effective_pass_rows",
    "effective_reject_rows",
    "mate_relation_counts",
    "guard_pass_relation_counts",
    "guard_fail_relation_counts",
] + [
    f"{prefix}{field}"
    for prefix in ("", "guard_pass_", "guard_fail_", "effective_pass_", "no_mate_")
    for field in TRUTH_SUBSET_FIELDS
]

MATE_SPECS = [
    (
        "source_max_shared",
        "source_max_same_component_shared_record_idx",
        "source_max_same_component_shared_record_path",
        "source_max_same_component_shared_bases",
        "source_max_same_component_shared_fraction",
    ),
    (
        "sequence_after_contains",
        "sequence_after_contains_same_component_best_record_idx",
        "sequence_after_contains_same_component_best_record_path",
        "sequence_after_contains_same_component_best_record_bases",
        "",
    ),
    (
        "sequence_after_contained_by",
        "sequence_after_contained_by_same_component_best_record_idx",
        "sequence_after_contained_by_same_component_best_record_path",
        "sequence_after_contained_by_same_component_best_record_bases",
        "",
    ),
    (
        "sequence_after_max_shared",
        "sequence_after_max_same_component_shared_record_idx",
        "sequence_after_max_same_component_shared_record_path",
        "sequence_after_max_same_component_shared_bases",
        "sequence_after_max_same_component_shared_fraction",
    ),
    (
        "sequence_after_terminal_shared",
        "sequence_after_terminal_same_component_shared_record_idx",
        "sequence_after_terminal_same_component_shared_record_path",
        "sequence_after_terminal_same_component_shared_bases",
        "sequence_after_terminal_same_component_shared_fraction",
    ),
    (
        "extension_shared",
        "extension_same_component_shared_record_idx",
        "extension_same_component_shared_record_path",
        "extension_same_component_shared_bases",
        "extension_same_component_shared_fraction",
    ),
]

TRUTH_FIELDS = [
    "truth_status",
    "truth_class",
    "truth_length",
    "truth_kmer_precision",
    "truth_novel_kmers",
    "truth_best_truth_kmer_transcript",
    "truth_best_truth_kmer_coverage",
    "truth_best_truth_record_kmer_fraction",
    "truth_uncontained_truth_kmer_supported",
    "truth_hits",
]

TRUTH_GAP_FIELDS = [
    "truth_hit_transcript",
    "truth_hit_orientation",
    "truth_hit_start",
    "truth_hit_end",
    "truth_len",
    "left_truth_gap",
    "right_truth_gap",
    "terminal_truth_gap_bases",
    "missing_truth_side",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Summarize --component-read-terminal-applied TSVs, optionally writing "
            "the applied sequence_after records as FASTA and joining evaluate_sim.py "
            "--per-record-out labels back onto each applied step."
        )
    )
    parser.add_argument(
        "applied_tsvs",
        nargs="+",
        help="applied TSV path, or LABEL=PATH to control output labels",
    )
    parser.add_argument("--out", required=True, help="summary TSV output path")
    parser.add_argument("--records-out", help="optional annotated per-step TSV")
    parser.add_argument(
        "--applied-fasta-out",
        help="optional FASTA containing each row's sequence_after",
    )
    parser.add_argument(
        "--per-record",
        action="append",
        default=[],
        help=(
            "optional evaluate_sim.py --per-record-out TSV for the applied FASTA; "
            "may be repeated and may use LABEL=PATH for label-specific joins"
        ),
    )
    parser.add_argument(
        "--truth",
        action="append",
        default=[],
        help=(
            "optional truth FASTA for terminal gap annotation; may be repeated and "
            "may use LABEL=PATH for label-specific truth references"
        ),
    )
    parser.add_argument(
        "--replacement-summary-out",
        help=(
            "optional TSV that bins final applied rows by truth-free "
            "same-component replacement/equivalence signals and reports "
            "their truth/gap distribution when labels are joined"
        ),
    )
    parser.add_argument(
        "--mate-summary-out",
        help=(
            "optional TSV that groups final applied rows by concrete best "
            "same-component mate record from the read-terminal context fields"
        ),
    )
    parser.add_argument(
        "--mate-relation-summary-out",
        help=(
            "optional TSV that bins final applied rows by same-component mate "
            "path relation for truth-free gate calibration"
        ),
    )
    parser.add_argument(
        "--mate-relation-guard-summary-out",
        help=(
            "optional TSV that models the read-terminal max-shared path-relation "
            "guard choices over final applied rows"
        ),
    )
    parser.add_argument(
        "--component-per-record",
        action="append",
        default=[],
        help=(
            "optional evaluate_sim.py --per-record-out TSV for the final "
            "component FASTA; may be repeated and may use LABEL=PATH. This "
            "labels mate records in --mate-summary-out using MinTx_cp{idx+1}."
        ),
    )
    args = parser.parse_args()

    grouped: list[tuple[str, Path, list[dict[str, str]]]] = []
    all_rows: list[dict[str, str]] = []
    for spec in args.applied_tsvs:
        label, path = parse_input_spec(spec)
        rows = read_applied_tsv(path, label)
        annotate_record_groups(rows)
        grouped.append((label, path, rows))
        all_rows.extend(rows)

    if args.per_record:
        annotate_truth_records(all_rows, read_per_record_truth_specs(args.per_record))
    truth_specs = read_truth_specs(args.truth) if args.truth else None
    if args.truth:
        annotate_truth_gaps(all_rows, truth_specs)

    component_truth_rows = None
    if args.component_per_record:
        component_truth_rows = read_per_record_truth_specs(args.component_per_record)

    write_summary(Path(args.out), grouped)
    if args.replacement_summary_out:
        write_replacement_summary(Path(args.replacement_summary_out), grouped)
    if args.mate_summary_out:
        write_mate_summary(
            Path(args.mate_summary_out),
            grouped,
            component_truth_rows,
            truth_specs,
        )
    if args.mate_relation_summary_out:
        write_mate_relation_summary(Path(args.mate_relation_summary_out), grouped)
    if args.mate_relation_guard_summary_out:
        write_mate_relation_guard_summary(
            Path(args.mate_relation_guard_summary_out), grouped
        )
    if args.records_out:
        write_records(Path(args.records_out), all_rows)
    if args.applied_fasta_out:
        write_applied_fasta(Path(args.applied_fasta_out), all_rows)
    return 0


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_applied_tsv(path: Path, label: str) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open(newline="") as handle:
        for idx, row in enumerate(csv.DictReader(handle, delimiter="\t"), start=1):
            row = dict(row)
            row["label"] = label
            row["source"] = str(path)
            row["applied_id"] = f"{safe_id(label)}_rta{idx}"
            row["applied_is_final_step"] = "0"
            row["applied_steps_for_record"] = ""
            row["applied_total_extension_bases"] = ""
            row["sequence_after_bases"] = str(len(row.get("sequence_after", "")))
            row["truth_status"] = ""
            row["truth_class"] = "unknown"
            for field in TRUTH_FIELDS[2:]:
                row[field] = ""
            for field in TRUTH_GAP_FIELDS:
                row[field] = ""
            rows.append(row)
    return rows


def annotate_record_groups(rows: list[dict[str, str]]) -> None:
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        key = (
            row.get("label", ""),
            row.get("source", ""),
            row.get("record_idx", ""),
            row.get("component_id", ""),
        )
        groups[key].append(row)
    for group_rows in groups.values():
        group_rows.sort(key=lambda row: parse_int(row.get("step", "0")))
        total_extension = sum_int(group_rows, "extension_bases")
        max_step = max(parse_int(row.get("step", "0")) for row in group_rows)
        for row in group_rows:
            row["applied_steps_for_record"] = str(len(group_rows))
            row["applied_total_extension_bases"] = str(total_extension)
            row["applied_is_final_step"] = (
                "1" if parse_int(row.get("step", "0")) == max_step else "0"
            )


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


def annotate_truth_records(
    rows: list[dict[str, str]],
    truth_rows: tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]],
) -> None:
    for row in rows:
        truth = lookup_per_record_truth(truth_rows, row["label"], row["applied_id"])
        if truth is None:
            continue
        truth_status = truth.get("status", "")
        row["truth_status"] = truth_status
        row["truth_class"] = truth_class(truth_status)
        row["truth_length"] = truth.get("length", "")
        row["truth_kmer_precision"] = truth.get("truth_kmer_precision", "")
        row["truth_novel_kmers"] = truth.get("novel_kmers", "")
        row["truth_best_truth_kmer_transcript"] = truth.get(
            "best_truth_kmer_transcript", ""
        )
        row["truth_best_truth_kmer_coverage"] = truth.get(
            "best_truth_kmer_coverage", ""
        )
        row["truth_best_truth_record_kmer_fraction"] = truth.get(
            "best_truth_record_kmer_fraction", ""
        )
        row["truth_uncontained_truth_kmer_supported"] = truth.get(
            "uncontained_truth_kmer_supported", ""
        )
        row["truth_hits"] = truth.get("hits", "")


def lookup_per_record_truth(
    truth_rows: tuple[dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]],
    label: str,
    record_id: str,
) -> dict[str, str] | None:
    label_index, record_index = truth_rows
    truth = label_index.get((label, record_id))
    if truth is not None:
        return truth
    return record_index.get(record_id)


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


def truth_for_label(
    label: str,
    truth_specs: tuple[dict[str, dict[str, str]], dict[str, str] | None],
) -> dict[str, str] | None:
    label_truth, fallback_truth = truth_specs
    return label_truth.get(label, fallback_truth)


def annotate_truth_gaps(
    rows: list[dict[str, str]],
    truth_specs: tuple[dict[str, dict[str, str]], dict[str, str] | None],
) -> None:
    for row in rows:
        truth = truth_for_label(row["label"], truth_specs)
        if not truth:
            continue
        hit = pick_truth_hit(row, truth)
        if hit is None:
            continue
        truth_len = len(truth[hit.transcript])
        row["truth_hit_transcript"] = hit.transcript
        row["truth_hit_orientation"] = hit.orientation
        row["truth_hit_start"] = str(hit.start)
        row["truth_hit_end"] = str(hit.end)
        row["truth_len"] = str(truth_len)
        row["left_truth_gap"] = str(hit.start)
        row["right_truth_gap"] = str(max(0, truth_len - hit.end))
        row["terminal_truth_gap_bases"] = str(hit.start + max(0, truth_len - hit.end))
        row["missing_truth_side"] = missing_truth_side(hit.start, truth_len - hit.end)


@dataclass
class TruthHit:
    transcript: str
    start: int
    end: int
    orientation: str


def pick_truth_hit(row: dict[str, str], truth: dict[str, str]) -> TruthHit | None:
    hits = parse_truth_hits(row.get("truth_hits", ""))
    preferred = row.get("truth_best_truth_kmer_transcript", "")
    for hit in hits:
        if hit.transcript == preferred and hit.transcript in truth:
            return hit
    for hit in hits:
        if hit.transcript in truth:
            return hit
    return fallback_exact_truth_hit(row, truth, preferred)


def pick_per_record_truth_hit(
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


def truth_gap_fields(
    truth_row: dict[str, str] | None, truth: dict[str, str] | None
) -> dict[str, str]:
    if truth_row is None or not truth:
        return {}
    hit = pick_per_record_truth_hit(truth_row, truth)
    if hit is None:
        return {}
    truth_len = len(truth[hit.transcript])
    left_gap = hit.start
    right_gap = max(0, truth_len - hit.end)
    return {
        "truth_hit_transcript": hit.transcript,
        "left_truth_gap": str(left_gap),
        "right_truth_gap": str(right_gap),
        "terminal_truth_gap": str(left_gap + right_gap),
        "missing_truth_side": missing_truth_side(left_gap, right_gap),
    }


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


def fallback_exact_truth_hit(
    row: dict[str, str], truth: dict[str, str], preferred: str
) -> TruthHit | None:
    sequence = row.get("sequence_after", "")
    if not sequence:
        return None
    names = [preferred] if preferred in truth else []
    names.extend(name for name in truth if name not in names)
    rc_sequence = revcomp(sequence)
    for name in names:
        start = truth[name].find(sequence)
        if start >= 0:
            return TruthHit(name, start, start + len(sequence), "+")
        rc_start = truth[name].find(rc_sequence)
        if rc_start >= 0:
            return TruthHit(name, rc_start, rc_start + len(sequence), "-")
    return None


def missing_truth_side(left_gap: int, right_gap: int) -> str:
    if left_gap > 0 and right_gap > 0:
        return "both"
    if left_gap > 0:
        return "left"
    if right_gap > 0:
        return "right"
    return "none"


def truth_class(status: str) -> str:
    if status in TRUTH_SUPPORTED_STATUSES:
        return "truth_supported"
    if status in TRUTH_UNCONTAINED_STATUSES:
        return "truth_uncontained"
    return "unknown"


def write_summary(
    path: Path, grouped: list[tuple[str, Path, list[dict[str, str]]]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SUMMARY_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for label, source, rows in grouped:
            writer.writerow(summarize_rows(label, source, rows))


def summarize_rows(label: str, source: Path, rows: list[dict[str, str]]) -> dict[str, str]:
    side_counts = Counter(row.get("side", "") for row in rows)
    raw_counts = Counter(row.get("raw_status", "") for row in rows)
    novelty_counts = Counter(row.get("novelty_status", "") for row in rows)
    record_keys = {
        (row.get("record_idx", ""), row.get("component_id", "")) for row in rows
    }
    final_steps = [row for row in rows if parse_bool(row.get("applied_is_final_step", ""))]
    truth_rows = [row for row in rows if row.get("truth_status")]
    final_truth_rows = [row for row in final_steps if row.get("truth_status")]
    truth_status_counts = Counter(row.get("truth_status", "") for row in truth_rows)
    truth_class_counts = Counter(row.get("truth_class", "") for row in truth_rows)
    final_truth_status_counts = Counter(
        row.get("truth_status", "") for row in final_truth_rows
    )
    final_truth_class_counts = Counter(
        row.get("truth_class", "") for row in final_truth_rows
    )
    final_missing_side_counts = Counter(
        row.get("missing_truth_side", "") for row in final_steps
    )
    return {
        "label": label,
        "source": str(source),
        "rows": str(len(rows)),
        "records": str(len(record_keys)),
        "prefix_rows": str(side_counts.get("prefix", 0)),
        "suffix_rows": str(side_counts.get("suffix", 0)),
        "final_step_rows": str(len(final_steps)),
        "global_pass_rows": str(novelty_counts.get("global_pass", 0)),
        "local_pass_rows": str(novelty_counts.get("local_pass", 0)),
        "source_local_pass_rows": str(novelty_counts.get("source_local_pass", 0)),
        "raw_guaranteed_rows": str(raw_counts.get("guaranteed", 0)),
        "raw_recounted_rows": str(raw_counts.get("recounted", 0)),
        "raw_not_required_rows": str(raw_counts.get("not_required", 0)),
        "extension_bases_sum": str(sum_int(rows, "extension_bases")),
        "final_record_extension_bases_sum": str(
            sum_int(final_steps, "applied_total_extension_bases")
        ),
        "extension_bases_min": format_optional_float(min_float(rows, "extension_bases")),
        "extension_bases_median": format_optional_float(
            median_float(rows, "extension_bases")
        ),
        "extension_bases_max": format_optional_float(max_float(rows, "extension_bases")),
        "sequence_after_bases_min": format_optional_float(
            min_float(rows, "sequence_after_bases")
        ),
        "sequence_after_bases_median": format_optional_float(
            median_float(rows, "sequence_after_bases")
        ),
        "sequence_after_bases_max": format_optional_float(
            max_float(rows, "sequence_after_bases")
        ),
        "component_introduced_novel_fraction_min": format_optional_float(
            min_float(rows, "component_introduced_novel_kmer_fraction")
        ),
        "component_introduced_novel_fraction_median": format_optional_float(
            median_float(rows, "component_introduced_novel_kmer_fraction")
        ),
        "component_introduced_novel_fraction_max": format_optional_float(
            max_float(rows, "component_introduced_novel_kmer_fraction")
        ),
        "sequence_after_contains_same_component_rows": str(
            sum(
                parse_int(row.get("sequence_after_contains_same_component_records", "0"))
                > 0
                for row in rows
            )
        ),
        "sequence_after_contained_by_same_component_rows": str(
            sum(
                parse_int(row.get("sequence_after_contained_by_same_component_records", "0"))
                > 0
                for row in rows
            )
        ),
        "final_step_sequence_after_contains_same_component_rows": str(
            sum(
                parse_int(row.get("sequence_after_contains_same_component_records", "0"))
                > 0
                for row in final_steps
            )
        ),
        "final_step_sequence_after_contained_by_same_component_rows": str(
            sum(
                parse_int(row.get("sequence_after_contained_by_same_component_records", "0"))
                > 0
                for row in final_steps
            )
        ),
        "final_step_source_max_same_component_shared_fraction_median": format_optional_float(
            median_float(final_steps, "source_max_same_component_shared_fraction")
        ),
        "final_step_sequence_after_max_same_component_shared_fraction_median": format_optional_float(
            median_float(final_steps, "sequence_after_max_same_component_shared_fraction")
        ),
        "final_step_sequence_after_max_same_component_shared_fraction_increase_median": format_optional_float(
            median_float(
                final_steps,
                "sequence_after_max_same_component_shared_fraction_increase",
            )
        ),
        "final_step_sequence_after_terminal_same_component_shared_fraction_median": format_optional_float(
            median_float(final_steps, "sequence_after_terminal_same_component_shared_fraction")
        ),
        "final_step_extension_same_component_shared_fraction_median": format_optional_float(
            median_float(final_steps, "extension_same_component_shared_fraction")
        ),
        "introduced_novel_fraction_min": format_optional_float(
            min_float(rows, "introduced_novel_kmer_fraction")
        ),
        "introduced_novel_fraction_median": format_optional_float(
            median_float(rows, "introduced_novel_kmer_fraction")
        ),
        "introduced_novel_fraction_max": format_optional_float(
            max_float(rows, "introduced_novel_kmer_fraction")
        ),
        "source_bases_min": format_optional_float(min_float(rows, "source_bases")),
        "source_bases_median": format_optional_float(median_float(rows, "source_bases")),
        "source_bases_max": format_optional_float(max_float(rows, "source_bases")),
        "source_min_bridge_support_min": format_optional_float(
            min_float(rows, "source_min_bridge_support")
        ),
        "source_min_bridge_support_median": format_optional_float(
            median_float(rows, "source_min_bridge_support")
        ),
        "source_min_bridge_support_max": format_optional_float(
            max_float(rows, "source_min_bridge_support")
        ),
        "source_bridge_support_sum_min": format_optional_float(
            min_float(rows, "source_bridge_support_sum")
        ),
        "source_bridge_support_sum_median": format_optional_float(
            median_float(rows, "source_bridge_support_sum")
        ),
        "source_bridge_support_sum_max": format_optional_float(
            max_float(rows, "source_bridge_support_sum")
        ),
        "source_mean_cov_min": format_optional_float(min_float(rows, "source_mean_cov")),
        "source_mean_cov_median": format_optional_float(
            median_float(rows, "source_mean_cov")
        ),
        "source_mean_cov_max": format_optional_float(max_float(rows, "source_mean_cov")),
        "truth_evaluated_steps": str(len(truth_rows)),
        "truth_supported_steps": str(truth_class_counts.get("truth_supported", 0)),
        "truth_contained_steps": str(truth_status_counts.get("truth_contained", 0)),
        "contains_truth_steps": str(truth_status_counts.get("contains_truth", 0)),
        "truth_uncontained_steps": str(truth_class_counts.get("truth_uncontained", 0)),
        "truth_uncontained_truth_kmer_supported_steps": str(
            sum_bool(truth_rows, "truth_uncontained_truth_kmer_supported")
        ),
        "truth_uncontained_novel_steps": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                and parse_int(row.get("truth_novel_kmers", "0")) > 0
                for row in truth_rows
            )
        ),
        "final_step_truth_evaluated": str(len(final_truth_rows)),
        "final_step_truth_supported": str(
            final_truth_class_counts.get("truth_supported", 0)
        ),
        "final_step_truth_contained": str(
            final_truth_status_counts.get("truth_contained", 0)
        ),
        "final_step_contains_truth": str(final_truth_status_counts.get("contains_truth", 0)),
        "final_step_truth_uncontained": str(
            final_truth_class_counts.get("truth_uncontained", 0)
        ),
        "final_step_truth_uncontained_truth_kmer_supported": str(
            sum_bool(final_truth_rows, "truth_uncontained_truth_kmer_supported")
        ),
        "final_step_truth_uncontained_novel": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                and parse_int(row.get("truth_novel_kmers", "0")) > 0
                for row in final_truth_rows
            )
        ),
        "final_step_best_truth_kmer_coverage_min": format_optional_float(
            min_float(final_truth_rows, "truth_best_truth_kmer_coverage")
        ),
        "final_step_best_truth_kmer_coverage_median": format_optional_float(
            median_float(final_truth_rows, "truth_best_truth_kmer_coverage")
        ),
        "final_step_best_truth_kmer_coverage_max": format_optional_float(
            max_float(final_truth_rows, "truth_best_truth_kmer_coverage")
        ),
        "final_step_best_truth_record_kmer_fraction_min": format_optional_float(
            min_float(final_truth_rows, "truth_best_truth_record_kmer_fraction")
        ),
        "final_step_best_truth_record_kmer_fraction_median": format_optional_float(
            median_float(final_truth_rows, "truth_best_truth_record_kmer_fraction")
        ),
        "final_step_best_truth_record_kmer_fraction_max": format_optional_float(
            max_float(final_truth_rows, "truth_best_truth_record_kmer_fraction")
        ),
        "final_step_missing_truth_left": str(final_missing_side_counts.get("left", 0)),
        "final_step_missing_truth_right": str(final_missing_side_counts.get("right", 0)),
        "final_step_missing_truth_both": str(final_missing_side_counts.get("both", 0)),
        "final_step_missing_truth_none": str(final_missing_side_counts.get("none", 0)),
        "final_step_left_truth_gap_min": format_optional_float(
            min_float(final_steps, "left_truth_gap")
        ),
        "final_step_left_truth_gap_median": format_optional_float(
            median_float(final_steps, "left_truth_gap")
        ),
        "final_step_left_truth_gap_max": format_optional_float(
            max_float(final_steps, "left_truth_gap")
        ),
        "final_step_right_truth_gap_min": format_optional_float(
            min_float(final_steps, "right_truth_gap")
        ),
        "final_step_right_truth_gap_median": format_optional_float(
            median_float(final_steps, "right_truth_gap")
        ),
        "final_step_right_truth_gap_max": format_optional_float(
            max_float(final_steps, "right_truth_gap")
        ),
        "final_step_terminal_truth_gap_min": format_optional_float(
            min_float(final_steps, "terminal_truth_gap_bases")
        ),
        "final_step_terminal_truth_gap_median": format_optional_float(
            median_float(final_steps, "terminal_truth_gap_bases")
        ),
        "final_step_terminal_truth_gap_max": format_optional_float(
            max_float(final_steps, "terminal_truth_gap_bases")
        ),
        "record_truth_coverage_delta_min": format_optional_float(
            min_optional(record_coverage_deltas(rows))
        ),
        "record_truth_coverage_delta_median": format_optional_float(
            median_optional(record_coverage_deltas(rows))
        ),
        "record_truth_coverage_delta_max": format_optional_float(
            max_optional(record_coverage_deltas(rows))
        ),
    }


def write_replacement_summary(
    path: Path, grouped: list[tuple[str, Path, list[dict[str, str]]]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=REPLACEMENT_SUMMARY_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for label, source, rows in grouped:
            for signal, signal_rows in replacement_signal_groups(rows):
                writer.writerow(
                    summarize_replacement_signal(label, source, signal, signal_rows)
                )


def replacement_signal_groups(
    rows: list[dict[str, str]]
) -> list[tuple[str, list[dict[str, str]]]]:
    final_steps = [
        row for row in rows if parse_bool(row.get("applied_is_final_step", ""))
    ]
    signal_defs = [
        ("all_final", lambda row: True),
        (
            "contains_same_component",
            lambda row: parse_int(
                row.get("sequence_after_contains_same_component_records", "0")
            )
            > 0,
        ),
        (
            "contained_by_same_component",
            lambda row: parse_int(
                row.get("sequence_after_contained_by_same_component_records", "0")
            )
            > 0,
        ),
        (
            "max_shared_ge_0_75",
            lambda row: parse_float(
                row.get("sequence_after_max_same_component_shared_fraction", "0")
            )
            >= 0.75,
        ),
        (
            "max_shared_ge_0_90",
            lambda row: parse_float(
                row.get("sequence_after_max_same_component_shared_fraction", "0")
            )
            >= 0.90,
        ),
        (
            "terminal_shared_ge_0_50",
            lambda row: parse_float(
                row.get("sequence_after_terminal_same_component_shared_fraction", "0")
            )
            >= 0.50,
        ),
        (
            "extension_shared_ge_0_90",
            lambda row: parse_float(
                row.get("extension_same_component_shared_fraction", "0")
            )
            >= 0.90,
        ),
        (
            "shared_increase_gt_0",
            lambda row: parse_float(
                row.get("sequence_after_max_same_component_shared_fraction_increase", "0")
            )
            > 0.0,
        ),
        (
            "low_relation_lt_0_75",
            lambda row: (
                parse_int(row.get("sequence_after_contains_same_component_records", "0"))
                == 0
                and parse_int(
                    row.get("sequence_after_contained_by_same_component_records", "0")
                )
                == 0
                and parse_float(
                    row.get("sequence_after_max_same_component_shared_fraction", "0")
                )
                < 0.75
            ),
        ),
    ]
    return [
        (signal, [row for row in final_steps if predicate(row)])
        for signal, predicate in signal_defs
    ]


def summarize_replacement_signal(
    label: str, source: Path, signal: str, rows: list[dict[str, str]]
) -> dict[str, str]:
    truth_rows = [row for row in rows if row.get("truth_status")]
    truth_status_counts = Counter(row.get("truth_status", "") for row in truth_rows)
    truth_class_counts = Counter(row.get("truth_class", "") for row in truth_rows)
    missing_side_counts = Counter(row.get("missing_truth_side", "") for row in rows)
    return {
        "label": label,
        "source": str(source),
        "signal": signal,
        "final_step_rows": str(len(rows)),
        "truth_evaluated": str(len(truth_rows)),
        "truth_supported": str(truth_class_counts.get("truth_supported", 0)),
        "truth_contained": str(truth_status_counts.get("truth_contained", 0)),
        "contains_truth": str(truth_status_counts.get("contains_truth", 0)),
        "truth_uncontained": str(truth_class_counts.get("truth_uncontained", 0)),
        "truth_uncontained_truth_kmer_supported": str(
            sum_bool(truth_rows, "truth_uncontained_truth_kmer_supported")
        ),
        "truth_uncontained_novel": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                and parse_int(row.get("truth_novel_kmers", "0")) > 0
                for row in truth_rows
            )
        ),
        "missing_truth_left": str(missing_side_counts.get("left", 0)),
        "missing_truth_right": str(missing_side_counts.get("right", 0)),
        "missing_truth_both": str(missing_side_counts.get("both", 0)),
        "missing_truth_none": str(missing_side_counts.get("none", 0)),
        "terminal_truth_gap_median": format_optional_float(
            median_float(rows, "terminal_truth_gap_bases")
        ),
        "same_component_records_median": format_optional_float(
            median_float(rows, "same_component_records")
        ),
        "sequence_after_contains_same_component_rows": str(
            sum(
                parse_int(row.get("sequence_after_contains_same_component_records", "0"))
                > 0
                for row in rows
            )
        ),
        "sequence_after_contained_by_same_component_rows": str(
            sum(
                parse_int(row.get("sequence_after_contained_by_same_component_records", "0"))
                > 0
                for row in rows
            )
        ),
        "source_max_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "source_max_same_component_shared_fraction")
        ),
        "sequence_after_max_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "sequence_after_max_same_component_shared_fraction")
        ),
        "sequence_after_max_same_component_shared_fraction_increase_median": format_optional_float(
            median_float(
                rows,
                "sequence_after_max_same_component_shared_fraction_increase",
            )
        ),
        "sequence_after_terminal_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "sequence_after_terminal_same_component_shared_fraction")
        ),
        "extension_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "extension_same_component_shared_fraction")
        ),
        "source_bridge_support_sum_median": format_optional_float(
            median_float(rows, "source_bridge_support_sum")
        ),
        "source_mean_cov_median": format_optional_float(
            median_float(rows, "source_mean_cov")
        ),
        "extension_bases_median": format_optional_float(
            median_float(rows, "extension_bases")
        ),
        "sequence_after_bases_median": format_optional_float(
            median_float(rows, "sequence_after_bases")
        ),
    }


def write_mate_summary(
    path: Path,
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
    component_truth_rows: tuple[
        dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]
    ]
    | None = None,
    truth_specs: tuple[dict[str, dict[str, str]], dict[str, str] | None] | None = None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=MATE_SUMMARY_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for label, source, rows in grouped:
            for key, key_rows in mate_summary_groups(rows):
                writer.writerow(
                    summarize_mate_group(
                        label,
                        source,
                        key,
                        key_rows,
                        component_truth_rows,
                        truth_specs,
                    )
                )


def write_mate_relation_summary(
    path: Path,
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=MATE_RELATION_SUMMARY_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for label, source, rows in grouped:
            for key, key_rows in mate_relation_summary_groups(rows):
                writer.writerow(summarize_mate_relation(label, source, key, key_rows))


def write_mate_relation_guard_summary(
    path: Path,
    grouped: list[tuple[str, Path, list[dict[str, str]]]],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=MATE_RELATION_GUARD_SUMMARY_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for label, source, rows in grouped:
            final_steps = [
                row
                for row in rows
                if parse_bool(row.get("applied_is_final_step", ""))
            ]
            for guard in MATE_RELATION_GUARDS:
                writer.writerow(
                    summarize_mate_relation_guard(label, source, guard, final_steps)
                )


def mate_summary_groups(
    rows: list[dict[str, str]]
) -> list[tuple[tuple[str, str, str, str], list[dict[str, str]]]]:
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    final_steps = [
        row for row in rows if parse_bool(row.get("applied_is_final_step", ""))
    ]
    for row in final_steps:
        for kind, idx_field, path_field, bases_field, fraction_field in MATE_SPECS:
            mate_idx = row.get(idx_field, "")
            mate_path = row.get(path_field, "")
            if not mate_idx and not mate_path:
                continue
            grouped_row = dict(row)
            grouped_row["_mate_shared_bases"] = row.get(bases_field, "")
            grouped_row["_mate_shared_fraction"] = (
                row.get(fraction_field, "") if fraction_field else ""
            )
            key = (kind, row.get("component_id", ""), mate_idx, mate_path)
            groups[key].append(grouped_row)
    return sorted(groups.items(), key=mate_group_sort_key)


def mate_relation_summary_groups(
    rows: list[dict[str, str]]
) -> list[tuple[tuple[str, str], list[dict[str, str]]]]:
    groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in mate_relation_rows(rows):
        relation = row["_mate_path_relation"]
        groups[(row["_mate_kind"], relation)].append(row)
        groups[("all_mates", relation)].append(row)
    return sorted(groups.items())


def mate_relation_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    relation_rows: list[dict[str, str]] = []
    final_steps = [
        row for row in rows if parse_bool(row.get("applied_is_final_step", ""))
    ]
    for row in final_steps:
        for kind, idx_field, path_field, bases_field, fraction_field in MATE_SPECS:
            mate_idx = row.get(idx_field, "")
            mate_path = row.get(path_field, "")
            if not mate_idx and not mate_path:
                continue
            relation = mate_path_relation(row.get("record_path", ""), mate_path)
            item = dict(row)
            item["_mate_kind"] = kind
            item["_mate_record_idx"] = mate_idx
            item["_mate_record_path"] = mate_path
            item["_mate_path_relation"] = relation.relation
            item["_mate_path_shared_units"] = str(relation.shared_units)
            item["_mate_path_source_unique_units"] = str(relation.source_unique_units)
            item["_mate_path_mate_unique_units"] = str(relation.mate_unique_units)
            item["_mate_shared_bases"] = row.get(bases_field, "")
            item["_mate_shared_fraction"] = (
                row.get(fraction_field, "") if fraction_field else ""
            )
            relation_rows.append(item)
    return relation_rows


def mate_group_sort_key(
    item: tuple[tuple[str, str, str, str], list[dict[str, str]]]
) -> tuple[str, int, str, int, str, str]:
    kind, component_id, mate_idx, mate_path = item[0]
    return (
        kind,
        parse_int(component_id),
        component_id,
        parse_int(mate_idx),
        mate_idx,
        mate_path,
    )


def summarize_mate_relation(
    label: str,
    source: Path,
    key: tuple[str, str],
    rows: list[dict[str, str]],
) -> dict[str, str]:
    mate_kind, relation = key
    truth_rows = [row for row in rows if row.get("truth_status")]
    truth_status_counts = Counter(row.get("truth_status", "") for row in truth_rows)
    truth_class_counts = Counter(row.get("truth_class", "") for row in truth_rows)
    missing_side_counts = Counter(row.get("missing_truth_side", "") for row in rows)
    source_record_keys = {
        (row.get("record_idx", ""), row.get("record_path", "")) for row in rows
    }
    final_step_ids = {
        row.get("applied_id", "") for row in rows if row.get("applied_id", "")
    }
    return {
        "label": label,
        "source": str(source),
        "mate_kind": mate_kind,
        "mate_path_relation": relation,
        "mate_rows": str(len(rows)),
        "final_step_rows": str(len(final_step_ids)),
        "source_records": str(len(source_record_keys)),
        "source_record_idxs": join_unique_field(rows, "record_idx"),
        "source_record_paths": join_unique_field(rows, "record_path"),
        "truth_evaluated": str(len(truth_rows)),
        "truth_supported": str(truth_class_counts.get("truth_supported", 0)),
        "truth_contained": str(truth_status_counts.get("truth_contained", 0)),
        "contains_truth": str(truth_status_counts.get("contains_truth", 0)),
        "truth_uncontained": str(truth_class_counts.get("truth_uncontained", 0)),
        "truth_uncontained_truth_kmer_supported": str(
            sum_bool(truth_rows, "truth_uncontained_truth_kmer_supported")
        ),
        "truth_uncontained_novel": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                and parse_int(row.get("truth_novel_kmers", "0")) > 0
                for row in truth_rows
            )
        ),
        "missing_truth_left": str(missing_side_counts.get("left", 0)),
        "missing_truth_right": str(missing_side_counts.get("right", 0)),
        "missing_truth_both": str(missing_side_counts.get("both", 0)),
        "missing_truth_none": str(missing_side_counts.get("none", 0)),
        "terminal_truth_gap_median": format_optional_float(
            median_float(rows, "terminal_truth_gap_bases")
        ),
        "mate_path_shared_units_median": format_optional_float(
            median_float(rows, "_mate_path_shared_units")
        ),
        "mate_path_source_unique_units_median": format_optional_float(
            median_float(rows, "_mate_path_source_unique_units")
        ),
        "mate_path_mate_unique_units_median": format_optional_float(
            median_float(rows, "_mate_path_mate_unique_units")
        ),
        "shared_bases_median": format_optional_float(
            median_float(rows, "_mate_shared_bases")
        ),
        "shared_fraction_median": format_optional_float(
            median_float(rows, "_mate_shared_fraction")
        ),
        "source_bridge_support_sum_median": format_optional_float(
            median_float(rows, "source_bridge_support_sum")
        ),
        "source_mean_cov_median": format_optional_float(
            median_float(rows, "source_mean_cov")
        ),
        "extension_bases_median": format_optional_float(
            median_float(rows, "extension_bases")
        ),
        "sequence_after_bases_median": format_optional_float(
            median_float(rows, "sequence_after_bases")
        ),
    }


def summarize_mate_relation_guard(
    label: str,
    source: Path,
    guard: str,
    rows: list[dict[str, str]],
) -> dict[str, str]:
    mate_rows = []
    no_mate_rows = []
    pass_rows = []
    fail_rows = []
    pass_relations: Counter[str] = Counter()
    fail_relations: Counter[str] = Counter()
    relation_counts: Counter[str] = Counter()
    for row in rows:
        mate_idx = row.get("sequence_after_max_same_component_shared_record_idx", "")
        mate_path = row.get("sequence_after_max_same_component_shared_record_path", "")
        if not mate_idx and not mate_path:
            no_mate_rows.append(row)
            continue
        relation = mate_path_relation(row.get("record_path", ""), mate_path).relation
        relation_counts[relation] += 1
        mate_rows.append(row)
        if path_relation_guard_allows(relation, guard):
            pass_rows.append(row)
            pass_relations[relation] += 1
        else:
            fail_rows.append(row)
            fail_relations[relation] += 1

    effective_pass_rows = pass_rows + no_mate_rows
    result = {
        "label": label,
        "source": str(source),
        "mate_kind": "sequence_after_max_shared",
        "guard": guard,
        "final_step_rows": str(len(rows)),
        "mate_evaluated_rows": str(len(mate_rows)),
        "no_mate_rows": str(len(no_mate_rows)),
        "guard_pass_rows": str(len(pass_rows)),
        "guard_fail_rows": str(len(fail_rows)),
        "effective_pass_rows": str(len(effective_pass_rows)),
        "effective_reject_rows": str(len(fail_rows)),
        "mate_relation_counts": format_counter(relation_counts),
        "guard_pass_relation_counts": format_counter(pass_relations),
        "guard_fail_relation_counts": format_counter(fail_relations),
    }
    result.update(truth_subset_stats(rows))
    result.update(truth_subset_stats(pass_rows, "guard_pass_"))
    result.update(truth_subset_stats(fail_rows, "guard_fail_"))
    result.update(truth_subset_stats(effective_pass_rows, "effective_pass_"))
    result.update(truth_subset_stats(no_mate_rows, "no_mate_"))
    return result


def path_relation_guard_allows(relation: str, guard: str) -> bool:
    if guard == "any":
        return True
    if guard == "non-internal-variant":
        return relation != "internal_variant_same_ends"
    if guard == "terminal-extension":
        return relation.startswith("mate_extends_source") or relation.startswith(
            "source_extends_mate"
        )
    if guard == "terminal-overlap":
        return relation in {
            "source_then_mate_path_overlap",
            "mate_then_source_path_overlap",
        }
    if guard == "terminal-extension-or-overlap":
        return path_relation_guard_allows(
            relation, "terminal-extension"
        ) or path_relation_guard_allows(relation, "terminal-overlap")
    raise ValueError(f"unknown mate relation guard: {guard}")


def truth_subset_stats(
    rows: list[dict[str, str]],
    prefix: str = "",
) -> dict[str, str]:
    truth_rows = [row for row in rows if row.get("truth_status")]
    truth_status_counts = Counter(row.get("truth_status", "") for row in truth_rows)
    truth_class_counts = Counter(row.get("truth_class", "") for row in truth_rows)
    missing_side_counts = Counter(row.get("missing_truth_side", "") for row in rows)
    return {
        f"{prefix}truth_evaluated": str(len(truth_rows)),
        f"{prefix}truth_supported": str(
            truth_class_counts.get("truth_supported", 0)
        ),
        f"{prefix}truth_contained": str(
            truth_status_counts.get("truth_contained", 0)
        ),
        f"{prefix}contains_truth": str(truth_status_counts.get("contains_truth", 0)),
        f"{prefix}truth_uncontained": str(
            truth_class_counts.get("truth_uncontained", 0)
        ),
        f"{prefix}truth_uncontained_truth_kmer_supported": str(
            sum_bool(truth_rows, "truth_uncontained_truth_kmer_supported")
        ),
        f"{prefix}truth_uncontained_novel": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                and parse_int(row.get("truth_novel_kmers", "0")) > 0
                for row in truth_rows
            )
        ),
        f"{prefix}missing_truth_left": str(missing_side_counts.get("left", 0)),
        f"{prefix}missing_truth_right": str(missing_side_counts.get("right", 0)),
        f"{prefix}missing_truth_both": str(missing_side_counts.get("both", 0)),
        f"{prefix}missing_truth_none": str(missing_side_counts.get("none", 0)),
        f"{prefix}terminal_truth_gap_median": format_optional_float(
            median_float(rows, "terminal_truth_gap_bases")
        ),
    }


def summarize_mate_group(
    label: str,
    source: Path,
    key: tuple[str, str, str, str],
    rows: list[dict[str, str]],
    component_truth_rows: tuple[
        dict[tuple[str, str], dict[str, str]], dict[str, dict[str, str] | None]
    ]
    | None = None,
    truth_specs: tuple[dict[str, dict[str, str]], dict[str, str] | None] | None = None,
) -> dict[str, str]:
    mate_kind, component_id, mate_idx, mate_path = key
    mate_id = component_record_id(mate_idx)
    mate_truth = None
    if mate_id and component_truth_rows is not None:
        mate_truth = lookup_per_record_truth(component_truth_rows, label, mate_id)
    mate_truth_status = mate_truth.get("status", "") if mate_truth else ""
    mate_gap = {}
    if truth_specs is not None:
        mate_gap = truth_gap_fields(mate_truth, truth_for_label(label, truth_specs))
    mate_terminal_gap = mate_gap.get("terminal_truth_gap", "")
    mate_transcript = mate_gap.get("truth_hit_transcript", "")
    mate_gap_deltas = mate_terminal_gap_deltas(rows, mate_terminal_gap)
    same_transcript_gap_deltas = mate_terminal_gap_deltas(
        rows,
        mate_terminal_gap,
        mate_transcript,
    )
    mate_gap_delta_counts = Counter(gap_delta_class(delta) for delta in mate_gap_deltas)
    same_transcript_gap_delta_counts = Counter(
        gap_delta_class(delta) for delta in same_transcript_gap_deltas
    )
    truth_rows = [row for row in rows if row.get("truth_status")]
    truth_status_counts = Counter(row.get("truth_status", "") for row in truth_rows)
    truth_class_counts = Counter(row.get("truth_class", "") for row in truth_rows)
    missing_side_counts = Counter(row.get("missing_truth_side", "") for row in rows)
    path_relations = [
        mate_path_relation(row.get("record_path", ""), mate_path) for row in rows
    ]
    path_relation_counts = Counter(relation.relation for relation in path_relations)
    source_record_keys = {
        (row.get("record_idx", ""), row.get("record_path", "")) for row in rows
    }
    return {
        "label": label,
        "source": str(source),
        "mate_kind": mate_kind,
        "component_id": component_id,
        "mate_record_idx": mate_idx,
        "mate_record_path": mate_path,
        "mate_record_id": mate_id,
        "mate_truth_status": mate_truth_status,
        "mate_truth_class": truth_class(mate_truth_status) if mate_truth_status else "",
        "mate_truth_length": mate_truth.get("length", "") if mate_truth else "",
        "mate_contains_truth": mate_truth.get("contains_truth", "") if mate_truth else "",
        "mate_truth_kmer_precision": (
            mate_truth.get("truth_kmer_precision", "") if mate_truth else ""
        ),
        "mate_truth_novel_kmers": mate_truth.get("novel_kmers", "") if mate_truth else "",
        "mate_truth_uncontained_truth_kmer_supported": (
            mate_truth.get("uncontained_truth_kmer_supported", "") if mate_truth else ""
        ),
        "mate_best_truth_kmer_transcript": (
            mate_truth.get("best_truth_kmer_transcript", "") if mate_truth else ""
        ),
        "mate_best_truth_kmer_coverage": (
            mate_truth.get("best_truth_kmer_coverage", "") if mate_truth else ""
        ),
        "mate_best_truth_record_kmer_fraction": (
            mate_truth.get("best_truth_record_kmer_fraction", "") if mate_truth else ""
        ),
        "mate_truth_hit_transcript": mate_transcript,
        "mate_left_truth_gap": mate_gap.get("left_truth_gap", ""),
        "mate_right_truth_gap": mate_gap.get("right_truth_gap", ""),
        "mate_terminal_truth_gap": mate_terminal_gap,
        "mate_missing_truth_side": mate_gap.get("missing_truth_side", ""),
        "mate_gap_delta_evaluated": str(len(mate_gap_deltas)),
        "mate_gap_improved_source_rows": str(
            mate_gap_delta_counts.get("improved", 0)
        ),
        "mate_gap_worsened_source_rows": str(
            mate_gap_delta_counts.get("worsened", 0)
        ),
        "mate_gap_unchanged_source_rows": str(
            mate_gap_delta_counts.get("unchanged", 0)
        ),
        "mate_terminal_gap_delta_min": format_optional_float(
            min_optional(mate_gap_deltas)
        ),
        "mate_terminal_gap_delta_median": format_optional_float(
            median_optional(mate_gap_deltas)
        ),
        "mate_terminal_gap_delta_max": format_optional_float(
            max_optional(mate_gap_deltas)
        ),
        "mate_same_transcript_gap_delta_evaluated": str(
            len(same_transcript_gap_deltas)
        ),
        "mate_same_transcript_gap_improved_source_rows": str(
            same_transcript_gap_delta_counts.get("improved", 0)
        ),
        "mate_same_transcript_gap_worsened_source_rows": str(
            same_transcript_gap_delta_counts.get("worsened", 0)
        ),
        "mate_same_transcript_gap_unchanged_source_rows": str(
            same_transcript_gap_delta_counts.get("unchanged", 0)
        ),
        "mate_same_transcript_terminal_gap_delta_min": format_optional_float(
            min_optional(same_transcript_gap_deltas)
        ),
        "mate_same_transcript_terminal_gap_delta_median": format_optional_float(
            median_optional(same_transcript_gap_deltas)
        ),
        "mate_same_transcript_terminal_gap_delta_max": format_optional_float(
            max_optional(same_transcript_gap_deltas)
        ),
        "final_step_rows": str(len(rows)),
        "source_records": str(len(source_record_keys)),
        "source_record_idxs": join_unique_field(rows, "record_idx"),
        "source_record_paths": join_unique_field(rows, "record_path"),
        "mate_path_relation_majority": majority_count_key(path_relation_counts),
        "mate_path_relation_counts": format_counter(path_relation_counts),
        "mate_path_mate_extends_source_rows": str(
            sum(
                relation.relation.startswith("mate_extends_source")
                for relation in path_relations
            )
        ),
        "mate_path_source_extends_mate_rows": str(
            sum(
                relation.relation.startswith("source_extends_mate")
                for relation in path_relations
            )
        ),
        "mate_path_internal_variant_rows": str(
            path_relation_counts.get("internal_variant_same_ends", 0)
        ),
        "mate_path_terminal_overlap_rows": str(
            path_relation_counts.get("source_then_mate_path_overlap", 0)
            + path_relation_counts.get("mate_then_source_path_overlap", 0)
        ),
        "mate_path_shared_units_median": format_optional_float(
            median_optional([relation.shared_units for relation in path_relations])
        ),
        "mate_path_source_unique_units_median": format_optional_float(
            median_optional([relation.source_unique_units for relation in path_relations])
        ),
        "mate_path_mate_unique_units_median": format_optional_float(
            median_optional([relation.mate_unique_units for relation in path_relations])
        ),
        "applied_ids": join_unique_field(rows, "applied_id"),
        "steps": join_unique_field(rows, "step"),
        "sides": join_unique_field(rows, "side"),
        "truth_evaluated": str(len(truth_rows)),
        "truth_supported": str(truth_class_counts.get("truth_supported", 0)),
        "truth_contained": str(truth_status_counts.get("truth_contained", 0)),
        "contains_truth": str(truth_status_counts.get("contains_truth", 0)),
        "truth_uncontained": str(truth_class_counts.get("truth_uncontained", 0)),
        "truth_uncontained_truth_kmer_supported": str(
            sum_bool(truth_rows, "truth_uncontained_truth_kmer_supported")
        ),
        "truth_uncontained_novel": str(
            sum(
                row.get("truth_class") == "truth_uncontained"
                and parse_int(row.get("truth_novel_kmers", "0")) > 0
                for row in truth_rows
            )
        ),
        "missing_truth_left": str(missing_side_counts.get("left", 0)),
        "missing_truth_right": str(missing_side_counts.get("right", 0)),
        "missing_truth_both": str(missing_side_counts.get("both", 0)),
        "missing_truth_none": str(missing_side_counts.get("none", 0)),
        "terminal_truth_gap_median": format_optional_float(
            median_float(rows, "terminal_truth_gap_bases")
        ),
        "shared_bases_min": format_optional_float(min_float(rows, "_mate_shared_bases")),
        "shared_bases_median": format_optional_float(
            median_float(rows, "_mate_shared_bases")
        ),
        "shared_bases_max": format_optional_float(max_float(rows, "_mate_shared_bases")),
        "shared_fraction_min": format_optional_float(
            min_float(rows, "_mate_shared_fraction")
        ),
        "shared_fraction_median": format_optional_float(
            median_float(rows, "_mate_shared_fraction")
        ),
        "shared_fraction_max": format_optional_float(
            max_float(rows, "_mate_shared_fraction")
        ),
        "source_max_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "source_max_same_component_shared_fraction")
        ),
        "sequence_after_max_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "sequence_after_max_same_component_shared_fraction")
        ),
        "sequence_after_terminal_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "sequence_after_terminal_same_component_shared_fraction")
        ),
        "extension_same_component_shared_fraction_median": format_optional_float(
            median_float(rows, "extension_same_component_shared_fraction")
        ),
        "source_bridge_support_sum_median": format_optional_float(
            median_float(rows, "source_bridge_support_sum")
        ),
        "source_mean_cov_median": format_optional_float(
            median_float(rows, "source_mean_cov")
        ),
        "extension_bases_median": format_optional_float(
            median_float(rows, "extension_bases")
        ),
        "sequence_after_bases_median": format_optional_float(
            median_float(rows, "sequence_after_bases")
        ),
    }


def join_unique_field(rows: list[dict[str, str]], field: str) -> str:
    seen = set()
    values = []
    for row in rows:
        value = row.get(field, "")
        if value == "" or value in seen:
            continue
        seen.add(value)
        values.append(value)
    return ";".join(values)


def format_counter(counter: Counter[str]) -> str:
    return ";".join(f"{key}:{counter[key]}" for key in sorted(counter))


def majority_count_key(counter: Counter[str]) -> str:
    if not counter:
        return ""
    return sorted(counter.items(), key=lambda item: (-item[1], item[0]))[0][0]


def component_record_id(record_idx: str) -> str:
    if record_idx == "":
        return ""
    return f"MinTx_cp{parse_int(record_idx) + 1}"


@dataclass
class PathRelation:
    relation: str
    shared_units: float
    source_unique_units: float
    mate_unique_units: float


def mate_path_relation(source_path: str, mate_path: str) -> PathRelation:
    source_units = parse_path_units(source_path)
    mate_units = parse_path_units(mate_path)
    shared_units = len(set(source_units) & set(mate_units))
    source_unique_units = len(set(source_units) - set(mate_units))
    mate_unique_units = len(set(mate_units) - set(source_units))
    relation = classify_path_relation(source_units, mate_units, shared_units)
    return PathRelation(
        relation,
        float(shared_units),
        float(source_unique_units),
        float(mate_unique_units),
    )


def parse_path_units(path: str) -> list[str]:
    return [unit.strip() for unit in path.split(",") if unit.strip()]


def classify_path_relation(
    source_units: list[str], mate_units: list[str], shared_units: int
) -> str:
    if not source_units or not mate_units:
        return "missing_path"
    if source_units == mate_units:
        return "identical"

    source_in_mate = contiguous_subsequence_start(source_units, mate_units)
    if source_in_mate is not None:
        return containing_path_relation(
            "mate_extends_source",
            source_in_mate,
            len(mate_units) - source_in_mate - len(source_units),
        )

    mate_in_source = contiguous_subsequence_start(mate_units, source_units)
    if mate_in_source is not None:
        return containing_path_relation(
            "source_extends_mate",
            mate_in_source,
            len(source_units) - mate_in_source - len(mate_units),
        )

    if (
        len(source_units) >= 2
        and len(mate_units) >= 2
        and source_units[0] == mate_units[0]
        and source_units[-1] == mate_units[-1]
    ):
        return "internal_variant_same_ends"

    source_mate_overlap = suffix_prefix_unit_overlap(source_units, mate_units)
    mate_source_overlap = suffix_prefix_unit_overlap(mate_units, source_units)
    if source_mate_overlap > 0 or mate_source_overlap > 0:
        if source_mate_overlap >= mate_source_overlap:
            return "source_then_mate_path_overlap"
        return "mate_then_source_path_overlap"

    if common_prefix_len(source_units, mate_units) > 0:
        return "shared_prefix"
    if common_suffix_len(source_units, mate_units) > 0:
        return "shared_suffix"
    if shared_units > 0:
        return "internal_shared"
    return "disjoint"


def containing_path_relation(prefix: str, left_extra: int, right_extra: int) -> str:
    if left_extra > 0 and right_extra > 0:
        return f"{prefix}_both"
    if left_extra > 0:
        return f"{prefix}_left"
    if right_extra > 0:
        return f"{prefix}_right"
    return "identical"


def contiguous_subsequence_start(needle: list[str], haystack: list[str]) -> int | None:
    if len(needle) > len(haystack):
        return None
    for start in range(0, len(haystack) - len(needle) + 1):
        if haystack[start : start + len(needle)] == needle:
            return start
    return None


def suffix_prefix_unit_overlap(left: list[str], right: list[str]) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, 0, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def common_prefix_len(left: list[str], right: list[str]) -> int:
    count = 0
    for left_unit, right_unit in zip(left, right):
        if left_unit != right_unit:
            break
        count += 1
    return count


def common_suffix_len(left: list[str], right: list[str]) -> int:
    count = 0
    for left_unit, right_unit in zip(reversed(left), reversed(right)):
        if left_unit != right_unit:
            break
        count += 1
    return count


def mate_terminal_gap_deltas(
    rows: list[dict[str, str]],
    mate_terminal_gap: str,
    mate_transcript: str = "",
) -> list[float]:
    if mate_terminal_gap == "":
        return []
    mate_gap = float(mate_terminal_gap)
    deltas = []
    for row in rows:
        source_gap = row.get("terminal_truth_gap_bases", "")
        if source_gap == "":
            continue
        if mate_transcript and row.get("truth_hit_transcript", "") != mate_transcript:
            continue
        deltas.append(mate_gap - float(source_gap))
    return deltas


def gap_delta_class(value: float) -> str:
    if value < 0:
        return "improved"
    if value > 0:
        return "worsened"
    return "unchanged"


def record_coverage_deltas(rows: list[dict[str, str]]) -> list[float]:
    groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        groups[(row.get("record_idx", ""), row.get("component_id", ""))].append(row)
    deltas = []
    for group_rows in groups.values():
        labeled = [
            row
            for row in sorted(group_rows, key=lambda row: parse_int(row.get("step", "0")))
            if row.get("truth_best_truth_kmer_coverage") != ""
        ]
        if len(labeled) < 2:
            continue
        first = parse_float(labeled[0].get("truth_best_truth_kmer_coverage", "0"))
        final = parse_float(labeled[-1].get("truth_best_truth_kmer_coverage", "0"))
        deltas.append(final - first)
    return deltas


def write_records(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = (
        ["applied_id", "label", "source"]
        + original_fields(rows)
        + TRUTH_FIELDS
        + TRUTH_GAP_FIELDS
    )
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fieldnames})


def original_fields(rows: list[dict[str, str]]) -> list[str]:
    skipped = {"applied_id", "label", "source", *TRUTH_FIELDS, *TRUTH_GAP_FIELDS}
    fields: list[str] = []
    for row in rows:
        for field in row:
            if field not in skipped and field not in fields:
                fields.append(field)
    return fields


def write_applied_fasta(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            seq = row.get("sequence_after", "")
            if not seq:
                continue
            header = [
                row["applied_id"],
                f"label={row['label']}",
                f"record_idx={row.get('record_idx', '')}",
                f"component_id={row.get('component_id', '')}",
                f"step={row.get('step', '')}",
                f"side={row.get('side', '')}",
                f"extension_bases={row.get('extension_bases', '')}",
                f"applied_total_extension_bases={row.get('applied_total_extension_bases', '')}",
                f"applied_is_final_step={row.get('applied_is_final_step', '')}",
                f"novelty_status={row.get('novelty_status', '')}",
                f"raw_status={row.get('raw_status', '')}",
                f"introduced_novel_kmer_fraction={row.get('introduced_novel_kmer_fraction', '')}",
                f"component_introduced_novel_kmer_fraction={row.get('component_introduced_novel_kmer_fraction', '')}",
                f"sequence_after_contained_by_same_component_records={row.get('sequence_after_contained_by_same_component_records', '')}",
                f"sequence_after_terminal_same_component_shared_fraction={row.get('sequence_after_terminal_same_component_shared_fraction', '')}",
                f"extension_same_component_shared_fraction={row.get('extension_same_component_shared_fraction', '')}",
                f"source_bridge_support_sum={row.get('source_bridge_support_sum', '')}",
                f"source_mean_cov={row.get('source_mean_cov', '')}",
                f"missing_truth_side={row.get('missing_truth_side', '')}",
                f"left_truth_gap={row.get('left_truth_gap', '')}",
                f"right_truth_gap={row.get('right_truth_gap', '')}",
            ]
            handle.write(">" + " ".join(header) + "\n")
            for start in range(0, len(seq), 80):
                handle.write(seq[start : start + 80] + "\n")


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


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1].upper()


def safe_id(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", value).strip("_")
    return safe or "readterm"


def sum_int(rows: list[dict[str, str]], field: str) -> int:
    return sum(parse_int(row.get(field, "0")) for row in rows)


def sum_bool(rows: list[dict[str, str]], field: str) -> int:
    return sum(parse_bool(row.get(field, "")) for row in rows)


def float_values(rows: list[dict[str, str]], field: str) -> list[float]:
    values = []
    for row in rows:
        text = row.get(field, "")
        if text == "":
            continue
        values.append(float(text))
    return values


def min_float(rows: list[dict[str, str]], field: str) -> float | None:
    return min_optional(float_values(rows, field))


def median_float(rows: list[dict[str, str]], field: str) -> float | None:
    return median_optional(float_values(rows, field))


def max_float(rows: list[dict[str, str]], field: str) -> float | None:
    return max_optional(float_values(rows, field))


def min_optional(values: list[float]) -> float | None:
    return min(values) if values else None


def median_optional(values: list[float]) -> float | None:
    return statistics.median(values) if values else None


def max_optional(values: list[float]) -> float | None:
    return max(values) if values else None


def parse_int(text: str) -> int:
    if text == "":
        return 0
    return int(float(text))


def parse_float(text: str) -> float:
    if text == "":
        return 0.0
    return float(text)


def parse_bool(text: str) -> bool:
    return text in {"1", "true", "True", "yes", "Y"}


def format_optional_float(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:.6f}"


if __name__ == "__main__":
    raise SystemExit(main())
