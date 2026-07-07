#!/usr/bin/env python3
"""Summarize read-terminal candidates against partial transcript targets."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


SUMMARY_FIELDS = [
    "partial_class",
    "partial_action",
    "missing_side",
    "expected_sides",
    "target_transcripts",
    "targets_with_candidates",
    "targets_with_expected_side_candidates",
    "targets_with_expected_side_accepted",
    "targets_with_expected_side_replay_candidates",
    "candidate_rows",
    "expected_side_candidate_rows",
    "expected_side_accepted_rows",
    "expected_side_support_rejected_rows",
    "expected_side_replay_candidate_rows",
    "expected_side_replay_extension_candidate_rows",
    "expected_side_replay_post_apply_contained_rows",
    "max_expected_side_extension_bases",
    "max_replay_candidate_extension_bases",
    "max_replay_extension_candidate_added_bases",
    "max_replay_post_apply_source_overhang_bases",
    "max_replay_post_apply_overhang_truth_kmer_fraction",
    "min_replay_post_apply_truth_left_gap_bases",
    "min_replay_post_apply_truth_right_gap_bases",
]

DETAIL_FIELDS = [
    "transcript",
    "partial_class",
    "partial_action",
    "missing_side",
    "expected_sides",
    "interval_coverage",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "candidate_rows",
    "expected_side_candidate_rows",
    "expected_side_accepted_rows",
    "expected_side_support_rejected_rows",
    "expected_side_replay_candidate_rows",
    "expected_side_replay_extension_candidate_rows",
    "expected_side_replay_post_apply_contained_rows",
    "max_expected_side_extension_bases",
    "max_replay_candidate_extension_bases",
    "max_replay_extension_candidate_added_bases",
    "max_replay_post_apply_source_overhang_bases",
    "max_replay_post_apply_overhang_truth_kmer_fraction",
    "min_replay_post_apply_truth_left_gap_bases",
    "min_replay_post_apply_truth_right_gap_bases",
    "best_expected_side_status",
    "best_expected_side_candidate_id",
    "best_expected_side_truth_kmer_coverage",
    "replay_candidate_relation_counts",
    "best_replay_extension_candidate_id",
    "best_replay_extension_candidate_added_bases",
]

REPLAY_FIELDS = [
    "transcript",
    "partial_class",
    "partial_action",
    "missing_side",
    "right_gap_bases",
    "candidate_id",
    "record_idx",
    "record_path",
    "component_id",
    "side",
    "status",
    "compatible_support",
    "trimmed_extension_bases",
    "extension_bases",
    "truth_class",
    "truth_status",
    "truth_best_truth_kmer_coverage",
    "truth_kmer_precision",
    "source_mean_cov",
    "source_bridge_support_sum",
    "candidate_max_same_component_shared_fraction",
    "candidate_terminal_same_component_shared_fraction",
    "replay_candidate_sequence_relation",
    "replay_candidate_sequence_added_bases",
    "replay_candidate_source_overhang_bases",
    "replay_candidate_source_overhang_truth_kmer_fraction",
    "replay_source_truth_left_gap_bases",
    "replay_source_truth_right_gap_bases",
    "replay_source_truth_kmer_span_bases",
    "replay_source_resolution",
    "replay_resolved_record_idx",
    "recommendation_reason",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--per-transcript", required=True, type=Path)
    parser.add_argument("--candidate-records", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--details-out", type=Path)
    parser.add_argument("--replay-candidates-out", type=Path)
    parser.add_argument("--component-fasta", type=Path)
    parser.add_argument("--resolve-record-idx-by-path", action="store_true")
    parser.add_argument("--truth-fasta", type=Path)
    parser.add_argument("-k", "--kmer-size", type=int, default=31)
    parser.add_argument(
        "--include-post-apply-contained",
        action="store_true",
        help=(
            "include support-rejected rows whose candidate is already contained "
            "by the resolved source path; this benchmarks source-copy promotion "
            "rather than direct candidate extension"
        ),
    )
    args = parser.parse_args()

    targets = read_partial_targets(args.per_transcript)
    candidates = read_candidate_records(args.candidate_records)
    if args.component_fasta is not None:
        annotate_candidate_replay_relations(
            candidates,
            args.component_fasta,
            args.resolve_record_idx_by_path,
            read_fasta_map(args.truth_fasta) if args.truth_fasta is not None else {},
            args.kmer_size,
        )
    details = [summarize_target(target, candidates.get(target["transcript"], [])) for target in targets]
    summary = summarize_details(details)
    write_tsv(args.out, SUMMARY_FIELDS, summary)
    if args.details_out is not None:
        write_tsv(args.details_out, DETAIL_FIELDS, details)
    if args.replay_candidates_out is not None:
        replay_rows = collect_replay_candidates(
            targets,
            candidates,
            include_post_apply_contained=args.include_post_apply_contained,
        )
        write_tsv(args.replay_candidates_out, REPLAY_FIELDS, replay_rows)
    return 0


def read_partial_targets(path: Path) -> list[dict[str, str]]:
    targets: list[dict[str, str]] = []
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("partial_completion_class") in {
                "high_partial",
                "mid_partial",
                "low_partial",
            }:
                targets.append(row)
    return targets


def read_candidate_records(path: Path) -> dict[str, list[dict[str, str]]]:
    by_transcript: dict[str, list[dict[str, str]]] = defaultdict(list)
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            transcript = row.get("truth_best_truth_kmer_transcript", "")
            if transcript:
                by_transcript[transcript].append(row)
    return by_transcript


def summarize_target(target: dict[str, str], rows: list[dict[str, str]]) -> dict[str, str]:
    expected = expected_sides(target.get("partial_missing_side", ""))
    expected_rows = [row for row in rows if row.get("side") in expected]
    accepted = [row for row in expected_rows if row.get("status") == "accepted"]
    support_rejected = [row for row in expected_rows if row.get("status") == "support_rejected"]
    raw_replay_rows = replay_candidate_rows(
        target,
        expected_rows,
        require_replay_extension_relation=False,
    )
    replay_rows = [
        row for row in raw_replay_rows if is_replay_candidate_relation_allowed(row)
    ]
    replay_extension_rows = [row for row in replay_rows if is_replay_extension_candidate(row)]
    post_apply_contained_rows = [
        row for row in raw_replay_rows if is_post_apply_contained_candidate(row)
    ]
    best = best_expected_candidate(expected_rows)
    best_replay_extension = best_replay_extension_candidate(replay_extension_rows)
    max_extension = max((parse_int(row.get("trimmed_extension_bases", "0")) for row in expected_rows), default=0)
    max_replay_extension = max((parse_int(row.get("trimmed_extension_bases", "0")) for row in replay_rows), default=0)
    max_replay_added = max((parse_int(row.get("replay_candidate_sequence_added_bases", "0")) for row in replay_extension_rows), default=0)
    max_post_apply_overhang = max(
        (
            parse_int(row.get("replay_candidate_source_overhang_bases", "0"))
            for row in post_apply_contained_rows
        ),
        default=0,
    )
    max_post_apply_truth_kmer_fraction = max(
        (
            parse_float(
                row.get("replay_candidate_source_overhang_truth_kmer_fraction", "0")
            )
            for row in post_apply_contained_rows
        ),
        default=0.0,
    )
    post_apply_left_gaps = [
        parse_int(row.get("replay_source_truth_left_gap_bases", "0"))
        for row in post_apply_contained_rows
        if row.get("replay_source_truth_left_gap_bases", "")
    ]
    post_apply_right_gaps = [
        parse_int(row.get("replay_source_truth_right_gap_bases", "0"))
        for row in post_apply_contained_rows
        if row.get("replay_source_truth_right_gap_bases", "")
    ]
    return {
        "transcript": target.get("transcript", ""),
        "partial_class": target.get("partial_completion_class", ""),
        "partial_action": target.get("partial_completion_action", ""),
        "missing_side": target.get("partial_missing_side", ""),
        "expected_sides": ",".join(expected),
        "interval_coverage": target.get("interval_coverage", ""),
        "left_gap_bases": target.get("left_gap_bases", ""),
        "right_gap_bases": target.get("right_gap_bases", ""),
        "largest_gap_bases": target.get("largest_gap_bases", ""),
        "candidate_rows": str(len(rows)),
        "expected_side_candidate_rows": str(len(expected_rows)),
        "expected_side_accepted_rows": str(len(accepted)),
        "expected_side_support_rejected_rows": str(len(support_rejected)),
        "expected_side_replay_candidate_rows": str(len(replay_rows)),
        "expected_side_replay_extension_candidate_rows": str(len(replay_extension_rows)),
        "expected_side_replay_post_apply_contained_rows": str(
            len(post_apply_contained_rows)
        ),
        "max_expected_side_extension_bases": str(max_extension),
        "max_replay_candidate_extension_bases": str(max_replay_extension),
        "max_replay_extension_candidate_added_bases": str(max_replay_added),
        "max_replay_post_apply_source_overhang_bases": str(max_post_apply_overhang),
        "max_replay_post_apply_overhang_truth_kmer_fraction": format_float(
            max_post_apply_truth_kmer_fraction
        ),
        "min_replay_post_apply_truth_left_gap_bases": str(
            min(post_apply_left_gaps) if post_apply_left_gaps else 0
        ),
        "min_replay_post_apply_truth_right_gap_bases": str(
            min(post_apply_right_gaps) if post_apply_right_gaps else 0
        ),
        "best_expected_side_status": best.get("status", ""),
        "best_expected_side_candidate_id": best.get("candidate_id", ""),
        "best_expected_side_truth_kmer_coverage": best.get("truth_best_truth_kmer_coverage", ""),
        "replay_candidate_relation_counts": format_counts(
            Counter(row.get("replay_candidate_sequence_relation", "") for row in raw_replay_rows)
        ),
        "best_replay_extension_candidate_id": best_replay_extension.get("candidate_id", ""),
        "best_replay_extension_candidate_added_bases": best_replay_extension.get(
            "replay_candidate_sequence_added_bases", ""
        ),
    }


def expected_sides(missing_side: str) -> list[str]:
    if missing_side == "left":
        return ["prefix"]
    if missing_side == "right":
        return ["suffix"]
    if missing_side in {"both", "mixed"}:
        return ["prefix", "suffix"]
    return []


def best_expected_candidate(rows: list[dict[str, str]]) -> dict[str, str]:
    if not rows:
        return {}
    return max(
        rows,
        key=lambda row: (
            row.get("status") == "accepted",
            parse_int(row.get("trimmed_extension_bases", "0")),
            parse_float(row.get("truth_best_truth_kmer_coverage", "0")),
        ),
    )


def best_replay_extension_candidate(rows: list[dict[str, str]]) -> dict[str, str]:
    if not rows:
        return {}
    return max(
        rows,
        key=lambda row: (
            parse_int(row.get("replay_candidate_sequence_added_bases", "0")),
            parse_int(row.get("trimmed_extension_bases", "0")),
            parse_float(row.get("truth_best_truth_kmer_coverage", "0")),
        ),
    )


def replay_candidate_rows(
    target: dict[str, str],
    expected_rows: list[dict[str, str]],
    require_replay_extension_relation: bool = True,
) -> list[dict[str, str]]:
    return [
        row
        for row in expected_rows
        if is_high_partial_right_support_rejected_suffix_candidate(target, row)
        and (
            not require_replay_extension_relation
            or is_replay_candidate_relation_allowed(row)
        )
    ]


def is_high_partial_right_support_rejected_suffix_candidate(
    target: dict[str, str],
    row: dict[str, str],
) -> bool:
    if target.get("partial_completion_class") != "high_partial":
        return False
    if target.get("partial_completion_action") != "extend_right":
        return False
    if target.get("partial_missing_side") != "right":
        return False
    if row.get("side") != "suffix" or row.get("status") != "support_rejected":
        return False
    if parse_int(row.get("trimmed_extension_bases", "0")) <= 0:
        return False
    if row.get("truth_class") and row.get("truth_class") != "truth_supported":
        return False
    if parse_int(row.get("truth_novel_kmers", "0")) > 0:
        return False
    right_gap = parse_int(target.get("right_gap_bases", "0"))
    if right_gap > 0 and parse_int(row.get("trimmed_extension_bases", "0")) > right_gap:
        return False
    return True


def is_replay_candidate_relation_allowed(row: dict[str, str]) -> bool:
    if "replay_candidate_sequence_relation" not in row:
        return True
    return is_replay_extension_candidate(row)


def is_replay_extension_candidate(row: dict[str, str]) -> bool:
    relation = row.get("replay_candidate_sequence_relation", "")
    side = row.get("side", "")
    if parse_int(row.get("replay_candidate_sequence_added_bases", "0")) <= 0:
        return False
    return (side == "prefix" and relation == "prefix_added") or (
        side == "suffix" and relation == "suffix_added"
    )


def is_post_apply_contained_candidate(row: dict[str, str]) -> bool:
    return (
        row.get("replay_candidate_sequence_relation", "")
        == "candidate_contained_by_source"
        and parse_int(row.get("replay_candidate_source_overhang_bases", "0")) > 0
    )


def annotate_candidate_replay_relations(
    candidates: dict[str, list[dict[str, str]]],
    component_fasta: Path,
    resolve_by_path: bool,
    truth_sequences: dict[str, str],
    k: int,
) -> None:
    records = read_fasta_records(component_fasta)
    path_index = component_record_path_index(records)
    for rows in candidates.values():
        for row in rows:
            resolved_idx, source_resolution = resolve_component_record_idx(
                row,
                path_index,
                resolve_by_path,
            )
            (
                relation,
                added_bases,
                source_overhang_bases,
                source_overhang_sequence,
            ) = candidate_sequence_relation(
                row,
                records,
                resolved_idx,
            )
            row["replay_candidate_sequence_relation"] = relation
            row["replay_candidate_sequence_added_bases"] = added_bases
            row["replay_candidate_source_overhang_bases"] = source_overhang_bases
            row["replay_candidate_source_overhang_truth_kmer_fraction"] = format_float(
                sequence_kmer_fraction(
                    source_overhang_sequence,
                    truth_sequences.get(
                        row.get("truth_best_truth_kmer_transcript", ""), ""
                    ),
                    k,
                )
            )
            truth_seq = truth_sequences.get(
                row.get("truth_best_truth_kmer_transcript", ""), ""
            )
            interval = sequence_truth_kmer_interval(records[resolved_idx][2], truth_seq, k)
            row["replay_source_truth_left_gap_bases"] = str(interval[0])
            row["replay_source_truth_right_gap_bases"] = str(interval[1])
            row["replay_source_truth_kmer_span_bases"] = str(interval[2])
            row["replay_source_resolution"] = source_resolution
            row["replay_resolved_record_idx"] = str(resolved_idx)


def read_fasta_records(path: Path) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    header = ""
    parts: list[str] = []

    def finish_record() -> None:
        nonlocal header, parts
        if not header:
            return
        name = header.split()[0] if header.split() else header
        records.append((name, header, "".join(parts).upper()))
        header = ""
        parts = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish_record()
                header = line[1:]
            else:
                parts.append(line)
    finish_record()
    return records


def read_fasta_map(path: Path) -> dict[str, str]:
    return {name: seq for name, _header, seq in read_fasta_records(path)}


def component_record_path_index(
    records: list[tuple[str, str, str]]
) -> tuple[dict[str, int], set[str], dict[str, int], set[str]]:
    exact_positions: dict[str, list[int]] = defaultdict(list)
    normalized_positions: dict[str, list[int]] = defaultdict(list)
    for idx, (_name, header, _seq) in enumerate(records):
        record_path = component_record_path_from_header(header)
        if not record_path:
            continue
        exact_positions[record_path].append(idx)
        normalized = normalize_component_record_path(record_path)
        if normalized:
            normalized_positions[normalized].append(idx)
    exact = {
        record_path: positions[0]
        for record_path, positions in exact_positions.items()
        if len(positions) == 1
    }
    exact_ambiguous = {
        record_path for record_path, positions in exact_positions.items() if len(positions) > 1
    }
    normalized = {
        record_path: positions[0]
        for record_path, positions in normalized_positions.items()
        if len(positions) == 1
    }
    normalized_ambiguous = {
        record_path
        for record_path, positions in normalized_positions.items()
        if len(positions) > 1
    }
    return exact, exact_ambiguous, normalized, normalized_ambiguous


def component_record_path_from_header(header: str) -> str:
    match = re.search(r"(?:^|\s)path=([^\s]+)", header)
    return match.group(1) if match else ""


def normalize_component_record_path(record_path: str) -> str:
    return record_path.strip().split("|", 1)[0]


def resolve_component_record_idx(
    row: dict[str, str],
    path_index: tuple[dict[str, int], set[str], dict[str, int], set[str]],
    resolve_by_path: bool,
) -> tuple[int, str]:
    original_idx = parse_int(row.get("record_idx", "-1"))
    if resolve_by_path:
        exact, exact_ambiguous, normalized, normalized_ambiguous = path_index
        row_path = row.get("record_path", "").strip()
        if row_path:
            if row_path in exact_ambiguous:
                return original_idx, "path_ambiguous"
            if row_path in exact:
                return exact[row_path], "path_exact"
            normalized_path = normalize_component_record_path(row_path)
            if normalized_path in normalized_ambiguous:
                return original_idx, "path_normalized_ambiguous"
            if normalized_path in normalized:
                return normalized[normalized_path], "path_normalized"
            return original_idx, "path_missing"
    return original_idx, "record_idx"


def candidate_sequence_relation(
    row: dict[str, str],
    records: list[tuple[str, str, str]],
    record_idx: int,
) -> tuple[str, str, str, str]:
    if record_idx < 0 or record_idx >= len(records):
        return "record_idx_invalid", "", "", ""
    source = records[record_idx][2].upper()
    candidate_sequence = row.get("candidate_sequence", "").upper()
    side = row.get("side", "")
    if side == "prefix" and candidate_sequence.endswith(source):
        return "prefix_added", str(len(candidate_sequence) - len(source)), "0", ""
    if side == "suffix" and candidate_sequence.startswith(source):
        return "suffix_added", str(len(candidate_sequence) - len(source)), "0", ""
    if candidate_sequence.startswith(source):
        return "starts_with_source", str(len(candidate_sequence) - len(source)), "0", ""
    if candidate_sequence.endswith(source):
        return "ends_with_source", str(len(candidate_sequence) - len(source)), "0", ""
    if source and source in candidate_sequence:
        return "contains_source_internal", "", "0", ""
    if candidate_sequence and candidate_sequence in source:
        pos = source.find(candidate_sequence)
        if side == "prefix":
            overhang = pos
            overhang_sequence = source[:pos]
        elif side == "suffix":
            overhang = len(source) - pos - len(candidate_sequence)
            overhang_sequence = source[pos + len(candidate_sequence) :]
        else:
            left_overhang = pos
            right_overhang = len(source) - pos - len(candidate_sequence)
            if left_overhang >= right_overhang:
                overhang = left_overhang
                overhang_sequence = source[:pos]
            else:
                overhang = right_overhang
                overhang_sequence = source[pos + len(candidate_sequence) :]
        return "candidate_contained_by_source", "", str(max(0, overhang)), overhang_sequence
    return "no_source_subsequence", "", "0", ""


def sequence_kmer_fraction(query: str, target: str, k: int) -> float:
    if not query or not target or k <= 0 or len(query) < k:
        return 0.0
    total = len(query) - k + 1
    if total <= 0:
        return 0.0
    target_kmers = {target[idx : idx + k] for idx in range(0, len(target) - k + 1)}
    if not target_kmers:
        return 0.0
    hits = sum(
        1 for idx in range(0, total) if query[idx : idx + k] in target_kmers
    )
    return hits / total


def sequence_truth_kmer_interval(query: str, target: str, k: int) -> tuple[int, int, int]:
    if not query or not target or k <= 0 or len(query) < k or len(target) < k:
        return 0, 0, 0
    target_positions: dict[str, list[int]] = defaultdict(list)
    for idx in range(0, len(target) - k + 1):
        target_positions[target[idx : idx + k]].append(idx)
    hit_positions: list[int] = []
    for idx in range(0, len(query) - k + 1):
        hit_positions.extend(target_positions.get(query[idx : idx + k], []))
    if not hit_positions:
        return len(target), len(target), 0
    left = min(hit_positions)
    right = max(hit_positions) + k
    return left, max(0, len(target) - right), max(0, right - left)


def collect_replay_candidates(
    targets: list[dict[str, str]],
    candidates: dict[str, list[dict[str, str]]],
    include_post_apply_contained: bool = False,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for target in targets:
        expected = expected_sides(target.get("partial_missing_side", ""))
        expected_rows = [row for row in candidates.get(target["transcript"], []) if row.get("side") in expected]
        replay_rows = replay_candidate_rows(
            target,
            expected_rows,
            require_replay_extension_relation=not include_post_apply_contained,
        )
        if include_post_apply_contained:
            replay_rows = [
                row
                for row in replay_rows
                if is_replay_candidate_relation_allowed(row)
                or is_post_apply_contained_candidate(row)
            ]
        for row in replay_rows:
            rows.append(replay_output_row(target, row))
    rows.sort(
        key=lambda row: (
            row["transcript"],
            -parse_int(row["trimmed_extension_bases"]),
            row["candidate_id"],
        )
    )
    return rows


def replay_output_row(target: dict[str, str], row: dict[str, str]) -> dict[str, str]:
    return {
        "transcript": target.get("transcript", ""),
        "partial_class": target.get("partial_completion_class", ""),
        "partial_action": target.get("partial_completion_action", ""),
        "missing_side": target.get("partial_missing_side", ""),
        "right_gap_bases": target.get("right_gap_bases", ""),
        "candidate_id": row.get("candidate_id", ""),
        "record_idx": row.get("record_idx", ""),
        "record_path": row.get("record_path", ""),
        "component_id": row.get("component_id", ""),
        "side": row.get("side", ""),
        "status": row.get("status", ""),
        "compatible_support": row.get("compatible_support", ""),
        "trimmed_extension_bases": row.get("trimmed_extension_bases", ""),
        "extension_bases": row.get("extension_bases", ""),
        "truth_class": row.get("truth_class", ""),
        "truth_status": row.get("truth_status", ""),
        "truth_best_truth_kmer_coverage": row.get("truth_best_truth_kmer_coverage", ""),
        "truth_kmer_precision": row.get("truth_kmer_precision", ""),
        "source_mean_cov": row.get("source_mean_cov", ""),
        "source_bridge_support_sum": row.get("source_bridge_support_sum", ""),
        "candidate_max_same_component_shared_fraction": row.get(
            "candidate_max_same_component_shared_fraction", ""
        ),
        "candidate_terminal_same_component_shared_fraction": row.get(
            "candidate_terminal_same_component_shared_fraction", ""
        ),
        "replay_candidate_sequence_relation": row.get(
            "replay_candidate_sequence_relation", ""
        ),
        "replay_candidate_sequence_added_bases": row.get(
            "replay_candidate_sequence_added_bases", ""
        ),
        "replay_candidate_source_overhang_bases": row.get(
            "replay_candidate_source_overhang_bases", ""
        ),
        "replay_candidate_source_overhang_truth_kmer_fraction": row.get(
            "replay_candidate_source_overhang_truth_kmer_fraction", ""
        ),
        "replay_source_truth_left_gap_bases": row.get(
            "replay_source_truth_left_gap_bases", ""
        ),
        "replay_source_truth_right_gap_bases": row.get(
            "replay_source_truth_right_gap_bases", ""
        ),
        "replay_source_truth_kmer_span_bases": row.get(
            "replay_source_truth_kmer_span_bases", ""
        ),
        "replay_source_resolution": row.get("replay_source_resolution", ""),
        "replay_resolved_record_idx": row.get("replay_resolved_record_idx", ""),
        "recommendation_reason": "high_partial_right_support_rejected_suffix",
    }


def summarize_details(details: list[dict[str, str]]) -> list[dict[str, str]]:
    grouped: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in details:
        key = (
            row["partial_class"],
            row["partial_action"],
            row["missing_side"],
            row["expected_sides"],
        )
        grouped[key].append(row)
    summary = []
    for key, rows in sorted(grouped.items()):
        partial_class, action, missing_side, expected = key
        summary.append(
            {
                "partial_class": partial_class,
                "partial_action": action,
                "missing_side": missing_side,
                "expected_sides": expected,
                "target_transcripts": str(len(rows)),
                "targets_with_candidates": str(sum(parse_int(r["candidate_rows"]) > 0 for r in rows)),
                "targets_with_expected_side_candidates": str(
                    sum(parse_int(r["expected_side_candidate_rows"]) > 0 for r in rows)
                ),
                "targets_with_expected_side_accepted": str(
                    sum(parse_int(r["expected_side_accepted_rows"]) > 0 for r in rows)
                ),
                "targets_with_expected_side_replay_candidates": str(
                    sum(parse_int(r["expected_side_replay_candidate_rows"]) > 0 for r in rows)
                ),
                "candidate_rows": str(sum(parse_int(r["candidate_rows"]) for r in rows)),
                "expected_side_candidate_rows": str(
                    sum(parse_int(r["expected_side_candidate_rows"]) for r in rows)
                ),
                "expected_side_accepted_rows": str(
                    sum(parse_int(r["expected_side_accepted_rows"]) for r in rows)
                ),
                "expected_side_support_rejected_rows": str(
                    sum(parse_int(r["expected_side_support_rejected_rows"]) for r in rows)
                ),
                "expected_side_replay_candidate_rows": str(
                    sum(parse_int(r["expected_side_replay_candidate_rows"]) for r in rows)
                ),
                "expected_side_replay_extension_candidate_rows": str(
                    sum(
                        parse_int(r["expected_side_replay_extension_candidate_rows"])
                        for r in rows
                    )
                ),
                "expected_side_replay_post_apply_contained_rows": str(
                    sum(
                        parse_int(r["expected_side_replay_post_apply_contained_rows"])
                        for r in rows
                    )
                ),
                "max_expected_side_extension_bases": str(
                    max((parse_int(r["max_expected_side_extension_bases"]) for r in rows), default=0)
                ),
                "max_replay_candidate_extension_bases": str(
                    max((parse_int(r["max_replay_candidate_extension_bases"]) for r in rows), default=0)
                ),
                "max_replay_extension_candidate_added_bases": str(
                    max(
                        (
                            parse_int(r["max_replay_extension_candidate_added_bases"])
                            for r in rows
                        ),
                        default=0,
                    )
                ),
                "max_replay_post_apply_source_overhang_bases": str(
                    max(
                        (
                            parse_int(r["max_replay_post_apply_source_overhang_bases"])
                            for r in rows
                        ),
                        default=0,
                    )
                ),
                "max_replay_post_apply_overhang_truth_kmer_fraction": format_float(
                    max(
                        (
                            parse_float(
                                r[
                                    "max_replay_post_apply_overhang_truth_kmer_fraction"
                                ]
                            )
                            for r in rows
                        ),
                        default=0.0,
                    )
                ),
                "min_replay_post_apply_truth_left_gap_bases": str(
                    min(
                        (
                            parse_int(r["min_replay_post_apply_truth_left_gap_bases"])
                            for r in rows
                            if r.get("min_replay_post_apply_truth_left_gap_bases", "")
                        ),
                        default=0,
                    )
                ),
                "min_replay_post_apply_truth_right_gap_bases": str(
                    min(
                        (
                            parse_int(r["min_replay_post_apply_truth_right_gap_bases"])
                            for r in rows
                            if r.get("min_replay_post_apply_truth_right_gap_bases", "")
                        ),
                        default=0,
                    )
                ),
            }
        )
    return summary


def parse_int(value: str) -> int:
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return 0


def parse_float(value: str) -> float:
    try:
        return float(value)
    except (TypeError, ValueError):
        return 0.0


def format_counts(counts: Counter[str]) -> str:
    return ";".join(f"{key}:{counts[key]}" for key in sorted(counts) if key)


def format_float(value: float) -> str:
    return f"{value:.6f}"


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
