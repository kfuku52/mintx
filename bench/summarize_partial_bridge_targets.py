#!/usr/bin/env python3
"""Emit transcript bridge-gap targets from partial per-transcript rows."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


FIELDS = [
    "label",
    "gene_id",
    "transcript",
    "guard_roles",
    "status",
    "length",
    "interval_coverage",
    "kmer_coverage",
    "left_gap_bases",
    "right_gap_bases",
    "largest_gap_bases",
    "hit_count",
    "gap_rank",
    "gap_start",
    "gap_end",
    "gap_bases",
    "left_record",
    "left_start",
    "left_end",
    "left_orientation",
    "right_record",
    "right_start",
    "right_end",
    "right_orientation",
    "bridge_action",
    "bridge_priority_score",
]

SUMMARY_FIELDS = [
    "input_labels",
    "worklist_genes",
    "target_transcripts",
    "rows_read",
    "target_rows",
    "bridge_gaps",
    "same_orientation_bridge_gaps",
    "orientation_conflict_bridge_gaps",
    "reverse_bridge_gaps",
    "safe_bridge_gaps",
    "regression_review_bridge_gaps",
    "calibration_bridge_gaps",
    "min_gap_bases",
    "top_gene",
    "top_transcript",
    "max_gap_bases",
    "top_bridge_action",
]

ROLE_FIELDS = [
    ("safe", "safe_transcripts"),
    ("regression_review", "regression_review_transcripts"),
    ("calibration", "calibration_transcripts"),
]


@dataclass(frozen=True)
class Hit:
    record: str
    start: int
    end: int
    orientation: str


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--per-transcript",
        action="append",
        default=[],
        metavar="LABEL=PATH",
        help="per-transcript TSV, optionally labeled as LABEL=PATH",
    )
    parser.add_argument(
        "--experiment-worklist",
        type=Path,
        help="Cycle experiment worklist TSV with safe/regression transcript sets",
    )
    parser.add_argument(
        "--role-source-targets",
        action="append",
        default=[],
        type=Path,
        help="prior bridge/terminal-target TSV whose transcript guard_roles should be reused",
    )
    parser.add_argument("--gene-id", action="append", default=[])
    parser.add_argument("--transcript", action="append", default=[])
    parser.add_argument("--min-gap-bases", type=int, default=1)
    parser.add_argument(
        "--partial-action",
        action="append",
        default=[],
        help="only keep transcripts with this partial_completion_action; repeatable",
    )
    parser.add_argument("--min-interval-coverage", type=float, default=0.0)
    parser.add_argument("--min-kmer-coverage", type=float, default=0.0)
    parser.add_argument("--full-kmer-only", action="store_true")
    parser.add_argument("--partial-only", action="store_true")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", type=Path)
    args = parser.parse_args()

    targets = load_targets(args)
    rows_read = 0
    target_rows = 0
    out_rows: list[dict[str, str]] = []
    labels: list[str] = []
    for label, path in labeled_paths(args.per_transcript):
        labels.append(label)
        for row in read_tsv(path):
            rows_read += 1
            if not target_matches(row, targets):
                continue
            if not row_passes_filters(row, args):
                continue
            target_rows += 1
            out_rows.extend(bridge_rows(label, row, targets, args.min_gap_bases))

    out_rows.sort(key=bridge_sort_key)
    write_tsv(args.out, out_rows, FIELDS)
    if args.summary_out:
        write_tsv(
            args.summary_out,
            [summary_row(labels, targets, rows_read, target_rows, out_rows, args)],
            SUMMARY_FIELDS,
        )
    return 0


def load_targets(args: argparse.Namespace) -> dict[str, set[str]]:
    targets: dict[str, set[str]] = {
        "genes": set(args.gene_id),
        "transcripts": set(args.transcript),
        "safe": set(),
        "regression_review": set(),
        "calibration": set(),
        "role_overrides": {},
    }
    if args.experiment_worklist:
        for row in read_tsv(args.experiment_worklist):
            gene_id = row.get("gene_id", "")
            if gene_id:
                targets["genes"].add(gene_id)
            for role, field in ROLE_FIELDS:
                values = split_values(row.get(field, ""))
                targets[role].update(values)
                targets["transcripts"].update(values)
    role_overrides: dict[str, set[str]] = {}
    for path in args.role_source_targets:
        for row in read_tsv(path):
            transcript = row.get("transcript", "")
            if not transcript:
                continue
            for role in split_values(row.get("guard_roles", "")):
                if role in {"safe", "regression_review", "calibration"}:
                    role_overrides.setdefault(transcript, set()).add(role)
    targets["role_overrides"] = role_overrides
    return targets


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


def target_matches(row: dict[str, str], targets: dict[str, set[str]]) -> bool:
    transcripts = targets.get("transcripts", set())
    genes = targets.get("genes", set())
    if transcripts:
        return row.get("transcript", "") in transcripts
    if genes:
        return row.get("gene_id", "") in genes
    return not transcripts and not genes


def row_passes_filters(row: dict[str, str], args: argparse.Namespace) -> bool:
    actions = set(args.partial_action)
    if actions and row.get("partial_completion_action", "") not in actions:
        return False
    if parse_float(row.get("interval_coverage", "0")) < args.min_interval_coverage:
        return False
    if parse_float(row.get("kmer_coverage", "0")) < args.min_kmer_coverage:
        return False
    if args.full_kmer_only and row.get("full_kmer", "") not in {"1", "true", "True"}:
        return False
    if args.partial_only and row.get("full_interval", "") in {"1", "true", "True"}:
        return False
    return True


def bridge_rows(
    label: str,
    row: dict[str, str],
    targets: dict[str, set[str]],
    min_gap_bases: int,
) -> list[dict[str, str]]:
    hits = parse_hits(row.get("hits", ""))
    if len(hits) < 2:
        return []
    roles = guard_roles(row.get("transcript", ""), targets)
    gaps: list[dict[str, str]] = []
    gap_rank = 0
    for left, right in zip(hits, hits[1:]):
        gap_bases = right.start - left.end
        if gap_bases < min_gap_bases:
            continue
        gap_rank += 1
        action = bridge_action(left, right)
        gaps.append(
            {
                "label": label,
                "gene_id": row.get("gene_id", ""),
                "transcript": row.get("transcript", ""),
                "guard_roles": roles,
                "status": row.get("status", ""),
                "length": row.get("length", ""),
                "interval_coverage": row.get("interval_coverage", ""),
                "kmer_coverage": row.get("kmer_coverage", ""),
                "left_gap_bases": row.get("left_gap_bases", ""),
                "right_gap_bases": row.get("right_gap_bases", ""),
                "largest_gap_bases": row.get("largest_gap_bases", ""),
                "hit_count": str(len(hits)),
                "gap_rank": str(gap_rank),
                "gap_start": str(left.end),
                "gap_end": str(right.start),
                "gap_bases": str(gap_bases),
                "left_record": left.record,
                "left_start": str(left.start),
                "left_end": str(left.end),
                "left_orientation": left.orientation,
                "right_record": right.record,
                "right_start": str(right.start),
                "right_end": str(right.end),
                "right_orientation": right.orientation,
                "bridge_action": action,
                "bridge_priority_score": priority_score(row, gap_bases, roles, action),
            }
        )
    return gaps


def parse_hits(raw: str) -> list[Hit]:
    hits = []
    for part in raw.split(";"):
        if not part:
            continue
        fields = part.rsplit(":", 2)
        if len(fields) != 3:
            continue
        record, span, orientation = fields
        if "-" not in span:
            continue
        start, end = span.split("-", 1)
        try:
            hits.append(Hit(record, int(start), int(end), orientation))
        except ValueError:
            continue
    return sorted(hits, key=lambda hit: (hit.start, hit.end, hit.record, hit.orientation))


def guard_roles(transcript: str, targets: dict[str, set[str]]) -> str:
    role_overrides = targets.get("role_overrides", {})
    if isinstance(role_overrides, dict) and transcript in role_overrides:
        return ";".join(role for role, _field in ROLE_FIELDS if role in role_overrides[transcript])
    roles = [role for role, _field in ROLE_FIELDS if transcript in targets.get(role, set())]
    return ";".join(roles)


def bridge_action(left: Hit, right: Hit) -> str:
    if left.orientation != right.orientation:
        return "bridge_internal_gap_orientation_conflict"
    if left.orientation != "+":
        return "bridge_internal_gap_reverse"
    return "bridge_internal_gap"


def priority_score(
    row: dict[str, str],
    gap_bases: int,
    roles: str,
    action: str,
) -> str:
    coverage = parse_float(row.get("interval_coverage", "0"))
    kmer = parse_float(row.get("kmer_coverage", "0"))
    role_bonus = 100.0 if "safe" in roles.split(";") else 0.0
    action_penalty = 0.0 if action == "bridge_internal_gap" else 25.0
    score = (
        role_bonus
        + coverage * 100.0
        + kmer * 25.0
        - gap_bases / 100.0
        - action_penalty
    )
    return f"{score:.6f}"


def summary_row(
    labels: list[str],
    targets: dict[str, set[str]],
    rows_read: int,
    target_rows: int,
    out_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    top = out_rows[0] if out_rows else {}
    return {
        "input_labels": ";".join(labels),
        "worklist_genes": ";".join(sorted(targets.get("genes", set()))),
        "target_transcripts": ";".join(sorted(targets.get("transcripts", set()))),
        "rows_read": str(rows_read),
        "target_rows": str(target_rows),
        "bridge_gaps": str(len(out_rows)),
        "same_orientation_bridge_gaps": str(count_action(out_rows, "bridge_internal_gap")),
        "orientation_conflict_bridge_gaps": str(
            count_action(out_rows, "bridge_internal_gap_orientation_conflict")
        ),
        "reverse_bridge_gaps": str(count_action(out_rows, "bridge_internal_gap_reverse")),
        "safe_bridge_gaps": str(count_role(out_rows, "safe")),
        "regression_review_bridge_gaps": str(count_role(out_rows, "regression_review")),
        "calibration_bridge_gaps": str(count_role(out_rows, "calibration")),
        "min_gap_bases": str(args.min_gap_bases),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "max_gap_bases": str(
            max((parse_int(row.get("gap_bases", "0")) for row in out_rows), default=0)
        ),
        "top_bridge_action": top.get("bridge_action", ""),
    }


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def count_action(rows: list[dict[str, str]], action: str) -> int:
    return sum(row.get("bridge_action", "") == action for row in rows)


def bridge_sort_key(row: dict[str, str]) -> tuple[float, int, str, str, str]:
    return (
        -parse_float(row.get("bridge_priority_score", "0")),
        parse_int(row.get("gap_bases", "0")),
        row.get("gene_id", ""),
        row.get("transcript", ""),
        row.get("label", ""),
    )


def split_values(raw: str) -> set[str]:
    return {part for part in raw.split(";") if part}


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


if __name__ == "__main__":
    raise SystemExit(main())
