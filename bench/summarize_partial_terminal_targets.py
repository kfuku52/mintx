#!/usr/bin/env python3
"""Emit terminal extension targets from per-transcript rows."""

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
    "terminal_side",
    "gap_start",
    "gap_end",
    "gap_bases",
    "terminal_record",
    "record_start",
    "record_end",
    "record_orientation",
    "terminal_action",
    "terminal_priority_score",
]

SUMMARY_FIELDS = [
    "input_labels",
    "worklist_genes",
    "target_transcripts",
    "status_filters",
    "near_full_partial_only",
    "min_interval_coverage",
    "max_terminal_gap_bases",
    "max_internal_gap_bases",
    "rows_read",
    "target_rows",
    "partial_status_target_rows",
    "full_status_target_rows",
    "other_status_target_rows",
    "terminal_targets",
    "partial_status_terminal_targets",
    "full_status_terminal_targets",
    "other_status_terminal_targets",
    "left_terminal_targets",
    "right_terminal_targets",
    "safe_terminal_targets",
    "regression_review_terminal_targets",
    "calibration_terminal_targets",
    "full_status_terminal_gap_bases",
    "min_gap_bases",
    "top_gene",
    "top_transcript",
    "top_terminal_side",
    "top_gap_bases",
    "top_terminal_action",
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
        help="experiment worklist TSV with safe/regression transcript sets",
    )
    parser.add_argument(
        "--role-source-targets",
        action="append",
        default=[],
        type=Path,
        help="prior terminal-target TSV whose transcript guard_roles should be reused",
    )
    parser.add_argument("--gene-id", action="append", default=[])
    parser.add_argument("--transcript", action="append", default=[])
    parser.add_argument(
        "--status",
        action="append",
        default=[],
        help="restrict rows by per-transcript status, e.g. full or partial",
    )
    parser.add_argument(
        "--near-full-partial-only",
        action="store_true",
        help="restrict target rows to partial transcripts passing the near-full coverage/gap filters",
    )
    parser.add_argument(
        "--min-interval-coverage",
        type=float,
        default=0.0,
        help="minimum interval_coverage required for target rows",
    )
    parser.add_argument(
        "--max-terminal-gap-bases",
        type=int,
        default=0,
        help="maximum larger terminal gap size for target rows; 0 disables this filter",
    )
    parser.add_argument(
        "--max-internal-gap-bases",
        type=int,
        default=0,
        help="maximum inferred internal uncovered bases for target rows; 0 disables this filter",
    )
    parser.add_argument("--min-gap-bases", type=int, default=1)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", type=Path)
    args = parser.parse_args()

    targets = load_targets(args)
    rows_read = 0
    target_rows: list[dict[str, str]] = []
    out_rows: list[dict[str, str]] = []
    labels: list[str] = []
    for label, path in labeled_paths(args.per_transcript):
        labels.append(label)
        for row in read_tsv(path):
            rows_read += 1
            if not target_matches(row, targets, args):
                continue
            target_rows.append(row)
            out_rows.extend(terminal_rows(label, row, targets, args.min_gap_bases))

    out_rows.sort(key=terminal_sort_key)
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


def target_matches(
    row: dict[str, str],
    targets: dict[str, set[str]],
    args: argparse.Namespace,
) -> bool:
    if args.status and row.get("status", "") not in set(args.status):
        return False
    if args.near_full_partial_only and row.get("status", "") != "partial":
        return False
    if parse_float(row.get("interval_coverage", "0")) < args.min_interval_coverage:
        return False
    terminal_gap = max(
        parse_int(row.get("left_gap_bases", "0")),
        parse_int(row.get("right_gap_bases", "0")),
    )
    if args.max_terminal_gap_bases > 0 and terminal_gap > args.max_terminal_gap_bases:
        return False
    internal_gap = max(0, parse_int(row.get("uncovered_bases", "0")) - terminal_gap_sum(row))
    if args.max_internal_gap_bases > 0 and internal_gap > args.max_internal_gap_bases:
        return False
    transcripts = targets.get("transcripts", set())
    genes = targets.get("genes", set())
    if transcripts:
        return row.get("transcript", "") in transcripts
    if genes:
        return row.get("gene_id", "") in genes
    return not transcripts and not genes


def terminal_gap_sum(row: dict[str, str]) -> int:
    return parse_int(row.get("left_gap_bases", "0")) + parse_int(row.get("right_gap_bases", "0"))


def terminal_rows(
    label: str,
    row: dict[str, str],
    targets: dict[str, set[str]],
    min_gap_bases: int,
) -> list[dict[str, str]]:
    hits = parse_hits(row.get("hits", ""))
    if not hits:
        return []
    roles = guard_roles(row.get("transcript", ""), targets)
    out: list[dict[str, str]] = []
    left_gap = parse_int(row.get("left_gap_bases", "0"))
    right_gap = parse_int(row.get("right_gap_bases", "0"))
    length = parse_int(row.get("length", "0"))
    first = hits[0]
    last = hits[-1]
    if left_gap >= min_gap_bases:
        out.append(
            terminal_row(
                label,
                row,
                roles,
                hits,
                "left",
                1,
                first.start,
                left_gap,
                first,
            )
        )
    if right_gap >= min_gap_bases:
        out.append(
            terminal_row(
                label,
                row,
                roles,
                hits,
                "right",
                last.end,
                length,
                right_gap,
                last,
            )
        )
    return out


def terminal_row(
    label: str,
    row: dict[str, str],
    roles: str,
    hits: list[Hit],
    side: str,
    gap_start: int,
    gap_end: int,
    gap_bases: int,
    hit: Hit,
) -> dict[str, str]:
    action = terminal_action(side, hit)
    return {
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
        "terminal_side": side,
        "gap_start": str(gap_start),
        "gap_end": str(gap_end),
        "gap_bases": str(gap_bases),
        "terminal_record": hit.record,
        "record_start": str(hit.start),
        "record_end": str(hit.end),
        "record_orientation": hit.orientation,
        "terminal_action": action,
        "terminal_priority_score": priority_score(row, gap_bases, roles, action),
    }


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


def terminal_action(side: str, hit: Hit) -> str:
    if hit.orientation != "+":
        return f"{side}_terminal_extend_reverse"
    return f"{side}_terminal_extend"


def priority_score(
    row: dict[str, str],
    gap_bases: int,
    roles: str,
    action: str,
) -> str:
    coverage = parse_float(row.get("interval_coverage", "0"))
    kmer = parse_float(row.get("kmer_coverage", "0"))
    role_bonus = 100.0 if "safe" in roles.split(";") else 0.0
    action_penalty = 0.0 if action in {"left_terminal_extend", "right_terminal_extend"} else 25.0
    score = role_bonus + coverage * 100.0 + kmer * 25.0 - gap_bases / 100.0 - action_penalty
    return f"{score:.6f}"


def summary_row(
    labels: list[str],
    targets: dict[str, set[str]],
    rows_read: int,
    target_rows: list[dict[str, str]],
    out_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    top = out_rows[0] if out_rows else {}
    return {
        "input_labels": ";".join(labels),
        "worklist_genes": ";".join(sorted(targets.get("genes", set()))),
        "target_transcripts": ";".join(sorted(targets.get("transcripts", set()))),
        "status_filters": ";".join(args.status),
        "near_full_partial_only": str(int(args.near_full_partial_only)),
        "min_interval_coverage": str(args.min_interval_coverage),
        "max_terminal_gap_bases": str(args.max_terminal_gap_bases),
        "max_internal_gap_bases": str(args.max_internal_gap_bases),
        "rows_read": str(rows_read),
        "target_rows": str(len(target_rows)),
        "partial_status_target_rows": str(count_status(target_rows, "partial")),
        "full_status_target_rows": str(count_status(target_rows, "full")),
        "other_status_target_rows": str(
            len(target_rows)
            - count_status(target_rows, "partial")
            - count_status(target_rows, "full")
        ),
        "terminal_targets": str(len(out_rows)),
        "partial_status_terminal_targets": str(count_status(out_rows, "partial")),
        "full_status_terminal_targets": str(count_status(out_rows, "full")),
        "other_status_terminal_targets": str(
            len(out_rows)
            - count_status(out_rows, "partial")
            - count_status(out_rows, "full")
        ),
        "left_terminal_targets": str(sum(row.get("terminal_side") == "left" for row in out_rows)),
        "right_terminal_targets": str(sum(row.get("terminal_side") == "right" for row in out_rows)),
        "safe_terminal_targets": str(count_role(out_rows, "safe")),
        "regression_review_terminal_targets": str(count_role(out_rows, "regression_review")),
        "calibration_terminal_targets": str(count_role(out_rows, "calibration")),
        "full_status_terminal_gap_bases": str(
            sum(
                parse_int(row.get("gap_bases", "0"))
                for row in out_rows
                if row.get("status") == "full"
            )
        ),
        "min_gap_bases": str(args.min_gap_bases),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "top_terminal_side": top.get("terminal_side", ""),
        "top_gap_bases": top.get("gap_bases", ""),
        "top_terminal_action": top.get("terminal_action", ""),
    }


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def count_status(rows: list[dict[str, str]], status: str) -> int:
    return sum(row.get("status") == status for row in rows)


def terminal_sort_key(row: dict[str, str]) -> tuple[float, int, str, str, str]:
    return (
        -parse_float(row.get("terminal_priority_score", "0")),
        parse_int(row.get("gap_bases", "0")),
        row.get("gene_id", ""),
        row.get("transcript", ""),
        row.get("terminal_side", ""),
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
