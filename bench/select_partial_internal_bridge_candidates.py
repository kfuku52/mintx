#!/usr/bin/env python3
"""Select guarded partial-internal bridge candidates from probe rows."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


SELECTED_FIELDS = [
    "selected_id",
    "status",
    "label",
    "gene_id",
    "left_record",
    "right_record",
    "bridge_sequence",
    "bridge_bases",
    "gap_bases",
    "anchor_bases",
    "read_support",
    "pair_support",
    "candidate_rows",
    "safe_rows",
    "regression_review_rows",
    "calibration_rows",
    "transcripts",
    "guard_roles",
    "source_candidate_ids",
    "bridged_len",
    "selection_mode",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "candidate_rows",
    "candidate_groups",
    "selected_groups",
    "selected_safe_groups",
    "selected_regression_review_groups",
    "selected_calibration_groups",
    "gap_consistent_groups",
    "read_pair_supported_groups",
    "min_anchor",
    "min_read_support",
    "min_pair_support",
    "min_safe_rows",
    "min_candidate_rows",
    "require_bridge_equals_gap",
    "max_gap_consistent_short_bridge_bases",
    "min_gap_consistent_short_pair_support",
    "gap_consistent_short_groups",
    "selected_gap_consistent_short_groups",
    "top_gene",
    "top_left_record",
    "top_right_record",
    "top_bridge_sequence",
    "top_read_support",
    "top_pair_support",
    "selected_out",
    "fasta_out",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--min-anchor", type=int, default=8)
    parser.add_argument("--min-read-support", type=int, default=2)
    parser.add_argument("--min-pair-support", type=int, default=1)
    parser.add_argument("--min-safe-rows", type=int, default=1)
    parser.add_argument("--min-candidate-rows", type=int, default=1)
    parser.add_argument(
        "--require-bridge-equals-gap",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument(
        "--max-gap-consistent-short-bridge-bases",
        type=int,
        default=-1,
        help=(
            "when non-negative, allow short same-read bridges that exactly "
            "match every grouped transcript gap to bypass the safe-row and "
            "default pair-support gates"
        ),
    )
    parser.add_argument(
        "--min-gap-consistent-short-pair-support",
        type=int,
        default=0,
        help="minimum pair_support for the short exact-gap rescue branch",
    )
    args = parser.parse_args()

    if args.max_gap_consistent_short_bridge_bases < -1:
        parser.error("--max-gap-consistent-short-bridge-bases must be at least -1")
    if args.min_gap_consistent_short_pair_support < 0:
        parser.error("--min-gap-consistent-short-pair-support must be non-negative")

    rows = [row for row in read_tsv(args.candidates) if row.get("status") == "candidate"]
    records = read_fasta_by_name(args.component_fasta)
    groups = grouped_rows(rows)
    selected = [
        selected_row(group, records, args, mode)
        for group in groups.values()
        if (mode := selection_mode(group, args))
    ]
    selected.sort(key=selected_sort_key)
    for idx, row in enumerate(selected, start=1):
        row["selected_id"] = f"guarded_partial_bridge_{idx}"
    write_tsv(args.out, selected, SELECTED_FIELDS)
    if args.fasta_out:
        write_fasta(args.fasta_out, selected, records)
    write_tsv(args.summary_out, [summary_row(rows, groups, selected, args)], SUMMARY_FIELDS)
    return 0


def grouped_rows(rows: list[dict[str, str]]) -> dict[tuple[str, str, str, str, str], list[dict[str, str]]]:
    groups: dict[tuple[str, str, str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        key = (
            row.get("label", ""),
            row.get("gene_id", ""),
            row.get("left_record", ""),
            row.get("right_record", ""),
            row.get("bridge_sequence", ""),
        )
        groups.setdefault(key, []).append(row)
    return groups


def group_passes(group: list[dict[str, str]], args: argparse.Namespace) -> bool:
    return bool(selection_mode(group, args))


def selection_mode(group: list[dict[str, str]], args: argparse.Namespace) -> str:
    if standard_group_passes(group, args):
        return "standard"
    if gap_consistent_short_rescue_passes(group, args):
        return "gap_consistent_short_rescue"
    return ""


def standard_group_passes(group: list[dict[str, str]], args: argparse.Namespace) -> bool:
    row = best_group_row(group)
    if parse_int(row.get("anchor_bases", "0")) < args.min_anchor:
        return False
    if parse_int(row.get("read_support", "0")) < args.min_read_support:
        return False
    if parse_int(row.get("pair_support", "0")) < args.min_pair_support:
        return False
    if args.require_bridge_equals_gap and not all(
        parse_int(item.get("bridge_bases", "0")) == parse_int(item.get("gap_bases", "-1"))
        for item in group
    ):
        return False
    if count_role(group, "safe") < args.min_safe_rows:
        return False
    if len(group) < args.min_candidate_rows:
        return False
    return True


def gap_consistent_short_rescue_passes(
    group: list[dict[str, str]],
    args: argparse.Namespace,
) -> bool:
    if args.max_gap_consistent_short_bridge_bases < 0:
        return False
    row = best_group_row(group)
    if parse_int(row.get("anchor_bases", "0")) < args.min_anchor:
        return False
    if parse_int(row.get("read_support", "0")) < args.min_read_support:
        return False
    if parse_int(row.get("pair_support", "0")) < args.min_gap_consistent_short_pair_support:
        return False
    if len(group) < args.min_candidate_rows:
        return False
    if not group_is_gap_consistent(group):
        return False
    return parse_int(row.get("bridge_bases", "0")) <= args.max_gap_consistent_short_bridge_bases


def selected_row(
    group: list[dict[str, str]],
    records: dict[str, FastaRecord],
    args: argparse.Namespace,
    mode: str,
) -> dict[str, str]:
    row = best_group_row(group)
    left = records.get(row.get("left_record", ""))
    right = records.get(row.get("right_record", ""))
    bridged_len = (
        len(left.seq) + parse_int(row.get("bridge_bases", "0")) + len(right.seq)
        if left and right
        else 0
    )
    return {
        "selected_id": "",
        "status": "selected",
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "left_record": row.get("left_record", ""),
        "right_record": row.get("right_record", ""),
        "bridge_sequence": row.get("bridge_sequence", ""),
        "bridge_bases": row.get("bridge_bases", ""),
        "gap_bases": row.get("gap_bases", ""),
        "anchor_bases": row.get("anchor_bases", ""),
        "read_support": row.get("read_support", ""),
        "pair_support": row.get("pair_support", ""),
        "candidate_rows": str(len(group)),
        "safe_rows": str(count_role(group, "safe")),
        "regression_review_rows": str(count_role(group, "regression_review")),
        "calibration_rows": str(count_role(group, "calibration")),
        "transcripts": unique_join(item.get("transcript", "") for item in group),
        "guard_roles": unique_join(
            role
            for item in group
            for role in item.get("guard_roles", "").split(";")
            if role
        ),
        "source_candidate_ids": unique_join(
            item.get("candidate_id", "") for item in group
        ),
        "bridged_len": str(bridged_len),
        "selection_mode": mode,
        "selection_reason": selection_reason(args, mode),
    }


def selection_reason(args: argparse.Namespace, mode: str) -> str:
    parts = [
        f"anchor>={args.min_anchor}",
        f"read_support>={args.min_read_support}",
        f"candidate_rows>={args.min_candidate_rows}",
    ]
    if mode == "gap_consistent_short_rescue":
        parts.extend(
            [
                f"pair_support>={args.min_gap_consistent_short_pair_support}",
                "bridge_bases=gap_bases",
                f"bridge_bases<={args.max_gap_consistent_short_bridge_bases}",
                "short_exact_gap_rescue",
            ]
        )
        return ";".join(parts)
    parts.extend(
        [
            f"pair_support>={args.min_pair_support}",
            f"safe_rows>={args.min_safe_rows}",
        ]
    )
    if args.require_bridge_equals_gap:
        parts.append("bridge_bases=gap_bases")
    return ";".join(parts)


def best_group_row(group: list[dict[str, str]]) -> dict[str, str]:
    return sorted(
        group,
        key=lambda row: (
            parse_int(row.get("read_support", "0")),
            parse_int(row.get("pair_support", "0")),
            parse_int(row.get("anchor_bases", "0")),
            -parse_int(row.get("bridge_bases", "0")),
            row.get("transcript", ""),
        ),
        reverse=True,
    )[0]


def selected_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, str, str]:
    return (
        -parse_int(row.get("safe_rows", "0")),
        -parse_int(row.get("read_support", "0")),
        -parse_int(row.get("pair_support", "0")),
        -parse_int(row.get("anchor_bases", "0")),
        row.get("left_record", ""),
        row.get("right_record", ""),
    )


def summary_row(
    rows: list[dict[str, str]],
    groups: dict[tuple[str, str, str, str, str], list[dict[str, str]]],
    selected: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    top = selected[0] if selected else {}
    group_values = list(groups.values())
    gap_consistent_short_groups = [
        group
        for group in group_values
        if gap_consistent_short_shape(group, args.max_gap_consistent_short_bridge_bases)
    ]
    return {
        "candidate_rows": str(len(rows)),
        "candidate_groups": str(len(group_values)),
        "selected_groups": str(len(selected)),
        "selected_safe_groups": str(
            sum(parse_int(row.get("safe_rows", "0")) > 0 for row in selected)
        ),
        "selected_regression_review_groups": str(
            sum(parse_int(row.get("regression_review_rows", "0")) > 0 for row in selected)
        ),
        "selected_calibration_groups": str(
            sum(parse_int(row.get("calibration_rows", "0")) > 0 for row in selected)
        ),
        "gap_consistent_groups": str(
            sum(
                all(
                    parse_int(row.get("bridge_bases", "0"))
                    == parse_int(row.get("gap_bases", "-1"))
                    for row in group
                )
                for group in group_values
            )
        ),
        "read_pair_supported_groups": str(
            sum(
                parse_int(best_group_row(group).get("read_support", "0"))
                >= args.min_read_support
                and parse_int(best_group_row(group).get("pair_support", "0"))
                >= args.min_pair_support
                for group in group_values
            )
        ),
        "min_anchor": str(args.min_anchor),
        "min_read_support": str(args.min_read_support),
        "min_pair_support": str(args.min_pair_support),
        "min_safe_rows": str(args.min_safe_rows),
        "min_candidate_rows": str(args.min_candidate_rows),
        "require_bridge_equals_gap": "true" if args.require_bridge_equals_gap else "false",
        "max_gap_consistent_short_bridge_bases": str(
            args.max_gap_consistent_short_bridge_bases
        ),
        "min_gap_consistent_short_pair_support": str(
            args.min_gap_consistent_short_pair_support
        ),
        "gap_consistent_short_groups": str(len(gap_consistent_short_groups)),
        "selected_gap_consistent_short_groups": str(
            sum(
                row.get("selection_mode", "") == "gap_consistent_short_rescue"
                for row in selected
            )
        ),
        "top_gene": top.get("gene_id", ""),
        "top_left_record": top.get("left_record", ""),
        "top_right_record": top.get("right_record", ""),
        "top_bridge_sequence": top.get("bridge_sequence", ""),
        "top_read_support": top.get("read_support", ""),
        "top_pair_support": top.get("pair_support", ""),
        "selected_out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
    }


def group_is_gap_consistent(group: list[dict[str, str]]) -> bool:
    return all(
        parse_int(item.get("bridge_bases", "0")) == parse_int(item.get("gap_bases", "-1"))
        for item in group
    )


def gap_consistent_short_shape(
    group: list[dict[str, str]],
    max_bridge_bases: int,
) -> bool:
    if max_bridge_bases < 0 or not group_is_gap_consistent(group):
        return False
    return parse_int(best_group_row(group).get("bridge_bases", "0")) <= max_bridge_bases


def count_role(group: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in group)


def unique_join(values) -> str:
    return ";".join(sorted({value for value in values if value}))


def read_fasta_by_name(path: Path) -> dict[str, FastaRecord]:
    return {record.name: record for record in read_fasta(path)}


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(FastaRecord(header, "".join(parts).upper()))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records.append(FastaRecord(header, "".join(parts).upper()))
    return records


def write_fasta(
    path: Path,
    selected: list[dict[str, str]],
    records: dict[str, FastaRecord],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in selected:
            left = records.get(row.get("left_record", ""))
            right = records.get(row.get("right_record", ""))
            if left is None or right is None:
                continue
            seq = left.seq + row.get("bridge_sequence", "") + right.seq
            header = (
                f"{row['selected_id']} len={len(seq)}"
                f" label={row.get('label', '')}"
                f" gene_id={row.get('gene_id', '')}"
                f" left={row.get('left_record', '')}"
                f" right={row.get('right_record', '')}"
                f" bridge_bases={row.get('bridge_bases', '')}"
                f" read_support={row.get('read_support', '')}"
                f" pair_support={row.get('pair_support', '')}"
                f" transcripts={row.get('transcripts', '')}"
            )
            handle.write(f">{header}\n")
            for idx in range(0, len(seq), 80):
                handle.write(seq[idx : idx + 80] + "\n")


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


if __name__ == "__main__":
    raise SystemExit(main())
