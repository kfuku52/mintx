#!/usr/bin/env python3
"""Probe mate-pair support around partial-internal bridge boundaries."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


WINDOW_FIELDS = [
    "row_id",
    "window_rank",
    "label",
    "gene_id",
    "transcript",
    "guard_roles",
    "status",
    "bridge_action",
    "gap_rank",
    "gap_bases",
    "left_record",
    "right_record",
    "left_orientation",
    "right_orientation",
    "anchor_bases",
    "left_anchor_offset",
    "right_anchor_offset",
    "pair_support",
    "exact_boundary_pair_support",
    "window_pair_support_gain",
    "supported_window_count",
    "pair_support_profile",
    "left_len",
    "right_len",
    "bridge_priority_score",
    "source_target_row",
]

SUMMARY_FIELDS = [
    "label",
    "target_rows",
    "eligible_rows",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "pair_window_candidate_rows",
    "safe_pair_window_candidate_rows",
    "regression_review_pair_window_candidate_rows",
    "calibration_pair_window_candidate_rows",
    "exact_boundary_pair_supported_rows",
    "window_only_pair_supported_rows",
    "top_gene",
    "top_transcript",
    "top_left_record",
    "top_right_record",
    "top_pair_support",
    "top_anchor_bases",
    "top_left_anchor_offset",
    "top_right_anchor_offset",
    "top_gap_bases",
    "min_anchor",
    "max_anchor",
    "max_left_offset",
    "max_right_offset",
    "max_windows_per_target",
    "min_pair_support",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class WindowSupport:
    pair_support: int
    anchor_bases: int
    left_anchor_offset: int
    right_anchor_offset: int
    exact_boundary_pair_support: int
    supported_window_count: int
    pair_support_profile: str

    @property
    def window_pair_support_gain(self) -> int:
        return max(0, self.pair_support - self.exact_boundary_pair_support)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridge-targets", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--label", help="only probe target rows with this label")
    parser.add_argument("--left", required=True, type=Path, help="left FASTQ/FASTA reads")
    parser.add_argument("--right", required=True, type=Path, help="right FASTQ/FASTA reads")
    parser.add_argument("--min-anchor", type=int, default=8)
    parser.add_argument("--max-anchor", type=int, default=16)
    parser.add_argument("--max-left-offset", type=int, default=75)
    parser.add_argument("--max-right-offset", type=int, default=75)
    parser.add_argument(
        "--max-windows-per-target",
        type=int,
        default=1,
        help="emit up to this many ranked pair-window candidates per bridge target",
    )
    parser.add_argument("--min-pair-support", type=int, default=1)
    parser.add_argument("--max-profile-entries", type=int, default=20)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="index each read in observed and reverse-complement orientation",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    args = parser.parse_args()

    if args.max_windows_per_target < 1:
        parser.error("--max-windows-per-target must be at least 1")

    records = read_fasta_by_name(args.component_fasta)
    targets = [
        row
        for row in read_tsv(args.bridge_targets)
        if not args.label or row.get("label", "") == args.label
    ]
    left_reads = read_fastx(args.left)
    right_reads = read_fastx(args.right)
    pair_index = build_pair_kmer_index(
        list(zip(left_reads, right_reads, strict=True)),
        max(1, args.min_anchor),
        max(1, args.max_anchor),
        args.scan_revcomp_reads,
    )

    rows: list[dict[str, str]] = []
    counters = Counter()
    for row_index, row in enumerate(targets, start=1):
        out_rows = probe_target_rows(row, row_index, records, pair_index, args)
        for out in out_rows:
            counters[out["status"]] += 1
            rows.append(out)
    rows.sort(key=window_sort_key)
    for rank, row in enumerate(rows, start=1):
        row["row_id"] = f"pair_window_{rank}"
    write_tsv(args.out, rows, WINDOW_FIELDS)
    write_tsv(args.summary_out, [summary_row(targets, rows, counters, args)], SUMMARY_FIELDS)
    return 0


def probe_target_rows(
    row: dict[str, str],
    row_index: int,
    records: dict[str, FastaRecord],
    pair_index: dict[int, dict[str, set[int]]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    left = records.get(row.get("left_record", ""))
    right = records.get(row.get("right_record", ""))
    if left is None or right is None:
        return [window_row(row, row_index, 0, "missing_record", empty_support(), left, right)]
    left_seq = orient_sequence(left.seq, row.get("left_orientation", "+"))
    right_seq = orient_sequence(right.seq, row.get("right_orientation", "+"))
    if left_seq is None or right_seq is None:
        return [window_row(row, row_index, 0, "unsupported_orientation", empty_support(), left, right)]

    supports = top_window_supports(
        left_seq,
        right_seq,
        pair_index,
        args.min_anchor,
        args.max_anchor,
        args.max_left_offset,
        args.max_right_offset,
        args.max_profile_entries,
        args.max_windows_per_target,
    )
    if not supports:
        return [window_row(row, row_index, 0, "unsupported", empty_support(), left, right)]
    candidate_supports = [
        support for support in supports if support.pair_support >= args.min_pair_support
    ]
    if not candidate_supports:
        return [window_row(row, row_index, 0, "unsupported", supports[0], left, right)]
    return [
        window_row(row, row_index, rank, "pair_window_candidate", support, left, right)
        for rank, support in enumerate(candidate_supports, start=1)
    ]


def top_window_supports(
    left: str,
    right: str,
    pair_index: dict[int, dict[str, set[int]]],
    min_anchor: int,
    max_anchor: int,
    max_left_offset: int,
    max_right_offset: int,
    max_profile_entries: int,
    max_windows_per_target: int,
) -> list[WindowSupport]:
    candidates: list[WindowSupport] = []
    exact_boundary = 0
    profile: list[tuple[int, int, int, int]] = []
    supported_window_count = 0
    for anchor in range(max(1, min_anchor), max(1, max_anchor) + 1):
        index = pair_index.get(anchor, {})
        if len(left) < anchor or len(right) < anchor:
            continue
        left_offsets = range(0, min(max_left_offset, len(left) - anchor) + 1)
        right_offsets = range(0, min(max_right_offset, len(right) - anchor) + 1)
        left_hits = [
            (offset, index.get(left[len(left) - offset - anchor : len(left) - offset], set()))
            for offset in left_offsets
        ]
        right_hits = [
            (offset, index.get(right[offset : offset + anchor], set()))
            for offset in right_offsets
        ]
        for left_offset, left_pairs in left_hits:
            if not left_pairs:
                continue
            for right_offset, right_pairs in right_hits:
                if not right_pairs:
                    continue
                support = len(left_pairs & right_pairs)
                if support <= 0:
                    continue
                supported_window_count += 1
                if left_offset == 0 and right_offset == 0:
                    exact_boundary = max(exact_boundary, support)
                profile.append((support, anchor, left_offset, right_offset))
                candidate = WindowSupport(
                    pair_support=support,
                    anchor_bases=anchor,
                    left_anchor_offset=left_offset,
                    right_anchor_offset=right_offset,
                    exact_boundary_pair_support=0,
                    supported_window_count=0,
                    pair_support_profile="",
                )
                candidates.append(candidate)
    if not candidates:
        return []
    profile.sort(key=lambda item: (-item[0], -item[1], item[2], item[3]))
    profile_text = ";".join(
        f"{anchor}:{left_offset}:{right_offset}:{support}"
        for support, anchor, left_offset, right_offset in profile[:max_profile_entries]
    )
    candidates.sort(key=window_support_rank, reverse=True)
    top = candidates[:max_windows_per_target]
    return [
        WindowSupport(
            pair_support=support.pair_support,
            anchor_bases=support.anchor_bases,
            left_anchor_offset=support.left_anchor_offset,
            right_anchor_offset=support.right_anchor_offset,
            exact_boundary_pair_support=exact_boundary,
            supported_window_count=supported_window_count,
            pair_support_profile=profile_text,
        )
        for support in top
    ]


def build_pair_kmer_index(
    read_pairs: list[tuple[str, str]],
    min_anchor: int,
    max_anchor: int,
    scan_revcomp: bool,
) -> dict[int, dict[str, set[int]]]:
    indexes: dict[int, dict[str, set[int]]] = {
        anchor: defaultdict(set) for anchor in range(min_anchor, max_anchor + 1)
    }
    for pair_id, (left_read, right_read) in enumerate(read_pairs):
        oriented = unique_oriented_reads([left_read, right_read], scan_revcomp)
        for anchor, index in indexes.items():
            seen: set[str] = set()
            for read in oriented:
                if len(read) < anchor:
                    continue
                for pos in range(0, len(read) - anchor + 1):
                    kmer = read[pos : pos + anchor]
                    if "N" not in kmer:
                        seen.add(kmer)
            for kmer in seen:
                index[kmer].add(pair_id)
    return indexes


def unique_oriented_reads(reads: list[str], scan_revcomp: bool) -> list[str]:
    values: list[str] = []
    seen: set[str] = set()
    for read in reads:
        for oriented in oriented_reads(read, scan_revcomp):
            if oriented not in seen:
                seen.add(oriented)
                values.append(oriented)
    return values


def oriented_reads(seq: str, scan_revcomp: bool) -> list[str]:
    seq = seq.upper()
    if not scan_revcomp:
        return [seq]
    rc = reverse_complement(seq)
    return [seq] if rc == seq else [seq, rc]


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    if orientation == "+":
        return seq.upper()
    if orientation == "-":
        return reverse_complement(seq.upper())
    return None


def window_row(
    row: dict[str, str],
    row_index: int,
    window_rank: int,
    status: str,
    support: WindowSupport,
    left: FastaRecord | None,
    right: FastaRecord | None,
) -> dict[str, str]:
    left_len = len(left.seq) if left else 0
    right_len = len(right.seq) if right else 0
    return {
        "row_id": f"target_row_{row_index}",
        "window_rank": str(window_rank),
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcript": row.get("transcript", ""),
        "guard_roles": row.get("guard_roles", ""),
        "status": status,
        "bridge_action": row.get("bridge_action", ""),
        "gap_rank": row.get("gap_rank", ""),
        "gap_bases": row.get("gap_bases", ""),
        "left_record": row.get("left_record", ""),
        "right_record": row.get("right_record", ""),
        "left_orientation": row.get("left_orientation", ""),
        "right_orientation": row.get("right_orientation", ""),
        "anchor_bases": str(support.anchor_bases),
        "left_anchor_offset": str(support.left_anchor_offset),
        "right_anchor_offset": str(support.right_anchor_offset),
        "pair_support": str(support.pair_support),
        "exact_boundary_pair_support": str(support.exact_boundary_pair_support),
        "window_pair_support_gain": str(support.window_pair_support_gain),
        "supported_window_count": str(support.supported_window_count),
        "pair_support_profile": support.pair_support_profile,
        "left_len": str(left_len),
        "right_len": str(right_len),
        "bridge_priority_score": priority_score(row, status, support),
        "source_target_row": str(row_index),
    }


def priority_score(
    row: dict[str, str],
    status: str,
    support: WindowSupport,
) -> str:
    status_bonus = 1000.0 if status == "pair_window_candidate" else 0.0
    role_bonus = 100.0 if "safe" in row.get("guard_roles", "").split(";") else 0.0
    coverage = parse_float(row.get("interval_coverage", "0"))
    kmer = parse_float(row.get("kmer_coverage", "0"))
    gap = parse_int(row.get("gap_bases", "0"))
    offset_penalty = (support.left_anchor_offset + support.right_anchor_offset) / 10.0
    score = (
        status_bonus
        + role_bonus
        + support.pair_support * 20.0
        + support.anchor_bases
        + coverage * 100.0
        + kmer * 25.0
        - gap / 100.0
        - offset_penalty
    )
    return f"{score:.6f}"


def window_support_rank(support: WindowSupport) -> tuple[int, int, int, int]:
    return (
        support.pair_support,
        support.anchor_bases,
        -support.left_anchor_offset,
        -support.right_anchor_offset,
    )


def window_sort_key(row: dict[str, str]) -> tuple[float, int, str, str, str]:
    return (
        -parse_float(row.get("bridge_priority_score", "0")),
        parse_int(row.get("gap_bases", "0")),
        row.get("gene_id", ""),
        row.get("transcript", ""),
        row.get("label", ""),
    )


def summary_row(
    targets: list[dict[str, str]],
    rows: list[dict[str, str]],
    counters: Counter,
    args: argparse.Namespace,
) -> dict[str, str]:
    candidates = [row for row in rows if row.get("status") == "pair_window_candidate"]
    top = candidates[0] if candidates else {}
    return {
        "label": args.label or unique_join(row.get("label", "") for row in targets),
        "target_rows": str(len(targets)),
        "eligible_rows": str(
            len(targets)
            - counters.get("missing_record", 0)
            - counters.get("unsupported_orientation", 0)
        ),
        "missing_record_rows": str(counters.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counters.get("unsupported_orientation", 0)),
        "pair_window_candidate_rows": str(len(candidates)),
        "safe_pair_window_candidate_rows": str(count_role(candidates, "safe")),
        "regression_review_pair_window_candidate_rows": str(
            count_role(candidates, "regression_review")
        ),
        "calibration_pair_window_candidate_rows": str(count_role(candidates, "calibration")),
        "exact_boundary_pair_supported_rows": str(
            sum(parse_int(row.get("exact_boundary_pair_support", "0")) > 0 for row in rows)
        ),
        "window_only_pair_supported_rows": str(
            sum(
                row.get("status") == "pair_window_candidate"
                and parse_int(row.get("exact_boundary_pair_support", "0")) == 0
                for row in rows
            )
        ),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "top_left_record": top.get("left_record", ""),
        "top_right_record": top.get("right_record", ""),
        "top_pair_support": top.get("pair_support", ""),
        "top_anchor_bases": top.get("anchor_bases", ""),
        "top_left_anchor_offset": top.get("left_anchor_offset", ""),
        "top_right_anchor_offset": top.get("right_anchor_offset", ""),
        "top_gap_bases": top.get("gap_bases", ""),
        "min_anchor": str(args.min_anchor),
        "max_anchor": str(args.max_anchor),
        "max_left_offset": str(args.max_left_offset),
        "max_right_offset": str(args.max_right_offset),
        "max_windows_per_target": str(args.max_windows_per_target),
        "min_pair_support": str(args.min_pair_support),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
    }


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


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


def read_fastx(path: Path) -> list[str]:
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_sequences(handle)
        return read_fasta_sequences(handle)


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fastq_sequences(handle) -> list[str]:
    reads: list[str] = []
    while True:
        name = handle.readline()
        if not name:
            return reads
        seq = handle.readline().strip().upper()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            raise ValueError("truncated FASTQ record")
        reads.append(seq)


def read_fasta_sequences(handle) -> list[str]:
    records: list[str] = []
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if parts:
                records.append("".join(parts).upper())
                parts = []
        else:
            parts.append(line)
    if parts:
        records.append("".join(parts).upper())
    return records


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


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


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


def empty_support() -> WindowSupport:
    return WindowSupport(
        pair_support=0,
        anchor_bases=0,
        left_anchor_offset=0,
        right_anchor_offset=0,
        exact_boundary_pair_support=0,
        supported_window_count=0,
        pair_support_profile="",
    )


if __name__ == "__main__":
    raise SystemExit(main())
