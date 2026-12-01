#!/usr/bin/env python3
"""Probe read-spanning bridges for partial internal transcript gaps."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


CANDIDATE_FIELDS = [
    "candidate_id",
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
    "bridge_bases",
    "bridge_sequence",
    "read_support",
    "pair_support",
    "supported_anchor_count",
    "min_supported_anchor",
    "max_supported_anchor",
    "read_support_profile",
    "pair_support_profile",
    "left_len",
    "right_len",
    "bridged_len",
    "bridged_record_name",
    "bridge_priority_score",
    "source_target_row",
]

SUMMARY_FIELDS = [
    "label",
    "target_rows",
    "eligible_rows",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "candidate_rows",
    "read_supported_rows",
    "pair_supported_rows",
    "selected_rows",
    "selected_safe_rows",
    "selected_regression_review_rows",
    "selected_calibration_rows",
    "top_gene",
    "top_transcript",
    "top_left_record",
    "top_right_record",
    "top_bridge_sequence",
    "top_read_support",
    "top_pair_support",
    "max_gap_bases",
    "min_anchor",
    "max_anchor",
    "max_bridge_bases",
    "component_fasta",
    "left_reads",
    "right_reads",
    "candidates_out",
    "fasta_out",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class BridgeSupport:
    read_support: int
    pair_support: int
    anchor: int
    bridge_sequence: str
    supported_anchor_count: int
    min_supported_anchor: int
    max_supported_anchor: int
    read_support_profile: str
    pair_support_profile: str

    @property
    def bridge_bases(self) -> int:
        return len(self.bridge_sequence)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bridge-targets", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--label", help="only probe target rows with this label")
    parser.add_argument("--left", type=Path, help="left/single-end FASTQ/FASTA reads")
    parser.add_argument("--right", type=Path, help="right paired FASTQ/FASTA reads")
    parser.add_argument("--min-anchor", type=int, default=12)
    parser.add_argument("--max-anchor", type=int, default=40)
    parser.add_argument("--max-bridge-bases", type=int, default=500)
    parser.add_argument("--min-read-support", type=int, default=1)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="scan each read in observed and reverse-complement orientation",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    args = parser.parse_args()

    records = read_fasta_by_name(args.component_fasta)
    targets = [
        row
        for row in read_tsv(args.bridge_targets)
        if not args.label or row.get("label", "") == args.label
    ]
    left_reads = read_fastx(args.left) if args.left else []
    right_reads = read_fastx(args.right) if args.right else []
    reads = left_reads + right_reads
    # Orphan reads still contribute single-read evidence above.
    read_pairs = list(zip(left_reads, right_reads))

    candidates: list[dict[str, str]] = []
    bridged_records: dict[str, FastaRecord] = {}
    counters = Counter()
    for row_index, row in enumerate(targets, start=1):
        candidate, bridged = probe_target_row(
            row,
            row_index,
            records,
            reads,
            read_pairs,
            args,
        )
        counters[candidate["status"]] += 1
        candidates.append(candidate)
        if bridged is not None:
            bridged_records[candidate["source_target_row"]] = bridged

    candidates.sort(key=candidate_sort_key)
    for rank, row in enumerate(candidates, start=1):
        if row.get("status") == "candidate":
            row["candidate_id"] = f"partial_bridge_{rank}"
            if row.get("bridged_record_name"):
                row["bridged_record_name"] = row["candidate_id"]

    write_tsv(args.out, candidates, CANDIDATE_FIELDS)
    if args.fasta_out:
        write_fasta(
            args.fasta_out,
            refresh_bridged_record_names(bridged_records, candidates),
        )
    write_tsv(
        args.summary_out,
        [summary_row(targets, candidates, counters, args)],
        SUMMARY_FIELDS,
    )
    return 0


def probe_target_row(
    row: dict[str, str],
    row_index: int,
    records: dict[str, FastaRecord],
    reads: list[str],
    read_pairs: list[tuple[str, str]],
    args: argparse.Namespace,
) -> tuple[dict[str, str], FastaRecord | None]:
    left = records.get(row.get("left_record", ""))
    right = records.get(row.get("right_record", ""))
    if left is None or right is None:
        return candidate_row(
            row,
            row_index,
            "missing_record",
            empty_support(),
            left,
            right,
            args,
        ), None
    if row.get("left_orientation", "+") != "+" or row.get("right_orientation", "+") != "+":
        return candidate_row(
            row,
            row_index,
            "unsupported_orientation",
            empty_support(),
            left,
            right,
            args,
        ), None

    support = bridge_support(
        left.seq,
        right.seq,
        reads,
        read_pairs,
        args.min_anchor,
        args.max_anchor,
        args.max_bridge_bases,
        args.scan_revcomp_reads,
    )
    status = (
        "candidate"
        if support.read_support >= args.min_read_support
        else "pair_supported_no_sequence"
        if support.pair_support > 0
        else "unsupported"
    )
    row_out = candidate_row(row, row_index, status, support, left, right, args)
    if status != "candidate":
        return row_out, None
    header = bridged_header(row_out, row, left, right)
    return row_out, FastaRecord(header, left.seq + support.bridge_sequence + right.seq)


def bridge_support(
    left: str,
    right: str,
    reads: list[str],
    read_pairs: list[tuple[str, str]],
    min_anchor: int,
    max_anchor: int,
    max_bridge_bases: int,
    scan_revcomp: bool,
) -> BridgeSupport:
    best = empty_support()
    read_profiles: list[str] = []
    pair_profiles: list[str] = []
    supported_anchors: list[int] = []
    for anchor in range(max(1, min_anchor), max(1, max_anchor) + 1):
        if len(left) < anchor or len(right) < anchor:
            continue
        left_anchor = left[-anchor:]
        right_anchor = right[:anchor]
        bridges = read_bridge_counts(
            left_anchor,
            right_anchor,
            reads,
            max_bridge_bases,
            scan_revcomp,
        )
        read_support = max(bridges.values(), default=0)
        bridge_sequence = best_bridge_sequence(bridges)
        pair_support = paired_anchor_support(
            left_anchor,
            right_anchor,
            read_pairs,
            scan_revcomp,
        )
        if read_support > 0 or pair_support > 0:
            supported_anchors.append(anchor)
        if read_support > 0:
            read_profiles.append(f"{anchor}:{read_support}:{bridge_sequence}")
        if pair_support > 0:
            pair_profiles.append(f"{anchor}:{pair_support}")
        candidate = BridgeSupport(
            read_support=read_support,
            pair_support=pair_support,
            anchor=anchor if read_support > 0 or pair_support > 0 else 0,
            bridge_sequence=bridge_sequence,
            supported_anchor_count=0,
            min_supported_anchor=0,
            max_supported_anchor=0,
            read_support_profile="",
            pair_support_profile="",
        )
        if bridge_support_rank(candidate) > bridge_support_rank(best):
            best = candidate
    if not supported_anchors:
        return best
    return BridgeSupport(
        read_support=best.read_support,
        pair_support=best.pair_support,
        anchor=best.anchor,
        bridge_sequence=best.bridge_sequence,
        supported_anchor_count=len(set(supported_anchors)),
        min_supported_anchor=min(supported_anchors),
        max_supported_anchor=max(supported_anchors),
        read_support_profile=";".join(read_profiles),
        pair_support_profile=";".join(pair_profiles),
    )


def read_bridge_counts(
    left_anchor: str,
    right_anchor: str,
    reads: list[str],
    max_bridge_bases: int,
    scan_revcomp: bool,
) -> Counter[str]:
    counts: Counter[str] = Counter()
    for read in reads:
        bridges_for_read: set[str] = set()
        for oriented in oriented_reads(read, scan_revcomp):
            oriented_bridges = bridge_sequences_in_read(
                oriented,
                left_anchor,
                right_anchor,
                max_bridge_bases,
            )
            if oriented_bridges:
                bridges_for_read.update(oriented_bridges)
                break
        for bridge in bridges_for_read:
            counts[bridge] += 1
    return counts


def bridge_sequences_in_read(
    read: str,
    left_anchor: str,
    right_anchor: str,
    max_bridge_bases: int,
) -> set[str]:
    bridges: set[str] = set()
    start = read.find(left_anchor)
    while start >= 0:
        bridge_start = start + len(left_anchor)
        right_pos = read.find(right_anchor, bridge_start)
        while right_pos >= 0:
            bridge = read[bridge_start:right_pos]
            if len(bridge) <= max_bridge_bases:
                bridges.add(bridge)
            right_pos = read.find(right_anchor, right_pos + 1)
        start = read.find(left_anchor, start + 1)
    return bridges


def best_bridge_sequence(bridges: Counter[str]) -> str:
    if not bridges:
        return ""
    return min(bridges, key=lambda bridge: (-bridges[bridge], len(bridge), bridge))


def paired_anchor_support(
    left_anchor: str,
    right_anchor: str,
    read_pairs: list[tuple[str, str]],
    scan_revcomp: bool,
) -> int:
    support = 0
    for left_read, right_read in read_pairs:
        left_oriented = oriented_reads(left_read, scan_revcomp)
        right_oriented = oriented_reads(right_read, scan_revcomp)
        if (
            any(left_anchor in seq for seq in left_oriented)
            and any(right_anchor in seq for seq in right_oriented)
        ) or (
            any(right_anchor in seq for seq in left_oriented)
            and any(left_anchor in seq for seq in right_oriented)
        ):
            support += 1
    return support


def oriented_reads(seq: str, scan_revcomp: bool) -> list[str]:
    seq = seq.upper()
    if not scan_revcomp:
        return [seq]
    rc = reverse_complement(seq)
    return [seq] if rc == seq else [seq, rc]


def candidate_row(
    row: dict[str, str],
    row_index: int,
    status: str,
    support: BridgeSupport,
    left: FastaRecord | None,
    right: FastaRecord | None,
    args: argparse.Namespace,
) -> dict[str, str]:
    left_len = len(left.seq) if left else 0
    right_len = len(right.seq) if right else 0
    bridged_len = left_len + support.bridge_bases + right_len if status == "candidate" else 0
    return {
        "candidate_id": f"target_row_{row_index}",
        "label": row.get("label", args.label or ""),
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
        "anchor_bases": str(support.anchor),
        "bridge_bases": str(support.bridge_bases),
        "bridge_sequence": support.bridge_sequence,
        "read_support": str(support.read_support),
        "pair_support": str(support.pair_support),
        "supported_anchor_count": str(support.supported_anchor_count),
        "min_supported_anchor": str(support.min_supported_anchor),
        "max_supported_anchor": str(support.max_supported_anchor),
        "read_support_profile": support.read_support_profile,
        "pair_support_profile": support.pair_support_profile,
        "left_len": str(left_len),
        "right_len": str(right_len),
        "bridged_len": str(bridged_len),
        "bridged_record_name": "candidate" if status == "candidate" else "",
        "bridge_priority_score": priority_score(row, status, support),
        "source_target_row": str(row_index),
    }


def priority_score(
    row: dict[str, str],
    status: str,
    support: BridgeSupport,
) -> str:
    status_bonus = 1000.0 if status == "candidate" else 0.0
    role_bonus = 100.0 if "safe" in row.get("guard_roles", "").split(";") else 0.0
    coverage = parse_float(row.get("interval_coverage", "0"))
    kmer = parse_float(row.get("kmer_coverage", "0"))
    gap = parse_int(row.get("gap_bases", "0"))
    score = (
        status_bonus
        + role_bonus
        + support.read_support * 20.0
        + support.pair_support * 2.0
        + support.anchor
        + coverage * 100.0
        + kmer * 25.0
        - gap / 100.0
    )
    return f"{score:.6f}"


def bridge_support_rank(support: BridgeSupport) -> tuple[int, int, int, int, str]:
    return (
        support.read_support,
        support.anchor,
        support.pair_support,
        -support.bridge_bases,
        support.bridge_sequence,
    )


def candidate_sort_key(row: dict[str, str]) -> tuple[float, int, str, str, str]:
    return (
        -parse_float(row.get("bridge_priority_score", "0")),
        parse_int(row.get("gap_bases", "0")),
        row.get("gene_id", ""),
        row.get("transcript", ""),
        row.get("label", ""),
    )


def summary_row(
    targets: list[dict[str, str]],
    candidates: list[dict[str, str]],
    counters: Counter[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    selected = [row for row in candidates if row.get("status") == "candidate"]
    top = selected[0] if selected else {}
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
        "candidate_rows": str(counters.get("candidate", 0)),
        "read_supported_rows": str(counters.get("candidate", 0)),
        "pair_supported_rows": str(
            sum(parse_int(row.get("pair_support", "0")) > 0 for row in candidates)
        ),
        "selected_rows": str(len(selected)),
        "selected_safe_rows": str(count_role(selected, "safe")),
        "selected_regression_review_rows": str(
            count_role(selected, "regression_review")
        ),
        "selected_calibration_rows": str(count_role(selected, "calibration")),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "top_left_record": top.get("left_record", ""),
        "top_right_record": top.get("right_record", ""),
        "top_bridge_sequence": top.get("bridge_sequence", ""),
        "top_read_support": top.get("read_support", "0" if candidates else ""),
        "top_pair_support": top.get("pair_support", "0" if candidates else ""),
        "max_gap_bases": str(
            max((parse_int(row.get("gap_bases", "0")) for row in candidates), default=0)
        ),
        "min_anchor": str(args.min_anchor),
        "max_anchor": str(args.max_anchor),
        "max_bridge_bases": str(args.max_bridge_bases),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left or ""),
        "right_reads": str(args.right or ""),
        "candidates_out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
    }


def refresh_bridged_record_names(
    bridged_records: dict[str, FastaRecord],
    candidates: list[dict[str, str]],
) -> list[FastaRecord]:
    out: list[FastaRecord] = []
    for row in candidates:
        if row.get("status") != "candidate":
            continue
        record = bridged_records.get(row.get("source_target_row", ""))
        if record is None:
            continue
        name = row.get("candidate_id", "")
        header = re.sub(r"^\S+", name, record.header, count=1)
        out.append(FastaRecord(header, record.seq))
    return out


def bridged_header(
    row_out: dict[str, str],
    row: dict[str, str],
    left: FastaRecord,
    right: FastaRecord,
) -> str:
    return (
        f"{row_out['bridged_record_name']} len={row_out['bridged_len']}"
        f" label={row_out['label']}"
        f" gene_id={row_out['gene_id']}"
        f" transcript={row_out['transcript']}"
        f" left={left.name}"
        f" right={right.name}"
        f" gap_bases={row.get('gap_bases', '')}"
        f" anchor_bases={row_out['anchor_bases']}"
        f" bridge_bases={row_out['bridge_bases']}"
        f" read_support={row_out['read_support']}"
        f" pair_support={row_out['pair_support']}"
    )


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


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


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


def empty_support() -> BridgeSupport:
    return BridgeSupport(
        read_support=0,
        pair_support=0,
        anchor=0,
        bridge_sequence="",
        supported_anchor_count=0,
        min_supported_anchor=0,
        max_supported_anchor=0,
        read_support_profile="",
        pair_support_profile="",
    )


if __name__ == "__main__":
    raise SystemExit(main())
