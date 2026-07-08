#!/usr/bin/env python3
"""Append residual terminal read-overhang replay candidates to an assembly."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


APPLIED_FIELDS = [
    "candidate_id",
    "label",
    "transcripts",
    "source_record",
    "terminal_side",
    "anchor_bases",
    "selected_added_bases",
    "selected_overhang_support",
    "selected_overhang_sequence",
    "selected_read_names",
    "status",
    "replay_record",
]

SUMMARY_FIELDS = [
    "plan_rows",
    "eligible_rows",
    "applied_rows",
    "appended_records",
    "appended_bases",
    "min_anchor_bases",
    "min_added_bases",
    "min_support",
    "max_added_bases",
    "read_records",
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
    parser.add_argument("--plan", required=True, type=Path)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--min-anchor-bases", type=int, default=10)
    parser.add_argument("--min-added-bases", type=int, default=20)
    parser.add_argument("--min-support", type=int, default=1)
    parser.add_argument("--max-added-bases", type=int, default=120)
    args = parser.parse_args()

    records = read_fasta(args.assembly)
    reads = read_reads(args.left) + read_reads(args.right)
    record_by_name = {record.name: record for record in records}
    applied = []
    appended: list[FastaRecord] = []

    for row in read_tsv(args.plan):
        result = materialize_row(
            row,
            record_by_name,
            reads,
            args.min_anchor_bases,
            args.min_added_bases,
            args.min_support,
            args.max_added_bases,
            len(appended) + 1,
        )
        applied.append(result)
        if result["status"] == "applied":
            source = record_by_name[result["source_record"]]
            added = result["selected_overhang_sequence"]
            side = result["terminal_side"]
            seq = added + source.seq if side == "left" else source.seq + added
            header = (
                f"{result['replay_record']} source={source.name} side={side} "
                f"anchor={result['anchor_bases']} support={result['selected_overhang_support']} "
                f"added={result['selected_added_bases']}"
            )
            appended.append(FastaRecord(header, seq))

    write_fasta(args.out, records + appended)
    write_tsv(args.applied_out, applied, APPLIED_FIELDS)
    eligible_rows = sum(
        1 for row in applied if row["status"] != "missing_source_record"
    )
    applied_rows = sum(1 for row in applied if row["status"] == "applied")
    write_tsv(
        args.summary_out,
        [
            {
                "plan_rows": str(len(applied)),
                "eligible_rows": str(eligible_rows),
                "applied_rows": str(applied_rows),
                "appended_records": str(len(appended)),
                "appended_bases": str(sum(len(record.seq) for record in appended)),
                "min_anchor_bases": str(args.min_anchor_bases),
                "min_added_bases": str(args.min_added_bases),
                "min_support": str(args.min_support),
                "max_added_bases": str(args.max_added_bases),
                "read_records": str(len(reads)),
            }
        ],
        SUMMARY_FIELDS,
    )
    return 0


def materialize_row(
    row: dict[str, str],
    record_by_name: dict[str, FastaRecord],
    reads: list[tuple[str, str]],
    min_anchor: int,
    min_added: int,
    min_support: int,
    max_added: int,
    replay_index: int,
) -> dict[str, str]:
    source_name = row.get("source_record", "")
    source = record_by_name.get(source_name)
    side = row.get("terminal_side", "")
    if source is None:
        return applied_row(row, min_anchor, "", [], "missing_source_record", "")
    if side not in {"left", "right"}:
        return applied_row(row, min_anchor, "", [], "unsupported_side", "")
    anchor = source.seq[:min_anchor] if side == "left" else source.seq[-min_anchor:]
    if len(anchor) < min_anchor:
        return applied_row(row, min_anchor, "", [], "short_source_record", "")

    overhang_reads: dict[str, list[str]] = {}
    for read_name, read_seq in oriented_reads(reads):
        overhang = terminal_overhang(read_seq, anchor, side, max_added)
        if len(overhang) >= min_added:
            overhang_reads.setdefault(overhang, []).append(read_name)
    if not overhang_reads:
        return applied_row(row, min_anchor, "", [], "no_overhang", "")

    selected, names = max(
        overhang_reads.items(),
        key=lambda item: (len(item[1]), len(item[0]), item[0]),
    )
    if len(names) < min_support:
        return applied_row(row, min_anchor, selected, names, "low_support", "")
    replay_record = f"residual_read_overhang_{replay_index}"
    return applied_row(row, min_anchor, selected, names, "applied", replay_record)


def terminal_overhang(read_seq: str, anchor: str, side: str, max_added: int) -> str:
    if side == "left":
        pos = read_seq.find(anchor)
        if pos <= 0:
            return ""
        return read_seq[max(0, pos - max_added) : pos]
    pos = read_seq.rfind(anchor)
    if pos < 0:
        return ""
    start = pos + len(anchor)
    if start >= len(read_seq):
        return ""
    return read_seq[start : start + max_added]


def applied_row(
    row: dict[str, str],
    anchor_bases: int,
    selected: str,
    read_names: list[str],
    status: str,
    replay_record: str,
) -> dict[str, str]:
    return {
        "candidate_id": row.get("candidate_id", ""),
        "label": row.get("label", ""),
        "transcripts": row.get("transcripts", ""),
        "source_record": row.get("source_record", ""),
        "terminal_side": row.get("terminal_side", ""),
        "anchor_bases": str(anchor_bases),
        "selected_added_bases": str(len(selected)),
        "selected_overhang_support": str(len(read_names)),
        "selected_overhang_sequence": selected,
        "selected_read_names": ";".join(read_names),
        "status": status,
        "replay_record": replay_record,
    }


def oriented_reads(reads: list[tuple[str, str]]) -> list[tuple[str, str]]:
    out = []
    for name, seq in reads:
        out.append((name, seq))
        out.append((name + "/rc", reverse_complement(seq)))
    return out


def reverse_complement(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def read_reads(path: Path) -> list[tuple[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    reads = []
    with opener(path, "rt") as handle:
        first = handle.readline().strip()
        if not first:
            return reads
        handle.seek(0)
        if first.startswith("@"):
            while True:
                name = handle.readline().strip()
                if not name:
                    break
                seq = handle.readline().strip().upper()
                handle.readline()
                handle.readline()
                reads.append((name[1:].split()[0], seq))
        else:
            name = ""
            seq_parts = []
            for line in handle:
                line = line.strip()
                if line.startswith(">"):
                    if name:
                        reads.append((name, "".join(seq_parts).upper()))
                    name = line[1:].split()[0]
                    seq_parts = []
                else:
                    seq_parts.append(line)
            if name:
                reads.append((name, "".join(seq_parts).upper()))
    return reads


def read_fasta(path: Path) -> list[FastaRecord]:
    records = []
    header = ""
    seq_parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    records.append(FastaRecord(header, "".join(seq_parts).upper()))
                header = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
    if header:
        records.append(FastaRecord(header, "".join(seq_parts).upper()))
    return records


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for i in range(0, len(record.seq), 80):
                handle.write(record.seq[i : i + 80] + "\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
