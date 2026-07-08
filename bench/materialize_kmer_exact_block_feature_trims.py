#!/usr/bin/env python3
"""Materialize exact-block trims selected by truth-free feature rules."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "selected_rows",
    "rule_selected_rows",
    "appended_records",
    "appended_bases",
    "duplicate_records",
    "missing_source_records",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--selected", required=True, help="rule selected TSV")
    parser.add_argument("--out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument("--record-prefix", default="kmer_exact_block_feature_trim")
    args = parser.parse_args()

    records = read_fasta(Path(args.assembly))
    rows = read_tsv(Path(args.selected))
    output_records = list(records)
    sequence_seen = {sequence for _, sequence in output_records}
    appended: list[tuple[str, str]] = []
    duplicate_records = 0
    missing_source_records = 0
    rule_selected_rows = 0
    for row in rows:
        if row.get("rule_selected") != "1":
            continue
        rule_selected_rows += 1
        source_sequence = record_sequence(records, row.get("source_record", ""))
        if not source_sequence:
            missing_source_records += 1
            continue
        trim_left = parse_int(row.get("trim_left", "0"))
        trim_right = parse_int(row.get("trim_right", "0"))
        if trim_left + trim_right >= len(source_sequence):
            continue
        trimmed = source_sequence[trim_left : len(source_sequence) - trim_right]
        if trimmed in sequence_seen:
            duplicate_records += 1
            continue
        sequence_seen.add(trimmed)
        name = trim_record_name(args.record_prefix, row)
        output_records.append((name, trimmed))
        appended.append((name, trimmed))

    write_fasta(Path(args.out), output_records)
    write_summary(
        Path(args.summary_out),
        {
            "input_records": str(len(records)),
            "input_bases": str(sum(len(sequence) for _, sequence in records)),
            "selected_rows": str(len(rows)),
            "rule_selected_rows": str(rule_selected_rows),
            "appended_records": str(len(appended)),
            "appended_bases": str(sum(len(sequence) for _, sequence in appended)),
            "duplicate_records": str(duplicate_records),
            "missing_source_records": str(missing_source_records),
        },
    )
    return 0


def trim_record_name(prefix: str, row: dict[str, str]) -> str:
    source = row.get("source_record", "unknown").split()[0]
    transcript = row.get("transcript", "unknown")
    left = parse_int(row.get("trim_left", "0"))
    right = parse_int(row.get("trim_right", "0"))
    return f"{prefix}|source={source}|transcript={transcript}|left={left}|right={right}"


def record_sequence(records: list[tuple[str, str]], source_name: str) -> str:
    source_id = source_name.split()[0] if source_name.split() else ""
    for name, sequence in records:
        if name.split()[0] == source_id:
            return sequence
    return ""


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records.append((name, "".join(chunks).upper()))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for idx in range(0, len(sequence), 80):
                handle.write(sequence[idx : idx + 80] + "\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_summary(path: Path, row: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=SUMMARY_FIELDS)
        writer.writeheader()
        writer.writerow(row)


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
