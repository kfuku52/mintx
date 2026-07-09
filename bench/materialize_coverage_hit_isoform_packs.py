#!/usr/bin/env python3
"""Materialize diagnostic isoform packs from coverage-hit min-cover records."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i(?P<isoform>\d+)(?:\b|$)")
SUMMARY_FIELDS = [
    "input_records",
    "output_records",
    "packed_records",
    "supported_transcript_rows",
    "multi_record_pack_rows",
    "single_record_skipped_rows",
    "missing_record_rows",
    "duplicate_sequence_rows",
    "spacer_bases",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--coverage-hit", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--spacer-bases", type=int, default=100)
    parser.add_argument(
        "--include-single-record-packs",
        action="store_true",
        help="also emit one-record packs; by default only multi-record consolidations are emitted",
    )
    args = parser.parse_args()
    if args.spacer_bases <= 0:
        parser.error("--spacer-bases must be positive")

    records = read_fasta(args.assembly)
    packed, summary = materialize_packs(
        records,
        read_tsv(args.coverage_hit),
        args.spacer_bases,
        args.include_single_record_packs,
    )
    write_fasta(args.out, list(records.values()) + packed)
    write_summary(args.summary_out, summary)
    print(args.out)
    print(args.summary_out)
    return 0


def materialize_packs(
    records: dict[str, dict[str, str]],
    coverage_rows: list[dict[str, str]],
    spacer_bases: int,
    include_single_record_packs: bool,
) -> tuple[list[dict[str, str]], dict[str, str]]:
    next_isoform = next_isoform_indices(records)
    seen_sequences = {record["seq"] for record in records.values()}
    spacer = "N" * spacer_bases
    packed: list[dict[str, str]] = []
    supported_rows = 0
    multi_record_rows = 0
    single_record_skipped_rows = 0
    missing_record_rows = 0
    duplicate_rows = 0

    for row in coverage_rows:
        output_gene = row.get("output_gene", "")
        if not output_gene:
            continue
        for transcript, record_ids in parse_transcript_records(
            row.get("supported_transcript_min_cover_record_ids", "")
        ):
            supported_rows += 1
            if len(record_ids) <= 1 and not include_single_record_packs:
                single_record_skipped_rows += 1
                continue
            if any(record_id not in records for record_id in record_ids):
                missing_record_rows += 1
                continue
            seq = spacer.join(records[record_id]["seq"] for record_id in record_ids)
            if seq in seen_sequences:
                duplicate_rows += 1
                continue
            seen_sequences.add(seq)
            if len(record_ids) > 1:
                multi_record_rows += 1
            isoform = next_isoform[output_gene]
            next_isoform[output_gene] += 1
            packed.append(
                {
                    "name": f"{output_gene}_i{isoform}",
                    "header": (
                        f"{output_gene}_i{isoform} "
                        f"coverage_hit_isoform_pack=1 "
                        f"diagnostic_truth_transcript={transcript} "
                        f"pack_records={len(record_ids)} "
                        f"pack_parts={','.join(record_ids)}"
                    ),
                    "seq": seq,
                }
            )

    summary = {
        "input_records": str(len(records)),
        "output_records": str(len(records) + len(packed)),
        "packed_records": str(len(packed)),
        "supported_transcript_rows": str(supported_rows),
        "multi_record_pack_rows": str(multi_record_rows),
        "single_record_skipped_rows": str(single_record_skipped_rows),
        "missing_record_rows": str(missing_record_rows),
        "duplicate_sequence_rows": str(duplicate_rows),
        "spacer_bases": str(spacer_bases),
    }
    return packed, summary


def parse_transcript_records(value: str) -> list[tuple[str, list[str]]]:
    rows = []
    for part in value.split(";"):
        if not part or ":" not in part:
            continue
        transcript, records_text = part.split(":", 1)
        record_ids = [record for record in records_text.split(",") if record]
        rows.append((transcript, record_ids))
    return rows


def next_isoform_indices(records: dict[str, dict[str, str]]) -> dict[str, int]:
    next_index: dict[str, int] = {}
    for record in records.values():
        gene = record["gene"]
        isoform = int(record["isoform"]) if record["isoform"].isdigit() else 0
        next_index[gene] = max(next_index.get(gene, 1), isoform + 1)
    return next_index


def read_fasta(path: Path) -> dict[str, dict[str, str]]:
    records: dict[str, dict[str, str]] = {}
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    add_record(records, header, parts)
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        add_record(records, header, parts)
    return records


def add_record(records: dict[str, dict[str, str]], header: str, parts: list[str]) -> None:
    name = header.split()[0]
    match = ID_RE.match(name)
    records[name] = {
        "name": name,
        "header": header,
        "seq": "".join(parts).upper(),
        "gene": match.group("gene") if match else name,
        "isoform": match.group("isoform") if match else "",
    }


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_fasta(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record['header']}\n")
            seq = record["seq"]
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


def write_summary(path: Path, summary: dict[str, str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=SUMMARY_FIELDS)
        writer.writeheader()
        writer.writerow(summary)


if __name__ == "__main__":
    raise SystemExit(main())
