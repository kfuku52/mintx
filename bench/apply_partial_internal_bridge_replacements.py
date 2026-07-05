#!/usr/bin/env python3
"""Apply partial-internal bridge endpoint replacement/suppression candidates."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path


SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "output_records",
    "output_bases",
    "suppressed_records",
    "suppressed_bases",
    "deferred_suppression_records",
    "deferred_suppression_record_names",
    "suppression_recommendations",
    "candidate_rows",
    "suppressed_record_names",
    "assembly",
    "replacement_candidates",
    "out",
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
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--replacement-candidates", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument(
        "--suppress-recommendation",
        action="append",
        default=None,
        help="candidate recommendation to suppress; may be repeated",
    )
    args = parser.parse_args()

    suppress_recommendations = args.suppress_recommendation or [
        "automatic_suppression_candidate"
    ]
    records = read_fasta(args.assembly)
    candidates = read_tsv(args.replacement_candidates)
    suppress, deferred = suppress_records(candidates, set(suppress_recommendations))
    output_records = [record for record in records if record.name not in suppress]
    write_fasta(args.out, output_records)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                records,
                output_records,
                suppress,
                deferred,
                candidates,
                suppress_recommendations,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    print(args.out)
    print(args.summary_out)
    return 0


def suppress_records(
    candidates: list[dict[str, str]], recommendations: set[str]
) -> tuple[set[str], set[str]]:
    requested = {
        row.get("endpoint_record", "")
        for row in candidates
        if row.get("recommendation", "") in recommendations and row.get("endpoint_record", "")
    }
    if not any(has_container_fields(row) for row in candidates):
        return requested, set()

    stable = set()
    deferred = set()
    for row in candidates:
        endpoint = row.get("endpoint_record", "")
        if endpoint not in requested:
            continue
        containers = required_remaining_containers(row)
        if containers - requested:
            stable.add(endpoint)
        else:
            deferred.add(endpoint)
    return stable, deferred


def has_container_fields(row: dict[str, str]) -> bool:
    return any(
        field in row
        for field in (
            "containing_nonbridge_records",
            "containing_bridge_records",
            "containing_records",
        )
    )


def required_remaining_containers(row: dict[str, str]) -> set[str]:
    recommendation = row.get("recommendation", "")
    if recommendation == "automatic_suppression_candidate":
        return split_names(row.get("containing_nonbridge_records", ""))
    if recommendation in {
        "bridge_pair_validated_suppression_candidate",
        "bridge_pair_count_validated_suppression_candidate",
        "guarded_suppression_candidate",
    }:
        return split_names(row.get("containing_bridge_records", ""))
    return split_names(row.get("containing_records", ""))


def split_names(raw: str) -> set[str]:
    return {name for name in raw.split(";") if name}


def summary_row(
    input_records: list[FastaRecord],
    output_records: list[FastaRecord],
    suppress: set[str],
    deferred: set[str],
    candidates: list[dict[str, str]],
    suppress_recommendations: list[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    suppressed_records = [record for record in input_records if record.name in suppress]
    return {
        "input_records": str(len(input_records)),
        "input_bases": str(sum(len(record.seq) for record in input_records)),
        "output_records": str(len(output_records)),
        "output_bases": str(sum(len(record.seq) for record in output_records)),
        "suppressed_records": str(len(suppressed_records)),
        "suppressed_bases": str(sum(len(record.seq) for record in suppressed_records)),
        "deferred_suppression_records": str(len(deferred)),
        "deferred_suppression_record_names": ";".join(sorted(deferred)),
        "suppression_recommendations": ";".join(suppress_recommendations),
        "candidate_rows": str(len(candidates)),
        "suppressed_record_names": ";".join(record.name for record in suppressed_records),
        "assembly": str(args.assembly),
        "replacement_candidates": str(args.replacement_candidates),
        "out": str(args.out),
    }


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


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


if __name__ == "__main__":
    raise SystemExit(main())
