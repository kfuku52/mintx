#!/usr/bin/env python3
"""Materialize Swiss-Prot-gated candidate records as a replay FASTA."""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path


SUMMARY_FIELDS = [
    "status",
    "recommendation_label",
    "recommendation_source",
    "recommendation_recommended",
    "recommendation_reason",
    "filter_expression",
    "filter_field",
    "filter_direction",
    "filter_threshold",
    "base_records",
    "base_bases",
    "calibration_records",
    "candidate_records",
    "numeric_records",
    "selected_records",
    "selected_bases",
    "missing_candidate_fasta_records",
    "missing_candidate_sequence_records",
    "output_records",
    "output_bases",
]

SELECTED_FIELDS = [
    "candidate_label",
    "run_label",
    "record_id",
    "output_id",
    "sequence_bases",
    "filter_expression",
    "filter_value",
    "protein_guidance_class",
    "top_accession",
    "top_subject",
    "top_bitscore",
    "top_bitscore_margin",
    "top_query_cover_fraction",
    "truth_status",
    "truth_class",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", required=True, help="Swiss-Prot calibration records TSV")
    parser.add_argument("--recommendation", required=True, help="Swiss-Prot gate recommendation TSV")
    parser.add_argument(
        "--candidate-fasta",
        action="append",
        default=[],
        help="candidate FASTA as LABEL=PATH; may be repeated",
    )
    parser.add_argument("--base-assembly", help="optional base assembly FASTA to prepend")
    parser.add_argument("--out", required=True, help="replay FASTA output")
    parser.add_argument("--selected-out", help="selected candidate TSV output")
    parser.add_argument("--summary-out", help="single-row replay summary TSV output")
    parser.add_argument(
        "--require-recommendation",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="skip replay unless the recommendation row has recommended=true",
    )
    args = parser.parse_args()

    recommendation = preferred_recommendation_row(Path(args.recommendation))
    records = read_tsv(Path(args.records))
    candidate_fastas = read_candidate_fastas(args.candidate_fasta)
    base_records = read_fasta(Path(args.base_assembly)) if args.base_assembly else []

    summary = empty_summary()
    summary["base_records"] = str(len(base_records))
    summary["base_bases"] = str(sum(len(seq) for _header, seq in base_records))
    summary["calibration_records"] = str(len(records))
    summary["candidate_records"] = str(sum(len(records_by_id) for records_by_id in candidate_fastas.values()))

    if recommendation is None:
        summary["status"] = "missing_recommendation"
        write_outputs(args, [], base_records, summary)
        return 0

    recommended = recommendation.get("recommended", "")
    summary["recommendation_label"] = recommendation.get("label", "")
    summary["recommendation_source"] = recommendation.get("source", "")
    summary["recommendation_recommended"] = recommended
    summary["recommendation_reason"] = recommendation.get("reason", "")
    summary["filter_expression"] = recommendation.get("filter_expression", "")
    summary["filter_field"] = recommendation.get("field", "")
    summary["filter_direction"] = recommendation.get("direction", "")
    summary["filter_threshold"] = recommendation.get("threshold", "")

    if args.require_recommendation and not parse_bool(recommended):
        summary["status"] = "no_recommendation"
        write_outputs(args, [], base_records, summary)
        return 0

    selected, selection_summary = select_records(records, candidate_fastas, recommendation)
    summary.update(selection_summary)
    if selected:
        summary["status"] = "ok"
    else:
        summary["status"] = "no_selected_records"
    write_outputs(args, selected, base_records, summary)
    return 0


def select_records(
    records: list[dict[str, str]],
    candidate_fastas: dict[str, dict[str, tuple[str, str]]],
    recommendation: dict[str, str],
) -> tuple[list[dict[str, str]], dict[str, str]]:
    field = recommendation.get("field", "")
    direction = recommendation.get("direction", "")
    threshold = parse_float(recommendation.get("threshold", ""))
    selected: list[dict[str, str]] = []
    numeric_records = 0
    missing_fasta = 0
    missing_sequence = 0
    selected_bases = 0
    if not field or not direction or threshold is None:
        return selected, {
            "numeric_records": "0",
            "selected_records": "0",
            "selected_bases": "0",
            "missing_candidate_fasta_records": "0",
            "missing_candidate_sequence_records": "0",
        }
    filter_expression = recommendation.get("filter_expression", "")
    recommendation_label = recommendation.get("label", "")
    recommendation_source = recommendation.get("source", "")
    for record in records:
        if recommendation_label and record.get("run_label", "") != recommendation_label:
            continue
        if recommendation_source and record.get("source", "") != recommendation_source:
            continue
        value = parse_float(record.get(field, ""))
        if value is None:
            continue
        numeric_records += 1
        if not compare_value(value, direction, threshold):
            continue
        label = record.get("candidate_label", "")
        record_id = record.get("record_id", "")
        fasta_records = candidate_fastas.get(label)
        if fasta_records is None:
            missing_fasta += 1
            continue
        fasta_record = fasta_records.get(record_id)
        if fasta_record is None:
            missing_sequence += 1
            continue
        _header, sequence = fasta_record
        selected_bases += len(sequence)
        out = {
            field_name: record.get(field_name, "")
            for field_name in SELECTED_FIELDS
        }
        out["candidate_label"] = label
        out["run_label"] = record.get("run_label", "")
        out["record_id"] = record_id
        out["output_id"] = f"swissprot_candidate_replay_{len(selected) + 1}"
        out["sequence"] = sequence
        out["sequence_bases"] = str(len(sequence))
        out["filter_expression"] = filter_expression
        out["filter_value"] = format_float(value)
        selected.append(out)
    return selected, {
        "numeric_records": str(numeric_records),
        "selected_records": str(len(selected)),
        "selected_bases": str(selected_bases),
        "missing_candidate_fasta_records": str(missing_fasta),
        "missing_candidate_sequence_records": str(missing_sequence),
    }


def write_outputs(
    args: argparse.Namespace,
    selected: list[dict[str, str]],
    base_records: list[tuple[str, str]],
    summary: dict[str, str],
) -> None:
    output_records = list(base_records)
    for row in selected:
        header = " ".join(
            [
                row["output_id"],
                f"candidate_label={sanitize_header_value(row['candidate_label'])}",
                f"record_id={sanitize_header_value(row['record_id'])}",
                f"filter={sanitize_header_value(row['filter_expression'])}",
            ]
        )
        output_records.append((header, row["sequence"]))
    summary["output_records"] = str(len(output_records))
    summary["output_bases"] = str(sum(len(seq) for _header, seq in output_records))
    write_fasta(Path(args.out), output_records)
    if args.selected_out:
        selected_rows = [
            {field: row.get(field, "") for field in SELECTED_FIELDS}
            for row in selected
        ]
        write_tsv(Path(args.selected_out), selected_rows, SELECTED_FIELDS)
    if args.summary_out:
        write_tsv(Path(args.summary_out), [summary], SUMMARY_FIELDS)


def empty_summary() -> dict[str, str]:
    return {field: "0" for field in SUMMARY_FIELDS}


def preferred_recommendation_row(path: Path) -> dict[str, str] | None:
    rows = read_tsv(path)
    if not rows:
        return None
    for row in rows:
        if parse_bool(row.get("recommended", "")):
            return row
    return rows[0]


def read_tsv(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_candidate_fastas(specs: list[str]) -> dict[str, dict[str, tuple[str, str]]]:
    out: dict[str, dict[str, tuple[str, str]]] = {}
    for spec in specs:
        if "=" not in spec:
            raise SystemExit(f"--candidate-fasta must use LABEL=PATH, got {spec}")
        label, raw_path = spec.split("=", 1)
        if not label or not raw_path:
            raise SystemExit(f"--candidate-fasta must use non-empty LABEL=PATH, got {spec}")
        out[label] = {
            header.split()[0]: (header, sequence)
            for header, sequence in read_fasta(Path(raw_path))
        }
    return out


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    if not path.exists():
        return records
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(parts)))
                header = line[1:].strip()
                parts = []
            else:
                parts.append(line.strip())
    if header:
        records.append((header, "".join(parts)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for header, sequence in records:
            handle.write(f">{header}\n")
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def compare_value(value: float, direction: str, threshold: float) -> bool:
    if direction == ">=":
        return value >= threshold
    if direction == "<=":
        return value <= threshold
    if direction == ">":
        return value > threshold
    if direction == "<":
        return value < threshold
    if direction in {"=", "=="}:
        return value == threshold
    raise SystemExit(f"unsupported recommendation direction: {direction}")


def parse_float(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_bool(value: str) -> bool:
    return value.strip().lower() in {"1", "true", "yes", "y"}


def format_float(value: float) -> str:
    return f"{value:.6f}"


def sanitize_header_value(value: str) -> str:
    return re.sub(r"\s+", "_", value or "na")


if __name__ == "__main__":
    raise SystemExit(main())
