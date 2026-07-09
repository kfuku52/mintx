#!/usr/bin/env python3
"""Summarize source/sink rescue records against assembly and call quality.

This diagnostic focuses on the Cycle790 observation that source_sink_rescue
records are often uncontained by strict sequence evaluation, yet some still
support useful gene/isoform calls. It joins FASTA header signals,
evaluate_sim.py per-record rows, and evaluate_gene_isoform_calls.py per-record
rows so keep/drop rules can be designed without using truth at runtime.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


RECORD_FIELDS = [
    "record",
    "component",
    "isoform_index",
    "status",
    "assigned",
    "truth_gene",
    "truth_transcript",
    "record_kmer_fraction",
    "transcript_kmer_fraction",
    "best_truth_kmer_coverage",
    "truth_kmer_precision",
    "length",
    "min_bridge_support",
    "bridge_support_sum",
    "mean_cov",
    "same_component_records",
    "same_component_rescue_records",
    "same_component_nonrescue_records",
    "same_component_stronger_nonrescue_records",
    "max_nonrescue_bridge_support_sum",
    "max_nonrescue_mean_cov",
    "bridge_sum_fraction_of_best_nonrescue",
    "mean_cov_fraction_of_best_nonrescue",
    "header",
]


RULE_FIELDS = [
    "rule",
    "drop_records",
    "drop_assigned",
    "drop_unassigned",
    "drop_unique_truth_transcripts",
    "kept_records",
    "kept_assigned",
    "kept_unassigned",
    "kept_unique_truth_transcripts",
    "example_dropped_assigned",
]


HEADER_KV_RE = re.compile(r"(?P<key>[A-Za-z_][A-Za-z0-9_]*)=(?P<value>[^\s]+)")
ID_RE = re.compile(r"^MinTx_c(?P<component>\d+)_g\d+_i(?P<isoform>\d+)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--per-record", type=Path, required=True)
    parser.add_argument("--gene-per-record", type=Path, required=True)
    parser.add_argument("--records-out", type=Path, required=True)
    parser.add_argument("--rules-out", type=Path, required=True)
    parser.add_argument("--example-limit", type=int, default=5)
    args = parser.parse_args()

    headers = read_fasta_headers(args.assembly)
    sim_rows = {row["record"]: row for row in read_tsv(args.per_record)}
    gene_rows = {row["record_id"]: row for row in read_tsv(args.gene_per_record)}
    component_rows = build_component_context(headers)
    records = []
    for record, header in headers.items():
        if not has_source_sink_rescue(header):
            continue
        records.append(build_record(record, header, sim_rows, gene_rows, component_rows))

    write_tsv(args.records_out, records, RECORD_FIELDS)
    write_tsv(args.rules_out, build_rule_rows(records, args.example_limit), RULE_FIELDS)
    print(args.records_out)
    print(args.rules_out)
    return 0


def read_fasta_headers(path: Path) -> dict[str, str]:
    headers: dict[str, str] = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith(">"):
                header = line[1:].strip()
                headers[header.split()[0]] = header
    return headers


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def build_component_context(headers: dict[str, str]) -> dict[str, dict[str, float]]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record, header in headers.items():
        component = component_id(record)
        if not component:
            continue
        grouped[component].append({"record": record, "header": header, **header_features(header)})
    context: dict[str, dict[str, float]] = {}
    for component, rows in grouped.items():
        nonrescue = [row for row in rows if not has_source_sink_rescue(row["header"])]
        context[component] = {
            "same_component_records": float(len(rows)),
            "same_component_rescue_records": float(
                sum(has_source_sink_rescue(row["header"]) for row in rows)
            ),
            "same_component_nonrescue_records": float(len(nonrescue)),
            "max_nonrescue_bridge_support_sum": max(
                [number(row.get("bridge_support_sum", "")) for row in nonrescue] or [0.0]
            ),
            "max_nonrescue_mean_cov": max(
                [number(row.get("mean_cov", "")) for row in nonrescue] or [0.0]
            ),
        }
    return context


def build_record(
    record: str,
    header: str,
    sim_rows: dict[str, dict[str, str]],
    gene_rows: dict[str, dict[str, str]],
    component_rows: dict[str, dict[str, float]],
) -> dict[str, str]:
    sim = sim_rows.get(record, {})
    gene = gene_rows.get(record, {})
    features = header_features(header)
    component = component_id(record)
    context = component_rows.get(component, {})
    bridge_sum = number(features.get("bridge_support_sum", ""))
    mean_cov = number(features.get("mean_cov", ""))
    max_nonrescue_bridge = context.get("max_nonrescue_bridge_support_sum", 0.0)
    max_nonrescue_cov = context.get("max_nonrescue_mean_cov", 0.0)
    stronger_nonrescue = int(
        context.get("same_component_nonrescue_records", 0.0) > 0
        and (
            max_nonrescue_bridge > bridge_sum
            or (max_nonrescue_bridge == bridge_sum and max_nonrescue_cov > mean_cov)
        )
    )
    return {
        "record": record,
        "component": component,
        "isoform_index": isoform_index(record),
        "status": sim.get("status", ""),
        "assigned": gene.get("assigned", ""),
        "truth_gene": gene.get("truth_gene", ""),
        "truth_transcript": gene.get("truth_transcript", ""),
        "record_kmer_fraction": gene.get("record_kmer_fraction", ""),
        "transcript_kmer_fraction": gene.get("transcript_kmer_fraction", ""),
        "best_truth_kmer_coverage": sim.get("best_truth_kmer_coverage", ""),
        "truth_kmer_precision": sim.get("truth_kmer_precision", ""),
        "length": sim.get("length", features.get("len", "")),
        "min_bridge_support": features.get("min_bridge_support", ""),
        "bridge_support_sum": features.get("bridge_support_sum", ""),
        "mean_cov": features.get("mean_cov", ""),
        "same_component_records": fmt_int(context.get("same_component_records", 0.0)),
        "same_component_rescue_records": fmt_int(context.get("same_component_rescue_records", 0.0)),
        "same_component_nonrescue_records": fmt_int(
            context.get("same_component_nonrescue_records", 0.0)
        ),
        "same_component_stronger_nonrescue_records": str(stronger_nonrescue),
        "max_nonrescue_bridge_support_sum": fmt_float(max_nonrescue_bridge),
        "max_nonrescue_mean_cov": fmt_float(max_nonrescue_cov),
        "bridge_sum_fraction_of_best_nonrescue": fmt_float(ratio(bridge_sum, max_nonrescue_bridge)),
        "mean_cov_fraction_of_best_nonrescue": fmt_float(ratio(mean_cov, max_nonrescue_cov)),
        "header": header,
    }


def build_rule_rows(records: list[dict[str, str]], example_limit: int) -> list[dict[str, str]]:
    candidates = [
        ("all_source_sink_rescue", lambda row: True),
        ("isoform_index>1", lambda row: number(row["isoform_index"]) > 1),
        (
            "stronger_nonrescue_same_component",
            lambda row: row["same_component_stronger_nonrescue_records"] == "1",
        ),
        (
            "stronger_nonrescue_and_isoform_index>1",
            lambda row: row["same_component_stronger_nonrescue_records"] == "1"
            and number(row["isoform_index"]) > 1,
        ),
        (
            "bridge_sum_fraction<0.75",
            lambda row: has_number(row["bridge_sum_fraction_of_best_nonrescue"])
            and number(row["bridge_sum_fraction_of_best_nonrescue"]) < 0.75,
        ),
        (
            "transcript_kmer_fraction<0.70",
            lambda row: has_number(row["transcript_kmer_fraction"])
            and number(row["transcript_kmer_fraction"]) < 0.70,
        ),
    ]
    return [summarize_rule(name, pred, records, example_limit) for name, pred in candidates]


def summarize_rule(name: str, pred, records: list[dict[str, str]], example_limit: int) -> dict[str, str]:
    dropped = [row for row in records if pred(row)]
    kept = [row for row in records if not pred(row)]
    return {
        "rule": name,
        "drop_records": str(len(dropped)),
        "drop_assigned": str(sum(is_assigned(row) for row in dropped)),
        "drop_unassigned": str(sum(not is_assigned(row) for row in dropped)),
        "drop_unique_truth_transcripts": str(unique_truth_transcripts(dropped)),
        "kept_records": str(len(kept)),
        "kept_assigned": str(sum(is_assigned(row) for row in kept)),
        "kept_unassigned": str(sum(not is_assigned(row) for row in kept)),
        "kept_unique_truth_transcripts": str(unique_truth_transcripts(kept)),
        "example_dropped_assigned": ",".join(
            row["record"] for row in dropped if is_assigned(row)
        ),
    }


def header_features(header: str) -> dict[str, str]:
    return {match.group("key"): match.group("value") for match in HEADER_KV_RE.finditer(header)}


def has_source_sink_rescue(header: str) -> bool:
    return "source_sink_rescue:" in header


def component_id(record: str) -> str:
    match = ID_RE.match(record)
    return match.group("component") if match else ""


def isoform_index(record: str) -> str:
    match = ID_RE.match(record)
    return match.group("isoform") if match else ""


def is_assigned(row: dict[str, str]) -> bool:
    return row.get("assigned") not in {"", "0", "false", "False", "FALSE"}


def unique_truth_transcripts(rows: list[dict[str, str]]) -> int:
    return len({row.get("truth_transcript", "") for row in rows if row.get("truth_transcript", "")})


def number(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


def has_number(value: str) -> bool:
    try:
        float(value)
    except ValueError:
        return False
    return True


def ratio(num: float, den: float) -> float:
    return num / den if den else 0.0


def fmt_float(value: float) -> str:
    return f"{value:.6f}"


def fmt_int(value: float) -> str:
    return str(int(value))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
