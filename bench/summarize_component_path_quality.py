#!/usr/bin/env python3
"""Summarize truth-free component-path signals against per-record quality.

This diagnostic joins evaluate_sim.py --per-record-out rows with MinTx FASTA
headers and reports whether header-visible signals such as source_sink_rescue,
bridge support, graph-fill edges, and read-terminal extension tags are enriched
among uncontained records. The intent is to design an assembly-time isoform
acceptance gate without using truth labels at runtime.
"""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


FEATURE_FIELDS = [
    "record",
    "status",
    "length",
    "truth_kmer_precision",
    "best_truth_kmer_coverage",
    "component",
    "gene",
    "isoform",
    "len",
    "unitigs",
    "parts",
    "component_anchor_parts",
    "junction_parts",
    "stitch_edges",
    "bridge_edges",
    "graph_fill_edges",
    "min_bridge_support",
    "bridge_support_sum",
    "mean_cov",
    "source_sink_rescue",
    "source_sink_selected_tail",
    "read_terminal_prefix",
    "read_terminal_suffix",
    "path_tag",
    "header",
]


SUMMARY_FIELDS = [
    "group",
    "records",
    "truth_contained",
    "uncontained",
    "uncontained_rate",
    "mean_truth_kmer_precision",
    "mean_best_truth_kmer_coverage",
    "median_min_bridge_support",
    "median_bridge_support_sum",
    "median_mean_cov",
    "example_uncontained_records",
]


THRESHOLD_FIELDS = [
    "rule",
    "drop_records",
    "drop_uncontained",
    "drop_truth_contained",
    "kept_records",
    "kept_uncontained",
    "kept_truth_contained",
    "drop_uncontained_rate",
    "kept_uncontained_rate",
    "example_dropped_uncontained_records",
]


HEADER_KV_RE = re.compile(r"(?P<key>[A-Za-z_][A-Za-z0-9_]*)=(?P<value>[^\s]+)")
ID_RE = re.compile(r"^MinTx_c(?P<component>\d+)_g(?P<gene>\d+)_i(?P<isoform>\d+)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--per-record", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--features-out", type=Path)
    parser.add_argument("--thresholds-out", type=Path)
    parser.add_argument("--example-limit", type=int, default=5)
    args = parser.parse_args()

    headers = read_fasta_headers(args.assembly)
    records = []
    for row in read_tsv(args.per_record):
        record = row.get("record", "")
        header = headers.get(record, "")
        features = extract_features(record, header)
        records.append(
            {
                "record": record,
                "status": row.get("status", ""),
                "length": row.get("length", ""),
                "truth_kmer_precision": row.get("truth_kmer_precision", ""),
                "best_truth_kmer_coverage": row.get("best_truth_kmer_coverage", ""),
                **features,
                "header": header,
            }
        )

    summary_rows = build_summary(records, args.example_limit)
    write_tsv(args.summary_out, summary_rows, SUMMARY_FIELDS)
    if args.features_out:
        write_tsv(args.features_out, records, FEATURE_FIELDS)
    if args.thresholds_out:
        write_tsv(args.thresholds_out, build_thresholds(records, args.example_limit), THRESHOLD_FIELDS)

    print(args.summary_out)
    if args.features_out:
        print(args.features_out)
    if args.thresholds_out:
        print(args.thresholds_out)
    return 0


def read_fasta_headers(path: Path) -> dict[str, str]:
    headers: dict[str, str] = {}
    with path.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            header = line[1:].strip()
            headers[header.split()[0]] = header
    return headers


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def extract_features(record: str, header: str) -> dict[str, str]:
    kv = {match.group("key"): match.group("value") for match in HEADER_KV_RE.finditer(header)}
    match = ID_RE.match(record)
    path = kv.get("path", "")
    path_tag = path.split(":", 1)[0] if ":" in path else "plain"
    read_terminal_prefix = pipe_value(header, "read_terminal_prefix") or kv.get("read_terminal_prefix", "0")
    read_terminal_suffix = pipe_value(header, "read_terminal_suffix") or kv.get("read_terminal_suffix", "0")
    return {
        "component": match.group("component") if match else "",
        "gene": match.group("gene") if match else "",
        "isoform": match.group("isoform") if match else "",
        "len": kv.get("len", ""),
        "unitigs": kv.get("unitigs", ""),
        "parts": kv.get("parts", ""),
        "component_anchor_parts": kv.get("component_anchor_parts", ""),
        "junction_parts": kv.get("junction_parts", ""),
        "stitch_edges": kv.get("stitch_edges", ""),
        "bridge_edges": kv.get("bridge_edges", ""),
        "graph_fill_edges": kv.get("graph_fill_edges", ""),
        "min_bridge_support": kv.get("min_bridge_support", ""),
        "bridge_support_sum": kv.get("bridge_support_sum", ""),
        "mean_cov": kv.get("mean_cov", ""),
        "source_sink_rescue": bool_text(path.startswith("source_sink_rescue:")),
        "source_sink_selected_tail": bool_text(path.startswith("source_sink_selected_tail_")),
        "read_terminal_prefix": read_terminal_prefix,
        "read_terminal_suffix": read_terminal_suffix,
        "path_tag": path_tag,
    }


def pipe_value(header: str, key: str) -> str:
    needle = f"|{key}="
    if needle not in header:
        return ""
    tail = header.split(needle, 1)[1]
    return tail.split("|", 1)[0].split(None, 1)[0]


def build_summary(records: list[dict[str, str]], example_limit: int) -> list[dict[str, str]]:
    groups: dict[str, list[dict[str, str]]] = defaultdict(list)
    groups["all"] = records
    for row in records:
        groups[f"path_tag:{row['path_tag']}"].append(row)
        groups[f"source_sink_rescue:{row['source_sink_rescue']}"].append(row)
        groups[f"read_terminal_prefix:{truthy(row['read_terminal_prefix'])}"].append(row)
        groups[f"graph_fill_edges:{truthy(row['graph_fill_edges'])}"].append(row)
        if row.get("component"):
            groups[f"component:{row['component']}"].append(row)

    rows = [summarize_group(name, group, example_limit) for name, group in groups.items()]
    return sorted(rows, key=lambda row: (-int(row["uncontained"]), row["group"]))


def summarize_group(name: str, rows: list[dict[str, str]], example_limit: int) -> dict[str, str]:
    uncontained = [row for row in rows if row.get("status") != "truth_contained"]
    truth_contained = len(rows) - len(uncontained)
    examples = [row["record"] for row in uncontained[:example_limit]]
    return {
        "group": name,
        "records": str(len(rows)),
        "truth_contained": str(truth_contained),
        "uncontained": str(len(uncontained)),
        "uncontained_rate": fmt_float(ratio(len(uncontained), len(rows))),
        "mean_truth_kmer_precision": fmt_float(mean(number(row.get("truth_kmer_precision", "")) for row in rows)),
        "mean_best_truth_kmer_coverage": fmt_float(
            mean(number(row.get("best_truth_kmer_coverage", "")) for row in rows)
        ),
        "median_min_bridge_support": fmt_float(median(number(row.get("min_bridge_support", "")) for row in rows)),
        "median_bridge_support_sum": fmt_float(median(number(row.get("bridge_support_sum", "")) for row in rows)),
        "median_mean_cov": fmt_float(median(number(row.get("mean_cov", "")) for row in rows)),
        "example_uncontained_records": ",".join(examples),
    }


def build_thresholds(records: list[dict[str, str]], example_limit: int) -> list[dict[str, str]]:
    candidates = [
        ("source_sink_rescue", lambda row: truthy(row.get("source_sink_rescue", ""))),
        ("path_tag=source_sink_rescue", lambda row: row.get("path_tag") == "source_sink_rescue"),
        (
            "min_bridge_support<=2",
            lambda row: has_number(row.get("min_bridge_support", "")) and number(row.get("min_bridge_support", "")) <= 2,
        ),
        (
            "min_bridge_support<=5",
            lambda row: has_number(row.get("min_bridge_support", "")) and number(row.get("min_bridge_support", "")) <= 5,
        ),
        ("mean_cov<60", lambda row: has_number(row.get("mean_cov", "")) and number(row.get("mean_cov", "")) < 60),
        (
            "bridge_support_sum<500",
            lambda row: has_number(row.get("bridge_support_sum", "")) and number(row.get("bridge_support_sum", "")) < 500,
        ),
        ("isoform_index>1", lambda row: number(row.get("isoform", "")) > 1),
        (
            "source_sink_rescue|min_bridge_support<=2",
            lambda row: truthy(row.get("source_sink_rescue", ""))
            or (has_number(row.get("min_bridge_support", "")) and number(row.get("min_bridge_support", "")) <= 2),
        ),
    ]
    return [summarize_threshold(name, pred, records, example_limit) for name, pred in candidates]


def summarize_threshold(name: str, pred, records: list[dict[str, str]], example_limit: int) -> dict[str, str]:
    dropped = [row for row in records if pred(row)]
    kept = [row for row in records if not pred(row)]
    dropped_uncontained = [row for row in dropped if row.get("status") != "truth_contained"]
    dropped_contained = len(dropped) - len(dropped_uncontained)
    kept_uncontained = [row for row in kept if row.get("status") != "truth_contained"]
    kept_contained = len(kept) - len(kept_uncontained)
    return {
        "rule": name,
        "drop_records": str(len(dropped)),
        "drop_uncontained": str(len(dropped_uncontained)),
        "drop_truth_contained": str(dropped_contained),
        "kept_records": str(len(kept)),
        "kept_uncontained": str(len(kept_uncontained)),
        "kept_truth_contained": str(kept_contained),
        "drop_uncontained_rate": fmt_float(ratio(len(dropped_uncontained), len(dropped))),
        "kept_uncontained_rate": fmt_float(ratio(len(kept_uncontained), len(kept))),
        "example_dropped_uncontained_records": ",".join(row["record"] for row in dropped_uncontained[:example_limit]),
    }


def bool_text(value: bool) -> str:
    return "1" if value else "0"


def truthy(value: str) -> bool:
    return value not in {"", "0", "0.0", "false", "False", "FALSE"}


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


def ratio(num: int, den: int) -> float:
    return num / den if den else 0.0


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def median(values) -> float:
    vals = sorted(values)
    if not vals:
        return 0.0
    mid = len(vals) // 2
    if len(vals) % 2:
        return vals[mid]
    return (vals[mid - 1] + vals[mid]) / 2.0


def fmt_float(value: float) -> str:
    return f"{value:.6f}"


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
