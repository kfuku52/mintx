#!/usr/bin/env python3
"""Summarize source_sink_rescue prefix-family pairs.

The diagnostic groups rescue records by component and terminal suffix family,
then compares different prefix families within the same group.  Truth labels
from gene/isoform per-record tables are optional and used only for offline
calibration.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import re
from collections import Counter, defaultdict
from pathlib import Path


HEADER_KV_RE = re.compile(r"(?P<key>[A-Za-z_][A-Za-z0-9_]*)=(?P<value>[^\s]+)")
ID_RE = re.compile(r"^MinTx_c(?P<component>\d+)_g\d+_i(?P<isoform>\d+)")

PAIR_FIELDS = [
    "component",
    "suffix3",
    "left_record",
    "right_record",
    "left_prefix3",
    "right_prefix3",
    "same_prefix3",
    "left_isoform_index",
    "right_isoform_index",
    "left_truth_transcript",
    "right_truth_transcript",
    "same_truth_transcript",
    "left_truth_gene",
    "right_truth_gene",
    "same_truth_gene",
    "left_len",
    "right_len",
    "len_ratio",
    "left_bridge_support_sum",
    "right_bridge_support_sum",
    "bridge_support_sum_ratio",
    "left_mean_cov",
    "right_mean_cov",
    "mean_cov_ratio",
    "shared_unitigs",
    "union_unitigs",
    "unitig_jaccard",
    "shared_ordered_prefix",
    "shared_ordered_suffix",
    "left_path_unitigs",
    "right_path_unitigs",
]

SUMMARY_FIELDS = [
    "seed",
    "component",
    "suffix3",
    "rescue_records",
    "prefix_families",
    "pair_count",
    "same_truth_pairs",
    "different_truth_pairs",
    "max_same_truth_jaccard",
    "max_different_truth_jaccard",
    "min_same_truth_jaccard",
    "min_different_truth_jaccard",
    "max_same_truth_len_ratio",
    "max_different_truth_len_ratio",
    "example_same_truth_pair",
    "example_different_truth_pair",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--gene-per-record", type=Path)
    parser.add_argument("--seed", default="")
    parser.add_argument("--pairs-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    args = parser.parse_args()

    truth_rows = read_gene_rows(args.gene_per_record) if args.gene_per_record else {}
    records = [
        enrich_record(record, truth_rows.get(record["name"], {}))
        for record in read_fasta(args.assembly)
        if has_source_sink_rescue(record["header"])
    ]
    pairs = build_pairs(records)
    summary = summarize_groups(args.seed, records, pairs)
    write_tsv(args.pairs_out, pairs, PAIR_FIELDS)
    write_tsv(args.summary_out, summary, SUMMARY_FIELDS)
    print(args.pairs_out)
    print(args.summary_out)
    return 0


def read_fasta(path: Path) -> list[dict[str, str]]:
    records = []
    header = None
    seq_parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append(record_from_parts(header, seq_parts))
                header = line[1:].strip()
                seq_parts = []
            else:
                seq_parts.append(line.strip())
    if header is not None:
        records.append(record_from_parts(header, seq_parts))
    return records


def record_from_parts(header: str, seq_parts: list[str]) -> dict[str, str]:
    name = header.split()[0]
    features = header_features(header)
    unitigs = path_unitigs(features.get("path", ""))
    component, isoform = parse_id(name)
    return {
        "name": name,
        "header": header,
        "seq": "".join(seq_parts),
        "component": component,
        "isoform": isoform,
        "len": features.get("len", str(len("".join(seq_parts)))),
        "bridge_support_sum": features.get("bridge_support_sum", "0"),
        "mean_cov": features.get("mean_cov", "0"),
        "path_unitigs": unitigs,
        "prefix3": ",".join(unitigs[:3]),
        "suffix3": ",".join(unitigs[-3:]),
    }


def enrich_record(record: dict[str, str], truth: dict[str, str]) -> dict[str, str]:
    result = dict(record)
    result["truth_transcript"] = truth.get("truth_transcript", "")
    result["truth_gene"] = truth.get("truth_gene", "")
    return result


def read_gene_rows(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {row.get("record_id", ""): row for row in rows}


def build_pairs(records: list[dict[str, str]]) -> list[dict[str, str]]:
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for record in records:
        grouped[(record["component"], record["suffix3"])].append(record)
    pair_rows = []
    for (component, suffix3), rows in sorted(grouped.items()):
        if len(rows) < 2:
            continue
        for left, right in itertools.combinations(sorted(rows, key=lambda row: row["name"]), 2):
            pair_rows.append(pair_row(component, suffix3, left, right))
    return pair_rows


def pair_row(
    component: str,
    suffix3: str,
    left: dict[str, str],
    right: dict[str, str],
) -> dict[str, str]:
    left_unitigs = left["path_unitigs"]
    right_unitigs = right["path_unitigs"]
    shared = len(set(left_unitigs) & set(right_unitigs))
    union = len(set(left_unitigs) | set(right_unitigs))
    same_tx = same_nonempty(left["truth_transcript"], right["truth_transcript"])
    same_gene = same_nonempty(left["truth_gene"], right["truth_gene"])
    return {
        "component": component,
        "suffix3": suffix3,
        "left_record": left["name"],
        "right_record": right["name"],
        "left_prefix3": left["prefix3"],
        "right_prefix3": right["prefix3"],
        "same_prefix3": bool_str(left["prefix3"] == right["prefix3"]),
        "left_isoform_index": left["isoform"],
        "right_isoform_index": right["isoform"],
        "left_truth_transcript": left["truth_transcript"],
        "right_truth_transcript": right["truth_transcript"],
        "same_truth_transcript": bool_str(same_tx),
        "left_truth_gene": left["truth_gene"],
        "right_truth_gene": right["truth_gene"],
        "same_truth_gene": bool_str(same_gene),
        "left_len": left["len"],
        "right_len": right["len"],
        "len_ratio": fmt_float(min_ratio(number(left["len"]), number(right["len"]))),
        "left_bridge_support_sum": left["bridge_support_sum"],
        "right_bridge_support_sum": right["bridge_support_sum"],
        "bridge_support_sum_ratio": fmt_float(
            min_ratio(number(left["bridge_support_sum"]), number(right["bridge_support_sum"]))
        ),
        "left_mean_cov": left["mean_cov"],
        "right_mean_cov": right["mean_cov"],
        "mean_cov_ratio": fmt_float(min_ratio(number(left["mean_cov"]), number(right["mean_cov"]))),
        "shared_unitigs": str(shared),
        "union_unitigs": str(union),
        "unitig_jaccard": fmt_float(shared / union if union else 0.0),
        "shared_ordered_prefix": str(shared_ordered_prefix(left_unitigs, right_unitigs)),
        "shared_ordered_suffix": str(shared_ordered_suffix(left_unitigs, right_unitigs)),
        "left_path_unitigs": str(len(left_unitigs)),
        "right_path_unitigs": str(len(right_unitigs)),
    }


def summarize_groups(
    seed: str,
    records: list[dict[str, str]],
    pairs: list[dict[str, str]],
) -> list[dict[str, str]]:
    record_groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for record in records:
        record_groups[(record["component"], record["suffix3"])].append(record)
    pair_groups: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for pair in pairs:
        pair_groups[(pair["component"], pair["suffix3"])].append(pair)

    rows = []
    for key, group_records in sorted(record_groups.items()):
        group_pairs = pair_groups.get(key, [])
        if not group_pairs:
            continue
        same_pairs = [row for row in group_pairs if row["same_truth_transcript"] == "1"]
        different_pairs = [row for row in group_pairs if row["same_truth_transcript"] == "0"]
        rows.append(
            {
                "seed": seed,
                "component": key[0],
                "suffix3": key[1],
                "rescue_records": str(len(group_records)),
                "prefix_families": str(len({row["prefix3"] for row in group_records})),
                "pair_count": str(len(group_pairs)),
                "same_truth_pairs": str(len(same_pairs)),
                "different_truth_pairs": str(len(different_pairs)),
                "max_same_truth_jaccard": max_field(same_pairs, "unitig_jaccard"),
                "max_different_truth_jaccard": max_field(different_pairs, "unitig_jaccard"),
                "min_same_truth_jaccard": min_field(same_pairs, "unitig_jaccard"),
                "min_different_truth_jaccard": min_field(different_pairs, "unitig_jaccard"),
                "max_same_truth_len_ratio": max_field(same_pairs, "len_ratio"),
                "max_different_truth_len_ratio": max_field(different_pairs, "len_ratio"),
                "example_same_truth_pair": example_pair(same_pairs),
                "example_different_truth_pair": example_pair(different_pairs),
            }
        )
    return rows


def header_features(header: str) -> dict[str, str]:
    return {match.group("key"): match.group("value") for match in HEADER_KV_RE.finditer(header)}


def path_unitigs(path: str) -> list[str]:
    if ":" in path:
        path = path.split(":", 1)[1]
    path = path.split("|", 1)[0]
    return [part for part in path.split(",") if part]


def has_source_sink_rescue(header: str) -> bool:
    return "source_sink_rescue:" in header


def parse_id(name: str) -> tuple[str, str]:
    match = ID_RE.match(name)
    if not match:
        return "", ""
    return match.group("component"), match.group("isoform")


def shared_ordered_prefix(left: list[str], right: list[str]) -> int:
    count = 0
    for left_unitig, right_unitig in zip(left, right):
        if left_unitig != right_unitig:
            break
        count += 1
    return count


def shared_ordered_suffix(left: list[str], right: list[str]) -> int:
    count = 0
    for left_unitig, right_unitig in zip(reversed(left), reversed(right)):
        if left_unitig != right_unitig:
            break
        count += 1
    return count


def same_nonempty(left: str, right: str) -> bool:
    return bool(left) and left == right


def number(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


def min_ratio(left: float, right: float) -> float:
    if left <= 0.0 or right <= 0.0:
        return 0.0
    return min(left, right) / max(left, right)


def max_field(rows: list[dict[str, str]], field: str) -> str:
    if not rows:
        return ""
    return fmt_float(max(number(row[field]) for row in rows))


def min_field(rows: list[dict[str, str]], field: str) -> str:
    if not rows:
        return ""
    return fmt_float(min(number(row[field]) for row in rows))


def example_pair(rows: list[dict[str, str]]) -> str:
    if not rows:
        return ""
    best = max(rows, key=lambda row: number(row["unitig_jaccard"]))
    return f"{best['left_record']}~{best['right_record']}"


def fmt_float(value: float) -> str:
    return f"{value:.6g}"


def bool_str(value: bool) -> str:
    return "1" if value else "0"


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
