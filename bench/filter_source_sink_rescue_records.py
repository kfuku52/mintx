#!/usr/bin/env python3
"""Filter source_sink_rescue FASTA records with truth-free candidate rules."""

from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path


RULES = [
    "drop-all",
    "keep-isoform1",
    "keep-best-rescue-per-component",
    "keep-best-rescue-per-prefix3",
    "keep-best-rescue-per-suffix3",
    "keep-top2-rescue-per-suffix3",
    "keep-top2-prefix-diverse-rescue-per-suffix3",
    "keep-jaccard40-rescue-clusters-per-suffix3",
    "keep-jaccard40-rescue-clusters-per-suffix3-protect-prefix3",
    "drop-stronger-nonrescue-isoform-gt1",
]

HEADER_KV_RE = re.compile(r"(?P<key>[A-Za-z_][A-Za-z0-9_]*)=(?P<value>[^\s]+)")
ID_RE = re.compile(r"^MinTx_c(?P<component>\d+)_g\d+_i(?P<isoform>\d+)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", type=Path, required=True)
    parser.add_argument("--rule", choices=RULES, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    args = parser.parse_args()

    records = read_fasta(args.assembly)
    keep = apply_rule(records, args.rule)
    write_fasta(args.out, [record for record, keep_record in zip(records, keep) if keep_record])
    write_summary(args.summary_out, args.rule, records, keep)
    print(args.out)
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
    features = {match.group("key"): match.group("value") for match in HEADER_KV_RE.finditer(header)}
    component, isoform = parse_id(name)
    return {
        "name": name,
        "header": header,
        "seq": "".join(seq_parts),
        "component": component,
        "isoform": isoform,
        "is_rescue": str(has_source_sink_rescue(header)),
        "path_family_prefix3": path_family_prefix(header, 3),
        "path_family_suffix3": path_family_suffix(header, 3),
        "path_unitigs": path_unitigs(header),
        "bridge_support_sum": features.get("bridge_support_sum", "0"),
        "mean_cov": features.get("mean_cov", "0"),
    }


def apply_rule(records: list[dict[str, str]], rule: str) -> list[bool]:
    if rule == "drop-all":
        return [not is_rescue(record) for record in records]
    if rule == "keep-isoform1":
        return [
            not is_rescue(record) or parse_number(record["isoform"]) <= 1
            for record in records
        ]
    if rule == "keep-best-rescue-per-component":
        keep_rescue = best_rescue_by_component(records)
        return [
            not is_rescue(record) or record["name"] in keep_rescue
            for record in records
        ]
    if rule == "keep-best-rescue-per-prefix3":
        keep_rescue = best_rescue_by_key(records, lambda row: (row["component"], row["path_family_prefix3"]))
        return [
            not is_rescue(record) or record["name"] in keep_rescue
            for record in records
        ]
    if rule == "keep-best-rescue-per-suffix3":
        keep_rescue = best_rescue_by_key(records, lambda row: (row["component"], row["path_family_suffix3"]))
        return [
            not is_rescue(record) or record["name"] in keep_rescue
            for record in records
        ]
    if rule == "keep-top2-rescue-per-suffix3":
        keep_rescue = top_rescue_by_key(
            records,
            lambda row: (row["component"], row["path_family_suffix3"]),
            2,
        )
        return [
            not is_rescue(record) or record["name"] in keep_rescue
            for record in records
        ]
    if rule == "keep-top2-prefix-diverse-rescue-per-suffix3":
        keep_rescue = top_prefix_diverse_rescue_by_suffix(records, 2)
        return [
            not is_rescue(record) or record["name"] in keep_rescue
            for record in records
        ]
    if rule == "keep-jaccard40-rescue-clusters-per-suffix3":
        keep_rescue = rescue_jaccard_clusters_by_suffix(records, 0.40)
        return [
            not is_rescue(record) or record["name"] in keep_rescue
            for record in records
        ]
    if rule == "keep-jaccard40-rescue-clusters-per-suffix3-protect-prefix3":
        keep_rescue = rescue_jaccard_clusters_by_suffix(records, 0.40)
        keep_rescue.update(
            best_rescue_by_key(
                records,
                lambda row: (row["component"], row["path_family_prefix3"]),
            )
        )
        return [
            not is_rescue(record) or record["name"] in keep_rescue
            for record in records
        ]
    if rule == "drop-stronger-nonrescue-isoform-gt1":
        stronger = component_stronger_nonrescue(records)
        return [
            not (
                is_rescue(record)
                and parse_number(record["isoform"]) > 1
                and stronger.get(record["component"], False)
            )
            for record in records
        ]
    raise ValueError(f"unknown rule: {rule}")


def best_rescue_by_component(records: list[dict[str, str]]) -> set[str]:
    return best_rescue_by_key(records, lambda row: (row["component"],))


def best_rescue_by_key(records: list[dict[str, str]], key_fn) -> set[str]:
    keep = top_rescue_by_key(records, key_fn, 1)
    return keep


def top_rescue_by_key(records: list[dict[str, str]], key_fn, limit: int) -> set[str]:
    grouped: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record in records:
        if is_rescue(record):
            grouped[key_fn(record)].append(record)
    keep = set()
    for rows in grouped.values():
        for row in sorted_rescue_records(rows)[:limit]:
            keep.add(row["name"])
    return keep


def top_prefix_diverse_rescue_by_suffix(records: list[dict[str, str]], limit: int) -> set[str]:
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for record in records:
        if is_rescue(record):
            grouped[(record["component"], record["path_family_suffix3"])].append(record)
    keep = set()
    for rows in grouped.values():
        seen_prefixes = set()
        fallback = []
        for row in sorted_rescue_records(rows):
            if row["path_family_prefix3"] not in seen_prefixes:
                keep.add(row["name"])
                seen_prefixes.add(row["path_family_prefix3"])
                if len(seen_prefixes) >= limit:
                    break
            else:
                fallback.append(row)
        for row in fallback:
            if len([name for name in keep if any(r["name"] == name for r in rows)]) >= limit:
                break
            keep.add(row["name"])
    return keep


def rescue_jaccard_clusters_by_suffix(records: list[dict[str, str]], threshold: float) -> set[str]:
    grouped: dict[tuple[str, str], list[dict[str, str]]] = defaultdict(list)
    for record in records:
        if is_rescue(record):
            grouped[(record["component"], record["path_family_suffix3"])].append(record)
    keep = set()
    for rows in grouped.values():
        for cluster in connected_jaccard_clusters(rows, threshold):
            keep.add(sorted_rescue_records(cluster)[0]["name"])
    return keep


def connected_jaccard_clusters(
    records: list[dict[str, str]],
    threshold: float,
) -> list[list[dict[str, str]]]:
    parent = {record["name"]: record["name"] for record in records}

    def find(name: str) -> str:
        while parent[name] != name:
            parent[name] = parent[parent[name]]
            name = parent[name]
        return name

    def union(left: str, right: str) -> None:
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[right_root] = left_root

    for idx, left in enumerate(records):
        for right in records[idx + 1 :]:
            if unitig_jaccard(left["path_unitigs"], right["path_unitigs"]) >= threshold:
                union(left["name"], right["name"])

    clusters: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record in records:
        clusters[find(record["name"])].append(record)
    return list(clusters.values())


def unitig_jaccard(left: list[str], right: list[str]) -> float:
    left_set = set(left)
    right_set = set(right)
    union = len(left_set | right_set)
    if union == 0:
        return 0.0
    return len(left_set & right_set) / union


def sorted_rescue_records(records: list[dict[str, str]]) -> list[dict[str, str]]:
    return sorted(
        records,
        key=lambda row: (
            parse_number(row["bridge_support_sum"]),
            parse_number(row["mean_cov"]),
            len(row["seq"]),
            -parse_number(row["isoform"]),
            row["name"],
        ),
        reverse=True,
    )


def path_family_prefix(header: str, width: int) -> str:
    unitigs = path_unitigs(header)
    return ",".join(unitigs[:width])


def path_family_suffix(header: str, width: int) -> str:
    unitigs = path_unitigs(header)
    return ",".join(unitigs[-width:])


def path_unitigs(header: str) -> list[str]:
    features = {match.group("key"): match.group("value") for match in HEADER_KV_RE.finditer(header)}
    path = features.get("path", "")
    if ":" in path:
        path = path.split(":", 1)[1]
    path = path.split("|", 1)[0]
    return [part for part in path.split(",") if part]


def component_stronger_nonrescue(records: list[dict[str, str]]) -> dict[str, bool]:
    best_nonrescue: dict[str, tuple[float, float]] = defaultdict(lambda: (0.0, 0.0))
    for record in records:
        if is_rescue(record):
            continue
        component = record["component"]
        current = best_nonrescue[component]
        candidate = (parse_number(record["bridge_support_sum"]), parse_number(record["mean_cov"]))
        if candidate > current:
            best_nonrescue[component] = candidate
    result = {}
    for record in records:
        if not is_rescue(record):
            continue
        best = best_nonrescue.get(record["component"], (0.0, 0.0))
        rescue = (parse_number(record["bridge_support_sum"]), parse_number(record["mean_cov"]))
        result[record["component"]] = best > rescue
    return result


def write_fasta(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record['header']}\n")
            seq = record["seq"]
            for idx in range(0, len(seq), 80):
                handle.write(seq[idx : idx + 80] + "\n")


def write_summary(path: Path, rule: str, records: list[dict[str, str]], keep: list[bool]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    total_rescue = sum(is_rescue(record) for record in records)
    kept_rescue = sum(is_rescue(record) and keep_record for record, keep_record in zip(records, keep))
    rows = [
        {"metric": "rule", "value": rule},
        {"metric": "input_records", "value": str(len(records))},
        {"metric": "output_records", "value": str(sum(keep))},
        {"metric": "filtered_records", "value": str(len(records) - sum(keep))},
        {"metric": "input_source_sink_rescue_records", "value": str(total_rescue)},
        {"metric": "kept_source_sink_rescue_records", "value": str(kept_rescue)},
        {"metric": "filtered_source_sink_rescue_records", "value": str(total_rescue - kept_rescue)},
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["metric", "value"])
        writer.writeheader()
        writer.writerows(rows)


def parse_id(name: str) -> tuple[str, str]:
    match = ID_RE.match(name)
    if not match:
        return "", ""
    return match.group("component"), match.group("isoform")


def has_source_sink_rescue(header: str) -> bool:
    return "source_sink_rescue:" in header


def is_rescue(record: dict[str, str]) -> bool:
    return record.get("is_rescue") == "True"


def parse_number(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


if __name__ == "__main__":
    raise SystemExit(main())
