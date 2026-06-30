#!/usr/bin/env python3
"""Diagnose selected MinTx path records connected by unused terminal links."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from pathlib import Path


HEADER_FIELD_RE = re.compile(r"(?:^|\s)([A-Za-z_][A-Za-z0-9_]*)=([^\s]+)")
csv.field_size_limit(sys.maxsize)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paths", required=True, help="MinTx --paths FASTA")
    parser.add_argument("--pair-links", required=True, help="MinTx --pair-links TSV")
    parser.add_argument("--bridges", help="optional MinTx --bridges TSV")
    parser.add_argument("--components", help="optional MinTx --components TSV")
    parser.add_argument("--out", required=True, help="output per-link TSV")
    parser.add_argument("--summary", required=True, help="output key/value summary TSV")
    parser.add_argument("--min-support", type=int, default=1)
    return parser.parse_args()


class PathRecord:
    def __init__(self, name: str, header: str, seq_len: int, source_paths: list[list[str]]):
        self.name = name
        self.header = header
        self.seq_len = seq_len
        self.source_paths = source_paths
        self.unitigs = [unitig for source in source_paths for unitig in source]
        self.unitig_set = set(self.unitigs)

    @property
    def first_unitig(self) -> str:
        return self.source_paths[0][0] if self.source_paths and self.source_paths[0] else ""

    @property
    def last_unitig(self) -> str:
        return self.source_paths[-1][-1] if self.source_paths and self.source_paths[-1] else ""

    @property
    def source_starts(self) -> set[str]:
        return {source[0] for source in self.source_paths if source}

    @property
    def source_ends(self) -> set[str]:
        return {source[-1] for source in self.source_paths if source}


def read_paths(path: Path) -> list[PathRecord]:
    records: list[PathRecord] = []
    header: str | None = None
    seq_len = 0
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append(record_from_header(header, seq_len))
                header = line[1:]
                seq_len = 0
            elif line:
                seq_len += len(line.strip())
    if header is not None:
        records.append(record_from_header(header, seq_len))
    return records


def record_from_header(header: str, seq_len: int) -> PathRecord:
    name = header.split(maxsplit=1)[0]
    fields = dict(HEADER_FIELD_RE.findall(header))
    path_field = fields.get("path", "")
    source_paths = []
    for source in path_field.split(";"):
        unitigs = [unitig for unitig in source.split(",") if unitig]
        if unitigs:
            source_paths.append(unitigs)
    return PathRecord(name, header, seq_len, source_paths)


def read_bridge_support(path: Path | None) -> dict[tuple[str, str], int]:
    if path is None:
        return {}
    support: dict[tuple[str, str], int] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            support[(row["from_unitig"], row["to_unitig"])] = int(row["read_support"])
    return support


def read_unitig_components(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    unitig_component: dict[str, str] = {}
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            component = row["component"]
            for unitig in row["unitig_ids"].split(","):
                if unitig:
                    unitig_component[unitig] = component
    return unitig_component


def unitig_positions(record: PathRecord, unitig: str) -> str:
    positions = []
    if unitig == record.first_unitig:
        positions.append("record_first")
    if unitig == record.last_unitig:
        positions.append("record_last")
    if unitig in record.source_starts:
        positions.append("source_first")
    if unitig in record.source_ends:
        positions.append("source_last")
    if not positions:
        positions.append("internal")
    return ",".join(positions)


def main() -> int:
    args = parse_args()
    records = read_paths(Path(args.paths))
    unitig_to_record: dict[str, int] = {}
    duplicated_selected_unitigs = 0
    for record_idx, record in enumerate(records):
        for unitig in record.unitigs:
            if unitig in unitig_to_record:
                duplicated_selected_unitigs += 1
                continue
            unitig_to_record[unitig] = record_idx

    bridge_support = read_bridge_support(Path(args.bridges) if args.bridges else None)
    unitig_component = read_unitig_components(Path(args.components) if args.components else None)

    rows = []
    counts: dict[str, int] = {
        "selected_records": len(records),
        "selected_unitigs": sum(len(record.unitigs) for record in records),
        "duplicated_selected_unitigs": duplicated_selected_unitigs,
        "pair_links_total": 0,
        "pair_links_touching_selected": 0,
        "pair_links_cross_selected_records": 0,
        "graph_compatible_cross_selected_records": 0,
        "record_terminal_graph_compatible_cross_records": 0,
        "source_terminal_graph_compatible_cross_records": 0,
        "source_terminal_same_component": 0,
        "source_terminal_distinct_component": 0,
        "source_terminal_support_ge2": 0,
        "source_terminal_support_ge5": 0,
        "source_terminal_support_ge10": 0,
        "source_terminal_pair_support_sum": 0,
        "source_terminal_direct_support_sum": 0,
        "source_terminal_bridge_tsv_support_sum": 0,
        "best_source_terminal_pair_support": 0,
    }

    with Path(args.pair_links).open(newline="") as handle:
        for link in csv.DictReader(handle, delimiter="\t"):
            counts["pair_links_total"] += 1
            pair_support = int(link["pair_support"])
            if pair_support < args.min_support:
                continue
            from_unitig = link["from_unitig"]
            to_unitig = link["to_unitig"]
            from_record_idx = unitig_to_record.get(from_unitig)
            to_record_idx = unitig_to_record.get(to_unitig)
            if from_record_idx is None and to_record_idx is None:
                continue
            counts["pair_links_touching_selected"] += 1
            if from_record_idx is None or to_record_idx is None or from_record_idx == to_record_idx:
                continue
            counts["pair_links_cross_selected_records"] += 1
            graph_compatible = link["graph_compatible"].lower() == "true"
            if not graph_compatible:
                continue
            counts["graph_compatible_cross_selected_records"] += 1
            from_record = records[from_record_idx]
            to_record = records[to_record_idx]
            record_terminal = (
                from_unitig == from_record.last_unitig and to_unitig == to_record.first_unitig
            )
            source_terminal = (
                from_unitig in from_record.source_ends and to_unitig in to_record.source_starts
            )
            if record_terminal:
                counts["record_terminal_graph_compatible_cross_records"] += 1

            from_component = unitig_component.get(from_unitig, "")
            to_component = unitig_component.get(to_unitig, "")
            same_component = bool(from_component and from_component == to_component)
            direct_support = int(link["direct_read_support"])
            tsv_bridge_support = bridge_support.get((from_unitig, to_unitig), 0)
            if source_terminal:
                counts["source_terminal_graph_compatible_cross_records"] += 1
                counts["source_terminal_pair_support_sum"] += pair_support
                counts["source_terminal_direct_support_sum"] += direct_support
                counts["source_terminal_bridge_tsv_support_sum"] += tsv_bridge_support
                counts["best_source_terminal_pair_support"] = max(
                    counts["best_source_terminal_pair_support"], pair_support
                )
                if same_component:
                    counts["source_terminal_same_component"] += 1
                else:
                    counts["source_terminal_distinct_component"] += 1
                if pair_support >= 2:
                    counts["source_terminal_support_ge2"] += 1
                if pair_support >= 5:
                    counts["source_terminal_support_ge5"] += 1
                if pair_support >= 10:
                    counts["source_terminal_support_ge10"] += 1

            rows.append(
                {
                    "from_record": from_record.name,
                    "to_record": to_record.name,
                    "from_unitig": from_unitig,
                    "to_unitig": to_unitig,
                    "pair_support": pair_support,
                    "direct_read_support": direct_support,
                    "bridge_tsv_support": tsv_bridge_support,
                    "same_component": str(same_component).lower(),
                    "from_component": from_component,
                    "to_component": to_component,
                    "record_terminal": str(record_terminal).lower(),
                    "source_terminal": str(source_terminal).lower(),
                    "from_position": unitig_positions(from_record, from_unitig),
                    "to_position": unitig_positions(to_record, to_unitig),
                    "from_record_len": from_record.seq_len,
                    "to_record_len": to_record.seq_len,
                    "from_record_unitigs": len(from_record.unitigs),
                    "to_record_unitigs": len(to_record.unitigs),
                }
            )

    rows.sort(
        key=lambda row: (
            -int(row["pair_support"]),
            row["from_record"],
            row["to_record"],
            row["from_unitig"],
            row["to_unitig"],
        )
    )
    with Path(args.out).open("w", newline="") as handle:
        fieldnames = [
            "from_record",
            "to_record",
            "from_unitig",
            "to_unitig",
            "pair_support",
            "direct_read_support",
            "bridge_tsv_support",
            "same_component",
            "from_component",
            "to_component",
            "record_terminal",
            "source_terminal",
            "from_position",
            "to_position",
            "from_record_len",
            "to_record_len",
            "from_record_unitigs",
            "to_record_unitigs",
        ]
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    with Path(args.summary).open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key in sorted(counts):
            writer.writerow([key, counts[key]])
    print(args.out)
    print(args.summary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
