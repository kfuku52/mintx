#!/usr/bin/env python3
"""Materialize exact-overlap chains from terminal mate-sequence candidates."""

from __future__ import annotations

import argparse
import csv
import hashlib
from dataclasses import dataclass
from pathlib import Path


OUTPUT_FIELDS = [
    "output_id",
    "status",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "target_statuses",
    "source_candidate_ids",
    "source_candidate_count",
    "overlap_profile",
    "min_overlap_bases",
    "source_bases",
    "chain_bases",
    "compacted_bases",
    "sequence_md5",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "input_candidate_rows",
    "candidate_sequences",
    "selected_edges",
    "selected_chain_rows",
    "unchained_rows",
    "output_records",
    "full_status_output_records",
    "source_bases",
    "output_bases",
    "compacted_bases",
    "min_overlap_bases",
    "top_output_id",
    "top_source_candidate_ids",
    "top_overlap_profile",
    "top_chain_bases",
    "out",
    "fasta_out",
]


@dataclass(frozen=True)
class Candidate:
    candidate_id: str
    row: dict[str, str]
    seq: str


@dataclass(frozen=True)
class Edge:
    source: str
    target: str
    overlap: int


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True, type=Path)
    parser.add_argument("--candidate-fasta", required=True, type=Path)
    parser.add_argument("--min-overlap", type=int, default=20)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    args = parser.parse_args()

    if args.min_overlap <= 0:
        parser.error("--min-overlap must be positive")

    fasta = read_fasta_by_name(args.candidate_fasta)
    candidates = [
        Candidate(row["candidate_id"], row, fasta[row["candidate_id"]].seq)
        for row in read_tsv(args.candidates)
        if row.get("status") == "mate_sequence_candidate"
        and row.get("candidate_id", "") in fasta
    ]
    selected_edges = select_reciprocal_best_edges(candidates, args.min_overlap)
    paths = build_paths(candidates, selected_edges)
    output_rows = materialized_rows(candidates, paths, selected_edges, args.min_overlap)
    write_tsv(args.out, output_rows, OUTPUT_FIELDS)
    if args.fasta_out:
        write_fasta(args.fasta_out, output_rows)
    write_tsv(
        args.summary_out,
        [summary_row(candidates, selected_edges, output_rows, args)],
        SUMMARY_FIELDS,
    )
    return 0


def select_reciprocal_best_edges(candidates: list[Candidate], min_overlap: int) -> dict[str, Edge]:
    edges: list[Edge] = []
    by_id = {candidate.candidate_id: candidate for candidate in candidates}
    for source in candidates:
        for target in candidates:
            if source.candidate_id == target.candidate_id:
                continue
            overlap = suffix_prefix_overlap(source.seq, target.seq, min_overlap)
            if overlap >= min_overlap:
                edges.append(Edge(source.candidate_id, target.candidate_id, overlap))

    best_out = unique_best(
        edges,
        key=lambda edge: edge.source,
        rank=lambda edge: (edge.overlap, len(by_id[edge.target].seq), edge.target),
    )
    best_in = unique_best(
        edges,
        key=lambda edge: edge.target,
        rank=lambda edge: (edge.overlap, len(by_id[edge.source].seq), edge.source),
    )
    selected: dict[str, Edge] = {}
    used_targets: set[str] = set()
    for source, edge in best_out.items():
        if best_in.get(edge.target) != edge or edge.target in used_targets:
            continue
        selected[source] = edge
        used_targets.add(edge.target)
    return selected


def unique_best(edges: list[Edge], key, rank) -> dict[str, Edge]:
    grouped: dict[str, list[Edge]] = {}
    for edge in edges:
        grouped.setdefault(key(edge), []).append(edge)
    out: dict[str, Edge] = {}
    for group_key, group in grouped.items():
        ranked = sorted(group, key=rank, reverse=True)
        if len(ranked) == 1 or rank(ranked[0]) != rank(ranked[1]):
            out[group_key] = ranked[0]
    return out


def build_paths(candidates: list[Candidate], selected_edges: dict[str, Edge]) -> list[list[str]]:
    all_ids = [candidate.candidate_id for candidate in candidates]
    incoming = {edge.target: edge.source for edge in selected_edges.values()}
    seen: set[str] = set()
    paths: list[list[str]] = []
    for candidate_id in all_ids:
        if candidate_id in seen or candidate_id in incoming:
            continue
        path = [candidate_id]
        seen.add(candidate_id)
        current = candidate_id
        while current in selected_edges:
            nxt = selected_edges[current].target
            if nxt in seen:
                break
            path.append(nxt)
            seen.add(nxt)
            current = nxt
        paths.append(path)
    for candidate_id in all_ids:
        if candidate_id not in seen:
            paths.append([candidate_id])
    return paths


def materialized_rows(
    candidates: list[Candidate],
    paths: list[list[str]],
    selected_edges: dict[str, Edge],
    min_overlap: int,
) -> list[dict[str, str]]:
    by_id = {candidate.candidate_id: candidate for candidate in candidates}
    rows: list[dict[str, str]] = []
    for path_index, path in enumerate(paths, start=1):
        seq = by_id[path[0]].seq
        overlaps: list[int] = []
        for source, target in zip(path, path[1:]):
            edge = selected_edges[source]
            overlaps.append(edge.overlap)
            seq += by_id[target].seq[edge.overlap :]
        source_rows = [by_id[candidate_id].row for candidate_id in path]
        source_bases = sum(len(by_id[candidate_id].seq) for candidate_id in path)
        status = "chained" if len(path) > 1 else "unchained"
        output_id = (
            f"partial_terminal_mate_chain_{path_index}"
            if status == "chained"
            else f"partial_terminal_mate_single_{path_index}"
        )
        rows.append(
            {
                "output_id": output_id,
                "status": status,
                "label": join_ordered(row.get("label", "") for row in source_rows),
                "gene_id": join_ordered(row.get("gene_id", "") for row in source_rows),
                "transcripts": join_ordered(row.get("transcripts", "") for row in source_rows),
                "guard_roles": join_ordered(
                    role
                    for row in source_rows
                    for role in row.get("guard_roles", "").split(";")
                    if role
                ),
                "target_statuses": join_ordered(
                    row.get("target_statuses", "") for row in source_rows
                ),
                "source_candidate_ids": ";".join(path),
                "source_candidate_count": str(len(path)),
                "overlap_profile": ";".join(str(overlap) for overlap in overlaps),
                "min_overlap_bases": str(min(overlaps) if overlaps else 0),
                "source_bases": str(source_bases),
                "chain_bases": str(len(seq)),
                "compacted_bases": str(source_bases - len(seq)),
                "sequence_md5": hashlib.md5(seq.encode("ascii")).hexdigest(),
                "selection_reason": (
                    f"reciprocal_best_exact_overlap>= {min_overlap}".replace(">= ", ">=")
                    if status == "chained"
                    else "no_selected_overlap"
                ),
                "_sequence": seq,
            }
        )
    rows.sort(key=output_sort_key)
    for index, row in enumerate(rows, start=1):
        prefix = "partial_terminal_mate_chain" if row["status"] == "chained" else "partial_terminal_mate_single"
        row["output_id"] = f"{prefix}_{index}"
    return rows


def output_sort_key(row: dict[str, str]) -> tuple[int, int, int, str]:
    return (
        0 if row.get("status") == "chained" else 1,
        -parse_int(row.get("source_candidate_count", "0")),
        -parse_int(row.get("chain_bases", "0")),
        row.get("source_candidate_ids", ""),
    )


def summary_row(
    candidates: list[Candidate],
    selected_edges: dict[str, Edge],
    output_rows: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    top = output_rows[0] if output_rows else {}
    source_bases = sum(len(candidate.seq) for candidate in candidates)
    output_bases = sum(parse_int(row.get("chain_bases", "0")) for row in output_rows)
    return {
        "input_candidate_rows": str(len(candidates)),
        "candidate_sequences": str(len({candidate.seq for candidate in candidates})),
        "selected_edges": str(len(selected_edges)),
        "selected_chain_rows": str(sum(row.get("status") == "chained" for row in output_rows)),
        "unchained_rows": str(sum(row.get("status") == "unchained" for row in output_rows)),
        "output_records": str(len(output_rows)),
        "full_status_output_records": str(
            sum("full" in row.get("target_statuses", "").split(";") for row in output_rows)
        ),
        "source_bases": str(source_bases),
        "output_bases": str(output_bases),
        "compacted_bases": str(source_bases - output_bases),
        "min_overlap_bases": str(args.min_overlap),
        "top_output_id": top.get("output_id", ""),
        "top_source_candidate_ids": top.get("source_candidate_ids", ""),
        "top_overlap_profile": top.get("overlap_profile", ""),
        "top_chain_bases": top.get("chain_bases", ""),
        "out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
    }


def suffix_prefix_overlap(left: str, right: str, min_overlap: int) -> int:
    for overlap in range(min(len(left), len(right)), min_overlap - 1, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


def read_fasta_by_name(path: Path) -> dict[str, FastaRecord]:
    return {record.name: record for record in read_fasta(path)}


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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def write_fasta(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            seq = row.get("_sequence", "")
            header = (
                f"{row['output_id']} len={len(seq)}"
                f" partial_terminal_mate_chain=true"
                f" status={row.get('status', '')}"
                f" source_candidate_ids={row.get('source_candidate_ids', '')}"
                f" overlap_profile={row.get('overlap_profile', '')}"
                f" target_statuses={row.get('target_statuses', '')}"
                f" transcripts={row.get('transcripts', '')}"
            )
            handle.write(f">{header}\n")
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for raw in values:
        for value in str(raw).split(";"):
            if value and value not in seen:
                seen.add(value)
                out.append(value)
    return ";".join(out)


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
