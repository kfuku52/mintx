#!/usr/bin/env python3
"""Materialize paired-overlap ladder segments from terminal source-pair mates."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from probe_partial_terminal_walk_extensions import FastaRecord, read_fasta, reverse_complement


OUTPUT_FIELDS = [
    "segment_id",
    "status",
    "label",
    "gene_id",
    "transcripts",
    "terminal_record",
    "terminal_side",
    "source_pair_candidate_id",
    "source_pair_classification",
    "boundary_kmers",
    "direction",
    "focal_pair",
    "focal_anchor_read",
    "focal_mate_read",
    "ladder_pair_count",
    "ladder_pairs",
    "ladder_pair",
    "ladder_anchor_read",
    "ladder_mate_read",
    "anchor_overlap_profile",
    "mate_overlap_profile",
    "anchor_overlap_bases",
    "mate_overlap_bases",
    "anchor_chain_bases",
    "mate_chain_bases",
    "component_kmer_k",
    "component_kmers",
    "component_existing_kmers",
    "component_novel_kmers",
    "read_kmer_support_k",
    "read_kmers",
    "read_supported_kmers",
    "read_support_fraction",
    "materialization_ready",
    "selected",
    "materialized_record",
    "selection_reason",
    "segment_sequence",
]

SUMMARY_FIELDS = [
    "label",
    "input_source_pair_rows",
    "candidate_source_pair_rows",
    "focal_pairs",
    "ladder_candidate_rows",
    "ready_rows",
    "selected_rows",
    "selected_bases",
    "max_anchor_overlap_bases",
    "max_mate_overlap_bases",
    "max_ladder_pair_count",
    "max_component_novel_kmers",
    "max_ladder_pairs",
    "min_anchor_overlap_bases",
    "min_mate_overlap_bases",
    "component_kmer_k",
    "read_kmer_support_k",
    "min_read_kmer_support_fraction",
    "max_selected_component_novel_kmers",
    "source_pairs",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "fasta_out",
    "replay_out",
]


@dataclass(frozen=True)
class ReadRecord:
    name: str
    seq: str


@dataclass(frozen=True)
class ReadPair:
    pair_id: str
    left: ReadRecord
    right: ReadRecord

    def read(self, index: int) -> ReadRecord:
        return self.left if index == 1 else self.right


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-pairs", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--classification", default="noncarrier_mate_candidate")
    parser.add_argument("--label")
    parser.add_argument("--gene-id")
    parser.add_argument("--transcript")
    parser.add_argument("--terminal-record")
    parser.add_argument(
        "--max-ladder-pairs",
        type=int,
        default=2,
        help="maximum read pairs to include in one pair-consistent overlap ladder",
    )
    parser.add_argument("--min-anchor-overlap-bases", type=int, default=20)
    parser.add_argument("--min-mate-overlap-bases", type=int, default=20)
    parser.add_argument("--component-kmer-k", type=int, default=25)
    parser.add_argument("--read-kmer-support-k", type=int, default=25)
    parser.add_argument("--min-read-kmer-support-fraction", type=float, default=1.0)
    parser.add_argument("--max-selected-component-novel-kmers", type=int, default=80)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--replay-out", type=Path)
    args = parser.parse_args()
    validate_args(parser, args)

    source_rows = read_tsv(args.source_pairs)
    candidate_rows = filtered_source_rows(source_rows, args)
    components = read_fasta(args.component_fasta)
    component_kmers = all_component_kmers(components, args.component_kmer_k)
    pairs = read_pairs(args.left, args.right)
    pair_by_id = {pair.pair_id: pair for pair in pairs}
    read_support = read_kmer_counts(pairs, args.read_kmer_support_k)

    rows: list[dict[str, str]] = []
    focal_pairs: set[str] = set()
    for source_row in candidate_rows:
        focal = focal_pair_context(source_row, pair_by_id)
        if focal is None:
            continue
        focal_pair, anchor_index, mate_index = focal
        focal_pairs.add(focal_pair.pair_id)
        rows.extend(
            ladder_rows_for_source(
                source_row,
                focal_pair,
                anchor_index,
                mate_index,
                pairs,
                component_kmers,
                read_support,
                args,
            )
        )

    rows.sort(key=segment_sort_key)
    for index, row in enumerate(rows, start=1):
        row["segment_id"] = f"terminal_pair_ladder_segment_candidate_{index}"

    selected = selected_rows(rows, args)
    selected_names = set(record.name for record in components)
    for index, row in enumerate(selected, start=1):
        name = next_materialized_name(selected_names, index)
        row["selected"] = "true"
        row["materialized_record"] = name
        selected_names.add(name)

    write_tsv(args.out, rows, OUTPUT_FIELDS)
    if args.fasta_out:
        write_fasta(args.fasta_out, selected)
    if args.replay_out:
        write_fasta_records(args.replay_out, components + materialized_records(selected))
    write_tsv(
        args.summary_out,
        [summary_row(source_rows, candidate_rows, focal_pairs, rows, selected, args)],
        SUMMARY_FIELDS,
    )
    return 0


def validate_args(parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
    if args.min_anchor_overlap_bases <= 0:
        parser.error("--min-anchor-overlap-bases must be positive")
    if args.min_mate_overlap_bases <= 0:
        parser.error("--min-mate-overlap-bases must be positive")
    if args.component_kmer_k <= 0:
        parser.error("--component-kmer-k must be positive")
    if args.read_kmer_support_k <= 0:
        parser.error("--read-kmer-support-k must be positive")
    if not 0 <= args.min_read_kmer_support_fraction <= 1:
        parser.error("--min-read-kmer-support-fraction must be in [0, 1]")
    if args.max_selected_component_novel_kmers < 0:
        parser.error("--max-selected-component-novel-kmers must be non-negative")
    if args.max_ladder_pairs < 2:
        parser.error("--max-ladder-pairs must be at least 2")


def filtered_source_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    for row in rows:
        if args.classification and row.get("classification", "") != args.classification:
            continue
        if args.label and row.get("label", "") != args.label:
            continue
        if args.gene_id and row.get("gene_id", "") != args.gene_id:
            continue
        if args.transcript and row.get("transcript", "") != args.transcript:
            continue
        if args.terminal_record and row.get("terminal_record", "") != args.terminal_record:
            continue
        out.append(row)
    return out


def focal_pair_context(
    row: dict[str, str],
    pair_by_id: dict[str, ReadPair],
) -> tuple[ReadPair, int, int] | None:
    boundary_kmers = split_values(row.get("boundary_kmers", ""))
    mate_names = split_values(row.get("mate_read_names", ""))
    mate_sequence = row.get("mate_sequence", "").upper()
    for mate_name in mate_names:
        pair_id = pair_key(mate_name)
        pair = pair_by_id.get(pair_id)
        if pair is None:
            continue
        mate_index = read_index(mate_name) or matching_read_index(pair, mate_sequence)
        if mate_index not in {1, 2}:
            continue
        anchor_index = 1 if mate_index == 2 else 2
        anchor = pair.read(anchor_index)
        mate = pair.read(mate_index)
        if mate.seq != mate_sequence:
            continue
        if boundary_kmers and not any(contains_oriented(anchor.seq, kmer) for kmer in boundary_kmers):
            continue
        return pair, anchor_index, mate_index
    return None


def ladder_rows_for_source(
    row: dict[str, str],
    focal: ReadPair,
    anchor_index: int,
    mate_index: int,
    pairs: list[ReadPair],
    component_kmers: set[str],
    read_support: Counter[str],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    out: list[dict[str, str]] = []
    focal_anchor = focal.read(anchor_index)
    focal_mate = focal.read(mate_index)
    for direction in ["predecessor", "successor"]:
        chain = extend_ladder_chain(
            focal,
            anchor_index,
            mate_index,
            pairs,
            direction,
            args,
        )
        if len(chain["pairs"]) <= 1:
            continue
        out.append(
            output_row(
                row,
                focal,
                focal_anchor,
                focal_mate,
                chain,
                component_kmers,
                read_support,
                args,
            )
        )
    return out


def extend_ladder_chain(
    focal: ReadPair,
    anchor_index: int,
    mate_index: int,
    pairs: list[ReadPair],
    direction: str,
    args: argparse.Namespace,
) -> dict[str, object]:
    chain: list[ReadPair] = [focal]
    anchor_sequence = focal.read(anchor_index).seq
    mate_sequence = focal.read(mate_index).seq
    anchor_overlaps: list[int] = []
    mate_overlaps: list[int] = []
    used = {focal.pair_id}
    while len(chain) < args.max_ladder_pairs:
        step = best_ladder_step(
            anchor_sequence,
            mate_sequence,
            pairs,
            used,
            anchor_index,
            mate_index,
            direction,
            args,
        )
        if step is None:
            break
        pair, anchor_overlap, mate_overlap = step
        if direction == "predecessor":
            anchor_sequence = pair.read(anchor_index).seq + anchor_sequence[anchor_overlap:]
            mate_sequence = pair.read(mate_index).seq + mate_sequence[mate_overlap:]
            chain.insert(0, pair)
            anchor_overlaps.insert(0, anchor_overlap)
            mate_overlaps.insert(0, mate_overlap)
        else:
            anchor_sequence += pair.read(anchor_index).seq[anchor_overlap:]
            mate_sequence += pair.read(mate_index).seq[mate_overlap:]
            chain.append(pair)
            anchor_overlaps.append(anchor_overlap)
            mate_overlaps.append(mate_overlap)
        used.add(pair.pair_id)
    return {
        "direction": direction,
        "pairs": chain,
        "anchor_sequence": anchor_sequence,
        "mate_sequence": mate_sequence,
        "anchor_overlaps": anchor_overlaps,
        "mate_overlaps": mate_overlaps,
        "anchor_index": anchor_index,
        "mate_index": mate_index,
    }


def best_ladder_step(
    anchor_sequence: str,
    mate_sequence: str,
    pairs: list[ReadPair],
    used: set[str],
    anchor_index: int,
    mate_index: int,
    direction: str,
    args: argparse.Namespace,
) -> tuple[ReadPair, int, int] | None:
    candidates: list[tuple[ReadPair, int, int]] = []
    for pair in pairs:
        if pair.pair_id in used:
            continue
        anchor = pair.read(anchor_index).seq
        mate = pair.read(mate_index).seq
        if direction == "predecessor":
            anchor_overlap = suffix_prefix_overlap(
                anchor,
                anchor_sequence,
                args.min_anchor_overlap_bases,
            )
            mate_overlap = suffix_prefix_overlap(
                mate,
                mate_sequence,
                args.min_mate_overlap_bases,
            )
        else:
            anchor_overlap = suffix_prefix_overlap(
                anchor_sequence,
                anchor,
                args.min_anchor_overlap_bases,
            )
            mate_overlap = suffix_prefix_overlap(
                mate_sequence,
                mate,
                args.min_mate_overlap_bases,
            )
        if anchor_overlap and mate_overlap:
            candidates.append((pair, anchor_overlap, mate_overlap))
    if not candidates:
        return None
    candidates.sort(key=lambda item: (-item[2], -item[1], item[0].pair_id))
    return candidates[0]


def output_row(
    row: dict[str, str],
    focal: ReadPair,
    focal_anchor: ReadRecord,
    focal_mate: ReadRecord,
    chain: dict[str, object],
    component_kmers: set[str],
    read_support: Counter[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    pairs = list(chain["pairs"])
    anchor_overlaps = list(chain["anchor_overlaps"])
    mate_overlaps = list(chain["mate_overlaps"])
    anchor_index = int(chain["anchor_index"])
    mate_index = int(chain["mate_index"])
    anchor_sequence = str(chain["anchor_sequence"])
    mate_sequence = str(chain["mate_sequence"])
    ladder_pairs = [pair for pair in pairs if pair.pair_id != focal.pair_id]
    anchor_overlap = min(anchor_overlaps) if anchor_overlaps else 0
    mate_overlap = min(mate_overlaps) if mate_overlaps else 0
    kmers = sequence_kmers(mate_sequence, args.component_kmer_k)
    existing = len(kmers & component_kmers)
    novel = len(kmers) - existing
    read_kmers = sequence_kmers(mate_sequence, args.read_kmer_support_k)
    supported = sum(1 for kmer in read_kmers if read_support.get(kmer, 0) > 0)
    support_fraction = supported / len(read_kmers) if read_kmers else 0.0
    ready = (
        novel > 0
        and novel <= args.max_selected_component_novel_kmers
        and support_fraction >= args.min_read_kmer_support_fraction
    )
    return {
        "segment_id": "",
        "status": "paired_ladder_segment_candidate",
        "label": row.get("label", ""),
        "gene_id": row.get("gene_id", ""),
        "transcripts": row.get("transcript", ""),
        "terminal_record": row.get("terminal_record", ""),
        "terminal_side": row.get("terminal_side", ""),
        "source_pair_candidate_id": row.get("candidate_id", ""),
        "source_pair_classification": row.get("classification", ""),
        "boundary_kmers": row.get("boundary_kmers", ""),
        "direction": str(chain["direction"]),
        "focal_pair": focal.pair_id,
        "focal_anchor_read": focal_anchor.name,
        "focal_mate_read": focal_mate.name,
        "ladder_pair_count": str(len(pairs)),
        "ladder_pairs": ";".join(pair.pair_id for pair in pairs),
        "ladder_pair": join_ordered(pair.pair_id for pair in ladder_pairs),
        "ladder_anchor_read": join_ordered(pair.read(anchor_index).name for pair in ladder_pairs),
        "ladder_mate_read": join_ordered(pair.read(mate_index).name for pair in ladder_pairs),
        "anchor_overlap_profile": ";".join(str(overlap) for overlap in anchor_overlaps),
        "mate_overlap_profile": ";".join(str(overlap) for overlap in mate_overlaps),
        "anchor_overlap_bases": str(anchor_overlap),
        "mate_overlap_bases": str(mate_overlap),
        "anchor_chain_bases": str(len(anchor_sequence)),
        "mate_chain_bases": str(len(mate_sequence)),
        "component_kmer_k": str(args.component_kmer_k),
        "component_kmers": str(len(kmers)),
        "component_existing_kmers": str(existing),
        "component_novel_kmers": str(novel),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "read_kmers": str(len(read_kmers)),
        "read_supported_kmers": str(supported),
        "read_support_fraction": format_float(support_fraction),
        "materialization_ready": str(ready).lower(),
        "selected": "false",
        "materialized_record": "",
        "selection_reason": (
            "paired_anchor_and_mate_overlap_ladder;"
            f"anchor_overlap>={args.min_anchor_overlap_bases};"
            f"mate_overlap>={args.min_mate_overlap_bases};"
            f"read_support_fraction>={format_float(args.min_read_kmer_support_fraction)};"
            "component_novel_kmers>0"
        ),
        "segment_sequence": mate_sequence,
    }


def selected_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_focal_pairs: set[str] = set()
    for row in sorted(
        [row for row in rows if row.get("materialization_ready") == "true"],
        key=segment_sort_key,
    ):
        focal = row.get("focal_pair", "")
        if focal in used_focal_pairs:
            continue
        selected.append(row)
        used_focal_pairs.add(focal)
    return selected


def segment_sort_key(row: dict[str, str]) -> tuple[int, int, int, int, str]:
    return (
        -parse_int(row.get("mate_chain_bases", "0")),
        -parse_int(row.get("ladder_pair_count", "0")),
        -parse_int(row.get("mate_overlap_bases", "0")),
        -parse_int(row.get("anchor_overlap_bases", "0")),
        -parse_int(row.get("component_novel_kmers", "0")),
        row.get("ladder_pairs", ""),
    )


def summary_row(
    source_rows: list[dict[str, str]],
    candidate_rows: list[dict[str, str]],
    focal_pairs: set[str],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    return {
        "label": args.label or join_ordered(row.get("label", "") for row in candidate_rows),
        "input_source_pair_rows": str(len(source_rows)),
        "candidate_source_pair_rows": str(len(candidate_rows)),
        "focal_pairs": str(len(focal_pairs)),
        "ladder_candidate_rows": str(len(rows)),
        "ready_rows": str(sum(row.get("materialization_ready") == "true" for row in rows)),
        "selected_rows": str(len(selected)),
        "selected_bases": str(sum(len(row.get("segment_sequence", "")) for row in selected)),
        "max_anchor_overlap_bases": str(
            max((parse_int(row.get("anchor_overlap_bases", "0")) for row in rows), default=0)
        ),
        "max_mate_overlap_bases": str(
            max((parse_int(row.get("mate_overlap_bases", "0")) for row in rows), default=0)
        ),
        "max_ladder_pair_count": str(
            max((parse_int(row.get("ladder_pair_count", "0")) for row in rows), default=0)
        ),
        "max_component_novel_kmers": str(
            max((parse_int(row.get("component_novel_kmers", "0")) for row in rows), default=0)
        ),
        "max_ladder_pairs": str(args.max_ladder_pairs),
        "min_anchor_overlap_bases": str(args.min_anchor_overlap_bases),
        "min_mate_overlap_bases": str(args.min_mate_overlap_bases),
        "component_kmer_k": str(args.component_kmer_k),
        "read_kmer_support_k": str(args.read_kmer_support_k),
        "min_read_kmer_support_fraction": format_float(args.min_read_kmer_support_fraction),
        "max_selected_component_novel_kmers": str(args.max_selected_component_novel_kmers),
        "source_pairs": str(args.source_pairs),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left),
        "right_reads": str(args.right),
        "out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
        "replay_out": str(args.replay_out or ""),
    }


def suffix_prefix_overlap(left: str, right: str, min_overlap: int) -> int:
    for overlap in range(min(len(left), len(right)), min_overlap - 1, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def all_component_kmers(records: list[FastaRecord], k: int) -> set[str]:
    return {
        kmer
        for record in records
        for seq in (record.seq, reverse_complement(record.seq))
        for kmer in sequence_kmers(seq, k)
    }


def read_kmer_counts(pairs: list[ReadPair], k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for pair in pairs:
        for read in (pair.left, pair.right):
            for seq in (read.seq, reverse_complement(read.seq)):
                counts.update(sequence_kmers(seq, k))
    return counts


def sequence_kmers(sequence: str, k: int) -> set[str]:
    seq = sequence.upper()
    if k <= 0 or len(seq) < k:
        return set()
    return {
        canonical_kmer(seq[offset : offset + k])
        for offset in range(0, len(seq) - k + 1)
        if "N" not in seq[offset : offset + k]
    }


def canonical_kmer(kmer: str) -> str:
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def contains_oriented(seq: str, kmer: str) -> bool:
    seq = seq.upper()
    kmer = kmer.upper()
    return kmer in seq or reverse_complement(kmer) in seq


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    return [
        FastaRecord(
            header=(
                f"{row['materialized_record']}"
                f" source={row['segment_id']}"
                f" focal_pair={row['focal_pair']}"
                f" ladder_pairs={row['ladder_pairs']}"
                f" direction={row['direction']}"
                f" anchor_overlap_profile={row['anchor_overlap_profile']}"
                f" mate_overlap_profile={row['mate_overlap_profile']}"
                f" len={len(row['segment_sequence'])}"
                f" materialized_terminal_pair_ladder_segment=true"
            ),
            seq=row["segment_sequence"],
        )
        for row in rows
    ]


def next_materialized_name(used: set[str], start_index: int) -> str:
    index = start_index
    while True:
        name = f"terminal_pair_ladder_segment_{index}"
        if name not in used:
            return name
        index += 1


def read_pairs(left_path: Path, right_path: Path) -> list[ReadPair]:
    left_reads = read_fastq(left_path)
    right_reads = read_fastq(right_path)
    if len(left_reads) != len(right_reads):
        raise ValueError("left and right FASTQ files have different read counts")
    return [
        ReadPair(pair_key(left.name), left, right)
        for left, right in zip(left_reads, right_reads)
        if pair_key(left.name) == pair_key(right.name)
    ]


def read_fastq(path: Path) -> list[ReadRecord]:
    with open_text_maybe_gzip(path) as handle:
        reads: list[ReadRecord] = []
        while True:
            name = handle.readline()
            if not name:
                return reads
            seq = handle.readline().strip().upper()
            plus = handle.readline()
            qual = handle.readline()
            if not seq or not plus or not qual:
                raise ValueError(f"truncated FASTQ record in {path}")
            reads.append(ReadRecord(name[1:].strip().split()[0], seq))


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_index(name: str) -> int:
    if name.endswith("/1"):
        return 1
    if name.endswith("/2"):
        return 2
    return 0


def matching_read_index(pair: ReadPair, sequence: str) -> int:
    if pair.left.seq == sequence:
        return 1
    if pair.right.seq == sequence:
        return 2
    return 0


def pair_key(name: str) -> str:
    core = name.strip().split()[0]
    if core.endswith("/1") or core.endswith("/2"):
        return core[:-2]
    return core


def split_values(raw: str) -> list[str]:
    return [part for part in raw.split(";") if part]


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        for part in str(value).split(";"):
            if part and part not in seen:
                seen.add(part)
                out.append(part)
    return ";".join(out)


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
    write_fasta_records(path, materialized_records(rows))


def write_fasta_records(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


def format_float(value: float) -> str:
    return f"{value:.12g}"


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
