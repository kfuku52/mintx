#!/usr/bin/env python3
"""Prototype read-assignment scoring for component FASTA selection.

This is a lightweight diagnostic for a possible runtime MinTx selector. It
does not call an aligner. Instead, it indexes candidate component records by
canonical k-mers, assigns each input read to the record with the strongest
bounded exact k-mer hit count, and emits a budgeted FASTA ranked by assigned
reads per base.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path


BASE_BITS = {
    ord("A"): 0,
    ord("C"): 1,
    ord("G"): 2,
    ord("T"): 3,
    ord("a"): 0,
    ord("c"): 1,
    ord("g"): 2,
    ord("t"): 3,
}


@dataclass
class FastaRecord:
    name: str
    header: str
    seq: str

    @property
    def length(self) -> int:
        return len(self.seq)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, help="candidate component FASTA")
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("-k", "--kmer", type=int, default=25)
    parser.add_argument("--max-kmer-records", type=int, default=4)
    parser.add_argument("--min-hit-kmers", type=int, default=2)
    parser.add_argument("--min-top-hit-margin", type=int, default=1)
    parser.add_argument("--min-top-hit-ratio", type=float, default=1.0)
    parser.add_argument(
        "--assignment-mode",
        choices=["hard", "fractional"],
        default="hard",
        help="hard assigns to one best record; fractional splits a read or pair across near-best records",
    )
    parser.add_argument("--fractional-max-records", type=int, default=8)
    parser.add_argument("--fractional-min-hit-ratio", type=float, default=0.80)
    parser.add_argument(
        "--pair-mode",
        choices=["independent", "combined", "agreement"],
        default="independent",
        help=(
            "how paired FASTQs are assigned: independent preserves the original "
            "single-read scoring; combined sums mate hit counts before one pair "
            "assignment; agreement requires both mates to pass and choose the same record"
        ),
    )
    parser.add_argument("--budget-bases", type=int, default=0)
    parser.add_argument("--record-penalty", type=int, default=0)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--out-fasta")
    args = parser.parse_args()

    if args.kmer <= 0 or args.kmer > 31:
        raise SystemExit("--kmer must be in 1..31")
    if args.max_kmer_records <= 0:
        raise SystemExit("--max-kmer-records must be positive")
    if args.min_top_hit_ratio < 1.0:
        raise SystemExit("--min-top-hit-ratio must be at least 1.0")
    if args.fractional_max_records <= 0:
        raise SystemExit("--fractional-max-records must be positive")
    if not (0.0 < args.fractional_min_hit_ratio <= 1.0):
        raise SystemExit("--fractional-min-hit-ratio must be in 0.0..=1.0")
    if args.assignment_mode == "fractional" and args.pair_mode == "agreement":
        raise SystemExit("--assignment-mode fractional supports pair modes independent and combined")

    records = read_fasta(Path(args.assembly))
    index = build_record_kmer_index(records, args.kmer, args.max_kmer_records)
    if args.right and args.pair_mode != "independent":
        counts, assignment_stats = assign_read_pairs(
            Path(args.left),
            Path(args.right),
            index,
            args.kmer,
            args.min_hit_kmers,
            args.min_top_hit_margin,
            args.min_top_hit_ratio,
            args.pair_mode,
            args.assignment_mode,
            args.fractional_max_records,
            args.fractional_min_hit_ratio,
        )
    else:
        read_paths = [Path(args.left)]
        if args.right:
            read_paths.append(Path(args.right))
        counts, assignment_stats = assign_reads(
            read_paths,
            index,
            args.kmer,
            args.min_hit_kmers,
            args.min_top_hit_margin,
            args.min_top_hit_ratio,
            args.assignment_mode,
            args.fractional_max_records,
            args.fractional_min_hit_ratio,
        )
        assignment_stats["pair_mode"] = args.pair_mode
    ranked = rank_records(records, counts, args.record_penalty)
    write_tsv(Path(args.out_tsv), ranked, assignment_stats)
    if args.out_fasta:
        if args.budget_bases <= 0:
            raise SystemExit("--out-fasta requires --budget-bases > 0")
        selected = select_budgeted(ranked, args.budget_bases)
        write_fasta(Path(args.out_fasta), selected)
    return 0


def read_fasta(path: Path) -> list[FastaRecord]:
    records = []
    name = ""
    header = ""
    chunks = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append(FastaRecord(name, header, "".join(chunks).upper()))
                header = line[1:]
                name = header.split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records.append(FastaRecord(name, header, "".join(chunks).upper()))
    return records


def canonical_kmers(seq: str | bytes, k: int) -> set[int]:
    mask = (1 << (2 * k)) - 1
    forward = 0
    reverse = 0
    valid = 0
    kmers = set()
    for raw in seq:
        code = BASE_BITS.get(raw if isinstance(raw, int) else ord(raw))
        if code is None:
            forward = 0
            reverse = 0
            valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)))
        valid += 1
        if valid >= k:
            kmers.add(min(forward, reverse))
    return kmers


def build_record_kmer_index(
    records: list[FastaRecord], k: int, max_kmer_records: int
) -> dict[int, tuple[int, ...]]:
    buckets: dict[int, list[int]] = defaultdict(list)
    for record_idx, record in enumerate(records):
        for kmer in canonical_kmers(record.seq, k):
            buckets[kmer].append(record_idx)
    return {
        kmer: tuple(record_ids)
        for kmer, record_ids in buckets.items()
        if len(record_ids) <= max_kmer_records
    }


def open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def iter_fastx(path: Path):
    with open_text(path) as handle:
        first = ""
        for raw in handle:
            first = raw.strip()
            if first:
                break
        if not first:
            return
        if first.startswith("@"):
            header = first
            while header:
                seq = handle.readline().strip()
                plus = handle.readline()
                qual = handle.readline()
                if not seq or not plus or not qual:
                    raise SystemExit(f"truncated FASTQ record in {path}")
                yield seq.upper()
                header = handle.readline().strip()
            return
        if not first.startswith(">"):
            raise SystemExit(f"expected FASTA/FASTQ header in {path}")
        chunks = []
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                yield "".join(chunks).upper()
                chunks = []
            else:
                chunks.append(line)
        yield "".join(chunks).upper()


def assign_reads(
    read_paths: list[Path],
    index: dict[int, tuple[int, ...]],
    k: int,
    min_hit_kmers: int,
    min_top_hit_margin: int,
    min_top_hit_ratio: float,
    assignment_mode: str = "hard",
    fractional_max_records: int = 0,
    fractional_min_hit_ratio: float = 0.0,
) -> tuple[Counter[int], dict[str, int | str]]:
    counts: Counter[int] = Counter()
    stats: dict[str, int | str] = {
        "assignment_mode": assignment_mode,
        "input_reads": 0,
        "reads_with_index_hits": 0,
        "assigned_reads": 0,
        "ambiguous_reads": 0,
        "low_hit_reads": 0,
        "fractional_assignments": 0,
    }
    return assign_reads_with_mode(
        read_paths,
        index,
        k,
        min_hit_kmers,
        min_top_hit_margin,
        min_top_hit_ratio,
        assignment_mode,
        fractional_max_records,
        fractional_min_hit_ratio,
        counts,
        stats,
    )


def assign_reads_with_mode(
    read_paths: list[Path],
    index: dict[int, tuple[int, ...]],
    k: int,
    min_hit_kmers: int,
    min_top_hit_margin: int,
    min_top_hit_ratio: float,
    assignment_mode: str,
    fractional_max_records: int,
    fractional_min_hit_ratio: float,
    counts: Counter[int],
    stats: dict[str, int | str],
) -> tuple[Counter[int], dict[str, int | str]]:
    stats["assignment_mode"] = assignment_mode
    for path in read_paths:
        for seq in iter_fastx(path):
            stats["input_reads"] = int(stats["input_reads"]) + 1
            hits = record_hits(seq, index, k)
            if not hits:
                continue
            stats["reads_with_index_hits"] = int(stats["reads_with_index_hits"]) + 1
            if assignment_mode == "fractional":
                assignments = choose_fractional_assignments(
                    hits,
                    min_hit_kmers,
                    fractional_max_records,
                    fractional_min_hit_ratio,
                )
                if assignments:
                    for record_idx, weight in assignments:
                        counts[record_idx] += weight
                    stats["assigned_reads"] = int(stats["assigned_reads"]) + 1
                    stats["fractional_assignments"] = int(stats["fractional_assignments"]) + len(
                        assignments
                    )
                else:
                    stats["low_hit_reads"] = int(stats["low_hit_reads"]) + 1
                continue
            assignment = choose_assignment(
                hits,
                min_hit_kmers,
                min_top_hit_margin,
                min_top_hit_ratio,
            )
            if assignment.status == "assigned":
                counts[assignment.record_idx] += 1
                stats["assigned_reads"] = int(stats["assigned_reads"]) + 1
            else:
                stat_key = "low_hit_reads" if assignment.status == "low_hit" else "ambiguous_reads"
                stats[stat_key] = int(stats[stat_key]) + 1
    return counts, stats


def assign_read_pairs(
    left: Path,
    right: Path,
    index: dict[int, tuple[int, ...]],
    k: int,
    min_hit_kmers: int,
    min_top_hit_margin: int,
    min_top_hit_ratio: float,
    pair_mode: str,
    assignment_mode: str,
    fractional_max_records: int,
    fractional_min_hit_ratio: float,
) -> tuple[Counter[int], dict[str, int | str]]:
    counts: Counter[int] = Counter()
    stats: dict[str, int | str] = {
        "pair_mode": pair_mode,
        "assignment_mode": assignment_mode,
        "input_pairs": 0,
        "pairs_with_index_hits": 0,
        "assigned_pairs": 0,
        "ambiguous_pairs": 0,
        "low_hit_pairs": 0,
        "discordant_pairs": 0,
        "fractional_assignments": 0,
    }
    left_iter = iter_fastx(left)
    right_iter = iter_fastx(right)
    for left_seq, right_seq in zip(left_iter, right_iter):
        stats["input_pairs"] = int(stats["input_pairs"]) + 1
        left_hits = record_hits(left_seq, index, k)
        right_hits = record_hits(right_seq, index, k)
        if not left_hits and not right_hits:
            continue
        stats["pairs_with_index_hits"] = int(stats["pairs_with_index_hits"]) + 1
        if pair_mode == "combined":
            combined = left_hits + right_hits
            if assignment_mode == "fractional":
                assignments = choose_fractional_assignments(
                    combined,
                    min_hit_kmers,
                    fractional_max_records,
                    fractional_min_hit_ratio,
                )
                if assignments:
                    for record_idx, weight in assignments:
                        counts[record_idx] += weight
                    stats["assigned_pairs"] = int(stats["assigned_pairs"]) + 1
                    stats["fractional_assignments"] = int(stats["fractional_assignments"]) + len(
                        assignments
                    )
                else:
                    stats["low_hit_pairs"] = int(stats["low_hit_pairs"]) + 1
                continue
            assignment = choose_assignment(
                combined,
                min_hit_kmers,
                min_top_hit_margin,
                min_top_hit_ratio,
            )
            if assignment.status == "assigned":
                counts[assignment.record_idx] += 1
                stats["assigned_pairs"] = int(stats["assigned_pairs"]) + 1
            else:
                stat_key = "low_hit_pairs" if assignment.status == "low_hit" else "ambiguous_pairs"
                stats[stat_key] = int(stats[stat_key]) + 1
            continue

        left_assignment = choose_assignment(
            left_hits,
            min_hit_kmers,
            min_top_hit_margin,
            min_top_hit_ratio,
        )
        right_assignment = choose_assignment(
            right_hits,
            min_hit_kmers,
            min_top_hit_margin,
            min_top_hit_ratio,
        )
        if left_assignment.status == "assigned" and right_assignment.status == "assigned":
            if left_assignment.record_idx == right_assignment.record_idx:
                counts[left_assignment.record_idx] += 1
                stats["assigned_pairs"] = int(stats["assigned_pairs"]) + 1
            else:
                stats["discordant_pairs"] = int(stats["discordant_pairs"]) + 1
            continue
        if left_assignment.status == "ambiguous" or right_assignment.status == "ambiguous":
            stats["ambiguous_pairs"] = int(stats["ambiguous_pairs"]) + 1
        else:
            stats["low_hit_pairs"] = int(stats["low_hit_pairs"]) + 1
    return counts, stats


@dataclass(frozen=True)
class AssignmentDecision:
    status: str
    record_idx: int = -1
    best_hits: int = 0
    second_hits: int = 0


def record_hits(seq: str, index: dict[int, tuple[int, ...]], k: int) -> Counter[int]:
    hits: Counter[int] = Counter()
    for kmer in canonical_kmers(seq, k):
        record_ids = index.get(kmer)
        if not record_ids:
            continue
        for record_idx in record_ids:
            hits[record_idx] += 1
    return hits


def choose_assignment(
    hits: Counter[int],
    min_hit_kmers: int,
    min_top_hit_margin: int,
    min_top_hit_ratio: float,
) -> AssignmentDecision:
    if not hits:
        return AssignmentDecision("low_hit")
    top = hits.most_common(2)
    best_record, best_hits = top[0]
    second_hits = top[1][1] if len(top) > 1 else 0
    if best_hits < min_hit_kmers:
        return AssignmentDecision("low_hit", best_record, best_hits, second_hits)
    if best_hits < second_hits + min_top_hit_margin:
        return AssignmentDecision("ambiguous", best_record, best_hits, second_hits)
    if second_hits > 0 and best_hits / second_hits < min_top_hit_ratio:
        return AssignmentDecision("ambiguous", best_record, best_hits, second_hits)
    return AssignmentDecision("assigned", best_record, best_hits, second_hits)


def choose_fractional_assignments(
    hits: Counter[int],
    min_hit_kmers: int,
    max_records: int,
    min_hit_ratio: float,
) -> list[tuple[int, float]]:
    if not hits:
        return []
    best_hits = max(hits.values())
    if best_hits < min_hit_kmers:
        return []
    threshold = best_hits * min_hit_ratio
    candidates = [
        (record_idx, hit_count)
        for record_idx, hit_count in hits.items()
        if hit_count >= threshold
    ]
    candidates.sort(key=lambda item: (item[1], -item[0]), reverse=True)
    candidates = candidates[:max_records]
    total = sum(hit_count for _, hit_count in candidates)
    if total <= 0:
        return []
    return [(record_idx, hit_count / total) for record_idx, hit_count in candidates]


def rank_records(
    records: list[FastaRecord], counts: Counter[int], record_penalty: int
) -> list[tuple[FastaRecord, float, float]]:
    ranked = []
    for idx, record in enumerate(records):
        count = counts[idx]
        score = count / max(1, record.length + record_penalty)
        ranked.append((record, count, score))
    return sorted(ranked, key=lambda item: (item[2], item[1], item[0].length), reverse=True)


def write_tsv(
    path: Path, ranked: list[tuple[FastaRecord, float, float]], stats: dict[str, int | str]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "rank",
        "name",
        "length",
        "assigned_reads",
        "assigned_reads_per_kbase",
        "score",
        "header",
    ]
    with path.open("w", newline="") as handle:
        for key, value in stats.items():
            handle.write(f"#{key}\t{value}\n")
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        for rank, (record, count, score) in enumerate(ranked, start=1):
            writer.writerow(
                {
                    "rank": rank,
                    "name": record.name,
                    "length": record.length,
                    "assigned_reads": f"{count:.9g}",
                    "assigned_reads_per_kbase": f"{count * 1000 / record.length:.6f}",
                    "score": f"{score:.9f}",
                    "header": record.header,
                }
            )


def select_budgeted(
    ranked: list[tuple[FastaRecord, float, float]], budget_bases: int
) -> list[FastaRecord]:
    selected = []
    bases = 0
    for record, _, _ in ranked:
        if bases + record.length > budget_bases:
            continue
        selected.append(record)
        bases += record.length
    return selected


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for idx, record in enumerate(records, start=1):
            handle.write(f">Assigned_cp{idx} source={record.name} {record.header}\n")
            for start in range(0, len(record.seq), 80):
                handle.write(record.seq[start : start + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
