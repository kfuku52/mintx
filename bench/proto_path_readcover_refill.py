#!/usr/bin/env python3
"""Prototype post-compact refill for read-kmer-cover path outputs.

The input FASTA is expected to be in greedy read-kmer-cover candidate order,
for example from a MinTx run with a very large ``--path-max-output-bases`` and
selected-path compaction disabled. This diagnostic reproduces selected-path
approximate compaction, then greedily refills freed output bases from skipped
tail records.
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from math import ceil
from pathlib import Path


@dataclass
class FastaRecord:
    header: str
    seq: str
    sources: list[str] = field(default_factory=list)

    def clone(self) -> "FastaRecord":
        return FastaRecord(self.header, self.seq, list(self.sources))


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", required=True, help="greedy-ordered candidate FASTA")
    parser.add_argument("--out", required=True, help="output refill FASTA")
    parser.add_argument("--summary", required=True, help="output refill summary TSV")
    parser.add_argument("--budget", type=int, required=True, help="maximum output bases")
    parser.add_argument("--passes", type=int, default=6, help="maximum refill passes")
    parser.add_argument("--min-overlap", type=int, default=6)
    parser.add_argument("--max-overlap", type=int, default=60)
    parser.add_argument("--min-identity", type=float, default=0.90)
    parser.add_argument("--seed-k", type=int, default=6)
    parser.add_argument("--max-prefix-hits", type=int, default=32)
    parser.add_argument("--revcomp", action="store_true")
    parser.add_argument("--revcomp-max-overlap", type=int, default=150)
    parser.add_argument(
        "--low-seed-recovery-min-overlap",
        type=int,
        default=10,
        help="second forward pass used when the seed-k pass compacts only a small number of records; zero disables",
    )
    return parser.parse_args()


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header: str | None = None
    chunks: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line.startswith(">"):
                if header is not None:
                    records.append(make_record(header, chunks))
                header = line[1:]
                chunks = []
            elif line:
                chunks.append(line.upper())
    if header is not None:
        records.append(make_record(header, chunks))
    return records


def make_record(header: str, chunks: list[str]) -> FastaRecord:
    return FastaRecord(header=header, seq="".join(chunks), sources=[header.split()[0]])


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    with path.open("w") as handle:
        for idx, record in enumerate(records, 1):
            sources = ",".join(record.sources)
            handle.write(
                f">refill_{idx} len={len(record.seq)} "
                f"source_records={len(record.sources)} candidates={sources}\n"
            )
            for start in range(0, len(record.seq), 80):
                handle.write(record.seq[start : start + 80] + "\n")


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTUNacgtun", "TGCAANtgcaan"))[::-1].upper()


def encode_seed(seed: str) -> str | None:
    if any(base not in "ACGT" for base in seed):
        return None
    return seed


def build_prefix_index(
    sequences: list[str],
    seed_k: int,
    max_overlap: int,
    max_prefix_hits: int,
) -> list[dict[str, list[int]]]:
    max_offset = max_overlap - seed_k
    buckets: list[dict[str, list[int]]] = [dict() for _ in range(max_offset + 1)]
    for record_idx, sequence in enumerate(sequences):
        if len(sequence) < seed_k:
            continue
        offset_limit = min(max_offset, len(sequence) - seed_k)
        for offset in range(offset_limit + 1):
            seed = encode_seed(sequence[offset : offset + seed_k])
            if seed is None:
                continue
            buckets[offset].setdefault(seed, []).append(record_idx)

    for bucket in buckets:
        for seed in list(bucket):
            if len(bucket[seed]) > max_prefix_hits:
                del bucket[seed]
    return buckets


def match_count_at_least(left: str, right: str, min_matches: int) -> int | None:
    matches = 0
    length = min(len(left), len(right))
    for idx, (left_base, right_base) in enumerate(zip(left, right)):
        if left_base == right_base:
            matches += 1
        remaining = length - idx - 1
        if matches + remaining < min_matches:
            return None
    return matches if matches >= min_matches else None


Candidate = tuple[int, int, int, int]


def candidate_key(candidate: Candidate) -> tuple[int, int]:
    return candidate[2], candidate[3]


def find_forward_candidates(
    records: list[FastaRecord],
    min_overlap: int,
    max_overlap: int,
    min_identity: float,
    seed_k: int,
    max_prefix_hits: int,
) -> list[Candidate]:
    sequences = [record.seq for record in records]
    prefix_index = build_prefix_index(sequences, seed_k, max_overlap, max_prefix_hits)
    min_matches = [ceil(min_identity * overlap - 1e-12) for overlap in range(max_overlap + 1)]
    candidates: list[Candidate] = []

    for left_idx, left in enumerate(sequences):
        overlap_limit = min(len(left), max_overlap)
        if overlap_limit < min_overlap:
            continue
        touched: dict[int, Candidate] = {}
        for overlap in range(overlap_limit, min_overlap - 1, -1):
            seed_start = len(left) - overlap
            left_suffix = left[-overlap:]
            last_seed_offset = overlap - seed_k
            seed_offsets = (0, last_seed_offset) if last_seed_offset > 0 else (0,)
            for seed_offset in seed_offsets:
                seed = encode_seed(left[seed_start + seed_offset : seed_start + seed_offset + seed_k])
                if seed is None or seed_offset >= len(prefix_index):
                    continue
                for right_idx in prefix_index[seed_offset].get(seed, []):
                    if right_idx == left_idx or len(sequences[right_idx]) < overlap:
                        continue
                    matches = match_count_at_least(
                        left_suffix,
                        sequences[right_idx][:overlap],
                        min_matches[overlap],
                    )
                    if matches is None:
                        continue
                    candidate = (left_idx, right_idx, overlap, matches)
                    if right_idx not in touched or candidate_key(candidate) > candidate_key(
                        touched[right_idx]
                    ):
                        touched[right_idx] = candidate
        candidates.extend(touched.values())
    return candidates


def unique_reciprocal_candidates(
    candidates: list[Candidate],
    record_count: int,
) -> list[Candidate]:
    outgoing_best: list[Candidate | None] = [None] * record_count
    incoming_best: list[Candidate | None] = [None] * record_count
    outgoing_tied = [False] * record_count
    incoming_tied = [False] * record_count

    def update(
        best: list[Candidate | None],
        tied: list[bool],
        idx: int,
        candidate: Candidate,
    ) -> None:
        current = best[idx]
        if current is None or candidate_key(candidate) > candidate_key(current):
            best[idx] = candidate
            tied[idx] = False
        elif candidate_key(candidate) == candidate_key(current):
            tied[idx] = True

    for candidate in candidates:
        update(outgoing_best, outgoing_tied, candidate[0], candidate)
        update(incoming_best, incoming_tied, candidate[1], candidate)

    unique: list[Candidate] = []
    for left_idx, candidate in enumerate(outgoing_best):
        if candidate is None or outgoing_tied[left_idx] or incoming_tied[candidate[1]]:
            continue
        if incoming_best[candidate[1]] == candidate:
            unique.append(candidate)
    unique.sort(key=lambda candidate: candidate[0])
    return unique


def compact_forward(
    records: list[FastaRecord],
    min_overlap: int,
    max_overlap: int,
    min_identity: float,
    seed_k: int,
    max_prefix_hits: int,
) -> tuple[list[FastaRecord], int]:
    unique = unique_reciprocal_candidates(
        find_forward_candidates(
            records,
            min_overlap,
            max_overlap,
            min_identity,
            seed_k,
            max_prefix_hits,
        ),
        len(records),
    )
    if not unique:
        return records, 0

    outgoing: list[Candidate | None] = [None] * len(records)
    incoming: list[Candidate | None] = [None] * len(records)
    for candidate in unique:
        outgoing[candidate[0]] = candidate
        incoming[candidate[1]] = candidate

    consumed = [False] * len(records)
    chains: list[list[Candidate]] = []
    for start in range(len(records)):
        if consumed[start] or incoming[start] is not None or outgoing[start] is None:
            continue
        chain: list[Candidate] = []
        node = start
        while outgoing[node] is not None:
            candidate = outgoing[node]
            if consumed[candidate[0]] or consumed[candidate[1]]:
                break
            chain.append(candidate)
            node = candidate[1]
        if not chain:
            continue
        for candidate in chain:
            consumed[candidate[0]] = True
            consumed[candidate[1]] = True
        chains.append(chain)

    for candidate in unique:
        if consumed[candidate[0]] or consumed[candidate[1]]:
            continue
        consumed[candidate[0]] = True
        consumed[candidate[1]] = True
        chains.append([candidate])

    chain_by_left = {chain[0][0]: chain for chain in chains}
    slots = [record.clone() for record in records]
    produced: list[FastaRecord] = []
    merges = 0
    for idx, record in enumerate(slots):
        if idx in chain_by_left:
            merged = record
            for candidate in chain_by_left[idx]:
                right = slots[candidate[1]]
                merged.seq += right.seq[candidate[2] :]
                merged.sources.extend(right.sources)
                merges += 1
            produced.append(merged)
        elif not consumed[idx]:
            produced.append(record)
    return produced, merges


def compact_revcomp(
    records: list[FastaRecord],
    min_overlap: int,
    max_overlap: int,
    min_identity: float,
    seed_k: int,
    max_prefix_hits: int,
) -> tuple[list[FastaRecord], int]:
    reverse_prefixes = [revcomp(record.seq[-max_overlap:]) for record in records]
    prefix_index = build_prefix_index(reverse_prefixes, seed_k, max_overlap, max_prefix_hits)
    min_matches = [ceil(min_identity * overlap - 1e-12) for overlap in range(max_overlap + 1)]
    candidates: list[Candidate] = []

    for left_idx, left in enumerate(records):
        overlap_limit = min(len(left.seq), max_overlap)
        touched: dict[int, Candidate] = {}
        for overlap in range(overlap_limit, min_overlap - 1, -1):
            seed_start = len(left.seq) - overlap
            left_suffix = left.seq[-overlap:]
            last_seed_offset = overlap - seed_k
            seed_offsets = (0, last_seed_offset) if last_seed_offset > 0 else (0,)
            for seed_offset in seed_offsets:
                seed = encode_seed(left.seq[seed_start + seed_offset : seed_start + seed_offset + seed_k])
                if seed is None or seed_offset >= len(prefix_index):
                    continue
                for right_idx in prefix_index[seed_offset].get(seed, []):
                    if right_idx == left_idx or len(reverse_prefixes[right_idx]) < overlap:
                        continue
                    matches = match_count_at_least(
                        left_suffix,
                        reverse_prefixes[right_idx][:overlap],
                        min_matches[overlap],
                    )
                    if matches is None:
                        continue
                    candidate = (left_idx, right_idx, overlap, matches)
                    if right_idx not in touched or candidate_key(candidate) > candidate_key(
                        touched[right_idx]
                    ):
                        touched[right_idx] = candidate
        candidates.extend(touched.values())

    unique = unique_reciprocal_candidates(candidates, len(records))
    unique.sort(key=lambda candidate: (-candidate[2], -candidate[3], candidate[0], candidate[1]))
    consumed = [False] * len(records)
    selected: list[Candidate] = []
    for candidate in unique:
        if consumed[candidate[0]] or consumed[candidate[1]]:
            continue
        consumed[candidate[0]] = True
        consumed[candidate[1]] = True
        selected.append(candidate)
    if not selected:
        return records, 0

    merge_by_left = {candidate[0]: candidate for candidate in selected}
    slots = [record.clone() for record in records]
    produced: list[FastaRecord] = []
    for idx, record in enumerate(slots):
        if idx in merge_by_left:
            candidate = merge_by_left[idx]
            right = slots[candidate[1]]
            if candidate[2] < len(right.seq):
                record.seq += revcomp(right.seq[: -candidate[2]])
            record.sources.extend(right.sources)
            produced.append(record)
        elif not consumed[idx]:
            produced.append(record)
    return produced, len(selected)


def compact_all(records: list[FastaRecord], args: argparse.Namespace) -> tuple[list[FastaRecord], int, int]:
    records, forward_merges = compact_forward(
        records,
        args.min_overlap,
        args.max_overlap,
        args.min_identity,
        args.seed_k,
        args.max_prefix_hits,
    )
    if (
        args.low_seed_recovery_min_overlap > 0
        and args.min_overlap < args.low_seed_recovery_min_overlap
        and args.seed_k < args.low_seed_recovery_min_overlap
        and args.max_overlap >= args.low_seed_recovery_min_overlap
        and forward_merges <= max(1, args.max_prefix_hits)
    ):
        records, recovered = compact_forward(
            records,
            args.low_seed_recovery_min_overlap,
            args.max_overlap,
            max(args.min_identity, 0.92),
            args.low_seed_recovery_min_overlap,
            args.max_prefix_hits,
        )
        forward_merges += recovered
    revcomp_merges = 0
    if args.revcomp:
        records, revcomp_merges = compact_revcomp(
            records,
            args.min_overlap,
            args.revcomp_max_overlap or args.max_overlap,
            args.min_identity,
            args.seed_k,
            args.max_prefix_hits,
        )
    return records, forward_merges, revcomp_merges


def total_bases(records: list[FastaRecord]) -> int:
    return sum(len(record.seq) for record in records)


def main() -> int:
    args = parse_args()
    candidates = read_fasta(Path(args.candidates))
    selected: list[FastaRecord] = []
    active = [False] * len(candidates)
    raw_bases = 0
    for idx, record in enumerate(candidates):
        if raw_bases + len(record.seq) > args.budget:
            continue
        selected.append(record.clone())
        active[idx] = True
        raw_bases += len(record.seq)

    rows: list[tuple[object, ...]] = [
        ("initial_raw", len(selected), raw_bases, 0, 0, len(selected), raw_bases, 0, 0, raw_bases)
    ]
    for pass_idx in range(1, args.passes + 1):
        before_records = len(selected)
        before_bases = total_bases(selected)
        selected, forward_merges, revcomp_merges = compact_all(selected, args)
        compact_bases = total_bases(selected)
        current_bases = compact_bases
        added_records = 0
        added_bases = 0
        for idx, record in enumerate(candidates):
            if active[idx]:
                continue
            record_len = len(record.seq)
            if current_bases + record_len <= args.budget:
                selected.append(record.clone())
                active[idx] = True
                current_bases += record_len
                added_records += 1
                added_bases += record_len
        rows.append(
            (
                pass_idx,
                before_records,
                before_bases,
                forward_merges,
                revcomp_merges,
                len(selected),
                compact_bases,
                added_records,
                added_bases,
                current_bases,
            )
        )
        if forward_merges == 0 and revcomp_merges == 0 and added_records == 0:
            break

    selected, forward_merges, revcomp_merges = compact_all(selected, args)
    rows.append(
        (
            "final",
            "",
            "",
            forward_merges,
            revcomp_merges,
            len(selected),
            total_bases(selected),
            "",
            "",
            total_bases(selected),
        )
    )
    write_fasta(Path(args.out), selected)
    with Path(args.summary).open("w") as handle:
        handle.write(
            "pass\tbefore_records\tbefore_bases\tforward_merges\trevcomp_merges\t"
            "records_after_add\tbases_after_compact\tadded_records\tadded_bases\tbases_after_add\n"
        )
        for row in rows:
            handle.write("\t".join(map(str, row)) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
