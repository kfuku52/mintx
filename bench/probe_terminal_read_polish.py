#!/usr/bin/env python3
"""Truth-free terminal polishing from internally anchored short reads.

Exact terminal extension fails when the assembly end itself contains a small
homopolymer error.  This probe anchors reads with exact internal k-mers, checks
their full overlap against the assembly, and votes on bases near each end.
Only ends with a long contiguous run of confident read votes and at least one
confident correction are changed.  Unsupported leading assembly bases are
trimmed; confidently supported negative coordinates are prepended.
"""

from __future__ import annotations

import argparse
import collections
import gzip
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass(frozen=True)
class Record:
    description: str
    sequence: str


@dataclass(frozen=True)
class EndChange:
    sequence: str
    trimmed: int
    added: int
    corrected: int
    supporting_reads: int


@dataclass(frozen=True)
class TerminalPath:
    sequence: str
    trimmed: int
    added: int
    corrected: int
    seed_hits: int
    complexity_gain: float


def reverse_complement(sequence: str) -> str:
    return sequence.translate(DNA_COMPLEMENT)[::-1]


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_sequences(path: Path) -> Iterator[str]:
    with open_text(path) as handle:
        first = handle.readline()
        if not first:
            return
        if not first.startswith("@"):
            raise ValueError(f"expected FASTQ input: {path}")
        while True:
            sequence = handle.readline().strip().upper()
            plus = handle.readline()
            quality = handle.readline()
            if not sequence or not plus or not quality:
                raise ValueError(f"truncated FASTQ: {path}")
            yield sequence
            header = handle.readline()
            if not header:
                break
            if not header.startswith("@"):
                raise ValueError(f"invalid FASTQ header: {path}")


def read_fasta(path: Path) -> list[Record]:
    records: list[Record] = []
    description: str | None = None
    parts: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if description is not None:
                    records.append(Record(description, "".join(parts).upper()))
                description = line[1:]
                parts = []
            else:
                parts.append(line)
    if description is not None:
        records.append(Record(description, "".join(parts).upper()))
    return records


def endpoint_seed_index(
    endpoints: list[str],
    *,
    seed_k: int,
    anchor_window: int,
    seed_step: int,
    max_fanout: int,
) -> dict[str, list[tuple[int, int]]]:
    postings: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    for endpoint_id, sequence in enumerate(endpoints):
        limit = min(len(sequence) - seed_k + 1, anchor_window)
        for offset in range(0, max(0, limit), seed_step):
            seed = sequence[offset : offset + seed_k]
            if "N" not in seed:
                postings[seed].append((endpoint_id, offset))
    return {
        seed: rows for seed, rows in postings.items() if len(rows) <= max_fanout
    }


def collect_votes(
    endpoints: list[str],
    reads: Iterator[str],
    *,
    seed_index: dict[str, list[tuple[int, int]]],
    seed_k: int,
    min_seed_hits: int,
    min_overlap: int,
    min_identity: float,
    max_extension: int,
    polish_window: int,
    low_complexity_window: int,
    low_complexity_min_fraction: float,
    low_complexity_min_identity: float,
    low_complexity_min_seed_hits: int,
    low_complexity_max_net_trim: int,
) -> tuple[
    list[dict[int, collections.Counter[str]]],
    list[set[int]],
    list[TerminalPath | None],
]:
    votes: list[dict[int, collections.Counter[str]]] = [
        collections.defaultdict(collections.Counter) for _ in endpoints
    ]
    supporters: list[set[int]] = [set() for _ in endpoints]
    terminal_paths: list[TerminalPath | None] = [None for _ in endpoints]
    read_id = 0
    for raw in reads:
        for read in (raw, reverse_complement(raw)):
            hypotheses: collections.Counter[tuple[int, int]] = collections.Counter()
            for read_offset in range(len(read) - seed_k + 1):
                seed = read[read_offset : read_offset + seed_k]
                for endpoint_id, endpoint_offset in seed_index.get(seed, ()):
                    hypotheses[(endpoint_id, endpoint_offset - read_offset)] += 1
            for (endpoint_id, shift), seed_hits in hypotheses.items():
                if seed_hits < min(min_seed_hits, low_complexity_min_seed_hits):
                    continue
                endpoint = endpoints[endpoint_id]
                read_start = max(0, -shift)
                endpoint_start = max(0, shift)
                overlap = min(len(read) - read_start, len(endpoint) - endpoint_start)
                if overlap < min_overlap:
                    continue
                matches = sum(
                    left == right
                    for left, right in zip(
                        read[read_start : read_start + overlap],
                        endpoint[endpoint_start : endpoint_start + overlap],
                    )
                )
                identity = matches / overlap
                endpoint_complexity = dominant_base_fraction(
                    endpoint[:low_complexity_window]
                )
                if (
                    seed_hits >= low_complexity_min_seed_hits
                    and identity >= low_complexity_min_identity
                    and endpoint_complexity >= low_complexity_min_fraction
                ):
                    path = terminal_path_from_read(
                        endpoint,
                        read,
                        shift=shift,
                        anchor_k=seed_k,
                        seed_hits=seed_hits,
                        complexity_window=low_complexity_window,
                        max_net_trim=low_complexity_max_net_trim,
                    )
                    previous = terminal_paths[endpoint_id]
                    if path is not None and (
                        previous is None
                        or (
                            path.complexity_gain,
                            path.seed_hits,
                            -path.trimmed,
                        )
                        > (
                            previous.complexity_gain,
                            previous.seed_hits,
                            -previous.trimmed,
                        )
                    ):
                        terminal_paths[endpoint_id] = path
                if seed_hits < min_seed_hits or identity < min_identity:
                    continue
                supporters[endpoint_id].add(read_id)
                low = max(0, -max_extension - shift)
                high = min(len(read), polish_window - shift)
                for read_pos in range(low, high):
                    coordinate = read_pos + shift
                    votes[endpoint_id][coordinate][read[read_pos]] += 1
        read_id += 1
    return votes, supporters, terminal_paths


def dominant_base_fraction(sequence: str) -> float:
    if not sequence:
        return 1.0
    return max(collections.Counter(sequence).values()) / len(sequence)


def terminal_path_from_read(
    endpoint: str,
    read: str,
    *,
    shift: int,
    anchor_k: int,
    seed_hits: int,
    complexity_window: int,
    max_net_trim: int = 15,
) -> TerminalPath | None:
    """Replace a low-complexity prefix up to the earliest exact read anchor."""
    earliest: tuple[int, int] | None = None
    for read_offset in range(len(read) - anchor_k + 1):
        endpoint_offset = read_offset + shift
        if endpoint_offset <= 0 or endpoint_offset + anchor_k > len(endpoint):
            continue
        if read[read_offset : read_offset + anchor_k] == endpoint[
            endpoint_offset : endpoint_offset + anchor_k
        ]:
            earliest = (read_offset, endpoint_offset)
            break
    if earliest is None:
        return None
    read_offset, endpoint_offset = earliest
    if endpoint_offset - read_offset > max_net_trim:
        return None
    replacement = read[:read_offset] + endpoint[endpoint_offset:]
    if replacement == endpoint:
        return None
    before = dominant_base_fraction(endpoint[:complexity_window])
    after = dominant_base_fraction(replacement[:complexity_window])
    complexity_gain = before - after
    if complexity_gain < 0.15:
        return None
    compared = min(len(replacement), len(endpoint), complexity_window)
    corrected = sum(
        left != right
        for left, right in zip(replacement[:compared], endpoint[:compared])
    )
    return TerminalPath(
        sequence=replacement,
        trimmed=endpoint_offset,
        added=read_offset,
        corrected=corrected,
        seed_hits=seed_hits,
        complexity_gain=complexity_gain,
    )


def confident_consensus(
    coordinate_votes: dict[int, collections.Counter[str]],
    *,
    min_support: int,
    winner_ratio: float,
) -> dict[int, str]:
    consensus: dict[int, str] = {}
    for coordinate, counts in coordinate_votes.items():
        ranked = counts.most_common()
        if not ranked or ranked[0][1] < min_support:
            continue
        runner_up = ranked[1][1] if len(ranked) > 1 else 0
        if runner_up and ranked[0][1] < winner_ratio * runner_up:
            continue
        consensus[coordinate] = ranked[0][0]
    return consensus


def apply_end_votes(
    sequence: str,
    coordinate_votes: dict[int, collections.Counter[str]],
    supporting_reads: int,
    *,
    min_support: int,
    winner_ratio: float,
    min_confident_run: int,
) -> EndChange:
    consensus = confident_consensus(
        coordinate_votes, min_support=min_support, winner_ratio=winner_ratio
    )
    if not consensus:
        return EndChange(sequence, 0, 0, 0, supporting_reads)
    confident = set(consensus)
    run_start: int | None = None
    for start in sorted(confident):
        if all(start + offset in confident for offset in range(min_confident_run)):
            run_start = start
            break
    if run_start is None:
        return EndChange(sequence, 0, 0, 0, supporting_reads)

    correction_end = min(len(sequence), max(min_confident_run, run_start + min_confident_run))
    corrected = sum(
        coordinate >= 0
        and coordinate < correction_end
        and base != sequence[coordinate]
        for coordinate, base in consensus.items()
    )
    if corrected == 0:
        return EndChange(sequence, 0, 0, 0, supporting_reads)

    start = run_start
    while start - 1 in confident:
        start -= 1
    stop = max(start, 0)
    polished = list(sequence[stop:])
    for coordinate, base in consensus.items():
        if stop <= coordinate < len(sequence):
            polished[coordinate - stop] = base
    prefix = "".join(
        consensus[coordinate]
        for coordinate in range(start, 0)
        if coordinate in consensus
    )
    return EndChange(
        prefix + "".join(polished),
        trimmed=max(0, stop),
        added=max(0, -start),
        corrected=corrected,
        supporting_reads=supporting_reads,
    )


def write_fasta(path: Path, rows: list[tuple[Record, str, EndChange, EndChange]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record, sequence, left, right in rows:
            handle.write(
                f">{record.description} terminal_polish_left_trim={left.trimmed} "
                f"terminal_polish_left_add={left.added} "
                f"terminal_polish_left_corrected={left.corrected} "
                f"terminal_polish_right_trim={right.trimmed} "
                f"terminal_polish_right_add={right.added} "
                f"terminal_polish_right_corrected={right.corrected}\n"
            )
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, type=Path)
    parser.add_argument("--reads", action="append", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--seed-k", type=int, default=19)
    parser.add_argument("--anchor-window", type=int, default=100)
    parser.add_argument("--seed-step", type=int, default=4)
    parser.add_argument("--max-seed-fanout", type=int, default=64)
    parser.add_argument("--min-seed-hits", type=int, default=2)
    parser.add_argument("--min-overlap", type=int, default=50)
    parser.add_argument("--min-identity", type=float, default=0.90)
    parser.add_argument("--max-extension", type=int, default=50)
    parser.add_argument("--polish-window", type=int, default=100)
    parser.add_argument("--min-support", type=int, default=2)
    parser.add_argument("--winner-ratio", type=float, default=2.0)
    parser.add_argument("--min-confident-run", type=int, default=25)
    parser.add_argument("--low-complexity-only", action="store_true")
    parser.add_argument("--low-complexity-window", type=int, default=15)
    parser.add_argument("--low-complexity-min-fraction", type=float, default=0.75)
    parser.add_argument("--low-complexity-min-identity", type=float, default=0.65)
    parser.add_argument("--low-complexity-min-seed-hits", type=int, default=5)
    parser.add_argument("--low-complexity-max-net-trim", type=int, default=15)
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    records = read_fasta(args.input)
    endpoints = [
        endpoint
        for record in records
        for endpoint in (record.sequence, reverse_complement(record.sequence))
    ]
    seed_index = endpoint_seed_index(
        endpoints,
        seed_k=args.seed_k,
        anchor_window=args.anchor_window,
        seed_step=args.seed_step,
        max_fanout=args.max_seed_fanout,
    )
    votes, supporters, terminal_paths = collect_votes(
        endpoints,
        (read for path in args.reads for read in read_sequences(path)),
        seed_index=seed_index,
        seed_k=args.seed_k,
        min_seed_hits=args.min_seed_hits,
        min_overlap=args.min_overlap,
        min_identity=args.min_identity,
        max_extension=args.max_extension,
        polish_window=args.polish_window,
        low_complexity_window=args.low_complexity_window,
        low_complexity_min_fraction=args.low_complexity_min_fraction,
        low_complexity_min_identity=args.low_complexity_min_identity,
        low_complexity_min_seed_hits=args.low_complexity_min_seed_hits,
        low_complexity_max_net_trim=args.low_complexity_max_net_trim,
    )
    rows: list[tuple[Record, str, EndChange, EndChange]] = []
    changed = 0
    corrected = 0
    for index, record in enumerate(records):
        left_path = terminal_paths[2 * index]
        right_path = terminal_paths[2 * index + 1]
        if left_path is not None:
            left = EndChange(
                left_path.sequence,
                left_path.trimmed,
                left_path.added,
                left_path.corrected,
                len(supporters[2 * index]),
            )
        elif args.low_complexity_only:
            left = EndChange(record.sequence, 0, 0, 0, len(supporters[2 * index]))
        else:
            left = apply_end_votes(
                record.sequence,
                votes[2 * index],
                len(supporters[2 * index]),
                min_support=args.min_support,
                winner_ratio=args.winner_ratio,
                min_confident_run=args.min_confident_run,
            )
        reverse = reverse_complement(record.sequence)
        if right_path is not None:
            right_oriented = EndChange(
                right_path.sequence,
                right_path.trimmed,
                right_path.added,
                right_path.corrected,
                len(supporters[2 * index + 1]),
            )
        elif args.low_complexity_only:
            right_oriented = EndChange(
                reverse, 0, 0, 0, len(supporters[2 * index + 1])
            )
        else:
            right_oriented = apply_end_votes(
                reverse,
                votes[2 * index + 1],
                len(supporters[2 * index + 1]),
                min_support=args.min_support,
                winner_ratio=args.winner_ratio,
                min_confident_run=args.min_confident_run,
            )
        sequence = left.sequence
        if right_oriented.sequence != reverse:
            right_sequence = reverse_complement(right_oriented.sequence)
            original_boundary = len(record.sequence) - min(
                args.polish_window, len(record.sequence)
            )
            left_boundary = max(
                0,
                left.added + original_boundary - left.trimmed,
            )
            sequence = sequence[:left_boundary] + right_sequence[original_boundary:]
        changed += int(sequence != record.sequence)
        corrected += left.corrected + right_oriented.corrected
        rows.append((record, sequence, left, right_oriented))
    write_fasta(args.output, rows)
    print(
        f"records={len(records)} changed={changed} corrected={corrected} "
        f"seed_postings={len(seed_index)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
