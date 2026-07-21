#!/usr/bin/env python3
"""Greedily refill a fixed assembly with paths covering unexplained read k-mers."""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import heapq
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, TextIO


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")
BASE_BITS = {"A": 0, "C": 1, "G": 2, "T": 3}


@dataclass(frozen=True)
class Record:
    header: str
    sequence: str
    source: str


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_fasta(path: Path) -> Iterator[Record]:
    header: str | None = None
    parts: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield Record(header, "".join(parts).upper(), str(path))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        yield Record(header, "".join(parts).upper(), str(path))


def read_fastq_records(path: Path) -> Iterator[tuple[str, str]]:
    with open_text(path) as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().strip().upper()
            plus = handle.readline()
            quality = handle.readline()
            if not header.startswith("@") or not sequence or not plus or not quality:
                raise ValueError(f"invalid FASTQ: {path}")
            yield header[1:].split()[0], sequence


def unmapped_mates_from_sam(path: Path) -> set[tuple[str, int]]:
    unmapped: set[tuple[str, int]] = set()
    with path.open() as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.split("\t", 3)
            if len(fields) < 2:
                continue
            flag = int(fields[1])
            if flag & (0x100 | 0x800) or not flag & 0x4:
                continue
            mate = 1 if flag & 0x40 else 2
            unmapped.add((fields[0], mate))
    return unmapped


def mapped_reference_counts_from_sam(path: Path) -> collections.Counter[str]:
    counts: collections.Counter[str] = collections.Counter()
    with path.open() as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.split("\t", 4)
            if len(fields) < 3:
                continue
            flag = int(fields[1])
            if flag & (0x4 | 0x100 | 0x800):
                continue
            counts[fields[2]] += 1
    return counts


def mapped_mates_from_sam(path: Path) -> set[tuple[str, int]]:
    mapped: set[tuple[str, int]] = set()
    with path.open() as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.split("\t", 3)
            if len(fields) < 2:
                continue
            flag = int(fields[1])
            if flag & (0x4 | 0x800):
                continue
            mapped.add((fields[0], 1 if flag & 0x40 else 2))
    return mapped


def candidate_cover_sets_from_sam(
    path: Path, baseline_mapped: set[tuple[str, int]]
) -> dict[str, set[tuple[str, int]]]:
    covers: dict[str, set[tuple[str, int]]] = collections.defaultdict(set)
    with path.open() as handle:
        for line in handle:
            if line.startswith("@"):
                continue
            fields = line.split("\t", 4)
            if len(fields) < 3:
                continue
            flag = int(fields[1])
            if flag & (0x4 | 0x800):
                continue
            mate = (fields[0], 1 if flag & 0x40 else 2)
            if mate not in baseline_mapped:
                covers[fields[2]].add(mate)
    return covers


def canonical_kmers(sequence: str, k: int) -> Iterator[int]:
    if k < 1 or k > 31:
        raise ValueError("k must be between 1 and 31")
    mask = (1 << (2 * k)) - 1
    forward = 0
    reverse = 0
    valid = 0
    reverse_shift = 2 * (k - 1)
    for base in sequence:
        bits = BASE_BITS.get(base)
        if bits is None:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | bits) & mask
        reverse = (reverse >> 2) | ((3 - bits) << reverse_shift)
        valid += 1
        if valid >= k:
            yield min(forward, reverse)


def build_uncovered_read_counts(
    reads: list[Path],
    baseline: list[Record],
    *,
    k: int,
    count_cap: int,
    selected_mates: set[tuple[str, int]] | None = None,
) -> collections.Counter[int]:
    counts: collections.Counter[int] = collections.Counter()
    for mate, path in enumerate(reads, 1):
        for name, sequence in read_fastq_records(path):
            if selected_mates is not None and (name, mate) not in selected_mates:
                continue
            for kmer in canonical_kmers(sequence, k):
                if counts[kmer] < count_cap:
                    counts[kmer] += 1
    for record in baseline:
        for kmer in set(canonical_kmers(record.sequence, k)):
            counts.pop(kmer, None)
    return counts


def top_scoring_candidates(
    paths: list[Path],
    uncovered: collections.Counter[int],
    *,
    k: int,
    limit: int,
    baseline_sequences: set[str],
) -> list[Record]:
    heap: list[tuple[int, int, Record]] = []
    serial = 0
    seen = set(baseline_sequences)
    for path in paths:
        for record in read_fasta(path):
            if record.sequence in seen:
                continue
            seen.add(record.sequence)
            score = sum(
                uncovered.get(kmer, 0)
                for kmer in set(canonical_kmers(record.sequence, k))
            )
            if score <= 0:
                continue
            serial += 1
            row = (score, serial, record)
            if len(heap) < limit:
                heapq.heappush(heap, row)
            elif row[:2] > heap[0][:2]:
                heapq.heapreplace(heap, row)
    return [row[2] for row in sorted(heap, reverse=True)]


def greedy_select(
    candidates: list[Record],
    uncovered: collections.Counter[int],
    *,
    k: int,
    max_records: int,
) -> tuple[list[Record], list[dict[str, str]]]:
    candidate_kmers = [
        {kmer for kmer in canonical_kmers(record.sequence, k) if kmer in uncovered}
        for record in candidates
    ]
    postings: dict[int, list[int]] = collections.defaultdict(list)
    scores = []
    for index, kmers in enumerate(candidate_kmers):
        score = sum(uncovered[kmer] for kmer in kmers)
        scores.append(score)
        for kmer in kmers:
            postings[kmer].append(index)
    heap = [(-score, index) for index, score in enumerate(scores) if score > 0]
    heapq.heapify(heap)
    covered: set[int] = set()
    selected: list[Record] = []
    report: list[dict[str, str]] = []
    selected_ids: set[int] = set()
    while heap and len(selected) < max_records:
        negative, index = heapq.heappop(heap)
        if index in selected_ids or -negative != scores[index]:
            continue
        score = scores[index]
        if score <= 0:
            break
        selected_ids.add(index)
        selected.append(candidates[index])
        novel = candidate_kmers[index] - covered
        report.append(
            {
                "rank": str(len(selected)),
                "source": candidates[index].source,
                "name": candidates[index].header.split()[0],
                "length": str(len(candidates[index].sequence)),
                "marginal_weight": str(score),
                "novel_read_kmers": str(len(novel)),
            }
        )
        for kmer in novel:
            covered.add(kmer)
            weight = uncovered[kmer]
            for other in postings[kmer]:
                if other not in selected_ids and scores[other] > 0:
                    scores[other] -= weight
                    heapq.heappush(heap, (-scores[other], other))
    return selected, report


def greedy_select_mate_cover(
    candidates: list[Record],
    covers_by_name: dict[str, set[tuple[str, int]]],
    baseline_mapped: set[tuple[str, int]],
    *,
    max_records: int,
    partner_mapped_weight: int,
    pair_completion_bonus: int = 0,
    initial_covered: set[tuple[str, int]] | None = None,
) -> tuple[list[Record], list[dict[str, str]]]:
    candidate_covers = [
        set(covers_by_name.get(record.header.split()[0], ())) for record in candidates
    ]
    weights: dict[tuple[str, int], int] = {}
    postings: dict[tuple[str, int], list[int]] = collections.defaultdict(list)
    pair_postings: dict[str, set[int]] = collections.defaultdict(set)
    covered: set[tuple[str, int]] = set(initial_covered or ())
    scores: list[int] = []
    for index, mates in enumerate(candidate_covers):
        score = 0
        for name, mate in mates:
            other = (name, 2 if mate == 1 else 1)
            weight = partner_mapped_weight if other in baseline_mapped else 1
            weights[(name, mate)] = weight
            if (name, mate) not in covered:
                score += weight
            postings[(name, mate)].append(index)
            pair_postings[name].add(index)
        scores.append(score)
    active_pair_bonuses: list[set[str]] = [set() for _ in candidates]

    def completes_uncovered_pair(index: int, name: str) -> bool:
        first = (name, 1)
        second = (name, 2)
        already = baseline_mapped | covered
        if first in already and second in already:
            return False
        candidate = candidate_covers[index]
        return (first in already or first in candidate) and (
            second in already or second in candidate
        )

    if pair_completion_bonus > 0:
        for index, mates in enumerate(candidate_covers):
            for name in {name for name, _ in mates}:
                if completes_uncovered_pair(index, name):
                    active_pair_bonuses[index].add(name)
                    scores[index] += pair_completion_bonus
    heap = [(-score, index) for index, score in enumerate(scores) if score > 0]
    heapq.heapify(heap)
    selected: list[Record] = []
    selected_ids: set[int] = set()
    report: list[dict[str, str]] = []
    while heap and len(selected) < max_records:
        negative, index = heapq.heappop(heap)
        if index in selected_ids or -negative != scores[index]:
            continue
        score = scores[index]
        if score <= 0:
            break
        selected_ids.add(index)
        selected.append(candidates[index])
        novel = candidate_covers[index] - covered
        report.append(
            {
                "rank": str(len(selected)),
                "source": candidates[index].source,
                "name": candidates[index].header.split()[0],
                "length": str(len(candidates[index].sequence)),
                "marginal_weight": str(score),
                "novel_read_kmers": "",
                "rescued_mates": str(len(novel)),
            }
        )
        affected_pairs = {name for name, _ in novel}
        for mate in novel:
            covered.add(mate)
            weight = weights[mate]
            for other in postings[mate]:
                if other not in selected_ids and scores[other] > 0:
                    scores[other] -= weight
                    heapq.heappush(heap, (-scores[other], other))
        if pair_completion_bonus > 0:
            for name in affected_pairs:
                for other in pair_postings[name]:
                    if other in selected_ids:
                        continue
                    active = name in active_pair_bonuses[other]
                    should_be_active = completes_uncovered_pair(other, name)
                    if active == should_be_active:
                        continue
                    if should_be_active:
                        active_pair_bonuses[other].add(name)
                        scores[other] += pair_completion_bonus
                    else:
                        active_pair_bonuses[other].remove(name)
                        scores[other] -= pair_completion_bonus
                    heapq.heappush(heap, (-scores[other], other))
    return selected, report


def select_contained_baseline_replacements(
    baseline: list[Record],
    candidates: list[Record],
    covers_by_name: dict[str, set[tuple[str, int]]],
    *,
    min_added_bases: int,
    max_added_bases: int,
    max_contained_baselines: int,
    mode: str,
) -> tuple[list[Record], list[Record], set[tuple[str, int]], list[dict[str, str]]]:
    if not baseline or not candidates:
        return baseline, [], set(), []
    seed_len = min(24, min(len(record.sequence) for record in baseline))
    prefix_index: dict[str, list[int]] = collections.defaultdict(list)
    for index, record in enumerate(baseline):
        prefix_index[record.sequence[:seed_len]].append(index)

    candidate_hits: list[set[int]] = []
    choices: dict[int, list[int]] = collections.defaultdict(list)
    for candidate_index, candidate in enumerate(candidates):
        hits: set[int] = set()
        sequence = candidate.sequence
        for offset in range(len(sequence) - seed_len + 1):
            for baseline_index in prefix_index.get(
                sequence[offset : offset + seed_len], ()
            ):
                if baseline[baseline_index].sequence in sequence:
                    hits.add(baseline_index)
        candidate_hits.append(hits)
        if not hits or (
            max_contained_baselines > 0 and len(hits) > max_contained_baselines
        ):
            continue
        cover = len(covers_by_name.get(candidate.header.split()[0], ()))
        if cover == 0:
            continue
        for baseline_index in hits:
            added = len(sequence) - len(baseline[baseline_index].sequence)
            if added < min_added_bases or (
                max_added_bases > 0 and added > max_added_bases
            ):
                continue
            choices[baseline_index].append(candidate_index)

    def rank(candidate_index: int, baseline_index: int) -> tuple[float, ...]:
        candidate = candidates[candidate_index]
        cover = len(covers_by_name.get(candidate.header.split()[0], ()))
        added = len(candidate.sequence) - len(baseline[baseline_index].sequence)
        if mode == "max-cover":
            return (-cover, added, len(candidate.sequence), candidate_index)
        if mode == "density":
            return (-cover / max(1, added), -cover, added, candidate_index)
        return (added, -cover, len(candidate.sequence), candidate_index)

    selected_indexes = {
        min(indexes, key=lambda index: rank(index, baseline_index))
        for baseline_index, indexes in choices.items()
    }
    replaced: set[int] = set()
    replacements: list[Record] = []
    covered: set[tuple[str, int]] = set()
    rows: list[dict[str, str]] = []
    for candidate_index in sorted(selected_indexes):
        candidate = candidates[candidate_index]
        eligible_hits = {
            baseline_index
            for baseline_index in candidate_hits[candidate_index]
            if baseline_index in choices
            and candidate_index in choices[baseline_index]
        }
        novel_hits = eligible_hits - replaced
        if not novel_hits:
            continue
        replaced.update(novel_hits)
        replacements.append(candidate)
        candidate_cover = covers_by_name.get(candidate.header.split()[0], set())
        novel_mates = candidate_cover - covered
        covered.update(candidate_cover)
        rows.append(
            {
                "rank": str(len(rows) + 1),
                "source": candidate.source,
                "name": candidate.header.split()[0],
                "length": str(len(candidate.sequence)),
                "marginal_weight": str(len(novel_mates)),
                "novel_read_kmers": "",
                "rescued_mates": str(len(novel_mates)),
                "replacement_baselines": str(len(novel_hits)),
            }
        )
    remaining = [
        record for index, record in enumerate(baseline) if index not in replaced
    ]
    return remaining, replacements, covered, rows


def write_fasta(path: Path, baseline: list[Record], selected: list[Record]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for index, record in enumerate([*baseline, *selected], 1):
            origin = "baseline" if index <= len(baseline) else "read_kmer_refill"
            handle.write(
                f">refill_{index} origin={origin} source_name={record.header.split()[0]}\n"
            )
            for offset in range(0, len(record.sequence), 80):
                handle.write(record.sequence[offset : offset + 80] + "\n")


def write_report(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        if not rows:
            return
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", required=True, type=Path)
    parser.add_argument("--candidate", action="append", required=True, type=Path)
    parser.add_argument("--reads", action="append", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--report", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--read-count-cap", type=int, default=10)
    parser.add_argument("--preselect", type=int, default=5000)
    parser.add_argument("--max-records", type=int, default=173)
    parser.add_argument(
        "--unmapped-sam",
        type=Path,
        help="score only mates flagged unmapped in this baseline SAM",
    )
    parser.add_argument(
        "--candidate-sam",
        type=Path,
        help="select candidates by direct coverage of baseline-unmapped mates",
    )
    parser.add_argument("--partner-mapped-weight", type=int, default=2)
    parser.add_argument(
        "--pair-completion-bonus",
        type=int,
        default=0,
        help=(
            "dynamic bonus for a candidate that completes both mates of a pair; "
            "zero disables"
        ),
    )
    parser.add_argument(
        "--replace-contained-baseline",
        action="store_true",
        help="replace exactly contained baseline records with longer mapped candidates",
    )
    parser.add_argument("--contained-replacement-min-added-bases", type=int, default=10)
    parser.add_argument("--contained-replacement-max-added-bases", type=int, default=1000)
    parser.add_argument("--contained-replacement-max-baselines", type=int, default=3)
    parser.add_argument(
        "--contained-replacement-mode",
        choices=["shortest", "max-cover", "density"],
        default="shortest",
    )
    parser.add_argument(
        "--drop-unmapped-baseline",
        action="store_true",
        help="drop baseline records with no primary mapped mate in --unmapped-sam",
    )
    parser.add_argument(
        "--baseline-min-mapped",
        type=int,
        default=0,
        help="retain only baseline records with at least this many primary mapped mates",
    )
    parser.add_argument(
        "--protect-previous-tier-min-len",
        type=int,
        default=0,
        help=(
            "also retain records one mapped mate below --baseline-min-mapped "
            "when their length reaches this threshold"
        ),
    )
    parser.add_argument(
        "--protect-low-mapped-min-len",
        type=int,
        default=0,
        help="retain any below-threshold baseline record reaching this length",
    )
    parser.add_argument(
        "--total-max-records",
        type=int,
        help="derive refill count so baseline plus selected records does not exceed this total",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    baseline = list(read_fasta(args.baseline))
    original_baseline_records = len(baseline)
    baseline_min_mapped = max(
        args.baseline_min_mapped,
        1 if args.drop_unmapped_baseline else 0,
    )
    if baseline_min_mapped > 0:
        if args.unmapped_sam is None:
            raise SystemExit("baseline mapped-read filtering requires --unmapped-sam")
        reference_counts = mapped_reference_counts_from_sam(args.unmapped_sam)
        baseline = [
            record
            for record in baseline
            if reference_counts[record.header.split()[0]] >= baseline_min_mapped
            or (
                args.protect_low_mapped_min_len > 0
                and len(record.sequence) >= args.protect_low_mapped_min_len
            )
            or (
                args.protect_previous_tier_min_len > 0
                and reference_counts[record.header.split()[0]]
                == baseline_min_mapped - 1
                and len(record.sequence) >= args.protect_previous_tier_min_len
            )
        ]
    selected_mates = (
        unmapped_mates_from_sam(args.unmapped_sam) if args.unmapped_sam else None
    )
    replacement_count = 0
    if args.candidate_sam:
        if args.unmapped_sam is None:
            raise SystemExit("--candidate-sam requires --unmapped-sam")
        baseline_mapped = mapped_mates_from_sam(args.unmapped_sam)
        covers = candidate_cover_sets_from_sam(args.candidate_sam, baseline_mapped)
        baseline_sequences = {row.sequence for row in baseline}
        candidates = [
            record
            for path in args.candidate
            for record in read_fasta(path)
            if record.sequence not in baseline_sequences
        ]
        replacements: list[Record] = []
        replacement_report: list[dict[str, str]] = []
        initially_covered: set[tuple[str, int]] = set()
        if args.replace_contained_baseline:
            baseline, replacements, initially_covered, replacement_report = (
                select_contained_baseline_replacements(
                    baseline,
                    candidates,
                    covers,
                    min_added_bases=args.contained_replacement_min_added_bases,
                    max_added_bases=args.contained_replacement_max_added_bases,
                    max_contained_baselines=args.contained_replacement_max_baselines,
                    mode=args.contained_replacement_mode,
                )
            )
            replacement_names = {
                record.header.split()[0] for record in replacements
            }
            candidates = [
                record
                for record in candidates
                if record.header.split()[0] not in replacement_names
            ]
        max_records = args.max_records
        if args.total_max_records is not None:
            max_records = max(
                0, args.total_max_records - len(baseline) - len(replacements)
            )
        refill, refill_report = greedy_select_mate_cover(
            candidates,
            covers,
            baseline_mapped,
            max_records=max_records,
            partner_mapped_weight=args.partner_mapped_weight,
            pair_completion_bonus=args.pair_completion_bonus,
            initial_covered=initially_covered,
        )
        for offset, row in enumerate(refill_report, len(replacement_report) + 1):
            row["rank"] = str(offset)
            row["replacement_baselines"] = ""
        selected = [*replacements, *refill]
        report = [*replacement_report, *refill_report]
        replacement_count = len(replacements)
        uncovered_count: int | str = "direct_mate_cover"
    else:
        if args.replace_contained_baseline:
            raise SystemExit("--replace-contained-baseline requires --candidate-sam")
        max_records = args.max_records
        if args.total_max_records is not None:
            max_records = max(0, args.total_max_records - len(baseline))
        uncovered = build_uncovered_read_counts(
            args.reads,
            baseline,
            k=args.k,
            count_cap=args.read_count_cap,
            selected_mates=selected_mates,
        )
        candidates = top_scoring_candidates(
            args.candidate,
            uncovered,
            k=args.k,
            limit=args.preselect,
            baseline_sequences={record.sequence for record in baseline},
        )
        selected, report = greedy_select(
            candidates, uncovered, k=args.k, max_records=max_records
        )
        uncovered_count = len(uncovered)
    write_fasta(args.output, baseline, selected)
    write_report(args.report, report)
    print(
        f"baseline={len(baseline)} baseline_dropped={original_baseline_records - len(baseline)} "
        f"uncovered_read_kmers={uncovered_count} "
        f"selected_mates={len(selected_mates) if selected_mates is not None else 'all'} "
        f"preselected={len(candidates)} replacements={replacement_count} "
        f"selected={len(selected)}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
