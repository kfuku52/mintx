#!/usr/bin/env python3
"""Diagnose full-kmer/not-full transcripts covered by exact assembly segments."""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path


BASES = {"A", "C", "G", "T"}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True, help="truth transcript FASTA")
    parser.add_argument("--assembly", required=True, help="assembly FASTA")
    parser.add_argument(
        "--per-transcript",
        required=True,
        help="per-transcript TSV from evaluate_sim.py",
    )
    parser.add_argument("--out", required=True, help="diagnostic TSV")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-segment-bases", type=int, default=200)
    parser.add_argument("--secondary-min-segment-bases", type=int, default=80)
    parser.add_argument("--cover-threshold", type=float, default=0.9)
    parser.add_argument("--min-delete-bases", type=int, default=40)
    parser.add_argument("--max-delete-bases", type=int, default=360)
    args = parser.parse_args()

    truth = dict(read_fasta(Path(args.truth), split_name=True))
    assembly = [
        AssemblyRecord(header, seq, record_class(header))
        for header, seq in read_fasta(Path(args.assembly), split_name=False)
    ]
    unique_kmers = truth_unique_kmer_counts(truth, args.k)

    rows = []
    with Path(args.per_transcript).open() as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["full_kmer"] != "1" or row["full_interval"] == "1":
                continue
            target = truth.get(row["transcript"])
            if target is None:
                continue
            primary = segment_cover(target, assembly, args.k, args.min_segment_bases)
            secondary = segment_cover(
                target,
                assembly,
                args.k,
                args.secondary_min_segment_bases,
            )
            cover_chain = select_cover_chain(primary.segments, len(target))
            transition_stats = segment_transition_stats(cover_chain)
            trimmed_chain = build_trimmed_chain(cover_chain)
            boundary_chain = build_boundary_chain(cover_chain)
            boundary_hits = truth_hits(boundary_chain, truth) if boundary_chain else []
            single_delete = best_single_delete_rescue(
                target,
                assembly,
                args.min_delete_bases,
                args.max_delete_bases,
            )
            category = classify(
                single_delete,
                primary,
                secondary,
                unique_kmers.get(row["transcript"], 0),
                row["status"],
                args.cover_threshold,
            )
            rows.append(
                {
                    "transcript": row["transcript"],
                    "length": row["length"],
                    "status": row["status"],
                    "interval_coverage": row["interval_coverage"],
                    "kmer_coverage": row["kmer_coverage"],
                    "largest_gap_bases": row["largest_gap_bases"],
                    "unique_kmers": unique_kmers.get(row["transcript"], 0),
                    "category": category,
                    "single_delete_record": single_delete["record"] if single_delete else "",
                    "single_delete_record_class": single_delete["record_class"]
                    if single_delete
                    else "",
                    "single_delete_record_len": single_delete["record_len"]
                    if single_delete
                    else "",
                    "single_delete_start": single_delete["delete_start"]
                    if single_delete
                    else "",
                    "single_delete_end": single_delete["delete_end"]
                    if single_delete
                    else "",
                    "single_delete_len": single_delete["delete_len"]
                    if single_delete
                    else "",
                    "segment_min_bases": args.min_segment_bases,
                    "segment_coverage": f"{primary.coverage:.12g}",
                    "segment_largest_gap": primary.largest_gap,
                    "segment_count": len(primary.segments),
                    "segment_merged_intervals": format_intervals(primary.merged_intervals),
                    "segment_record_classes": format_counter(primary.record_classes),
                    "segment_top_records": format_top_segments(primary.segments),
                    "segment_cover_records": format_cover_records(cover_chain),
                    "segment_transition_count": transition_stats["count"],
                    "segment_transition_min_truth_overlap": transition_stats[
                        "min_truth_overlap"
                    ],
                    "segment_transition_max_truth_gap": transition_stats["max_truth_gap"],
                    "segment_transition_max_discard_bases": transition_stats[
                        "max_discard_bases"
                    ],
                    "segment_transitions": format_segment_transitions(cover_chain),
                    "segment_trimmed_chain_status": chain_status(trimmed_chain, target),
                    "segment_trimmed_chain_len": len(trimmed_chain) if trimmed_chain else "",
                    "segment_boundary_chain_status": chain_status(boundary_chain, target),
                    "segment_boundary_chain_len": len(boundary_chain) if boundary_chain else "",
                    "segment_boundary_chain_extra_bases": (
                        len(boundary_chain) - len(target) if boundary_chain else ""
                    ),
                    "segment_boundary_truth_hits": ",".join(boundary_hits),
                    "secondary_segment_min_bases": args.secondary_min_segment_bases,
                    "secondary_segment_coverage": f"{secondary.coverage:.12g}",
                    "secondary_segment_largest_gap": secondary.largest_gap,
                    "secondary_segment_count": len(secondary.segments),
                    "secondary_segment_merged_intervals": format_intervals(
                        secondary.merged_intervals
                    ),
                    "secondary_segment_record_classes": format_counter(
                        secondary.record_classes
                    ),
                }
            )

    fields = [
        "transcript",
        "length",
        "status",
        "interval_coverage",
        "kmer_coverage",
        "largest_gap_bases",
        "unique_kmers",
        "category",
        "single_delete_record",
        "single_delete_record_class",
        "single_delete_record_len",
        "single_delete_start",
        "single_delete_end",
        "single_delete_len",
        "segment_min_bases",
        "segment_coverage",
        "segment_largest_gap",
        "segment_count",
        "segment_merged_intervals",
        "segment_record_classes",
        "segment_top_records",
        "segment_cover_records",
        "segment_transition_count",
        "segment_transition_min_truth_overlap",
        "segment_transition_max_truth_gap",
        "segment_transition_max_discard_bases",
        "segment_transitions",
        "segment_trimmed_chain_status",
        "segment_trimmed_chain_len",
        "segment_boundary_chain_status",
        "segment_boundary_chain_len",
        "segment_boundary_chain_extra_bases",
        "segment_boundary_truth_hits",
        "secondary_segment_min_bases",
        "secondary_segment_coverage",
        "secondary_segment_largest_gap",
        "secondary_segment_count",
        "secondary_segment_merged_intervals",
        "secondary_segment_record_classes",
    ]
    with Path(args.out).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return 0


class AssemblyRecord:
    def __init__(self, header: str, seq: str, record_class: str):
        self.header = header
        self.seq = seq
        self.record_class = record_class


class SegmentCover:
    def __init__(
        self,
        coverage: float,
        largest_gap: int,
        segments: list[dict[str, object]],
        merged_intervals: list[tuple[int, int]],
        record_classes: Counter[str],
    ):
        self.coverage = coverage
        self.largest_gap = largest_gap
        self.segments = segments
        self.merged_intervals = merged_intervals
        self.record_classes = record_classes


def read_fasta(path: Path, split_name: bool) -> list[tuple[str, str]]:
    records = []
    name = None
    seq: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq).upper()))
                name = line[1:].split()[0] if split_name else line[1:]
                seq = []
            elif name is not None:
                seq.append(line)
    if name is not None:
        records.append((name, "".join(seq).upper()))
    return records


def truth_unique_kmer_counts(truth: dict[str, str], k: int) -> dict[str, int]:
    per_transcript = {name: kmers(seq, k) for name, seq in truth.items()}
    counts = Counter(kmer for tx_kmers in per_transcript.values() for kmer in tx_kmers)
    return {
        name: sum(1 for kmer in tx_kmers if counts[kmer] == 1)
        for name, tx_kmers in per_transcript.items()
    }


def kmers(seq: str, k: int) -> set[str]:
    if len(seq) < k:
        return set()
    return {
        canonical_kmer(seq[idx : idx + k])
        for idx in range(len(seq) - k + 1)
        if set(seq[idx : idx + k]) <= BASES
    }


def canonical_kmer(kmer: str) -> str:
    reverse = revcomp(kmer)
    return min(kmer, reverse)


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


def segment_cover(
    target: str,
    assembly: list[AssemblyRecord],
    k: int,
    min_segment_bases: int,
) -> SegmentCover:
    if k <= 0 or min_segment_bases <= 0 or len(target) < min_segment_bases:
        return SegmentCover(0.0, len(target), [], [], Counter())
    target_index = defaultdict(list)
    if len(target) >= k:
        for idx in range(len(target) - k + 1):
            target_index[target[idx : idx + k]].append(idx)

    segments = []
    seen = set()
    for record_idx, record in enumerate(assembly):
        for orient, seq in [("+", record.seq), ("-", revcomp(record.seq))]:
            if len(seq) < k:
                continue
            for asm_pos in range(len(seq) - k + 1):
                seed = seq[asm_pos : asm_pos + k]
                for target_pos in target_index.get(seed, []):
                    target_start, asm_start, target_end, asm_end = extend_exact_match(
                        target,
                        target_pos,
                        seq,
                        asm_pos,
                        k,
                    )
                    if target_end - target_start < min_segment_bases:
                        continue
                    key = (
                        target_start,
                        target_end,
                        record_idx,
                        orient,
                        asm_start,
                        asm_end,
                    )
                    if key in seen:
                        continue
                    seen.add(key)
                    segments.append(
                        {
                            "target_start": target_start,
                            "target_end": target_end,
                            "record": record.header,
                            "record_class": record.record_class,
                            "orientation": orient,
                            "assembly_start": asm_start,
                            "assembly_end": asm_end,
                            "record_len": len(seq),
                            "sequence": seq,
                            "length": target_end - target_start,
                        }
                    )

    kept = remove_contained_segments(segments)
    merged = merge_intervals(
        [(int(seg["target_start"]), int(seg["target_end"])) for seg in kept]
    )
    covered = sum(end - start for start, end in merged)
    coverage = covered / len(target) if target else 0.0
    largest_gap = largest_uncovered_gap(merged, len(target))
    record_classes = Counter(str(seg["record_class"]) for seg in kept)
    return SegmentCover(coverage, largest_gap, kept, merged, record_classes)


def extend_exact_match(
    target: str,
    target_pos: int,
    assembly: str,
    assembly_pos: int,
    seed_len: int,
) -> tuple[int, int, int, int]:
    target_start = target_pos
    assembly_start = assembly_pos
    while (
        target_start > 0
        and assembly_start > 0
        and target[target_start - 1] == assembly[assembly_start - 1]
    ):
        target_start -= 1
        assembly_start -= 1
    target_end = target_pos + seed_len
    assembly_end = assembly_pos + seed_len
    while (
        target_end < len(target)
        and assembly_end < len(assembly)
        and target[target_end] == assembly[assembly_end]
    ):
        target_end += 1
        assembly_end += 1
    return target_start, assembly_start, target_end, assembly_end


def remove_contained_segments(segments: list[dict[str, object]]) -> list[dict[str, object]]:
    ordered = sorted(
        segments,
        key=lambda seg: (
            int(seg["target_start"]),
            -(int(seg["target_end"]) - int(seg["target_start"])),
            str(seg["record"]),
            str(seg["orientation"]),
            int(seg["assembly_start"]),
        ),
    )
    kept = []
    for segment in ordered:
        start = int(segment["target_start"])
        end = int(segment["target_end"])
        if any(
            int(existing["target_start"]) <= start
            and end <= int(existing["target_end"])
            for existing in kept
        ):
            continue
        kept.append(segment)
    return kept


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    merged = []
    for start, end in sorted(intervals):
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(start, end) for start, end in merged]


def largest_uncovered_gap(intervals: list[tuple[int, int]], length: int) -> int:
    if not intervals:
        return length
    largest = intervals[0][0]
    for (_, previous_end), (next_start, _) in zip(intervals, intervals[1:]):
        largest = max(largest, next_start - previous_end)
    largest = max(largest, length - intervals[-1][1])
    return largest


def best_single_delete_rescue(
    target: str,
    assembly: list[AssemblyRecord],
    min_delete_bases: int,
    max_delete_bases: int,
) -> dict[str, object] | None:
    best = None
    for record in assembly:
        candidate = single_delete_rescue(
            target,
            record,
            min_delete_bases,
            max_delete_bases,
        )
        if candidate is None:
            continue
        if best is None or rescue_rank(candidate) > rescue_rank(best):
            best = candidate
    return best


def single_delete_rescue(
    target: str,
    record: AssemblyRecord,
    min_delete_bases: int,
    max_delete_bases: int,
) -> dict[str, object] | None:
    if len(record.seq) <= len(target):
        return None
    delete_len = len(record.seq) - len(target)
    if delete_len < min_delete_bases or delete_len > max_delete_bases:
        return None
    prefix = common_prefix_len(record.seq, target)
    suffix = common_suffix_len(record.seq, target)
    lower = max(0, len(target) - suffix)
    upper = min(prefix, len(target))
    if lower > upper:
        return None
    delete_start = lower
    return {
        "record": record.header,
        "record_class": record.record_class,
        "record_len": len(record.seq),
        "delete_start": delete_start,
        "delete_end": delete_start + delete_len,
        "delete_len": delete_len,
        "left_anchor": delete_start,
        "right_anchor": len(target) - delete_start,
    }


def rescue_rank(candidate: dict[str, object]) -> tuple[int, int, int]:
    return (
        min(int(candidate["left_anchor"]), int(candidate["right_anchor"])),
        int(candidate["record_len"]),
        -int(candidate["delete_len"]),
    )


def common_prefix_len(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    for idx in range(limit):
        if left[idx] != right[idx]:
            return idx
    return limit


def common_suffix_len(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    for idx in range(1, limit + 1):
        if left[-idx] != right[-idx]:
            return idx - 1
    return limit


def classify(
    single_delete: dict[str, object] | None,
    primary: SegmentCover,
    secondary: SegmentCover,
    unique_kmers: int,
    status: str,
    threshold: float,
) -> str:
    if single_delete is not None:
        return "single_delete_truth"
    if primary.coverage >= threshold:
        return "long_segments_cover"
    if secondary.coverage >= threshold:
        return "secondary_segments_cover"
    if unique_kmers == 0:
        return "no_unique_kmers"
    if unique_kmers < 10:
        return "few_unique_kmers"
    if status == "partial":
        return "partial_uncovered"
    return "missing_with_unique_kmers"


def record_class(header: str) -> str:
    names = []
    for marker, name in [
        ("delete_patch:", "delete"),
        ("graph_delete:", "graph"),
        ("internal_merge:", "imerge"),
        ("prefix_graft:", "prefix"),
        ("bubble_merge:", "bubble"),
        ("record_delete:", "record"),
    ]:
        if marker in header:
            names.append(name)
    if names:
        return "+".join(names)
    if "|" in header:
        return "stitched"
    return "plain"


def format_intervals(intervals: list[tuple[int, int]]) -> str:
    return ";".join(f"{start}-{end}" for start, end in intervals)


def format_counter(counter: Counter[str]) -> str:
    return ";".join(f"{key}:{counter[key]}" for key in sorted(counter))


def format_top_segments(segments: list[dict[str, object]], limit: int = 5) -> str:
    ranked = sorted(segments, key=lambda seg: -int(seg["length"]))[:limit]
    return ";".join(
        "{start}-{end}:{length}:{klass}:{orient}:{record}".format(
            start=seg["target_start"],
            end=seg["target_end"],
            length=seg["length"],
            klass=seg["record_class"],
            orient=seg["orientation"],
            record=str(seg["record"]).split()[0],
        )
        for seg in ranked
    )


def select_cover_chain(
    segments: list[dict[str, object]],
    target_len: int,
) -> list[dict[str, object]]:
    remaining = sorted(
        segments,
        key=lambda seg: (
            int(seg["target_start"]),
            -int(seg["target_end"]),
            str(seg["record"]),
            str(seg["orientation"]),
            int(seg["assembly_start"]),
        ),
    )
    chain = []
    current_end = 0
    while remaining and current_end < target_len:
        candidates = [
            seg
            for seg in remaining
            if int(seg["target_start"]) <= current_end < int(seg["target_end"])
        ]
        if not candidates:
            next_start = min(int(seg["target_start"]) for seg in remaining)
            candidates = [
                seg for seg in remaining if int(seg["target_start"]) == next_start
            ]
        best = max(
            candidates,
            key=lambda seg: (
                int(seg["target_end"]),
                int(seg["length"]),
                -int(seg["target_start"]),
                str(seg["record"]),
            ),
        )
        chain.append(best)
        remaining.remove(best)
        current_end = max(current_end, int(best["target_end"]))
    return chain


def format_cover_records(chain: list[dict[str, object]]) -> str:
    return ";".join(
        "{start}-{end}:{klass}:{orient}:{record}".format(
            start=seg["target_start"],
            end=seg["target_end"],
            klass=seg["record_class"],
            orient=seg["orientation"],
            record=str(seg["record"]).split()[0],
        )
        for seg in chain
    )


def segment_transition_stats(chain: list[dict[str, object]]) -> dict[str, object]:
    transitions = list(segment_transitions(chain))
    if not transitions:
        return {
            "count": 0,
            "min_truth_overlap": "",
            "max_truth_gap": "",
            "max_discard_bases": "",
        }
    return {
        "count": len(transitions),
        "min_truth_overlap": min(item["truth_overlap"] for item in transitions),
        "max_truth_gap": max(item["truth_gap"] for item in transitions),
        "max_discard_bases": max(
            max(item["left_suffix_bases"], item["right_prefix_bases"])
            for item in transitions
        ),
    }


def format_segment_transitions(chain: list[dict[str, object]]) -> str:
    return ";".join(
        (
            "{left}->{right}:gap={truth_gap}:ov={truth_overlap}:"
            "left_suffix={left_suffix_bases}:right_prefix={right_prefix_bases}:"
            "{left_class}/{right_class}"
        ).format(**item)
        for item in segment_transitions(chain)
    )


def segment_transitions(
    chain: list[dict[str, object]],
) -> list[dict[str, object]]:
    transitions = []
    for left, right in zip(chain, chain[1:]):
        truth_gap = max(0, int(right["target_start"]) - int(left["target_end"]))
        truth_overlap = max(0, int(left["target_end"]) - int(right["target_start"]))
        transitions.append(
            {
                "left": str(left["record"]).split()[0],
                "right": str(right["record"]).split()[0],
                "truth_gap": truth_gap,
                "truth_overlap": truth_overlap,
                "left_suffix_bases": int(left["record_len"])
                - int(left["assembly_end"]),
                "right_prefix_bases": int(right["assembly_start"]),
                "left_class": str(left["record_class"]),
                "right_class": str(right["record_class"]),
            }
        )
    return transitions


def build_trimmed_chain(chain: list[dict[str, object]]) -> str | None:
    if not chain:
        return None
    pieces = []
    current_target_end = 0
    for segment in chain:
        target_start = int(segment["target_start"])
        target_end = int(segment["target_end"])
        if target_start > current_target_end:
            return None
        skip = max(0, current_target_end - target_start)
        assembly_start = int(segment["assembly_start"]) + skip
        assembly_end = int(segment["assembly_end"])
        if assembly_start > assembly_end:
            continue
        pieces.append(str(segment["sequence"])[assembly_start:assembly_end])
        current_target_end = max(current_target_end, target_end)
    return "".join(pieces)


def build_boundary_chain(chain: list[dict[str, object]]) -> str | None:
    if not chain:
        return None
    first = chain[0]
    sequence = str(first["sequence"])[: int(first["assembly_end"])]
    current_target_end = int(first["target_end"])
    for segment in chain[1:]:
        target_start = int(segment["target_start"])
        skip = max(0, current_target_end - target_start)
        assembly_start = int(segment["assembly_start"]) + skip
        sequence += str(segment["sequence"])[assembly_start:]
        current_target_end = max(current_target_end, int(segment["target_end"]))
    return sequence


def chain_status(seq: str | None, target: str) -> str:
    if not seq:
        return "none"
    if seq == target:
        return "exact"
    reverse = revcomp(seq)
    if seq in target or reverse in target:
        return "contained"
    return "uncontained"


def truth_hits(seq: str | None, truth: dict[str, str]) -> list[str]:
    if not seq:
        return []
    reverse = revcomp(seq)
    return [name for name, truth_seq in truth.items() if seq in truth_seq or reverse in truth_seq]


if __name__ == "__main__":
    raise SystemExit(main())
