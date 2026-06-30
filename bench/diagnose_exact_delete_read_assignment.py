#!/usr/bin/env python3
"""Assign read pairs between exact internal-delete component alternatives.

This diagnostic is truth-free except for optional annotation columns. It uses
the component confidence TSV to find a target record and its best longer source
record, builds source-only segment k-mers and target-only skip-junction k-mers,
then assigns each read pair to the side with stronger signature support.
"""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from dataclasses import dataclass
from itertools import zip_longest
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

RATIO_EPSILON = 1e-9


@dataclass
class DeleteCandidate:
    record_id: str
    source_record_id: str
    target_len: int
    source_len: int
    deleted_bases: int
    prefix_bases: int
    suffix_bases: int
    source_signature_kmers: set[int]
    target_signature_kmers: set[int]
    confidence_row: dict[str, str]
    annotation: dict[str, str]
    signature_hit_pairs: int = 0
    source_assigned_pairs: int = 0
    target_assigned_pairs: int = 0
    ambiguous_signature_pairs: int = 0
    low_signature_pairs: int = 0
    source_signature_hits: int = 0
    target_signature_hits: int = 0


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, help="component FASTA")
    parser.add_argument("--confidence", required=True, help="component confidence TSV")
    parser.add_argument("--left", required=True, help="left FASTQ/FASTA reads")
    parser.add_argument("--right", help="right FASTQ/FASTA reads")
    parser.add_argument(
        "--structure",
        help="optional record truth-structure TSV for annotation by record_id",
    )
    parser.add_argument("-k", "--kmer", type=int, default=25)
    parser.add_argument("--min-hit-kmers", type=int, default=1)
    parser.add_argument("--min-hit-margin", type=int, default=1)
    parser.add_argument("--out", required=True, help="per exact-delete candidate TSV")
    parser.add_argument("--summary-out", help="optional aggregate TSV")
    args = parser.parse_args()

    if args.kmer <= 0 or args.kmer > 31:
        raise SystemExit("--kmer must be in 1..31")
    if args.min_hit_kmers <= 0:
        raise SystemExit("--min-hit-kmers must be positive")
    if args.min_hit_margin <= 0:
        raise SystemExit("--min-hit-margin must be positive")

    assembly = read_fasta(Path(args.assembly))
    confidence_rows = read_tsv(Path(args.confidence))
    annotations = read_annotations(Path(args.structure)) if args.structure else {}
    candidates = build_candidates(confidence_rows, assembly, annotations, args.kmer)
    stats = assign_read_pairs_to_candidates(
        candidates,
        Path(args.left),
        Path(args.right) if args.right else None,
        args.kmer,
        args.min_hit_kmers,
        args.min_hit_margin,
    )
    write_candidate_tsv(Path(args.out), candidates, stats)
    if args.summary_out:
        write_summary_tsv(Path(args.summary_out), summarize_candidates(candidates, stats))
    return 0


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records[name] = "".join(chunks).upper()
    return records


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        rows = [line for line in handle if line.strip() and not line.startswith("#")]
    if not rows:
        return []
    return list(csv.DictReader(rows, delimiter="\t"))


def read_annotations(path: Path) -> dict[str, dict[str, str]]:
    return {row.get("record_id", ""): row for row in read_tsv(path) if row.get("record_id")}


def build_candidates(
    confidence_rows: list[dict[str, str]],
    assembly: dict[str, str],
    annotations: dict[str, dict[str, str]],
    k: int,
) -> list[DeleteCandidate]:
    candidates = []
    for row in confidence_rows:
        record_id = row.get("record_id", "")
        source_record_id = row.get("best_exact_internal_delete_source_record_id", "")
        if not record_id or source_record_id in {"", "none", "None"}:
            continue
        source_seq = assembly.get(source_record_id)
        target_seq = assembly.get(record_id)
        if not source_seq or not target_seq:
            continue
        relation = exact_internal_delete_relation(source_seq, target_seq)
        if relation is None:
            continue
        deleted_bases, prefix_bases, suffix_bases = relation
        source_kmers = canonical_kmers(source_seq, k)
        target_kmers = canonical_kmers(target_seq, k)
        segment_end = len(source_seq) - suffix_bases
        segment_kmers = canonical_kmers(source_seq[prefix_bases:segment_end], k)
        candidates.append(
            DeleteCandidate(
                record_id=record_id,
                source_record_id=source_record_id,
                target_len=len(target_seq),
                source_len=len(source_seq),
                deleted_bases=deleted_bases,
                prefix_bases=prefix_bases,
                suffix_bases=suffix_bases,
                source_signature_kmers=segment_kmers - target_kmers,
                target_signature_kmers=target_kmers - source_kmers,
                confidence_row=row,
                annotation=annotations.get(record_id, {}),
            )
        )
    return candidates


def exact_internal_delete_relation(
    source_seq: str, target_seq: str
) -> tuple[int, int, int] | None:
    if len(source_seq) <= len(target_seq):
        return None
    prefix_bases = common_prefix_len(source_seq, target_seq)
    max_suffix = min(len(source_seq), len(target_seq)) - prefix_bases
    suffix_bases = common_suffix_len(source_seq, target_seq, max_suffix)
    inserted_bases = len(target_seq) - prefix_bases - suffix_bases
    deleted_bases = len(source_seq) - prefix_bases - suffix_bases
    if inserted_bases != 0 or deleted_bases <= 0:
        return None
    return deleted_bases, prefix_bases, suffix_bases


def common_prefix_len(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    idx = 0
    while idx < limit and left[idx] == right[idx]:
        idx += 1
    return idx


def common_suffix_len(left: str, right: str, max_len: int) -> int:
    idx = 0
    while idx < max_len and left[len(left) - 1 - idx] == right[len(right) - 1 - idx]:
        idx += 1
    return idx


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


def assign_read_pairs_to_candidates(
    candidates: list[DeleteCandidate],
    left: Path,
    right: Path | None,
    k: int,
    min_hit_kmers: int,
    min_hit_margin: int,
) -> dict[str, int]:
    source_index: dict[int, list[int]] = defaultdict(list)
    target_index: dict[int, list[int]] = defaultdict(list)
    for idx, candidate in enumerate(candidates):
        for kmer in candidate.source_signature_kmers:
            source_index[kmer].append(idx)
        for kmer in candidate.target_signature_kmers:
            target_index[kmer].append(idx)

    stats = {
        "input_pairs": 0,
        "pairs_with_any_signature_hit": 0,
        "candidate_signature_observations": 0,
    }
    for left_seq, right_seq in iter_read_pairs(left, right):
        stats["input_pairs"] += 1
        pair_kmers = canonical_kmers(left_seq, k)
        if right_seq:
            pair_kmers.update(canonical_kmers(right_seq, k))
        candidate_hits: dict[int, list[int]] = {}
        for kmer in pair_kmers:
            for idx in source_index.get(kmer, ()):
                candidate_hits.setdefault(idx, [0, 0])[0] += 1
            for idx in target_index.get(kmer, ()):
                candidate_hits.setdefault(idx, [0, 0])[1] += 1
        if candidate_hits:
            stats["pairs_with_any_signature_hit"] += 1
        for idx, (source_hits, target_hits) in candidate_hits.items():
            candidate = candidates[idx]
            candidate.signature_hit_pairs += 1
            candidate.source_signature_hits += source_hits
            candidate.target_signature_hits += target_hits
            stats["candidate_signature_observations"] += 1
            assign_candidate_pair(
                candidate,
                source_hits,
                target_hits,
                min_hit_kmers,
                min_hit_margin,
            )
    return stats


def assign_candidate_pair(
    candidate: DeleteCandidate,
    source_hits: int,
    target_hits: int,
    min_hit_kmers: int,
    min_hit_margin: int,
) -> None:
    best_hits = max(source_hits, target_hits)
    if best_hits < min_hit_kmers:
        candidate.low_signature_pairs += 1
    elif source_hits >= target_hits + min_hit_margin:
        candidate.source_assigned_pairs += 1
    elif target_hits >= source_hits + min_hit_margin:
        candidate.target_assigned_pairs += 1
    else:
        candidate.ambiguous_signature_pairs += 1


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
        chunks: list[str] = []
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


def iter_read_pairs(left: Path, right: Path | None):
    if right is None:
        for seq in iter_fastx(left):
            yield seq, ""
        return
    sentinel = object()
    for left_seq, right_seq in zip_longest(iter_fastx(left), iter_fastx(right), fillvalue=sentinel):
        if left_seq is sentinel or right_seq is sentinel:
            raise SystemExit("left/right FASTQ files have different record counts")
        yield left_seq, right_seq


def write_candidate_tsv(
    path: Path, candidates: list[DeleteCandidate], stats: dict[str, int]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = candidate_fields()
    with path.open("w", newline="") as handle:
        for key, value in stats.items():
            handle.write(f"#{key}\t{value}\n")
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        for candidate in candidates:
            writer.writerow(candidate_row(candidate, stats["input_pairs"]))


def candidate_fields() -> list[str]:
    return [
        "record_id",
        "source_record_id",
        "tier",
        "truth_status",
        "internal_gap_class",
        "component_id",
        "target_len",
        "source_len",
        "deleted_bases",
        "prefix_bases",
        "suffix_bases",
        "source_signature_kmers",
        "target_signature_kmers",
        "input_pairs",
        "signature_hit_pairs",
        "source_assigned_pairs",
        "target_assigned_pairs",
        "ambiguous_signature_pairs",
        "low_signature_pairs",
        "no_signature_hit_pairs",
        "source_signature_hits",
        "target_signature_hits",
        "source_to_target_assigned_ratio",
        "target_assigned_fraction",
        "source_assigned_fraction",
        "best_exact_internal_delete_source_target_records",
        "best_exact_internal_delete_source_target_abundance_fraction_sum",
        "exact_internal_delete_source_target_to_source_abundance_fraction_ratio",
        "exact_internal_delete_target_fraction_of_source_targets",
        "exact_internal_delete_source_target_abundance_fraction_rank",
        "max_exact_internal_delete_bases",
        "best_exact_internal_delete_source_len",
        "exact_internal_delete_abundance_fraction_ratio",
        "exact_internal_delete_source_to_target_fit_error_ratio",
    ]


def candidate_row(candidate: DeleteCandidate, input_pairs: int) -> dict[str, str | int]:
    no_hit = input_pairs - candidate.signature_hit_pairs
    return {
        "record_id": candidate.record_id,
        "source_record_id": candidate.source_record_id,
        "tier": candidate.confidence_row.get("tier", ""),
        "truth_status": annotation_value(candidate, "truth_status"),
        "internal_gap_class": annotation_value(candidate, "internal_gap_class"),
        "component_id": candidate.confidence_row.get("component_id", ""),
        "target_len": candidate.target_len,
        "source_len": candidate.source_len,
        "deleted_bases": candidate.deleted_bases,
        "prefix_bases": candidate.prefix_bases,
        "suffix_bases": candidate.suffix_bases,
        "source_signature_kmers": len(candidate.source_signature_kmers),
        "target_signature_kmers": len(candidate.target_signature_kmers),
        "input_pairs": input_pairs,
        "signature_hit_pairs": candidate.signature_hit_pairs,
        "source_assigned_pairs": candidate.source_assigned_pairs,
        "target_assigned_pairs": candidate.target_assigned_pairs,
        "ambiguous_signature_pairs": candidate.ambiguous_signature_pairs,
        "low_signature_pairs": candidate.low_signature_pairs,
        "no_signature_hit_pairs": no_hit,
        "source_signature_hits": candidate.source_signature_hits,
        "target_signature_hits": candidate.target_signature_hits,
        "source_to_target_assigned_ratio": format_float(
            candidate.source_assigned_pairs
            / (candidate.target_assigned_pairs + RATIO_EPSILON)
        ),
        "target_assigned_fraction": format_float(
            candidate.target_assigned_pairs / max(1, candidate.signature_hit_pairs)
        ),
        "source_assigned_fraction": format_float(
            candidate.source_assigned_pairs / max(1, candidate.signature_hit_pairs)
        ),
        "best_exact_internal_delete_source_target_records": candidate.confidence_row.get(
            "best_exact_internal_delete_source_target_records", ""
        ),
        "best_exact_internal_delete_source_target_abundance_fraction_sum": candidate.confidence_row.get(
            "best_exact_internal_delete_source_target_abundance_fraction_sum", ""
        ),
        "exact_internal_delete_source_target_to_source_abundance_fraction_ratio": candidate.confidence_row.get(
            "exact_internal_delete_source_target_to_source_abundance_fraction_ratio", ""
        ),
        "exact_internal_delete_target_fraction_of_source_targets": candidate.confidence_row.get(
            "exact_internal_delete_target_fraction_of_source_targets", ""
        ),
        "exact_internal_delete_source_target_abundance_fraction_rank": candidate.confidence_row.get(
            "exact_internal_delete_source_target_abundance_fraction_rank", ""
        ),
        "max_exact_internal_delete_bases": candidate.confidence_row.get(
            "max_exact_internal_delete_bases", ""
        ),
        "best_exact_internal_delete_source_len": candidate.confidence_row.get(
            "best_exact_internal_delete_source_len", ""
        ),
        "exact_internal_delete_abundance_fraction_ratio": candidate.confidence_row.get(
            "exact_internal_delete_abundance_fraction_ratio", ""
        ),
        "exact_internal_delete_source_to_target_fit_error_ratio": candidate.confidence_row.get(
            "exact_internal_delete_source_to_target_fit_error_ratio", ""
        ),
    }


def annotation_value(candidate: DeleteCandidate, key: str) -> str:
    return candidate.annotation.get(key, candidate.confidence_row.get(key, ""))


def format_float(value: float) -> str:
    return f"{value:.6g}"


def summarize_candidates(
    candidates: list[DeleteCandidate], stats: dict[str, int]
) -> list[dict[str, str | int]]:
    groups: dict[tuple[str, str], list[DeleteCandidate]] = defaultdict(list)
    groups[("all", "all")] = list(candidates)
    for candidate in candidates:
        groups[
            (
                annotation_value(candidate, "truth_status") or "unknown",
                annotation_value(candidate, "internal_gap_class") or "unknown",
            )
        ].append(candidate)

    rows = []
    for (truth_status, internal_gap_class), group in sorted(groups.items()):
        source_assigned = sum(candidate.source_assigned_pairs for candidate in group)
        target_assigned = sum(candidate.target_assigned_pairs for candidate in group)
        signature_hits = sum(candidate.signature_hit_pairs for candidate in group)
        rows.append(
            {
                "truth_status": truth_status,
                "internal_gap_class": internal_gap_class,
                "candidates": len(group),
                "input_pairs_per_candidate": stats["input_pairs"],
                "signature_hit_pairs": signature_hits,
                "source_assigned_pairs": source_assigned,
                "target_assigned_pairs": target_assigned,
                "ambiguous_signature_pairs": sum(
                    candidate.ambiguous_signature_pairs for candidate in group
                ),
                "low_signature_pairs": sum(candidate.low_signature_pairs for candidate in group),
                "source_signature_hits": sum(candidate.source_signature_hits for candidate in group),
                "target_signature_hits": sum(candidate.target_signature_hits for candidate in group),
                "source_to_target_assigned_ratio": format_float(
                    source_assigned / (target_assigned + RATIO_EPSILON)
                ),
                "target_assigned_fraction": format_float(target_assigned / max(1, signature_hits)),
                "source_assigned_fraction": format_float(source_assigned / max(1, signature_hits)),
            }
        )
    return rows


def write_summary_tsv(path: Path, rows: list[dict[str, str | int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "truth_status",
        "internal_gap_class",
        "candidates",
        "input_pairs_per_candidate",
        "signature_hit_pairs",
        "source_assigned_pairs",
        "target_assigned_pairs",
        "ambiguous_signature_pairs",
        "low_signature_pairs",
        "source_signature_hits",
        "target_signature_hits",
        "source_to_target_assigned_ratio",
        "target_assigned_fraction",
        "source_assigned_fraction",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
