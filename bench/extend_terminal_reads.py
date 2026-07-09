#!/usr/bin/env python3
"""Extend FASTA record termini with exact read-overlap evidence.

This is an experimental degraded-RNA rescue step. It only appends/prepends
read overhangs whose newly introduced k-mers have enough raw read support.
"""

from __future__ import annotations

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path
from typing import Sequence


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, help="input assembly FASTA")
    parser.add_argument("--left", required=True, help="left/single-end FASTA/FASTQ reads")
    parser.add_argument("--right", help="right paired-end FASTA/FASTQ reads")
    parser.add_argument("--out", required=True, help="extended output FASTA")
    parser.add_argument("--report", help="optional key/value TSV report")
    parser.add_argument("--record-report", help="optional per-record extension TSV report")
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--min-anchor", type=int, default=35)
    parser.add_argument("--max-overlap", type=int, default=140)
    parser.add_argument("--min-support", type=int, default=1)
    parser.add_argument(
        "--suffix-min-support",
        type=int,
        default=0,
        help="minimum support for suffix extensions; 0 reuses --min-support",
    )
    parser.add_argument("--min-raw-kmer-count", type=int, default=2)
    parser.add_argument(
        "--min-novel-kmer-fraction",
        type=float,
        default=0.0,
        help="minimum fraction of final unique k-mers newly introduced by the extension",
    )
    parser.add_argument("--max-iters", type=int, default=20)
    parser.add_argument("--max-add-per-side", type=int, default=1000)
    parser.add_argument(
        "--min-total-added-bases",
        type=int,
        default=0,
        help="reject a changed record unless the accepted prefix+suffix extension adds at least this many bases",
    )
    parser.add_argument(
        "--suffix-max-add-per-side",
        type=int,
        default=0,
        help="maximum suffix bases added per record; 0 reuses --max-add-per-side",
    )
    parser.add_argument(
        "--direction",
        choices=["prefix", "suffix", "both"],
        default="prefix",
        help="which assembly termini to extend",
    )
    args = parser.parse_args(argv)

    if args.k <= 0:
        parser.error("--k must be positive")
    if args.min_anchor < args.k:
        parser.error("--min-anchor must be at least --k")
    if args.max_overlap < args.min_anchor:
        parser.error("--max-overlap must be at least --min-anchor")
    if args.min_support <= 0:
        parser.error("--min-support must be positive")
    if args.suffix_min_support < 0:
        parser.error("--suffix-min-support must be non-negative")
    if args.min_raw_kmer_count <= 0:
        parser.error("--min-raw-kmer-count must be positive")
    if args.min_novel_kmer_fraction < 0 or args.min_novel_kmer_fraction > 1:
        parser.error("--min-novel-kmer-fraction must be in [0, 1]")
    if args.suffix_max_add_per_side < 0:
        parser.error("--suffix-max-add-per-side must be non-negative")
    if args.min_total_added_bases < 0:
        parser.error("--min-total-added-bases must be non-negative")

    reads = read_sequences(Path(args.left), revcomp=args.revcomp_left)
    if args.right:
        reads.extend(read_sequences(Path(args.right), revcomp=args.revcomp_right))
    reads = [seq for seq in reads if "N" not in seq]
    records = read_fasta(Path(args.assembly))
    raw_kmer_counts = count_raw_kmers(reads, args.k)
    prefix_index, suffix_index = build_terminal_indexes(
        reads,
        args.min_anchor,
        args.max_overlap,
        use_prefix=args.direction in {"suffix", "both"},
        use_suffix=args.direction in {"prefix", "both"},
    )
    record_rows: list[dict[str, str]] = []
    extended, stats = extend_records(
        records,
        prefix_index,
        suffix_index,
        raw_kmer_counts,
        ExtendConfig(
            k=args.k,
            min_anchor=args.min_anchor,
            max_overlap=args.max_overlap,
            min_support=args.min_support,
            suffix_min_support=args.suffix_min_support,
            min_raw_kmer_count=args.min_raw_kmer_count,
            min_novel_kmer_fraction=args.min_novel_kmer_fraction,
            max_iters=args.max_iters,
            max_add_per_side=args.max_add_per_side,
            min_total_added_bases=args.min_total_added_bases,
            suffix_max_add_per_side=args.suffix_max_add_per_side,
            direction=args.direction,
        ),
        record_rows=record_rows,
    )
    write_fasta(Path(args.out), extended)
    stats.update(
        {
            "read_terminal_extend_reads": str(len(reads)),
            "read_terminal_extend_records": str(len(records)),
            "read_terminal_extend_k": str(args.k),
            "read_terminal_extend_min_anchor": str(args.min_anchor),
            "read_terminal_extend_max_overlap": str(args.max_overlap),
            "read_terminal_extend_min_support": str(args.min_support),
            "read_terminal_extend_suffix_min_support": str(args.suffix_min_support),
            "read_terminal_extend_min_raw_kmer_count": str(args.min_raw_kmer_count),
            "read_terminal_extend_min_novel_kmer_fraction": str(
                args.min_novel_kmer_fraction
            ),
            "read_terminal_extend_max_iters": str(args.max_iters),
            "read_terminal_extend_max_add_per_side": str(args.max_add_per_side),
            "read_terminal_extend_min_total_added_bases": str(args.min_total_added_bases),
            "read_terminal_extend_suffix_max_add_per_side": str(
                args.suffix_max_add_per_side
            ),
            "read_terminal_extend_direction": args.direction,
        }
    )
    if args.report:
        write_report(Path(args.report), stats)
    if args.record_report:
        write_record_report(Path(args.record_report), record_rows)
    return 0


class ExtendConfig:
    def __init__(
        self,
        *,
        k: int,
        min_anchor: int,
        max_overlap: int,
        min_support: int,
        min_raw_kmer_count: int,
        max_iters: int,
        max_add_per_side: int,
        direction: str,
        suffix_min_support: int = 0,
        min_novel_kmer_fraction: float = 0.0,
        min_total_added_bases: int = 0,
        suffix_max_add_per_side: int = 0,
    ):
        self.k = k
        self.min_anchor = min_anchor
        self.max_overlap = max_overlap
        self.min_support = min_support
        self.suffix_min_support = suffix_min_support
        self.min_raw_kmer_count = min_raw_kmer_count
        self.min_novel_kmer_fraction = min_novel_kmer_fraction
        self.max_iters = max_iters
        self.max_add_per_side = max_add_per_side
        self.min_total_added_bases = min_total_added_bases
        self.suffix_max_add_per_side = suffix_max_add_per_side
        self.direction = direction

    @property
    def effective_suffix_min_support(self) -> int:
        return self.suffix_min_support or self.min_support

    @property
    def effective_suffix_max_add_per_side(self) -> int:
        return self.suffix_max_add_per_side or self.max_add_per_side


def read_sequences(path: Path, *, revcomp: bool = False) -> list[str]:
    records: list[str] = []
    with path.open() as handle:
        first = ""
        for raw in handle:
            first = raw.strip()
            if first:
                break
        if not first:
            return records
        handle.seek(0)
        if first.startswith(">"):
            seq_parts: list[str] = []
            for raw in handle:
                line = raw.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if seq_parts:
                        records.append(normalize_sequence("".join(seq_parts), revcomp))
                        seq_parts.clear()
                    continue
                seq_parts.append(line)
            if seq_parts:
                records.append(normalize_sequence("".join(seq_parts), revcomp))
        elif first.startswith("@"):
            while True:
                header = handle.readline()
                if not header:
                    break
                seq = handle.readline().strip()
                plus = handle.readline()
                qual = handle.readline()
                if not seq or not plus or not qual:
                    raise ValueError(f"truncated FASTQ record in {path}")
                records.append(normalize_sequence(seq, revcomp))
        else:
            raise ValueError(f"expected FASTA/FASTQ header in {path}, got {first!r}")
    return records


def normalize_sequence(seq: str, revcomp: bool) -> str:
    seq = seq.upper()
    return reverse_complement(seq) if revcomp else seq


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name: str | None = None
    seq_parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(seq_parts).upper()))
                name = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
    if name is not None:
        records.append((name, "".join(seq_parts).upper()))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


def write_report(path: Path, stats: dict[str, str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key in sorted(stats):
            writer.writerow([key, stats[key]])


def write_record_report(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = [
        "record",
        "original_header",
        "final_header",
        "original_bases",
        "final_bases",
        "prefix_added_bases",
        "suffix_added_bases",
        "total_added_bases",
        "prefix_steps",
        "suffix_steps",
        "changed",
        "accepted",
        "rejected_reason",
        "attempted_prefix_added_bases",
        "attempted_suffix_added_bases",
        "attempted_total_added_bases",
        "attempted_prefix_steps",
        "attempted_suffix_steps",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1].upper()


def canonical_kmer(kmer: str) -> str:
    rc = reverse_complement(kmer)
    return kmer if kmer <= rc else rc


def count_raw_kmers(reads: list[str], k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for read in reads:
        if len(read) < k:
            continue
        for offset in range(0, len(read) - k + 1):
            counts[canonical_kmer(read[offset : offset + k])] += 1
    return counts


def build_terminal_indexes(
    reads: list[str],
    min_anchor: int,
    max_overlap: int,
    *,
    use_prefix: bool,
    use_suffix: bool,
) -> tuple[dict[str, list[str]], dict[str, list[str]]]:
    prefix_index: dict[str, list[str]] = defaultdict(list)
    suffix_index: dict[str, list[str]] = defaultdict(list)
    for read in reads:
        if len(read) <= min_anchor:
            continue
        if use_prefix:
            prefix_index[read[:min_anchor]].append(read)
        if use_suffix:
            suffix_index[read[-min_anchor:]].append(read)
    return dict(prefix_index), dict(suffix_index)


def extend_records(
    records: list[tuple[str, str]],
    prefix_index: dict[str, list[str]],
    suffix_index: dict[str, list[str]],
    raw_kmer_counts: Counter[str],
    config: ExtendConfig,
    *,
    record_rows: list[dict[str, str]] | None = None,
) -> tuple[list[tuple[str, str]], dict[str, str]]:
    extended_records: list[tuple[str, str]] = []
    changed_records = 0
    prefix_extended_records = 0
    suffix_extended_records = 0
    prefix_added_bases = 0
    suffix_added_bases = 0
    prefix_steps = 0
    suffix_steps = 0
    min_total_added_rejected_records = 0
    min_total_added_rejected_bases = 0

    for name, original_seq in records:
        original_name = name
        seq = original_seq
        added_prefix = 0
        added_suffix = 0
        record_prefix_steps = 0
        record_suffix_steps = 0
        for _ in range(config.max_iters):
            changed = False
            if config.direction in {"prefix", "both"}:
                extension = choose_prefix_extension(seq, suffix_index, raw_kmer_counts, config)
                if extension and added_prefix + len(extension) <= config.max_add_per_side:
                    seq = extension + seq
                    added_prefix += len(extension)
                    record_prefix_steps += 1
                    changed = True
            if config.direction in {"suffix", "both"}:
                extension = choose_suffix_extension(seq, prefix_index, raw_kmer_counts, config)
                if (
                    extension
                    and added_suffix + len(extension)
                    <= config.effective_suffix_max_add_per_side
                ):
                    seq = seq + extension
                    added_suffix += len(extension)
                    record_suffix_steps += 1
                    changed = True
            if not changed:
                break
        attempted_prefix = added_prefix
        attempted_suffix = added_suffix
        attempted_prefix_steps = record_prefix_steps
        attempted_suffix_steps = record_suffix_steps
        rejected_reason = ""
        if (
            added_prefix or added_suffix
        ) and added_prefix + added_suffix < config.min_total_added_bases:
            min_total_added_rejected_records += 1
            min_total_added_rejected_bases += added_prefix + added_suffix
            rejected_reason = "min_total_added_bases"
            seq = original_seq
            added_prefix = 0
            added_suffix = 0
            record_prefix_steps = 0
            record_suffix_steps = 0
        if added_prefix or added_suffix:
            changed_records += 1
            name = f"{name} readext_prefix={added_prefix} readext_suffix={added_suffix}"
        if added_prefix:
            prefix_extended_records += 1
            prefix_added_bases += added_prefix
            prefix_steps += record_prefix_steps
        if added_suffix:
            suffix_extended_records += 1
            suffix_added_bases += added_suffix
            suffix_steps += record_suffix_steps
        extended_records.append((name, seq))
        if record_rows is not None:
            record_rows.append(
                {
                    "record": original_name.split()[0],
                    "original_header": original_name,
                    "final_header": name,
                    "original_bases": str(len(original_seq)),
                    "final_bases": str(len(seq)),
                    "prefix_added_bases": str(added_prefix),
                    "suffix_added_bases": str(added_suffix),
                    "total_added_bases": str(added_prefix + added_suffix),
                    "prefix_steps": str(record_prefix_steps),
                    "suffix_steps": str(record_suffix_steps),
                    "changed": "1" if added_prefix or added_suffix else "0",
                    "accepted": "1" if added_prefix or added_suffix else "0",
                    "rejected_reason": rejected_reason,
                    "attempted_prefix_added_bases": str(attempted_prefix),
                    "attempted_suffix_added_bases": str(attempted_suffix),
                    "attempted_total_added_bases": str(attempted_prefix + attempted_suffix),
                    "attempted_prefix_steps": str(attempted_prefix_steps),
                    "attempted_suffix_steps": str(attempted_suffix_steps),
                }
            )

    stats = {
        "read_terminal_extend_changed_records": str(changed_records),
        "read_terminal_extend_prefix_extended_records": str(prefix_extended_records),
        "read_terminal_extend_suffix_extended_records": str(suffix_extended_records),
        "read_terminal_extend_prefix_added_bases": str(prefix_added_bases),
        "read_terminal_extend_suffix_added_bases": str(suffix_added_bases),
        "read_terminal_extend_prefix_steps": str(prefix_steps),
        "read_terminal_extend_suffix_steps": str(suffix_steps),
        "read_terminal_extend_min_total_added_rejected_records": str(
            min_total_added_rejected_records
        ),
        "read_terminal_extend_min_total_added_rejected_bases": str(
            min_total_added_rejected_bases
        ),
        "read_terminal_extend_output_bases": str(sum(len(seq) for _, seq in extended_records)),
    }
    return extended_records, stats


def choose_prefix_extension(
    seq: str,
    suffix_index: dict[str, list[str]],
    raw_kmer_counts: Counter[str],
    config: ExtendConfig,
) -> str:
    candidates = terminal_candidates(seq, suffix_index, config, prefix=True)
    extension = choose_compatible_extension(candidates, prefix=True, min_support=config.min_support)
    if extension and config.min_raw_kmer_count > 1:
        extension = trim_prefix_extension(extension, seq, raw_kmer_counts, config)
    if extension and not terminal_extension_passes_novel_kmer_fraction(
        seq,
        extension,
        config,
        prefix=True,
    ):
        return ""
    return extension


def choose_suffix_extension(
    seq: str,
    prefix_index: dict[str, list[str]],
    raw_kmer_counts: Counter[str],
    config: ExtendConfig,
) -> str:
    candidates = terminal_candidates(seq, prefix_index, config, prefix=False)
    extension = choose_compatible_extension(
        candidates,
        prefix=False,
        min_support=config.effective_suffix_min_support,
    )
    if extension and config.min_raw_kmer_count > 1:
        extension = trim_suffix_extension(seq, extension, raw_kmer_counts, config)
    if extension and not terminal_extension_passes_novel_kmer_fraction(
        seq,
        extension,
        config,
        prefix=False,
    ):
        return ""
    return extension


def terminal_candidates(
    seq: str,
    index: dict[str, list[str]],
    config: ExtendConfig,
    *,
    prefix: bool,
) -> list[str]:
    max_overlap = min(config.max_overlap, len(seq))
    for overlap in range(max_overlap, config.min_anchor - 1, -1):
        if prefix:
            anchor = seq[overlap - config.min_anchor : overlap]
            candidates = [
                read[:-overlap]
                for read in index.get(anchor, [])
                if len(read) > overlap and read[-overlap:] == seq[:overlap]
            ]
        else:
            anchor_start = len(seq) - overlap
            anchor = seq[anchor_start : anchor_start + config.min_anchor]
            candidates = [
                read[overlap:]
                for read in index.get(anchor, [])
                if len(read) > overlap and read[:overlap] == seq[-overlap:]
            ]
        if candidates:
            return candidates
    return []


def choose_compatible_extension(candidates: list[str], *, prefix: bool, min_support: int) -> str:
    if not candidates:
        return ""
    unique = sorted(set(candidates), key=lambda item: (-len(item), item))[:64]
    best: tuple[int, int, int, str] | None = None
    for candidate in unique:
        support = sum(compatible_extension(candidate, other, prefix=prefix) for other in candidates)
        conflicts = sum(
            not compatible_extension(candidate, other, prefix=prefix) for other in candidates
        )
        score = (support, len(candidate), -conflicts, candidate)
        if best is None or score > best:
            best = score
    assert best is not None
    support, _, negative_conflicts, candidate = best
    conflicts = -negative_conflicts
    if support < min_support:
        return ""
    if conflicts and support < 2 * conflicts:
        return ""
    return candidate


def compatible_extension(left: str, right: str, *, prefix: bool) -> bool:
    if prefix:
        return left.endswith(right) or right.endswith(left)
    return left.startswith(right) or right.startswith(left)


def trim_prefix_extension(
    extension: str,
    seq: str,
    raw_kmer_counts: Counter[str],
    config: ExtendConfig,
) -> str:
    while extension:
        combined = extension + seq[: config.k - 1]
        if introduced_kmers_supported(
            combined,
            introduced_start=0,
            introduced_end=len(extension),
            raw_kmer_counts=raw_kmer_counts,
            config=config,
        ):
            return extension
        extension = extension[1:]
    return ""


def trim_suffix_extension(
    seq: str,
    extension: str,
    raw_kmer_counts: Counter[str],
    config: ExtendConfig,
) -> str:
    while extension:
        left_context = seq[-(config.k - 1) :] if config.k > 1 else ""
        combined = left_context + extension
        if introduced_kmers_supported(
            combined,
            introduced_start=len(left_context),
            introduced_end=len(combined),
            raw_kmer_counts=raw_kmer_counts,
            config=config,
        ):
            return extension
        extension = extension[:-1]
    return ""


def introduced_kmers_supported(
    seq: str,
    *,
    introduced_start: int,
    introduced_end: int,
    raw_kmer_counts: Counter[str],
    config: ExtendConfig,
) -> bool:
    if len(seq) < config.k:
        return False
    for offset in range(0, len(seq) - config.k + 1):
        if offset + config.k <= introduced_start or offset >= introduced_end:
            continue
        kmer = seq[offset : offset + config.k]
        if raw_kmer_counts[canonical_kmer(kmer)] < config.min_raw_kmer_count:
            return False
    return True


def terminal_extension_passes_novel_kmer_fraction(
    seq: str,
    extension: str,
    config: ExtendConfig,
    *,
    prefix: bool,
) -> bool:
    threshold = config.min_novel_kmer_fraction
    if threshold <= 0:
        return True
    original = canonical_kmer_set(seq, config.k)
    combined = f"{extension}{seq}" if prefix else f"{seq}{extension}"
    extended = canonical_kmer_set(combined, config.k)
    if not extended:
        return False
    novel = sum(1 for kmer in extended if kmer not in original)
    return novel / len(extended) >= threshold


def canonical_kmer_set(seq: str, k: int) -> set[str]:
    if k <= 0 or len(seq) < k:
        return set()
    return {canonical_kmer(seq[offset : offset + k]) for offset in range(0, len(seq) - k + 1)}


if __name__ == "__main__":
    raise SystemExit(main())
