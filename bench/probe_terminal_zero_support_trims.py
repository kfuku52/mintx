#!/usr/bin/env python3
"""Probe assembly+reads-only terminal zero-support trim candidates."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


CANDIDATE_FIELDS = [
    "record",
    "side",
    "trim_bases",
    "zero_kmer_run",
    "record_length",
    "body_read_kmer_mean",
    "adjacent_read_kmer_mean",
    "terminal_overhang_read_kmer_mean",
    "best_other_record",
    "best_other_kmer_jaccard",
    "selected",
    "reason",
    "record_token_required",
    "allowed_side",
    "source_sink_side_bases_offset",
    "effective_trim_bases",
    "effective_trim_length",
    "effective_trim_best_other_kmer_fraction",
    "effective_trim_contained_in_other_record",
]

SUMMARY_FIELDS = [
    "input_records",
    "input_bases",
    "candidate_rows",
    "selected_rows",
    "appended_records",
    "appended_bases",
    "duplicate_records",
    "skipped_other_contained_records",
    "k",
    "max_terminal_count",
    "min_trim_bases",
    "max_trim_bases",
    "min_effective_trim_length",
    "min_adjacent_read_kmer_mean",
    "min_body_read_kmer_mean",
    "min_best_other_jaccard",
    "emit_trim_window_before",
    "emit_trim_window_after",
    "emit_trim_offsets",
    "emit_source_sink_bases_offset",
    "emit_source_sink_side_bases_offset",
    "require_source_sink_side_marker",
    "allow_source_sink_offset_short_trim",
    "skip_other_contained_trims",
    "reject_other_contained_effective_trim",
    "selection_preset",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--left", action="append", default=[])
    parser.add_argument("--right", action="append", default=[])
    parser.add_argument("--out", required=True)
    parser.add_argument("--candidates-out", required=True)
    parser.add_argument("--summary-out", required=True)
    parser.add_argument(
        "--selection-preset",
        choices=[
            "manual",
            "source-sink-contained-skip",
            "source-sink-contained-skip-jaccard90",
            "source-sink-contained-skip-jaccard90-long1800",
            "source-sink-contained-skip-jaccard80-long1200",
            "source-sink-contained-reject",
        ],
        default="manual",
        help="named selection/emission preset for reproducible terminal trim probes",
    )
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--max-terminal-count", type=int, default=0)
    parser.add_argument("--min-trim-bases", type=int, default=5)
    parser.add_argument("--max-trim-bases", type=int, default=200)
    parser.add_argument("--min-effective-trim-length", type=int, default=0)
    parser.add_argument("--window-bases", type=int, default=100)
    parser.add_argument("--min-adjacent-read-kmer-mean", type=float, default=0.25)
    parser.add_argument("--min-body-read-kmer-mean", type=float, default=0.5)
    parser.add_argument("--min-best-other-jaccard", type=float, default=0.95)
    parser.add_argument("--emit-trim-window-before", type=int, default=0)
    parser.add_argument("--emit-trim-window-after", type=int, default=0)
    parser.add_argument(
        "--emit-trim-offset",
        action="append",
        default=[],
        help="emit center+OFFSET instead of the full window; repeatable",
    )
    parser.add_argument(
        "--emit-source-sink-bases-offset",
        action="store_true",
        help="emit center plus the source_sink_selected_tail_prefix bases=N header value",
    )
    parser.add_argument(
        "--emit-source-sink-side-bases-offset",
        action="store_true",
        help="emit center plus prefix bases=N for left trims or suffix bases=N for right trims",
    )
    parser.add_argument(
        "--require-source-sink-side-marker",
        action="store_true",
        help="only select candidates with a source-sink prefix/suffix marker matching the trim side",
    )
    parser.add_argument(
        "--allow-source-sink-offset-short-trim",
        action="store_true",
        help="allow short zero-run trims when side-marker center+bases reaches --min-trim-bases",
    )
    parser.add_argument(
        "--skip-other-contained-trims",
        action="store_true",
        help="do not append a trimmed sequence already exact-contained in another input record",
    )
    parser.add_argument(
        "--reject-other-contained-effective-trim",
        action="store_true",
        help="reject candidates whose emitted effective trim is exact-contained in another input record",
    )
    parser.add_argument(
        "--require-record-token",
        default="",
        help="only select records whose FASTA header contains this token",
    )
    parser.add_argument(
        "--allowed-side",
        choices=["both", "left", "right"],
        default="both",
        help="terminal side eligible for selected trims",
    )
    parser.add_argument("--record-prefix", default="terminal_zero_support_trim")
    args = parser.parse_args()
    apply_selection_preset(args)

    if args.k <= 0:
        raise SystemExit("--k must be positive")
    if args.emit_trim_window_before < 0 or args.emit_trim_window_after < 0:
        raise SystemExit("--emit-trim-window-before/after must be non-negative")
    trim_offsets = [parse_int(raw) for raw in args.emit_trim_offset]
    records = read_fasta(Path(args.assembly))
    read_counts = read_kmer_counts([Path(path) for path in args.left + args.right], args.k)
    record_kmers = {
        name.split()[0]: set(canonical_kmers(sequence, args.k)) for name, sequence in records
    }

    candidates = []
    output_records = list(records)
    seen_sequences = {sequence for _, sequence in records}
    appended: list[tuple[str, str]] = []
    duplicate_records = 0
    skipped_other_contained_records = 0
    for name, sequence in records:
        best_other, best_jaccard = best_other_kmer_overlap(name.split()[0], record_kmers)
        for candidate in terminal_candidates(
            name,
            sequence,
            read_counts,
            best_other,
            best_jaccard,
            records,
            record_kmers,
            args,
        ):
            candidates.append(candidate)
            if candidate["selected"] != "1":
                continue
            for trim_bases in emitted_trim_bases(candidate, args, trim_offsets):
                trimmed = trim_sequence(sequence, candidate["side"], trim_bases)
                if not trimmed or trimmed in seen_sequences:
                    duplicate_records += 1
                    continue
                if args.skip_other_contained_trims and contained_in_other_record(
                    trimmed,
                    name.split()[0],
                    records,
                ):
                    skipped_other_contained_records += 1
                    continue
                seen_sequences.add(trimmed)
                out_name = (
                    f"{args.record_prefix}|source={name.split()[0]}|"
                    f"side={candidate['side']}|trim={trim_bases}"
                )
                output_records.append((out_name, trimmed))
                appended.append((out_name, trimmed))

    write_fasta(Path(args.out), output_records)
    write_tsv(Path(args.candidates_out), candidates, CANDIDATE_FIELDS)
    write_summary(
        Path(args.summary_out),
        {
            "input_records": str(len(records)),
            "input_bases": str(sum(len(sequence) for _, sequence in records)),
            "candidate_rows": str(len(candidates)),
            "selected_rows": str(sum(row["selected"] == "1" for row in candidates)),
            "appended_records": str(len(appended)),
            "appended_bases": str(sum(len(sequence) for _, sequence in appended)),
            "duplicate_records": str(duplicate_records),
            "skipped_other_contained_records": str(skipped_other_contained_records),
            "k": str(args.k),
            "max_terminal_count": str(args.max_terminal_count),
            "min_trim_bases": str(args.min_trim_bases),
            "max_trim_bases": str(args.max_trim_bases),
            "min_effective_trim_length": str(args.min_effective_trim_length),
            "min_adjacent_read_kmer_mean": str(args.min_adjacent_read_kmer_mean),
            "min_body_read_kmer_mean": str(args.min_body_read_kmer_mean),
            "min_best_other_jaccard": str(args.min_best_other_jaccard),
            "emit_trim_window_before": str(args.emit_trim_window_before),
            "emit_trim_window_after": str(args.emit_trim_window_after),
            "emit_trim_offsets": ",".join(str(offset) for offset in trim_offsets),
            "emit_source_sink_bases_offset": str(int(args.emit_source_sink_bases_offset)),
            "emit_source_sink_side_bases_offset": str(int(args.emit_source_sink_side_bases_offset)),
            "require_source_sink_side_marker": str(int(args.require_source_sink_side_marker)),
            "allow_source_sink_offset_short_trim": str(int(args.allow_source_sink_offset_short_trim)),
            "skip_other_contained_trims": str(int(args.skip_other_contained_trims)),
            "reject_other_contained_effective_trim": str(
                int(args.reject_other_contained_effective_trim)
            ),
            "selection_preset": args.selection_preset,
        },
    )
    return 0


def apply_selection_preset(args: argparse.Namespace) -> None:
    if args.selection_preset == "manual":
        return
    if args.selection_preset in {
        "source-sink-contained-skip",
        "source-sink-contained-skip-jaccard90",
        "source-sink-contained-skip-jaccard90-long1800",
        "source-sink-contained-skip-jaccard80-long1200",
        "source-sink-contained-reject",
    }:
        args.emit_source_sink_side_bases_offset = True
        args.require_source_sink_side_marker = True
        args.allow_source_sink_offset_short_trim = True
    if args.selection_preset in {
        "source-sink-contained-skip",
        "source-sink-contained-skip-jaccard90",
        "source-sink-contained-skip-jaccard90-long1800",
        "source-sink-contained-skip-jaccard80-long1200",
    }:
        args.skip_other_contained_trims = True
    if args.selection_preset == "source-sink-contained-reject":
        args.reject_other_contained_effective_trim = True
    if args.selection_preset in {
        "source-sink-contained-skip-jaccard90",
        "source-sink-contained-skip-jaccard90-long1800",
    }:
        args.min_best_other_jaccard = 0.90
    if args.selection_preset == "source-sink-contained-skip-jaccard80-long1200":
        args.min_best_other_jaccard = 0.80
        args.min_effective_trim_length = 1200
    if args.selection_preset == "source-sink-contained-skip-jaccard90-long1800":
        args.min_effective_trim_length = 1800


def emitted_trim_bases(
    candidate: dict[str, str],
    args: argparse.Namespace,
    trim_offsets: list[int],
) -> list[int]:
    center = parse_int(candidate["trim_bases"])
    if args.emit_source_sink_side_bases_offset:
        offset = parse_optional_int(candidate["source_sink_side_bases_offset"])
        if offset is None:
            return []
        trim_bases = center + offset
        if args.min_trim_bases <= trim_bases <= args.max_trim_bases:
            return [trim_bases]
        return []
    if args.emit_source_sink_bases_offset:
        offset = source_sink_bases_offset(candidate["record"])
        if offset is None:
            return []
        trim_bases = center + offset
        if args.min_trim_bases <= trim_bases <= args.max_trim_bases:
            return [trim_bases]
        return []
    if trim_offsets:
        values = []
        seen = set()
        for offset in trim_offsets:
            trim_bases = center + offset
            if args.min_trim_bases <= trim_bases <= args.max_trim_bases and trim_bases not in seen:
                values.append(trim_bases)
                seen.add(trim_bases)
        return values
    start = max(args.min_trim_bases, center - args.emit_trim_window_before)
    end = min(args.max_trim_bases, center + args.emit_trim_window_after)
    return list(range(start, end + 1))


def source_sink_bases_offset(record_name: str) -> int | None:
    return source_sink_marker_bases_offset(record_name, "source_sink_selected_tail_prefix:")


def source_sink_side_bases_offset(record_name: str, side: str) -> int | None:
    marker = (
        "source_sink_selected_tail_prefix:"
        if side == "left"
        else "source_sink_selected_tail_suffix:"
    )
    return source_sink_marker_bases_offset(record_name, marker)


def source_sink_marker_bases_offset(record_name: str, marker: str) -> int | None:
    marker_pos = record_name.find(marker)
    if marker_pos < 0:
        return None
    fields = record_name[marker_pos + len(marker) :].split("|", 1)[0].split(",")
    for field in fields:
        key, sep, value = field.partition("=")
        if sep and key == "bases":
            return parse_int(value)
    return None


def terminal_candidates(
    name: str,
    sequence: str,
    read_counts: Counter[str],
    best_other: str,
    best_jaccard: float,
    records: list[tuple[str, str]],
    record_kmers: dict[str, set[str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows = []
    for side in ["left", "right"]:
        oriented = sequence if side == "left" else reverse_complement(sequence)
        kmer_counts = kmer_count_vector(oriented, args.k, read_counts)
        zero_run = terminal_low_run(kmer_counts, args.max_terminal_count)
        trim_bases = max(0, zero_run - args.k + 1)
        body_start = trim_bases if side == "left" else 0
        body_end = len(sequence) if side == "left" else len(sequence) - trim_bases
        adjacent_counts = segment_counts(
            sequence,
            body_start if side == "left" else max(0, body_end - args.window_bases),
            min(len(sequence), body_start + args.window_bases) if side == "left" else body_end,
            args.k,
            read_counts,
        )
        body_counts = segment_counts(sequence, body_start, body_end, args.k, read_counts)
        overhang_counts = (
            segment_counts(sequence, 0, trim_bases, args.k, read_counts)
            if side == "left"
            else segment_counts(sequence, len(sequence) - trim_bases, len(sequence), args.k, read_counts)
        )
        side_offset = source_sink_side_bases_offset(name, side)
        effective_trim_bases = effective_candidate_trim_bases(trim_bases, side_offset, args)
        effective_trimmed = trim_sequence(sequence, side, effective_trim_bases)
        effective_trim_length = len(effective_trimmed)
        effective_trim_best_other_fraction = best_other_trim_kmer_fraction(
            effective_trimmed,
            name.split()[0],
            record_kmers,
            args.k,
        )
        effective_trim_contained = contained_in_other_record(
            effective_trimmed,
            name.split()[0],
            records,
        )
        selected, reason = select_candidate(
            name,
            side,
            trim_bases,
            effective_trim_bases,
            effective_trim_length,
            effective_trim_contained,
            mean(adjacent_counts),
            mean(body_counts),
            best_jaccard,
            args,
        )
        if trim_bases > 0 or zero_run > 0:
            rows.append(
                {
                    "record": name,
                    "side": side,
                    "trim_bases": str(trim_bases),
                    "zero_kmer_run": str(zero_run),
                    "record_length": str(len(sequence)),
                    "body_read_kmer_mean": format_float(mean(body_counts)),
                    "adjacent_read_kmer_mean": format_float(mean(adjacent_counts)),
                    "terminal_overhang_read_kmer_mean": format_float(mean(overhang_counts)),
                    "best_other_record": best_other,
                    "best_other_kmer_jaccard": format_float(best_jaccard),
                    "selected": str(int(selected)),
                    "reason": reason,
                    "record_token_required": args.require_record_token,
                    "allowed_side": args.allowed_side,
                    "source_sink_side_bases_offset": format_optional_int(side_offset),
                    "effective_trim_bases": str(effective_trim_bases),
                    "effective_trim_length": str(effective_trim_length),
                    "effective_trim_best_other_kmer_fraction": format_float(
                        effective_trim_best_other_fraction
                    ),
                    "effective_trim_contained_in_other_record": str(int(effective_trim_contained)),
                }
            )
    return rows


def effective_candidate_trim_bases(
    trim_bases: int,
    side_offset: int | None,
    args: argparse.Namespace,
) -> int:
    if args.allow_source_sink_offset_short_trim and side_offset is not None:
        return trim_bases + side_offset
    return trim_bases


def select_candidate(
    record_name: str,
    side: str,
    trim_bases: int,
    effective_trim_bases: int,
    effective_trim_length: int,
    effective_trim_contained: bool,
    adjacent_mean: float,
    body_mean: float,
    best_jaccard: float,
    args: argparse.Namespace,
) -> tuple[bool, str]:
    if args.allowed_side != "both" and args.allowed_side != side:
        return False, "side_filtered"
    if args.require_record_token and args.require_record_token not in record_name:
        return False, "missing_record_token"
    if args.require_source_sink_side_marker and source_sink_side_bases_offset(record_name, side) is None:
        return False, "missing_source_sink_side_marker"
    if effective_trim_bases < args.min_trim_bases:
        return False, "short_trim"
    if effective_trim_bases > args.max_trim_bases:
        return False, "long_trim"
    if args.min_effective_trim_length > 0 and effective_trim_length < args.min_effective_trim_length:
        return False, "short_effective_trim"
    if args.reject_other_contained_effective_trim and effective_trim_contained:
        return False, "other_contained_effective_trim"
    if adjacent_mean < args.min_adjacent_read_kmer_mean:
        return False, "weak_adjacent_read_support"
    if body_mean < args.min_body_read_kmer_mean:
        return False, "weak_body_read_support"
    if best_jaccard < args.min_best_other_jaccard:
        return False, "weak_other_record_similarity"
    return True, "pass"


def trim_sequence(sequence: str, side: str, trim_bases: int) -> str:
    if trim_bases <= 0 or trim_bases >= len(sequence):
        return ""
    if side == "left":
        return sequence[trim_bases:]
    return sequence[: len(sequence) - trim_bases]


def contained_in_other_record(
    sequence: str,
    source_id: str,
    records: list[tuple[str, str]],
) -> bool:
    rc = reverse_complement(sequence)
    for name, other in records:
        if name.split()[0] == source_id:
            continue
        if sequence in other or rc in other:
            return True
    return False


def best_other_trim_kmer_fraction(
    sequence: str,
    source_id: str,
    record_kmers: dict[str, set[str]],
    k: int,
) -> float:
    trim_kmers = set(canonical_kmers(sequence, k))
    if not trim_kmers:
        return 0.0
    best_fraction = 0.0
    for name, kmers in record_kmers.items():
        if name == source_id:
            continue
        fraction = len(trim_kmers & kmers) / len(trim_kmers)
        if fraction > best_fraction:
            best_fraction = fraction
    return best_fraction


def terminal_low_run(counts: list[int], max_count: int) -> int:
    run = 0
    for count in counts:
        if count <= max_count:
            run += 1
        else:
            break
    return run


def kmer_count_vector(sequence: str, k: int, read_counts: Counter[str]) -> list[int]:
    return [read_counts[canonical(sequence[idx : idx + k])] for idx in range(0, len(sequence) - k + 1)]


def segment_counts(
    sequence: str,
    start: int,
    end: int,
    k: int,
    read_counts: Counter[str],
) -> list[int]:
    start = max(0, min(start, len(sequence)))
    end = max(start, min(end, len(sequence)))
    if end - start < k:
        return []
    return [read_counts[canonical(sequence[idx : idx + k])] for idx in range(start, end - k + 1)]


def best_other_kmer_overlap(source: str, record_kmers: dict[str, set[str]]) -> tuple[str, float]:
    source_kmers = record_kmers.get(source, set())
    best_name = ""
    best_jaccard = 0.0
    best_shared = 0
    for name, kmers in record_kmers.items():
        if name == source:
            continue
        shared = len(source_kmers & kmers)
        union = len(source_kmers | kmers)
        jaccard = shared / union if union else 0.0
        if (jaccard, shared) > (best_jaccard, best_shared):
            best_name = name
            best_jaccard = jaccard
            best_shared = shared
    return best_name, best_jaccard


def read_kmer_counts(paths: list[Path], k: int) -> Counter[str]:
    counts: Counter[str] = Counter()
    for path in paths:
        if not path.exists():
            raise SystemExit(f"FASTQ not found: {path}")
        for sequence in read_fastq_sequences(path):
            counts.update(canonical_kmers(sequence.upper(), k))
    return counts


def read_fastq_sequences(path: Path):
    with path.open() as handle:
        while True:
            name = handle.readline()
            if not name:
                return
            sequence = handle.readline().strip()
            handle.readline()
            handle.readline()
            if sequence:
                yield sequence


def canonical_kmers(sequence: str, k: int):
    for idx in range(0, len(sequence) - k + 1):
        kmer = sequence[idx : idx + k]
        if "N" in kmer:
            continue
        yield canonical(kmer)


def canonical(kmer: str) -> str:
    rc = reverse_complement(kmer)
    kmer = kmer.upper()
    return kmer if kmer <= rc else rc


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1].upper()


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append((name, "".join(chunks).upper()))
                name = line[1:]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records.append((name, "".join(chunks).upper()))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for idx in range(0, len(sequence), 80):
                handle.write(sequence[idx : idx + 80] + "\n")


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def write_summary(path: Path, row: dict[str, str]) -> None:
    write_tsv(path, [row], SUMMARY_FIELDS)


def mean(values: list[int]) -> float:
    return sum(values) / len(values) if values else 0.0


def format_float(value: float) -> str:
    return f"{value:.6g}"


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return 0


def parse_optional_int(raw: str) -> int | None:
    if raw == "":
        return None
    try:
        return int(float(raw))
    except (TypeError, ValueError):
        return None


def format_optional_int(value: int | None) -> str:
    return "" if value is None else str(value)


if __name__ == "__main__":
    raise SystemExit(main())
