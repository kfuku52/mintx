#!/usr/bin/env python3
"""Diagnose raw-read terminal support for unmatched boundary containers."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


SUMMARY_FIELDS = [
    "label",
    "source",
    "record",
    "container_idx",
    "container_record_name",
    "container_sequence_bases",
    "configured_min_anchor",
    "configured_max_overlap",
    "configured_min_support",
    "prefix_target_overlaps",
    "prefix_read_matches",
    "prefix_supported_overlaps",
    "prefix_max_support",
    "prefix_max_conflicts",
    "prefix_max_extension_bases",
    "prefix_max_overlap",
    "suffix_target_overlaps",
    "suffix_read_matches",
    "suffix_supported_overlaps",
    "suffix_max_support",
    "suffix_max_conflicts",
    "suffix_max_extension_bases",
    "suffix_max_overlap",
    "terminal_candidate_generation_hint",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Scan oriented reads for terminal-overlap evidence on boundary "
            "container records that did not appear in read-terminal candidates."
        )
    )
    parser.add_argument(
        "unmatched_tsvs",
        nargs="+",
        help="unmatched boundary-container TSV, or LABEL=PATH",
    )
    parser.add_argument(
        "--component-fasta",
        action="append",
        default=[],
        required=True,
        help="component FASTA containing container_idx records; may use LABEL=PATH",
    )
    parser.add_argument("--left", required=True, help="left FASTQ/FASTA reads")
    parser.add_argument("--right", help="optional right FASTQ/FASTA reads")
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("--min-anchor", type=int, default=35)
    parser.add_argument("--max-overlap", type=int, default=140)
    parser.add_argument("--min-support", type=int, default=2)
    parser.add_argument("--out", required=True, help="diagnostic TSV output")
    args = parser.parse_args()

    component_fastas = read_component_fasta_specs(args.component_fasta)
    reads = read_oriented_reads(
        Path(args.left),
        args.revcomp_left,
        Path(args.right) if args.right else None,
        args.revcomp_right,
    )
    rows: list[dict[str, str]] = []
    for spec in args.unmatched_tsvs:
        label, path = parse_input_spec(spec)
        component_records = component_records_for_label(component_fastas, label)
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                rows.append(
                    diagnose_unmatched_row(
                        label,
                        path,
                        row,
                        component_records,
                        reads,
                        args.min_anchor,
                        args.max_overlap,
                        args.min_support,
                    )
                )
    write_tsv(Path(args.out), rows, SUMMARY_FIELDS)
    return 0


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_component_fasta_specs(
    specs: list[str],
) -> dict[str, list[tuple[str, str]]]:
    out: dict[str, list[tuple[str, str]]] = {}
    for spec in specs:
        label, path = parse_input_spec(spec)
        out[label] = read_fasta(path)
    return out


def component_records_for_label(
    component_fastas: dict[str, list[tuple[str, str]]],
    label: str,
) -> list[tuple[str, str]]:
    if label in component_fastas:
        return component_fastas[label]
    if len(component_fastas) == 1:
        return next(iter(component_fastas.values()))
    return []


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = ""
    parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append((name, "".join(parts).upper()))
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name:
        records.append((name, "".join(parts).upper()))
    return records


def read_oriented_reads(
    left: Path,
    revcomp_left: bool,
    right: Path | None,
    revcomp_right: bool,
) -> list[str]:
    reads = [
        orient_read(seq, revcomp_left)
        for seq in read_fastx(left)
        if is_acgt(seq)
    ]
    if right is not None:
        reads.extend(
            orient_read(seq, revcomp_right)
            for seq in read_fastx(right)
            if is_acgt(seq)
        )
    return reads


def read_fastx(path: Path) -> list[str]:
    with path.open() as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq(handle)
        return [seq for _name, seq in read_fasta(path)]


def read_fastq(handle) -> list[str]:
    reads = []
    while True:
        name = handle.readline()
        if not name:
            break
        seq = handle.readline()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            break
        reads.append(seq.strip().upper())
    return reads


def orient_read(seq: str, revcomp: bool) -> str:
    seq = seq.upper()
    return reverse_complement(seq) if revcomp else seq


def reverse_complement(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1].upper()


def is_acgt(seq: str) -> bool:
    return bool(seq) and all(base in "ACGT" for base in seq.upper())


def diagnose_unmatched_row(
    label: str,
    source: Path,
    row: dict[str, str],
    component_records: list[tuple[str, str]],
    reads: list[str],
    min_anchor: int,
    max_overlap: int,
    min_support: int,
) -> dict[str, str]:
    container_idx = parse_int(row.get("container_idx", ""))
    if container_idx is None or container_idx >= len(component_records):
        return diagnostic_row(
            label,
            source,
            row,
            "",
            "",
            min_anchor,
            max_overlap,
            min_support,
            empty_side_stats(),
            empty_side_stats(),
            "missing_container_sequence",
        )
    container_name, container_seq = component_records[container_idx]
    prefix_stats = terminal_side_stats(
        container_seq,
        reads,
        min_anchor,
        max_overlap,
        min_support,
        prefix=True,
    )
    suffix_stats = terminal_side_stats(
        container_seq,
        reads,
        min_anchor,
        max_overlap,
        min_support,
        prefix=False,
    )
    hint = terminal_generation_hint(prefix_stats, suffix_stats)
    return diagnostic_row(
        label,
        source,
        row,
        container_name,
        container_seq,
        min_anchor,
        max_overlap,
        min_support,
        prefix_stats,
        suffix_stats,
        hint,
    )


def terminal_side_stats(
    seq: str,
    reads: list[str],
    min_anchor: int,
    max_overlap: int,
    min_support: int,
    *,
    prefix: bool,
) -> dict[str, int]:
    stats = empty_side_stats()
    if min_anchor <= 0 or max_overlap < min_anchor or len(seq) < min_anchor:
        return stats
    max_overlap = min(max_overlap, len(seq))
    for overlap in range(min_anchor, max_overlap + 1):
        stats["target_overlaps"] += 1
        extensions = terminal_extensions_for_overlap(seq, reads, overlap, prefix=prefix)
        stats["read_matches"] += len(extensions)
        chosen = choose_compatible_extension(
            extensions,
            1,
            prefix=prefix,
        )
        if chosen is None:
            continue
        extension, support, conflicts = chosen
        if support > stats["max_support"] or (
            support == stats["max_support"]
            and len(extension) > stats["max_extension_bases"]
        ):
            stats["max_support"] = support
            stats["max_conflicts"] = conflicts
            stats["max_extension_bases"] = len(extension)
            stats["max_overlap"] = overlap
        if support >= min_support:
            stats["supported_overlaps"] += 1
    return stats


def terminal_extensions_for_overlap(
    seq: str,
    reads: list[str],
    overlap: int,
    *,
    prefix: bool,
) -> list[str]:
    extensions = []
    if prefix:
        target = seq[:overlap]
        for read in reads:
            if len(read) > overlap and read[-overlap:] == target:
                extensions.append(read[: len(read) - overlap])
    else:
        target = seq[len(seq) - overlap :]
        for read in reads:
            if len(read) > overlap and read[:overlap] == target:
                extensions.append(read[overlap:])
    return extensions


def choose_compatible_extension(
    extensions: list[str],
    min_support: int,
    *,
    prefix: bool,
) -> tuple[str, int, int] | None:
    if not extensions:
        return None
    unique = sorted(set(extensions), key=lambda value: (-len(value), value))[:64]
    best: tuple[int, int, int, str] | None = None
    for extension in unique:
        support = sum(
            extensions_compatible(extension, other, prefix=prefix)
            for other in extensions
        )
        conflicts = len(extensions) - support
        score = (support, len(extension), -conflicts, extension)
        if best is None or score > best:
            best = score
    if best is None:
        return None
    support, _length, negative_conflicts, extension = best
    conflicts = -negative_conflicts
    if support < min_support:
        return None
    if conflicts > 0 and support < conflicts * 2:
        return None
    return extension, support, conflicts


def extensions_compatible(left: str, right: str, *, prefix: bool) -> bool:
    if prefix:
        return left.endswith(right) or right.endswith(left)
    return left.startswith(right) or right.startswith(left)


def terminal_generation_hint(
    prefix_stats: dict[str, int],
    suffix_stats: dict[str, int],
) -> str:
    if prefix_stats["supported_overlaps"] or suffix_stats["supported_overlaps"]:
        return "supported_preflight_overlap_check_raw_novelty"
    if prefix_stats["max_support"] or suffix_stats["max_support"]:
        return "terminal_reads_seen_but_min_support_filtered"
    if prefix_stats["read_matches"] or suffix_stats["read_matches"]:
        return "terminal_reads_seen_but_support_or_conflict_filtered"
    return "no_terminal_read_overlap"


def empty_side_stats() -> dict[str, int]:
    return {
        "target_overlaps": 0,
        "read_matches": 0,
        "supported_overlaps": 0,
        "max_support": 0,
        "max_conflicts": 0,
        "max_extension_bases": 0,
        "max_overlap": 0,
    }


def diagnostic_row(
    label: str,
    source: Path,
    row: dict[str, str],
    container_name: str,
    container_seq: str,
    min_anchor: int,
    max_overlap: int,
    min_support: int,
    prefix_stats: dict[str, int],
    suffix_stats: dict[str, int],
    hint: str,
) -> dict[str, str]:
    return {
        "label": label,
        "source": str(source),
        "record": row.get("record", ""),
        "container_idx": row.get("container_idx", ""),
        "container_record_name": container_name,
        "container_sequence_bases": str(len(container_seq)),
        "configured_min_anchor": str(min_anchor),
        "configured_max_overlap": str(max_overlap),
        "configured_min_support": str(min_support),
        **format_side_stats("prefix", prefix_stats),
        **format_side_stats("suffix", suffix_stats),
        "terminal_candidate_generation_hint": hint,
    }


def format_side_stats(prefix: str, stats: dict[str, int]) -> dict[str, str]:
    return {
        f"{prefix}_target_overlaps": str(stats["target_overlaps"]),
        f"{prefix}_read_matches": str(stats["read_matches"]),
        f"{prefix}_supported_overlaps": str(stats["supported_overlaps"]),
        f"{prefix}_max_support": str(stats["max_support"]),
        f"{prefix}_max_conflicts": str(stats["max_conflicts"]),
        f"{prefix}_max_extension_bases": str(stats["max_extension_bases"]),
        f"{prefix}_max_overlap": str(stats["max_overlap"]),
    }


def parse_int(text: str) -> int | None:
    if text == "":
        return None
    try:
        return int(float(text))
    except ValueError:
        return None


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fields, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


if __name__ == "__main__":
    raise SystemExit(main())
