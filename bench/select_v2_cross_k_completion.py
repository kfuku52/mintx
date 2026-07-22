#!/usr/bin/env python3
"""Select reference-free auxiliary-k completions against a primary assembly.

The selector admits an auxiliary record only when its primary-k surface is
already largely represented by the primary output, while a requested number of
longer context windows are new.  This distinguishes a new ordering/phasing of
supported sequence from arbitrary auxiliary-only sequence.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Confidence:
    tier: str
    read_support: int
    pair_support: int
    unsupported: int


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--primary", required=True, type=Path)
    parser.add_argument("--auxiliary", required=True, type=Path)
    parser.add_argument("--auxiliary-confidence", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--diagnostics", type=Path)
    parser.add_argument("--primary-k", type=int, default=27)
    parser.add_argument("--context-k", type=int, default=55)
    parser.add_argument("--min-primary-surface", type=float, default=0.85)
    parser.add_argument("--min-novel-contexts", type=int, default=10)
    parser.add_argument("--max-unsupported", type=int, default=1)
    parser.add_argument("--min-read-support", type=int, default=8)
    parser.add_argument("--min-pair-support", type=int, default=4)
    parser.add_argument(
        "--adaptive-profile",
        action="store_true",
        help="select pair-supported context bridges plus bounded terminal swaps",
    )
    args = parser.parse_args()
    validate_args(args)

    primary = read_fasta(args.primary)
    auxiliary = read_fasta(args.auxiliary)
    confidence = read_confidence(args.auxiliary_confidence)
    primary_surface = kmer_surface(primary, args.primary_k)
    primary_context = kmer_surface(primary, args.context_k)
    terminal_swaps = (
        select_terminal_swaps(primary, auxiliary, confidence)
        if args.adaptive_profile
        else set()
    )

    selected: list[tuple[str, bytes]] = []
    diagnostics: list[dict[str, str]] = []
    for name, sequence in auxiliary:
        value = confidence.get(name)
        if value is None:
            raise SystemExit(f"missing confidence row for {name}")
        small = list(canonical_kmers(sequence, args.primary_k))
        contexts = list(canonical_kmers(sequence, args.context_k))
        represented = sum(kmer in primary_surface for kmer in small)
        surface_fraction = represented / len(small) if small else 0.0
        novel_contexts = sum(kmer not in primary_context for kmer in contexts)
        supported = (
            value.tier == "high"
            or value.read_support >= args.min_read_support
            or value.pair_support >= args.min_pair_support
        )
        context_completion = (
            surface_fraction >= args.min_primary_surface
            and novel_contexts >= args.min_novel_contexts
            and value.unsupported <= args.max_unsupported
            and supported
        )
        selection_reason = "context_completion" if context_completion else ""
        if args.adaptive_profile:
            pair_bridge = (
                surface_fraction >= 0.85
                and novel_contexts >= 50
                and value.pair_support >= args.min_pair_support
                and value.unsupported <= 1
            )
            terminal_swap = name in terminal_swaps
            accepted = pair_bridge or terminal_swap
            selection_reason = (
                "pair_bridge" if pair_bridge else "terminal_swap" if terminal_swap else ""
            )
        else:
            accepted = context_completion
        diagnostics.append(
            {
                "record": name,
                "length": str(len(sequence)),
                "tier": value.tier,
                "read_support": str(value.read_support),
                "pair_support": str(value.pair_support),
                "unsupported": str(value.unsupported),
                "primary_surface_fraction": f"{surface_fraction:.8f}",
                "novel_contexts": str(novel_contexts),
                "selected": str(accepted).lower(),
                "selection_reason": selection_reason,
            }
        )
        if accepted:
            selected.append((name, sequence))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    seen: set[bytes] = set()
    with args.output.open("w") as handle:
        for name, sequence in [*primary, *selected]:
            canonical = canonical_sequence(sequence)
            if canonical in seen:
                continue
            seen.add(canonical)
            write_fasta(handle, name, canonical)
    if args.diagnostics:
        args.diagnostics.parent.mkdir(parents=True, exist_ok=True)
        with args.diagnostics.open("w", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=list(diagnostics[0]) if diagnostics else [],
                delimiter="\t",
            )
            writer.writeheader()
            writer.writerows(diagnostics)
    print(
        f"primary={len(primary)} auxiliary={len(auxiliary)} "
        f"selected={len(selected)} output={len(seen)}"
    )
    return 0


def validate_args(args: argparse.Namespace) -> None:
    if args.primary_k < 3 or args.context_k <= args.primary_k:
        raise SystemExit("require 3 <= primary-k < context-k")
    if not 0.0 <= args.min_primary_surface <= 1.0:
        raise SystemExit("min-primary-surface must be between zero and one")
    if args.min_novel_contexts <= 0 or args.max_unsupported < 0:
        raise SystemExit("context and unsupported thresholds are invalid")


def read_confidence(path: Path) -> dict[str, Confidence]:
    with path.open(newline="") as handle:
        return {
            row["transcript"]: Confidence(
                tier=row["tier"],
                read_support=int(row["read_support"]),
                pair_support=int(row["pair_support"]),
                unsupported=int(row["unsupported_ambiguous_transitions"]),
            )
            for row in csv.DictReader(handle, delimiter="\t")
        }


def read_fasta(path: Path) -> list[tuple[str, bytes]]:
    records: list[tuple[str, bytes]] = []
    name = ""
    chunks: list[bytes] = []
    with path.open("rb") as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(b">"):
                if name:
                    records.append((name, b"".join(chunks).upper()))
                name = line[1:].split(maxsplit=1)[0].decode()
                chunks = []
            elif line:
                chunks.append(line)
    if name:
        records.append((name, b"".join(chunks).upper()))
    return records


def reverse_complement(sequence: bytes) -> bytes:
    return sequence.translate(bytes.maketrans(b"ACGT", b"TGCA"))[::-1]


def canonical_sequence(sequence: bytes) -> bytes:
    reverse = reverse_complement(sequence)
    return min(sequence, reverse)


def canonical_kmers(sequence: bytes, k: int):
    for offset in range(len(sequence) - k + 1):
        yield canonical_sequence(sequence[offset : offset + k])


def kmer_surface(records: list[tuple[str, bytes]], k: int) -> set[bytes]:
    result: set[bytes] = set()
    for _, sequence in records:
        result.update(canonical_kmers(sequence, k))
    return result


def select_terminal_swaps(
    primary: list[tuple[str, bytes]],
    auxiliary: list[tuple[str, bytes]],
    confidence: dict[str, Confidence],
    *,
    min_overlap: int = 100,
    max_auxiliary_novel: int = 40,
    max_primary_novel: int = 100,
    min_auxiliary_fraction: float = 0.8,
    min_primary_fraction: float = 0.7,
) -> set[str]:
    anchor_length = min(31, min_overlap)
    primary_suffixes: dict[bytes, list[bytes]] = defaultdict(list)
    primary_prefixes: dict[bytes, list[bytes]] = defaultdict(list)
    for _, original in primary:
        for sequence in (original, reverse_complement(original)):
            if len(sequence) < min_overlap + 1:
                continue
            primary_suffixes[sequence[-anchor_length:]].append(sequence)
            primary_prefixes[sequence[:anchor_length]].append(sequence)

    suffix_index: dict[bytes, list[tuple[str, bytes]]] = defaultdict(list)
    for name, original in auxiliary:
        if confidence[name].tier != "high":
            continue
        for sequence in (original, reverse_complement(original)):
            if len(sequence) >= min_overlap + 1:
                suffix_index[sequence[-anchor_length:]].append((name, sequence))

    selected: set[str] = set()
    for name, original in auxiliary:
        if confidence[name].tier != "high":
            continue
        for auxiliary_sequence in (original, reverse_complement(original)):
            if len(auxiliary_sequence) < min_overlap + 1:
                continue
            for primary_sequence in primary_suffixes.get(
                auxiliary_sequence[-anchor_length:], []
            ):
                overlap = common_suffix_length(auxiliary_sequence, primary_sequence)
                if terminal_swap_passes(
                    auxiliary_sequence,
                    primary_sequence,
                    overlap,
                    min_overlap,
                    max_auxiliary_novel,
                    max_primary_novel,
                    min_auxiliary_fraction,
                    min_primary_fraction,
                ):
                    selected.add(name)
            for primary_sequence in primary_prefixes.get(
                auxiliary_sequence[:anchor_length], []
            ):
                overlap = common_prefix_length(auxiliary_sequence, primary_sequence)
                if terminal_swap_passes(
                    auxiliary_sequence,
                    primary_sequence,
                    overlap,
                    min_overlap,
                    max_auxiliary_novel,
                    max_primary_novel,
                    min_auxiliary_fraction,
                    min_primary_fraction,
                ):
                    selected.add(name)

    for _, original in primary:
        for sequence in (original, reverse_complement(original)):
            first_overlap = max(min_overlap, len(sequence) - max_primary_novel)
            for overlap in range(first_overlap, len(sequence)):
                anchor = sequence[overlap - anchor_length : overlap]
                for name, auxiliary_sequence in suffix_index.get(anchor, []):
                    if overlap >= len(auxiliary_sequence):
                        continue
                    auxiliary_novel = len(auxiliary_sequence) - overlap
                    primary_novel = len(sequence) - overlap
                    if not 1 <= auxiliary_novel <= max_auxiliary_novel:
                        continue
                    if auxiliary_sequence[-overlap:] != sequence[:overlap]:
                        continue
                    if overlap / len(auxiliary_sequence) < min_auxiliary_fraction:
                        continue
                    if overlap / len(sequence) < min_primary_fraction:
                        continue
                    selected.add(name)
    return selected


def common_prefix_length(left: bytes, right: bytes) -> int:
    limit = min(len(left), len(right))
    for index in range(limit):
        if left[index] != right[index]:
            return index
    return limit


def common_suffix_length(left: bytes, right: bytes) -> int:
    return common_prefix_length(left[::-1], right[::-1])


def terminal_swap_passes(
    auxiliary: bytes,
    primary: bytes,
    overlap: int,
    min_overlap: int,
    max_auxiliary_novel: int,
    max_primary_novel: int,
    min_auxiliary_fraction: float,
    min_primary_fraction: float,
) -> bool:
    auxiliary_novel = len(auxiliary) - overlap
    primary_novel = len(primary) - overlap
    return (
        overlap >= min_overlap
        and 1 <= auxiliary_novel <= max_auxiliary_novel
        and 1 <= primary_novel <= max_primary_novel
        and overlap / len(auxiliary) >= min_auxiliary_fraction
        and overlap / len(primary) >= min_primary_fraction
    )


def write_fasta(handle, name: str, sequence: bytes) -> None:
    handle.write(f">{name}\n")
    text = sequence.decode()
    for offset in range(0, len(text), 80):
        handle.write(text[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
