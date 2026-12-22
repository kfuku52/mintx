#!/usr/bin/env python3
"""Generate paired FASTQ, the intended clipping boundaries and known isoform counts."""

from __future__ import annotations

import argparse
import random
from pathlib import Path

CASES = (
    "clean",
    "noisy",
    "short",
    "weak",
    "bias",
    "adapter",
    "polyG",
    "naturalA",
    "naturalG",
)
ADAPTERS = ("AGATCGGAAGAGCACACG", "AGATCGGAAGAGCGTCGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def generate(directory: Path, case: str) -> None:
    if case not in CASES:
        raise ValueError(f"unknown fixture {case}")
    directory.mkdir(parents=True)
    rng = random.Random(20261222)

    def dna(length: int) -> str:
        return "".join(rng.choices("ACGT", k=length))

    read_length = 40 if case == "short" else 100
    span = 82 if case == "adapter" else 220
    natural = case in {"naturalA", "naturalG"}
    pairs = []
    with (
        (directory / "ref.fa").open("w") as ref,
        (directory / "counts.tsv").open("w") as counts,
    ):
        counts.write("transcript\tfragments\n")
        for gene in range(48):
            left, right = dna(420), dna(510)
            if natural:
                # Position the genuine homopolymer at the R1 boundary of
                # fragments ending exactly at the transcript's last base.
                right = right[:-136] + case[-1] * 16 + right[-120:]
            for isoform, cassette in enumerate(("", dna(102))):
                name = f"g{gene}.{isoform}"
                transcript = left + cassette + right
                count = 240 if isoform == 0 else (10 if case == "weak" else 120)
                ref.write(f">{name}\n{transcript}\n")
                counts.write(f"{name}\t{count}\n")
                for i in range(count):
                    start = rng.randrange(len(transcript) - span + 1)
                    if case == "bias":
                        start = max(start, len(transcript) - span - rng.randrange(280))
                    if natural and i % 4 == 0:
                        start = len(transcript) - span
                    insert = transcript[start : start + span]
                    mates = (
                        insert[:read_length],
                        insert[-read_length:].translate(COMPLEMENT)[::-1],
                    )
                    pair = []
                    for mate, sequence in enumerate(mates):
                        noisy = (
                            case in {"noisy", "short", "weak", "bias"} and i % 3 == mate
                        )
                        tail = ""
                        if case == "adapter":
                            tail = ADAPTERS[mate]
                        elif noisy:
                            sequence, tail = sequence[:-12], dna(12)
                        elif case == "polyG" and mate == 1:
                            sequence, tail = sequence[:-12], "G" * 12
                        quality = "5" * len(sequence) + ("!" if noisy else "I") * len(
                            tail
                        )
                        pair.append((sequence, tail, quality))
                    pairs.append(pair)

    rng.shuffle(pairs)
    for mate in (0, 1):
        for prefix in ("raw", "oracle"):
            with (directory / f"{prefix}{mate}.fq").open("w") as handle:
                for i, pair in enumerate(pairs):
                    sequence, tail, quality = pair[mate]
                    if prefix == "raw":
                        sequence += tail
                    handle.write(
                        f"@r{i}/{mate + 1}\n{sequence}\n+\n{quality[: len(sequence)]}\n"
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=CASES)
    parser.add_argument("directory", type=Path, help="New output directory")
    args = parser.parse_args()
    generate(args.directory, args.case)
