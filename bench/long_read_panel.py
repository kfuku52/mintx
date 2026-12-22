#!/usr/bin/env python3
"""Make RNA reads with two distant choices per locus for testing path recovery.

The sequences and independent edit events are artificial. The profiles named
pb, noisy and rna exercise code paths and are not calibrated chemistry models.
"""

import argparse
import random
from contextlib import ExitStack
from pathlib import Path


def generate(
    directory: Path, loci: int, seed: int, paired_choices: bool = False
) -> None:
    if loci < 1:
        raise ValueError("loci must be positive")
    rng = random.Random(seed)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    def errors(sequence, rate):
        return "".join(
            c if rng.random() >= rate else rng.choice(["", dna(1), c + dna(1)])
            for c in sequence
        )

    directory.mkdir(parents=True, exist_ok=False)
    with ExitStack() as stack:
        files = {
            label: stack.enter_context((directory / f"{label}.fa").open("x"))
            for label in (
                "ref",
                "short",
                "perfect",
                "noisy",
                "partial",
                "single",
                "chimera",
                "pb",
                "rna",
            )
        }
        counter = 0

        def emit(label, sequence):
            nonlocal counter
            counter += 1
            print(f">r{counter}\n{sequence}", file=files[label])

        previous = ""
        complement = str.maketrans("ACGT", "TGCA")
        for _ in range(loci):
            left, middle, right = dna(312), dna(840), dna(307)
            a, b, c, d = dna(202), dna(258), dna(186), dna(237)
            choices = [(a, c), (b, d)]
            if not paired_choices:
                choices.extend([(b, c), (a, d)])
            for first, second in choices:
                tx = left + first + middle + second + right
                emit("ref", tx)
                for offset in list(range(0, len(tx) - 100, 11)) + [len(tx) - 100]:
                    emit("short", tx[offset : offset + 100])
                emit("single", tx)
                for copy in range(6):
                    read = tx if copy % 2 == 0 else tx.translate(complement)[::-1]
                    emit("perfect", read)
                    emit("noisy", errors(read, 0.05))
                    emit("pb", errors(read, 0.002))
                    emit("rna", errors(tx[30:], 0.078))
                    emit("partial", tx[:620])
                    if previous:
                        emit("chimera", tx[:740] + previous[1200:])
            previous = tx


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path, help="new output directory")
    parser.add_argument("--loci", type=int, default=50)
    parser.add_argument("--seed", type=int, default=918)
    parser.add_argument(
        "--paired-choices",
        action="store_true",
        help="emit only two of the four possible combinations at each locus",
    )
    args = parser.parse_args()
    generate(args.out, args.loci, args.seed, args.paired_choices)


if __name__ == "__main__":
    main()
