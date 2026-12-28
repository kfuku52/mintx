#!/usr/bin/env python3
"""Generate five deterministic paired-read controls and check exact recovery."""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import subprocess
from pathlib import Path

if __package__:
    from .assembly_options import explicit_outputs
    from .evaluate_sim import revcomp
    from .simulated_end_matches import canonical, sequences
else:
    from assembly_options import explicit_outputs
    from evaluate_sim import revcomp
    from simulated_end_matches import canonical, sequences


SEEDS = dict(isoforms=6122101, sparse=6122102, short=6122103, deep=6122104, fixed=6122105)


def generate(case: str, directory: Path):
    """Write error-free PE150 pairs in both orientations except in the fixed control."""
    rng = random.Random(SEEDS[case])
    templates = []
    reads = []

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    def fragment(seq, start, size=420):
        left = seq[start:start + 150]
        right = revcomp(seq[start + size - 150:start + size])
        forward = case == "fixed" or rng.getrandbits(1)
        reads.append((left, right) if forward else (right, left))

    for _ in range(80):
        if case in ("isoforms", "sparse"):
            # Two common paths, with or without a third less abundant combination.
            h, a, b, mid, c, e, f = (dna(n) for n in (162, 95, 95, rng.randrange(224, 295), 115, 115, 180))
            paths = [(h + a + mid + c + f, 9), (h + b + mid + e + f, 9)]
            if case == "isoforms":
                paths.append((h + a + mid + e + f, 24))
            for seq, step in paths:
                templates.append(seq)
                for start in range(0, len(seq) - 420, step):
                    fragment(seq, start)
                fragment(seq, len(seq) - 420)
        else:
            # One long molecule and one complete insert with identical endpoints.
            long = dna(930)
            for start in range(0, 511, 10):
                fragment(long, start)
            short = dna(rng.randrange(155, 250))
            templates.extend((long, short))
            for _ in range(5 if case == "short" else 300):
                fragment(short, 0, len(short))

    rng.shuffle(reads)
    directory.mkdir(parents=True, exist_ok=True)
    for i in (0, 1):
        with (directory / f"r{i}.fa").open("w") as stream:
            for j, pair in enumerate(reads):
                stream.write(f">r{j}/{i + 1}\n{pair[i]}\n")
    with (directory / "ref.fa").open("w") as stream:
        for j, seq in enumerate(templates):
            stream.write(f">t{j}\n{seq}\n")
    return len(reads)


def run(case: str, directory: Path, binaries: dict[str, Path]):
    pairs = generate(case, directory)
    truth = {canonical(s) for s in sequences(directory / "ref.fa").values()}
    inputs = [directory / name for name in ("r0.fa", "r1.fa", "ref.fa")]
    profiles = {label: (binary, []) for label, binary in binaries.items()}
    if case in ("short", "deep", "fixed"):
        profiles["prokaryote"] = (binaries["candidate"], ["--organism", "prokaryote"])
        profiles["deep"] = (binaries["candidate"], ["--high-depth", "on"])
    results = {}
    for name, (binary, options) in profiles.items():
        output = directory / f"{name}.fa"
        subprocess.run([binary, "assemble", *explicit_outputs(binary),
                        "-1", inputs[0], "-2", inputs[1], "-o", output, *options], check=True)
        observed = sequences(output)
        exact = len(truth.intersection(canonical(s) for s in observed.values()))
        results[name] = dict(records=len(observed), exact=exact, sha256=hashlib.sha256(output.read_bytes()).hexdigest())
    return dict(seed=SEEDS[case], truth=len(truth), pairs=pairs, tools=results,
                sha256=[hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    binaries = dict(baseline=args.baseline.resolve(), candidate=args.candidate.resolve())
    print(json.dumps({case: run(case, args.out / case, binaries) for case in SEEDS}, indent=2))
