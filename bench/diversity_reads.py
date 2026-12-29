"""Regenerate one library, including an optional human-auditable origin map."""

import argparse
from bisect import bisect_right
from dataclasses import dataclass, replace
from itertools import accumulate
import math
from pathlib import Path

if __package__:
    from .diversity_io import Tables, digest, fresh, require, reverse
    from .diversity_panel import DNA, FULL, population, stream
else:
    from diversity_io import Tables, digest, fresh, require, reverse
    from diversity_panel import DNA, FULL, population, stream


ADAPTER = "AGATCGGAAGAGC"
MATES = ("r1.fq", "r2.fq")


@dataclass(frozen=True)
class Fragment:
    locus: int
    copy: int
    molecule: int
    start: int
    stop: int
    sense: bool
    adapter: bool
    duplicate: bool
    r1: str
    r2: str
    q1: str
    q2: str
    errors1: tuple
    errors2: tuple

    def intervals(self):
        """Two sequenced spans, in transcript order and orientation, without adapter."""
        n = len(self.r1) - self.adapter * len(ADAPTER)
        left, right = (self.r1[:n], self.r2) if self.sense else (self.r2, self.r1[:n])
        return (self.start, left), (self.stop - len(right), reverse(right))


def cycles(case, mate):
    n = case.read_length
    qualities = {"none": (45, 45, 45), "ordinary": (34, 30, 25), "high": (22, 20, 15)}
    cuts = (0, n * 6 // 10, n * 9 // 10, n)
    spans = []
    for j, score in enumerate(qualities[case.noise]):
        q = score - int(mate == 2 and case.noise == "ordinary")
        p = 10 ** (-q / 10) if case.noise != "none" else 0
        spans.append((cuts[j], cuts[j+1], q, math.log1p(-p)))
    quality = "".join(chr(q + 33) * (end - begin) for begin, end, q, _ in spans)
    return spans, quality


def sequence_read(seq, model, rng):
    spans, quality = model
    errors = []
    # Geometric gaps are equivalent to independent Bernoulli trials in each band.
    for begin, end, _, log_survival in spans:
        if log_survival:
            i = begin
            while True:
                i += int(math.log1p(-rng.random()) / log_survival)
                if i >= end:
                    break
                alt = rng.choice(DNA.replace(seq[i], ""))
                seq = seq[:i] + alt + seq[i+1:]
                errors.append(i)
                i += 1
    return seq, quality, tuple(errors)


def generate(case, seed, loci):
    n = case.read_length
    left, right = cycles(case, 1), cycles(case, 2)
    fragments = []
    for locus in loci:
        draw = stream(seed, locus.index, "geometry")
        errors = stream(seed, locus.index, "sequencing")
        last = {}
        cumulative = list(accumulate(locus.weights))
        cumulative[-1] = 1.0
        for j in range(locus.fragments):
            copy = bisect_right(cumulative, draw.random())
            span = max(155, min(345, round(draw.gauss(209, 43))))
            u = draw.random()
            if case.bias:
                u = u ** 0.28
            start = int(u * (locus.length - span + 1))
            stop = start + span
            sense = draw.random() < case.sense
            spike = draw.random() < 0.1 and case.adapters
            insert = locus.copies[copy][start:stop]
            if not sense:
                insert = reverse(insert)
            a, q1, e1 = sequence_read(insert[:n], left, errors)
            b, q2, e2 = sequence_read(reverse(insert[-n:]), right, errors)
            if spike:
                a = a[:-len(ADAPTER)] + ADAPTER
                e1 = tuple(i for i in e1 if i < len(a) - len(ADAPTER))
            read = Fragment(locus.index, copy, j, start, stop, sense, spike, False,
                            a, b, q1, q2, e1, e2)
            # Draw the original first. Future molecules stay exactly matched,
            # including copy counts, even when a previous molecule is repeated.
            if case.duplicates and j % 3 == 2 and copy in last:
                read = replace(last[copy], duplicate=True)
            else:
                last[copy] = read
            fragments.append(read)
    stream(seed, 0, "permutation").shuffle(fragments)
    return fragments


def write_reads(directory, fragments):
    with (directory / MATES[0]).open("x") as a, (directory / MATES[1]).open("x") as b:
        for i, f in enumerate(fragments):
            a.write(f"@r{i}/1\n{f.r1}\n+\n{f.q1}\n")
            b.write(f"@r{i}/2\n{f.r2}\n+\n{f.q2}\n")
    return tuple(digest(directory / path) for path in MATES)


def audit(directory, case, seed, smoke):
    loci = population(case, seed, smoke)
    fragments = generate(case, seed, loci)
    hashes = write_reads(directory, fragments)
    with Tables(directory) as out, (directory / "truth.fa").open("x") as fasta:
        for x in loci:
            for h, seq in enumerate(x.haplotypes):
                fasta.write(f">{x.index}.{h}\n{seq}\n")
        for i, f in enumerate(fragments):
            x = loci[f.locus]
            donor, homolog = divmod(f.copy, case.ploidy)
            hap = x.haplotypes.index(x.copies[f.copy])
            out.add("origins.tsv", dict(read=f"r{i}", source=f"{x.index}.{hap}",
                    donor=donor, homolog=homolog, molecule=f"{x.index}.{f.molecule}",
                    start=f.start, stop=f.stop, sense=f.sense, adapter=f.adapter,
                    duplicate=f.duplicate, errors1=f.errors1, errors2=f.errors2))
    return hashes


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    cases = {c.name: c for c in FULL}
    parser.add_argument("--case", choices=cases, required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    require(args.seed >= 0, "seed must be nonnegative")
    hashes = audit(fresh(args.output), cases[args.case], args.seed, args.smoke)
    for name, sha in zip(MATES, hashes):
        print(f"{sha}  {name}")


if __name__ == "__main__":
    main()
