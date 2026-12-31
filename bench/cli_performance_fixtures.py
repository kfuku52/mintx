"""Deterministic local inputs for cli_performance.py."""

import gzip
import random
from contextlib import ExitStack
from itertools import product

import coassemble_performance
import long_read_panel


def short_panel(root):
    rng = random.Random(12045)
    complement = str.maketrans("ACGT", "TGCA")
    codons = ["".join(c) for c in product("TCAG", repeat=3)]
    code = dict(zip(codons, "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRR"
                            "IIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"))
    sense = [c for c in codons if code[c] != "*"]
    catalog = []
    with (root / "targets.fa").open("x") as fa, (root / "proteins.fa").open("x") as db:
        for i in range(480):
            coding = ["ATG"] + rng.choices(sense, k=rng.randrange(310, 730))
            left = "".join(rng.choices("ACGT", k=130))
            right = "TAA" + "".join(rng.choices("ACGT", k=180))
            variants = [coding]
            if i % 3 == 0:
                variants.append(coding[:177] + coding[218:])
            for j, variant in enumerate(variants):
                tx = left + "".join(variant) + right
                catalog.append(tx)
                print(f">t{i}_{j}\n{tx}", file=fa)
            protein = "".join(code[c] for c in coding)
            # Include substitutions, shared subsequences and tied subjects.
            if i % 2:
                protein = "".join("A" if j % 13 == 0 else aa for j, aa in enumerate(protein))
            for copy in range({0: 17, 1: 129}.get(i, 0)):
                print(f">sp|D{i}_{copy}|COPY\n{protein[:90]}", file=db)
            print(f">sp|P{i:05}|ART{i} Synthetic protein\n{protein}", file=db)

    with ExitStack() as stack:
        mates = [stack.enter_context(gzip.GzipFile(root / f"{m}.fq.gz", "wb",
                                                  compresslevel=3, mtime=0))
                 for m in (1, 2)]
        for i in range(120000):
            tx = rng.choice(catalog) if i % 4 else catalog[rng.randrange(40)]
            span = rng.randrange(217, 431)
            start = rng.randrange(len(tx) - span + 1)
            insert = tx[start:start + span]
            for m, seq in enumerate((insert[:150], insert[-150:].translate(complement)[::-1])):
                qual = "I" * len(seq)
                for _ in range(rng.randrange(3)):
                    p = rng.randrange(len(seq))
                    base = "N" if rng.randrange(40) == 0 else rng.choice("ACGT")
                    seq = seq[:p] + base + seq[p + 1:]
                    qual = qual[:p] + "#" + qual[p + 1:]
                mates[m].write(f"@read:{i}/{m + 1}\n{seq}\n+\n{qual}\n".encode())


def biased_reads(root):
    # Many starts across both training folds, with one enriched first base.
    # Restrict to loci without splice variants for unambiguous placements.
    rng = random.Random(52)
    targets = (root / "targets.fa").read_text().splitlines()[1::2]
    with (root / "biased.fq").open("x") as out:
        for i in range(90000):
            tx = targets[4 * rng.randrange(160) + rng.randrange(2, 4)]
            while True:
                pos = rng.randrange(len(tx) - 99)
                if tx[pos] == "G" or rng.randrange(6) == 0:
                    break
            print(f"@frag{i} 1:N:0:TAG\n{tx[pos:pos + 100]}\n+\n{'I' * 100}", file=out)


def generate(root):
    short_panel(root)
    biased_reads(root)
    long_read_panel.generate(root / "panel", 96, 918)
    # Give the low-cost exact-match control a longer timing interval.
    perfect = root / "panel" / "perfect.fa"
    original = perfect.read_bytes()
    with perfect.open("ab") as stream:
        for i in range(3):
            stream.write(original.replace(b">", f">copy{i}_".encode()))
    coassemble_performance.generate(root, 24000)
