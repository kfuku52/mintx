"""A fixed design of matched RNA populations. No assembler code or output is used."""

from dataclasses import dataclass
from functools import cached_property
import math
import random

if __package__:
    from .diversity_io import require
else:
    from diversity_io import require


DNA = "ACGT"


def stream(seed, locus, purpose):
    # Separate streams keep a change in one factor from advancing unrelated draws.
    return random.Random(f"diversity-v1/{seed}/{locus}/{purpose}")


@dataclass(frozen=True)
class Case:
    name: str
    control: str = "diploid"
    variation: float = 0.01
    donors: int = 1
    ploidy: int = 2
    genetics: str = "diploid"
    expression: str = "natural"
    balance: str = "equal"
    structure: str = "independent"
    noise: str = "ordinary"
    read_length: int = 100
    sense: float = 0.5
    bias: bool = False
    duplicates: bool = False
    adapters: bool = False
    dilute: bool = False
    declare: bool = False


SMALL = (
    Case("diploid", control="", declare=True),
    Case("twin_pool", donors=2, genetics="two_homozygotes", declare=True),
    Case("homo", variation=0, declare=True),
    Case("triploid", ploidy=3, genetics="simplex"),
    Case("noisy", noise="high"),
    Case("imbalance", balance="skew"),
    Case("pool8", donors=8, genetics="pool", declare=True),
    Case("adapter", adapters=True),
)
FULL = SMALL + (
    Case("low", variation=0.002, declare=True),
    Case("high", variation=0.02, declare=True),
    Case("auto4", ploidy=4, genetics="simplex", declare=True),
    Case("allo4", ploidy=4, genetics="subgenomes"),
    Case("multiallelic", ploidy=4, genetics="multi", control="auto4"),
    Case("hexaploid", ploidy=6, genetics="simplex"),
    Case("mixed_sixths", ploidy=6, genetics="sixths", control="hexaploid"),
    *(Case(f"pool{n}", donors=n, genetics="pool") for n in (2, 4, 16)),
    Case("uneven_pool", donors=8, genetics="pool", control="pool8", balance="uneven"),
    Case("donor_de", donors=8, genetics="pool", control="pool8", balance="de"),
    Case("overdispersion", balance="beta"),
    Case("spread", balance="spread"),
    Case("clean", noise="none"),
    Case("short", read_length=75),
    Case("long", read_length=150),
    Case("flat", expression="flat"),
    Case("dynamic", expression="wide"),
    Case("diluted", dilute=True),
    Case("abundance", expression="dominant"),
    Case("copies", expression="dominant", duplicates=True, control="abundance"),
    Case("sense", sense=1.0, declare=True),
    Case("antisense", sense=0.0, declare=True),
    Case("end_bias", bias=True),
    *(Case(name, control="homo", variation=0, structure=name)
      for name in ("paralog", "isoform", "repeat")),
    Case("allelic_paralog", structure="paralog"),
    Case("allelic_isoform", structure="isoform"),
)


@dataclass(frozen=True)
class Locus:
    index: int
    gene: int
    copies: tuple[str, ...]   # donor-major order, including identical chromosomes
    weights: tuple[float, ...]
    fragments: int
    groups: tuple[str, ...] = ()

    def __post_init__(self):
        require(len(self.copies) == len(self.weights) > 0 and min(self.weights) > 0
                and math.isclose(sum(self.weights), 1) and self.fragments > 0
                and len(set(map(len, self.copies))) == 1 and len(self.copies[0]),
                f"invalid locus {self.index}")

    @cached_property
    def haplotypes(self):
        return tuple(dict.fromkeys(self.copies))

    @cached_property
    def frequencies(self):
        return tuple(math.fsum(w for seq, w in zip(self.copies, self.weights) if seq == h)
                     for h in self.haplotypes)

    @cached_property
    def sites(self):
        return tuple(i for i, column in enumerate(zip(*self.haplotypes))
                     if len(set(column)) > 1)

    @property
    def length(self):
        return len(self.copies[0])


def template(seed, i):
    """Random UTR-like ends and a stop-free interval for the ORF direction proxy."""
    rng = stream(seed, i, "template")
    length = stream(seed, i // 2, "length").randint(850, 1220)
    gc = rng.uniform(0.36, 0.51)

    def bases(n):
        return "".join(rng.choices(DNA, (1 - gc, gc, gc, 1 - gc), k=n))

    seq = bases(rng.randint(80, 210)) + "ATG"
    for _ in range(rng.randint(116, 164)):
        codon = bases(3)
        while codon in ("TAA", "TAG", "TGA"):
            codon = bases(3)
        seq += codon
    seq += "TAA"
    return seq + bases(length - len(seq))


def positions(seed, i, n, count):
    """Nested SNP panels with both close pairs and gaps beyond one read."""
    if not count:
        return []
    rng = stream(seed, i, "sites")
    start = rng.randint(45, 87)
    if i < 4:
        proposed = [start, n - start, start + 21, start + 68, start + 140,
                    n - start - 19, n // 2, n // 2 + 36]
    else:
        x = rng.randrange(n // 3, n // 2)
        proposed = [start, n - start, x, x + rng.randint(7, 28)]
    # Keep new sites at least 14 bases apart so many centers have clean flanks.
    chosen = proposed[:count]
    while len(chosen) < count:
        x = rng.randrange(35, n - 35)
        if all(abs(x - y) >= 14 for y in chosen):
            chosen.append(x)
    return sorted(chosen)


def chromosomes(case, seed, i, sequence):
    """Draw whole linked copies once. Each fragment will sample ONE copy."""
    n = case.ploidy * case.donors
    copies = [list(sequence) for _ in range(n)]
    sites = positions(seed, i, len(sequence), round(case.variation * len(sequence)))
    rng = stream(seed, i, "dosage")
    for j, pos in enumerate(sites):
        variants = stream(seed, i, f"base{pos}").sample(DNA.replace(sequence[pos], ""), 2)
        if case.genetics == "two_homozygotes":
            changed = [2, 3]
        elif case.genetics == "diploid":
            changed = [1]
        elif case.genetics == "subgenomes":
            # Two homologs per subgenome. Fixed differences plus private SNPs.
            changed = [2, 3] if (j + i) % 2 else [rng.randrange(4)]
        elif case.genetics == "pool":
            # Private through common alleles, randomized across donor chromosomes.
            changed = rng.sample(range(n), 1 if j % 4 == 0 else rng.randint(1, n // 2))
        else:
            dosage = 1 + (j + i) % 3 if case.genetics == "sixths" else 1
            changed = rng.sample(range(n), dosage)
        for copy in changed:
            copies[copy][pos] = variants[0]
        if case.genetics == "multi" and j % 3 == 0:
            copies[(changed[0] + 1) % n][pos] = variants[1]
    return tuple("".join(s) for s in copies)


def rna_weights(case, seed, i):
    rng = stream(seed, i, "expression")
    if case.balance in ("skew", "beta", "spread"):
        if case.balance == "skew":
            fraction = 0.08
        elif case.balance == "beta":
            fraction = rng.betavariate(8, 8)
        else:
            fraction = rng.uniform(0.055, 0.49)
        weights = [fraction, 1 - fraction]
        if rng.random() < 0.5:
            weights.reverse()
    else:
        weights = []
        for d in range(case.donors):
            w = 1
            if case.balance == "uneven":
                w = 0.55**d
            elif case.balance == "de":
                w = 2**rng.uniform(-3, 3)
            weights.extend([w] * case.ploidy)
    return tuple(w / sum(weights) for w in weights)


def allocation(case, seed, size, budget):
    # Largest remainders with a positive allocation for each expressed locus.
    weights = []
    for i in range(size):
        u = stream(seed, i, "abundance").random()
        w = 0.075 if i % 5 == 4 else 0.65 + u
        if case.expression == "dominant" and i == 0:
            w = size * 0.36
        elif case.expression == "flat":
            w = 1.0
        elif case.expression == "wide":
            w = 100 ** (i / (size - 1))
        weights.append(w)
    raw = [w / sum(weights) * (budget - 2 * size) for w in weights]
    amounts = [int(x) + 2 for x in raw]
    order = sorted(range(size), key=lambda i: -(raw[i] % 1))
    for i in order[:budget - sum(amounts)]:
        amounts[i] += 1
    if case.dilute:
        amounts = [n // 2 for n in amounts] + [(n + 1) // 2 for n in amounts]
    return amounts


def population(case, seed, smoke):
    size, budget = (10, 2400) if smoke else (40, 9600)
    loci = []
    for i, amount in enumerate(allocation(case, seed, size, budget)):
        seq = template(seed, i)
        gene = i
        groups = []
        if i < 4:
            groups.append("target")
        if amount <= 50:
            groups.append("low")
        if i >= size:
            groups.append("background")
        if i < 2 * (size // 4) and case.structure != "independent":
            groups.append(case.structure)
            if case.structure == "repeat":
                seq = seq[:550] + seq[205:365] + seq[710:]
            elif i % 2:
                seq = loci[-1].copies[0]
                if case.structure == "isoform":
                    gene -= 1
                else:
                    # A separate gene with near identity and short shared domains.
                    bases = list(seq)
                    for pos in positions(seed, i, len(seq), 4 if i % 4 == 1 else 17):
                        bases[pos] = DNA[(DNA.index(bases[pos]) + 1) % 4]
                    seq = "".join(bases)
        if gene != i:
            # Shared exons inherit the very same phased donor substitutions.
            copies = tuple(s[:412] + s[493:] for s in loci[-1].copies)
        else:
            copies = chromosomes(case, seed, i, seq)
        loci.append(Locus(i, gene, copies,
                          rna_weights(case, seed, i), amount, tuple(groups)))
    require(sum(x.fragments for x in loci) == budget, "unmatched fragment budget")
    return loci
