"""Ungapped localization on either strand, before evaluating haplotype consistency."""

from collections import Counter, defaultdict
from dataclasses import dataclass

if __package__:
    from .diversity_io import require, reverse
else:
    from diversity_io import require, reverse


@dataclass(frozen=True, order=True)
class Placement:
    locus: int
    minus: bool
    offset: int  # coordinate of oriented query base zero on the source
    start: int
    stop: int

    def overlap(self, query):
        seq = reverse(query) if self.minus else query
        return seq[self.start-self.offset:self.stop-self.offset]

    def near_full(self, query, source):
        return 10*(self.stop - self.start) >= 9*max(len(query), source.length)


@dataclass
class Layout:
    best: Placement | None
    ambiguous: bool
    chimera: bool
    candidates: list[Placement]


class Reference:
    """Localize against the union of alleles, allowing unsupported substitutions.

    Ranking by distance to *one* haplotype would penalize the very mosaics we
    are looking for. Keep tied loci unresolved for switches. Recovery can
    still consider equally well localized assignments in the matching graph.
    """

    def __init__(self, loci):
        self.loci = {x.index: x for x in loci}
        require(len(loci) == len(self.loci) > 0, "missing or repeated truth locus")
        self.k = min(15, max(4, min(x.length for x in loci) // 5))
        self.columns = {}
        self.seeds = defaultdict(list)
        self.exact = defaultdict(set)
        self.targets = {}
        for x in loci:
            self.columns[x.index] = [frozenset(col) for col in zip(*x.haplotypes)]
            for h, seq in enumerate(x.haplotypes):
                target = (x.index, h)
                self.exact[seq].add(target)
                self.exact[reverse(seq)].add(target)
                self.targets[target] = seq
            for j in range(x.length-self.k+1):
                for word in {s[j:j+self.k] for s in x.haplotypes}:
                    self.seeds[word].append((x.index, j))

    def anchors(self, query):
        votes, unique = Counter(), defaultdict(set)
        k = self.k
        for minus, seq in enumerate((query, reverse(query))):
            for j in range(0, len(seq)-k+1, max(1, k//4)):
                word = seq[j:j+k]
                hits = self.seeds.get(word)
                if not hits:
                    continue
                for locus, pos in hits:
                    votes[locus, bool(minus), pos-j] += 1
                genes = {self.loci[i].gene for i, _ in hits}
                genes.update(self.loci[i].gene for i, _ in self.seeds.get(reverse(word), ()))
                if len(genes) == 1:
                    unique[genes.pop()].add(len(seq)-j-k if minus else j)
        # Two nonoverlapping gene-specific seeds on each side of some break.
        spans = {}
        for gene, starts in unique.items():
            lo, hi = min(starts), max(starts)
            if hi - lo >= k:
                left_end = min(j+k for j in starts if j >= lo+k)
                right_start = max(j for j in starts if j <= hi-k)
                spans[gene] = (left_end, right_start)
        chimera = any(a != b and end <= start
                      for a, (end, _) in spans.items() for b, (_, start) in spans.items())
        return votes, chimera

    def place(self, query):
        votes, chimera = self.anchors(query)
        # Small hand examples may have no intact seed.
        if len(query) < self.k * 3:
            for x in self.loci.values():
                for strand in (False, True):
                    for offset in range(min(0, x.length-len(query)), max(0, x.length-len(query))+1):
                        votes[x.index, strand, offset] += 1
        scored = []
        for i, minus, offset in votes:
            x = self.loci[i]
            a, b = max(0, offset), min(x.length, offset+len(query))
            size = b - a
            shorter = min(len(query), x.length)
            if size < min(40, shorter) or size * 2 < shorter:
                continue
            p = Placement(i, minus, offset, a, b)
            segment = p.overlap(query)
            errors = sum(base not in col for base, col in zip(segment, self.columns[i][a:b]))
            if 10*errors <= size:
                scored.append(((size - 4*errors, -errors), p))
        scored.sort(reverse=True)
        tie = len(scored) > 1 and scored[0][0] == scored[1][0]
        best = scored[0][1] if scored and not tie and not chimera else None
        # A worse placement on another locus must not rescue a mosaic or
        # manufacture a second paralog when its true distinguishing sites differ.
        return Layout(best, tie, chimera, [p for rank, p in scored if rank == scored[0][0]])
