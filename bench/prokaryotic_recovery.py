#!/usr/bin/env python3
"""Measure expression-supported CDS recovery from genome-aligned assemblies.

Use a CDS-only BED (chrom, start, end, unique CDS ID), depth from two BAMs
(all primary reads, uniquely aligned primary reads) and minimap2 -c --eqx PAF.
Coordinates in BED/PAF are half-open, samtools depth positions are one-based.
"""

from __future__ import annotations

import argparse
import json
import re
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

if __package__:
    from .evaluate_real_rnaseq_assemblies import read_fasta
else:
    from evaluate_real_rnaseq_assemblies import read_fasta


@dataclass(frozen=True)
class Hit:
    chrom: str
    start: int
    end: int
    length: int
    strand: str
    qstart: int
    qend: int
    ops: tuple[tuple[int, str], ...]

    def touches(self, other: Hit) -> bool:
        """Two collinear query intervals meeting across a circular origin."""
        return (
            self.chrom == other.chrom and self.strand == other.strand
            and self.end == self.length and other.start == 0 and other.end <= self.start
            and (self.qend == other.qstart if self.strand == "+" else self.qstart == other.qend)
        )


def hits(path, lengths):
    grouped = defaultdict(list)
    targets = {}
    with path.open() as stream:
        for line in stream:
            f = line.rstrip().split("\t")
            if len(f) < 12:
                raise ValueError("truncated PAF row")
            query, strand, chrom = f[0], f[4], f[5]
            size, qs, qe, total, start, end, mq = map(int, (f[1], f[2], f[3], f[6], f[7], f[8], f[11]))
            if (size != lengths.get(query) or not 0 <= qs < qe <= size
                    or strand not in ("+", "-") or not 0 <= start < end <= total
                    or targets.setdefault(chrom, total) != total):
                raise ValueError(f"inconsistent PAF coordinates for {query}")
            if "tp:A:S" in f[12:] or not 20 <= mq < 255:
                continue
            cg = next((tag[5:] for tag in f[12:] if tag.startswith("cg:Z:")), "")
            if not re.fullmatch(r"(?:[1-9]\d*[=XID])+", cg):
                raise ValueError(f"{query} requires minimap2 -c --eqx PAF")
            ops = tuple((int(n), op) for n, op in re.findall(r"(\d+)([=XID])", cg))
            if (sum(n for n, op in ops if op != "I") != end - start
                    or sum(n for n, op in ops if op != "D") != qe - qs):
                raise ValueError(f"CIGAR length mismatch for {query}")
            grouped[query].append(Hit(chrom, start, end, total, strand, qs, qe, ops))
    return grouped, targets


def read_cds(bed, circular, targets):
    features = defaultdict(list)
    spans = {}
    for line in bed.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        chrom, lo, hi, name = line.split("\t")[:4]
        a, b = int(lo), int(hi)
        if not name or not 0 <= a < b <= targets.get(chrom, b):
            raise ValueError(f"invalid CDS {name}")
        features[name].append((chrom, a, b))
        spans[chrom] = max(spans.get(chrom, 0), b)
    if not features:
        raise ValueError("empty CDS annotation")
    for name, parts in features.items():
        if len(parts) == 1:
            continue
        parts.sort()
        chrom, start, end = parts[0]
        # No PAF target length is available for an entirely missed replicon.
        # Its expressed CDSs must still count towards the denominator.
        if (len(parts) != 2 or chrom not in circular or start != 0
                or parts[1][0] != chrom or end > parts[1][1]
                or (chrom in targets and parts[1][2] != targets[chrom])):
            raise ValueError(f"unsupported multi-part CDS {name}")
    return features, spans


def eligible(features, spans, depth):
    # Two bit values distinguish all-read and unique-read coverage. Missing
    # positions in a depth file contribute zero, including untranslated gaps.
    coverage = {c: bytearray(n) for c, n in spans.items()}
    last = defaultdict(int)
    with depth.open() as stream:
        for line in stream:
            chrom, pos, all_n, unique_n = line.split()
            pos, all_n, unique_n = int(pos), int(all_n), int(unique_n)
            if pos <= last[chrom] or not 0 <= unique_n <= all_n:
                raise ValueError(f"invalid or unordered depth at {chrom} {pos}")
            last[chrom] = pos
            if pos <= spans.get(chrom, 0):
                coverage[chrom][pos - 1] = 2 if unique_n else int(all_n > 0)
    if last and not last.keys() & spans.keys():
        raise ValueError("depth and CDS reference IDs do not overlap")
    selected = {}
    ambiguous = 0
    for name, parts in features.items():
        bases = b"".join(coverage[c][a:b] for c, a, b in parts)
        if len(bases) < 100:
            continue
        if 5 * bases.count(2) >= 4 * len(bases):
            selected[name] = len(bases)
        elif 5 * bases.count(0) <= len(bases):
            ambiguous += 1
    return selected, ambiguous


def contribution(hit, lo, hi):
    """Count aligned reference bases, matches and alignment columns in a CDS."""
    pos = hit.start
    covered = matches = columns = 0
    for n, op in hit.ops:
        if op == "I":
            if lo < pos < hi:
                columns += n
            continue
        overlap = max(0, min(pos + n, hi) - max(pos, lo))
        columns += overlap
        if op != "D":
            covered += overlap
        if op == "=":
            matches += overlap
        pos += n
    return covered, matches, columns


def score(assembly: Path, bed: Path, depth: Path, paf: Path, circular=()):
    lengths = {}
    for q, _, seq in read_fasta(assembly):
        if q in lengths:
            raise ValueError(f"duplicate transcript {q}")
        lengths[q] = len(seq)
    grouped, targets = hits(paf, lengths)
    features, spans = read_cds(bed, circular, targets)
    if targets and not targets.keys() & spans.keys():
        raise ValueError("PAF and CDS reference IDs do not overlap")
    selected, ambiguous = eligible(features, spans, depth)
    # Index features by kilobase to avoid scanning the genome for each hit.
    blocks = defaultdict(set)
    for name in selected:
        for c, a, b in features[name]:
            for i in range(a // 1000, (b - 1) // 1000 + 1):
                blocks[c, i].add(name)
    recovered, chimeras = set(), set()
    for q, alignments in grouped.items():
        chains = [(h,) for h in alignments]
        for x, y in combinations(alignments, 2):
            if x.chrom in circular and (x.touches(y) or y.touches(x)):
                chains.append((x, y))
            if (min(x.qend - x.qstart, y.qend - y.qstart) >= 200
                    and (x.qend <= y.qstart or y.qend <= x.qstart)
                    and (x.chrom != y.chrom or x.strand != y.strand)):
                chimeras.add(q)
        for chain in chains:
            candidates = {name for h in chain
                          for i in range(h.start // 1000, (h.end - 1) // 1000 + 1)
                          for name in blocks.get((h.chrom, i), ())}
            for name in candidates - recovered:
                counts = [contribution(h, a, b) for h in chain
                          for c, a, b in features[name] if a < h.end and h.start < b]
                if not counts:
                    continue
                covered, matches, columns = map(sum, zip(*counts))
                if covered * 10 >= 9 * selected[name] and matches * 100 >= 95 * columns:
                    recovered.add(name)
    return dict(records=len(lengths), eligible=len(selected), excluded_ambiguous=ambiguous,
                recovered=len(recovered), recovered_ids=sorted(recovered),
                recovery=len(recovered) / len(selected) if selected else None,
                chimera_candidates=len(chimeras), chimera_ids=sorted(chimeras),
                chimera_rate=len(chimeras) / len(lengths) if lengths else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("assembly", "bed", "depth", "paf"):
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--circular", action="append", default=[], metavar="REPLICON")
    print(json.dumps(score(**vars(parser.parse_args())), indent=2))
