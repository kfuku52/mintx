"""Select localized primary PAF alignments and project short cs onto genomic sites."""

from bisect import bisect_left
from collections import Counter
from dataclasses import dataclass
import re

# Keep the existing reader imports available to callers of this module.
if __package__:
    from .diversity_io import require, reverse, text_input
    from .diversity_snps import chromosome, markers, syri_snp
else:
    from diversity_io import require, reverse, text_input
    from diversity_snps import chromosome, markers, syri_snp


@dataclass(frozen=True)
class Alignment:
    name: str
    length: int
    start: int
    end: int
    strand: str
    chrom: str
    target_length: int
    left: int
    right: int
    matches: int
    block: int
    mapq: int
    primary: bool
    cs: str

    def localized(self):
        # 255 denotes unavailable MAPQ.
        return (30 <= self.mapq < 255 and 100 * self.matches >= 98 * self.block and
                100 * (self.end - self.start) >= 95 * self.length)


def alignments(path, primary=None):
    with text_input(path) as stream:
        for i, line in enumerate(stream, 1):
            if not line.strip():
                continue
            label = f"{path}:{i}"
            f = line.rstrip("\r\n").split("\t")
            require(len(f) >= 12, f"{label}: short PAF row")
            # Explicit no-hit records also identify a query in the original FASTA.
            name = f[0]
            require(name and re.fullmatch("[0-9]+", f[1]), f"{label}: invalid PAF query")
            length = int(f[1])
            if primary is not None:
                require(name in primary and len(primary[name]) == length,
                        f"{label}: query ID or length mismatch: {name}")
            if f[4] == "*" and f[5] == "*":  # minimap2 --paf-no-hit
                continue
            types = [v for v in f[12:] if v.startswith("tp:")]
            cs = [v[5:] for v in f[12:] if v.startswith("cs:Z:")]
            require(len(types) == 1 and types[0] in ("tp:A:P", "tp:A:S", "tp:A:I", "tp:A:i")
                    and len(cs) <= 1, f"{label}: invalid or missing PAF tags")
            try:
                a = Alignment(name, length, *map(int, f[2:4]), f[4], chromosome(f[5]),
                              *map(int, f[6:12]), types[0] == "tp:A:P", cs[0] if cs else "")
            except ValueError as exc:
                raise ValueError(f"{label}: bad PAF number") from exc
            require(a.strand in ("+", "-") and a.chrom
                    and 0 <= a.start < a.end <= a.length
                    and 0 <= a.left < a.right <= a.target_length
                    and 0 <= a.matches <= a.block and a.block > 0 and 0 <= a.mapq <= 255,
                    f"{label}: invalid PAF fields")
            yield a


def select(path, primary, positions, stats):
    """Count first to exclude split primaries regardless of file order or quality."""
    hits, lengths = Counter(), {}
    stats.update(mapped_rows=0, primary_rows=0, localized=0, filtered=0)
    for a in alignments(path, primary):
        stats["mapped_rows"] += 1
        require(lengths.setdefault(a.chrom, a.target_length) == a.target_length,
                f"inconsistent reference length: {a.chrom}")
        if a.primary:
            stats["primary_rows"] += 1
            hits[a.name] += 1
    stats.update(primary_queries=len(hits), split_queries=sum(n > 1 for n in hits.values()))
    if primary is not None:
        stats.update(fasta_records=len(primary), without_primary=len(primary) - len(hits))
    for chrom, length in lengths.items():
        sites = positions.get(chrom)
        require(not sites or sites[-1] < length, f"SNP past end of reference {chrom}")
    require(not lengths or not positions or lengths.keys() & positions.keys(),
            "PAF and marker reference names do not intersect")
    for a in alignments(path, primary):
        if a.primary and hits[a.name] == 1:
            if a.localized():
                stats["localized"] += 1
                yield a
            else:
                stats["filtered"] += 1


CS = re.compile(r":[1-9][0-9]*|\*[acgtn]{2}|[+-][acgtn]+|~[acgtn]{2}[1-9][0-9]*[acgtn]{2}", re.I)


def project(a, positions, alleles, primary=None, changed=None):
    """Yield (reference position, two possible bases, original and changed base).

    cs runs in forward target order. Minus query offsets count from the right
    of the entire FASTA record, including unaligned query sequence.
    """
    forward = a.strand == "+"
    old = primary[a.name] if primary is not None else None
    new = changed[a.name] if changed is not None else None
    if not forward and old is not None:
        old, new = reverse(old), reverse(new)
    q = a.start if forward else a.length - a.end
    t, offset = a.left, 0
    while offset < len(a.cs):
        cs_match = CS.match(a.cs, offset)
        require(cs_match, f"{a.name}: invalid short cs at {offset}")
        offset = cs_match.end()
        op_text = cs_match[0].upper()
        cs_op = op_text[0]
        if cs_op == "+":
            require(old is None or old[q:q+len(op_text)-1] == op_text[1:],
                    f"{a.name}: inserted bases disagree with FASTA")
            q += len(op_text) - 1
        elif cs_op == "-":
            t += len(op_text) - 1
        elif cs_op == "~":
            t += int(op_text[3:-2])
        else:
            n = int(op_text[1:]) if cs_op == ":" else 1
            require(q + n <= a.length, f"{a.name}: cs past query")
            if cs_op == "*":
                require(old is None or old[q] == op_text[2], f"{a.name}: substitution disagrees with FASTA")
            for k in range(bisect_left(positions, t), bisect_left(positions, t + n)):
                pos = positions[k]
                pair = alleles[pos]
                j = q + pos - t
                if cs_op == "*":
                    require(op_text[1] == pair[0], f"{a.chrom}:{pos+1}: reference mismatch")
                call = pair[0] if cs_op == ":" else op_text[2]
                require(old is None or old[j] == call, f"{a.name}: FASTA disagrees with cs at {j}")
                yield pos, pair, call, None if new is None else new[j]
            t += n
            q += n
    require(t == a.right and q == (a.end if forward else a.length - a.start),
            f"{a.name}: missing or inconsistent --cs=short")
