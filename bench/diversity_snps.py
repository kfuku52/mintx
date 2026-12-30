"""Read parental substitutions from SyRI or four-column marker tables."""

from collections import defaultdict
import re
from typing import NamedTuple

if __package__:
    from .diversity_io import require, text_input
else:
    from diversity_io import require, text_input


def chromosome(name):
    # Restrict aliasing to the five nuclear chromosomes.
    return name[-1] if re.fullmatch("(?i)chr[1-5]", name) else name


class SNP(NamedTuple):
    chrom: str
    pos: str  # one-based text, converted to an offset when indexing
    ref: str
    alt: str
    block: str | None


POSITION = re.compile(r"0*[1-9][0-9]*")
BASE = re.compile(r"[ACGTacgt]")
IDENTIFIER = re.compile(r"([A-Z]+)[0-9]+")
REGIONS = {"SYN", "INV", "TRANS", "INVTR", "DUP", "INVDP"}
BLOCKS = REGIONS | {region + "AL" for region in REGIONS}
EVENTS = BLOCKS | {"SNP", "INS", "DEL", "HDR", "TDM", "CPG", "CPL", "NOTAL"}


def _name(value):
    return value not in (".", "-") and value.isprintable() and re.fullmatch(r"\S+", value)


def _snp(label, chrom, pos, ref, alt, block=None):
    require(_name(chrom) and POSITION.fullmatch(pos)
            and BASE.fullmatch(ref) and BASE.fullmatch(alt) and ref.upper() != alt.upper(),
            f"{label}: invalid parental SNP")
    return SNP(chrom, pos, ref.upper(), alt.upper(), block)


def syri_snp(line, label):
    """Recognize a complete event declaration before excluding non-SNPs."""
    text = line.rstrip("\r\n")
    # Tabs define columns, including empty ones. Space-only exports may use
    # runs of separators between fields, never to pad a tab-delimited value.
    fields = text.split("\t") if "\t" in text else re.split(" +", text)
    require(len(fields) in (11, 12), f"{label}: expected 11 or 12 SyRI fields")
    chrom, pos, end, ref, alt, query, start_q, end_q, event, block, kind = fields[:11]
    identity = IDENTIFIER.fullmatch(event)
    require(kind in EVENTS and identity and identity[1] == kind,
            f"{label}: invalid or inconsistent SyRI event ID and type")
    if kind != "SNP":
        return None

    parent = IDENTIFIER.fullmatch(block)
    require(parent and parent[1] in BLOCKS and _name(query),
            f"{label}: invalid SyRI SNP query or parent")
    require(len(fields) == 11 or fields[11] == "-", f"{label}: invalid SyRI SNP annotation")
    require(pos == end and start_q == end_q and POSITION.fullmatch(start_q),
            f"{label}: SNP must span one base in each genome")
    return _snp(label, chrom, pos, ref, alt, block)


def _tsv_snp(line, label, first):
    fields = line.rstrip("\r\n").split("\t")
    require(len(fields) == 4, f"{label}: expected four tab-separated fields")
    if first:
        chrom, pos, ref, alt = (field.lower() for field in fields)
        if (chrom in ("chr", "chrom", "chromosome") and pos in ("pos", "position")
                and (ref, alt) in (("ref", "alt"), ("a", "b"))):
            return None
    return _snp(label, *fields)


def markers(path, syri=False):
    """Index eligible, unique zero-based positions and report all exclusions."""
    alleles = defaultdict(dict)
    duplicate, conflict = set(), set()
    counts = dict(snp_rows=0, nonsyntenic=0, duplicate_rows=0)
    first = True
    with text_input(path) as stream:
        for i, line in enumerate(stream, 1):
            if not line.strip() or line.startswith("#"):
                continue
            label = f"{path}:{i}"
            snp = syri_snp(line, label) if syri else _tsv_snp(line, label, first)
            first = False
            if snp is None:
                continue
            try:
                pos = int(snp.pos) - 1
            except ValueError as exc:
                raise ValueError(f"{label}: invalid SNP position") from exc
            counts["snp_rows"] += 1
            if snp.block is not None and not snp.block.startswith("SYN"):
                counts["nonsyntenic"] += 1
                continue
            chrom = chromosome(snp.chrom)
            table = alleles[chrom]
            pair = snp.ref + snp.alt
            if pos in table:
                duplicate.add((chrom, pos))
                counts["duplicate_rows"] += 1
                if table[pos] != pair:
                    conflict.add((chrom, pos))
            else:
                table[pos] = pair
    require(counts["snp_rows"], f"{path}: no SNP rows")
    for chrom, pos in duplicate:
        del alleles[chrom][pos]
    positions = {chrom: sorted(sites) for chrom, sites in alleles.items()}
    counts.update(unique_sites=sum(map(len, positions.values())), duplicate_positions=len(duplicate),
                  conflicting_positions=len(conflict),
                  duplicate_examples=[f"{c}:{i+1}" for c, i in sorted(duplicate)[:10]])
    return positions, dict(alleles), counts
