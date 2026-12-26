"""Reference-free augmentation from complete, novel peptides and optional local hits."""
from collections import defaultdict
from pathlib import Path
import csv
import hashlib
import json
import math
import sys

SEARCH = ("blastp --threads 3 --block-size 0.4 --evalue 1e-5 --max-target-seqs 25 "
          "--outfmt 6 qseqid sseqid pident qcovhsp scovhsp evalue bitscore stitle").split()
INDEXED = [*SEARCH, "--algo", "1"]
MODES = ("orf", "swiss", "matched", "cross")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def cache_key(out, tools, search=SEARCH):
    return dict(query=sha(out/"query.faa"), hits=sha(out/"hits.tsv"), search=search,
                diamond=tools["diamond"], db=tools["swiss.dmnd"])


def check_cache(out, tools, search=SEARCH):
    key = cache_key(out, tools, search)
    if key != json.loads((out/"cache.json").read_bytes()):
        raise ValueError("search cache mismatch")
    return key


def support(rows, peptides, exclude=None):
    """Use one HSP. Different query sequences never compete for a subject ID."""
    best = {}
    organisms = defaultdict(set)
    for q, subject, identity, qc, sc, expect, bits, title in rows:
        pid, qc, sc, e, score = map(float, (identity, qc, sc, expect, bits))
        if (q not in peptides or not subject or not all(0 <= v <= 100 for v in (pid, qc, sc))
                or not 0 <= e <= 1e-5 or not math.isfinite(score) or score <= 0):
            raise ValueError("unexpected search result")
        if pid < 40 or qc < 80 or sc < 90:
            continue
        _, sep, label = title.partition(" OS=")
        organism = label.split(" OX=", 1)[0].strip()
        if not sep or not organism:
            raise ValueError("missing Swiss-Prot organism")
        if organism.split()[0] != exclude:
            organisms[q].add(organism)
            best[q] = max(best.get(q, ()), (min(qc, sc), pid, score))
    return best, organisms


def choose(ranks, owners, sizes, limits):
    """For each ranked peptide take its shortest witness. Pay once per whole transcript."""
    records, bases = limits
    chosen = {}
    for q in sorted(ranks, key=lambda k: (ranks[k], -int(k[1:])), reverse=True):
        if len(chosen) == records:
            break
        if any(tx in chosen for tx in owners[q]):
            continue
        tx = min(owners[q], key=sizes.__getitem__)
        if sizes[tx] <= bases:
            chosen[tx] = q
            bases -= sizes[tx]
    return chosen


def catalog(path):
    # Retain the exact original record bytes including line wrapping.
    data = path.read_bytes()
    if not data.startswith(b">") or not data.endswith(b"\n"):
        raise ValueError("bad FASTA")
    records = {}
    for entry in data.split(b">")[1:]:
        header, _, body = entry.partition(b"\n")
        name = header.split()[0].decode("ascii")
        if name in records or not body:
            raise ValueError("duplicate or empty record")
        records[name] = (len(body)-body.count(b"\n"), entry)
    return records


def select(base, out, mode, exclude=None):
    if mode not in (*MODES, "indexed") or (mode == "cross") != bool(exclude):
        raise ValueError("expected genus only for the retrospective ablation")
    full, reps = catalog(base/"full.fa"), catalog(base/"rep.fa")
    sizes = {k: v[0] for k, v in full.items()}
    if {k: v for k, v in full.items() if k in reps} != reps:
        raise ValueError("representatives differ from full")
    lengths = {}
    owners = defaultdict(list)
    with (out/"occ.tsv").open() as stream:
        for q, tx, lo, hi, strand in csv.reader(stream, delimiter="\t"):
            a, b = int(lo), int(hi)
            aa, rem = divmod(b-a, 3)
            if (tx in reps or not 0 <= a < b <= sizes[tx] or strand not in ("+", "-")
                    or rem or aa < 30 or lengths.setdefault(q, aa) != aa):
                raise ValueError("invalid dropped interval")
            owners[q].append(tx)
    limits = len(reps)//50, sum(sizes[k] for k in reps)//50
    if mode == "matched":
        swiss = json.loads((out/"swiss.json").read_bytes())
        limits = swiss["added_records"], swiss["added_bases"]
    if mode in ("swiss", "cross", "indexed"):
        tools = json.loads((out/"tools.json").read_bytes())
        check_cache(out, tools, INDEXED if mode == "indexed" else SEARCH)
        with (out/"hits.tsv").open() as stream:
            ranks, _ = support(csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE), lengths, exclude)
    else:
        ranks = lengths
    chosen = choose(ranks, owners, sizes, limits)
    with (out/(mode+".fa")).open("wb") as dest:
        for tx, (_, raw) in full.items():
            if tx in reps or tx in chosen:
                dest.write(b">")
                dest.write(raw)
    stats = dict(distinct_queries=len(lengths), short_queries=sum(n < 99 for n in lengths.values()),
                 eligible=len(ranks), eligible_short=sum(lengths[k] < 99 for k in ranks),
                 added_records=len(chosen), added_bases=sum(sizes[k] for k in chosen),
                 limits=limits, triggers=chosen)
    (out/(mode+".json")).write_text(json.dumps(stats, indent=2)+"\n")


if __name__ == "__main__":
    select(Path(sys.argv[1]), Path(sys.argv[2]), *sys.argv[3:])
