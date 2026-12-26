"""Exploratory expressed CDS spans on RefSeq RNA targets, independent of selection."""
from collections import Counter, defaultdict
import gzip
import re

from v3_swissprot_swap import code, digest, EVIDENCE, prior, read, require, save, sha, table

ev = prior.worker.ev
pro = prior.worker.pro


def project(exons, parts, strand, genome, rna, genetic_code):
    """Return a half-open RNA interval, or one exclusion reason."""
    if not exons or not parts or strand not in ("+", "-"):
        return "missing_parts"
    exons = sorted(exons)
    if (any(not 0 <= a < b <= len(genome) for a, b in exons)
            or any(b > c for (_, b), (c, _) in zip(exons, exons[1:]))):
        return "invalid_exons"
    seq = "".join(genome[a:b] for a, b in exons)
    if strand == "-":
        seq = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    if seq != rna:
        return "rna_mismatch"
    intervals = []
    for lo, hi, phase in parts:
        offset = 0
        for a, b in exons:
            if a <= lo < hi <= b:
                start, end = offset+lo-a, offset+hi-a
                if strand == "-":
                    start, end = len(seq)-end, len(seq)-start
                intervals.append((start, end, phase))
                break
            offset += b-a
        else:
            return "outside_exon"
    intervals.sort()
    left = right = intervals[0][0]
    for a, b, phase in intervals:
        if a != right or phase != str((left-a) % 3):
            return "gap_overlap_or_phase"
        right = b
    dna = rna[left:right]
    stops = {"TGA"} if genetic_code == 6 else {"TGA", "TAG", "TAA"}
    if len(dna) < 100:
        return "under_100"
    if (len(dna) % 3 or set(dna) - set("ACGT") or not dna.startswith("ATG")
            or dna[-3:] not in stops or any(dna[i:i+3] in stops for i in range(3, len(dna)-3, 3))):
        return "invalid_cds"
    return left, right


def annotations(path, eligible):
    transcripts, exons, cds = defaultdict(list), defaultdict(list), defaultdict(list)
    loci, excluded, partial_rna = defaultdict(set), set(), set()
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, _, kind, lo, hi, _, strand, phase, text = line.rstrip().split("\t")
            if kind not in ("mRNA", "exon", "CDS"):
                continue
            attrs = dict(pair.split("=", 1) for pair in text.split(";") if pair)
            if kind == "mRNA":
                tx = attrs.get("transcript_id")
                if tx not in eligible:
                    continue
                parent = attrs["ID"]
                transcripts[tx].append((parent, attrs.get("Parent", ""), chrom, strand))
            else:
                parent = attrs.get("Parent", "")
                if kind == "exon":
                    exons[parent].append((int(lo)-1, int(hi)))
                else:
                    cds[parent].append((int(lo)-1, int(hi), phase, attrs["ID"]))
            loci[parent].add((chrom, strand))
            # Missing RNA ends need not truncate the CDS. Check the CDS
            # feature's own bounds and require a complete sequence in project.
            if attrs.get("partial") == "true":
                (excluded if kind == "CDS" else partial_rna).add(parent)
            if {"exception", "transl_except"} & attrs.keys():
                excluded.add(parent)
    return transcripts, exons, cds, loci, excluded, partial_rna


def targets(dest, run):
    info = prior.p.PANEL[run]
    ref = read(prior.plan.ROOT/prior.plan.REFERENCES)["samples"][info["position"]-1]
    paths = ("genomic.fna.gz", "genomic.gff.gz", "rna.fna.gz")
    hashes = {k: sha(dest/k) for k in paths}
    require(ref["run"] == run and info["accession"] == ref["reference"]["assembly"]
            and all(v == ref["reference"]["inputs"][k]["sha256"] for k, v in hashes.items())
            and digest(ref["annotation"]) == info["index_sha256"], "wrong reference inputs")
    rna = {k: s for k, _, s in ev.read_fasta(dest/"rna.fna.gz")}
    quant = table(dest/"quant.sf")
    ann = ref["annotation"]
    require(ann["total_rna"] == ann["nuclear"] == len(rna) == len(quant)
            and {r["Name"]: int(r["Length"]) for r in quant} == {k: len(s) for k, s in rna.items()},
            "expected all nuclear RNAs with matched lengths")
    eligible = ev.read_expressed_transcripts(dest/"quant.sf")
    low = EVIDENCE/"v3_low_depth_2026-12-22.tsv"
    require({int(row["eligible"]) for row in table(low) if row["run"] == run and row["eligible"]}
            == {len(eligible)}, "low-depth denominator")
    genome = {k: s for k, _, s in ev.read_fasta(dest/"genomic.fna.gz")}
    transcripts, exons, cds, loci, excluded, partial_rna = annotations(dest/"genomic.gff.gz", eligible)
    accepted, reasons = {}, Counter()
    for tx in sorted(eligible):
        if len(transcripts[tx]) != 1:
            reasons["no_unique_mrna"] += 1
            continue
        parent, gene, chrom, strand = transcripts[tx][0]
        if (not gene or "," in gene or parent in excluded or chrom in ann["non_nuclear"]
                or len(loci[parent]) != 1 or len({part[3] for part in cds[parent]}) != 1):
            reasons["partial_exception_or_ambiguous"] += 1
            continue
        result = project(exons[parent], [part[:3] for part in cds[parent]], strand,
                         genome[chrom], rna[tx], code(run))
        if isinstance(result, str):
            reasons[result] += 1
            continue
        a, b = result
        accepted[tx] = dict(gene=gene, start=a, end=b, length=len(rna[tx]), partial_rna=parent in partial_rna,
                            sequence_sha256=prior.plan.digest(rna[tx][a:b].encode()))
    require(accepted and len(eligible) == len(accepted)+reasons.total(), "CDS denominator")
    save(dest/"eligible.json", sorted(eligible))
    save(dest/"spans.json", accepted)
    meta = dict(accession=info["accession"], references=hashes, quant_sha256=sha(dest/"quant.sf"),
                low_depth_sha256=sha(low), eligible_sha256=sha(dest/"eligible.json"),
                spans_sha256=sha(dest/"spans.json"), exclusions=dict(reasons),
                eligible=len(eligible), targets=len(accepted),
                accepted_with_partial_rna=sum(v["partial_rna"] for v in accepted.values()),
                genes=len({v["gene"] for v in accepted.values()}),
                sequences=len({v["sequence_sha256"] for v in accepted.values()}))
    return eligible, accepted, meta


def witnesses(paf, spans, lengths):
    """Allow secondary RNA hits. Each record can witness each span at most once."""
    found = defaultdict(set)
    with paf.open() as stream:
        for line in stream:
            f = line.rstrip().split("\t")
            tx, name = f[0], f[5]
            if name not in spans:
                continue
            span = spans[name]
            qlen, qs, qe, n, start, end = (int(f[i]) for i in (1, 2, 3, 6, 7, 8))
            cigar, = [s[5:] for s in f[12:] if s.startswith("cg:Z:")]
            require(qlen == lengths[tx] and 0 <= qs < qe <= qlen and f[4] in ("+", "-")
                    and n == span["length"] and 0 <= start < end <= n
                    and re.fullmatch(r"(?:[1-9]\d*[=XID])+", cigar), "invalid RNA alignment")
            ops = tuple((int(m), op) for m, op in re.findall(r"(\d+)([=XID])", cigar))
            require(sum(m for m, op in ops if op != "I") == end-start
                    and sum(m for m, op in ops if op != "D") == qe-qs, "CIGAR length")
            hit = pro.Hit(name, start, end, n, f[4], qs, qe, ops)
            a, b = span["start"], span["end"]
            covered, matches, columns = pro.contribution(hit, a, b)
            if 10*covered >= 9*(b-a) and 100*matches >= 95*columns:
                found[tx].add(name)
    return found
