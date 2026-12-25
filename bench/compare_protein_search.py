#!/usr/bin/env python3
"""Compare transcript searches or build controls from the same Swiss-Prot FASTA used for search.

python3 bench/compare_protein_search.py compare --query runs.fa --diamond diamond.tsv --native native.tsv --output report.json [--truth truth.tsv]
python3 bench/compare_protein_search.py controls --swissprot uniprot_sprot.fasta.gz --count 150 --seed 42 --query controls.fa --truth truth.tsv

Each sampled protein gives one query per category. Only simulated controls have known labels.
"""

import argparse
import gzip
import json
import math
import random
import re
from collections import Counter, defaultdict
from decimal import Decimal, InvalidOperation
from itertools import product
from pathlib import Path
from typing import NamedTuple


FRAMES = (1, -1, 2, -2, 3, -3)
POSITIVES = ("exact", "diverged")
NEGATIVES = ("shuffled", "low_complexity")
TRUTH_HEADER = "query_id\tcategory\taccession\tframe"
ACCESSION = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*")


def fasta(path):
    opener = gzip.open if path.suffix == ".gz" else open
    header, parts = "", []
    with opener(path, "rt", encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    if not parts:
                        raise ValueError(f"{path}:{number} empty sequence for {header}")
                    yield header, "".join(parts)
                header, parts = line[1:].strip(), []
                if not header or header.startswith(">"):
                    raise ValueError(f"{path}:{number} invalid FASTA header")
            elif not header or not line.isascii() or len(line.split()) != 1:
                raise ValueError(f"{path}:{number} invalid FASTA sequence line")
            else:
                parts.append(line.upper())
    if not parts:
        raise ValueError(f"{path} missing FASTA sequence for {header!r}")
    yield header, "".join(parts)


def query_lengths(path):
    lengths = {}
    for header, sequence in fasta(path):
        query = header.split()[0]
        if query in lengths:
            raise ValueError(f"{path} duplicate query ID {query}")
        if not re.fullmatch(r"[ACGTURYSWKMBDHVN]+", sequence):
            raise ValueError(f"{path} invalid nucleotides for {query}")
        lengths[query] = len(sequence)
    return lengths


class Hit(NamedTuple):
    accession: str
    bits: Decimal
    evalue: Decimal


def score(text):
    if re.fullmatch(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", text):
        try:
            value = Decimal(text)
            if math.isfinite(value):
                return value
        except InvalidOperation:
            pass
    raise ValueError(f"invalid identity, E-value or bit score {text!r}")


def parse_hit(fields, lengths, native):
    if len(fields) != 14 or not fields[13].strip():
        raise ValueError("expected 14 columns including stitle")
    query, subject = fields[:2]
    if query not in lengths:
        raise ValueError(f"unknown query {query!r}")
    parts = subject.split("|")
    if len(parts) == 3 and parts[0] in ("sp", "tr") and re.fullmatch(r"\S+", parts[2]):
        subject = parts[1]
    if not ACCESSION.fullmatch(subject):
        raise ValueError("invalid subject ID")

    if not all(re.fullmatch(r"[0-9]+", s) for s in fields[3:10]):
        raise ValueError("invalid integer field")
    length, mismatch, gapopen, qs, qe, ss, se = map(int, fields[3:10])
    identity, evalue, bits = map(score, (fields[2], fields[10], fields[11]))
    if identity > 100 or not length or mismatch + gapopen > length:
        raise ValueError("invalid identity, length, mismatch or gap count")
    if not re.fullmatch(r"[+-]?[123]", fields[12]):
        raise ValueError("invalid query frame")
    frame = int(fields[12])
    size = lengths[query]
    if not (1 <= qs <= size and 1 <= qe <= size and 1 <= ss <= se):
        raise ValueError("coordinates out of bounds")

    # MinTx sketch emits prefix lengths and an independent best frame, even on the minus strand.
    sketch = (native and qs == ss == 1 and qe == min(size, 3 * length) and se <= length
              and identity == 100 and mismatch == gapopen == 0 and bits == length and evalue == Decimal("1e-5"))
    if not sketch:
        offset = qs - 1 if frame > 0 else size - qs
        span = abs(qe - qs) + 1
        if (qe - qs) * frame <= 0 or offset % 3 != abs(frame) - 1 or span % 3:
            raise ValueError("query coordinates inconsistent with frame")
        query_aa, subject_aa = span // 3, se - ss + 1
        gaps = 2 * length - query_aa - subject_aa
        if (max(query_aa, subject_aa) > length or not gapopen <= gaps <= length - mismatch
                or bool(gapopen) != bool(gaps)):
            raise ValueError("alignment spans inconsistent with length or gaps")
    return query, Hit(subject, bits, evalue)


def read_hits(path, lengths, *, native=False):
    best = defaultdict(dict)
    seen = set()
    with path.open(encoding="utf-8") as stream:
        for number, line in enumerate(stream, 1):
            fields = line.rstrip("\n").split("\t")
            try:
                query, hit = parse_hit(fields, lengths, native)
            except ValueError as error:
                raise ValueError(f"{path}:{number} {error}") from error
            key = (query, hit, *fields[6:10], fields[12])
            if key in seen:
                raise ValueError(f"{path}:{number} duplicate hit")
            seen.add(key)
            previous = best[query].get(hit.accession)
            if previous is None or (-hit.bits, hit.evalue) < (-previous.bits, previous.evalue):
                best[query][hit.accession] = hit
    return {q: sorted(hits.values(), key=lambda h: (-h.bits, h.accession))
            for q, hits in best.items()}


def rate(count, total):
    return {"count": count, "total": total, "rate": count / total if total else None}


def leaders(hits):
    return {h.accession for h in hits if h.bits == hits[0].bits}


def strong(hits):
    first = hits[0]
    return (first.bits >= 80 and first.evalue <= Decimal("1e-10")
            and (len(hits) == 1 or first.bits - hits[1].bits >= 10))


def accessions(hits):
    return {h.accession for h in hits}


def agreement(lengths, diamond, native):
    total = len(lengths)
    both = diamond.keys() & native.keys()
    matches = {q for q in both if diamond[q][0].accession == native[q][0].accession}
    refs = {q for q, hits in diamond.items() if strong(hits)}
    report = {
        "interpretation": "Search agreement only. DIAMOND is the comparator.",
        "ranking": ("Best bit score per accession (lowest E-value at that score), "
                    "then accession alphabetically for ties, including at rank five."),
        "queries": total,
        "diamond_hits": rate(len(diamond), total),
        "native_hits": rate(len(native), total),
        "both_hits": rate(len(both), total),
        "neither_hits": rate(total - len(diamond.keys() | native.keys()), total),
        "diamond_only": rate(len(diamond) - len(both), total),
        "native_only": rate(len(native) - len(both), total),
        "hit_recovery": rate(len(both), len(diamond)),
        "reciprocal_overlap": rate(len(both), len(native)),
        "top1_exact": rate(len(matches), len(diamond)),
        "strong_definition": "DIAMOND >=80 bits, E <=1e-10, next accession absent or >=10 bits lower",
        "strong_top1_exact": rate(len(matches & refs), len(refs)),
        "strong_hit_recovery": rate(len(both & refs), len(refs)),
        "top1_ties": {name: rate(sum(len(leaders(h)) > 1 for h in engine.values()), len(engine))
                      for name, engine in (("diamond", diamond), ("native", native))},
        "top1_set_overlap": rate(sum(bool(leaders(diamond[q]) & leaders(native[q]))
                                     for q in both), len(diamond)),
        "diamond_top1_in_native_top5": rate(sum(diamond[q][0].accession in accessions(native[q][:5])
                                               for q in both), len(diamond)),
    }
    for label, limit in (("all", None), ("top5", 5)):
        shared = [len(accessions(diamond[q][:limit]) & accessions(native[q][:limit])) for q in both]
        report[label + "_overlap"] = {
            "queries": rate(sum(n > 0 for n in shared), len(diamond)),
            "diamond_accessions": rate(sum(shared), sum(len(h[:limit]) for h in diamond.values())),
            "native_accessions": rate(sum(shared), sum(len(h[:limit]) for h in native.values())),
        }
    return report


def read_truth(path, lengths):
    truth = {}
    with path.open(encoding="utf-8") as stream:
        if next(stream, "").rstrip("\n") != TRUTH_HEADER:
            raise ValueError(f"{path} expected header {TRUTH_HEADER!r}")
        for number, line in enumerate(stream, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 4:
                raise ValueError(f"{path}:{number} expected four truth fields")
            query, category, accession, frame = fields
            if query not in lengths or query in truth:
                raise ValueError(f"{path}:{number} unknown or duplicate query {query!r}")
            if (category not in POSITIVES + NEGATIVES or not re.fullmatch(r"-?[123]", frame)
                    or (category in POSITIVES and not ACCESSION.fullmatch(accession))
                    or (category in NEGATIVES and accession != "-")):
                raise ValueError(f"{path}:{number} invalid control label, accession or frame")
            truth[query] = category, accession
    if truth.keys() != lengths.keys():
        raise ValueError(f"{path} missing truth for {len(lengths) - len(truth)} queries")
    return truth


def control_metrics(truth, hits):
    result = {}
    for category in POSITIVES + NEGATIVES:
        cases = [(hits.get(q, []), acc) for q, (kind, acc) in truth.items() if kind == category]
        if category in POSITIVES:
            result[category] = {
                label: rate(sum(acc in accessions(h[:limit]) for h, acc in cases), len(cases))
                for label, limit in (("top1", 1), ("top5", 5), ("any_rank", None))
            }
        else:
            result[category] = {"any_hit_false_positive": rate(sum(bool(h) for h, _ in cases), len(cases))}
    return result


def compare(args):
    lengths = query_lengths(args.query)
    diamond = read_hits(args.diamond, lengths)
    native = read_hits(args.native, lengths, native=True)
    report = agreement(lengths, diamond, native)
    if args.truth:
        truth = read_truth(args.truth, lengths)
        report["controls"] = {"diamond": control_metrics(truth, diamond),
                              "native": control_metrics(truth, native)}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")


# Standard genetic code in T,C,A,G order. Stop codons are never sampled.
CODONS = defaultdict(list)
for triplet, residue in zip(product("TCAG", repeat=3),
                            "FFLLSSSSYY**CC*W" "LLLLPPPPHHQQRRRR"
                            "IIIMTTTTNNKKSSRR" "VVVVAAAADDEEGGGG", strict=True):
    if residue != "*":
        CODONS[residue].append("".join(triplet))
AMINO_ACIDS = "".join(CODONS)


def sample_proteins(path, count, rng):
    frequencies = Counter()
    candidates = []
    seen = set()
    for header, protein in fasta(path):
        # Include other species and ineligible records when checking uniqueness.
        if not 100 <= len(protein) <= 400:
            continue
        frequencies[protein] += 1
        match = re.fullmatch(r"sp\|([A-Za-z0-9]+)\|[A-Za-z0-9]+_ARATH", header.split()[0])
        if not match:
            continue
        accession = match[1]
        if accession in seen:
            raise ValueError(f"{path} duplicate Swiss-Prot accession {accession}")
        seen.add(accession)
        residues = set(protein)
        if (not residues <= CODONS.keys() or len(residues) < 2
                or re.search(r"\b(fragments?|synthetic|artificial)\b", header, re.I)):
            continue
        unique = len({protein[i:i + 4] for i in range(len(protein) - 3)})
        repetitive = unique < 0.9 * (len(protein) - 3) or "repeat" in header.lower()
        candidates.append((repetitive, accession, protein))
    pool = [item for item in candidates if frequencies[item[2]] == 1]
    if len(pool) < count:
        raise ValueError(f"requested {count} proteins but only {len(pool)} eligible")
    rng.shuffle(pool)
    pool.sort(key=lambda item: item[0])  # Random order within each preference group.
    return pool[:count], frequencies


def encode(protein, rng):
    return [rng.choice(CODONS[aa]) for aa in protein]


def controls(args):
    if args.count < 1:
        raise ValueError("count must be positive")
    rng = random.Random(args.seed)
    proteins, frequencies = sample_proteins(args.swissprot, args.count, rng)
    queries, truth = [], [TRUTH_HEADER]
    for i, (_, accession, protein) in enumerate(proteins):
        exact = encode(protein, rng)
        mutated = list(protein)
        for pos in rng.sample(range(len(protein)), round(0.15 * len(protein))):
            mutated[pos] = rng.choice(AMINO_ACIDS.replace(protein[pos], ""))
        # Permute whole codons to preserve both nucleotide and peptide composition.
        order = list(range(len(protein)))
        for _ in range(20):
            rng.shuffle(order)
            if "".join(protein[j] for j in order) not in frequencies:
                break
        else:
            raise ValueError(f"could not create a distinct shuffled control for {accession}")
        shuffled = [exact[j] for j in order]
        simple = [rng.choice(("CAA", "GGT", "GCT", "ACT"))] * len(protein)
        for category, codons, offset in (("exact", exact, 0), ("diverged", encode(mutated, rng), 1),
                                         ("shuffled", shuffled, 0), ("low_complexity", simple, 2)):
            frame = FRAMES[(i + offset) % len(FRAMES)]
            dna = "AC"[:abs(frame) - 1] + "".join(codons)
            if frame < 0:
                dna = dna.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            query = f"{category}_{i + 1:06d}"
            target = accession if category in POSITIVES else "-"
            queries.append(f">{query}\n{dna}\n")
            truth.append(f"{query}\t{category}\t{target}\t{frame}")
    args.query.write_text("".join(queries), encoding="utf-8")
    args.truth.write_text("\n".join(truth) + "\n", encoding="utf-8")


def check_paths(inputs, outputs):
    for i, out in enumerate(outputs):
        for other in inputs + outputs[:i]:
            if out.resolve() == other.resolve() or (out.exists() and other.exists() and out.samefile(other)):
                raise ValueError(f"output {out} aliases {other}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    comparison = commands.add_parser("compare")
    for name in ("query", "diamond", "native", "output", "truth"):
        comparison.add_argument("--" + name, type=Path, required=name != "truth")
    generate = commands.add_parser("controls")
    for name in ("swissprot", "query", "truth"):
        generate.add_argument("--" + name, type=Path, required=True)
    generate.add_argument("--count", type=int, default=150, help="number of proteins per category")
    generate.add_argument("--seed", type=int, default=42)
    args = parser.parse_args(argv)
    try:
        if args.command == "compare":
            inputs = [args.query, args.diamond, args.native]
            if args.truth:
                inputs.append(args.truth)
            check_paths(inputs, [args.output])
            compare(args)
        else:
            check_paths([args.swissprot], [args.query, args.truth])
            controls(args)
    except (OSError, EOFError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
