"""Classify full or representative catalog sequences against transcript alignments."""
from collections import Counter, defaultdict
import csv
from typing import NamedTuple

if __package__:
    from . import evaluate_real_rnaseq_assemblies as ev, one_to_one_recovery as oto
    from . import phase1_plan as plan, transcript_output as output
else:
    import evaluate_real_rnaseq_assemblies as ev
    import one_to_one_recovery as oto
    import phase1_plan as plan
    import transcript_output as output

digest, require = plan.digest, plan.require


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def queries(path):
    result = {}
    for q, _, seq in ev.read_fasta(path):
        require(q not in result and seq and not set(seq) - set("ACGTN"), f"invalid query {q}")
        result[q] = seq
    require(result, "empty catalog")
    return result


def canonical(records):
    """One deterministic label per occurrence, without changing strand or collapsing copies."""
    return {f"s{digest(seq.encode())}_{i}": seq
            for seq, n in sorted(Counter(records.values()).items()) for i in range(n)}


def reference(fasta, quant):
    seqs, genes, tpm = {}, {}, {}
    for name, header, seq in ev.read_fasta(fasta):
        require(name not in seqs and seq, "bad reference ID or length")
        gene, = [word[5:] for word in header.split() if word.startswith("gene:")]
        seqs[name], genes[name] = seq, gene
    shorter = 0
    for row in rows(quant):
        name, size, value = row["Name"], int(row["Length"]), float(row["TPM"])
        require(name in seqs and name not in tpm and 0 <= value < float("inf"), "bad quantification")
        seq = seqs[name]
        require(0 < size <= len(seq) and set(seq[size:]) <= {"A"}, "inconsistent reference length")
        shorter += size < len(seq)
        tpm[name] = value
    missing = seqs.keys() - tpm.keys()
    listed = {seqs[t] for t in tpm}
    return seqs, genes, tpm, dict(cdna=len(seqs), quantified=len(tpm), shorter=shorter,
                                  missing_with_copy=sum(seqs[t] in listed for t in missing))


def split_evidence(hits, genes):
    """Substantial, mostly disjoint query spans on distinct gene labels. RNA proxy only."""
    pieces = [h for h in hits if h["qend"] - h["qstart"] >= max(100, h["qlen"] / 4)]
    for i, a in enumerate(pieces):
        for b in pieces[:i]:
            overlap = min(a["qend"], b["qend"]) - max(a["qstart"], b["qstart"])
            if (genes[a["target"]] != genes[b["target"]]
                    and 4 * overlap <= min(h["qend"] - h["qstart"] for h in (a, b))):
                return True
    return False


def signals(hits, genes, tpm):
    labels = set()
    for h in hits:
        t = h["target"]
        if 10 * (h["qend"] - h["qstart"]) >= 9 * h["qlen"]:
            if t not in tpm:
                labels.add("missing")
            elif tpm[t] < 1:
                labels.add("low" if tpm[t] else "zero")
        elif tpm.get(t, 0) >= 1 and 10 * (h["tend"] - h["tstart"]) >= 9 * h["tlen"]:
            labels.add("extension")
    if split_evidence(hits, genes):
        labels.add("split")
    return labels


COMP = str.maketrans("ACGTN", "TGCAN")
BINS = ("duplicate_bilateral", "competition", "duplicate_other", "low", "zero", "missing",
        "extension", "split", "mixed", "unresolved", "weak", "no_paf")


def partition(records, hits, matches, labels):
    """Reserve every partial and the maximum matching before counting excess copies."""
    key = {q: min(s, s.translate(COMP)[::-1]) for q, s in records.items()}
    groups = defaultdict(set)
    for q, targets in hits.graph.items():
        groups[key[q]].update(targets)
    competition = len(groups) - oto.matching_size(groups)
    counts = dict.fromkeys(BINS, 0)
    counts["competition"] = competition
    counts["duplicate_bilateral"] = len(hits.graph) - matches - competition
    covered = groups.keys() | {key[q] for q in hits.partial}
    remaining = defaultdict(set)
    for q, reasons in labels.items():
        if key[q] not in covered:
            remaining[key[q]].update(reasons)
    counts["duplicate_other"] = len(labels) - len(remaining)
    for reasons in remaining.values():
        counts[next(iter(reasons)) if len(reasons) == 1 else "mixed"] += 1
    require(min(counts.values()) >= 0 and
            sum(counts.values()) == len(records) - matches - len(hits.partial), "partition mismatch")
    return counts, len(records) - len(set(key.values()))


class Classification(NamedTuple):
    score: dict
    bins: dict
    overlay: Counter
    profiles: Counter
    edges: Counter
    alignments: Counter


def classify(records, paf, seqs, genes, tpm, genome=None):
    """Score all records. Keep evidence sets for unmapped and multiply explained queries."""
    lengths = {q: len(s) for q, s in records.items()}
    eligible = {t for t, value in tpm.items() if value >= 1}
    hits = output.collect_hits(lengths, paf, set(seqs), eligible)
    summary = oto.summarize(paf, eligible)
    matches = summary["bi90"]["one_to_one"]
    strict = summary["bi95"]["one_to_one"]
    require(matches == hits.matched(set(records)) and strict == hits.matched(set(records), stringent=True)
            and len(hits.graph) == summary["bi90"]["queries"], "scorers disagree")
    mapped, strong = defaultdict(list), defaultdict(list)
    with paf.open() as stream:
        for line in stream:
            require(line.count("\t") >= 11, "malformed PAF row")
            q, payload = line.split("\t", 1)
            mapped[q].append(payload)
    for h in ev.parse_paf(paf):
        q, t = h["query"], h["target"]
        require(t in seqs and len(seqs[t]) == h["tlen"] and 0 <= h["tstart"] < h["tend"] <= h["tlen"]
                and 0 <= h["qstart"] < h["qend"] <= h["qlen"] and 0 <= h["matches"] <= h["block"]
                and h["block"] > 0 and h["strand"] in ("+", "-"), "invalid PAF alignment")
        if h["identity"] >= .95 and h["block"] >= 100:
            strong[q].append(h)

    labels, overlay = {}, Counter()
    for q in records:
        flags = signals(strong.get(q, []), genes, tpm)
        if q in hits.graph or q in hits.partial:
            overlay["covered_also_below"] += bool(flags & {"low", "zero", "missing"})
            overlay["covered_also_split"] += "split" in flags
            continue
        overlay["rna_split"] += "split" in flags
        if genome is not None and q in genome:
            overlay["genome_split"] += 1
            overlay["both_split"] += "split" in flags
            flags.add("split")
        labels[q] = flags or {"unresolved" if q in strong else "weak" if q in mapped else "no_paf"}
        overlay.update(flags)
        overlay["below"] += bool(flags & {"low", "zero", "missing"})
        overlay["multiple"] += len(flags) > 1
    bins, copies = partition(records, hits, matches, labels)
    targets = {t for ts in hits.graph.values() for t in ts}
    score = dict(records=len(records), copies=copies, targets=len(eligible), bilateral=len(hits.graph),
                 multi_target=sum(len(ts) > 1 for ts in hits.graph.values()), hit_ids=len(targets),
                 hit_sequences=len({seqs[t] for t in targets}), matches=matches, matches95=strict,
                 partial=len(hits.partial), residual=sum(bins.values()), union90=hits.union90(set(records)),
                 short_hits=oto.matching_size({q: {t for t in ts if len(seqs[t]) < 500}
                                               for q, ts in hits.graph.items()}),
                 tpm1to5=oto.matching_size({q: {t for t in ts if tpm[t] < 5}
                                           for q, ts in hits.graph.items()}),
                 f1_pct=f"{200*matches/(len(records)+len(eligible)):.6f}")
    # Compare by oriented sequence with multiplicity. Equal copies have no privileged identities.
    edges = Counter((records[q], t) for q, ts in hits.graph.items() for t in ts)
    alignments = Counter((records[q], tuple(sorted(mapped.get(q, ())))) for q in records)
    profiles = Counter((s, tuple(sorted(labels[q])) if q in labels else
                        ("partial" if q in hits.partial else "bilateral",)) for q, s in records.items())
    return Classification(score, bins, overlay, profiles, edges, alignments)


def differences(current, base, seqs):
    targets, old = {t for _, t in current.edges}, {t for _, t in base.edges}
    sequences, previous = {seqs[t] for t in targets}, {seqs[t] for t in old}
    return dict(alignment_changes=(current.alignments-base.alignments).total(),
                profile_changes=(current.profiles-base.profiles).total(),
                edges_added=(current.edges-base.edges).total(), edges_lost=(base.edges-current.edges).total(),
                ids_added=len(targets-old), ids_lost=len(old-targets),
                sequences_added=len(sequences-previous), sequences_lost=len(previous-sequences))
