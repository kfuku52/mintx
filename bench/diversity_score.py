"""Independent assembly endpoints. Inputs are sequences and truth, never edit logs."""

from collections import Counter, deque
from dataclasses import dataclass
from itertools import combinations, pairwise

if __package__:
    from .diversity_alignment import Reference
    from .diversity_io import differences, fraction, require, reverse
else:
    from diversity_alignment import Reference
    from diversity_io import differences, fraction, require, reverse


def matching(graph):
    """Maximum cardinality via alternating paths. Return target -> query."""
    by_target, by_query = {}, {}
    for source in sorted(graph, key=lambda k: (len(graph[k]), k)):
        queue, previous = deque([source]), {}
        while queue:
            q = queue.popleft()
            for t in sorted(graph[q]):
                if t in previous:
                    continue
                previous[t] = q
                if t in by_target:
                    queue.append(by_target[t])
                    continue
                # Free endpoint. Flip every assignment on the path back.
                while t is not None:
                    q = previous[t]
                    by_target[t] = q
                    t, by_query[q] = by_query.get(q), t
                queue.clear()
                break
    return by_target


GROUPS = ("target", "low", "paralog", "isoform", "repeat")
PAIR_TYPES = ("adjacent", "local", "intermediate", "distant", "all_distant")
COUNTS = """
    output_bases output_unknown_bases chimeras ambiguous assigned reverse_records near_full
    aligned_bases unknown_bases nonallelic_errors nearest_errors
    marker_sites called_sites unknown_sites third_alleles possible_adjacent
    phase_informative mosaics consistent unresolved
    exact_records near_records phase_near_records duplicate_outputs
""".split() + [f"{kind}_{suffix}" for kind in PAIR_TYPES for suffix in ("pairs", "switches")]


def phase(reference, p, query, read_length, counts):
    seq = p.overlap(query)
    locus = reference.loci[p.locus]
    haps = locus.haplotypes
    counts.update(assigned=1, reverse_records=int(p.minus), aligned_bases=len(seq),
                  near_full=int(p.near_full(query, locus)), unknown_bases=seq.count("N"))
    columns = reference.columns[p.locus][p.start:p.stop]
    counts["nonallelic_errors"] = sum(b not in c for b, c in zip(seq, columns))
    counts["nearest_errors"] = min(differences(seq, s[p.start:p.stop]) for s in haps)
    # Each observation represents the SET of whole haplotypes that can explain it.
    possible = (1 << len(haps)) - 1
    calls = {}
    for pos in locus.sites:
        if p.start <= pos < p.stop:
            base = seq[pos-p.start]
            mask = sum(1 << i for i, h in enumerate(haps) if h[pos] == base)
            calls[pos] = mask
            if mask:
                possible &= mask
                counts["called_sites"] += 1
            else:
                counts["unknown_sites" if base == "N" else "third_alleles"] += 1
    counts["marker_sites"] = len(calls)
    counts["possible_adjacent"] = max(0, len(calls)-1)
    if counts["called_sites"] >= 2:
        counts["phase_informative"] = 1
        if not possible:
            counts["mosaics"] = 1
        elif counts["called_sites"] < len(calls):
            counts["unresolved"] = 1
        else:
            counts["consistent"] = 1
    pairs = {}
    for a, b in pairwise(calls):
        if calls[a] and calls[b]:
            error = not (calls[a] & calls[b])
            pairs[a, b] = error
            band = "local" if b-a <= 30 else "distant" if b-a >= read_length else "intermediate"
            for key in ("adjacent", band):
                counts[key + "_pairs"] += 1
                counts[key + "_switches"] += error
    for a, b in combinations(calls, 2):
        if b-a >= read_length and calls[a] and calls[b]:
            counts["all_distant_pairs"] += 1
            counts["all_distant_switches"] += not (calls[a] & calls[b])
    return pairs


def compatible(reference, query, placements):
    """Candidate edges before enforcing one-to-one assignment."""
    near, informative = set(), set()
    if "N" in query:
        return near, informative
    for p in placements:
        locus = reference.loci[p.locus]
        if not p.near_full(query, locus):
            continue
        seq = p.overlap(query)
        covered = [j for j in locus.sites if p.start <= j < p.stop]
        for i, hap in enumerate(locus.haplotypes):
            if any(seq[j-p.start] != hap[j] for j in covered):
                continue
            if 100*differences(seq, hap[p.start:p.stop]) <= 2*len(seq):
                near.add((p.locus, i))
                if len(covered) >= 2:
                    informative.add((p.locus, i))
    return near, informative


@dataclass
class Score:
    totals: dict
    records: dict
    pairs: dict
    assignments: dict


class Scorer:
    def __init__(self, loci, read_length):
        self.ref = Reference(loci)
        self.length = read_length
        self.groups = {group: {t for t in self.ref.targets if group in self.ref.loci[t[0]].groups}
                       for group in GROUPS}
        self.groups["phase"] = {t for t in self.ref.targets if len(self.ref.loci[t[0]].sites) >= 2}
        self.groups["minor"] = {t for t in self.ref.targets
                                if self.ref.loci[t[0]].frequencies[t[1]] < 0.20}

    def layout(self, records):
        return {name: self.ref.place(seq) for name, seq in records.items()}

    def score(self, records, fixed=None, placements=None):
        """Use primary coordinates for phase. Recheck recovery on each actual sequence."""
        if fixed is not None:
            require(records.keys() == fixed.keys(), "missing fixed placement")
        rows, pairs = {}, {}
        graphs = {k: {} for k in ("exact", "near", "phase_near")}
        total = Counter(dict.fromkeys(COUNTS, 0))
        seen = set()
        for name, seq in records.items():
            own = self.ref.place(seq) if placements is None else placements[name]
            plan = fixed[name] if fixed is not None else own
            p = plan.best
            counts = dict.fromkeys(COUNTS, 0)
            counts.update(output_bases=len(seq), output_unknown_bases=seq.count("N"),
                          chimeras=int(own.chimera), ambiguous=int(plan.ambiguous))
            pairs[name] = phase(self.ref, p, seq, self.length, counts) if p else {}
            exact = self.ref.exact.get(seq, set())
            near, informative = compatible(self.ref, seq, [] if own.chimera else own.candidates)
            # Exact recovery is always an edge even in a repeated region.
            if exact:
                near = exact
                informative = exact & self.groups["phase"]
            if len(near) != 1:
                informative = set()
            canonical = min(seq, reverse(seq))
            counts["duplicate_outputs"] = int(canonical in seen)
            seen.add(canonical)
            for key, targets in zip(graphs, (exact, near, informative)):
                # Count every record, but credit identical strings at most once
                # even when several reference loci tie or a terminal SNP is lost.
                if not counts["duplicate_outputs"]:
                    graphs[key][name] = targets
                counts[key + "_records"] = int(bool(targets))
            total.update(counts)
            rows[name] = dict(locus=p.locus if p else None, offset=p.offset if p else None,
                              minus=p.minus if p else None, **counts)
        assignments = {key: matching(graph) for key, graph in graphs.items()}
        n, m = len(records), len(self.ref.targets)
        stats = dict(outputs=n, targets=m, unassigned=n-total["assigned"], **total)
        for name, match in assignments.items():
            denominator = len(self.groups["phase"]) if name == "phase_near" else m
            stats[name + "_one_to_one"] = len(match)
            stats[name + "_precision"] = fraction(len(match), n)
            stats[name + "_recall"] = fraction(len(match), denominator)
            stats[name + "_f1"] = fraction(2*len(match), n + denominator)
        for name, group in self.groups.items():
            stats[name + "_targets"] = len(group)
            for key in ("exact", "near"):
                hits = len(group.intersection(assignments[key]))
                # Ordinary near matches can lack the SNPs needed to resolve phase.
                metric = f"{name}_{key}"
                if metric == "phase_near":
                    metric = "phase_eligible_near"
                stats[metric] = hits
                stats[metric + "_recall"] = fraction(hits, len(group))
        for kind in PAIR_TYPES:
            stats[kind + "_switch_rate"] = fraction(total[kind+"_switches"], total[kind+"_pairs"])
        for name, numerator, denominator in [
            ("mosaic_fraction", "mosaics", "phase_informative"),
            ("nearest_error_rate", "nearest_errors", "aligned_bases"),
            ("nonallelic_error_rate", "nonallelic_errors", "aligned_bases"),
            ("chimera_fraction", "chimeras", "outputs"),
        ]:
            stats[name] = fraction(stats[numerator], stats[denominator])
        return Score(stats, rows, pairs, assignments)


def trajectory(primary, alternate):
    """Count transitions at identical adjacent source site pairs."""
    require(primary.records.keys() == alternate.records.keys(), "unpaired assemblies")
    t = Counter(dict.fromkeys("""
        common_pairs gained_pairs lost_pairs made_concordant made_discordant
        remained_concordant remained_discordant mosaics_removed mosaics_introduced
        mosaics_lost_support mosaics_gained_support
    """.split(), 0))
    for name, a in primary.records.items():
        b = alternate.records[name]
        for field in ("locus", "offset", "minus", "output_bases", "marker_sites"):
            require(a[field] == b[field], f"changed coordinate {name} {field}")
        if a["mosaics"] > b["mosaics"]:
            t["mosaics_removed" if b["consistent"] else "mosaics_lost_support"] += 1
        if a["mosaics"] < b["mosaics"]:
            t["mosaics_introduced" if a["consistent"] else "mosaics_gained_support"] += 1
        left, right = primary.pairs[name], alternate.pairs[name]
        t["gained_pairs"] += len(right.keys() - left.keys())
        t["lost_pairs"] += len(left.keys() - right.keys())
        for pair in left.keys() & right.keys():
            t["common_pairs"] += 1
            old, new = left[pair], right[pair]
            if old == new:
                t["remained_discordant" if old else "remained_concordant"] += 1
            else:
                t["made_concordant" if old else "made_discordant"] += 1
    return dict(t)
