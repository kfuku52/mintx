#!/usr/bin/env python3
"""Audit fixed MinTx groups using the full Phase 1 RNA PAF, including secondary hits.

The TSV supplies both output denominators, including records absent from the PAF.
Use only as a diagnostic. No reference-based representatives are produced.
"""

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

if __package__:
    from .one_to_one_recovery import matching_size
else:
    from one_to_one_recovery import matching_size


NOTES = [
    "Alignment evidence only. Surplus does not establish errors or distinct isoforms.",
    "Eligible hits require identity >=95% and block >=100 bp. Both strands and secondary hits count.",
    "bi90 and bi95 require >=90% and >=95% coverage of both sequences in one hit. No MAPQ filter.",
    "one_to_one counts matched outputs. The remaining outputs form the surplus.",
    "Patterns use bi90. Partial means query coverage >=90% without a bi90 hit.",
    "Partials with multiple target IDs or spans count as other_partial and skip interval tests.",
    "A single full or unambiguous partial interval must contain the partial. Equal copies count once"
    " as evidence and all additional copies count as contained.",
    "Complementary parts have no full hit on the target and cover >=90% by union after containment.",
    "Multiple matchable targets require distinct members. Unambiguous members hit one target each.",
    "Group counts can overlap. The one-per-group bound accounts for competition across groups.",
]


def valid_id(value):
    return isinstance(value, str) and value.isprintable() and value.split() == [value]


def unsigned(field):
    if not field.isascii() or not field.isdecimal():
        raise ValueError("expected an unsigned integer")
    return int(field)


def read_map(path):
    lengths, groups = {}, {}
    with path.open(encoding="utf-8") as stream:
        if stream.readline().rstrip("\n") != "transcript\trepresentative\tlength\torf_aa":
            raise ValueError(f"{path}: expected transcript, representative, length, orf_aa TSV")
        for i, line in enumerate(stream, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 4 or not all(valid_id(v) for v in fields[:2]):
                raise ValueError(f"{path}:{i}: invalid map row")
            query, rep, length, orf = fields
            if query in lengths:
                raise ValueError(f"{path}:{i}: duplicate transcript {query}")
            try:
                length, orf = unsigned(length), unsigned(orf)
            except ValueError as exc:
                raise ValueError(f"{path}:{i}: invalid length or orf_aa") from exc
            if not length or 3 * orf > length:
                raise ValueError(f"{path}:{i}: invalid length or orf_aa")
            lengths[query] = length
            groups[query] = rep
    if not groups:
        raise ValueError(f"{path}: empty map")
    for rep in groups.values():
        if groups.get(rep) != rep:
            raise ValueError(f"{path}: representative {rep} must map to itself")
    return lengths, groups


def read_evidence(path, lengths, eligible):
    """Check mandatory PAF fields before filtering. An empty PAF is valid."""
    sizes, qualified = {}, set()
    intervals = defaultdict(set)
    graphs = {90: defaultdict(set), 95: defaultdict(set)}
    with path.open(encoding="utf-8") as stream:
        for i, line in enumerate(stream, 1):
            fields = line.rstrip("\n").split("\t", 12)
            try:
                query, qlen, qs, qe, strand, target, tlen, ts, te, matches, block, mq = fields[:12]
                qlen, qs, qe, tlen, ts, te, matches, block, mq = map(
                    unsigned, (qlen, qs, qe, tlen, ts, te, matches, block, mq))
            except ValueError as exc:
                raise ValueError(f"{path}:{i}: malformed PAF row") from exc
            if lengths.get(query) != qlen:
                raise ValueError(f"{path}:{i}: unknown transcript or wrong length for {query}")
            if not (valid_id(target) and strand in ("+", "-") and qs < qe <= qlen and ts < te <= tlen
                    and block and matches <= min(block, qe - qs, te - ts) and mq <= 255):
                raise ValueError(f"{path}:{i}: invalid PAF values")
            if sizes.setdefault(target, tlen) != tlen:
                raise ValueError(f"{path}:{i}: inconsistent target length for {target}")
            if target not in eligible or block < 100 or matches / block < .95:
                continue
            qualified.add(query)
            if 10 * (qe - qs) < 9 * qlen:
                continue
            intervals[query].add((target, ts, te))
            for cutoff, graph in graphs.items():
                if 100 * (qe - qs) >= cutoff * qlen and 100 * (te - ts) >= cutoff * tlen:
                    graph[query].add(target)
    return sizes, qualified, intervals, graphs


def metrics(graph, records, eligible):
    count = matching_size(graph)
    return dict(queries=len(graph), targets=len({t for ts in graph.values() for t in ts}),
                multi_target_queries=sum(len(ts) > 1 for ts in graph.values()),
                one_to_one=count, surplus=records - count, precision=count / records,
                recall=count / eligible, f1_percent=200 * count / (records + eligible))


def group_metrics(groups, graph, reps, full_count, rep_count):
    """One edge per possible group/target pair suffices since we may use one member."""
    edges, unique = defaultdict(set), defaultdict(set)
    members = Counter()
    for query, targets in graph.items():
        rep = groups[query]
        edges[rep].update(targets)
        members[rep] += 1
        if len(targets) == 1:
            unique[rep].update(targets)
    bound = matching_size(edges)
    # With two or more hit-bearing members, a union of size >=2 guarantees
    # that two members can be assigned distinct targets.
    return dict(lost_matches=full_count - rep_count, one_per_group_upper_bound=bound,
                recoverable_by_reselection=bound - rep_count, loss_from_grouping=full_count - bound,
                groups_with_only_nonrep_hits=len(edges) - len(reps),
                groups_with_alternatives_to_rep_hits=sum(edges[g] != ts for g, ts in reps.items()),
                groups_matching_multiple_targets=sum(
                    members[g] >= 2 and len(ts) >= 2 for g, ts in edges.items()),
                groups_with_distinct_unambiguous_targets=sum(len(ts) >= 2 for ts in unique.values()))


def fragments(outputs, intervals, sizes, graph):
    """Classify query-covered partials using half-open target coordinates."""
    spans = defaultdict(list)
    multi_target = multi_interval = 0
    for query in outputs:
        hits = intervals.get(query)
        if not hits:
            continue
        if query in graph:
            # All actual bilateral intervals can witness containment.
            for target, start, end in hits:
                if 10 * (end - start) >= 9 * sizes[target]:
                    spans[target].append((start, end, True))
        elif len(hits) == 1:
            (target, start, end), = hits
            spans[target].append((start, end, False))
        elif len({t for t, _, _ in hits}) > 1:
            multi_target += 1
        else:
            multi_interval += 1

    contained = within_full = overhang = 0
    complementary = joint_targets = overlapping = 0
    for target, rows in spans.items():
        # All >=90% intervals intersect, so their outer span suffices for
        # overlap. Containment still requires one enclosing interval.
        first_full = min((s for s, _, full in rows if full), default=sizes[target])
        last_full = max((e for _, e, full in rows if full), default=0)
        right = full_right = union = parts = 0
        overlap = False
        # Longest first at equal starts. An earlier single interval ending
        # at 'right' covers any nested interval, including duplicate copies.
        for start, end, full in sorted(rows, key=lambda row: (row[0], -row[1])):
            if full:
                full_right = max(full_right, end)
                continue
            if end <= max(right, full_right):
                contained += 1
                within_full += end <= full_right
                continue
            overhang += start < last_full and end > first_full
            overlap |= start < right
            union += end - max(right, start)
            right = end
            parts += 1
        if not last_full and parts >= 2 and 10 * union >= 9 * sizes[target]:
            complementary += parts
            joint_targets += 1
            overlapping += overlap
    return dict(contained_partial=contained, complementary_partial=complementary), dict(
        partial_contained_by_full=within_full, noncontained_partial_overlapping_full=overhang,
        partial_multiple_targets=multi_target, partial_multiple_intervals_one_target=multi_interval,
        complementary_targets=joint_targets, complementary_targets_with_overlap=overlapping)


def audit(paf: Path, eligible: Path, mapping: Path) -> dict:
    ids = json.loads(eligible.read_text(encoding="utf-8"))
    if not (isinstance(ids, list) and ids and all(map(valid_id, ids)) and len(set(ids)) == len(ids)):
        raise ValueError(f"{eligible}: expected a nonempty list of unique target IDs")
    lengths, groups = read_map(mapping)
    sizes, qualified, intervals, graphs = read_evidence(paf, lengths, set(ids))
    representatives = set(groups.values())
    full, reps, tradeoff = {}, {}, {}
    for cutoff, graph in graphs.items():
        key = f"bi{cutoff}"
        selected = {q: ts for q, ts in graph.items() if q in representatives}
        full[key] = metrics(graph, len(lengths), len(ids))
        reps[key] = metrics(selected, len(representatives), len(ids))
        tradeoff[key] = group_metrics(
            groups, graph, selected, full[key]["one_to_one"], reps[key]["one_to_one"])

    for stats, outputs in ((full, set(lengths)), (reps, representatives)):
        stats.update(records=len(outputs), bases=sum(lengths[q] for q in outputs))
        bilateral = stats["bi90"]["queries"]
        covered = len(outputs.intersection(intervals))
        passing = len(outputs & qualified)
        stats["partial"] = covered - bilateral
        patterns, stats["interval_evidence"] = fragments(outputs, intervals, sizes, graphs[90])
        patterns.update(other_partial=stats["partial"] - sum(patterns.values()),
                        redundant_full=bilateral - stats["bi90"]["one_to_one"],
                        other_alignment=passing - covered,
                        no_qualifying_alignment=len(outputs) - passing)
        stats["surplus_by_pattern_bi90"] = patterns
    return dict(eligible_targets=len(ids), full=full, representatives=reps,
                groups=tradeoff, interpretation=NOTES)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("paf", "eligible", "map", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    try:
        inputs = (args.paf, args.eligible, args.map)
        if args.output.exists() and any(args.output.samefile(p) for p in inputs):
            raise ValueError("output must differ from input files")
        report = audit(*inputs)
        args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
