#!/usr/bin/env python3
"""Compare proteins for all pairs of full hits within each native MinTx D marker.

Diagnostic only. Marker and reference evidence never enter representative or coding selection.
With --paf and --eligible, recovery_bounds reports one-to-one bi90 matches before
collapse and after merging identical nonempty proteins globally. It also gives
upper bounds for within-group collapse by containment (contain), or containment
plus >=95% LCS coverage of the shorter or longer protein (shorter, longer).
Subtract each upper bound from matches to get the minimum proven loss.
"""

import argparse
import json
import re
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

if __package__:
    from . import representative_audit
    from .one_to_one_recovery import matching_size
else:
    import representative_audit
    from one_to_one_recovery import matching_size


MAP_HEADER = "transcript\trepresentative\tlength\torf_aa"
MARKER_HEADER = "marker_id\tfull_status\tfull_hit_ids\tfull_coverage\tfull_score\testimator"
# genetic_code.rs lists codons in TCAG order, third base changing fastest.
STANDARD = dict(zip(map("".join, product("TCAG", repeat=3)),
                    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
                    strict=True))
CODES = {1: STANDARD, 6: dict(STANDARD, TAA="Q", TAG="Q")}
COMPLEMENT = str.maketrans("ACGT", "TGCA")
MIN_AA = 100


def longest_orf(sequence, genetic_code):
    """Match representatives.rs cds(Both, Atg). Omit the terminal stop from the protein."""
    table = CODES[genetic_code]
    dna = sequence.upper().replace("U", "T")
    best, best_key = "", (0, 0, 0)
    for reverse, strand in enumerate((dna, dna.translate(COMPLEMENT)[::-1])):
        for frame in range(3):
            protein = []
            for i in range(frame, len(strand) - 2, 3):
                codon = strand[i:i + 3]
                aa = table.get(codon)
                if aa == "*" and len(protein) >= MIN_AA:
                    # Longest, then forward, then earliest start on this strand.
                    start = i - 3 * len(protein)
                    key = len(protein), -reverse, -start
                    if key > best_key:
                        best, best_key = "".join(protein), key
                if aa is None or aa == "*":
                    protein.clear()
                elif protein or codon == "ATG":
                    protein.append(aa)
    return best


def lcs_length(a, b):
    """Longest common subsequence. Set bits mark increases along one LCS DP row."""
    masks = {}
    for i, aa in enumerate(a):
        masks[aa] = masks.get(aa, 0) | (1 << i)
    row = 0
    for aa in b:
        candidates = row | masks.get(aa, 0)
        # Subtraction selects the first candidate after each previous increase.
        row = candidates & ~(candidates - ((row << 1) | 1))
    return row.bit_count()


def classify(a, b, near_length=max):
    if not a or not b:
        return "missing_orf"
    if a == b:
        return "exact"
    if a in b or b in a:
        return "contained"
    if near_length is not None and 100 * lcs_length(a, b) >= 95 * near_length(len(a), len(b)):
        return "near"
    return "other"


def rows(path, header):
    with path.open(encoding="utf-8") as stream:
        if stream.readline().rstrip("\n") != header:
            raise ValueError(f"{path}: expected TSV header {header!r}")
        for i, line in enumerate(stream, 2):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != header.count("\t") + 1 or not all(
                    s.isprintable() and s.split() == [s] for s in fields[:2]):
                raise ValueError(f"{path}:{i}: invalid TSV row")
            yield fields


def read_map(path):
    catalog = {}
    for name, rep, length, orf in rows(path, MAP_HEADER):
        if name in catalog:
            raise ValueError(f"{path}: duplicate transcript {name}")
        if not all(s.isascii() and s.isdecimal() for s in (length, orf)):
            raise ValueError(f"{path}: invalid length or orf_aa for {name}")
        length, orf = int(length), int(orf)
        if not length or (orf and (orf < MIN_AA or 3 * (orf + 1) > length)):
            raise ValueError(f"{path}: impossible length or orf_aa for {name}")
        catalog[name] = rep, length, orf
    for rep, _, _ in catalog.values():
        if rep not in catalog or catalog[rep][0] != rep:
            raise ValueError(f"{path}: representative {rep} must map to itself")
    return catalog


def fasta_records(path):
    name, parts = None, []
    with path.open(encoding="utf-8") as stream:
        for i, line in enumerate(stream, 1):
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts)
                header = line[1:].split(maxsplit=1)
                if not header:
                    raise ValueError(f"{path}:{i}: missing FASTA ID")
                name, parts = header[0], []
            elif bases := line.strip():
                if name is None or not re.fullmatch("[ACGTURYSWKMBDHVN]+", bases, re.I | re.ASCII):
                    raise ValueError(f"{path}:{i}: invalid FASTA sequence")
                parts.append(bases)
    if name is None:
        raise ValueError(f"{path}: empty FASTA")
    yield name, "".join(parts)


def read_proteins(fasta, catalog, genetic_code):
    proteins = {}
    for name, sequence in fasta_records(fasta):
        if name in proteins:
            raise ValueError(f"{fasta}: duplicate FASTA ID {name}")
        if name not in catalog:
            raise ValueError(f"{fasta}: transcript {name} absent from map")
        _, length, orf = catalog[name]
        if len(sequence) != length:
            raise ValueError(f"{fasta}: {name} length {len(sequence)}, map has {length}")
        protein = longest_orf(sequence, genetic_code)
        if len(protein) != orf:
            raise ValueError(f"{fasta}: {name} orf_aa {len(protein)}, map has {orf}")
        proteins[name] = protein
    return proteins


def duplicated_hits(markers, proteins):
    seen = set()
    for marker, status, ids, _, _, _ in rows(markers, MARKER_HEADER):
        if marker in seen:
            raise ValueError(f"{markers}: duplicate marker {marker}")
        seen.add(marker)
        if status != "D":
            continue
        hits = sorted(ids.split(";"))
        if len(hits) < 2 or len(set(hits)) != len(hits) or "" in hits:
            raise ValueError(f"{markers}: expected distinct full_hit_ids for D marker {marker}")
        for name in hits:
            if name not in proteins:
                raise ValueError(f"{markers}: {marker} hit {name} absent from FASTA")
        yield marker, hits


def protein_cliques(group, proteins, near_length):
    """First fit requires a conflict with every member, since conflicts need not be transitive."""
    cliques = []
    for name in sorted(group, key=lambda q: (-len(proteins[q]), q)):
        for clique in cliques:
            if all(classify(proteins[name], proteins[member], near_length)
                   in ("exact", "contained", "near") for member in clique):
                clique.append(name)
                break
        else:
            cliques.append([name])
    return cliques


def read_bi90(paf, eligible, catalog, proteins):
    ids = json.loads(eligible.read_text(encoding="utf-8"))
    if not (isinstance(ids, list) and ids and all(map(representative_audit.valid_id, ids))
            and len(set(ids)) == len(ids)):
        raise ValueError(f"{eligible}: expected a nonempty list of unique target IDs")
    # Validate the whole parent PAF before restricting bi90 hits to this FASTA.
    lengths = {q: length for q, (_, length, _) in catalog.items()}
    _, _, _, graphs = representative_audit.read_evidence(paf, lengths, set(ids))
    return {q: targets for q, targets in graphs[90].items() if q in proteins}


def recovery_bounds(paf, eligible, catalog, proteins):
    graph = read_bi90(paf, eligible, catalog, proteins)
    identical, groups = defaultdict(list), defaultdict(list)
    for q in graph:
        protein = proteins[q]
        identical[protein, None if protein else q].append(q)
        groups[catalog[q][0]].append(q)

    def match(parts):
        # Each part can supply one match to any target hit by one of its members.
        collapsed = {part[0]: {t for q in part for t in graph[q]} for part in parts}
        return matching_size(collapsed)

    bounds = dict(matches=matching_size(graph), identical=match(identical.values()))
    # Ignoring conflicts between cliques makes each bound optimistic.
    for rule, near_length in (("contain", None), ("shorter", min), ("longer", max)):
        bounds[rule] = match(clique for group in groups.values()
                             for clique in protein_cliques(group, proteins, near_length))
    return bounds


def audit(fasta, mapping, markers, genetic_code, paf=None, eligible=None):
    if (paf is None) != (eligible is None):
        raise ValueError("--paf and --eligible must be supplied together")
    catalog = read_map(mapping)
    proteins = read_proteins(fasta, catalog, genetic_code)
    details = {}
    counts = Counter(exact=0, contained=0, near=0, other=0, missing_orf=0)
    marker_counts = Counter(all_similar=0, has_other=0, missing_orf=0)
    same_group_pairs = 0
    for marker, hits in duplicated_hits(markers, proteins):
        pairs = []
        for a, b in combinations(hits, 2):
            kind = classify(proteins[a], proteins[b])
            same = catalog[a][0] == catalog[b][0]
            pairs.append(dict(hit_ids=[a, b], classification=kind, same_group=same))
            counts[kind] += 1
            same_group_pairs += same
        kinds = {pair["classification"] for pair in pairs}
        category = "all_similar"
        if "other" in kinds:
            category = "has_other"
        elif "missing_orf" in kinds:
            category = "missing_orf"
        marker_counts[category] += 1
        details[marker] = dict(category=category, pairs=pairs)

    report = dict(
        genetic_code=genetic_code, duplicated_markers=len(details), marker_counts=marker_counts,
        total_pairs=counts.total(), pair_counts=counts, same_group_pairs=same_group_pairs,
        markers=details, interpretation=[
            "Diagnostic only. Each unordered pair counts once per native D marker.",
            "Compare longest complete ATG ORFs >=100 aa, excluding terminal stops.",
            "Exact takes precedence over strict substring containment, then near.",
            "Near requires longest common subsequence >=95% of the longer protein."
            " This is not alignment identity.",
            "all_similar means every pair is exact, contained or near."
            " Any other pair takes precedence over missing ORFs.",
        ])
    if paf is not None:
        report["recovery_bounds"] = recovery_bounds(paf, eligible, catalog, proteins)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fasta", "map", "markers", "output"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--genetic-code", required=True, type=int, choices=CODES)
    parser.add_argument("--paf", type=Path, help="full parent RNA alignments (requires --eligible)")
    parser.add_argument("--eligible", type=Path, help="JSON list of target IDs (requires --paf)")
    args = parser.parse_args()
    try:
        inputs = args.fasta, args.map, args.markers
        evidence = args.paf, args.eligible
        if args.output.exists() and any(args.output.samefile(path)
                                        for path in inputs + evidence if path is not None):
            raise ValueError("output must differ from input files")
        report = audit(*inputs, args.genetic_code, *evidence)
        output = json.dumps(report, indent=2, sort_keys=True) + "\n"
        args.output.write_text(output, encoding="utf-8")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
