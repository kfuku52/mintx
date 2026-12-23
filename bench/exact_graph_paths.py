"""Look for continuous exact reference spans on MinTx GFA links of length k."""

from __future__ import annotations

from collections import defaultdict
from itertools import pairwise
from pathlib import Path

if __package__:
    from .evaluate_real_rnaseq_assemblies import read_fasta
else:
    from evaluate_real_rnaseq_assemblies import read_fasta


_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def reverse(seq: str) -> str:
    return seq.translate(_COMPLEMENT)[::-1]


def _extend(seqs, links, node, offset, tail, k):
    """Longest exact prefix of tail starting at a position in an oriented segment."""
    best = 0
    stack = [(node, offset, 0)]
    seen = set()
    while stack:
        node, offset, matched = stack.pop()
        state = (node, offset, matched)
        if state in seen:
            continue
        seen.add(state)
        text = seqs[node]
        size = min(len(tail) - matched, len(text) - offset)
        if not text.startswith(tail[matched:matched + size], offset):
            size = next(i for i in range(size) if text[offset + i] != tail[matched + i])
        matched += size
        best = max(best, matched)
        if matched == len(tail):
            break
        if offset + size == len(text):
            stack.extend((other, k, matched) for other in links.get(node, ()))
    return best


def _anchors(refs: dict[str, str], seqs: dict[int, str], k: int):
    # Any 90% span of >=100 bases includes the central k+1 bases for v3 k <= 31.
    # With k bases of overlap, these k+1 bases must fit in one of the segments.
    width = k + 1
    anchors = defaultdict(list)
    for name, ref in refs.items():
        if len(ref) < 100:
            continue
        mid = (len(ref) - width) // 2
        for text, pos in ((ref, mid), (reverse(ref), len(ref) - width - mid)):
            anchors[text[pos:pos + width]].append((name, text, pos))
    for node, segment in seqs.items():
        if node < 0:
            continue
        for start in range(len(segment) - k):
            for name, text, pos in anchors.get(segment[start:start + width], ()):
                yield name, (node, start, text, pos)


def _spans(seqs, links, k, anchor):
    node, start, text, pos = anchor
    width = k + 1
    need = max(100, (9 * len(text) + 9) // 10)
    right = _extend(seqs, links, node, start + width, text[pos + width:], k)
    if pos + width + right < need:
        return False
    left = _extend(seqs, links, -node, len(seqs[node]) - start, reverse(text[:pos]), k)
    return left + width + right >= need


def _matches(refs: dict[str, str], seqs: dict[int, str], links: dict[int, list[int]], k: int):
    found = set()
    for name, anchor in _anchors(refs, seqs, k):
        if name not in found and _spans(seqs, links, k, anchor):
            found.add(name)
    return found


def _read_graph(gfa: Path, k: int, only: set[int] | None = None):
    if not 15 <= k <= 31 or k % 2 == 0:
        raise ValueError("use the observed odd k (15 to 31) from the v3 report")
    seqs = {}
    links = defaultdict(list)
    with gfa.open() as handle:
        for line in handle:
            if line.startswith("S\t"):
                _, name, seq, *_ = line.split()
                node = int(name.removeprefix("u"))
                if only is not None and node not in only:
                    continue
                seqs[node], seqs[-node] = seq, reverse(seq)
            elif line.startswith("L\t"):
                _, a, x, b, y, overlap, *_ = line.split()
                if overlap != f"{k}M":
                    continue
                u = int(x + a.removeprefix("u"))
                v = int(y + b.removeprefix("u"))
                if only is not None and (abs(u) not in only or abs(v) not in only):
                    continue
                if seqs[u][-k:] != seqs[v][:k]:
                    continue
                links[u].append(v)
                links[-v].append(-u)
    return seqs, links


def graph_matches(refs: dict[str, str], gfa: Path, k: int) -> set[str]:
    """Follow exact kM links in either orientation, permitting repeated segments."""
    seqs, links = _read_graph(gfa, k)
    return _matches(refs, seqs, links, k)


def classify_absent(refs: dict[str, str], gfa: Path, k: int) -> dict[str, list[str]]:
    """Partition graph-only hits by the least change needed to spell an exact span."""
    if not refs:
        return {"used_links": [], "unused_link": [], "unused_segment": []}
    used = set()
    steps = defaultdict(set)
    with gfa.open() as handle:
        for line in handle:
            if not line.startswith("P\t"):
                continue
            _, _, walk, overlaps, *_ = line.split()
            path = [int(x[-1] + x[:-1].removeprefix("u")) for x in walk.split(",")]
            used.update(map(abs, path))
            if len(path) > 1:
                for (u, v), overlap in zip(pairwise(path), overlaps.split(","), strict=True):
                    if overlap == f"{k}M":
                        steps[u].add(v)
                        steps[-v].add(-u)
    if not used:
        raise ValueError("path usage requires MinTx GFA P records")
    # Keep only ordinary exact graph links, even when output paths include bridges.
    seqs, emitted = _read_graph(gfa, k, only=used)
    shared = {u: [v for v in vs if v in steps.get(u, ())] for u, vs in emitted.items()}
    # Try every anchor. A second occurrence may allow a more restrictive walk.
    by_link, by_segment = set(), set()
    for name, anchor in _anchors(refs, seqs, k):
        if name in by_link:
            continue
        if _spans(seqs, shared, k, anchor):
            by_link.add(name)
        elif name not in by_segment and _spans(seqs, emitted, k, anchor):
            by_segment.add(name)
    return {
        "used_links": sorted(by_link),
        "unused_link": sorted(by_segment - by_link),
        "unused_segment": sorted(refs.keys() - by_segment - by_link),
    }


def compare(
    missed: set[str], reference: Path, gfa: Path, assembly: Path, k: int, *, path_usage: bool = False
) -> dict:
    refs = {name: seq for name, _, seq in read_fasta(reference) if name in missed}
    if len(refs) != len(missed):
        raise ValueError("reference FASTA is missing low-expression targets")
    ids = graph_matches(refs, gfa, k)
    seqs = {}
    if ids:
        for i, (_, _, seq) in enumerate(read_fasta(assembly), 1):
            seqs[i], seqs[-i] = seq, reverse(seq)
    represented = _matches({name: refs[name] for name in ids}, seqs, {}, k)
    del seqs
    absent = ids - represented
    result = {
        "exact": len(ids),
        "in_output": len(represented),
        "absent_ids": sorted(absent),
    }
    if path_usage:
        result["path_usage"] = classify_absent({t: refs[t] for t in absent}, gfa, k)
    return result
