#!/usr/bin/env python3
"""Prototype suffix-prefix compaction for selected component FASTA records.

This is a diagnostic post-processor, not a MinTx runtime feature.  It tests
whether the selected component FASTA still contains uniquely mergeable
suffix-prefix overlaps after the existing component selector and exact stitch
passes have run.
"""

from __future__ import annotations

import argparse
import csv
import re
from dataclasses import dataclass
from pathlib import Path


COMPONENT_RE = re.compile(r"\bcomponent_id=([^\s]+)")
FIELD_RE = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)=([^\s]+)")
UNITIG_RE = re.compile(r"MinTx_u(\d+)")


@dataclass
class FastaRecord:
    name: str
    header: str
    seq: str

    @property
    def component_id(self) -> str:
        match = COMPONENT_RE.search(self.header)
        return match.group(1) if match else ""

    def fields(self) -> dict[str, str]:
        fields: dict[str, str] = {}
        for key, value in FIELD_RE.findall(self.header):
            fields.setdefault(key, value)
        return fields

    def int_field(self, key: str) -> int:
        value = self.fields().get(key, "")
        try:
            return int(value)
        except ValueError:
            return 0

    def float_field(self, key: str) -> float:
        value = self.fields().get(key, "")
        try:
            return float(value)
        except ValueError:
            return 0.0

    def unitig_ids(self) -> set[int]:
        return {int(match) for match in UNITIG_RE.findall(self.header)}


@dataclass(frozen=True)
class OverlapCandidate:
    left: int
    right: int
    overlap: int
    matches: int


@dataclass(frozen=True)
class MergeEvent:
    iteration: int
    chain: int
    step: int
    left_name: str
    right_name: str
    overlap: int
    matches: int
    left_len: int
    right_len: int
    merged_len: int
    left_component_id: str
    right_component_id: str
    left_unitigs: int
    right_unitigs: int
    shared_unitigs: int
    left_parts: int
    right_parts: int
    left_min_bridge_support: int
    right_min_bridge_support: int
    left_bridge_edges: int
    right_bridge_edges: int
    left_graph_fill_edges: int
    right_graph_fill_edges: int
    left_mean_cov: float
    right_mean_cov: float
    left_path: str
    right_path: str


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    parser.add_argument("--merge-tsv")
    parser.add_argument("--min-overlap", type=int, default=20)
    parser.add_argument("--max-overlap", type=int, default=120)
    parser.add_argument("--min-identity", type=float, default=0.95)
    parser.add_argument("--seed-k", type=int, default=10)
    parser.add_argument("--max-prefix-hits", type=int, default=32)
    parser.add_argument("--max-iterations", type=int, default=1)
    parser.add_argument("--min-shared-unitigs", type=int, default=0)
    parser.add_argument("--require-either-bridge-support", action="store_true")
    parser.add_argument("--require-both-bridge-support", action="store_true")
    parser.add_argument("--reject-both-singleton", action="store_true")
    parser.add_argument(
        "--same-component-only",
        action="store_true",
        help="only merge records with matching non-empty component_id= headers",
    )
    args = parser.parse_args()

    records = read_fasta(Path(args.input))
    compacted, events = compact_records_with_events(
        records,
        min_overlap=args.min_overlap,
        max_overlap=args.max_overlap,
        min_identity=args.min_identity,
        seed_k=args.seed_k,
        max_prefix_hits=args.max_prefix_hits,
        max_iterations=args.max_iterations,
        same_component_only=args.same_component_only,
        min_shared_unitigs=args.min_shared_unitigs,
        require_either_bridge_support=args.require_either_bridge_support,
        require_both_bridge_support=args.require_both_bridge_support,
        reject_both_singleton=args.reject_both_singleton,
    )
    write_fasta(Path(args.output), compacted)
    if args.merge_tsv:
        write_merge_tsv(Path(args.merge_tsv), events)
    write_summary(Path(args.summary), args, records, compacted, len(events), events)
    print(args.output)
    return 0


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    name = ""
    header = ""
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append(FastaRecord(name, header, "".join(chunks)))
                header = line[1:]
                name = header.split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if name:
        records.append(FastaRecord(name, header, "".join(chunks)))
    return records


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for idx, record in enumerate(records, start=1):
            handle.write(f">Compacted_cp{idx} source={record.name} {record.header}\n")
            for start in range(0, len(record.seq), 80):
                handle.write(record.seq[start : start + 80] + "\n")


def write_summary(
    path: Path,
    args: argparse.Namespace,
    before: list[FastaRecord],
    after: list[FastaRecord],
    merges: int,
    events: list[MergeEvent] | None = None,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    events = events or []
    same_component_merges = sum(
        1
        for event in events
        if event.left_component_id
        and event.left_component_id == event.right_component_id
    )
    row = {
        "input_records": len(before),
        "input_bases": sum(len(record.seq) for record in before),
        "output_records": len(after),
        "output_bases": sum(len(record.seq) for record in after),
        "approx_overlap_compacted_records": merges,
        "same_component_merges": same_component_merges,
        "cross_or_unknown_component_merges": merges - same_component_merges,
        "min_overlap": args.min_overlap,
        "max_overlap": args.max_overlap,
        "min_identity": f"{args.min_identity:.12g}",
        "seed_k": args.seed_k,
        "max_prefix_hits": args.max_prefix_hits,
        "max_iterations": args.max_iterations,
        "same_component_only": str(args.same_component_only).lower(),
        "min_shared_unitigs": args.min_shared_unitigs,
        "require_either_bridge_support": str(
            args.require_either_bridge_support
        ).lower(),
        "require_both_bridge_support": str(args.require_both_bridge_support).lower(),
        "reject_both_singleton": str(args.reject_both_singleton).lower(),
    }
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, row.keys(), delimiter="\t")
        writer.writeheader()
        writer.writerow(row)


def write_merge_tsv(path: Path, events: list[MergeEvent]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "iteration",
        "chain",
        "step",
        "left_name",
        "right_name",
        "overlap",
        "matches",
        "identity",
        "left_len",
        "right_len",
        "merged_len",
        "left_component_id",
        "right_component_id",
        "same_component",
        "left_unitigs",
        "right_unitigs",
        "shared_unitigs",
        "left_singleton",
        "right_singleton",
        "both_singleton",
        "left_parts",
        "right_parts",
        "left_min_bridge_support",
        "right_min_bridge_support",
        "left_bridge_edges",
        "right_bridge_edges",
        "left_graph_fill_edges",
        "right_graph_fill_edges",
        "left_mean_cov",
        "right_mean_cov",
        "left_path",
        "right_path",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for event in events:
            same_component = (
                bool(event.left_component_id)
                and event.left_component_id == event.right_component_id
            )
            row = {
                "iteration": event.iteration,
                "chain": event.chain,
                "step": event.step,
                "left_name": event.left_name,
                "right_name": event.right_name,
                "overlap": event.overlap,
                "matches": event.matches,
                "identity": f"{event.matches / event.overlap:.6f}"
                if event.overlap
                else "0.000000",
                "left_len": event.left_len,
                "right_len": event.right_len,
                "merged_len": event.merged_len,
                "left_component_id": event.left_component_id,
                "right_component_id": event.right_component_id,
                "same_component": str(same_component).lower(),
                "left_unitigs": event.left_unitigs,
                "right_unitigs": event.right_unitigs,
                "shared_unitigs": event.shared_unitigs,
                "left_singleton": str(event.left_unitigs <= 1).lower(),
                "right_singleton": str(event.right_unitigs <= 1).lower(),
                "both_singleton": str(
                    event.left_unitigs <= 1 and event.right_unitigs <= 1
                ).lower(),
                "left_parts": event.left_parts,
                "right_parts": event.right_parts,
                "left_min_bridge_support": event.left_min_bridge_support,
                "right_min_bridge_support": event.right_min_bridge_support,
                "left_bridge_edges": event.left_bridge_edges,
                "right_bridge_edges": event.right_bridge_edges,
                "left_graph_fill_edges": event.left_graph_fill_edges,
                "right_graph_fill_edges": event.right_graph_fill_edges,
                "left_mean_cov": f"{event.left_mean_cov:.6g}",
                "right_mean_cov": f"{event.right_mean_cov:.6g}",
                "left_path": event.left_path,
                "right_path": event.right_path,
            }
            writer.writerow(row)


def compact_records(
    records: list[FastaRecord],
    min_overlap: int,
    max_overlap: int,
    min_identity: float,
    seed_k: int,
    max_prefix_hits: int,
    max_iterations: int,
    same_component_only: bool,
    min_shared_unitigs: int = 0,
    require_either_bridge_support: bool = False,
    require_both_bridge_support: bool = False,
    reject_both_singleton: bool = False,
) -> tuple[list[FastaRecord], int]:
    compacted, events = compact_records_with_events(
        records,
        min_overlap,
        max_overlap,
        min_identity,
        seed_k,
        max_prefix_hits,
        max_iterations,
        same_component_only,
        min_shared_unitigs,
        require_either_bridge_support,
        require_both_bridge_support,
        reject_both_singleton,
    )
    return compacted, len(events)


def compact_records_with_events(
    records: list[FastaRecord],
    min_overlap: int,
    max_overlap: int,
    min_identity: float,
    seed_k: int,
    max_prefix_hits: int,
    max_iterations: int,
    same_component_only: bool,
    min_shared_unitigs: int = 0,
    require_either_bridge_support: bool = False,
    require_both_bridge_support: bool = False,
    reject_both_singleton: bool = False,
) -> tuple[list[FastaRecord], list[MergeEvent]]:
    if (
        len(records) < 2
        or min_overlap <= 0
        or max_overlap < min_overlap
        or min_identity <= 0.0
        or seed_k <= 0
        or min_overlap < seed_k
    ):
        return records, []

    active = list(records)
    events: list[MergeEvent] = []
    iterations = 0
    while max_iterations == 0 or iterations < max_iterations:
        candidates = find_candidates(
            active,
            min_overlap,
            max_overlap,
            min_identity,
            seed_k,
            max_prefix_hits,
            same_component_only,
            min_shared_unitigs,
            require_either_bridge_support,
            require_both_bridge_support,
            reject_both_singleton,
        )
        chains = select_candidate_chains(candidates, len(active))
        if not chains:
            break
        iterations += 1

        consumed = [False] * len(active)
        chain_by_left: dict[int, tuple[int, list[OverlapCandidate]]] = {}
        for chain_idx, chain in enumerate(chains):
            if not chain:
                continue
            chain_by_left[chain[0].left] = (chain_idx, chain)
            for candidate in chain:
                consumed[candidate.left] = True
                consumed[candidate.right] = True

        produced: list[FastaRecord] = []
        used = [False] * len(active)
        actual_merges = 0
        for idx, record in enumerate(active):
            chain_entry = chain_by_left.get(idx)
            if chain_entry:
                chain_idx, chain = chain_entry
                merged = record
                used[idx] = True
                for step_idx, candidate in enumerate(chain):
                    right = active[candidate.right]
                    used[candidate.right] = True
                    events.append(
                        merge_event(
                            iterations,
                            chain_idx,
                            step_idx,
                            merged,
                            right,
                            candidate,
                        )
                    )
                    merged = merge_records(merged, right, candidate.overlap)
                    actual_merges += 1
                produced.append(merged)
            elif not consumed[idx] and not used[idx]:
                produced.append(record)
        active = produced
        if actual_merges == 0:
            break
    return active, events


def find_candidates(
    records: list[FastaRecord],
    min_overlap: int,
    max_overlap: int,
    min_identity: float,
    seed_k: int,
    max_prefix_hits: int,
    same_component_only: bool,
    min_shared_unitigs: int,
    require_either_bridge_support: bool,
    require_both_bridge_support: bool,
    reject_both_singleton: bool,
) -> list[OverlapCandidate]:
    prefix_index = prefix_seed_index(records, seed_k, max_overlap, max_prefix_hits)
    min_matches_by_overlap = [
        int((min_identity * overlap - 1e-12) + 0.999999999999)
        for overlap in range(max_overlap + 1)
    ]
    candidates: list[OverlapCandidate] = []
    for left_idx, left in enumerate(records):
        best_by_right: dict[int, OverlapCandidate] = {}
        overlap_limit = min(len(left.seq), max_overlap)
        for overlap in range(overlap_limit, min_overlap - 1, -1):
            suffix_start = len(left.seq) - overlap
            suffix = left.seq[suffix_start:]
            seed_offsets = [0]
            last_seed_offset = overlap - seed_k
            if last_seed_offset > 0:
                seed_offsets.append(last_seed_offset)
            min_matches = min_matches_by_overlap[overlap]
            for seed_offset in seed_offsets:
                seed = left.seq[suffix_start + seed_offset : suffix_start + seed_offset + seed_k]
                if not is_acgt(seed):
                    continue
                for right_idx in prefix_index.get(seed_offset, {}).get(seed, []):
                    if right_idx == left_idx or len(records[right_idx].seq) < overlap:
                        continue
                    right = records[right_idx]
                    if (
                        same_component_only
                        and (
                            not left.component_id
                            or not right.component_id
                            or left.component_id != right.component_id
                        )
                    ):
                        continue
                    if not record_pair_passes_candidate_filters(
                        left,
                        right,
                        min_shared_unitigs,
                        require_either_bridge_support,
                        require_both_bridge_support,
                        reject_both_singleton,
                    ):
                        continue
                    matches = overlap_match_count_at_least(
                        suffix, right.seq[:overlap], min_matches
                    )
                    if matches is None:
                        continue
                    candidate = OverlapCandidate(left_idx, right_idx, overlap, matches)
                    current = best_by_right.get(right_idx)
                    if current is None or candidate_key(candidate) > candidate_key(current):
                        best_by_right[right_idx] = candidate
        candidates.extend(best_by_right.values())
    return candidates


def record_pair_passes_candidate_filters(
    left: FastaRecord,
    right: FastaRecord,
    min_shared_unitigs: int,
    require_either_bridge_support: bool,
    require_both_bridge_support: bool,
    reject_both_singleton: bool,
) -> bool:
    left_unitigs = left.unitig_ids()
    right_unitigs = right.unitig_ids()
    if min_shared_unitigs > 0 and len(left_unitigs & right_unitigs) < min_shared_unitigs:
        return False
    left_bridge = left.int_field("min_bridge_support") > 0
    right_bridge = right.int_field("min_bridge_support") > 0
    if require_both_bridge_support and not (left_bridge and right_bridge):
        return False
    if require_either_bridge_support and not (left_bridge or right_bridge):
        return False
    if reject_both_singleton and len(left_unitigs) <= 1 and len(right_unitigs) <= 1:
        return False
    return True


def prefix_seed_index(
    records: list[FastaRecord],
    seed_k: int,
    max_overlap: int,
    max_prefix_hits: int,
) -> dict[int, dict[str, list[int]]]:
    max_offset = max(0, max_overlap - seed_k)
    index: dict[int, dict[str, list[int]]] = {offset: {} for offset in range(max_offset + 1)}
    for idx, record in enumerate(records):
        offset_limit = min(max_offset, max(0, len(record.seq) - seed_k))
        for offset in range(offset_limit + 1):
            seed = record.seq[offset : offset + seed_k]
            if is_acgt(seed):
                index[offset].setdefault(seed, []).append(idx)
    for offset in list(index):
        index[offset] = {
            seed: hits for seed, hits in index[offset].items() if len(hits) <= max_prefix_hits
        }
    return index


def select_candidate_chains(
    candidates: list[OverlapCandidate],
    record_count: int,
) -> list[list[OverlapCandidate]]:
    unique = unique_reciprocal_candidates(candidates, record_count)
    outgoing: list[OverlapCandidate | None] = [None] * record_count
    incoming: list[OverlapCandidate | None] = [None] * record_count
    for candidate in unique:
        outgoing[candidate.left] = candidate
        incoming[candidate.right] = candidate

    consumed = [False] * record_count
    chains: list[list[OverlapCandidate]] = []
    for start in range(record_count):
        if consumed[start] or incoming[start] is not None or outgoing[start] is None:
            continue
        chain: list[OverlapCandidate] = []
        node = start
        while outgoing[node] is not None:
            candidate = outgoing[node]
            assert candidate is not None
            if consumed[candidate.left] or consumed[candidate.right]:
                break
            chain.append(candidate)
            node = candidate.right
        if chain:
            for candidate in chain:
                consumed[candidate.left] = True
                consumed[candidate.right] = True
            chains.append(chain)

    for candidate in unique:
        if consumed[candidate.left] or consumed[candidate.right]:
            continue
        consumed[candidate.left] = True
        consumed[candidate.right] = True
        chains.append([candidate])
    return chains


def unique_reciprocal_candidates(
    candidates: list[OverlapCandidate],
    record_count: int,
) -> list[OverlapCandidate]:
    outgoing_best: list[OverlapCandidate | None] = [None] * record_count
    incoming_best: list[OverlapCandidate | None] = [None] * record_count
    outgoing_tied = [False] * record_count
    incoming_tied = [False] * record_count
    for candidate in candidates:
        update_best(outgoing_best, outgoing_tied, candidate.left, candidate)
        update_best(incoming_best, incoming_tied, candidate.right, candidate)
    unique = []
    for left_idx, candidate in enumerate(outgoing_best):
        if candidate is None or outgoing_tied[left_idx] or incoming_tied[candidate.right]:
            continue
        if incoming_best[candidate.right] == candidate:
            unique.append(candidate)
    return sorted(unique, key=lambda candidate: candidate.left)


def update_best(
    best: list[OverlapCandidate | None],
    tied: list[bool],
    idx: int,
    candidate: OverlapCandidate,
) -> None:
    current = best[idx]
    if current is None or candidate_key(candidate) > candidate_key(current):
        best[idx] = candidate
        tied[idx] = False
    elif candidate_key(candidate) == candidate_key(current):
        tied[idx] = True


def candidate_key(candidate: OverlapCandidate) -> tuple[int, int]:
    return candidate.overlap, candidate.matches


def overlap_match_count_at_least(left: str, right: str, min_matches: int) -> int | None:
    matches = 0
    length = min(len(left), len(right))
    for idx, (a, b) in enumerate(zip(left, right)):
        if a == b:
            matches += 1
        if matches + (length - idx - 1) < min_matches:
            return None
    return matches if matches >= min_matches else None


def merge_records(left: FastaRecord, right: FastaRecord, overlap: int) -> FastaRecord:
    name = f"{left.name}+{right.name}"
    header = (
        f"{left.header} compacted_with={right.name} compact_overlap={overlap} "
        f"right_header={right.header}"
    )
    seq = left.seq + right.seq[overlap:]
    return FastaRecord(name, header, seq)


def merge_event(
    iteration: int,
    chain: int,
    step: int,
    left: FastaRecord,
    right: FastaRecord,
    candidate: OverlapCandidate,
) -> MergeEvent:
    left_unitigs = left.unitig_ids()
    right_unitigs = right.unitig_ids()
    left_fields = left.fields()
    right_fields = right.fields()
    return MergeEvent(
        iteration=iteration,
        chain=chain,
        step=step,
        left_name=left.name,
        right_name=right.name,
        overlap=candidate.overlap,
        matches=candidate.matches,
        left_len=len(left.seq),
        right_len=len(right.seq),
        merged_len=len(left.seq) + len(right.seq) - candidate.overlap,
        left_component_id=left.component_id,
        right_component_id=right.component_id,
        left_unitigs=len(left_unitigs),
        right_unitigs=len(right_unitigs),
        shared_unitigs=len(left_unitigs & right_unitigs),
        left_parts=parse_int(left_fields.get("parts", "")),
        right_parts=parse_int(right_fields.get("parts", "")),
        left_min_bridge_support=parse_int(left_fields.get("min_bridge_support", "")),
        right_min_bridge_support=parse_int(right_fields.get("min_bridge_support", "")),
        left_bridge_edges=parse_int(left_fields.get("bridge_edges", "")),
        right_bridge_edges=parse_int(right_fields.get("bridge_edges", "")),
        left_graph_fill_edges=parse_int(left_fields.get("graph_fill_edges", "")),
        right_graph_fill_edges=parse_int(right_fields.get("graph_fill_edges", "")),
        left_mean_cov=parse_float(left_fields.get("mean_cov", "")),
        right_mean_cov=parse_float(right_fields.get("mean_cov", "")),
        left_path=first_field(left.header, "path"),
        right_path=first_field(right.header, "path"),
    )


def first_field(header: str, key: str) -> str:
    match = re.search(rf"\b{re.escape(key)}=([^\s]+)", header)
    return match.group(1) if match else ""


def parse_int(value: str) -> int:
    try:
        return int(value)
    except ValueError:
        return 0


def parse_float(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


def is_acgt(seq: str) -> bool:
    return all(base in "ACGT" for base in seq)


if __name__ == "__main__":
    raise SystemExit(main())
