#!/usr/bin/env python3
"""Score one fixed MinTx candidate set with multiple paired-read views."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

try:
    from bench.analyze_fragment_span_diagnostics import (
        EmpiricalFragmentModel,
        automatic_bandwidth,
        candidate_sequences,
        dense_ranks,
        read_fasta,
        reverse_complement,
        truth_support,
    )
except ModuleNotFoundError:
    from analyze_fragment_span_diagnostics import (  # type: ignore[no-redef]
        EmpiricalFragmentModel,
        automatic_bandwidth,
        candidate_sequences,
        dense_ranks,
        read_fasta,
        reverse_complement,
        truth_support,
    )


@dataclass(frozen=True)
class Candidate:
    index: int
    component: str
    gene: str
    sequence: str


@dataclass(frozen=True)
class ViewResult:
    name: str
    calibration_pairs: int
    bandwidth: float
    ordered_placements: int
    mapped_pair_gene_groups: int
    scores: dict[int, float]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument(
        "--view",
        nargs=3,
        action="append",
        metavar=("NAME", "LEFT", "RIGHT"),
        required=True,
        help="paired-read view; repeat for multiple samples or insert-size libraries",
    )
    parser.add_argument("--scores-out", type=Path, required=True)
    parser.add_argument("--summary-out", type=Path, required=True)
    parser.add_argument("--truth-fasta", type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--index-step", type=int, default=16)
    parser.add_argument("--contamination", type=float, default=0.01)
    return parser


def load_candidates(path: Path) -> list[Candidate]:
    candidates = []
    for name, metadata, sequence in read_fasta(path):
        if "candidate_index" not in metadata:
            raise ValueError(f"candidate FASTA record {name} lacks candidate_index")
        gene = metadata.get("candidate_gene", "none")
        component = name.split("_g", 1)[0]
        candidates.append(
            Candidate(int(metadata["candidate_index"]), component, gene, sequence)
        )
    candidates.sort(key=lambda candidate: candidate.index)
    if [candidate.index for candidate in candidates] != list(range(len(candidates))):
        raise ValueError("candidate indices must be unique and contiguous from zero")
    return candidates


def open_text(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fastx(path: Path) -> Iterator[str]:
    with open_text(path) as handle:
        first = handle.readline()
        if not first:
            return
        if first.startswith("@"):
            while first:
                sequence = handle.readline().strip().upper()
                plus = handle.readline()
                quality = handle.readline()
                if not plus.startswith("+") or not quality:
                    raise ValueError(f"truncated FASTQ: {path}")
                yield sequence
                first = handle.readline()
        elif first.startswith(">"):
            parts: list[str] = []
            for raw in handle:
                line = raw.strip()
                if line.startswith(">"):
                    yield "".join(parts).upper()
                    parts = []
                else:
                    parts.append(line)
            yield "".join(parts).upper()
        else:
            raise ValueError(f"unrecognized FASTA/FASTQ: {path}")


def candidate_index(
    candidates: list[Candidate], k: int, step: int
) -> dict[str, list[tuple[int, int]]]:
    index: defaultdict[str, list[tuple[int, int]]] = defaultdict(list)
    for candidate in candidates:
        for position in range(0, len(candidate.sequence) - k + 1, max(step, 1)):
            marker = candidate.sequence[position : position + k]
            if set(marker) <= {"A", "C", "G", "T"}:
                index[marker].append((candidate.index, position))
    return dict(index)


def exact_mappings(
    sequence: str,
    candidates: list[Candidate],
    index: dict[str, list[tuple[int, int]]],
    k: int,
) -> list[tuple[int, int]]:
    mappings = set()
    for read_position in range(len(sequence) - k + 1):
        marker = sequence[read_position : read_position + k]
        for candidate, marker_position in index.get(marker, ()):
            if marker_position < read_position:
                continue
            start = marker_position - read_position
            end = start + len(sequence)
            if candidates[candidate].sequence[start:end] == sequence:
                mappings.add((candidate, start))
    return sorted(mappings)


def ordered_placements(
    upstream: list[tuple[int, int]],
    downstream: list[tuple[int, int]],
    downstream_read_length: int,
) -> list[tuple[int, int]]:
    upstream_by_candidate: defaultdict[int, list[int]] = defaultdict(list)
    downstream_by_candidate: defaultdict[int, list[int]] = defaultdict(list)
    for candidate, start in upstream:
        upstream_by_candidate[candidate].append(start)
    for candidate, start in downstream:
        downstream_by_candidate[candidate].append(start)
    placements = []
    for candidate in upstream_by_candidate.keys() & downstream_by_candidate.keys():
        for upstream_start in upstream_by_candidate[candidate]:
            for downstream_start in downstream_by_candidate[candidate]:
                if downstream_start > upstream_start:
                    placements.append(
                        (
                            candidate,
                            downstream_start + downstream_read_length - upstream_start,
                        )
                    )
    return placements


def score_view(
    name: str,
    left_path: Path,
    right_path: Path,
    candidates: list[Candidate],
    index: dict[str, list[tuple[int, int]]],
    k: int,
    contamination: float,
) -> ViewResult:
    placements: list[tuple[int, int]] = []
    calibration_lengths: list[int] = []
    mapped_groups = 0
    pairs = 0
    for left, right in zip(read_fastx(left_path), read_fastx(right_path), strict=True):
        pairs += 1
        pair_placements = ordered_placements(
            exact_mappings(left, candidates, index, k),
            exact_mappings(reverse_complement(right), candidates, index, k),
            len(right),
        )
        pair_placements.extend(
            ordered_placements(
                exact_mappings(right, candidates, index, k),
                exact_mappings(reverse_complement(left), candidates, index, k),
                len(left),
            )
        )
        by_gene: defaultdict[str, list[tuple[int, int]]] = defaultdict(list)
        for placement in pair_placements:
            gene = candidates[placement[0]].gene
            if gene != "none":
                by_gene[gene].append(placement)
        for gene_placements in by_gene.values():
            mapped_groups += 1
            placements.extend(gene_placements)
            if len(gene_placements) == 1:
                calibration_lengths.append(gene_placements[0][1])
    if pairs == 0:
        raise ValueError(f"view {name} contains no synchronized pairs")
    if len(calibration_lengths) < 2:
        raise ValueError(f"view {name} has fewer than two calibration placements")
    bandwidth = automatic_bandwidth(calibration_lengths)
    model = EmpiricalFragmentModel(
        lengths=tuple(calibration_lengths),
        bandwidth=bandwidth,
        contamination=contamination,
        uniform_max=max((length for _, length in placements), default=1),
    )
    scores: defaultdict[int, float] = defaultdict(float)
    density_cache = {}
    for candidate, fragment_length in placements:
        density = density_cache.setdefault(
            fragment_length, model.probability(fragment_length)
        )
        effective_positions = max(
            len(candidates[candidate].sequence) - fragment_length + 1, 1
        )
        scores[candidate] += density / effective_positions
    return ViewResult(
        name=name,
        calibration_pairs=len(calibration_lengths),
        bandwidth=bandwidth,
        ordered_placements=len(placements),
        mapped_pair_gene_groups=mapped_groups,
        scores=dict(scores),
    )


def normalized_scores(
    result: ViewResult, candidates: list[Candidate]
) -> dict[int, float]:
    totals: defaultdict[tuple[str, str], float] = defaultdict(float)
    for candidate in candidates:
        totals[(candidate.component, candidate.gene)] += result.scores.get(
            candidate.index, 0.0
        )
    return {
        candidate.index: (
            result.scores.get(candidate.index, 0.0)
            / totals[(candidate.component, candidate.gene)]
            if totals[(candidate.component, candidate.gene)] > 0
            else 0.0
        )
        for candidate in candidates
    }


def evaluate_truth(
    candidates: list[Candidate],
    single_ranks: dict[int, int],
    multi_ranks: dict[int, int],
    truth_path: Path,
) -> dict[str, int]:
    truths = [sequence for _, _, sequence in read_fasta(truth_path)]
    support = {
        candidate.index: any(truth_support(candidate.sequence, truths))
        for candidate in candidates
    }
    by_gene: defaultdict[tuple[str, str], list[Candidate]] = defaultdict(list)
    for candidate in candidates:
        by_gene[(candidate.component, candidate.gene)].append(candidate)
    evaluated = single_top1 = multi_top1 = improved = worsened = 0
    for gene_candidates in by_gene.values():
        supported = [candidate for candidate in gene_candidates if support[candidate.index]]
        if not supported:
            continue
        evaluated += 1
        single_good = any(single_ranks.get(candidate.index) == 1 for candidate in supported)
        multi_good = any(multi_ranks.get(candidate.index) == 1 for candidate in supported)
        single_top1 += int(single_good)
        multi_top1 += int(multi_good)
        improved += int(multi_good and not single_good)
        worsened += int(single_good and not multi_good)
    return {
        "truth_evaluated_gene_groups": evaluated,
        "single_view_truth_supported_top1_gene_groups": single_top1,
        "multi_view_truth_supported_top1_gene_groups": multi_top1,
        "multi_view_truth_top1_improved_gene_groups": improved,
        "multi_view_truth_top1_worsened_gene_groups": worsened,
    }


def ranks_by_gene(
    scores: dict[int, float], candidates: list[Candidate]
) -> dict[int, int]:
    by_gene: defaultdict[tuple[str, str], dict[int, float]] = defaultdict(dict)
    for candidate in candidates:
        score = scores.get(candidate.index, 0.0)
        if score > 0:
            by_gene[(candidate.component, candidate.gene)][candidate.index] = score
    return {
        candidate: rank
        for gene_scores in by_gene.values()
        for candidate, rank in dense_ranks(gene_scores).items()
    }


def main() -> None:
    args = build_parser().parse_args()
    if args.k <= 0 or args.index_step <= 0:
        raise ValueError("k and index step must be positive")
    candidates = load_candidates(args.candidates)
    index = candidate_index(candidates, args.k, args.index_step)
    results = [
        score_view(
            name,
            Path(left),
            Path(right),
            candidates,
            index,
            args.k,
            args.contamination,
        )
        for name, left, right in args.view
    ]
    normalized = [normalized_scores(result, candidates) for result in results]
    aggregate = {
        candidate.index: sum(view[candidate.index] for view in normalized)
        / len(normalized)
        for candidate in candidates
    }
    single_ranks = ranks_by_gene(normalized[0], candidates)
    aggregate_ranks = ranks_by_gene(aggregate, candidates)

    args.scores_out.parent.mkdir(parents=True, exist_ok=True)
    fields = ["component", "gene", "candidate_index", "candidate_length"]
    for result in results:
        fields.extend([f"{result.name}_score", f"{result.name}_normalized_score"])
    fields.extend(["single_view_rank", "multi_view_score", "multi_view_rank"])
    with args.scores_out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for candidate in candidates:
            row: dict[str, object] = {
                "component": candidate.component,
                "gene": candidate.gene,
                "candidate_index": candidate.index,
                "candidate_length": len(candidate.sequence),
                "single_view_rank": single_ranks.get(candidate.index, ""),
                "multi_view_score": f"{aggregate[candidate.index]:.12g}",
                "multi_view_rank": aggregate_ranks.get(candidate.index, ""),
            }
            for result, view in zip(results, normalized, strict=True):
                row[f"{result.name}_score"] = f"{result.scores.get(candidate.index, 0.0):.12g}"
                row[f"{result.name}_normalized_score"] = f"{view[candidate.index]:.12g}"
            writer.writerow(row)

    summary: dict[str, int | float | str] = {
        "candidate_count": len(candidates),
        "view_count": len(results),
    }
    for result in results:
        summary[f"{result.name}_calibration_pairs"] = result.calibration_pairs
        summary[f"{result.name}_bandwidth"] = result.bandwidth
        summary[f"{result.name}_ordered_placements"] = result.ordered_placements
        summary[f"{result.name}_mapped_pair_gene_groups"] = result.mapped_pair_gene_groups
    if args.truth_fasta:
        summary.update(
            evaluate_truth(candidates, single_ranks, aggregate_ranks, args.truth_fasta)
        )
    args.summary_out.parent.mkdir(parents=True, exist_ok=True)
    with args.summary_out.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        writer.writerows(summary.items())


if __name__ == "__main__":
    main()
