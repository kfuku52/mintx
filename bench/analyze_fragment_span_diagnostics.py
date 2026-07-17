#!/usr/bin/env python3
"""Summarize proper-mate spans and optionally evaluate post-hoc against truth."""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path


REQUIRED_COLUMNS = {
    "pair_index",
    "candidate_index",
    "component",
    "gene",
    "candidate_length",
    "orientation",
    "start_span",
    "outer_fragment_length",
    "within_current_span",
}


@dataclass(frozen=True)
class Placement:
    candidate: int
    candidate_length: int
    orientation: str
    start_span: int
    outer_fragment_length: int
    within_current_span: bool


@dataclass
class PairGroup:
    pair_index: int
    component: str
    gene: str
    candidates: dict[int, list[Placement]] = field(
        default_factory=lambda: defaultdict(list)
    )


@dataclass(frozen=True)
class EmpiricalFragmentModel:
    lengths: tuple[int, ...]
    bandwidth: float
    contamination: float
    uniform_max: int

    def probability(self, fragment_length: int) -> float:
        scale = self.bandwidth * math.sqrt(2.0 * math.pi)
        kernel = sum(
            math.exp(-0.5 * ((fragment_length - observed) / self.bandwidth) ** 2)
            for observed in self.lengths
        ) / (len(self.lengths) * scale)
        uniform = 1.0 / max(self.uniform_max, 1)
        return (1.0 - self.contamination) * kernel + self.contamination * uniform


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("diagnostics", type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--component-out", type=Path)
    parser.add_argument("--scores-out", type=Path)
    parser.add_argument(
        "--candidate-fasta",
        type=Path,
        help="candidate FASTA used only to annotate shadow scores against truth",
    )
    parser.add_argument(
        "--truth-fasta",
        type=Path,
        help="truth FASTA used only for post-hoc shadow-score evaluation",
    )
    parser.add_argument(
        "--bandwidth",
        type=float,
        default=0.0,
        help="Gaussian KDE bandwidth; zero selects a robust data-derived value",
    )
    parser.add_argument("--contamination", type=float, default=0.01)
    parser.add_argument("--current-effective-span", type=int, default=260)
    return parser


def read_groups(path: Path) -> tuple[dict[tuple[int, str, str], PairGroup], int]:
    groups: dict[tuple[int, str, str], PairGroup] = {}
    rows = 0
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = REQUIRED_COLUMNS.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"missing diagnostic columns: {', '.join(sorted(missing))}")
        for row in reader:
            rows += 1
            pair_index = int(row["pair_index"])
            component = row["component"]
            gene = row["gene"]
            key = (pair_index, component, gene)
            group = groups.setdefault(
                key,
                PairGroup(
                    pair_index=pair_index,
                    component=component,
                    gene=gene,
                ),
            )
            candidate = int(row["candidate_index"])
            group.candidates[candidate].append(
                Placement(
                    candidate=candidate,
                    candidate_length=int(row["candidate_length"]),
                    orientation=row["orientation"],
                    start_span=int(row["start_span"]),
                    outer_fragment_length=int(row["outer_fragment_length"]),
                    within_current_span=row["within_current_span"] == "1",
                )
            )
    return groups, rows


def candidate_signature(
    placements: list[Placement],
    fields: tuple[str, ...],
) -> tuple[object, ...]:
    return tuple(
        sorted(
            tuple(getattr(placement, name) for name in fields)
            for placement in placements
        )
    )


def is_informative(group: PairGroup, fields: tuple[str, ...]) -> bool:
    signatures = {
        candidate_signature(placements, fields)
        for placements in group.candidates.values()
    }
    return len(signatures) > 1


def percentile(values: list[int], fraction: float) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    position = (len(ordered) - 1) * fraction
    lower = int(position)
    upper = min(lower + 1, len(ordered) - 1)
    weight = position - lower
    return ordered[lower] * (1.0 - weight) + ordered[upper] * weight


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def calibration_fragment_lengths(groups: list[PairGroup]) -> list[int]:
    lengths = []
    for group in groups:
        if len(group.candidates) != 1:
            continue
        placements = next(iter(group.candidates.values()))
        if len(placements) == 1:
            lengths.append(placements[0].outer_fragment_length)
    return lengths


def automatic_bandwidth(lengths: list[int]) -> float:
    if len(lengths) < 2:
        return 1.0
    standard_deviation = statistics.stdev(lengths)
    interquartile_range = percentile(lengths, 0.75) - percentile(lengths, 0.25)
    robust_scale = interquartile_range / 1.34 if interquartile_range > 0 else 0.0
    scale_candidates = [value for value in (standard_deviation, robust_scale) if value > 0]
    scale = min(scale_candidates) if scale_candidates else 1.0
    return max(1.0, 0.9 * scale * len(lengths) ** -0.2)


def build_fragment_model(
    groups: list[PairGroup], bandwidth: float, contamination: float
) -> EmpiricalFragmentModel:
    if not 0.0 <= contamination < 1.0:
        raise ValueError("contamination must be in [0, 1)")
    lengths = calibration_fragment_lengths(groups)
    if len(lengths) < 2:
        raise ValueError("at least two unique candidate/placement pairs are required")
    selected_bandwidth = bandwidth if bandwidth > 0 else automatic_bandwidth(lengths)
    if selected_bandwidth <= 0:
        raise ValueError("bandwidth must be positive")
    uniform_max = max(
        placement.outer_fragment_length
        for group in groups
        for placements in group.candidates.values()
        for placement in placements
    )
    return EmpiricalFragmentModel(
        lengths=tuple(lengths),
        bandwidth=selected_bandwidth,
        contamination=contamination,
        uniform_max=uniform_max,
    )


def fragment_candidate_weight(
    placements: list[Placement], model: EmpiricalFragmentModel
) -> float:
    candidate_length = placements[0].candidate_length
    return sum(
        model.probability(placement.outer_fragment_length)
        / max(candidate_length - placement.outer_fragment_length + 1, 1)
        for placement in placements
    )


def current_candidate_weight(
    placements: list[Placement], current_effective_span: int
) -> float:
    if not any(placement.within_current_span for placement in placements):
        return 0.0
    candidate_length = placements[0].candidate_length
    return 1.0 / max(candidate_length - current_effective_span + 1, 1)


def fit_em(
    observations: list[dict[int, float]],
    max_iterations: int = 500,
    tolerance: float = 1e-10,
) -> tuple[dict[int, float], float]:
    candidates = sorted(
        {candidate for observation in observations for candidate in observation}
    )
    if not candidates or not observations:
        return {}, 0.0
    theta = {candidate: 1.0 / len(candidates) for candidate in candidates}
    for _ in range(max_iterations):
        expected = {candidate: 0.0 for candidate in candidates}
        usable = 0
        for observation in observations:
            denominator = sum(
                theta[candidate] * weight
                for candidate, weight in observation.items()
            )
            if denominator <= 0:
                continue
            usable += 1
            for candidate, weight in observation.items():
                expected[candidate] += theta[candidate] * weight / denominator
        if usable == 0:
            return {}, 0.0
        updated = {
            candidate: expected[candidate] / usable for candidate in candidates
        }
        difference = max(abs(updated[candidate] - theta[candidate]) for candidate in candidates)
        theta = updated
        if difference <= tolerance:
            break
    log_likelihood = 0.0
    for observation in observations:
        probability = sum(
            theta.get(candidate, 0.0) * weight
            for candidate, weight in observation.items()
        )
        if probability > 0:
            log_likelihood += math.log(probability)
    return theta, log_likelihood


def dense_ranks(theta: dict[int, float]) -> dict[int, int]:
    return {
        candidate: 1
        + sum(
            other_value > value + 1e-12
            for other, other_value in theta.items()
            if other != candidate
        )
        for candidate, value in theta.items()
    }


def read_fasta(path: Path) -> list[tuple[str, dict[str, str], str]]:
    records: list[tuple[str, dict[str, str], str]] = []
    name = ""
    metadata: dict[str, str] = {}
    sequence: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append((name, metadata, "".join(sequence).upper()))
                fields = line[1:].split()
                name = fields[0]
                metadata = {}
                for field in fields[1:]:
                    if "=" in field:
                        key, value = field.split("=", 1)
                        metadata[key] = value
                sequence = []
            elif name:
                sequence.append(line)
    if name:
        records.append((name, metadata, "".join(sequence).upper()))
    return records


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


def candidate_sequences(path: Path) -> dict[int, str]:
    candidates = {}
    for name, metadata, sequence in read_fasta(path):
        value = metadata.get("candidate_index")
        if value is None:
            raise ValueError(f"candidate FASTA record {name} lacks candidate_index")
        candidate = int(value)
        if candidate in candidates:
            raise ValueError(f"duplicate candidate_index in candidate FASTA: {candidate}")
        candidates[candidate] = sequence
    return candidates


def truth_support(sequence: str, truths: list[str]) -> tuple[bool, bool]:
    reverse = reverse_complement(sequence)
    contained_in_truth = any(sequence in truth or reverse in truth for truth in truths)
    contains_truth = any(
        truth in sequence or reverse_complement(truth) in sequence for truth in truths
    )
    return contained_in_truth, contains_truth


def annotate_truth_support(
    rows: list[dict[str, int | float | str]],
    candidate_fasta: Path,
    truth_fasta: Path,
) -> tuple[dict[str, int | float], list[dict[str, int | float | str]]]:
    candidates = candidate_sequences(candidate_fasta)
    truths = [sequence for _, _, sequence in read_fasta(truth_fasta)]
    if not truths:
        raise ValueError("truth FASTA contains no records")

    annotated = []
    missing_candidates = set()
    for row in rows:
        candidate = int(row["candidate_index"])
        sequence = candidates.get(candidate)
        if sequence is None:
            missing_candidates.add(candidate)
            continue
        contained_in_truth, contains_truth = truth_support(sequence, truths)
        annotated.append(
            {
                **row,
                "truth_supported": int(contained_in_truth or contains_truth),
                "contained_in_truth": int(contained_in_truth),
                "contains_truth": int(contains_truth),
            }
        )
    if missing_candidates:
        preview = ", ".join(str(value) for value in sorted(missing_candidates)[:5])
        raise ValueError(
            f"candidate FASTA lacks {len(missing_candidates)} scored indices: {preview}"
        )

    by_gene: defaultdict[tuple[str, str], list[dict[str, int | float | str]]] = (
        defaultdict(list)
    )
    for row in annotated:
        by_gene[(str(row["component"]), str(row["gene"]))].append(row)

    evaluated = 0
    improved = 0
    worsened = 0
    tied = 0
    fragment_top1 = 0
    current_top1 = 0
    fragment_reciprocal_rank = 0.0
    current_reciprocal_rank = 0.0
    direct_top1 = 0
    raw_top1 = 0
    direct_improved = 0
    direct_worsened = 0
    direct_tied = 0
    direct_reciprocal_rank = 0.0
    raw_reciprocal_rank = 0.0
    for gene_rows in by_gene.values():
        supported = [row for row in gene_rows if row["truth_supported"] == 1]
        if not supported:
            continue
        evaluated += 1
        fragment_best = min(int(row["fragment_rank"]) for row in supported)
        current_supported_ranks = [
            int(row["current_rank"])
            for row in supported
            if row["current_rank"] != ""
        ]
        current_best = min(current_supported_ranks, default=math.inf)
        fragment_top1 += int(fragment_best == 1)
        current_top1 += int(current_best == 1)
        fragment_reciprocal_rank += 1.0 / fragment_best
        current_reciprocal_rank += 0.0 if math.isinf(current_best) else 1.0 / current_best
        if fragment_best < current_best:
            improved += 1
        elif fragment_best > current_best:
            worsened += 1
        else:
            tied += 1

        direct_best = min(int(row["fragment_direct_rank"]) for row in supported)
        raw_supported_ranks = [
            int(row["current_raw_rank"])
            for row in supported
            if row["current_raw_rank"] != ""
        ]
        raw_best = min(raw_supported_ranks, default=math.inf)
        direct_top1 += int(direct_best == 1)
        raw_top1 += int(raw_best == 1)
        direct_reciprocal_rank += 1.0 / direct_best
        raw_reciprocal_rank += 0.0 if math.isinf(raw_best) else 1.0 / raw_best
        if direct_best < raw_best:
            direct_improved += 1
        elif direct_best > raw_best:
            direct_worsened += 1
        else:
            direct_tied += 1

    metrics: dict[str, int | float] = {
        "truth_evaluated_candidates": len(annotated),
        "truth_supported_candidates": sum(
            int(row["truth_supported"]) for row in annotated
        ),
        "truth_evaluated_gene_groups": evaluated,
        "fragment_model_truth_supported_top1_gene_groups": fragment_top1,
        "current_model_truth_supported_top1_gene_groups": current_top1,
        "fragment_model_truth_best_rank_improved_gene_groups": improved,
        "fragment_model_truth_best_rank_worsened_gene_groups": worsened,
        "fragment_model_truth_best_rank_tied_gene_groups": tied,
        "fragment_model_truth_mean_reciprocal_rank": ratio(
            fragment_reciprocal_rank, evaluated
        ),
        "current_model_truth_mean_reciprocal_rank": ratio(
            current_reciprocal_rank, evaluated
        ),
        "fragment_direct_truth_supported_top1_gene_groups": direct_top1,
        "current_raw_truth_supported_top1_gene_groups": raw_top1,
        "fragment_direct_truth_best_rank_improved_gene_groups": direct_improved,
        "fragment_direct_truth_best_rank_worsened_gene_groups": direct_worsened,
        "fragment_direct_truth_best_rank_tied_gene_groups": direct_tied,
        "fragment_direct_truth_mean_reciprocal_rank": ratio(
            direct_reciprocal_rank, evaluated
        ),
        "current_raw_truth_mean_reciprocal_rank": ratio(
            raw_reciprocal_rank, evaluated
        ),
    }
    return metrics, annotated


def score_fragment_model(
    groups: list[PairGroup],
    bandwidth: float,
    contamination: float,
    current_effective_span: int,
) -> tuple[dict[str, int | float], list[dict[str, int | float | str]]]:
    if current_effective_span <= 0:
        raise ValueError("current effective span must be positive")
    model = build_fragment_model(groups, bandwidth, contamination)
    groups_by_gene: defaultdict[tuple[str, str], list[PairGroup]] = defaultdict(list)
    for group in groups:
        groups_by_gene[(group.component, group.gene)].append(group)

    rows: list[dict[str, int | float | str]] = []
    fragment_pair_groups = 0
    current_pair_groups = 0
    rank_changed = 0
    newly_supported = 0
    absolute_rank_change = 0
    comparable_ranks = 0
    direct_rank_changed = 0
    direct_newly_supported = 0
    for (component, gene), gene_groups in sorted(groups_by_gene.items()):
        fragment_observations: list[dict[int, float]] = []
        current_observations: list[dict[int, float]] = []
        lengths: dict[int, int] = {}
        fragment_support: defaultdict[int, int] = defaultdict(int)
        current_support: defaultdict[int, int] = defaultdict(int)
        fragment_direct_scores: defaultdict[int, float] = defaultdict(float)
        for group in gene_groups:
            fragment_weights = {}
            current_weights = {}
            for candidate, placements in group.candidates.items():
                lengths[candidate] = placements[0].candidate_length
                fragment_weight = fragment_candidate_weight(placements, model)
                if fragment_weight > 0:
                    fragment_weights[candidate] = fragment_weight
                    fragment_support[candidate] += 1
                    fragment_direct_scores[candidate] += fragment_weight
                current_weight = current_candidate_weight(
                    placements, current_effective_span
                )
                if current_weight > 0:
                    current_weights[candidate] = current_weight
                    current_support[candidate] += 1
            if fragment_weights:
                fragment_observations.append(fragment_weights)
            if current_weights:
                current_observations.append(current_weights)
        fragment_pair_groups += len(fragment_observations)
        current_pair_groups += len(current_observations)
        fragment_theta, _ = fit_em(fragment_observations)
        current_theta, _ = fit_em(current_observations)
        fragment_ranks = dense_ranks(fragment_theta)
        current_ranks = dense_ranks(current_theta)
        fragment_direct_ranks = dense_ranks(dict(fragment_direct_scores))
        current_raw_ranks = dense_ranks(
            {
                candidate: float(count)
                for candidate, count in current_support.items()
                if count > 0
            }
        )
        for candidate in sorted(fragment_theta):
            fragment_rank = fragment_ranks[candidate]
            current_rank = current_ranks.get(candidate)
            if current_rank is None:
                newly_supported += 1
                rank_change: int | str = ""
            else:
                rank_change = current_rank - fragment_rank
                comparable_ranks += 1
                absolute_rank_change += abs(rank_change)
                rank_changed += int(rank_change != 0)
            fragment_direct_rank = fragment_direct_ranks[candidate]
            current_raw_rank = current_raw_ranks.get(candidate)
            if current_raw_rank is None:
                direct_newly_supported += 1
                direct_rank_change: int | str = ""
            else:
                direct_rank_change = current_raw_rank - fragment_direct_rank
                direct_rank_changed += int(direct_rank_change != 0)
            rows.append(
                {
                    "component": component,
                    "gene": gene,
                    "candidate_index": candidate,
                    "candidate_length": lengths[candidate],
                    "fragment_pair_groups": fragment_support[candidate],
                    "current_pair_groups": current_support[candidate],
                    "fragment_theta": fragment_theta[candidate],
                    "current_theta": current_theta.get(candidate, 0.0),
                    "fragment_rank": fragment_rank,
                    "current_rank": current_rank if current_rank is not None else "",
                    "rank_change": rank_change,
                    "fragment_direct_score": fragment_direct_scores[candidate],
                    "fragment_direct_rank": fragment_direct_rank,
                    "current_raw_rank": (
                        current_raw_rank if current_raw_rank is not None else ""
                    ),
                    "fragment_direct_rank_change": direct_rank_change,
                }
            )

    metrics: dict[str, int | float] = {
        "fragment_model_calibration_pairs": len(model.lengths),
        "fragment_model_bandwidth": model.bandwidth,
        "fragment_model_contamination": model.contamination,
        "fragment_model_gene_groups": len(groups_by_gene),
        "fragment_model_pair_groups": fragment_pair_groups,
        "current_model_pair_groups": current_pair_groups,
        "fragment_model_candidates": len(rows),
        "fragment_model_newly_supported_candidates": newly_supported,
        "fragment_model_rank_changed_candidates": rank_changed,
        "fragment_model_mean_absolute_rank_change": ratio(
            absolute_rank_change, comparable_ranks
        ),
        "fragment_direct_newly_supported_candidates": direct_newly_supported,
        "fragment_direct_rank_changed_candidates": direct_rank_changed,
    }
    return metrics, rows


def group_metrics(group: PairGroup) -> dict[str, int]:
    ambiguous = len(group.candidates) > 1
    current_candidates = {
        candidate: [
            placement for placement in placements if placement.within_current_span
        ]
        for candidate, placements in group.candidates.items()
    }
    current_candidates = {
        candidate: placements
        for candidate, placements in current_candidates.items()
        if placements
    }
    current_ambiguous = len(current_candidates) > 1
    lengths = {
        placements[0].candidate_length for placements in group.candidates.values()
    }
    return {
        "pair_groups": 1,
        "ambiguous_pair_groups": int(ambiguous),
        "current_window_pair_groups": int(bool(current_candidates)),
        "current_window_ambiguous_pair_groups": int(current_ambiguous),
        "span_informative_pair_groups": int(
            ambiguous and is_informative(group, ("outer_fragment_length",))
        ),
        "start_span_informative_pair_groups": int(
            ambiguous and is_informative(group, ("start_span",))
        ),
        "orientation_informative_pair_groups": int(
            ambiguous and is_informative(group, ("orientation",))
        ),
        "joint_informative_pair_groups": int(
            ambiguous
            and is_informative(group, ("orientation", "outer_fragment_length"))
        ),
        "same_length_span_informative_pair_groups": int(
            ambiguous
            and len(lengths) == 1
            and is_informative(group, ("outer_fragment_length",))
        ),
        "current_window_span_informative_pair_groups": int(
            current_ambiguous
            and len(
                {
                    candidate_signature(placements, ("outer_fragment_length",))
                    for placements in current_candidates.values()
                }
            )
            > 1
        ),
        "multi_placement_pair_groups": int(
            any(len(placements) > 1 for placements in group.candidates.values())
        ),
    }


def summarize(
    groups: dict[tuple[int, str, str], PairGroup],
    diagnostic_rows: int,
) -> tuple[dict[str, int | float], list[dict[str, int | float | str]]]:
    totals: defaultdict[str, int] = defaultdict(int)
    component_totals: dict[tuple[str, str], defaultdict[str, int]] = {}
    calibration_lengths: list[int] = []
    current_window_calibration_lengths: list[int] = []
    current_window_rows = 0
    for group in groups.values():
        metrics = group_metrics(group)
        for metric, value in metrics.items():
            totals[metric] += value
        component = component_totals.setdefault(
            (group.component, group.gene), defaultdict(int)
        )
        for metric, value in metrics.items():
            component[metric] += value
        if len(group.candidates) == 1:
            placements = next(iter(group.candidates.values()))
            if len(placements) == 1:
                calibration_lengths.append(placements[0].outer_fragment_length)
                if placements[0].within_current_span:
                    current_window_calibration_lengths.append(
                        placements[0].outer_fragment_length
                    )
        current_window_rows += sum(
            placement.within_current_span
            for placements in group.candidates.values()
            for placement in placements
        )

    ambiguous = totals["ambiguous_pair_groups"]
    summary: dict[str, int | float] = {
        "diagnostic_rows": diagnostic_rows,
        "current_window_diagnostic_rows": current_window_rows,
        "out_of_window_diagnostic_rows": diagnostic_rows - current_window_rows,
        "pair_groups": totals["pair_groups"],
        "ambiguous_pair_groups": ambiguous,
        "current_window_pair_groups": totals["current_window_pair_groups"],
        "current_window_ambiguous_pair_groups": totals[
            "current_window_ambiguous_pair_groups"
        ],
        "span_informative_pair_groups": totals["span_informative_pair_groups"],
        "start_span_informative_pair_groups": totals[
            "start_span_informative_pair_groups"
        ],
        "orientation_informative_pair_groups": totals[
            "orientation_informative_pair_groups"
        ],
        "joint_informative_pair_groups": totals["joint_informative_pair_groups"],
        "same_length_span_informative_pair_groups": totals[
            "same_length_span_informative_pair_groups"
        ],
        "current_window_span_informative_pair_groups": totals[
            "current_window_span_informative_pair_groups"
        ],
        "multi_placement_pair_groups": totals["multi_placement_pair_groups"],
        "span_informative_fraction_of_ambiguous": ratio(
            totals["span_informative_pair_groups"], ambiguous
        ),
        "joint_informative_fraction_of_ambiguous": ratio(
            totals["joint_informative_pair_groups"], ambiguous
        ),
        "current_window_span_informative_fraction_of_ambiguous": ratio(
            totals["current_window_span_informative_pair_groups"],
            totals["current_window_ambiguous_pair_groups"],
        ),
        "calibration_unique_placement_pairs": len(calibration_lengths),
        "current_window_calibration_unique_placement_pairs": len(
            current_window_calibration_lengths
        ),
        "fragment_length_min": min(calibration_lengths, default=0),
        "fragment_length_p05": percentile(calibration_lengths, 0.05),
        "fragment_length_median": statistics.median(calibration_lengths)
        if calibration_lengths
        else 0.0,
        "fragment_length_mean": statistics.fmean(calibration_lengths)
        if calibration_lengths
        else 0.0,
        "fragment_length_p95": percentile(calibration_lengths, 0.95),
        "fragment_length_max": max(calibration_lengths, default=0),
    }

    component_rows = []
    for (component, gene), metrics in sorted(component_totals.items()):
        component_ambiguous = metrics["ambiguous_pair_groups"]
        component_rows.append(
            {
                "component": component,
                "gene": gene,
                **dict(metrics),
                "span_informative_fraction_of_ambiguous": ratio(
                    metrics["span_informative_pair_groups"], component_ambiguous
                ),
                "joint_informative_fraction_of_ambiguous": ratio(
                    metrics["joint_informative_pair_groups"], component_ambiguous
                ),
                "current_window_span_informative_fraction_of_ambiguous": ratio(
                    metrics["current_window_span_informative_pair_groups"],
                    metrics["current_window_ambiguous_pair_groups"],
                ),
            }
        )
    return summary, component_rows


def write_summary(path: Path, summary: dict[str, int | float]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["metric", "value"])
        for metric, value in summary.items():
            writer.writerow([metric, format_value(value)])


def write_components(
    path: Path, rows: list[dict[str, int | float | str]]
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "component",
        "gene",
        "pair_groups",
        "ambiguous_pair_groups",
        "current_window_pair_groups",
        "current_window_ambiguous_pair_groups",
        "span_informative_pair_groups",
        "start_span_informative_pair_groups",
        "orientation_informative_pair_groups",
        "joint_informative_pair_groups",
        "same_length_span_informative_pair_groups",
        "current_window_span_informative_pair_groups",
        "multi_placement_pair_groups",
        "span_informative_fraction_of_ambiguous",
        "joint_informative_fraction_of_ambiguous",
        "current_window_span_informative_fraction_of_ambiguous",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({name: format_value(row.get(name, 0)) for name in fieldnames})


def write_scores(path: Path, rows: list[dict[str, int | float | str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "component",
        "gene",
        "candidate_index",
        "candidate_length",
        "fragment_pair_groups",
        "current_pair_groups",
        "fragment_theta",
        "current_theta",
        "fragment_rank",
        "current_rank",
        "rank_change",
        "fragment_direct_score",
        "fragment_direct_rank",
        "current_raw_rank",
        "fragment_direct_rank_change",
    ]
    if rows and "truth_supported" in rows[0]:
        fieldnames.extend(
            ["truth_supported", "contained_in_truth", "contains_truth"]
        )
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({name: format_value(row.get(name, "")) for name in fieldnames})


def format_value(value: object) -> object:
    if isinstance(value, float):
        return f"{value:.12g}"
    return value


def main() -> None:
    args = build_parser().parse_args()
    if bool(args.candidate_fasta) != bool(args.truth_fasta):
        raise ValueError("--candidate-fasta and --truth-fasta must be provided together")
    if args.candidate_fasta and not args.scores_out:
        raise ValueError("truth evaluation requires --scores-out")
    groups, diagnostic_rows = read_groups(args.diagnostics)
    summary, component_rows = summarize(groups, diagnostic_rows)
    score_rows = []
    if args.scores_out:
        model_summary, score_rows = score_fragment_model(
            list(groups.values()),
            args.bandwidth,
            args.contamination,
            args.current_effective_span,
        )
        summary.update(model_summary)
        if args.candidate_fasta:
            truth_summary, score_rows = annotate_truth_support(
                score_rows, args.candidate_fasta, args.truth_fasta
            )
            summary.update(truth_summary)
    write_summary(args.summary_out, summary)
    if args.component_out:
        write_components(args.component_out, component_rows)
    if args.scores_out:
        write_scores(args.scores_out, score_rows)
    print(
        "fragment-span diagnostics: "
        f"groups={summary['pair_groups']} "
        f"ambiguous={summary['ambiguous_pair_groups']} "
        f"span_informative={summary['span_informative_pair_groups']} "
        f"current_window_rows={summary['current_window_diagnostic_rows']} "
        f"out_of_window_rows={summary['out_of_window_diagnostic_rows']}"
    )


if __name__ == "__main__":
    main()
