#!/usr/bin/env python3
"""Pair public-panel operating points against a per-dataset baseline."""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

if __package__:
    from .mintx_metrics import output_conflict
else:
    from mintx_metrics import output_conflict


DEFAULT_GROUP_COLUMNS = [
    "dataset",
    "accession",
    "scientific_name",
    "pairs_written",
    "panel_id",
    "sample_id",
    "provider",
    "division",
    "species",
    "scenario",
    "positional_bias",
    "degradation_strength",
    "seed",
    "truth",
    "left",
    "right",
]

METRICS = [
    "seconds",
    "peak_rss_bytes",
    "assembly_bases",
    "assembly_nonredundant_bases",
    "remap_overall_alignment_rate",
    "remap_per_assembly_mbase",
    "remap_per_nonredundant_mbase",
]

REPORT_FIELDS = [
    "report_adaptive_variant",
    "report_adaptive_low_depth_output",
    "report_adaptive_path_compact_preset",
    "report_adaptive_component_compact_preset",
    "report_path_mode",
    "report_path_output_mode",
    "report_path_max_output_bases_mean",
    "report_path_read_kmer_cover_candidate_limit_mean",
    "report_path_read_kmer_cover_record_penalty_mean",
    "report_path_min_bridge_support_mean",
    "report_path_min_novel_kmer_fraction_mean",
    "report_path_approx_overlap_compact_min_overlap_mean",
    "report_path_approx_overlap_compact_min_identity_mean",
    "report_path_approx_overlap_compact_seed_k_mean",
    "report_path_approx_overlap_compact_min_candidate_score_margin_mean",
    "report_path_approx_overlap_compact_require_path_compatible_below_overlap_mean",
    "report_path_approx_overlap_compact_noncompatible_min_pair_support_mean",
    "report_path_approx_overlap_compact_noncompatible_pair_support_below_overlap_mean",
    "report_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
    "report_path_approx_overlap_compact_noncompatible_min_pair_dominance_mean",
    "report_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers_mean",
    "report_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap_mean",
    "report_path_approx_overlap_compact_min_solid_junction_kmers_mean",
    "report_path_approx_overlap_compact_min_solid_junction_fraction_mean",
    "report_path_near_contained_identity_mean",
    "report_path_near_contained_max_overhang_mean",
    "report_path_near_contained_seed_k_mean",
    "report_path_near_contained_max_len_mean",
    "report_path_near_contained_filtered_records_mean",
    "report_path_graph_fill_max_coverage_ratio_mean",
    "report_adaptive_component_output_mode",
    "report_adaptive_component_max_output_bases_mean",
    "report_adaptive_component_read_kmer_cover_candidate_limit_mean",
    "report_adaptive_component_read_kmer_cover_record_penalty_mean",
    "report_adaptive_component_read_kmer_cover_repeat_component_penalty_fraction_mean",
    "report_adaptive_component_read_kmer_cover_total_weight_mean",
    "report_adaptive_component_read_kmer_cover_replacement_weight_mean",
    "report_adaptive_component_read_kmer_cover_external_pair_bonus_weight_mean",
    "report_adaptive_component_min_residual_coverage_fraction_mean",
    "report_adaptive_component_min_fit_abundance_fraction_mean",
    "report_adaptive_component_stitch_overlap_bases_mean",
    "report_adaptive_component_near_duplicate_max_diffs_mean",
    "report_adaptive_component_approx_overlap_compact_min_overlap_mean",
    "report_adaptive_component_approx_overlap_compact_max_overlap_mean",
    "report_adaptive_component_approx_overlap_compact_min_identity_mean",
    "report_adaptive_component_approx_overlap_compact_seed_k_mean",
    "report_adaptive_component_approx_overlap_compact_preselect",
    "report_adaptive_component_approx_overlap_compact_cross_component",
    "report_adaptive_component_approx_overlap_compact_cross_min_pair_support_mean",
    "report_component_path_preselect_approx_overlap_compacted_paths_mean",
    "report_component_path_preselect_approx_overlap_compact_cross_pair_rejected_candidates_mean",
    "report_component_path_approx_overlap_compact_preselect",
    "report_component_path_approx_overlap_compacted_paths_mean",
    "report_component_path_approx_overlap_compact_cross_component",
    "report_component_path_approx_overlap_compact_cross_min_pair_support_mean",
    "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates_mean",
]

PROVENANCE_FIELDS = [
    "remap_bowtie2",
    "remap_bowtie2_build",
    "remap_index_command",
    "remap_command",
]

OUTPUT_FIELDS = [
    "dataset",
    "accession",
    "scientific_name",
    "pairs_written",
    "tool_label",
    "tool",
    "tool_variant",
    "baseline_label",
    "runs",
    "ok_runs",
    "baseline_runs",
    "baseline_ok_runs",
    "remap_ge_baseline",
    "remap_density_ge_baseline",
    "faster_than_baseline",
    "lower_rss_than_baseline",
    "smaller_assembly_than_baseline",
    "all_core_win",
    "core_win_count",
    "seconds_mean",
    "baseline_seconds_mean",
    "seconds_ratio_to_baseline",
    "speedup_vs_baseline",
    "peak_rss_bytes_mean",
    "baseline_peak_rss_bytes_mean",
    "peak_rss_ratio_to_baseline",
    "rss_reduction_fraction",
    "assembly_bases_mean",
    "baseline_assembly_bases_mean",
    "assembly_bases_ratio_to_baseline",
    "assembly_nonredundant_bases_mean",
    "baseline_assembly_nonredundant_bases_mean",
    "assembly_nonredundant_bases_ratio_to_baseline",
    "remap_overall_alignment_rate_mean",
    "baseline_remap_overall_alignment_rate_mean",
    "remap_delta_vs_baseline",
    "remap_ratio_to_baseline",
    "remap_per_assembly_mbase_mean",
    "baseline_remap_per_assembly_mbase_mean",
    "remap_per_assembly_mbase_delta_vs_baseline",
    "remap_per_assembly_mbase_ratio_to_baseline",
    "remap_per_nonredundant_mbase_mean",
    "baseline_remap_per_nonredundant_mbase_mean",
    "remap_per_nonredundant_mbase_delta_vs_baseline",
    "remap_per_nonredundant_mbase_ratio_to_baseline",
    "remap_bowtie2",
    "baseline_remap_bowtie2",
    "remap_bowtie2_build",
    "baseline_remap_bowtie2_build",
    "remap_index_command",
    "baseline_remap_index_command",
    "remap_command",
    "baseline_remap_command",
    *REPORT_FIELDS,
    "source_paths",
]

EPSILON = 1e-12


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        type=Path,
        required=True,
        help="public panel TSV, summary.tsv, or summary.aggregate.tsv; may be repeated",
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--baseline-label",
        default="rnaspades",
        help="tool_label or tool value to use as the per-group baseline",
    )
    parser.add_argument(
        "--group-column",
        action="append",
        default=[],
        help="override default identity columns used to pair rows; may be repeated",
    )
    parser.add_argument(
        "--candidate-tool",
        action="append",
        default=[],
        help="only emit candidates whose tool column matches this value; may be repeated",
    )
    parser.add_argument(
        "--top-per-group",
        type=int,
        default=0,
        help=(
            "emit the best N candidates per matched group (0 keeps all). "
            "Rank by all_core_win, core_win_count, remap density delta, then remap delta "
            "(all descending, missing or nonfinite deltas last), then tool_label ascending"
        ),
    )
    parser.add_argument(
        "--include-baseline",
        action="store_true",
        help=(
            "also emit the selected baseline paired with itself once per matched group, "
            "even with no candidates. This row is excluded from --candidate-tool "
            "filtering, ranking, --top-per-group and --require-all-core-win"
        ),
    )
    parser.add_argument(
        "--require-all-core-win",
        action="store_true",
        help=(
            "return non-zero if the report emits no candidates or if any emitted "
            "candidate fails to match or beat the baseline on remap, remap density, "
            "runtime or peak RSS"
        ),
    )
    args = parser.parse_args()

    if conflict := output_conflict(args.out, args.summary):
        raise SystemExit(conflict)

    rows = collapse_duplicate_labels(read_inputs(args.summary), args.group_column)
    out_rows = summarize_pairs(
        rows,
        args.baseline_label,
        set(args.candidate_tool),
        args.include_baseline,
        args.top_per_group,
    )
    write_tsv(args.out, out_rows)
    failures = core_win_failures(out_rows) if args.require_all_core_win else []
    for message in failures:
        print(message, file=sys.stderr)
    print(args.out)
    return 1 if failures else 0


def read_inputs(paths: list[Path]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for path in paths:
        with path.open(newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                copied = dict(row)
                copied["_source_path"] = str(path)
                rows.append(copied)
    return rows


def collapse_duplicate_labels(
    rows: list[dict[str, str]], requested_group_columns: list[str]
) -> list[dict[str, str]]:
    group_columns = selected_group_columns(rows, requested_group_columns)
    grouped: dict[tuple[tuple[str, ...], str], dict[str, str]] = {}
    source_paths: dict[tuple[tuple[str, ...], str], set[str]] = {}
    ordered_keys: list[tuple[tuple[str, ...], str]] = []
    for row in rows:
        tool = row.get("tool", "")
        if not tool:
            continue
        label = tool_label(row)
        identity = tuple(row.get(column, "") for column in group_columns)
        key = (identity, label)
        if key not in grouped:
            copied = dict(row)
            copied["_identity_key"] = "\t".join(identity)
            copied["_tool_label"] = label
            grouped[key] = copied
            ordered_keys.append(key)
        if row.get("_source_path"):
            source_paths.setdefault(key, set()).add(row["_source_path"])
    collapsed: list[dict[str, str]] = []
    for key in ordered_keys:
        row = grouped[key]
        row["_source_paths"] = ",".join(sorted(source_paths.get(key, set())))
        collapsed.append(row)
    return collapsed


def selected_group_columns(rows: list[dict[str, str]], requested: list[str]) -> list[str]:
    if requested:
        return requested
    return [column for column in DEFAULT_GROUP_COLUMNS if any(column in row for row in rows)]


def summarize_pairs(
    rows: list[dict[str, str]],
    baseline_label: str,
    candidate_tools: set[str],
    include_baseline: bool,
    top_per_group: int,
) -> list[dict[str, str]]:
    by_identity: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        by_identity.setdefault(row.get("_identity_key", ""), []).append(row)

    out: list[dict[str, str]] = []
    for identity_rows in by_identity.values():
        baseline = select_baseline(identity_rows, baseline_label)
        if baseline is None:
            continue
        candidates: list[dict[str, str]] = []
        for row in identity_rows:
            if row_status(row) != "ok":
                continue
            if baseline_match(row, baseline_label):
                continue
            if candidate_tools and row.get("tool", "") not in candidate_tools:
                continue
            candidates.append(pair_row(row, baseline))
        candidates.sort(key=pair_rank_key)
        if top_per_group > 0:
            candidates = candidates[:top_per_group]
        out.extend(candidates)
        if include_baseline:
            out.append(pair_row(baseline, baseline))
    return sorted(out, key=global_rank_key)


def select_baseline(rows: list[dict[str, str]], baseline_label: str) -> dict[str, str] | None:
    baselines = [row for row in rows if baseline_match(row, baseline_label) and row_status(row) == "ok"]
    return baselines[0] if baselines else None


def baseline_match(row: dict[str, str], baseline_label: str) -> bool:
    return tool_label(row) == baseline_label or row.get("tool", "") == baseline_label


def pair_row(row: dict[str, str], baseline: dict[str, str]) -> dict[str, str]:
    out: dict[str, str] = {
        "dataset": row.get("dataset", ""),
        "accession": row.get("accession", ""),
        "scientific_name": row.get("scientific_name", ""),
        "pairs_written": row.get("pairs_written", ""),
        "tool_label": tool_label(row),
        "tool": row.get("tool", ""),
        "tool_variant": row.get("tool_variant", ""),
        "baseline_label": tool_label(baseline),
        "runs": row.get("runs", ""),
        "ok_runs": row.get("ok_runs", ""),
        "baseline_runs": baseline.get("runs", ""),
        "baseline_ok_runs": baseline.get("ok_runs", ""),
        "source_paths": row.get("_source_paths", ""),
    }
    for field in REPORT_FIELDS:
        out[field] = first_metric_or_raw(row, field)
    for field in PROVENANCE_FIELDS:
        out[field] = first_metric_or_raw(row, field)
        out[f"baseline_{field}"] = first_metric_or_raw(baseline, field)
    add_metric_pairs(out, row, baseline)
    add_flags(out)
    return out


def add_metric_pairs(out: dict[str, str], row: dict[str, str], baseline: dict[str, str]) -> None:
    for metric in METRICS:
        value = metric_value(row, metric)
        base = metric_value(baseline, metric)
        out[f"{metric}_mean"] = format_number(value) if value is not None else ""
        out[f"baseline_{metric}_mean"] = format_number(base) if base is not None else ""
        if metric == "remap_overall_alignment_rate":
            out["remap_delta_vs_baseline"] = (
                format_number(value - base) if value is not None and base is not None else ""
            )
            out["remap_ratio_to_baseline"] = ratio(value, base)
        elif metric in {"remap_per_assembly_mbase", "remap_per_nonredundant_mbase"}:
            out[f"{metric}_delta_vs_baseline"] = (
                format_number(value - base) if value is not None and base is not None else ""
            )
            out[f"{metric}_ratio_to_baseline"] = ratio(value, base)
        elif metric == "seconds":
            out["seconds_ratio_to_baseline"] = ratio(value, base)
            out["speedup_vs_baseline"] = ratio(base, value)
        elif metric == "peak_rss_bytes":
            out["peak_rss_ratio_to_baseline"] = ratio(value, base)
            out["rss_reduction_fraction"] = (
                format_number(1.0 - value / base)
                if value is not None and base not in (None, 0.0)
                else ""
            )
        elif metric in {"assembly_bases", "assembly_nonredundant_bases"}:
            out[f"{metric}_ratio_to_baseline"] = ratio(value, base)


def add_flags(out: dict[str, str]) -> None:
    remap = compare_delta(out.get("remap_delta_vs_baseline"), "higher")
    density = compare_delta(out.get("remap_per_assembly_mbase_delta_vs_baseline"), "higher")
    speed = compare_ratio(out.get("seconds_ratio_to_baseline"), "lower")
    rss = compare_ratio(out.get("peak_rss_ratio_to_baseline"), "lower")
    smaller = compare_ratio(out.get("assembly_bases_ratio_to_baseline"), "lower")
    checks = [
        ("remap_ge_baseline", remap),
        ("remap_density_ge_baseline", density),
        ("faster_than_baseline", speed),
        ("lower_rss_than_baseline", rss),
        ("smaller_assembly_than_baseline", smaller),
    ]
    for name, value in checks:
        out[name] = bool_text(value)
    core = [remap, density, speed, rss]
    out["core_win_count"] = str(sum(1 for value in core if value is True))
    out["all_core_win"] = bool_text(all(value is True for value in core))


def row_status(row: dict[str, str]) -> str:
    status = row.get("status")
    if status in {"ok", "available"}:
        return "ok"
    if row.get("statuses") == "ok":
        return "ok"
    if row.get("failed_runs") == "0" and row.get("missing_runs") == "0":
        return "ok"
    ok_runs = parse_float(row.get("ok_runs"))
    runs = parse_float(row.get("runs"))
    if ok_runs is not None and runs is not None and ok_runs > 0 and ok_runs == runs:
        return "ok"
    return "failed"


def tool_label(row: dict[str, str]) -> str:
    if row.get("_tool_label"):
        return row["_tool_label"]
    if row.get("tool_label"):
        return row["tool_label"]
    variant = row.get("tool_variant", "")
    tool = row.get("tool", "")
    return f"{tool}:{variant}" if variant and variant != "default" else tool


def metric_value(row: dict[str, str], metric: str) -> float | None:
    for key in [metric, f"{metric}_mean"]:
        value = parse_float(row.get(key))
        if value is not None:
            return value
    return None


def first_metric_or_raw(row: dict[str, str], field: str) -> str:
    if row.get(field):
        return row[field]
    raw_field = field.removesuffix("_mean")
    return row.get(raw_field, "")


def parse_float(value: object | None) -> float | None:
    if value in (None, ""):
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def ratio(numerator: float | None, denominator: float | None) -> str:
    if numerator is None or denominator in (None, 0.0):
        return ""
    return format_number(numerator / denominator)


def compare_delta(value: str | None, direction: str) -> bool | None:
    parsed = parse_float(value)
    if parsed is None:
        return None
    if direction == "higher":
        return parsed >= -EPSILON
    return parsed <= EPSILON


def compare_ratio(value: str | None, direction: str) -> bool | None:
    parsed = parse_float(value)
    if parsed is None:
        return None
    if direction == "lower":
        return parsed <= 1.0 + EPSILON
    return parsed >= 1.0 - EPSILON


def bool_text(value: bool | None) -> str:
    if value is None:
        return ""
    return "true" if value else "false"


def is_baseline_pair(row: dict[str, str]) -> bool:
    # Labels are unique within each group after collapse_duplicate_labels.
    return row["tool_label"] == row["baseline_label"]


def core_win_failures(rows: list[dict[str, str]]) -> list[str]:
    candidates = [row for row in rows if not is_baseline_pair(row)]
    if not candidates:
        return ["no public operating-point candidate rows were emitted"]
    failures = []
    for row in candidates:
        if row.get("all_core_win") == "true":
            continue
        group = (
            row.get("dataset")
            or row.get("accession")
            or row.get("sample_id")
            or "<unknown>"
        )
        failures.append(
            "public operating point is not an all-core win: "
            f"{group} {row.get('tool_label', '<unknown>')} "
            f"core_win_count={row.get('core_win_count', '')} "
            f"remap_ge_baseline={row.get('remap_ge_baseline', '')} "
            f"remap_density_ge_baseline={row.get('remap_density_ge_baseline', '')} "
            f"faster_than_baseline={row.get('faster_than_baseline', '')} "
            f"lower_rss_than_baseline={row.get('lower_rss_than_baseline', '')}"
        )
    return failures


def descending_delta_key(value: str | None) -> float:
    delta = parse_float(value)
    return -delta if delta is not None else math.inf


PairRank = tuple[int, int, float, float, str]


def pair_rank_key(row: dict[str, str]) -> PairRank:
    all_core = 0 if row.get("all_core_win") == "true" else 1
    core_count = -(int(row.get("core_win_count") or 0))
    remap_density_delta = descending_delta_key(row.get("remap_per_assembly_mbase_delta_vs_baseline"))
    remap_delta = descending_delta_key(row.get("remap_delta_vs_baseline"))
    return (all_core, core_count, remap_density_delta, remap_delta, row.get("tool_label", ""))


def global_rank_key(row: dict[str, str]) -> tuple[str, str, bool, PairRank | tuple[()]]:
    baseline = is_baseline_pair(row)
    rank = () if baseline else pair_rank_key(row)
    return (row.get("dataset", ""), row.get("accession", ""), baseline, rank)


def format_number(value: float) -> str:
    return f"{value:.12g}"


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=OUTPUT_FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
