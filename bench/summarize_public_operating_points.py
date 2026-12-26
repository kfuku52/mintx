#!/usr/bin/env python3
"""Pair public-panel operating points against a per-dataset baseline."""

from __future__ import annotations

import argparse
import csv
import math
import stat
import sys
from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from pathlib import Path
from reprlib import Repr
from typing import NamedTuple, Optional

if __package__:
    from .mintx_metrics import (
        ReportDestination,
        _file_path,
        _regular_input_opener,
        preflight_report,
        print_output_path,
        write_report_tsv,
    )
else:
    from mintx_metrics import (
        ReportDestination,
        _file_path,
        _regular_input_opener,
        preflight_report,
        print_output_path,
        write_report_tsv,
    )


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

# Keep normal metric names intact without echoing arbitrarily large headers.
_COLUMN_REPR = Repr()
_COLUMN_REPR.maxstring = 120

Identity = tuple[str, ...]
InputRow = tuple[Identity, Path, dict[str, str]]
Groups = dict[Identity, list[dict[str, str]]]
MetricPairs = dict[str, Optional[float]]
PairRank = tuple[int, int, float, float, str]


class RankedPair(NamedTuple):
    row: dict[str, str]
    rank: PairRank


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--summary",
        action="append",
        type=_file_path,
        required=True,
        help=(
            "public panel TSV, summary.tsv, or summary.aggregate.tsv (repeatable). "
            "Each input must use UTF-8 (optional leading BOM), strict TSV quoting "
            "and unique, nonblank headers including 'tool'. Quote fields containing "
            "tabs or newlines. Blank lines after the header are ignored. "
            "Every other row must have one cell per column, even if filtered out. "
            "Empty cells are allowed. Rows with an empty tool are skipped. "
            "A nonempty status must be exactly 'ok' or 'available' for success. "
            "Aggregate fields determine success only when status is absent or empty. "
            "All inputs are checked before writing the report"
        ),
    )
    parser.add_argument("--out", type=_file_path, required=True)
    parser.add_argument(
        "--baseline-label",
        default="rnaspades",
        help=(
            "match the per-group baseline by label or tool. Labels use a nonempty "
            "tool_label, otherwise tool:tool_variant (tool alone for an empty or "
            "default variant). The first row for each label in a group supplies its values"
        ),
    )
    parser.add_argument(
        "--group-column",
        action="append",
        default=[],
        help=(
            "override the default identity columns used to pair rows (repeatable). "
            "Each requested column must appear in every input header. "
            "An input column named _tool_label can group rows but never sets their labels. "
            "By default, missing identity columns count as empty values"
        ),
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
            "emit the best N candidates per matched group. "
            "N must be non-negative (0 keeps all). "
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

    preflight, conflict = preflight_report(args.out, args.summary)
    if conflict:
        raise SystemExit(conflict)
    if args.top_per_group < 0:
        parser.error(f"--top-per-group must be non-negative, got {args.top_per_group}")

    groups = collapse_duplicate_labels(read_inputs(args.summary, args.group_column))
    out_rows = summarize_pairs(
        groups,
        args.baseline_label,
        set(args.candidate_tool),
        args.include_baseline,
        args.top_per_group,
    )
    write_tsv(args.out, out_rows, preflight=preflight)
    failures = core_win_failures(out_rows) if args.require_all_core_win else []
    for message in failures:
        print(message, file=sys.stderr)
    print_output_path(args.out)
    return 1 if failures else 0


@contextmanager
def open_summary(path: Path) -> Iterator[csv.DictReader]:
    try:
        if not stat.S_ISREG(path.stat().st_mode):
            raise SystemExit(f"{path}: not a regular file")
        with open(path, encoding="utf-8-sig", newline="", opener=_regular_input_opener) as handle:
            reader = csv.DictReader(handle, delimiter="\t", strict=True)
            yield reader
    except OSError as exc:
        raise SystemExit(f"{path}: {exc.strerror or exc}") from exc
    except UnicodeDecodeError as exc:
        raise SystemExit(f"{path}: invalid UTF-8: {exc}") from exc
    except csv.Error as exc:
        # DictReader updates its own line_num only after a successful read.
        raise SystemExit(f"{path}:{reader.reader.line_num}: invalid TSV: {exc}") from exc


def _validate_header(path: Path, reader: csv.DictReader, requested_group_columns: list[str]) -> int:
    """Check this summary's header and return the required row width."""
    fields = reader.fieldnames
    if not fields:
        raise SystemExit(f"{path}:1: missing header")
    location = f"{path}:{reader.line_num}"
    headers: set[str] = set()
    for index, name in enumerate(fields, 1):
        if not name.strip():
            raise SystemExit(f"{location}: blank header in column {index}")
        if name in headers:
            raise SystemExit(f"{location}: duplicate header {_COLUMN_REPR.repr(name)}")
        headers.add(name)
    if "tool" not in headers:
        raise SystemExit(f"{location}: missing required 'tool' column in TSV header")
    for name in requested_group_columns:
        if name not in headers:
            raise SystemExit(
                f"{location}: missing --group-column {_COLUMN_REPR.repr(name)} in TSV header"
            )
    return len(headers)


def read_inputs(paths: list[Path], requested_group_columns: list[str]) -> Iterator[InputRow]:
    group_columns = requested_group_columns or DEFAULT_GROUP_COLUMNS
    for path in paths:
        with open_summary(path) as reader:
            width = _validate_header(path, reader, requested_group_columns)
            for row in reader:
                # DictReader puts extras under None and pads short rows with None.
                # Explicit empty cells are strings, including an empty tool.
                if None in row:
                    raise SystemExit(f"{path}:{reader.line_num}: extra cells after column {width}")
                if None in row.values():
                    location = f"{path}:{reader.line_num}"
                    for name in group_columns:
                        if row.get(name, "") is None:
                            column = _COLUMN_REPR.repr(name)
                            raise SystemExit(f"{location}: missing value for group column {column}")
                    count = sum(value is not None for value in row.values())
                    raise SystemExit(
                        f"{location}: short row: expected {width} columns, got {count}"
                    )
                if row["tool"]:
                    yield tuple(row.get(name, "") for name in group_columns), path, row


def collapse_duplicate_labels(rows: Iterable[InputRow]) -> Groups:
    grouped: dict[tuple[Identity, str], dict[str, str]] = {}
    source_paths: dict[tuple[Identity, str], set[str]] = {}
    for identity, path, row in rows:
        key = (identity, tool_label(row))
        if key not in grouped:
            grouped[key] = dict(row)
        source_paths.setdefault(key, set()).add(str(path))
    by_identity: Groups = {}
    for key, row in grouped.items():
        identity, _ = key
        row["_source_paths"] = ",".join(sorted(source_paths[key]))
        by_identity.setdefault(identity, []).append(row)
    return by_identity


def summarize_pairs(
    by_identity: Groups,
    baseline_label: str,
    candidate_tools: set[str],
    include_baseline: bool,
    top_per_group: int,
) -> list[dict[str, str]]:
    out: list[RankedPair] = []
    for identity_rows in by_identity.values():
        baseline = select_baseline(identity_rows, baseline_label)
        if baseline is None:
            continue
        candidates: list[RankedPair] = []
        for row in identity_rows:
            if row_status(row) != "ok":
                continue
            if baseline_match(row, baseline_label):
                continue
            if candidate_tools and row.get("tool", "") not in candidate_tools:
                continue
            candidates.append(ranked_pair(row, baseline))
        candidates.sort(key=lambda pair: pair.rank)
        if top_per_group > 0:
            candidates = candidates[:top_per_group]
        out.extend(candidates)
        if include_baseline:
            out.append(ranked_pair(baseline, baseline))
    return [pair.row for pair in sorted(out, key=global_rank_key)]


def select_baseline(rows: list[dict[str, str]], baseline_label: str) -> dict[str, str] | None:
    baselines = [row for row in rows if baseline_match(row, baseline_label) and row_status(row) == "ok"]
    return baselines[0] if baselines else None


def baseline_match(row: dict[str, str], baseline_label: str) -> bool:
    return tool_label(row) == baseline_label or row.get("tool", "") == baseline_label


def ranked_pair(row: dict[str, str], baseline: dict[str, str]) -> RankedPair:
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
    metrics = metric_pairs(row, baseline)
    rank = add_flags_and_rank(out, metrics)
    out.update({name: format_number(value) for name, value in metrics.items()})
    return RankedPair(out, rank)


def metric_pairs(row: dict[str, str], baseline: dict[str, str]) -> MetricPairs:
    out: MetricPairs = {}
    for metric in METRICS:
        value = metric_value(row, metric)
        base = metric_value(baseline, metric)
        out[f"{metric}_mean"] = value
        out[f"baseline_{metric}_mean"] = base
        if metric == "remap_overall_alignment_rate":
            out["remap_delta_vs_baseline"] = difference(value, base)
            out["remap_ratio_to_baseline"] = ratio(value, base)
        elif metric in {"remap_per_assembly_mbase", "remap_per_nonredundant_mbase"}:
            out[f"{metric}_delta_vs_baseline"] = difference(value, base)
            out[f"{metric}_ratio_to_baseline"] = ratio(value, base)
        elif metric == "seconds":
            out["seconds_ratio_to_baseline"] = ratio(value, base)
            out["speedup_vs_baseline"] = ratio(base, value)
        elif metric == "peak_rss_bytes":
            rss_ratio = ratio(value, base)
            out["peak_rss_ratio_to_baseline"] = rss_ratio
            out["rss_reduction_fraction"] = difference(1.0, rss_ratio)
        elif metric in {"assembly_bases", "assembly_nonredundant_bases"}:
            out[f"{metric}_ratio_to_baseline"] = ratio(value, base)
    return out


def add_flags_and_rank(out: dict[str, str], metrics: MetricPairs) -> PairRank:
    remap_delta = metrics["remap_delta_vs_baseline"]
    density_delta = metrics["remap_per_assembly_mbase_delta_vs_baseline"]
    remap = compare_delta(remap_delta, "higher")
    density = compare_delta(density_delta, "higher")
    speed = compare_ratio(metrics["seconds_ratio_to_baseline"], "lower")
    rss = compare_ratio(metrics["peak_rss_ratio_to_baseline"], "lower")
    smaller = compare_ratio(metrics["assembly_bases_ratio_to_baseline"], "lower")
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
    core_count = sum(1 for value in core if value is True)
    all_core = core_count == len(core)
    out["core_win_count"] = str(core_count)
    out["all_core_win"] = bool_text(all_core)
    return (
        0 if all_core else 1,
        -core_count,
        descending_delta_key(density_delta),
        descending_delta_key(remap_delta),
        out["tool_label"],
    )


def row_status(row: dict[str, str]) -> str:
    status = row.get("status")
    if status:
        return "ok" if status in {"ok", "available"} else "failed"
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


def ratio(numerator: float | None, denominator: float | None) -> float | None:
    if numerator is None or denominator in (None, 0.0):
        return None
    value = numerator / denominator
    return value if math.isfinite(value) else None


def difference(value: float | None, base: float | None) -> float | None:
    if value is None or base is None:
        return None
    delta = value - base
    return delta if math.isfinite(delta) else None


def compare_delta(value: float | None, direction: str) -> bool | None:
    if value is None:
        return None
    if direction == "higher":
        return value >= -EPSILON
    return value <= EPSILON


def compare_ratio(value: float | None, direction: str) -> bool | None:
    if value is None:
        return None
    if direction == "lower":
        return value <= 1.0 + EPSILON
    return value >= 1.0 - EPSILON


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


def descending_delta_key(value: float | None) -> float:
    return -value if value is not None else math.inf


def global_rank_key(pair: RankedPair) -> tuple[str, str, bool, PairRank | tuple[()]]:
    row = pair.row
    baseline = is_baseline_pair(row)
    rank = () if baseline else pair.rank
    return (row.get("dataset", ""), row.get("accession", ""), baseline, rank)


def format_number(value: float | None) -> str:
    return f"{value:.12g}" if value is not None else ""


def write_tsv(
    path: Path, rows: list[dict[str, str]], *, preflight: ReportDestination | None = None
) -> None:
    report_rows = ({name: row.get(name, "") for name in OUTPUT_FIELDS} for row in rows)
    write_report_tsv(path, OUTPUT_FIELDS, report_rows, preflight=preflight)


if __name__ == "__main__":
    raise SystemExit(main())
