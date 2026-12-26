#!/usr/bin/env python3
"""Merge truth-free public RNA-seq benchmark summaries into one panel TSV."""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import stat
from itertools import zip_longest
from pathlib import Path

if __package__:
    from .mintx_metrics import (
        _file_path,
        _regular_input_opener,
        preflight_report,
        print_output_path,
        write_report_tsv,
    )
else:
    from mintx_metrics import (
        _file_path,
        _regular_input_opener,
        preflight_report,
        print_output_path,
        write_report_tsv,
    )


PREFERRED_COLUMNS = [
    "dataset",
    "accession",
    "scientific_name",
    "pairs_written",
    "summary_kind",
    "tool",
    "tool_variant",
    "tool_label",
    "runs",
    "ok_runs",
    "seconds_mean",
    "peak_rss_bytes_mean",
    "tool_output_bytes_mean",
    "tool_output_files_mean",
    "assembly_records_mean",
    "assembly_bases_mean",
    "assembly_nonredundant_records_mean",
    "assembly_nonredundant_bases_mean",
    "assembly_redundant_record_fraction_mean",
    "assembly_redundant_base_fraction_mean",
    "assembly_n50_mean",
    "remap_overall_alignment_rate_mean",
    "remap_per_assembly_mbase_mean",
    "remap_per_nonredundant_mbase_mean",
    "assembly_mbase_per_remap_mean",
    "assembly_nonredundant_mbase_per_remap_mean",
    "remap_bowtie2",
    "remap_bowtie2_build",
    "remap_index_command",
    "remap_command",
    "report_adaptive_variant",
    "report_adaptive_low_depth_output",
    "report_adaptive_component_compact_preset",
    "report_adaptive_component_output_mode",
    "report_adaptive_component_max_output_bases_mean",
    "report_adaptive_component_read_kmer_weight_cap_mean",
    "report_adaptive_component_read_kmer_cover_candidate_limit_mean",
    "report_adaptive_component_read_kmer_cover_record_penalty_mean",
    "report_adaptive_component_read_kmer_cover_repeat_component_penalty_fraction_mean",
    "report_adaptive_component_read_kmer_cover_total_weight_mean",
    "report_adaptive_component_read_kmer_cover_replacement_weight_mean",
    "report_adaptive_component_read_kmer_cover_external_pair_bonus_weight_mean",
    "report_adaptive_component_min_novel_kmer_fraction_mean",
    "report_adaptive_component_min_residual_coverage_fraction_mean",
    "report_adaptive_component_min_fit_abundance_fraction_mean",
    "report_adaptive_component_stitch_overlap_bases_mean",
    "report_adaptive_component_contained_trim_bases_mean",
    "report_adaptive_component_near_duplicate_max_diffs_mean",
    "report_adaptive_component_approx_overlap_compact_min_overlap_mean",
    "report_adaptive_component_approx_overlap_compact_max_overlap_mean",
    "report_adaptive_component_approx_overlap_compact_min_identity_mean",
    "report_adaptive_component_approx_overlap_compact_seed_k_mean",
    "report_adaptive_component_approx_overlap_compact_max_prefix_hits_mean",
    "report_adaptive_component_approx_overlap_compact_max_iterations_mean",
    "report_adaptive_component_approx_overlap_compact_preselect",
    "report_adaptive_component_approx_overlap_compact_cross_component",
    "report_adaptive_component_approx_overlap_compact_cross_min_pair_support_mean",
    "report_component_path_preselect_approx_overlap_compacted_paths_mean",
    "report_component_path_preselect_approx_overlap_compact_cross_pair_rejected_candidates_mean",
    "report_component_path_approx_overlap_compact_preselect",
    "report_component_path_approx_overlap_compacted_paths_mean",
    "report_component_path_approx_overlap_compact_min_overlap_mean",
    "report_component_path_approx_overlap_compact_max_overlap_mean",
    "report_component_path_approx_overlap_compact_min_identity_mean",
    "report_component_path_approx_overlap_compact_seed_k_mean",
    "report_component_path_approx_overlap_compact_cross_component",
    "report_component_path_approx_overlap_compact_cross_min_pair_support_mean",
    "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates_mean",
    "report_adaptive_path_compact_preset",
    "report_adaptive_path_compact_refill_passes_mean",
    "report_path_mode",
    "report_path_output_mode",
    "report_path_min_bridge_support_mean",
    "report_path_max_output_bases_mean",
    "report_path_compact_refill_passes_mean",
    "report_path_min_novel_kmer_fraction_mean",
    "report_path_read_kmer_cover_candidate_limit_mean",
    "report_path_read_kmer_cover_record_penalty_mean",
    "report_path_bridge_cover_tail_pure_graph_fill",
    "report_path_bridge_cover_tail_pure_graph_fill_max_len_mean",
    "report_path_bridge_cover_tail_pure_graph_fill_max_mean_cov_mean",
    "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_len_mean",
    "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_mean_cov_mean",
    "report_path_approx_overlap_compact_min_overlap_mean",
    "report_path_approx_overlap_compact_max_overlap_mean",
    "report_path_approx_overlap_compact_min_identity_mean",
    "report_path_approx_overlap_compact_seed_k_mean",
    "report_path_approx_overlap_compact_max_prefix_hits_mean",
    "report_path_approx_overlap_compact_min_candidate_score_margin_mean",
    "report_path_approx_overlap_compact_revcomp",
    "report_path_approx_overlap_compact_revcomp_max_overlap_mean",
    "report_path_approx_overlap_compact_require_path_compatible_below_overlap_mean",
    "report_path_approx_overlap_compact_noncompatible_min_pair_support_mean",
    "report_path_approx_overlap_compact_noncompatible_pair_support_below_overlap_mean",
    "report_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
    "report_path_approx_overlap_compact_noncompatible_min_pair_dominance",
    "report_path_approx_overlap_compact_noncompatible_min_pair_dominance_mean",
    "report_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers_mean",
    "report_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap_mean",
    "report_path_approx_overlap_compact_min_solid_junction_kmers_mean",
    "report_path_approx_overlap_compact_min_solid_junction_fraction_mean",
    "report_adaptive_path_approx_overlap_compact_min_candidate_score_margin_mean",
    "report_adaptive_path_approx_overlap_compact_revcomp",
    "report_adaptive_path_approx_overlap_compact_revcomp_max_overlap_mean",
    "report_adaptive_path_approx_overlap_compact_require_path_compatible_below_overlap_mean",
    "report_adaptive_path_approx_overlap_compact_noncompatible_min_pair_support_mean",
    "report_adaptive_path_approx_overlap_compact_noncompatible_pair_support_below_overlap_mean",
    "report_adaptive_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
    "report_adaptive_path_approx_overlap_compact_noncompatible_min_pair_dominance",
    "report_adaptive_path_approx_overlap_compact_noncompatible_min_pair_dominance_mean",
    "report_adaptive_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers_mean",
    "report_adaptive_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap_mean",
    "report_adaptive_path_approx_overlap_compact_min_solid_junction_kmers_mean",
    "report_adaptive_path_approx_overlap_compact_min_solid_junction_fraction_mean",
    "report_path_near_contained_identity_mean",
    "report_path_near_contained_max_overhang_mean",
    "report_path_near_contained_seed_k_mean",
    "report_path_near_contained_max_len_mean",
    "report_path_near_contained_filtered_records_mean",
    "report_adaptive_path_near_contained_identity_mean",
    "report_adaptive_path_near_contained_max_overhang_mean",
    "report_adaptive_path_near_contained_seed_k_mean",
    "report_adaptive_path_near_contained_max_len_mean",
    "report_path_approx_overlap_compacted_records_mean",
    "report_path_approx_overlap_revcomp_compacted_records_mean",
    "report_path_graph_fill_max_coverage_ratio_mean",
    "report_path_graph_fill_after_bridge_cover",
    "report_path_graph_fill_reciprocal_best",
    "report_adaptive_path_graph_fill_after_bridge_cover",
    "report_adaptive_path_graph_fill_reciprocal_best",
    "report_path_zero_bridge_support_records_mean",
    "report_path_zero_bridge_support_bases_mean",
    "report_path_no_edge_records_mean",
    "report_path_no_edge_bases_mean",
    "report_path_graph_fill_records_mean",
    "report_path_graph_fill_bases_mean",
    "report_path_pure_graph_fill_records_mean",
    "report_path_pure_graph_fill_bases_mean",
    "report_component_path_output_mode",
    "report_component_path_max_output_bases_mean",
    "report_component_path_read_kmer_weight_cap_mean",
    "report_component_path_read_kmer_cover_candidate_limit_mean",
    "report_component_path_read_kmer_cover_record_penalty_mean",
    "report_component_path_read_kmer_cover_total_weight_mean",
    "report_component_path_read_kmer_cover_replacement_weight_mean",
    "report_component_path_min_novel_kmer_fraction_mean",
    "report_component_path_output_filtered_paths_mean",
    "report_component_path_novelty_filtered_paths_mean",
    "report_component_path_budget_filtered_paths_mean",
    "summary_path",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Merge public summaries into a panel TSV. Both --aggregate and --single "
            "set dataset, summary_kind and summary_path from the command line, "
            "overriding any values in the input rows."
        ),
        epilog=(
            "TSV and JSON inputs use UTF-8 with an optional leading BOM. "
            "Summary headers must be unique and nonblank, including a 'tool' column "
            "with a nonblank value in every row. Rows may omit trailing optional "
            "cells but cannot exceed the header width. The JSON root and its "
            "optional 'metadata' field must be objects. Keys must be unique within "
            "each JSON object after decoding escapes. JSON numbers must be finite. "
            "Exponent overflow is rejected."
        ),
    )
    parser.add_argument("--out", required=True, type=_file_path)
    parser.add_argument(
        "--aggregate",
        nargs=3,
        action="append",
        default=[],
        metavar=("DATASET", "METADATA_JSON", "SUMMARY_AGGREGATE_TSV"),
        help="add a repeated-run summary.aggregate.tsv",
    )
    parser.add_argument(
        "--single",
        nargs=4,
        action="append",
        default=[],
        metavar=("DATASET", "METADATA_JSON", "SUMMARY_TSV", "TOOL"),
        help="add one row from a non-aggregate summary.tsv, which must contain exactly one row for TOOL",
    )
    parser.add_argument(
        "--tool-variant",
        nargs=3,
        action="append",
        metavar=("SUMMARY_TSV", "TOOL", "VARIANT"),
        help=(
            "override tool_variant and tool_label for the matching summary path and tool. "
            "Otherwise, keep nonempty input values and use 'default' for a missing variant. "
            "Overridden or missing labels use TOOL for 'default' and TOOL:VARIANT otherwise."
        ),
    )
    args = parser.parse_args()

    out = args.out
    try:
        inputs = [
            _file_path(path)
            for _, metadata, summary, *_ in args.aggregate + args.single
            for path in (metadata, summary)
        ]
        variant_rules = {
            (str(_file_path(summary_path)), tool): variant
            for summary_path, tool, variant in args.tool_variant or []
        }
    except argparse.ArgumentTypeError as exc:
        parser.error(str(exc))
    preflight, conflict = preflight_report(out, inputs)
    if conflict:
        raise SystemExit(conflict)

    rows: list[dict[str, str]] = []
    for dataset, metadata_path, summary_path in args.aggregate:
        metadata = read_metadata(Path(metadata_path))
        for row in read_tsv(Path(summary_path)):
            rows.append(public_row(dataset, metadata, row, Path(summary_path), "aggregate", variant_rules))
    for dataset, metadata_path, summary_path, tool in args.single:
        metadata = read_metadata(Path(metadata_path))
        matches = [row for row in read_tsv(Path(summary_path)) if row["tool"] == tool]
        if not matches:
            raise SystemExit(f"{summary_path}: no row for tool {tool!r}")
        if len(matches) > 1:
            raise SystemExit(
                f"{summary_path}: multiple rows for tool {tool!r} (found {len(matches)}, expected one)"
            )
        rows.append(
            public_row(
                dataset,
                metadata,
                single_to_mean_row(matches[0]),
                Path(summary_path),
                "single",
                variant_rules,
            )
        )

    if not rows:
        raise SystemExit("provide at least one --aggregate or --single input")

    fieldnames = PREFERRED_COLUMNS + sorted({key for row in rows for key in row if key not in PREFERRED_COLUMNS})
    write_report_tsv(out, fieldnames, rows, preflight=preflight)
    print_output_path(out)
    return 0


def read_utf8(path: Path, *, newline: str | None = None) -> io.StringIO:
    # Decode the whole input so error offsets are relative to the start of the file.
    try:
        if not stat.S_ISREG(path.stat().st_mode):
            raise SystemExit(f"{path}: not a regular file")
        with open(path, "rb", opener=_regular_input_opener) as handle:
            return io.StringIO(handle.read().decode("utf-8-sig"), newline=newline)
    except UnicodeDecodeError as exc:
        prefix = exc.object[:exc.start].replace(b"\r\n", b"\n")
        line = 1 + prefix.count(b"\n") + prefix.count(b"\r")
        raise SystemExit(f"{path}:{line}: invalid UTF-8: {exc.reason}") from exc
    except OSError as exc:
        raise SystemExit(f"{path}: {exc.strerror or exc}") from exc


def parse_json_object(pairs: list[tuple[str, object]]) -> dict[str, object]:
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError("duplicate key")
    return result


def parse_json_float(value: str) -> float:
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("non-finite number")
    return number


def read_metadata(path: Path) -> dict[str, str]:
    try:
        data = json.load(
            read_utf8(path),
            object_pairs_hook=parse_json_object,
            parse_float=parse_json_float,
            parse_constant=parse_json_float,
        )
    except json.JSONDecodeError as exc:
        raise SystemExit(f"{path}:{exc.lineno}: invalid JSON at column {exc.colno}: {exc.msg}") from exc
    except (ValueError, RecursionError) as exc:
        raise SystemExit(f"{path}: invalid JSON: {exc}") from exc
    if not isinstance(data, dict):
        raise SystemExit(f"{path}: expected a JSON object")
    metadata = data.get("metadata", {})
    if not isinstance(metadata, dict):
        raise SystemExit(f"{path}: metadata must be an object")
    fields = {
        "accession": str(data.get("accession", metadata.get("run_accession", ""))),
        "scientific_name": str(metadata.get("scientific_name", "")),
        "pairs_written": str(data.get("pairs_written", "")),
    }
    # JSON escapes can introduce unpaired surrogates even in valid UTF-8 files.
    for name, value in fields.items():
        try:
            value.encode("utf-8")
        except UnicodeEncodeError as exc:
            raise SystemExit(f"{path}: invalid Unicode in {name}: {exc.reason}") from exc
    return fields


def read_tsv(path: Path) -> list[dict[str, str]]:
    reader = csv.reader(read_utf8(path, newline=""), delimiter="\t", strict=True)
    rows = []
    try:
        header = next(reader, None)
        if not header:
            raise SystemExit(f"{path}:1: missing header")
        seen = set()
        for column, name in enumerate(header, 1):
            if not name.strip():
                raise SystemExit(f"{path}:1: blank header in column {column}")
            if name in seen:
                raise SystemExit(f"{path}:1: duplicate header {name!r}")
            seen.add(name)
        if "tool" not in seen:
            raise SystemExit(f"{path}:1: missing required 'tool' column")

        for fields in reader:
            if not fields:
                continue
            if len(fields) > len(header):
                raise SystemExit(
                    f"{path}:{reader.line_num}: extra cells beyond header "
                    f"({len(fields)} fields, expected {len(header)})"
                )
            row = dict(zip_longest(header, fields, fillvalue=""))
            if not row["tool"].strip():
                raise SystemExit(f"{path}:{reader.line_num}: missing or blank tool")
            rows.append(row)
    except csv.Error as exc:
        raise SystemExit(f"{path}:{reader.line_num}: invalid TSV: {exc}") from exc
    return rows


def single_to_mean_row(row: dict[str, str]) -> dict[str, str]:
    mapped = dict(row)
    for key in [
        "seconds",
        "peak_rss_bytes",
        "tool_output_bytes",
        "tool_output_files",
        "assembly_records",
        "assembly_bases",
        "assembly_nonredundant_records",
        "assembly_nonredundant_bases",
        "assembly_redundant_record_fraction",
        "assembly_redundant_base_fraction",
        "assembly_n50",
        "remap_overall_alignment_rate",
        "remap_per_assembly_mbase",
        "remap_per_nonredundant_mbase",
        "assembly_mbase_per_remap",
        "assembly_nonredundant_mbase_per_remap",
        "report_adaptive_component_max_output_bases",
        "report_adaptive_component_read_kmer_weight_cap",
        "report_adaptive_component_read_kmer_cover_candidate_limit",
        "report_adaptive_component_read_kmer_cover_record_penalty",
        "report_adaptive_component_read_kmer_cover_repeat_component_penalty_fraction",
        "report_adaptive_component_read_kmer_cover_total_weight",
        "report_adaptive_component_read_kmer_cover_replacement_weight",
        "report_adaptive_component_read_kmer_cover_external_pair_bonus_weight",
        "report_adaptive_component_min_novel_kmer_fraction",
        "report_adaptive_component_min_residual_coverage_fraction",
        "report_adaptive_component_min_fit_abundance_fraction",
        "report_adaptive_component_stitch_overlap_bases",
        "report_adaptive_component_contained_trim_bases",
        "report_adaptive_component_near_duplicate_max_diffs",
        "report_adaptive_component_approx_overlap_compact_min_overlap",
        "report_adaptive_component_approx_overlap_compact_max_overlap",
        "report_adaptive_component_approx_overlap_compact_min_identity",
        "report_adaptive_component_approx_overlap_compact_seed_k",
        "report_adaptive_component_approx_overlap_compact_max_prefix_hits",
        "report_adaptive_component_approx_overlap_compact_max_iterations",
        "report_adaptive_component_approx_overlap_compact_cross_min_pair_support",
        "report_component_path_preselect_approx_overlap_compacted_paths",
        "report_component_path_preselect_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_component_path_approx_overlap_compacted_paths",
        "report_component_path_approx_overlap_compact_min_overlap",
        "report_component_path_approx_overlap_compact_max_overlap",
        "report_component_path_approx_overlap_compact_min_identity",
        "report_component_path_approx_overlap_compact_seed_k",
        "report_component_path_approx_overlap_compact_cross_min_pair_support",
        "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_path_min_bridge_support",
        "report_path_max_output_bases",
        "report_path_compact_refill_passes",
        "report_path_min_novel_kmer_fraction",
        "report_path_read_kmer_cover_candidate_limit",
        "report_path_read_kmer_cover_record_penalty",
        "report_path_bridge_cover_tail_pure_graph_fill_max_len",
        "report_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
        "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_len",
        "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
        "report_path_approx_overlap_compact_min_overlap",
        "report_path_approx_overlap_compact_max_overlap",
        "report_path_approx_overlap_compact_min_identity",
        "report_path_approx_overlap_compact_seed_k",
        "report_path_approx_overlap_compact_max_prefix_hits",
        "report_path_approx_overlap_compact_min_candidate_score_margin",
        "report_path_approx_overlap_compact_revcomp_max_overlap",
        "report_path_approx_overlap_compact_noncompatible_min_pair_support",
        "report_path_approx_overlap_compact_noncompatible_pair_support_below_overlap",
        "report_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
        "report_path_approx_overlap_compact_noncompatible_min_pair_dominance",
        "report_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers",
        "report_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap",
        "report_path_approx_overlap_compact_min_solid_junction_kmers",
        "report_path_approx_overlap_compact_min_solid_junction_fraction",
        "report_adaptive_path_approx_overlap_compact_min_candidate_score_margin",
        "report_adaptive_path_approx_overlap_compact_revcomp_max_overlap",
        "report_adaptive_path_approx_overlap_compact_noncompatible_min_pair_support",
        "report_adaptive_path_approx_overlap_compact_noncompatible_pair_support_below_overlap",
        "report_adaptive_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
        "report_adaptive_path_approx_overlap_compact_noncompatible_min_pair_dominance",
        "report_adaptive_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers",
        "report_adaptive_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap",
        "report_adaptive_path_approx_overlap_compact_min_solid_junction_kmers",
        "report_adaptive_path_approx_overlap_compact_min_solid_junction_fraction",
        "report_path_approx_overlap_compacted_records",
        "report_path_approx_overlap_revcomp_compacted_records",
        "report_path_near_contained_identity",
        "report_path_near_contained_max_overhang",
        "report_path_near_contained_seed_k",
        "report_path_near_contained_max_len",
        "report_path_near_contained_filtered_records",
        "report_adaptive_path_near_contained_identity",
        "report_adaptive_path_near_contained_max_overhang",
        "report_adaptive_path_near_contained_seed_k",
        "report_adaptive_path_near_contained_max_len",
        "report_path_graph_fill_max_coverage_ratio",
        "report_path_zero_bridge_support_records",
        "report_path_zero_bridge_support_bases",
        "report_path_no_edge_records",
        "report_path_no_edge_bases",
        "report_path_graph_fill_records",
        "report_path_graph_fill_bases",
        "report_path_pure_graph_fill_records",
        "report_path_pure_graph_fill_bases",
        "report_component_path_max_output_bases",
        "report_component_path_read_kmer_weight_cap",
        "report_component_path_read_kmer_cover_candidate_limit",
        "report_component_path_read_kmer_cover_record_penalty",
        "report_component_path_read_kmer_cover_total_weight",
        "report_component_path_read_kmer_cover_replacement_weight",
        "report_component_path_min_novel_kmer_fraction",
        "report_component_path_output_filtered_paths",
        "report_component_path_novelty_filtered_paths",
        "report_component_path_budget_filtered_paths",
    ]:
        if key in row:
            mapped[f"{key}_mean"] = row.get(key, "")
    mapped["runs"] = "1"
    mapped["ok_runs"] = "1" if row.get("status") == "ok" else "0"
    return mapped


def public_row(
    dataset: str,
    metadata: dict[str, str],
    row: dict[str, str],
    summary_path: Path,
    summary_kind: str,
    variant_rules: dict[tuple[str, str], str],
) -> dict[str, str]:
    tool = row["tool"]
    key = (str(summary_path), tool)
    variant = variant_rules.get(key, row.get("tool_variant") or "default")
    label = row.get("tool_label")
    if key in variant_rules or not label:
        label = tool if variant == "default" else f"{tool}:{variant}"
    return {
        **metadata,
        **row,
        "dataset": dataset,
        "summary_kind": summary_kind,
        "summary_path": str(summary_path),
        "tool_variant": variant,
        "tool_label": label,
    }


if __name__ == "__main__":
    raise SystemExit(main())
