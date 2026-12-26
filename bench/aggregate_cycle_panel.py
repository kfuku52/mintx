#!/usr/bin/env python3
"""Aggregate MinTx cycle panel summaries into numbered comparison tables."""

from __future__ import annotations

import argparse
import csv
import io
import math
import statistics
from pathlib import Path

if __package__:
    from .mintx_metrics import _file_path, _file_path_string, preflight_outputs, read_wide_tsv, write_prepared_outputs
else:
    from mintx_metrics import _file_path, _file_path_string, preflight_outputs, read_wide_tsv, write_prepared_outputs


DATASET_NAMES = (
    "ensembl-fungi-yeast",
    "ensembl-plants-arabidopsis",
    "gencode-human",
    "gencode-mouse",
)

PER_DATASET_COLUMNS = (
    "dataset",
    "seconds",
    "peak_rss_mb",
    "full_contained",
    "path_full",
    "truth_contained",
    "mean_transcript_coverage",
    "kmer_recall",
    "kmer_precision",
    "uncontained",
    "chimeric_rate",
    "assembly_records",
    "assembly_bases",
    "assembly_n50",
    "read_terminal_ms",
    "boundary_join_ms",
    "boundary_join_candidate_generation_ms",
    "preflight_prefix_accepted",
    "preflight_suffix_accepted",
    "extended_paths",
)

SUMMARY_COLUMNS = {
    "seconds": "seconds",
    "peak_rss_mb": "peak_rss_bytes",
    "full_contained": "eval_full_interval_or_truth_contained_recall",
    "path_full": "eval_path_full_recall",
    "truth_contained": "eval_truth_contained_in_assembly_recall",
    "mean_transcript_coverage": "eval_mean_transcript_coverage",
    "kmer_recall": "eval_kmer_recall",
    "kmer_precision": "eval_kmer_precision",
    "uncontained": "eval_uncontained_contigs",
    "chimeric_rate": "eval_path_chimeric_rate",
    "assembly_records": "assembly_records",
    "assembly_bases": "assembly_bases",
    "assembly_n50": "assembly_n50",
    "read_terminal_ms": "report_component_path_phase_read_terminal_extend_ms",
    "boundary_join_ms": "report_component_path_phase_boundary_join_ms",
    "boundary_join_candidate_generation_ms": (
        "report_component_path_phase_boundary_join_candidate_generation_ms"
    ),
    "preflight_prefix_accepted": (
        "report_component_path_read_terminal_preflight_prefix_accepted_candidates"
    ),
    "preflight_suffix_accepted": (
        "report_component_path_read_terminal_preflight_suffix_accepted_candidates"
    ),
    "extended_paths": "report_component_path_read_terminal_extended_paths",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--cycle", required=True, type=int)
    parser.add_argument("--panel", default="50tx/10k core")
    parser.add_argument("--tool", default="mintx")
    parser.add_argument("--preset", default="degraded-recall-full-chase-noisy")
    parser.add_argument(
        "--datasets", nargs="+", default=list(DATASET_NAMES),
        help="Each dataset must select a distinct summary file. Links to the same file count as duplicates.",
    )
    parser.add_argument("--scenario", default="degraded")
    parser.add_argument("--seed", default="seed1")
    parser.add_argument("--summary-name", type=_file_path_string, default="summary.tsv")
    parser.add_argument(
        "--per-dataset-out",
        type=_file_path,
        help="Defaults to OUTDIR/per_dataset_comparison.tsv.",
    )
    parser.add_argument(
        "--aggregate-out",
        type=_file_path,
        help="Defaults to OUTDIR/aggregate_comparison.tsv.",
    )
    return parser.parse_args()


def read_summary_row(path: Path) -> dict[str, str]:
    _, rows = read_wide_tsv(path)
    if not rows:
        raise SystemExit(f"{path}: empty summary")
    return rows[0]


def summary_path(outdir: Path, dataset: str, scenario: str, seed: str, summary_name: str) -> Path:
    return outdir / dataset / scenario / seed / summary_name


def per_dataset_row(outdir: Path, dataset: str, scenario: str, seed: str, summary_name: str) -> dict[str, str]:
    path = summary_path(outdir, dataset, scenario, seed, summary_name)
    summary = read_summary_row(path)
    row = {"dataset": dataset}
    for column in PER_DATASET_COLUMNS[1:]:
        source = SUMMARY_COLUMNS[column]
        value = summary.get(source, "")
        if value:
            try:
                number = float(value)
            except ValueError:
                raise SystemExit(f"{path}: {source}: invalid number {value!r}") from None
            if not math.isfinite(number):
                raise SystemExit(f"{path}: {source}: non-finite number {value!r}")
            if column == "peak_rss_mb":
                value = str(number / 1_000_000.0)
        row[column] = value
    return row


def mean(values: list[float]) -> float | str:
    if not values:
        return ""
    total = sum(values)
    # Preserve ordinary rounding, using an exact sum only on overflow.
    return total / len(values) if math.isfinite(total) else statistics.mean(values)


def aggregate_row(
    rows: list[dict[str, str]],
    cycle: int,
    panel: str,
    tool: str,
    preset: str,
) -> dict[str, str | float | int]:
    out: dict[str, str | float | int] = {
        "cycle": f"Cycle{cycle}",
        "measured_cycle": cycle,
        "panel": panel,
        "tool": tool,
        "preset": preset,
    }
    for column in PER_DATASET_COLUMNS[1:]:
        values = [float(row[column]) for row in rows if row[column] != ""]
        out[f"mean_{column}"] = mean(values)
    return out


def _prepare_tsv(
    flag: str, path: Path, fieldnames: list[str], rows: list[dict[str, object]]
) -> tuple[str, Path, bytes]:
    try:
        handle = io.StringIO(newline="")
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
        return flag, path, handle.getvalue().encode("utf-8")
    except (ValueError, csv.Error) as exc:
        raise SystemExit(f"{flag} {path}: {exc}") from None


def write_tsv(path: Path, fieldnames: list[str], rows: list[dict[str, object]]) -> None:
    write_prepared_outputs(_prepare_tsv("--out", path, fieldnames, rows))


def main() -> int:
    args = parse_args()
    per_dataset_out = args.per_dataset_out or args.outdir / "per_dataset_comparison.tsv"
    aggregate_out = args.aggregate_out or args.outdir / "aggregate_comparison.tsv"
    summary_args = (args.scenario, args.seed, args.summary_name)
    sources = [
        (dataset, summary_path(args.outdir, dataset, *summary_args))
        for dataset in args.datasets
    ]
    preflight = preflight_outputs(
        ("--per-dataset-out", per_dataset_out),
        ("--aggregate-out", aggregate_out),
        [path for _, path in sources],
    )
    seen: dict[tuple[int, int], tuple[str, Path]] = {}
    rows = []
    for dataset, path in sources:
        try:
            info = path.stat()
        except OSError as exc:
            raise SystemExit(f"{path}: {exc.strerror or exc}") from exc
        identity = (info.st_dev, info.st_ino)
        if identity in seen:
            first_dataset, first_path = seen[identity]
            raise SystemExit(
                f"duplicate summary: dataset {first_dataset!r} ({first_path}) "
                f"and dataset {dataset!r} ({path})"
            )
        seen[identity] = (dataset, path)
        rows.append(per_dataset_row(args.outdir, dataset, *summary_args))

    aggregate = aggregate_row(rows, args.cycle, args.panel, args.tool, args.preset)
    aggregate_columns = ["cycle", "measured_cycle", "panel", "tool", "preset"] + [
        f"mean_{column}" for column in PER_DATASET_COLUMNS[1:]
    ]
    write_prepared_outputs(
        _prepare_tsv("--per-dataset-out", per_dataset_out, list(PER_DATASET_COLUMNS), rows),
        _prepare_tsv("--aggregate-out", aggregate_out, aggregate_columns, [aggregate]),
        preflight=preflight,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
