#!/usr/bin/env python3
"""Aggregate MinTx simulation and gene/isoform evaluation panels."""

from __future__ import annotations

import argparse
import csv
import io
import math
import os
from collections import defaultdict
from contextlib import ExitStack
from pathlib import Path
from statistics import mean

if __package__:
    from .mintx_metrics import check_output_path, preflight_outputs, read_wide_tsv
else:
    from mintx_metrics import check_output_path, preflight_outputs, read_wide_tsv


SIM_METRICS = {
    "assembly_records",
    "full_interval_or_truth_contained_recall",
    "partial_or_full_transcript_recall",
    "mean_transcript_coverage",
    "kmer_recall",
    "kmer_precision",
    "path_chimeric_rate",
    "uncontained_contigs",
}

GENE_METRICS = {
    "output_gene_groups",
    "output_gene_group_purity",
    "output_gene_group_merge_rate",
    "truth_gene_split_rate",
    "called_truth_transcript_recall",
    "multi_isoform_gene_complete_call_recall",
    "same_truth_gene_pair_recall",
    "same_output_gene_pair_precision",
}

REPORT_METRICS = {
    "terminal_pair_links",
    "intra_component_terminal_overlap_links",
}

SUM_METRICS = {
    "assembly_records",
    "uncontained_contigs",
    "output_gene_groups",
    "terminal_pair_links",
}

MIN_METRICS = {
    "output_gene_group_purity",
}

MAX_METRICS = {
    "output_gene_group_merge_rate",
}

OUTPUT_COLUMNS = [
    "panel",
    "runs",
    "records_sum",
    "full_contained_mean",
    "partial_full_mean",
    "mean_cov",
    "kmer_recall",
    "kmer_precision",
    "chimeric",
    "uncontained_sum",
    "output_gene_groups_sum",
    "gene_purity",
    "min_gene_purity",
    "gene_merge_rate",
    "max_gene_merge_rate",
    "truth_gene_split_rate",
    "isoform_recall",
    "complete_multi_iso_gene",
    "same_gene_pair_recall",
    "same_output_gene_pair_precision",
    "terminal_pair_links_sum",
    "intra_component_terminal_overlap_links_sum",
]


def read_metric_tsv(path: Path) -> dict[str, float | str]:
    headers, rows = read_wide_tsv(path)
    for name in ("metric", "value"):
        if name not in headers:
            raise SystemExit(f"{path}: missing column {name!r}")

    values: dict[str, float | str] = {}
    for row in rows:
        metric = row["metric"]
        if not metric.strip():
            raise SystemExit(f"{path}: blank metric name")
        if metric in values:
            raise SystemExit(f"{path}: duplicate metric {metric!r}")
        value = row["value"]
        try:
            values[metric] = float(value)
        except ValueError:
            values[metric] = value
    return values


def format_value(value: float | int | str) -> str:
    if isinstance(value, str):
        return value
    if isinstance(value, int):
        return str(value)
    if not math.isfinite(value):
        raise ValueError(f"non-finite result {value}")
    if abs(value - round(value)) < 1e-12:
        return str(int(round(value)))
    return f"{value:.6f}"


def _run_inputs(run_dir: Path) -> tuple[Path, Path, Path]:
    return (
        run_dir / "mintx_readext.eval.tsv",
        run_dir / "mintx_readext.gene_isoform_eval.tsv",
        run_dir / "mintx_readext.post_regroup.report.tsv",
    )


def _check_labels(kind: str, labels: list[str]) -> None:
    seen = set()
    for position, label in enumerate(labels, start=1):
        if not label.strip():
            raise SystemExit(f"--{kind}s: blank {kind} label at position {position}")
        if label in seen:
            raise SystemExit(f"--{kind}s: duplicate {kind} {label!r}")
        seen.add(label)


def _file_identity(path: Path) -> tuple[int, int]:
    try:
        info = path.stat()
    except OSError as exc:
        raise SystemExit(f"{path}: {exc.strerror or exc}") from None
    return info.st_dev, info.st_ino


def _check_distinct_runs(runs: list[tuple[str, str, Path]]) -> None:
    seen = {}
    for panel, seed, run_dir in runs:
        identity = tuple(_file_identity(path) for path in _run_inputs(run_dir))
        selection = f"panel {panel!r}, seed {seed!r}"
        if identity in seen:
            raise SystemExit(f"duplicate run: {seen[identity]} and {selection} use the same inputs")
        seen[identity] = selection


def collect_run(run_dir: Path) -> dict[str, float | str]:
    sim, gene, report = _run_inputs(run_dir)
    row: dict[str, float | str] = {}
    for path, metrics, default in (
        (sim, SIM_METRICS, None),
        (gene, GENE_METRICS, None),
        (report, REPORT_METRICS, 0.0),
    ):
        values = read_metric_tsv(path)
        for key in sorted(metrics):
            value = values.get(key, default)
            if value is None:
                raise SystemExit(f"{path}: missing required metric {key!r}")
            if isinstance(value, str):
                raise SystemExit(f"{path}: {key}: invalid number {value!r}")
            if not math.isfinite(value):
                raise SystemExit(f"{path}: {key}: non-finite number {value}")
            row[key] = value
    return row


def summarize(panel: str, rows: list[dict[str, float | str]]) -> dict[str, float | int | str]:
    metric_values: dict[str, list[float]] = defaultdict(list)
    for row in rows:
        for key, value in row.items():
            if isinstance(value, (int, float)):
                metric_values[key].append(float(value))

    def avg(metric: str) -> float:
        return mean(metric_values[metric])

    def total(metric: str) -> int:
        value = sum(metric_values[metric])
        if not math.isfinite(value):
            raise SystemExit(f"{panel}: {metric}: non-finite sum")
        return int(round(value))

    return {
        "panel": panel,
        "runs": len(rows),
        "records_sum": total("assembly_records"),
        "full_contained_mean": avg("full_interval_or_truth_contained_recall"),
        "partial_full_mean": avg("partial_or_full_transcript_recall"),
        "mean_cov": avg("mean_transcript_coverage"),
        "kmer_recall": avg("kmer_recall"),
        "kmer_precision": avg("kmer_precision"),
        "chimeric": avg("path_chimeric_rate"),
        "uncontained_sum": total("uncontained_contigs"),
        "output_gene_groups_sum": total("output_gene_groups"),
        "gene_purity": avg("output_gene_group_purity"),
        "min_gene_purity": min(metric_values["output_gene_group_purity"]),
        "gene_merge_rate": avg("output_gene_group_merge_rate"),
        "max_gene_merge_rate": max(metric_values["output_gene_group_merge_rate"]),
        "truth_gene_split_rate": avg("truth_gene_split_rate"),
        "isoform_recall": avg("called_truth_transcript_recall"),
        "complete_multi_iso_gene": avg("multi_isoform_gene_complete_call_recall"),
        "same_gene_pair_recall": avg("same_truth_gene_pair_recall"),
        "same_output_gene_pair_precision": avg("same_output_gene_pair_precision"),
        "terminal_pair_links_sum": total("terminal_pair_links"),
        "intra_component_terminal_overlap_links_sum": total("intra_component_terminal_overlap_links"),
    }


def _tsv_bytes(rows: list[dict[str, float | int | str]], columns: list[str]) -> bytes:
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
    writer.writeheader()
    for row in rows:
        writer.writerow({column: format_value(row[column]) for column in columns})
    return handle.getvalue().encode("utf-8")


def _remove_empty_output(path: Path, fd: int) -> None:
    try:
        created = os.fstat(fd)
        entry = path.lstat()
        if entry.st_size == 0 and os.path.samestat(created, entry):
            path.unlink()
    except OSError:
        # Preserve the open error if the entry disappeared or cleanup failed.
        pass


def _write_tables(*tables: tuple[str, Path, list[dict[str, float | int | str]], list[str]]) -> None:
    try:
        prepared = []
        for flag, path, rows, columns in tables:
            prepared.append((flag, path, _tsv_bytes(rows, columns)))

        for flag, path, _ in prepared:
            path.parent.mkdir(parents=True, exist_ok=True)

        # Keep descriptors open during cleanup so their inodes cannot be reused.
        with ExitStack() as files, ExitStack() as cleanup:
            opened = []
            for flag, path, data in prepared:
                check_output_path(flag, path)
                mode = "ab" if path.exists() or path.is_symlink() else "xb"
                handle = files.enter_context(path.open(mode))
                if mode == "xb":
                    cleanup.callback(_remove_empty_output, path, handle.fileno())
                opened.append((flag, path, handle, data))
            cleanup.pop_all()
            for flag, path, handle, data in opened:
                handle.truncate(0)
                handle.write(data)
                handle.flush()
    except (OSError, RuntimeError, ValueError, csv.Error) as exc:
        reason = exc.strerror if isinstance(exc, OSError) and exc.strerror else str(exc)
        raise SystemExit(f"{flag} {path}: {reason}") from None


def write_tsv(path: Path, rows: list[dict[str, float | int | str]], columns: list[str]) -> None:
    _write_tables(("--out", path, rows, columns))


def main() -> None:
    parser = argparse.ArgumentParser(
        epilog="Two runs cannot share all three corresponding input files, even through links."
    )
    parser.add_argument("--base-dir", required=True, type=Path)
    parser.add_argument(
        "--panels", nargs="+", required=True,
        help="Unique nonblank panel labels in output order ('combined' is reserved).",
    )
    parser.add_argument(
        "--seeds", nargs="+", required=True, help="Unique nonblank seed labels in output order."
    )
    parser.add_argument("--runs-out", required=True, type=Path)
    parser.add_argument("--aggregate-out", required=True, type=Path)
    args = parser.parse_args()

    _check_labels("panel", args.panels)
    _check_labels("seed", args.seeds)
    if "combined" in args.panels:
        raise SystemExit("--panels: 'combined' is reserved for the aggregate row")

    runs = [
        (panel, seed, args.base_dir / panel / f"seed{seed}")
        for panel in args.panels
        for seed in args.seeds
    ]
    preflight_outputs(
        ("--runs-out", args.runs_out),
        ("--aggregate-out", args.aggregate_out),
        [path for _, _, run_dir in runs for path in _run_inputs(run_dir)],
    )
    _check_distinct_runs(runs)

    run_rows: list[dict[str, float | str]] = []
    panel_rows: dict[str, list[dict[str, float | str]]] = defaultdict(list)
    for panel, seed, run_dir in runs:
        row = collect_run(run_dir)
        row["panel"] = panel
        row["seed"] = seed
        run_rows.append(row)
        panel_rows[panel].append(row)

    run_columns = ["panel", "seed"] + sorted(SIM_METRICS | GENE_METRICS | REPORT_METRICS)
    aggregate_rows = [summarize(panel, panel_rows[panel]) for panel in args.panels]
    aggregate_rows.append(summarize("combined", run_rows))
    _write_tables(
        ("--runs-out", args.runs_out, run_rows, run_columns),
        ("--aggregate-out", args.aggregate_out, aggregate_rows, OUTPUT_COLUMNS),
    )


if __name__ == "__main__":
    main()
