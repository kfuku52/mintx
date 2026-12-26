#!/usr/bin/env python3
"""Compare cycle performance against explicit cycle-numbered snapshots."""

from __future__ import annotations

import argparse
import csv
import io
import math
import os
import statistics
from collections.abc import Collection
from pathlib import Path

if __package__:
    from . import mintx_metrics
else:
    import mintx_metrics


# Keep the original helpers available to callers of this module.
markdown_cell = mintx_metrics.markdown_cell
same_output_path = mintx_metrics.same_output_path
output_needs_path = mintx_metrics.output_needs_path
check_output_path = mintx_metrics.check_output_path


DEFAULT_METRICS = [
    "eval_full_interval_or_truth_contained_recall",
    "eval_interval_covered_75_recall",
    "eval_mean_transcript_coverage",
    "eval_full_transcript_kmer_recall",
    "eval_kmer_precision",
    "seconds",
    "peak_rss_bytes",
    "tool_output_bytes",
    "report_component_path_read_terminal_extended_paths",
    "report_component_path_read_terminal_extension_steps",
]

BASE_FIELDS = [
    "tool_label",
    "tool",
    "current_label",
    "previous_label",
    "baseline_cycle_label",
    "current_groups",
    "previous_groups",
    "baseline_cycle_groups",
    "source_paths",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog=(
            "If a delta, ratio, percentage, or percentage-point change overflows, "
            "only that cell is left blank."
        ),
    )
    parser.add_argument(
        "--snapshot",
        action="append",
        required=True,
        help=(
            "cycle snapshot in LABEL=PATH form. Labels must be unique. "
            "PATH may be a leaderboard.tsv, "
            "panel_summary.tsv, compare summary.tsv, or similar TSV. "
            "Every snapshot, even if unused, must have a tool or tool_label header. "
            "Each row uses tool_label if nonempty, otherwise tool. "
            "Within a snapshot, each label may have at most one distinct nonempty tool name. "
            "Tool labels and names are case-sensitive and matched exactly."
        ),
    )
    parser.add_argument("--out", type=mintx_metrics._file_path, required=True)
    parser.add_argument("--markdown-out", type=mintx_metrics._file_path)
    parser.add_argument(
        "--current-label",
        help="label to use as the current cycle; default is the last snapshot",
    )
    parser.add_argument(
        "--previous-label",
        help="label to compare as one cycle previous; default is the penultimate snapshot",
    )
    parser.add_argument(
        "--baseline-cycle-label",
        help="label to compare as the explicit numbered baseline cycle; default is the first snapshot",
    )
    parser.add_argument(
        "--ten-cycle-label",
        dest="baseline_cycle_label",
        help=argparse.SUPPRESS,
    )
    selection_help = "Repeat for multiple values. Exact duplicates are ignored, preserving first-seen order."
    parser.add_argument(
        "--tool-label",
        action="append",
        default=[],
        help=(
            f"Exact effective tool label to include. {selection_help} "
            "Defaults to sorted nonempty labels in the current snapshot. "
            "An explicit empty label includes metrics without a group summary."
        ),
    )
    parser.add_argument(
        "--metric",
        action="append",
        default=[],
        help=(
            f"Metric to compare. {selection_help} "
            "Metrics such as groups and label are rejected because their columns "
            "conflict with built-in fields. "
            "Defaults to a compact set of recall and resource metrics when present."
        ),
    )
    args = parser.parse_args()

    snapshot_paths: dict[str, Path] = {}
    for spec in args.snapshot:
        label, path = parse_snapshot_spec(spec)
        if label in snapshot_paths:
            raise SystemExit(f"duplicate snapshot label: {label!r}")
        snapshot_paths[label] = path

    preflight = preflight_outputs(args.out, args.markdown_out, snapshot_paths.values())

    snapshots = [read_snapshot(item) for item in snapshot_paths.items()]
    labels = list(snapshot_paths)
    current_label = args.current_label or labels[-1]
    previous_label = args.previous_label or (labels[-2] if len(labels) >= 2 else "")
    baseline_cycle_label = args.baseline_cycle_label or labels[0]
    snapshots_by_label = {snapshot.label: snapshot for snapshot in snapshots}
    require_labels(snapshots_by_label, [current_label, previous_label, baseline_cycle_label])

    metrics = selected_metrics(snapshots, args.metric)
    for metric in metrics:
        conflicts = [field for field in metric_fields(metric) if field in BASE_FIELDS]
        if conflicts:
            raise SystemExit(
                f"--metric {metric!r} conflicts with built-in fields: {', '.join(conflicts)}"
            )

    rows = comparison_rows(
        snapshots_by_label,
        current_label,
        previous_label,
        baseline_cycle_label,
        metrics,
        args.tool_label,
    )
    _write_reports(rows, metrics, out=args.out, markdown_out=args.markdown_out, preflight=preflight)
    mintx_metrics.print_output_path(args.out)
    if args.markdown_out:
        mintx_metrics.print_output_path(args.markdown_out)
    return 0


def preflight_outputs(
    out: Path, markdown_out: Path | None, inputs: Collection[Path]
) -> mintx_metrics.OutputSnapshots:
    return mintx_metrics.preflight_outputs(("--out", out), ("--markdown-out", markdown_out), inputs)


class Snapshot:
    def __init__(self, label: str, path: Path, rows: list[dict[str, str]]) -> None:
        self.label = label
        self.path = path
        self.rows = rows
        self._rows_by_tool = _group_by_tool(rows)
        self.by_tool = _summarize_groups(self._rows_by_tool, str(path))


def parse_snapshot_spec(spec: str) -> tuple[str, Path]:
    if "=" not in spec:
        raise SystemExit(f"snapshot must be LABEL=PATH: {spec}")
    label, raw_path = spec.split("=", 1)
    if not label or not raw_path:
        raise SystemExit(f"snapshot must be LABEL=PATH: {spec}")
    try:
        return label, mintx_metrics._file_path(raw_path)
    except argparse.ArgumentTypeError as exc:
        raise SystemExit(f"--snapshot: {exc}") from exc


def _diagnostic_path(path: str | Path) -> str:
    name = str(path)
    return name if name.isprintable() else repr(name)


def read_snapshot(spec: str | tuple[str, Path]) -> Snapshot:
    label, path = parse_snapshot_spec(spec) if isinstance(spec, str) else spec
    headers, rows = mintx_metrics.read_wide_tsv(path)
    if "tool" not in headers and "tool_label" not in headers:
        raise SystemExit(f"{_diagnostic_path(path)}: missing tool or tool_label header")
    return Snapshot(label, path, rows)


def summarize_by_tool(rows: list[dict[str, str]], source_path: str) -> dict[str, dict[str, object]]:
    return _summarize_groups(_group_by_tool(rows), source_path)


def _group_by_tool(rows: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        grouped.setdefault(tool_label(row), []).append(row)
    return grouped


def _summarize_groups(
    grouped: dict[str, list[dict[str, str]]], source_path: str
) -> dict[str, dict[str, object]]:
    out: dict[str, dict[str, object]] = {}
    for label, tool_rows in grouped.items():
        # An explicitly requested empty label has metrics but no summary.
        if not label:
            continue
        tools = sorted({row["tool"] for row in tool_rows if row.get("tool")})
        if len(tools) > 1:
            names = ", ".join(map(repr, tools))
            raise SystemExit(
                f"{_diagnostic_path(source_path)}: tool_label {label!r} has conflicting tools: {names}"
            )
        summary: dict[str, object] = {
            "tool_label": label,
            "tool": tools[0] if tools else "",
            "groups": len(tool_rows),
            "source_paths": sorted(
                {
                    source
                    for row in tool_rows
                    for source in source_path_values(row, source_path)
                    if source
                }
            ),
        }
        out[label] = summary
    return out


def require_labels(snapshots_by_label: dict[str, Snapshot], labels: list[str]) -> None:
    missing = [label for label in labels if label and label not in snapshots_by_label]
    if missing:
        raise SystemExit(f"unknown cycle label(s): {', '.join(missing)}")


def selected_metrics(snapshots: list[Snapshot], requested: list[str]) -> list[str]:
    if requested:
        return list(dict.fromkeys(requested))
    return [
        metric
        for metric in DEFAULT_METRICS
        if any(
            metric_value(row, metric) is not None
            for snapshot in snapshots
            for row in snapshot.rows
        )
    ]


def comparison_rows(
    snapshots_by_label: dict[str, Snapshot],
    current_label: str,
    previous_label: str,
    baseline_cycle_label: str,
    metrics: list[str],
    requested_tool_labels: list[str],
) -> list[dict[str, str]]:
    current = snapshots_by_label[current_label]
    tool_labels = list(dict.fromkeys(requested_tool_labels)) or sorted(current.by_tool)
    out = []
    for label in tool_labels:
        row: dict[str, str] = {
            "tool_label": label,
            "tool": tool_name(
                snapshots_by_label,
                label,
                current_label,
                previous_label,
                baseline_cycle_label,
            ),
            "current_label": current_label,
            "previous_label": previous_label,
            "baseline_cycle_label": baseline_cycle_label,
            "current_groups": group_count(snapshots_by_label[current_label], label),
            "previous_groups": group_count(snapshots_by_label[previous_label], label) if previous_label else "",
            "baseline_cycle_groups": group_count(snapshots_by_label[baseline_cycle_label], label),
            "source_paths": source_paths(
                snapshots_by_label,
                label,
                current_label,
                previous_label,
                baseline_cycle_label,
            ),
        }
        for metric in metrics:
            current_value = snapshot_metric(snapshots_by_label[current_label], label, metric)
            previous_value = (
                snapshot_metric(snapshots_by_label[previous_label], label, metric)
                if previous_label
                else None
            )
            baseline_cycle_value = snapshot_metric(
                snapshots_by_label[baseline_cycle_label],
                label,
                metric,
            )
            row[f"current_{metric}"] = format_number(current_value)
            row[f"previous_{metric}"] = format_number(previous_value)
            row[f"delta_vs_previous_{metric}"] = format_delta(current_value, previous_value)
            row[f"ratio_vs_previous_{metric}"] = format_ratio(current_value, previous_value)
            row[f"baseline_cycle_{metric}"] = format_number(baseline_cycle_value)
            row[f"delta_vs_baseline_cycle_{metric}"] = format_delta(
                current_value,
                baseline_cycle_value,
            )
            row[f"ratio_vs_baseline_cycle_{metric}"] = format_ratio(
                current_value,
                baseline_cycle_value,
            )
        out.append(row)
    return out


def tool_name(
    snapshots_by_label: dict[str, Snapshot],
    tool: str,
    *cycle_labels: str,
) -> str:
    for cycle_label in cycle_labels:
        if not cycle_label:
            continue
        summary = snapshots_by_label[cycle_label].by_tool.get(tool)
        if summary and summary.get("tool"):
            return str(summary["tool"])
    return ""


def group_count(snapshot: Snapshot, tool: str) -> str:
    summary = snapshot.by_tool.get(tool)
    return str(summary["groups"]) if summary else "0"


def source_paths(
    snapshots_by_label: dict[str, Snapshot],
    tool: str,
    *cycle_labels: str,
) -> str:
    paths = set()
    for cycle_label in cycle_labels:
        if not cycle_label:
            continue
        summary = snapshots_by_label[cycle_label].by_tool.get(tool)
        if summary:
            paths.update(str(path) for path in summary.get("source_paths", []))
    return ",".join(sorted(paths))


def snapshot_metric(snapshot: Snapshot, tool: str, metric: str) -> float | None:
    values = [
        value
        for row in snapshot._rows_by_tool.get(tool, ())
        for value in [metric_value(row, metric)]
        if value is not None
    ]
    return statistics.mean(values) if values else None


def tool_label(row: dict[str, str]) -> str:
    return row.get("tool_label") or row.get("tool") or ""


def source_path_values(row: dict[str, str], fallback: str) -> list[str]:
    values = []
    for key in ["source_paths", "_source_paths", "_summary_path", "_source_path"]:
        value = row.get(key, "")
        if value:
            values.extend(part for part in value.split(",") if part)
    return values or [fallback]


def metric_value(row: dict[str, str], metric: str) -> float | None:
    for key in metric_keys(metric):
        value = parse_float(row.get(key))
        if value is not None:
            return value
    return None


def metric_keys(metric: str) -> list[str]:
    keys = [metric, f"mean_{metric}", f"{metric}_mean"]
    if metric.startswith("report_"):
        stripped = metric.removeprefix("report_")
        keys.extend([stripped, f"mean_{stripped}", f"{stripped}_mean"])
    return keys


def parse_float(value: object | None) -> float | None:
    if value in (None, ""):
        return None
    try:
        parsed = float(value)
    except (TypeError, ValueError):
        return None
    return parsed if math.isfinite(parsed) else None


def first_nonempty(rows: list[dict[str, str]], key: str) -> str:
    for row in rows:
        value = row.get(key, "")
        if value:
            return value
    return ""


def format_number(value: float | None) -> str:
    return f"{value:.12g}" if value is not None and math.isfinite(value) else ""


def format_delta(current: float | None, baseline: float | None) -> str:
    if current is None or baseline is None:
        return ""
    return format_number(current - baseline)


def format_ratio(current: float | None, baseline: float | None) -> str:
    if current is None or baseline in (None, 0.0):
        return ""
    return format_number(current / baseline)


def metric_fields(metric: str) -> list[str]:
    return [
        f"current_{metric}",
        f"previous_{metric}",
        f"delta_vs_previous_{metric}",
        f"ratio_vs_previous_{metric}",
        f"baseline_cycle_{metric}",
        f"delta_vs_baseline_cycle_{metric}",
        f"ratio_vs_baseline_cycle_{metric}",
    ]


def _write_reports(
    rows: list[dict[str, str]],
    metrics: list[str],
    *,
    out: Path | None = None,
    markdown_out: Path | None = None,
    preflight: mintx_metrics.OutputSnapshots | None = None,
) -> None:
    prepared = []
    for flag, path, render in (
        ("--out", out, _render_tsv),
        ("--markdown-out", markdown_out, _render_markdown),
    ):
        if path is None:
            continue
        try:
            data = render(rows, metrics).encode("utf-8")
        except (UnicodeError, csv.Error) as exc:
            raise SystemExit(f"{flag} {path}: {exc}") from None
        prepared.append((flag, path, data))
    mintx_metrics.write_prepared_outputs(*prepared, preflight=preflight)


def write_tsv(path: Path, rows: list[dict[str, str]], metrics: list[str]) -> None:
    _write_reports(rows, metrics, out=path)


def write_markdown(path: Path, rows: list[dict[str, str]], metrics: list[str]) -> None:
    _write_reports(rows, metrics, markdown_out=path)


def _render_tsv(rows: list[dict[str, str]], metrics: list[str]) -> str:
    fields = [field for metric in metrics for field in metric_fields(metric)]
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(
        handle,
        delimiter="\t",
        fieldnames=BASE_FIELDS + fields,
        extrasaction="ignore",
    )
    writer.writeheader()
    writer.writerows(rows)
    return handle.getvalue()


def _render_markdown(rows: list[dict[str, str]], metrics: list[str]) -> str:
    current_label = markdown_header_label(rows, "current_label", "current")
    previous_label = markdown_header_label(rows, "previous_label", "previous")
    baseline_cycle_label = markdown_header_label(
        rows,
        "baseline_cycle_label",
        "baseline cycle",
    )
    lines = [
        (
            f"| tool | metric | {baseline_cycle_label} | {previous_label} | "
            f"{current_label} | delta vs {previous_label} | delta vs {baseline_cycle_label} |"
        ),
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    for row in rows:
        for metric in metrics:
            lines.append(
                "| {tool} | {metric} | {baseline} | {previous} | {current} | {delta_previous} | {delta_baseline} |".format(
                    tool=markdown_cell(row["tool_label"]),
                    metric=markdown_cell(metric),
                    baseline=markdown_value(metric, row.get(f"baseline_cycle_{metric}", "")),
                    previous=markdown_value(metric, row.get(f"previous_{metric}", "")),
                    current=markdown_value(metric, row.get(f"current_{metric}", "")),
                    delta_previous=markdown_delta(metric, row.get(f"delta_vs_previous_{metric}", "")),
                    delta_baseline=markdown_delta(
                        metric,
                        row.get(f"delta_vs_baseline_cycle_{metric}", ""),
                    ),
                )
            )
    return os.linesep.join(lines) + os.linesep


def markdown_header_label(rows: list[dict[str, str]], key: str, fallback: str) -> str:
    for row in rows:
        label = row.get(key, "")
        if label:
            return markdown_cell(label)
    return fallback


def markdown_value(metric: str, raw: str) -> str:
    value = parse_float(raw)
    if value is None:
        return ""
    if metric.endswith("_bytes") or metric in {"peak_rss_bytes", "tool_output_bytes"}:
        return format_bytes(value)
    if metric == "seconds":
        return f"{value:.3g}s"
    if is_fraction_metric(metric):
        percent = 100 * value
        return f"{percent:.1f}%" if math.isfinite(percent) else ""
    if float(value).is_integer():
        return str(int(value))
    return f"{value:.4g}"


def markdown_delta(metric: str, raw: str) -> str:
    value = parse_float(raw)
    if value is None:
        return ""
    if metric.endswith("_bytes") or metric in {"peak_rss_bytes", "tool_output_bytes"}:
        return signed(format_bytes(abs(value)), value)
    if metric == "seconds":
        return signed(f"{abs(value):.3g}s", value)
    if is_fraction_metric(metric):
        points = 100 * value
        return signed(f"{abs(points):.1f} pp", value) if math.isfinite(points) else ""
    if float(value).is_integer():
        return signed(str(int(abs(value))), value)
    return signed(f"{abs(value):.4g}", value)


def format_bytes(value: float) -> str:
    units = ["B", "KiB", "MiB", "GiB"]
    scaled = value
    unit = units[0]
    for unit in units:
        if abs(scaled) < 1024 or unit == units[-1]:
            break
        scaled /= 1024.0
    return f"{scaled:.3g} {unit}"


def signed(text: str, value: float) -> str:
    if math.isclose(value, 0.0, abs_tol=1e-12):
        return "0"
    return f"+{text}" if value > 0 else f"-{text}"


def is_fraction_metric(metric: str) -> bool:
    return any(
        token in metric
        for token in [
            "recall",
            "coverage",
            "precision",
            "fraction",
            "rate",
            "conversion",
            "gap",
        ]
    )


if __name__ == "__main__":
    raise SystemExit(main())
