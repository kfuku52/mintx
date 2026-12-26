#!/usr/bin/env python3
"""Compare cycle performance against explicit cycle-numbered snapshots."""

from __future__ import annotations

import argparse
import csv
import math
import re
import stat
import statistics
import tempfile
from collections.abc import Collection
from pathlib import Path

if __package__:
    from .mintx_metrics import output_conflict, read_wide_tsv
else:
    from mintx_metrics import output_conflict, read_wide_tsv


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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--snapshot",
        action="append",
        required=True,
        help=(
            "cycle snapshot in LABEL=PATH form. Labels must be unique. "
            "PATH may be a leaderboard.tsv, "
            "panel_summary.tsv, compare summary.tsv, or similar TSV."
        ),
    )
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--markdown-out", type=Path)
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
            f"Exact tool_label to include. {selection_help} "
            "Defaults to sorted labels in the current snapshot."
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

    preflight_outputs(args.out, args.markdown_out, snapshot_paths.values())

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
    write_tsv(args.out, rows, metrics)
    if args.markdown_out:
        write_markdown(args.markdown_out, rows, metrics)
    print(args.out)
    if args.markdown_out:
        print(args.markdown_out)
    return 0


def same_output_path(left: Path, right: Path) -> bool:
    if left == right:
        return True
    if len(left.parts) != len(right.parts):
        return False

    # Compare existing prefixes by inode. For missing components, only case
    # or Unicode differences need a lookup on the destination filesystem.
    ambiguous = []
    while not left.exists() and not right.exists():
        a, b = left.name, right.name
        if a != b:
            if a.isascii() and b.isascii() and a.lower() != b.lower():
                return False
            ambiguous.append((a, b))
        left, right = left.parent, right.parent

    if not (left.exists() and right.exists() and left.samefile(right)):
        return False
    if ambiguous and not left.is_dir():
        return False
    for a, b in ambiguous:
        with tempfile.TemporaryDirectory(dir=left) as tmp:
            (Path(tmp) / a).touch(exist_ok=False)
            if not (Path(tmp) / b).exists():
                return False
    return True


def output_needs_path(output: Path, other: Path) -> bool:
    target = output.resolve()
    candidate = other.resolve()
    required = {target, *target.parents}
    # mkdir still needs "new" in "new/../report", even though resolve drops it.
    if ".." in output.parts:
        required.update(parent.resolve() for parent in output.parents)
    return any(same_output_path(candidate, path) for path in required)


def check_output_path(flag: str, path: Path) -> None:
    # mkdir can create missing parents, but cannot replace a dangling link.
    for parent in path.parents:
        if parent.is_dir():
            break
        # A missing component before ".." can hide an existing file or link.
        if ".." in parent.parts:
            parent = parent.parent.resolve() / parent.name
        if (parent.exists() or parent.is_symlink()) and not parent.is_dir():
            raise SystemExit(f"{flag} {path}: {parent} is not a directory")

    target = path.resolve()
    if path.is_symlink() and not target.parent.is_dir():
        raise SystemExit(f"{flag} {path}: {target.parent} is not a directory")
    # stat the supplied path to catch invalid components inside symlinks.
    # Creating missing parents can also make a path through ".." reachable.
    for destination in (path, target):
        try:
            mode = destination.stat().st_mode
        except FileNotFoundError:
            continue
        if not stat.S_ISREG(mode):
            raise SystemExit(f"{flag} {path} is not a regular file")
        break


def preflight_outputs(out: Path, markdown_out: Path | None, inputs: Collection[Path]) -> None:
    outputs = [("--out", out)]
    if markdown_out is not None:
        outputs.append(("--markdown-out", markdown_out))

    try:
        for flag, path in outputs:
            conflict = output_conflict(path, inputs, output_flag=flag)
            if conflict:
                raise SystemExit(conflict)
        if markdown_out is not None and (
            output_conflict(markdown_out, [out])
            or output_needs_path(markdown_out, out)
            or output_needs_path(out, markdown_out)
        ):
            raise SystemExit(f"--markdown-out {markdown_out} conflicts with --out {out}")

        for flag, path in outputs:
            check_output_path(flag, path)
    except (OSError, RuntimeError) as exc:
        reason = exc.strerror if isinstance(exc, OSError) else str(exc)
        raise SystemExit(f"{flag} {path}: {reason}") from None


class Snapshot:
    def __init__(self, label: str, path: Path, rows: list[dict[str, str]]) -> None:
        self.label = label
        self.path = path
        self.rows = rows
        self.by_tool = summarize_by_tool(rows, str(path))


def parse_snapshot_spec(spec: str) -> tuple[str, Path]:
    if "=" not in spec:
        raise SystemExit(f"snapshot must be LABEL=PATH: {spec}")
    label, raw_path = spec.split("=", 1)
    if not label or not raw_path:
        raise SystemExit(f"snapshot must be LABEL=PATH: {spec}")
    return label, Path(raw_path)


def read_snapshot(spec: str | tuple[str, Path]) -> Snapshot:
    label, path = parse_snapshot_spec(spec) if isinstance(spec, str) else spec
    _, rows = read_wide_tsv(path)
    return Snapshot(label, path, rows)


def summarize_by_tool(rows: list[dict[str, str]], source_path: str) -> dict[str, dict[str, object]]:
    grouped: dict[str, list[dict[str, str]]] = {}
    for row in rows:
        label = tool_label(row)
        if label:
            grouped.setdefault(label, []).append(row)

    out: dict[str, dict[str, object]] = {}
    for label, tool_rows in grouped.items():
        summary: dict[str, object] = {
            "tool_label": label,
            "tool": first_nonempty(tool_rows, "tool"),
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
        for row in snapshot.rows
        if tool_label(row) == tool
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
    return f"{value:.12g}" if value is not None else ""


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


def write_tsv(path: Path, rows: list[dict[str, str]], metrics: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [field for metric in metrics for field in metric_fields(metric)]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=BASE_FIELDS + fields,
            extrasaction="ignore",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_markdown(path: Path, rows: list[dict[str, str]], metrics: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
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
    path.write_text("\n".join(lines) + "\n")


def markdown_cell(text: str) -> str:
    text = re.sub(r"\r\n?|\n", "<br>", text)
    # Double only the backslashes before a pipe, then escape the pipe itself.
    return re.sub(r"(?<!\\)(\\*)\|", r"\1\1\\|", text)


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
        return f"{100 * value:.1f}%"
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
        return signed(f"{abs(100 * value):.1f} pp", value)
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
