#!/usr/bin/env python3
import argparse
import math
import os
from pathlib import Path

if __package__:
    from . import mintx_metrics
else:
    import mintx_metrics


DEFAULT_COLUMNS = [
    ("cycle", "cycle", "{}"),
    ("measured_cycle", "measured cycle", "{}"),
    ("mean_seconds", "mean seconds", "{:.3f}"),
    ("mean_peak_rss_mb", "mean RSS MB", "{:.1f}"),
    ("mean_full_contained", "full+contained", "{:.4f}"),
    ("mean_path_full", "path full", "{:.4f}"),
    ("mean_truth_contained", "truth contained", "{:.4f}"),
    ("mean_mean_transcript_coverage", "mean transcript coverage", "{:.4f}"),
    ("mean_kmer_recall", "k-mer recall", "{:.4f}"),
    ("mean_kmer_precision", "k-mer precision", "{:.4f}"),
    ("mean_uncontained", "uncontained", "{:.2f}"),
    ("mean_chimeric_rate", "chimeric rate", "{:.4f}"),
    ("mean_read_terminal_ms", "read-terminal ms", "{:.1f}"),
    ("mean_boundary_join_ms", "boundary ms", "{:.1f}"),
]

ALIASES = {
    "cycle": ["reported_cycle"],
    "measured_cycle": ["measurement_cycle_num", "reported_cycle_num"],
    "mean_full_contained": ["mean_full_plus_contained"],
    "mean_mean_transcript_coverage": ["mean_transcript_coverage"],
    "mean_uncontained": ["mean_uncontained_contigs"],
    "mean_chimeric_rate": ["mean_path_chimeric_rate"],
    "mean_assembly_records": ["mean_records"],
    "mean_assembly_bases": ["mean_bases"],
    "mean_assembly_n50": ["mean_n50"],
    "mean_read_terminal_ms": ["mean_read_terminal_extend_ms"],
}


def read_aggregate(path):
    _, rows = mintx_metrics.read_wide_tsv(path)
    if not rows:
        raise SystemExit(f"{path}: no aggregate rows")
    return rows[0]


def apply_cycle_overrides(rows, overrides):
    for override in overrides:
        try:
            index_text, cycle, measured_cycle = override.split(":", 2)
            row_idx = int(index_text) - 1
        except ValueError as exc:
            raise SystemExit(
                f"invalid --override-cycle {override!r}; expected ROW:CYCLE:MEASURED"
            ) from exc
        if row_idx < 0 or row_idx >= len(rows):
            raise SystemExit(
                f"invalid --override-cycle {override!r}; row {row_idx + 1} is out of range"
            )
        rows[row_idx]["cycle"] = cycle
        rows[row_idx]["measured_cycle"] = measured_cycle
        rows[row_idx]["reported_cycle"] = cycle
        rows[row_idx]["measurement_cycle_num"] = measured_cycle


def format_value(row, key, fmt):
    for column in (key, *ALIASES.get(key, ())):
        value = row.get(column, "")
        if value != "":
            break
    else:
        return ""
    if fmt == "{}":
        return mintx_metrics.markdown_cell(value)
    try:
        number = float(value)
    except ValueError:
        raise ValueError(f"{column}: invalid number {value!r}") from None
    if not math.isfinite(number):
        raise ValueError(f"{column}: non-finite number {value!r}")
    return fmt.format(number)


def render_markdown(rows, paths=None):
    headers = [label for _key, label, _fmt in DEFAULT_COLUMNS]
    aligns = ["---"] + ["---:"] * (len(headers) - 1)
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(aligns) + " |",
    ]
    for index, row in enumerate(rows):
        try:
            values = [format_value(row, key, fmt) for key, _label, fmt in DEFAULT_COLUMNS]
        except ValueError as exc:
            if paths is None:
                raise
            raise SystemExit(f"{paths[index]}: {exc}") from None
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def _file_path(value):
    # Path would silently turn "report/" or "report/." into "report".
    if os.path.basename(value) in ("", ".", "..") or "\0" in value:
        raise argparse.ArgumentTypeError(f"expected a file path, got {value!r}")
    return Path(value)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Render numbered cycle aggregate TSV rows as a Markdown comparison table."
    )
    parser.add_argument(
        "aggregates",
        nargs="+",
        type=_file_path,
        help=(
            "aggregate_comparison.tsv files in report order. Validate the entire TSV "
            "but render only the first data row of each file."
        ),
    )
    parser.add_argument(
        "--out",
        type=_file_path,
        help="optional output path; defaults to stdout",
    )
    parser.add_argument(
        "--override-cycle",
        action="append",
        default=[],
        metavar="ROW:CYCLE:MEASURED",
        help=(
            "override a 1-based row's reported cycle and measured cycle, useful "
            "when a tooling cycle reuses the previous assembler measurement"
        ),
    )
    return parser.parse_args()


def main():
    args = parse_args()
    if args.out is not None:
        preflight = mintx_metrics.preflight_outputs(
            ("--out", args.out), ("", None), args.aggregates
        )
    rows = [read_aggregate(path) for path in args.aggregates]
    apply_cycle_overrides(rows, args.override_cycle)
    table = render_markdown(rows, args.aggregates)
    try:
        # Validate UTF-8 in both modes, even if stdout accepts surrogate escapes.
        data = (table + "\n").encode("utf-8")
        if args.out is None:
            print(table)
            return
    except UnicodeError as exc:
        destination = f"--out {args.out}" if args.out else "stdout"
        raise SystemExit(f"{destination}: {exc}") from None
    mintx_metrics.write_prepared_outputs(("--out", args.out, data), preflight=preflight)


if __name__ == "__main__":
    main()
