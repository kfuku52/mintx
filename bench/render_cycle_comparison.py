#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path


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
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit(f"{path}: no aggregate rows")
    return rows[0]


def format_value(row, key, fmt):
    value = row.get(key, "")
    if value == "":
        for alias in ALIASES.get(key, []):
            value = row.get(alias, "")
            if value != "":
                break
    if value == "":
        return ""
    if fmt == "{}":
        return value
    return fmt.format(float(value))


def render_markdown(rows):
    headers = [label for _key, label, _fmt in DEFAULT_COLUMNS]
    aligns = ["---"] + ["---:"] * (len(headers) - 1)
    lines = [
        "| " + " | ".join(headers) + " |",
        "| " + " | ".join(aligns) + " |",
    ]
    for row in rows:
        values = [format_value(row, key, fmt) for key, _label, fmt in DEFAULT_COLUMNS]
        lines.append("| " + " | ".join(values) + " |")
    return "\n".join(lines)


def parse_args():
    parser = argparse.ArgumentParser(
        description="Render numbered cycle aggregate TSV rows as a Markdown comparison table."
    )
    parser.add_argument(
        "aggregates",
        nargs="+",
        type=Path,
        help="aggregate_comparison.tsv files, in the order to report",
    )
    parser.add_argument(
        "--out",
        type=Path,
        help="optional output path; defaults to stdout",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    rows = [read_aggregate(path) for path in args.aggregates]
    table = render_markdown(rows)
    if args.out:
        args.out.write_text(table + "\n")
    else:
        print(table)


if __name__ == "__main__":
    main()
