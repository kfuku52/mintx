#!/usr/bin/env python3
"""Run MinTx default-feature ablations across existing simulated read sets."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
COMPARE_SCRIPT = SCRIPT_DIR / "compare.py"

METRIC_FIELDS = [
    ("seconds", "seconds"),
    ("rss_mib", "peak_rss_bytes"),
    ("full_contained", "eval_full_interval_or_truth_contained_recall"),
    ("partial_full", "eval_partial_or_full_transcript_recall"),
    ("mean_cov", "eval_mean_transcript_coverage"),
    ("full_kmer", "eval_full_transcript_kmer_recall"),
    ("precision", "eval_kmer_precision"),
    ("uncontained", "eval_uncontained_contigs"),
    ("records", "assembly_records"),
    ("bases", "assembly_bases"),
    ("status", "status"),
    ("replay_status", "read_terminal_mate_union_rescue_replay_status"),
    (
        "terminal_pruned",
        "read_terminal_mate_union_rescue_replay_terminal_kmer_contained_output_pruned_records",
    ),
    (
        "path_pruned",
        "read_terminal_mate_union_rescue_replay_path_overlap_alternative_output_pruned_records",
    ),
    (
        "tail_pruned",
        "read_terminal_mate_union_rescue_replay_tail_alternative_output_pruned_records",
    ),
]

VARIANTS = {
    "default": (),
    "no_terminal": (
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-terminal-kmer-contained-output-records",
    ),
    "no_path": (
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-path-overlap-alternative-output-records",
    ),
    "no_tail": (
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-tail-alternative-output-records",
    ),
    "no_terminal_no_path": (
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-terminal-kmer-contained-output-records",
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-path-overlap-alternative-output-records",
    ),
    "no_terminal_no_tail": (
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-terminal-kmer-contained-output-records",
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-tail-alternative-output-records",
    ),
    "no_path_no_tail": (
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-path-overlap-alternative-output-records",
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-tail-alternative-output-records",
    ),
    "no_recent_prunes": (
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-terminal-kmer-contained-output-records",
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-path-overlap-alternative-output-records",
        "--no-mintx-component-read-terminal-mate-union-rescue-replay-drop-tail-alternative-output-records",
    ),
}


@dataclass(frozen=True)
class Dataset:
    label: str
    directory: Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dataset",
        action="append",
        default=[],
        metavar="LABEL=DIR",
        help=(
            "existing simulated read directory containing reads_1.fq, "
            "reads_2.fq, and reads.transcripts.fa; repeatable"
        ),
    )
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="./target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--eval-k", default="25")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    datasets = [parse_dataset(spec) for spec in args.dataset]
    if not datasets:
        raise SystemExit("at least one --dataset LABEL=DIR is required")

    outdir = Path(args.outdir)
    commands: list[list[str]] = []
    for dataset in datasets:
        validate_dataset(dataset)
        for variant, extra_args in VARIANTS.items():
            commands.append(
                compare_command(
                    dataset,
                    variant,
                    outdir,
                    mintx_bin=args.mintx_bin,
                    eval_k=args.eval_k,
                    extra_args=extra_args,
                )
            )

    if args.dry_run:
        write_dry_run(outdir, commands)
        return 0

    for command in commands:
        print("RUN", " ".join(command), flush=True)
        subprocess.run(command, check=True)
    write_summary(outdir, datasets)
    return 0


def parse_dataset(spec: str) -> Dataset:
    if "=" not in spec:
        raise SystemExit(f"--dataset must be LABEL=DIR, got {spec!r}")
    label, directory = spec.split("=", 1)
    if not label:
        raise SystemExit(f"dataset label is empty in {spec!r}")
    return Dataset(label=label, directory=Path(directory))


def validate_dataset(dataset: Dataset) -> None:
    missing = [
        path.name
        for path in [
            dataset.directory / "reads_1.fq",
            dataset.directory / "reads_2.fq",
            dataset.directory / "reads.transcripts.fa",
        ]
        if not path.exists()
    ]
    if missing:
        raise SystemExit(
            f"{dataset.label}: missing required files in {dataset.directory}: "
            + ", ".join(missing)
        )


def compare_command(
    dataset: Dataset,
    variant: str,
    outdir: Path,
    *,
    mintx_bin: str,
    eval_k: str,
    extra_args: tuple[str, ...],
) -> list[str]:
    run_dir = outdir / dataset.label / variant
    return [
        sys.executable,
        str(COMPARE_SCRIPT),
        "--left",
        str(dataset.directory / "reads_1.fq"),
        "--right",
        str(dataset.directory / "reads_2.fq"),
        "--truth",
        str(dataset.directory / "reads.transcripts.fa"),
        "--outdir",
        str(run_dir),
        "--tools",
        "mintx",
        "--mintx-bin",
        mintx_bin,
        "--mintx-component-read-terminal-mate-union-preset",
        "one-ended-full-chase-additive",
        "--eval-k",
        str(eval_k),
        *extra_args,
    ]


def write_dry_run(outdir: Path, commands: list[list[str]]) -> None:
    outdir.mkdir(parents=True, exist_ok=True)
    with (outdir / "commands.sh").open("w") as handle:
        for command in commands:
            handle.write(" ".join(shell_quote(part) for part in command) + "\n")


def shell_quote(value: str) -> str:
    if not value:
        return "''"
    if all(ch.isalnum() or ch in "./_-=:" for ch in value):
        return value
    return "'" + value.replace("'", "'\"'\"'") + "'"


def write_summary(outdir: Path, datasets: list[Dataset]) -> None:
    rows = []
    for dataset in datasets:
        parsed = {}
        for variant in VARIANTS:
            path = outdir / dataset.label / variant / "summary.tsv"
            with path.open() as handle:
                row = next(csv.DictReader(handle, delimiter="\t"))
            parsed[variant] = normalize_row(dataset.label, variant, row)
        base = parsed["default"]
        for variant in VARIANTS:
            row = parsed[variant]
            add_deltas(row, base)
            rows.append(row)

    fieldnames = [
        "dataset",
        "variant",
        "status",
        "replay_status",
        "seconds",
        "rss_mib",
        "full_contained",
        "partial_full",
        "mean_cov",
        "full_kmer",
        "precision",
        "uncontained",
        "records",
        "bases",
        "terminal_pruned",
        "path_pruned",
        "tail_pruned",
        "delta_full_contained",
        "delta_partial_full",
        "delta_mean_cov",
        "delta_full_kmer",
        "delta_precision",
        "delta_uncontained",
        "delta_records",
        "delta_bases",
    ]
    with (outdir / "combined_ablation_summary.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def normalize_row(dataset: str, variant: str, row: dict[str, str]) -> dict[str, str]:
    out = {"dataset": dataset, "variant": variant}
    for out_key, in_key in METRIC_FIELDS:
        value = row.get(in_key, "")
        if out_key == "rss_mib" and value:
            value = f"{int(value) / 1024 / 1024:.1f}"
        out[out_key] = value
    return out


def add_deltas(row: dict[str, str], base: dict[str, str]) -> None:
    for key in [
        "full_contained",
        "partial_full",
        "mean_cov",
        "full_kmer",
        "precision",
    ]:
        row[f"delta_{key}"] = f"{float(row[key]) - float(base[key]):.6g}"
    for key in ["uncontained", "records", "bases"]:
        row[f"delta_{key}"] = str(int(float(row[key])) - int(float(base[key])))


if __name__ == "__main__":
    raise SystemExit(main())
