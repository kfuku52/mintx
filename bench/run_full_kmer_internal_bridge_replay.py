#!/usr/bin/env python3
"""Run the full-kmer internal bridge replay diagnostic pipeline."""

from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    targets = args.outdir / "full_kmer_internal_bridge_targets.tsv"
    target_summary = args.outdir / "full_kmer_internal_bridge_targets.summary.tsv"
    pair_windows = args.outdir / "pair_windows.tsv"
    pair_summary = args.outdir / "pair_windows.summary.tsv"
    local_walks = args.outdir / "local_walks.tsv"
    local_summary = args.outdir / "local_walks.summary.tsv"
    selected = args.outdir / "selected.tsv"
    replay = args.outdir / "replay.fa"
    applied = args.outdir / "applied.tsv"
    applied_summary = args.outdir / "applied.summary.tsv"
    eval_out = args.outdir / "replay.eval.tsv"
    baseline_eval_out = args.outdir / "baseline.eval.tsv"
    gene_eval_out = args.outdir / "replay.gene_isoform_eval.tsv"
    guard_delta_out = args.outdir / "replay.delta.tsv"
    guard_summary_out = args.outdir / "replay.delta.summary.tsv"
    assembly_guard_summary_out = args.outdir / "replay.assembly_delta.summary.tsv"

    commands = [
        summarize_targets_command(args, targets, target_summary),
        pair_windows_command(args, targets, pair_windows, pair_summary),
        local_walk_command(args, pair_windows, local_walks, local_summary, selected),
        materialize_command(args, selected, replay, applied, applied_summary),
    ]
    if args.truth:
        commands.extend(
            [
                evaluate_command(args, replay, eval_out, "replay"),
                gene_eval_command(args, replay, gene_eval_out),
            ]
        )
        if args.guard_assembly_deltas:
            commands.extend(
                [
                    evaluate_command(args, args.assembly, baseline_eval_out, "baseline"),
                    guard_assembly_delta_command(
                        args,
                        baseline_eval_out,
                        eval_out,
                        assembly_guard_summary_out,
                    ),
                ]
            )
        if args.guard_deltas:
            commands.append(
                guard_delta_command(
                    args,
                    targets,
                    applied,
                    guard_delta_out,
                    guard_summary_out,
                )
            )

    rows = []
    for name, cmd in commands:
        proc = subprocess.run(cmd, text=True)
        rows.append(
            {
                "step": name,
                "returncode": str(proc.returncode),
                "command": " ".join(cmd),
            }
        )
        if proc.returncode != 0:
            write_tsv(args.outdir / "pipeline.tsv", rows, ["step", "returncode", "command"])
            return proc.returncode

    write_tsv(args.outdir / "pipeline.tsv", rows, ["step", "returncode", "command"])
    write_summary(
        args,
        target_summary,
        pair_summary,
        local_summary,
        applied_summary,
        eval_out,
        gene_eval_out,
        guard_summary_out,
        assembly_guard_summary_out,
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--per-transcript", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--truth", type=Path)
    parser.add_argument("--tool", default="mintx")
    parser.add_argument("--label", default="replay")
    parser.add_argument("--min-gap-bases", type=int, default=20)
    parser.add_argument("--min-interval-coverage", type=float, default=0.60)
    parser.add_argument("--min-kmer-coverage", type=float, default=0.90)
    parser.add_argument(
        "--target-partial-action",
        action="append",
        default=["stitch_or_bridge_internal"],
        help=(
            "partial_completion_action to pass to summarize_partial_bridge_targets.py; "
            "repeat to allow multiple actions"
        ),
    )
    parser.add_argument(
        "--target-full-kmer-only",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="require target transcripts to be full-kmer covered",
    )
    parser.add_argument("--pair-min-anchor", type=int, default=8)
    parser.add_argument("--pair-max-anchor", type=int, default=16)
    parser.add_argument("--pair-max-left-offset", type=int, default=120)
    parser.add_argument("--pair-max-right-offset", type=int, default=120)
    parser.add_argument("--pair-max-windows-per-target", type=int, default=5)
    parser.add_argument("--pair-min-support", type=int, default=1)
    parser.add_argument("--walk-k", type=int, default=21)
    parser.add_argument("--min-path-edge-count", type=int, default=1)
    parser.add_argument("--ready-min-path-edge-count", type=int, default=1)
    parser.add_argument("--max-states", type=int, default=200000)
    parser.add_argument("--max-paths", type=int, default=50)
    parser.add_argument(
        "--materialize-output-name-mode",
        choices=["legacy", "endpoint-gene-majority"],
        default="legacy",
    )
    parser.add_argument(
        "--guard-deltas",
        action="store_true",
        help="run per-transcript delta guard after truth evaluation",
    )
    parser.add_argument(
        "--guard-all-transcripts",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="when guarding, include every transcript present before or after replay",
    )
    parser.add_argument("--guard-min-interval-improved-rows", type=int, default=1)
    parser.add_argument("--guard-min-kmer-improved-rows", type=int, default=1)
    parser.add_argument("--guard-min-full-gain-rows", type=int, default=0)
    parser.add_argument(
        "--guard-assembly-deltas",
        action="store_true",
        help="compare replay assembly metrics against the input assembly",
    )
    parser.add_argument("--guard-max-chimeric-rate-increase", type=float, default=0.0)
    parser.add_argument("--guard-max-uncontained-increase", type=int, default=0)
    parser.add_argument("--guard-min-full-contained-increase", type=float, default=0.0)
    parser.add_argument(
        "--guard-assembly-fail-on-fail",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="when assembly-delta guarding, stop the pipeline if assembly guard fails",
    )
    parser.add_argument("--guard-max-interval-worsened-rows", type=int, default=0)
    parser.add_argument("--guard-max-kmer-worsened-rows", type=int, default=0)
    parser.add_argument("--guard-max-status-worsened-rows", type=int, default=0)
    parser.add_argument("--guard-max-full-loss-rows", type=int, default=0)
    parser.add_argument(
        "--guard-fail-on-fail",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="when guarding, stop the pipeline if guard_status is fail",
    )
    return parser


def summarize_targets_command(args: argparse.Namespace, out: Path, summary: Path) -> tuple[str, list[str]]:
    partial_action_args = []
    for action in args.target_partial_action:
        partial_action_args.extend(["--partial-action", action])
    full_kmer_args = ["--full-kmer-only"] if args.target_full_kmer_only else []
    return (
        "summarize_targets",
        [
            "python3",
            str(SCRIPT_DIR / "summarize_partial_bridge_targets.py"),
            "--per-transcript",
            f"{args.label}={args.per_transcript}",
            *partial_action_args,
            "--min-interval-coverage",
            str(args.min_interval_coverage),
            "--min-kmer-coverage",
            str(args.min_kmer_coverage),
            *full_kmer_args,
            "--partial-only",
            "--min-gap-bases",
            str(args.min_gap_bases),
            "--out",
            str(out),
            "--summary-out",
            str(summary),
        ],
    )


def pair_windows_command(
    args: argparse.Namespace,
    targets: Path,
    out: Path,
    summary: Path,
) -> tuple[str, list[str]]:
    return (
        "probe_pair_windows",
        [
            "python3",
            str(SCRIPT_DIR / "probe_partial_internal_pair_windows.py"),
            "--bridge-targets",
            str(targets),
            "--component-fasta",
            str(args.assembly),
            "--label",
            args.label,
            "--left",
            str(args.left),
            "--right",
            str(args.right),
            "--min-anchor",
            str(args.pair_min_anchor),
            "--max-anchor",
            str(args.pair_max_anchor),
            "--max-left-offset",
            str(args.pair_max_left_offset),
            "--max-right-offset",
            str(args.pair_max_right_offset),
            "--max-windows-per-target",
            str(args.pair_max_windows_per_target),
            "--min-pair-support",
            str(args.pair_min_support),
            "--out",
            str(out),
            "--summary-out",
            str(summary),
        ],
    )


def local_walk_command(
    args: argparse.Namespace,
    pair_windows: Path,
    out: Path,
    summary: Path,
    selected: Path,
) -> tuple[str, list[str]]:
    return (
        "validate_local_walks",
        [
            "python3",
            str(SCRIPT_DIR / "validate_partial_internal_local_walks.py"),
            "--pair-windows",
            str(pair_windows),
            "--component-fasta",
            str(args.assembly),
            "--left",
            str(args.left),
            "--right",
            str(args.right),
            "--label",
            args.label,
            "--walk-k",
            str(args.walk_k),
            "--min-pair-support",
            str(args.pair_min_support),
            "--min-path-edge-count",
            str(args.min_path_edge_count),
            "--ready-min-path-edge-count",
            str(args.ready_min_path_edge_count),
            "--allow-read-kmer-safe",
            "--no-require-safe",
            "--read-kmer-safety-k",
            str(args.walk_k),
            "--max-bridge-novel-read-kmers",
            "0",
            "--min-bridge-read-kmer-support-fraction",
            "1.0",
            "--junction-read-kmer-safety-k",
            str(args.walk_k),
            "--max-junction-novel-read-kmers",
            "0",
            "--min-junction-read-kmer-support-fraction",
            "1.0",
            "--max-states",
            str(args.max_states),
            "--max-paths",
            str(args.max_paths),
            "--out",
            str(out),
            "--summary-out",
            str(summary),
            "--selected-out",
            str(selected),
        ],
    )


def materialize_command(
    args: argparse.Namespace,
    selected: Path,
    out: Path,
    applied: Path,
    summary: Path,
) -> tuple[str, list[str]]:
    return (
        "materialize",
        [
            "python3",
            str(SCRIPT_DIR / "materialize_partial_internal_bridges.py"),
            "--component-fasta",
            str(args.assembly),
            "--selected",
            str(selected),
            "--left",
            str(args.left),
            "--right",
            str(args.right),
            "--junction-read-kmer-safety-k",
            str(args.walk_k),
            "--max-junction-novel-read-kmers",
            "0",
            "--min-junction-read-kmer-support-fraction",
            "1.0",
            "--output-name-mode",
            args.materialize_output_name_mode,
            "--out",
            str(out),
            "--applied-out",
            str(applied),
            "--summary-out",
            str(summary),
        ],
    )


def evaluate_command(
    args: argparse.Namespace,
    assembly: Path,
    out: Path,
    stem: str,
) -> tuple[str, list[str]]:
    return (
        f"evaluate_{stem}",
        [
            "python3",
            str(SCRIPT_DIR / "evaluate_sim.py"),
            "--assembly",
            str(assembly),
            "--truth",
            str(args.truth),
            "--out",
            str(out),
            "--per-record-out",
            str(args.outdir / f"{stem}.per_record.tsv"),
            "--per-transcript-out",
            str(args.outdir / f"{stem}.per_transcript.tsv"),
        ],
    )


def guard_assembly_delta_command(
    args: argparse.Namespace,
    baseline_eval: Path,
    replay_eval: Path,
    summary: Path,
) -> tuple[str, list[str]]:
    cmd = [
        "python3",
        str(SCRIPT_DIR / "guard_replay_assembly_deltas.py"),
        "--baseline-eval",
        str(baseline_eval),
        "--replay-eval",
        str(replay_eval),
        "--max-chimeric-rate-increase",
        str(args.guard_max_chimeric_rate_increase),
        "--max-uncontained-increase",
        str(args.guard_max_uncontained_increase),
        "--min-full-contained-increase",
        str(args.guard_min_full_contained_increase),
        "--summary-out",
        str(summary),
    ]
    if args.guard_assembly_fail_on_fail:
        cmd.append("--fail-on-guard-fail")
    return ("guard_assembly_deltas", cmd)


def gene_eval_command(args: argparse.Namespace, assembly: Path, out: Path) -> tuple[str, list[str]]:
    return (
        "evaluate_gene_isoform",
        [
            "python3",
            str(SCRIPT_DIR / "evaluate_gene_isoform_calls.py"),
            "--tool",
            args.tool,
            "--assembly",
            str(assembly),
            "--truth",
            str(args.truth),
            "--out",
            str(out),
            "--per-record-out",
            str(args.outdir / "replay.gene_isoform.per_record.tsv"),
            "--split-diagnostics-out",
            str(args.outdir / "replay.gene_isoform.splits.tsv"),
        ],
    )


def guard_delta_command(
    args: argparse.Namespace,
    targets: Path,
    applied: Path,
    out: Path,
    summary: Path,
) -> tuple[str, list[str]]:
    cmd = [
        "python3",
        str(SCRIPT_DIR / "guard_partial_internal_bridge_deltas.py"),
        "--baseline-per-transcript",
        str(args.per_transcript),
        "--current-per-transcript",
        str(args.outdir / "replay.per_transcript.tsv"),
        "--applied",
        str(applied),
        "--bridge-targets",
        str(targets),
        "--max-interval-worsened-rows",
        str(args.guard_max_interval_worsened_rows),
        "--max-kmer-worsened-rows",
        str(args.guard_max_kmer_worsened_rows),
        "--max-status-worsened-rows",
        str(args.guard_max_status_worsened_rows),
        "--max-full-loss-rows",
        str(args.guard_max_full_loss_rows),
        "--min-interval-improved-rows",
        str(args.guard_min_interval_improved_rows),
        "--min-kmer-improved-rows",
        str(args.guard_min_kmer_improved_rows),
        "--min-full-gain-rows",
        str(args.guard_min_full_gain_rows),
        "--out",
        str(out),
        "--summary-out",
        str(summary),
    ]
    if args.guard_all_transcripts:
        cmd.append("--all-transcripts")
    if args.guard_fail_on_fail:
        cmd.append("--fail-on-guard-fail")
    return ("guard_deltas", cmd)


def write_summary(
    args: argparse.Namespace,
    target_summary: Path,
    pair_summary: Path,
    local_summary: Path,
    applied_summary: Path,
    eval_out: Path,
    gene_eval_out: Path,
    guard_summary_out: Path,
    assembly_guard_summary_out: Path,
) -> None:
    row = {
        "label": args.label,
        "assembly": str(args.assembly),
        "per_transcript": str(args.per_transcript),
        "truth": str(args.truth or ""),
    }
    row.update(prefix_metrics("target_", target_summary))
    row.update(prefix_metrics("pair_", pair_summary))
    row.update(prefix_metrics("local_", local_summary))
    row.update(prefix_metrics("applied_", applied_summary))
    row.update(prefix_metrics("eval_", eval_out))
    row.update(prefix_metrics("gene_", gene_eval_out))
    row.update(prefix_metrics("guard_", guard_summary_out))
    row.update(prefix_metrics("assembly_guard_", assembly_guard_summary_out))
    write_tsv(args.outdir / "summary.tsv", [row], list(row.keys()))


def prefix_metrics(prefix: str, path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    rows = read_tsv(path)
    if not rows:
        return {}
    if "metric" in rows[0] and "value" in rows[0]:
        return {prefix + row["metric"]: row["value"] for row in rows}
    return {prefix + key: value for key, value in rows[0].items()}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
