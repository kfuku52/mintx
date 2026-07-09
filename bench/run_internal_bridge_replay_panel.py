#!/usr/bin/env python3
"""Run guarded full-kmer internal bridge replay across a manifest panel."""

from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent

PANEL_FIELDS = [
    "cycle",
    "label",
    "status",
    "returncode",
    "targets",
    "applied",
    "guard_status",
    "quality_status",
    "full",
    "full_contained",
    "partial_full",
    "chimeric",
    "uncontained",
    "isoform_recall",
    "complete_multi_iso_gene",
    "same_gene_pair_recall",
    "interval_improved",
    "interval_worsened",
    "kmer_improved",
    "kmer_worsened",
    "full_gain",
    "full_loss",
    "outdir",
]

AGGREGATE_FIELDS = [
    "cycle",
    "runs",
    "passed_runs",
    "failed_runs",
    "total_targets",
    "total_applied",
    "total_interval_improved",
    "total_interval_worsened",
    "total_kmer_improved",
    "total_kmer_worsened",
    "total_full_gain",
    "total_full_loss",
    "max_chimeric",
    "total_uncontained",
    "mean_full",
    "mean_full_contained",
    "mean_isoform_recall",
    "mean_same_gene_pair_recall",
]


def main() -> int:
    args = build_parser().parse_args()
    rows = read_tsv(args.manifest)
    panel_rows: list[dict[str, str]] = []
    for row in rows:
        label = row["label"]
        run_outdir = args.outdir / label
        cmd = replay_command(args, row, run_outdir)
        if args.dry_run:
            panel_rows.append(
                {
                    "cycle": f"Cycle{args.cycle}",
                    "label": label,
                    "status": "dry_run",
                    "returncode": "0",
                    "outdir": str(run_outdir),
                }
            )
            continue
        proc = subprocess.run(cmd, text=True)
        summary = read_first_tsv(run_outdir / "summary.tsv") if (run_outdir / "summary.tsv").exists() else {}
        panel_rows.append(panel_row(args, label, proc.returncode, run_outdir, summary))
        if proc.returncode != 0 and args.stop_on_failure:
            break
    write_tsv(args.panel_out or args.outdir / "panel_summary.tsv", PANEL_FIELDS, panel_rows)
    write_tsv(
        args.aggregate_out or args.outdir / "panel_aggregate.tsv",
        AGGREGATE_FIELDS,
        [aggregate_row(args.cycle, panel_rows)],
    )
    return 0 if all(row.get("status") in {"pass", "dry_run"} for row in panel_rows) else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--cycle", type=int, default=786)
    parser.add_argument("--materialize-output-name-mode", default="endpoint-gene-majority")
    parser.add_argument("--guard-deltas", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--guard-all-transcripts", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--guard-min-interval-improved-rows", type=int, default=1)
    parser.add_argument("--guard-min-kmer-improved-rows", type=int, default=1)
    parser.add_argument("--guard-min-full-gain-rows", type=int, default=0)
    parser.add_argument("--guard-assembly-deltas", action=argparse.BooleanOptionalAction, default=False)
    parser.add_argument("--guard-max-chimeric-rate-increase", type=float, default=0.0)
    parser.add_argument("--guard-max-uncontained-increase", type=int, default=0)
    parser.add_argument("--guard-min-full-contained-increase", type=float, default=0.0)
    parser.add_argument("--guard-max-interval-worsened-rows", type=int, default=0)
    parser.add_argument("--guard-max-kmer-worsened-rows", type=int, default=0)
    parser.add_argument("--guard-max-status-worsened-rows", type=int, default=0)
    parser.add_argument("--guard-max-full-loss-rows", type=int, default=0)
    parser.add_argument("--max-chimeric-rate", type=float, default=0.0)
    parser.add_argument("--max-uncontained", type=int, default=0)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--stop-on-failure", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--panel-out", type=Path)
    parser.add_argument("--aggregate-out", type=Path)
    return parser


def replay_command(args: argparse.Namespace, row: dict[str, str], outdir: Path) -> list[str]:
    cmd = [
        "python3",
        str(SCRIPT_DIR / "run_full_kmer_internal_bridge_replay.py"),
        "--assembly",
        row["assembly"],
        "--per-transcript",
        row["per_transcript"],
        "--left",
        row["left"],
        "--right",
        row["right"],
        "--truth",
        row["truth"],
        "--label",
        row["label"],
        "--materialize-output-name-mode",
        row.get("materialize_output_name_mode") or args.materialize_output_name_mode,
        "--outdir",
        str(outdir),
    ]
    if args.guard_deltas:
        cmd.append("--guard-deltas")
    if args.guard_assembly_deltas:
        cmd.append("--guard-assembly-deltas")
    if args.guard_all_transcripts:
        cmd.append("--guard-all-transcripts")
    else:
        cmd.append("--no-guard-all-transcripts")
    for action in split_values(row.get("target_partial_action", "")):
        cmd.extend(["--target-partial-action", action])
    if row.get("target_full_kmer_only", ""):
        cmd.append("--target-full-kmer-only" if truthy(row["target_full_kmer_only"]) else "--no-target-full-kmer-only")
    add_guard_int(cmd, "--guard-min-interval-improved-rows", row, args)
    add_guard_int(cmd, "--guard-min-kmer-improved-rows", row, args)
    add_guard_int(cmd, "--guard-min-full-gain-rows", row, args)
    add_guard_int(cmd, "--guard-max-interval-worsened-rows", row, args)
    add_guard_int(cmd, "--guard-max-kmer-worsened-rows", row, args)
    add_guard_int(cmd, "--guard-max-status-worsened-rows", row, args)
    add_guard_int(cmd, "--guard-max-full-loss-rows", row, args)
    add_guard_float(cmd, "--guard-max-chimeric-rate-increase", row, args)
    add_guard_int(cmd, "--guard-max-uncontained-increase", row, args)
    add_guard_float(cmd, "--guard-min-full-contained-increase", row, args)
    return cmd


def add_guard_int(
    cmd: list[str],
    flag: str,
    row: dict[str, str],
    args: argparse.Namespace,
) -> None:
    attr = flag.removeprefix("--").replace("-", "_")
    cmd.extend([flag, row.get(attr) or str(getattr(args, attr))])


def add_guard_float(
    cmd: list[str],
    flag: str,
    row: dict[str, str],
    args: argparse.Namespace,
) -> None:
    attr = flag.removeprefix("--").replace("-", "_")
    cmd.extend([flag, row.get(attr) or str(getattr(args, attr))])


def panel_row(
    args: argparse.Namespace,
    label: str,
    returncode: int,
    outdir: Path,
    summary: dict[str, str],
) -> dict[str, str]:
    guard_status = summary.get("guard_guard_status", "")
    assembly_guard_status = summary.get("assembly_guard_guard_status", "")
    quality_status = quality_gate_status(args, summary)
    status = (
        "pass"
        if returncode == 0
        and guard_status in {"", "pass"}
        and assembly_guard_status in {"", "pass"}
        and quality_status == "pass"
        else "fail"
    )
    return {
        "cycle": f"Cycle{args.cycle}",
        "label": label,
        "status": status,
        "returncode": str(returncode),
        "targets": summary.get("target_target_rows", "0"),
        "applied": summary.get("applied_applied_rows", "0"),
        "guard_status": guard_status,
        "quality_status": assembly_guard_status or quality_status,
        "full": summary.get("eval_full_transcript_recall", ""),
        "full_contained": summary.get("eval_full_interval_or_truth_contained_recall", ""),
        "partial_full": summary.get("eval_partial_or_full_transcript_recall", ""),
        "chimeric": summary.get("eval_path_chimeric_rate", ""),
        "uncontained": summary.get("eval_uncontained_contigs", ""),
        "isoform_recall": summary.get("gene_called_truth_transcript_recall", ""),
        "complete_multi_iso_gene": summary.get("gene_multi_isoform_gene_complete_call_recall", ""),
        "same_gene_pair_recall": summary.get("gene_same_truth_gene_pair_recall", ""),
        "interval_improved": summary.get("guard_interval_improved_rows", "0"),
        "interval_worsened": summary.get("guard_interval_worsened_rows", "0"),
        "kmer_improved": summary.get("guard_kmer_improved_rows", "0"),
        "kmer_worsened": summary.get("guard_kmer_worsened_rows", "0"),
        "full_gain": summary.get("guard_full_gain_rows", "0"),
        "full_loss": summary.get("guard_full_loss_rows", "0"),
        "outdir": str(outdir),
    }


def quality_gate_status(args: argparse.Namespace, summary: dict[str, str]) -> str:
    chimeric = float(summary.get("eval_path_chimeric_rate", "0") or "0")
    uncontained = int(float(summary.get("eval_uncontained_contigs", "0") or "0"))
    if chimeric > args.max_chimeric_rate:
        return "fail"
    if uncontained > args.max_uncontained:
        return "fail"
    return "pass"


def aggregate_row(cycle: int, rows: list[dict[str, str]]) -> dict[str, str]:
    return {
        "cycle": f"Cycle{cycle}",
        "runs": str(len(rows)),
        "passed_runs": str(sum(row.get("status") == "pass" for row in rows)),
        "failed_runs": str(sum(row.get("status") == "fail" for row in rows)),
        "total_targets": str(sum_int(rows, "targets")),
        "total_applied": str(sum_int(rows, "applied")),
        "total_interval_improved": str(sum_int(rows, "interval_improved")),
        "total_interval_worsened": str(sum_int(rows, "interval_worsened")),
        "total_kmer_improved": str(sum_int(rows, "kmer_improved")),
        "total_kmer_worsened": str(sum_int(rows, "kmer_worsened")),
        "total_full_gain": str(sum_int(rows, "full_gain")),
        "total_full_loss": str(sum_int(rows, "full_loss")),
        "max_chimeric": format_float(max_float(rows, "chimeric")),
        "total_uncontained": str(sum_int(rows, "uncontained")),
        "mean_full": format_float(mean_float(rows, "full")),
        "mean_full_contained": format_float(mean_float(rows, "full_contained")),
        "mean_isoform_recall": format_float(mean_float(rows, "isoform_recall")),
        "mean_same_gene_pair_recall": format_float(mean_float(rows, "same_gene_pair_recall")),
    }


def sum_int(rows: list[dict[str, str]], key: str) -> int:
    return sum(int(float(row.get(key, "0") or "0")) for row in rows)


def max_float(rows: list[dict[str, str]], key: str) -> float:
    values = [float(row[key]) for row in rows if row.get(key, "") != ""]
    return max(values, default=0.0)


def mean_float(rows: list[dict[str, str]], key: str) -> float:
    values = [float(row[key]) for row in rows if row.get(key, "") != ""]
    return sum(values) / len(values) if values else 0.0


def format_float(value: float) -> str:
    return f"{value:.15g}"


def split_values(raw: str) -> list[str]:
    return [part for part in raw.replace(",", ";").split(";") if part]


def truthy(raw: str) -> bool:
    return raw.strip().lower() in {"1", "true", "yes", "on"}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_first_tsv(path: Path) -> dict[str, str]:
    rows = read_tsv(path)
    return rows[0] if rows else {}


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


if __name__ == "__main__":
    raise SystemExit(main())
