#!/usr/bin/env python3
"""Evaluate gene/isoform calls from a manifest and build a leaderboard."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
EVALUATOR = ROOT / "bench" / "evaluate_gene_isoform_calls.py"
LEADERBOARD = ROOT / "bench" / "summarize_tool_leaderboard.py"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--leaderboard-out", type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument(
        "--multi-hit-min-record-kmer-fraction",
        type=float,
        default=0.95,
    )
    parser.add_argument(
        "--coverage-hit-min-transcript-kmer-fraction",
        type=float,
        default=0.90,
    )
    parser.add_argument(
        "--quality-metric",
        default="eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall",
    )
    args = parser.parse_args()

    rows = read_tsv(args.manifest)
    if not rows:
        raise SystemExit("manifest has no rows")
    args.outdir.mkdir(parents=True, exist_ok=True)
    combined = []
    for index, row in enumerate(rows, start=1):
        combined.append(
            evaluate_row(
                row,
                index,
                args.outdir,
                args.k,
                args.multi_hit_min_record_kmer_fraction,
                args.coverage_hit_min_transcript_kmer_fraction,
            )
        )
    write_tsv(args.summary_out, combined)
    if args.leaderboard_out:
        run_leaderboard(args.summary_out, args.leaderboard_out, args.quality_metric)
    return 0


def evaluate_row(
    manifest_row: dict[str, str],
    index: int,
    outdir: Path,
    k: int,
    multi_hit_min_record_kmer_fraction: float,
    coverage_hit_min_transcript_kmer_fraction: float,
) -> dict[str, str]:
    tool = required(manifest_row, "tool")
    truth = required(manifest_row, "truth")
    assembly = required(manifest_row, "assembly")
    stem = safe_name(f"{index:03d}_{manifest_row.get('dataset', '')}_{tool}")
    metric_path = outdir / f"{stem}.gene_isoform.tsv"
    per_record_path = outdir / f"{stem}.gene_isoform.records.tsv"
    coverage_hit_path = outdir / f"{stem}.gene_isoform.coverage_hit.tsv"
    command = [
        sys.executable,
        str(EVALUATOR),
        "--truth",
        truth,
        "--assembly",
        assembly,
        "--tool",
        tool,
        "--out",
        str(metric_path),
        "--per-record-out",
        str(per_record_path),
        "--coverage-hit-diagnostics-out",
        str(coverage_hit_path),
        "-k",
        str(k),
        "--multi-hit-min-record-kmer-fraction",
        str(multi_hit_min_record_kmer_fraction),
        "--coverage-hit-min-transcript-kmer-fraction",
        str(coverage_hit_min_transcript_kmer_fraction),
    ]
    if manifest_row.get("id_parser"):
        command.extend(["--id-parser", manifest_row["id_parser"]])
    subprocess.run(command, check=True)

    base = summary_row_for_manifest(manifest_row)
    base.update({key: value for key, value in manifest_row.items() if key not in {"summary", "id_parser"}})
    base["status"] = base.get("status") or "ok"
    base["eval_gene_isoform_status"] = "ok"
    base["eval_gene_isoform_metrics"] = str(metric_path)
    base["eval_gene_isoform_per_record"] = str(per_record_path)
    base["eval_gene_isoform_coverage_hit_diagnostics"] = str(coverage_hit_path)
    for key, value in read_metric_tsv(metric_path).items():
        base[f"eval_gene_isoform_{key}"] = value
    return base


def summary_row_for_manifest(manifest_row: dict[str, str]) -> dict[str, str]:
    summary = manifest_row.get("summary", "")
    if not summary:
        return {}
    path = Path(summary)
    if not path.exists():
        raise SystemExit(f"summary not found: {summary}")
    rows = read_tsv(path)
    assembly = manifest_row.get("assembly", "")
    tool = manifest_row.get("tool", "")
    for row in rows:
        if assembly and row.get("assembly") == assembly:
            return dict(row)
    for row in rows:
        if tool and row.get("tool") == tool:
            return dict(row)
    return {}


def run_leaderboard(summary: Path, out: Path, quality_metric: str) -> None:
    subprocess.run(
        [
            sys.executable,
            str(LEADERBOARD),
            "--summary",
            str(summary),
            "--out",
            str(out),
            "--quality-metric",
            quality_metric,
        ],
        check=True,
    )


def read_metric_tsv(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def required(row: dict[str, str], key: str) -> str:
    value = row.get(key, "")
    if not value:
        raise SystemExit(f"manifest row missing required column: {key}")
    return value


def safe_name(value: str) -> str:
    return "".join(ch if ch.isalnum() or ch in ".-_" else "_" for ch in value).strip("_") or "row"


if __name__ == "__main__":
    raise SystemExit(main())
