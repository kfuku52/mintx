#!/usr/bin/env python3
"""Run selected-pack stitch materialization, evaluation, and safety gates."""

from __future__ import annotations

import argparse
import csv
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MATERIALIZER = ROOT / "bench" / "materialize_pair_graph_isoform_packs.py"
LEADERBOARD = ROOT / "bench" / "build_multi_hit_gene_isoform_leaderboard.py"
STITCHED_RECORDS = ROOT / "bench" / "summarize_stitched_pack_records.py"
STITCHED_PANEL = ROOT / "bench" / "summarize_stitched_pack_safety_panel.py"
PROMOTION = ROOT / "bench" / "summarize_stitched_pack_promotion.py"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--overlap-edges", default="2")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor-kmers", type=int, default=3)
    parser.add_argument("--min-pack-records", type=int, default=3)
    parser.add_argument("--max-pack-records", type=int, default=4)
    parser.add_argument("--max-packs-per-group", type=int, default=3)
    parser.add_argument("--min-linked-pair-fraction", type=float, default=0.5)
    parser.add_argument("--min-total-pair-link-reads", type=int, default=1)
    parser.add_argument("--max-selected-jaccard", type=float, default=0.8)
    parser.add_argument("--max-selected-union-records", type=int, default=5)
    parser.add_argument("--min-selected-pack-stitch-links", type=int, default=1)
    parser.add_argument("--spacer-bases", type=int, default=100)
    parser.add_argument(
        "--quality-metric",
        default="eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction",
    )
    parser.add_argument("--coverage-hit-min-transcript-kmer-fraction", type=float, default=0.90)
    parser.add_argument("--stitched-min-record-kmer-fraction", type=float, default=0.05)
    parser.add_argument("--max-multi-truth-gene-records", type=int, default=0)
    parser.add_argument("--max-multi-truth-gene-fraction", type=float, default=0.0)
    parser.add_argument("--min-assigned-fraction", type=float, default=1.0)
    parser.add_argument("--promotion-baseline-label")
    parser.add_argument("--promotion-candidate-label")
    parser.add_argument("--min-single-record-delta", type=float, default=0.0)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    overlaps = parse_positive_ints(args.overlap_edges, "--overlap-edges")
    rows = read_tsv(args.manifest)
    if not rows:
        raise SystemExit("manifest has no rows")
    args.outdir.mkdir(parents=True, exist_ok=True)

    eval_manifest = args.outdir / "manifest.evaluated.tsv"
    materialized_rows = []
    for overlap in overlaps:
        for row in rows:
            materialized_rows.append(run_materialize(row, overlap, args))
    write_tsv(eval_manifest, materialized_rows, ["dataset", "tool", "truth", "assembly", "summary"])

    eval_dir = args.outdir / "eval"
    eval_summary = args.outdir / "panel_summary.tsv"
    leaderboard = args.outdir / "panel_leaderboard.tsv"
    subprocess.run(
        [
            sys.executable,
            str(LEADERBOARD),
            "--manifest",
            str(eval_manifest),
            "--outdir",
            str(eval_dir),
            "--summary-out",
            str(eval_summary),
            "--leaderboard-out",
            str(leaderboard),
            "--quality-metric",
            args.quality_metric,
            "-k",
            str(args.k),
            "--coverage-hit-min-transcript-kmer-fraction",
            str(args.coverage_hit_min_transcript_kmer_fraction),
        ],
        check=True,
    )

    eval_rows = read_tsv(eval_summary)
    safety_specs = []
    for row in eval_rows:
        label = safe_name(f"{row['dataset']}_{row['tool']}")
        detail = args.outdir / f"{label}.stitched.tsv"
        summary = args.outdir / f"{label}.stitched.summary.tsv"
        subprocess.run(
            [
                sys.executable,
                str(STITCHED_RECORDS),
                "--assembly",
                row["assembly"],
                "--truth",
                row["truth"],
                "--per-record",
                row["eval_gene_isoform_per_record"],
                "--out",
                str(detail),
                "--summary-out",
                str(summary),
                "-k",
                str(args.k),
                "--min-record-kmer-fraction",
                str(args.stitched_min_record_kmer_fraction),
            ],
            check=True,
        )
        safety_specs.append(f"{label}={summary}")

    safety_detail = args.outdir / "stitched_safety_detail.tsv"
    safety_summary = args.outdir / "stitched_safety_summary.tsv"
    safety_cmd = [
        sys.executable,
        str(STITCHED_PANEL),
        "--out",
        str(safety_detail),
        "--summary-out",
        str(safety_summary),
        "--max-multi-truth-gene-records",
        str(args.max_multi_truth_gene_records),
        "--max-multi-truth-gene-fraction",
        str(args.max_multi_truth_gene_fraction),
        "--min-assigned-fraction",
        str(args.min_assigned_fraction),
    ]
    for spec in safety_specs:
        safety_cmd.extend(["--summary", spec])
    subprocess.run(safety_cmd, check=True)

    if args.promotion_baseline_label or args.promotion_candidate_label:
        if not (args.promotion_baseline_label and args.promotion_candidate_label):
            raise SystemExit("promotion requires both baseline and candidate labels")
        subprocess.run(
            [
                sys.executable,
                str(PROMOTION),
                "--leaderboard",
                str(leaderboard),
                "--baseline-label",
                args.promotion_baseline_label,
                "--candidate-label",
                args.promotion_candidate_label,
                "--safety-summary",
                str(safety_summary),
                "--out",
                str(args.outdir / "promotion.tsv"),
                "--min-single-record-delta",
                str(args.min_single_record_delta),
            ],
            check=True,
        )

    print(leaderboard)
    print(safety_summary)
    return 0


def run_materialize(row: dict[str, str], overlap: int, args: argparse.Namespace) -> dict[str, str]:
    dataset = required(row, "dataset")
    label = row.get("label") or "stitch"
    tool = f"{label}_overlap{overlap}"
    stem = safe_name(f"{dataset}_{tool}")
    out = args.outdir / f"{stem}.fa"
    detail = args.outdir / f"{stem}.pair_graph.tsv"
    summary = args.outdir / f"{stem}.pair_graph.summary.tsv"
    cmd = [
        sys.executable,
        str(MATERIALIZER),
        "--assembly",
        required(row, "assembly"),
        "--left",
        required(row, "left"),
        "--right",
        required(row, "right"),
        "--out",
        str(out),
        "--detail-out",
        str(detail),
        "--summary-out",
        str(summary),
        "-k",
        str(args.k),
        "--min-anchor-kmers",
        str(args.min_anchor_kmers),
        "--min-pack-records",
        str(args.min_pack_records),
        "--max-pack-records",
        str(args.max_pack_records),
        "--max-packs-per-group",
        str(args.max_packs_per_group),
        "--min-linked-pair-fraction",
        str(args.min_linked_pair_fraction),
        "--min-total-pair-link-reads",
        str(args.min_total_pair_link_reads),
        "--max-selected-jaccard",
        str(args.max_selected_jaccard),
        "--max-selected-union-records",
        str(args.max_selected_union_records),
        "--stitch-selected-packs",
        "--min-selected-pack-stitch-links",
        str(args.min_selected_pack_stitch_links),
        "--min-selected-pack-stitch-overlap-edges",
        str(overlap),
        "--spacer-bases",
        str(args.spacer_bases),
    ]
    subprocess.run(cmd, check=True)
    return {
        "dataset": dataset,
        "tool": tool,
        "truth": required(row, "truth"),
        "assembly": str(out),
        "summary": row.get("summary", ""),
    }


def parse_positive_ints(value: str, name: str) -> list[int]:
    out = []
    for part in value.split(","):
        part = part.strip()
        if not part:
            continue
        parsed = int(part)
        if parsed <= 0:
            raise SystemExit(f"{name} values must be positive")
        out.append(parsed)
    if not out:
        raise SystemExit(f"{name} must include at least one value")
    return out


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def required(row: dict[str, str], key: str) -> str:
    value = row.get(key, "")
    if not value:
        raise SystemExit(f"manifest row missing {key}: {row}")
    return value


def safe_name(value: str) -> str:
    safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in value)
    return safe.strip("._-") or "row"


if __name__ == "__main__":
    raise SystemExit(main())
