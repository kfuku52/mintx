#!/usr/bin/env python3
"""Run a MinTx benchmark matrix and aggregate runtime, report, and truth metrics."""

from __future__ import annotations

import argparse
import csv
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path


VARIANTS = {
    "memory": {
        "counter": "memory",
        "minimizer_len": 12,
        "buckets": 256,
        "max_bucket_kmers": 1_000_000,
        "split_buckets": 16,
        "max_split_depth": 8,
        "bucket_overflow": "chunk",
        "merge_fan_in": 64,
    },
    "bucket": {
        "counter": "bucket",
        "minimizer_len": 10,
        "buckets": 64,
        "max_bucket_kmers": 1_000_000,
        "split_buckets": 16,
        "max_split_depth": 8,
        "bucket_overflow": "chunk",
        "merge_fan_in": 64,
    },
    "tight-chunk": {
        "counter": "bucket",
        "minimizer_len": 8,
        "buckets": 16,
        "max_bucket_kmers": 100,
        "split_buckets": 8,
        "max_split_depth": 8,
        "bucket_overflow": "chunk",
        "merge_fan_in": 64,
    },
    "tight-split": {
        "counter": "bucket",
        "minimizer_len": 8,
        "buckets": 16,
        "max_bucket_kmers": 100,
        "split_buckets": 8,
        "max_split_depth": 8,
        "bucket_overflow": "split",
        "merge_fan_in": 64,
    },
}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--truth")
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--variants", default="memory,bucket,tight-chunk,tight-split")
    parser.add_argument(
        "--per-transcript-details",
        action="store_true",
        help="write per-transcript truth coverage TSVs for each evaluated FASTA",
    )
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-count", type=int, default=4)
    parser.add_argument("--min-len", type=int, default=200)
    parser.add_argument("--eval-k", type=int)
    parser.add_argument("--gfa", action="store_true", help="write one GFA graph per MinTx variant")
    parser.add_argument("--bridges", action="store_true", help="write one read-thread bridge TSV per MinTx variant")
    parser.add_argument("--pair-links", action="store_true", help="write one paired fragment link TSV per MinTx variant")
    parser.add_argument("--components", action="store_true", help="write one transcript candidate component TSV per MinTx variant")
    parser.add_argument("--paths", action="store_true", help="write and evaluate one sparse path FASTA per MinTx variant")
    parser.add_argument("--junction-contigs", action="store_true", help="write and evaluate high-confidence junction contig FASTA")
    parser.add_argument("--component-paths", action="store_true", help="write and evaluate one component-solver path FASTA per MinTx variant")
    parser.add_argument(
        "--primary-output-mode",
        choices=["unitigs", "component-paths"],
        default="unitigs",
    )
    parser.add_argument(
        "--component-source-sink-candidates",
        action="store_true",
        help="write and evaluate gated source-to-sink component candidate FASTA",
    )
    parser.add_argument(
        "--component-preset",
        choices=[
            "default",
            "auto-degraded",
            "large-clean",
            "large-recall",
            "large-skew",
            "large-degraded",
            "degraded-recall",
            "degraded-recall-aggressive",
            "degraded-recall-full-chase",
            "degraded-recall-full-chase-noisy",
        ],
        default="default",
        help="apply a MinTx component-path tuning preset",
    )
    parser.add_argument(
        "--component-read-terminal-extend-preset",
        choices=[
            "manual",
            "degraded-suffix-source",
            "degraded-prefix1-longest-source",
            "degraded-prefix1-partial-shared-source",
            "degraded-prefix1-partial-shared-contained-source",
            "degraded-prefix1-partial-shared-prefix-shared-source",
            "degraded-prefix1-partial-shared-prefix-shared-increase-source",
            "degraded-prefix1-partial-shared-prefix-shared-increase-source-loose",
            "degraded-prefix1-longest-contained-source",
            "degraded-prefix1-longest-terminal-contained-source",
        ],
        default="manual",
        help="apply a native MinTx read-terminal extension preset",
    )
    parser.add_argument(
        "--component-read-terminal-extend-select",
        choices=["overlap", "longest", "partial-containing", "partial-shared"],
        default="overlap",
        help="select accepted read-terminal extensions by maximum overlap, longest extension, same-component partial containment, or partial shared context",
    )
    parser.add_argument(
        "--component-read-terminal-extend-prefix-max-same-component-shared-fraction",
        type=float,
        default=0.0,
        help="reject prefix read-terminal extensions above this same-component sequence-after shared fraction",
    )
    parser.add_argument(
        "--component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase",
        type=float,
        default=0.0,
        help="reject prefix read-terminal extensions whose sequence-after shared fraction increases above this amount",
    )
    parser.add_argument(
        "--component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase",
        type=float,
        default=0.0,
        help="reject suffix read-terminal extensions whose sequence-after shared fraction increases above this amount",
    )
    parser.add_argument(
        "--component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
        help="reject prefix read-terminal extensions above this terminal same-component shared fraction",
    )
    parser.add_argument(
        "--component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
        help="reject suffix read-terminal extensions above this terminal same-component shared fraction",
    )
    parser.add_argument(
        "--component-read-terminal-extend-require-max-shared-path-relation",
        choices=[
            "any",
            "non-internal-variant",
            "terminal-extension",
            "terminal-overlap",
            "terminal-extension-or-overlap",
        ],
        default="any",
        help="reject read-terminal extensions whose best max-shared mate path relation is not allowed",
    )
    parser.add_argument(
        "--component-read-terminal-extend-prefix-min-contained-records",
        type=int,
        default=0,
        help="reject prefix read-terminal extensions unless sequence-after contains this many other same-component records",
    )
    parser.add_argument(
        "--component-read-terminal-extend-suffix-min-contained-records",
        type=int,
        default=0,
        help="reject suffix read-terminal extensions unless sequence-after contains this many other same-component records",
    )
    parser.add_argument(
        "--component-read-terminal-post-prefix-graft-min-anchor-bases",
        type=int,
        default=0,
        help="minimum exact anchor for post-read-terminal prefix-graft patches; zero disables",
    )
    parser.add_argument(
        "--component-read-terminal-post-prefix-graft-min-added-bases",
        type=int,
        default=80,
        help="minimum 5' bases added by post-read-terminal prefix-graft patches",
    )
    parser.add_argument(
        "--component-read-terminal-post-prefix-graft-max-patches",
        type=int,
        default=0,
        help="maximum post-read-terminal prefix-graft patches",
    )
    parser.add_argument(
        "--component-read-terminal-post-prefix-graft-min-replaced-sources",
        type=int,
        default=0,
        help="minimum newly replaced prefix/suffix source records per post-read-terminal prefix-graft patch",
    )
    parser.add_argument(
        "--component-read-terminal-post-prefix-graft-min-contained-records",
        type=int,
        default=0,
        help="minimum newly contained same-component records per post-read-terminal prefix-graft patch",
    )
    parser.add_argument(
        "--path-mode",
        choices=[
            "greedy",
            "coverage",
            "bridge-length",
            "bridge-span",
            "adaptive",
            "confident",
            "safe",
        ],
        default="coverage",
    )
    parser.add_argument("--path-score-margin", type=int, default=1000)
    parser.add_argument("--max-path-edges", type=int, default=0)
    parser.add_argument("--min-path-bridge-support", type=int, default=2)
    parser.add_argument("--min-path-len", type=int, default=0)
    parser.add_argument("--path-fill-graph", action="store_true")
    parser.add_argument("--path-approx-overlap-compact-min-overlap", type=int, default=0)
    parser.add_argument("--path-approx-overlap-compact-max-overlap", type=int, default=0)
    parser.add_argument("--path-approx-overlap-compact-min-identity", type=float, default=0.0)
    parser.add_argument("--path-approx-overlap-compact-seed-k", type=int, default=15)
    parser.add_argument("--path-approx-overlap-compact-max-prefix-hits", type=int, default=32)
    parser.add_argument("--path-approx-overlap-compact-max-iterations", type=int, default=1)
    parser.add_argument(
        "--path-approx-overlap-compact-min-candidate-score-margin",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-require-path-compatible-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-pair-support",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-pair-reciprocal-best",
        action="store_true",
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-pair-dominance",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-risk-preset",
        choices=["none", "source-graph-low-evidence-v1", "source-graph-strict-low-evidence-v1"],
        default="none",
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-min-solid-junction-kmers",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--path-approx-overlap-compact-min-solid-junction-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument("--path-near-contained-identity", type=float, default=0.0)
    parser.add_argument("--path-near-contained-max-overhang", type=int, default=0)
    parser.add_argument("--path-near-contained-seed-k", type=int, default=15)
    parser.add_argument("--path-near-contained-max-len", type=int, default=0)
    parser.add_argument("--path-near-contained-forward-only", action="store_true")
    parser.add_argument("--path-prune-pure-graph-fill-max-len", type=int, default=0)
    parser.add_argument("--path-prune-pure-graph-fill-max-mean-cov", type=float, default=0.0)
    parser.add_argument(
        "--path-prune-pure-graph-fill-keep-min-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument("--path-skip-pure-graph-fill-max-len", type=int, default=0)
    parser.add_argument("--path-skip-pure-graph-fill-max-mean-cov", type=float, default=0.0)
    parser.add_argument("--path-graph-fill-unbridged-endpoints", action="store_true")
    parser.add_argument("--path-graph-fill-after-bridge-cover", action="store_true")
    parser.add_argument("--path-graph-fill-max-coverage-ratio", type=float, default=0.0)
    parser.add_argument("--path-graph-fill-min-pair-support", type=int, default=0)
    parser.add_argument("--path-graph-fill-pair-span-bonus", type=int, default=0)
    parser.add_argument("--junction-min-bridge-support", type=int, default=3)
    parser.add_argument("--junction-min-len", type=int, default=0)
    parser.add_argument("--component-paths-per-component", type=int, default=10)
    parser.add_argument("--component-beam", type=int, default=64)
    parser.add_argument("--component-max-edges", type=int, default=0)
    parser.add_argument("--component-expand-branch-points", type=int, default=16)
    parser.add_argument("--component-max-long-pair-rate", type=float, default=-1.0)
    parser.add_argument("--component-recycled-pair-fraction", type=float, default=0.95)
    parser.add_argument("--component-min-novel-edge-support", type=int, default=5)
    parser.add_argument("--component-min-extra-edges", type=int, default=5)
    parser.add_argument("--component-trim-weak-end-bases", type=int, default=32)
    parser.add_argument("--component-trim-weak-end-max-cov-ratio", type=float, default=0.55)
    parser.add_argument("--component-stitch-overlap-bases", type=int, default=16)
    parser.add_argument("--component-contained-trim-bases", type=int, default=4)
    parser.add_argument("--component-near-duplicate-max-diffs", type=int, default=1)
    parser.add_argument("--component-prune-short-single-max-edges", type=int, default=4)
    parser.add_argument("--component-prune-short-single-max-bases", type=int, default=0)
    parser.add_argument("--component-prune-weak-single-max-len-fraction", type=float, default=0.0)
    parser.add_argument(
        "--component-prune-weak-single-min-adj-pair-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument("--component-prune-delete-patch-min-bridge-cov-ratio", type=float, default=0.0)
    parser.add_argument(
        "--component-prune-graph-delete-min-bridge-cov-ratio",
        type=float,
        default=0.0,
    )
    parser.add_argument("--component-prune-short-relative-max-len-fraction", type=float, default=0.0)
    parser.add_argument("--component-prune-short-relative-min-longer-paths", type=int, default=0)
    parser.add_argument("--component-prune-short-relative-max-bridge-cov-ratio", type=float, default=0.0)
    parser.add_argument("--component-junction-stitch", action="store_true")
    parser.add_argument("--component-junction-stitch-overlap-bases", type=int, default=16)
    parser.add_argument("--component-junction-delete-min-anchor-bases", type=int, default=80)
    parser.add_argument("--component-junction-delete-min-bases", type=int, default=40)
    parser.add_argument("--component-junction-delete-max-bases", type=int, default=360)
    parser.add_argument("--component-junction-delete-max-patches", type=int, default=8)
    parser.add_argument("--component-graph-delete-min-novel-kmers", type=int, default=20)
    parser.add_argument("--component-graph-delete-min-bases", type=int, default=40)
    parser.add_argument("--component-graph-delete-max-bases", type=int, default=360)
    parser.add_argument("--component-graph-delete-max-patches", type=int, default=8)
    parser.add_argument("--component-graph-delete-allow-recycled", action="store_true")
    parser.add_argument("--component-graph-delete-recycled-min-anchor-parts", type=int, default=2)
    parser.add_argument("--component-graph-delete-recycled-emit-min-anchor-parts", type=int, default=2)
    parser.add_argument("--component-record-delete-min-source-novel-kmers", type=int, default=20)
    parser.add_argument("--component-record-delete-min-bases", type=int, default=40)
    parser.add_argument("--component-record-delete-max-bases", type=int, default=360)
    parser.add_argument("--component-record-delete-max-patches", type=int, default=0)
    parser.add_argument("--component-record-delete-allow-plain-source", action="store_true")
    parser.add_argument("--component-reciprocal-chain-min-overlap-bases", type=int, default=0)
    parser.add_argument("--component-reciprocal-chain-min-prefix-bases", type=int, default=200)
    parser.add_argument("--component-reciprocal-chain-min-suffix-bases", type=int, default=120)
    parser.add_argument("--component-reciprocal-chain-min-discard-bases", type=int, default=80)
    parser.add_argument("--component-reciprocal-chain-max-patches", type=int, default=0)
    parser.add_argument("--component-singleton-chain-min-length", type=int, default=0)
    parser.add_argument("--component-singleton-chain-min-bridge-support-sum", type=int, default=0)
    parser.add_argument("--component-singleton-chain-max-patches", type=int, default=0)
    parser.add_argument("--component-boundary-join-max-patches", type=int, default=0)
    parser.add_argument(
        "--component-boundary-join-stage",
        choices=("final", "pre-containment"),
        default="final",
    )
    parser.add_argument("--component-boundary-join-min-prefix-bases", type=int, default=200)
    parser.add_argument("--component-boundary-join-min-suffix-bases", type=int, default=120)
    parser.add_argument("--component-boundary-join-min-output-bases", type=int, default=500)
    parser.add_argument("--component-boundary-join-max-output-bases", type=int, default=1800)
    parser.add_argument("--component-boundary-join-max-exact-overlap", type=int, default=80)
    parser.add_argument("--component-boundary-join-max-join-novel-kmers", type=int, default=0)
    parser.add_argument("--component-boundary-join-min-local-fit-improvement", type=float, default=0.10)
    parser.add_argument("--component-boundary-join-min-local-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--component-boundary-join-min-pair-consistency-fraction", type=float, default=1.20)
    parser.add_argument("--component-boundary-join-min-long-pair-fraction", type=float, default=2.0)
    parser.add_argument("--component-boundary-join-max-long-pair-fraction", type=float, default=100.0)
    parser.add_argument("--component-boundary-join-min-cross-pair-support-max", type=int, default=100)
    parser.add_argument("--component-boundary-join-max-candidates-per-pair", type=int, default=32)
    parser.add_argument("--component-boundary-join-max-candidates-per-component", type=int, default=100)
    parser.add_argument("--component-boundary-join-max-selected-per-component", type=int, default=2)
    parser.add_argument("--component-boundary-join-diagnostics", action="store_true")
    parser.add_argument("--component-boundary-join-candidates", action="store_true")
    parser.add_argument("--component-boundary-join-candidate-sweep", action="store_true")
    parser.add_argument(
        "--component-boundary-join-candidate-sweep-thresholds",
        default="0,0.01,0.05,0.1,0.2,0.5,1",
    )
    parser.add_argument(
        "--component-boundary-join-candidate-sweep-observed",
        action="store_true",
    )
    parser.add_argument("--component-boundary-join-rescue-min-bridge-support-sum", type=int, default=0)
    parser.add_argument("--component-boundary-join-rescue-min-score", type=float, default=0.0)
    parser.add_argument("--component-boundary-join-rescue-min-local-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--component-boundary-join-rescue-max-min-bridge-support", type=int, default=1)
    parser.add_argument("--component-boundary-join-rescue-allow-graph-fill-free", action="store_true")
    parser.add_argument(
        "--component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--component-boundary-join-rescue-max-effect-min-end-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument("--component-internal-merge-min-overlap-bases", type=int, default=0)
    parser.add_argument("--component-internal-merge-max-overlap-bases", type=int, default=160)
    parser.add_argument("--component-internal-merge-min-added-bases", type=int, default=100)
    parser.add_argument("--component-internal-merge-max-patches", type=int, default=8)
    parser.add_argument("--component-prefix-graft-min-anchor-bases", type=int, default=80)
    parser.add_argument("--component-prefix-graft-min-added-bases", type=int, default=80)
    parser.add_argument("--component-prefix-graft-max-patches", type=int, default=8)
    parser.add_argument("--component-suffix-graft-min-anchor-bases", type=int, default=80)
    parser.add_argument("--component-suffix-graft-min-added-bases", type=int, default=80)
    parser.add_argument("--component-suffix-graft-max-patches", type=int, default=8)
    parser.add_argument("--component-bubble-merge-min-anchor-bases", type=int, default=80)
    parser.add_argument("--component-bubble-merge-min-gap-bases", type=int, default=40)
    parser.add_argument("--component-bubble-merge-max-gap-bases", type=int, default=360)
    parser.add_argument("--component-bubble-merge-min-novel-kmers", type=int, default=20)
    parser.add_argument("--component-bubble-merge-max-patches", type=int, default=8)
    parser.add_argument("--component-terminal-extend-edges", type=int, default=2)
    parser.add_argument("--component-crossover-paths-per-component", type=int, default=8)
    parser.add_argument("--component-crossover-min-length-fraction", type=float, default=0.55)
    parser.add_argument("--component-crossover-connector-edges", type=int, default=2)
    parser.add_argument("--component-crossover-connector-min-support", type=int, default=5)
    parser.add_argument("--component-min-residual-coverage-fraction", type=float, default=0.0)
    parser.add_argument("--component-min-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--component-prune-low-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--component-prune-high-fit-residual-fraction", type=float, default=0.0)
    parser.add_argument("--component-prune-fit-soft-only", action="store_true")
    parser.add_argument(
        "--component-prune-exact-delete-preset",
        choices=["none", "guarded-isolated"],
        default="none",
    )
    parser.add_argument("--component-prune-exact-delete-min-deleted-bases", type=int, default=0)
    parser.add_argument("--component-prune-exact-delete-max-source-targets", type=int, default=0)
    parser.add_argument(
        "--component-prune-exact-delete-max-abundance-fraction-ratio",
        type=float,
        default=0.0,
    )
    parser.add_argument("--component-prune-exact-delete-max-target-unique-kmers", type=int, default=0)
    parser.add_argument("--component-prune-exact-delete-soft-normal-only", action="store_true")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    eval_k = args.eval_k or args.k
    rows = []

    for variant in parse_variants(args.variants):
        config = VARIANTS[variant]
        variant_dir = outdir / variant
        variant_dir.mkdir(parents=True, exist_ok=True)
        assembly = variant_dir / "mintx.fa"
        report = variant_dir / "mintx.report.tsv"
        cmd = mintx_command(args, config, variant_dir, assembly, report)
        result = run_command(variant, cmd, variant_dir)

        row = {
            "variant": variant,
            "status": "ok" if result.returncode == 0 else "failed",
            "seconds": f"{result.seconds:.3f}",
            "peak_rss_bytes": result.peak_rss_bytes or "",
            "returncode": result.returncode,
            "command": " ".join(cmd),
        }
        row.update(prefix_keys(read_metric_tsv(report), "report_"))

        if args.truth and result.returncode == 0:
            eval_path = variant_dir / "mintx.eval.tsv"
            eval_details_path = (
                variant_dir / "mintx.per_transcript.tsv"
                if args.per_transcript_details
                else None
            )
            eval_cmd = [
                "python3",
                str(Path(__file__).with_name("evaluate_sim.py")),
                "--truth",
                args.truth,
                "--assembly",
                str(assembly),
                "--out",
                str(eval_path),
                "-k",
                str(eval_k),
            ]
            if eval_details_path is not None:
                eval_cmd.extend(["--per-transcript-out", str(eval_details_path)])
            eval_proc = subprocess.run(eval_cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            row["eval_status"] = "ok" if eval_proc.returncode == 0 else "failed"
            if eval_proc.returncode != 0:
                (variant_dir / "evaluate_sim.log").write_text(eval_proc.stdout + eval_proc.stderr)
            row.update(prefix_keys(read_metric_tsv(eval_path), "eval_"))
            if eval_details_path is not None and eval_details_path.exists():
                row["eval_per_transcript"] = str(eval_details_path)
            if args.paths:
                row.update(
                    evaluate_assembly(
                        args.truth,
                        variant_dir / "mintx.paths.fa",
                        variant_dir / "mintx.paths.eval.tsv",
                        variant_dir / "mintx.paths.per_transcript.tsv"
                        if args.per_transcript_details
                        else None,
                        variant_dir / "evaluate_sim_paths.log",
                        eval_k,
                        "path_eval",
                    )
                )
            if args.component_paths:
                row.update(
                    evaluate_assembly(
                        args.truth,
                        variant_dir / "mintx.component_paths.fa",
                        variant_dir / "mintx.component_paths.eval.tsv",
                        variant_dir / "mintx.component_paths.per_transcript.tsv"
                        if args.per_transcript_details
                        else None,
                        variant_dir / "evaluate_sim_component_paths.log",
                        eval_k,
                        "component_eval",
                    )
                )
            if args.junction_contigs:
                junction_fasta = variant_dir / "mintx.junction_contigs.fa"
                row.update(
                    evaluate_assembly(
                        args.truth,
                        junction_fasta,
                        variant_dir / "mintx.junction_contigs.eval.tsv",
                        variant_dir / "mintx.junction_contigs.per_transcript.tsv"
                        if args.per_transcript_details
                        else None,
                        variant_dir / "evaluate_sim_junction_contigs.log",
                        eval_k,
                        "junction_eval",
                    )
                )
                if args.component_paths:
                    union_fasta = variant_dir / "mintx.component_plus_junction.fa"
                    concatenate_files(
                        [
                            variant_dir / "mintx.component_paths.fa",
                            junction_fasta,
                        ],
                        union_fasta,
                    )
                    row.update(
                        evaluate_assembly(
                            args.truth,
                            union_fasta,
                            variant_dir / "mintx.component_plus_junction.eval.tsv",
                            variant_dir / "mintx.component_plus_junction.per_transcript.tsv"
                            if args.per_transcript_details
                            else None,
                            variant_dir / "evaluate_sim_component_plus_junction.log",
                            eval_k,
                            "component_junction_union_eval",
                        )
                    )
            if args.component_source_sink_candidates:
                source_sink_fasta = variant_dir / "mintx.source_sink_candidates.fa"
                row.update(
                    evaluate_assembly(
                        args.truth,
                        source_sink_fasta,
                        variant_dir / "mintx.source_sink_candidates.eval.tsv",
                        variant_dir / "mintx.source_sink_candidates.per_transcript.tsv"
                        if args.per_transcript_details
                        else None,
                        variant_dir / "evaluate_sim_source_sink_candidates.log",
                        eval_k,
                        "source_sink_eval",
                    )
                )
                if args.component_paths:
                    union_fasta = variant_dir / "mintx.component_plus_source_sink.fa"
                    concatenate_files(
                        [
                            variant_dir / "mintx.component_paths.fa",
                            source_sink_fasta,
                        ],
                        union_fasta,
                    )
                    row.update(
                        evaluate_assembly(
                            args.truth,
                            union_fasta,
                            variant_dir / "mintx.component_plus_source_sink.eval.tsv",
                            variant_dir / "mintx.component_plus_source_sink.per_transcript.tsv"
                            if args.per_transcript_details
                            else None,
                            variant_dir / "evaluate_sim_component_plus_source_sink.log",
                            eval_k,
                            "component_source_sink_union_eval",
                        )
                    )
        if result.returncode == 0:
            row.update(run_boundary_join_candidate_sweep(args, variant_dir, eval_k))
        rows.append(row)

    matrix_path = outdir / "matrix.tsv"
    write_matrix(matrix_path, rows)
    print(matrix_path)
    return 0


def evaluate_assembly(
    truth: str,
    assembly: Path,
    out_path: Path,
    details_path: Path | None,
    log_path: Path,
    eval_k: int,
    prefix: str,
) -> dict[str, str]:
    cmd = [
        "python3",
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        truth,
        "--assembly",
        str(assembly),
        "--out",
        str(out_path),
        "-k",
        str(eval_k),
    ]
    if details_path is not None:
        cmd.extend(["--per-transcript-out", str(details_path)])
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    row = {f"{prefix}_status": "ok" if proc.returncode == 0 else "failed"}
    if proc.returncode != 0:
        log_path.write_text(proc.stdout + proc.stderr)
    row.update(prefix_keys(read_metric_tsv(out_path), f"{prefix}_"))
    if details_path is not None and details_path.exists():
        row[f"{prefix}_per_transcript"] = str(details_path)
    return row


def concatenate_files(inputs: list[Path], output: Path) -> None:
    with output.open("w") as out_handle:
        for path in inputs:
            if not path.exists():
                continue
            text = path.read_text()
            out_handle.write(text)
            if text and not text.endswith("\n"):
                out_handle.write("\n")


def run_boundary_join_candidate_sweep(
    args: argparse.Namespace,
    variant_dir: Path,
    eval_k: int,
) -> dict[str, str]:
    if not args.component_boundary_join_candidate_sweep:
        return {}

    candidate_path = variant_dir / "mintx.component_boundary_join_candidates.fa"
    sweep_path = variant_dir / "mintx.component_boundary_join_candidate_sweep.tsv"
    records_path = variant_dir / "mintx.component_boundary_join_candidate_records.tsv"
    log_path = variant_dir / "mintx.component_boundary_join_candidate_sweep.log"
    result = {
        "boundary_join_candidate_sweep_status": "",
        "boundary_join_candidate_sweep": str(sweep_path),
        "boundary_join_candidate_sweep_candidates": str(candidate_path),
        "boundary_join_candidate_sweep_records": str(records_path),
        "boundary_join_candidate_sweep_truth_status": "",
        "boundary_join_candidate_sweep_truth_eval": "",
        "boundary_join_candidate_sweep_truth_per_record": "",
        "boundary_join_candidate_sweep_truth_log": "",
        "boundary_join_candidate_sweep_truth_command": "",
        "boundary_join_candidate_sweep_log": str(log_path),
        "boundary_join_candidate_sweep_command": "",
    }
    if not candidate_path.exists():
        result["boundary_join_candidate_sweep_status"] = "missing_candidates"
        log_path.write_text(f"missing boundary-join candidate FASTA: {candidate_path}\n")
        return result

    per_record_path = None
    if args.truth:
        truth_result = run_boundary_join_candidate_truth_eval(
            args.truth,
            candidate_path,
            variant_dir,
            eval_k,
        )
        result.update(truth_result)
        if truth_result.get("boundary_join_candidate_sweep_truth_status") == "ok":
            per_record_path = Path(truth_result["boundary_join_candidate_sweep_truth_per_record"])

    cmd = [
        "python3",
        str(Path(__file__).with_name("summarize_boundary_join_candidates.py")),
        f"mintx={candidate_path}",
        "--out",
        str(sweep_path),
        "--records-out",
        str(records_path),
        "--thresholds",
        args.component_boundary_join_candidate_sweep_thresholds,
        "--threshold",
        str(args.component_boundary_join_min_local_fit_abundance_fraction),
    ]
    if per_record_path is not None:
        cmd.extend(["--per-record", str(per_record_path)])
    if args.component_boundary_join_candidate_sweep_observed:
        cmd.append("--include-observed-thresholds")
    result["boundary_join_candidate_sweep_command"] = " ".join(cmd)

    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["boundary_join_candidate_sweep_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["boundary_join_candidate_sweep_status"] = "ok"
    result.update(
        boundary_join_candidate_sweep_gate_metrics(
            sweep_path,
            args.component_boundary_join_min_local_fit_abundance_fraction,
        )
    )
    return result


def run_boundary_join_candidate_truth_eval(
    truth: str,
    candidate_path: Path,
    variant_dir: Path,
    eval_k: int,
) -> dict[str, str]:
    eval_path = variant_dir / "mintx.component_boundary_join_candidates.eval.tsv"
    per_record_path = variant_dir / "mintx.component_boundary_join_candidates.per_record.tsv"
    log_path = variant_dir / "mintx.component_boundary_join_candidates.evaluate_sim.log"
    cmd = [
        "python3",
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        truth,
        "--assembly",
        str(candidate_path),
        "--out",
        str(eval_path),
        "--per-record-out",
        str(per_record_path),
        "-k",
        str(eval_k),
    ]
    result = {
        "boundary_join_candidate_sweep_truth_status": "",
        "boundary_join_candidate_sweep_truth_eval": str(eval_path),
        "boundary_join_candidate_sweep_truth_per_record": str(per_record_path),
        "boundary_join_candidate_sweep_truth_log": str(log_path),
        "boundary_join_candidate_sweep_truth_command": " ".join(cmd),
    }
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["boundary_join_candidate_sweep_truth_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["boundary_join_candidate_sweep_truth_status"] = "ok"
    return result


def boundary_join_candidate_sweep_gate_metrics(path: Path, threshold: float) -> dict[str, str]:
    result = {"boundary_join_candidate_sweep_gate_threshold": format_number(threshold)}
    if not path.exists():
        return result
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    gate_row = first_threshold_row(rows, threshold)
    if gate_row is None:
        return result
    for source_key, target_key in [
        ("records", "gate_records"),
        ("kept_records", "gate_kept_records"),
        ("dropped_records", "gate_dropped_records"),
        ("positive_records", "gate_positive_records"),
        ("kept_positive_records", "gate_kept_positive_records"),
        ("dropped_positive_records", "gate_dropped_positive_records"),
        ("positive_recall", "gate_positive_recall"),
        ("rejected_records", "gate_rejected_records"),
        ("kept_rejected_records", "gate_kept_rejected_records"),
        ("dropped_rejected_records", "gate_dropped_rejected_records"),
        ("rejected_drop_rate", "gate_rejected_drop_rate"),
        ("unknown_records", "gate_unknown_records"),
        ("truth_evaluated_records", "gate_truth_evaluated_records"),
        ("truth_supported_records", "gate_truth_supported_records"),
        ("kept_truth_supported_records", "gate_kept_truth_supported_records"),
        ("dropped_truth_supported_records", "gate_dropped_truth_supported_records"),
        ("truth_supported_recall", "gate_truth_supported_recall"),
        ("truth_contained_records", "gate_truth_contained_records"),
        ("kept_truth_contained_records", "gate_kept_truth_contained_records"),
        ("dropped_truth_contained_records", "gate_dropped_truth_contained_records"),
        ("truth_contained_recall", "gate_truth_contained_recall"),
        ("truth_uncontained_records", "gate_truth_uncontained_records"),
        ("kept_truth_uncontained_records", "gate_kept_truth_uncontained_records"),
        ("dropped_truth_uncontained_records", "gate_dropped_truth_uncontained_records"),
        ("truth_uncontained_drop_rate", "gate_truth_uncontained_drop_rate"),
        ("consolidating_records", "gate_consolidating_records"),
        ("kept_consolidating_records", "gate_kept_consolidating_records"),
        ("dropped_consolidating_records", "gate_dropped_consolidating_records"),
        ("consolidating_recall", "gate_consolidating_recall"),
        ("positive_consolidating_records", "gate_positive_consolidating_records"),
        (
            "kept_positive_consolidating_records",
            "gate_kept_positive_consolidating_records",
        ),
        (
            "truth_supported_consolidating_records",
            "gate_truth_supported_consolidating_records",
        ),
        (
            "kept_truth_supported_consolidating_records",
            "gate_kept_truth_supported_consolidating_records",
        ),
        (
            "truth_uncontained_consolidating_records",
            "gate_truth_uncontained_consolidating_records",
        ),
        (
            "dropped_truth_uncontained_consolidating_records",
            "gate_dropped_truth_uncontained_consolidating_records",
        ),
        (
            "truth_uncontained_consolidating_drop_rate",
            "gate_truth_uncontained_consolidating_drop_rate",
        ),
        ("existing_container_records", "gate_existing_container_records"),
        (
            "existing_container_same_component_records",
            "gate_existing_container_same_component_records",
        ),
        ("existing_container_exact_records", "gate_existing_container_exact_records"),
        ("existing_container_prefix_records", "gate_existing_container_prefix_records"),
        ("existing_container_suffix_records", "gate_existing_container_suffix_records"),
        ("existing_container_internal_records", "gate_existing_container_internal_records"),
        (
            "existing_container_left_overhang_records",
            "gate_existing_container_left_overhang_records",
        ),
        (
            "existing_container_right_overhang_records",
            "gate_existing_container_right_overhang_records",
        ),
        ("non_existing_container_records", "gate_non_existing_container_records"),
        (
            "kept_non_existing_container_records",
            "gate_kept_non_existing_container_records",
        ),
        (
            "dropped_non_existing_container_records",
            "gate_dropped_non_existing_container_records",
        ),
        (
            "non_existing_container_recall",
            "gate_non_existing_container_recall",
        ),
        (
            "truth_supported_non_existing_container_records",
            "gate_truth_supported_non_existing_container_records",
        ),
        (
            "kept_truth_supported_non_existing_container_records",
            "gate_kept_truth_supported_non_existing_container_records",
        ),
        (
            "dropped_truth_supported_non_existing_container_records",
            "gate_dropped_truth_supported_non_existing_container_records",
        ),
        (
            "truth_supported_non_existing_container_recall",
            "gate_truth_supported_non_existing_container_recall",
        ),
        (
            "truth_uncontained_non_existing_container_records",
            "gate_truth_uncontained_non_existing_container_records",
        ),
        (
            "kept_truth_uncontained_non_existing_container_records",
            "gate_kept_truth_uncontained_non_existing_container_records",
        ),
        (
            "dropped_truth_uncontained_non_existing_container_records",
            "gate_dropped_truth_uncontained_non_existing_container_records",
        ),
        (
            "truth_uncontained_non_existing_container_drop_rate",
            "gate_truth_uncontained_non_existing_container_drop_rate",
        ),
    ]:
        result[f"boundary_join_candidate_sweep_{target_key}"] = gate_row.get(source_key, "")
    return result


def first_threshold_row(rows: list[dict[str, str]], threshold: float) -> dict[str, str] | None:
    for row in rows:
        raw_threshold = row.get("threshold")
        if raw_threshold is None or not is_number(raw_threshold):
            continue
        if math.isclose(float(raw_threshold), threshold, rel_tol=0.0, abs_tol=1e-12):
            return row
    return None


def parse_variants(value: str) -> list[str]:
    variants = [item.strip() for item in value.split(",") if item.strip()]
    unknown = [item for item in variants if item not in VARIANTS]
    if unknown:
        raise SystemExit(f"unknown variants: {', '.join(unknown)}")
    return variants


def mintx_command(args: argparse.Namespace, config: dict[str, object], outdir: Path, assembly: Path, report: Path) -> list[str]:
    cmd = [
        args.mintx_bin,
        "assemble",
        "--engine", "legacy",
        "-1",
        args.left,
        *(["-2", args.right, "--check-pair-ids"] if args.right else []),
        "-k",
        str(args.k),
        "-m",
        str(args.min_count),
        "-l",
        str(args.min_len),
        "--counter",
        str(config["counter"]),
        "--minimizer-len",
        str(config["minimizer_len"]),
        "--buckets",
        str(config["buckets"]),
        "--max-bucket-kmers",
        str(config["max_bucket_kmers"]),
        "--split-buckets",
        str(config["split_buckets"]),
        "--max-split-depth",
        str(config["max_split_depth"]),
        "--bucket-overflow",
        str(config["bucket_overflow"]),
        "--merge-fan-in",
        str(config["merge_fan_in"]),
        "--work-dir",
        str(outdir / "mintx-buckets"),
        "-o",
        str(assembly),
        "--primary-output-mode",
        args.primary_output_mode,
        "--report",
        str(report),
    ]
    if args.revcomp_left:
        cmd.append("--revcomp-left")
    if args.revcomp_right:
        cmd.append("--revcomp-right")
    if args.gfa:
        cmd.extend(["--gfa", str(outdir / "mintx.gfa")])
    if args.bridges:
        cmd.extend(["--bridges", str(outdir / "mintx.bridges.tsv")])
    if args.pair_links:
        cmd.extend(["--pair-links", str(outdir / "mintx.pair_links.tsv")])
    if args.components:
        cmd.extend(["--components", str(outdir / "mintx.components.tsv")])
    if args.paths:
        cmd.extend(["--paths", str(outdir / "mintx.paths.fa")])
    if args.junction_contigs:
        cmd.extend(["--junction-contigs", str(outdir / "mintx.junction_contigs.fa")])
    if args.component_paths:
        cmd.extend(["--component-paths", str(outdir / "mintx.component_paths.fa")])
    if args.component_source_sink_candidates:
        cmd.extend(
            [
                "--component-source-sink-candidates",
                str(outdir / "mintx.source_sink_candidates.fa"),
            ]
        )
    if args.component_boundary_join_candidates or args.component_boundary_join_candidate_sweep:
        cmd.extend(
            [
                "--component-boundary-join-candidates",
                str(outdir / "mintx.component_boundary_join_candidates.fa"),
            ]
        )
    cmd.extend(["--component-preset", args.component_preset])
    cmd.extend(
        [
            "--component-read-terminal-extend-preset",
            args.component_read_terminal_extend_preset,
            "--component-read-terminal-extend-select",
            args.component_read_terminal_extend_select,
            "--component-read-terminal-extend-prefix-max-same-component-shared-fraction",
            str(args.component_read_terminal_extend_prefix_max_same_component_shared_fraction),
            "--component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase",
            str(
                args.component_read_terminal_extend_prefix_max_same_component_shared_fraction_increase
            ),
            "--component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase",
            str(
                args.component_read_terminal_extend_suffix_max_same_component_shared_fraction_increase
            ),
            "--component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
            str(
                args.component_read_terminal_extend_prefix_max_terminal_same_component_shared_fraction
            ),
            "--component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
            str(
                args.component_read_terminal_extend_suffix_max_terminal_same_component_shared_fraction
            ),
            "--component-read-terminal-extend-require-max-shared-path-relation",
            args.component_read_terminal_extend_require_max_shared_path_relation,
            "--component-read-terminal-extend-prefix-min-contained-records",
            str(args.component_read_terminal_extend_prefix_min_contained_records),
            "--component-read-terminal-extend-suffix-min-contained-records",
            str(args.component_read_terminal_extend_suffix_min_contained_records),
            "--component-read-terminal-post-prefix-graft-min-anchor-bases",
            str(args.component_read_terminal_post_prefix_graft_min_anchor_bases),
            "--component-read-terminal-post-prefix-graft-min-added-bases",
            str(args.component_read_terminal_post_prefix_graft_min_added_bases),
            "--component-read-terminal-post-prefix-graft-max-patches",
            str(args.component_read_terminal_post_prefix_graft_max_patches),
            "--component-read-terminal-post-prefix-graft-min-replaced-sources",
            str(args.component_read_terminal_post_prefix_graft_min_replaced_sources),
            "--component-read-terminal-post-prefix-graft-min-contained-records",
            str(args.component_read_terminal_post_prefix_graft_min_contained_records),
        ]
    )
    cmd.extend(["--path-mode", args.path_mode])
    cmd.extend(["--path-score-margin", str(args.path_score_margin)])
    cmd.extend(["--max-path-edges", str(args.max_path_edges)])
    cmd.extend(["--min-path-bridge-support", str(args.min_path_bridge_support)])
    cmd.extend(["--min-path-len", str(args.min_path_len)])
    if args.path_fill_graph:
        cmd.append("--path-fill-graph")
    cmd.extend(
        [
            "--path-approx-overlap-compact-min-overlap",
            str(args.path_approx_overlap_compact_min_overlap),
            "--path-approx-overlap-compact-max-overlap",
            str(args.path_approx_overlap_compact_max_overlap),
            "--path-approx-overlap-compact-min-identity",
            str(args.path_approx_overlap_compact_min_identity),
            "--path-approx-overlap-compact-seed-k",
            str(args.path_approx_overlap_compact_seed_k),
            "--path-approx-overlap-compact-max-prefix-hits",
            str(args.path_approx_overlap_compact_max_prefix_hits),
            "--path-approx-overlap-compact-max-iterations",
            str(args.path_approx_overlap_compact_max_iterations),
            "--path-approx-overlap-compact-min-candidate-score-margin",
            str(args.path_approx_overlap_compact_min_candidate_score_margin),
            "--path-approx-overlap-compact-require-path-compatible-below-overlap",
            str(args.path_approx_overlap_compact_require_path_compatible_below_overlap),
            "--path-approx-overlap-compact-noncompatible-min-pair-support",
            str(args.path_approx_overlap_compact_noncompatible_min_pair_support),
            "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
            str(args.path_approx_overlap_compact_noncompatible_pair_support_below_overlap),
            *(
                ["--path-approx-overlap-compact-noncompatible-pair-reciprocal-best"]
                if args.path_approx_overlap_compact_noncompatible_pair_reciprocal_best
                else []
            ),
            "--path-approx-overlap-compact-noncompatible-min-pair-dominance",
            str(args.path_approx_overlap_compact_noncompatible_min_pair_dominance),
            "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
            str(args.path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum),
            "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
            str(args.path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum),
            "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
            str(
                args.path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction
            ),
            "--path-approx-overlap-compact-noncompatible-risk-preset",
            args.path_approx_overlap_compact_noncompatible_risk_preset,
            "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
            str(args.path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap),
            "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
            str(args.path_approx_overlap_compact_noncompatible_min_solid_junction_kmers),
            "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
            str(args.path_approx_overlap_compact_noncompatible_solid_junction_below_overlap),
            "--path-approx-overlap-compact-min-solid-junction-kmers",
            str(args.path_approx_overlap_compact_min_solid_junction_kmers),
            "--path-approx-overlap-compact-min-solid-junction-fraction",
            str(args.path_approx_overlap_compact_min_solid_junction_fraction),
            "--path-near-contained-identity",
            str(args.path_near_contained_identity),
            "--path-near-contained-max-overhang",
            str(args.path_near_contained_max_overhang),
            "--path-near-contained-seed-k",
            str(args.path_near_contained_seed_k),
            "--path-near-contained-max-len",
            str(args.path_near_contained_max_len),
            *(
                ["--path-near-contained-forward-only"]
                if args.path_near_contained_forward_only
                else []
            ),
            "--path-prune-pure-graph-fill-max-len",
            str(args.path_prune_pure_graph_fill_max_len),
            "--path-prune-pure-graph-fill-max-mean-cov",
            str(args.path_prune_pure_graph_fill_max_mean_cov),
            "--path-prune-pure-graph-fill-keep-min-bridge-support-sum",
            str(args.path_prune_pure_graph_fill_keep_min_bridge_support_sum),
            "--path-skip-pure-graph-fill-max-len",
            str(args.path_skip_pure_graph_fill_max_len),
            "--path-skip-pure-graph-fill-max-mean-cov",
            str(args.path_skip_pure_graph_fill_max_mean_cov),
        ]
    )
    if args.path_graph_fill_unbridged_endpoints:
        cmd.append("--path-graph-fill-unbridged-endpoints")
    if args.path_graph_fill_after_bridge_cover:
        cmd.append("--path-graph-fill-after-bridge-cover")
    cmd.extend(
        [
            "--path-graph-fill-max-coverage-ratio",
            str(args.path_graph_fill_max_coverage_ratio),
            "--path-graph-fill-min-pair-support",
            str(args.path_graph_fill_min_pair_support),
            "--path-graph-fill-pair-span-bonus",
            str(args.path_graph_fill_pair_span_bonus),
        ]
    )
    cmd.extend(["--junction-min-bridge-support", str(args.junction_min_bridge_support)])
    cmd.extend(["--junction-min-len", str(args.junction_min_len)])
    cmd.extend(["--component-paths-per-component", str(args.component_paths_per_component)])
    cmd.extend(["--component-beam", str(args.component_beam)])
    cmd.extend(["--component-max-edges", str(args.component_max_edges)])
    cmd.extend(["--component-expand-branch-points", str(args.component_expand_branch_points)])
    cmd.append(f"--component-max-long-pair-rate={args.component_max_long_pair_rate}")
    cmd.extend(["--component-recycled-pair-fraction", str(args.component_recycled_pair_fraction)])
    cmd.extend(["--component-min-novel-edge-support", str(args.component_min_novel_edge_support)])
    cmd.extend(["--component-min-extra-edges", str(args.component_min_extra_edges)])
    cmd.extend(["--component-trim-weak-end-bases", str(args.component_trim_weak_end_bases)])
    cmd.extend(
        [
            "--component-trim-weak-end-max-cov-ratio",
            str(args.component_trim_weak_end_max_cov_ratio),
        ]
    )
    cmd.extend(["--component-stitch-overlap-bases", str(args.component_stitch_overlap_bases)])
    cmd.extend(["--component-contained-trim-bases", str(args.component_contained_trim_bases)])
    cmd.extend(["--component-near-duplicate-max-diffs", str(args.component_near_duplicate_max_diffs)])
    cmd.extend(
        [
            "--component-prune-short-single-max-edges",
            str(args.component_prune_short_single_max_edges),
        ]
    )
    cmd.extend(
        [
            "--component-prune-short-single-max-bases",
            str(args.component_prune_short_single_max_bases),
        ]
    )
    cmd.extend(
        [
            "--component-prune-weak-single-max-len-fraction",
            str(args.component_prune_weak_single_max_len_fraction),
        ]
    )
    cmd.extend(
        [
            "--component-prune-weak-single-min-adj-pair-fraction",
            str(args.component_prune_weak_single_min_adj_pair_fraction),
        ]
    )
    cmd.extend(
        [
            "--component-prune-delete-patch-min-bridge-cov-ratio",
            str(args.component_prune_delete_patch_min_bridge_cov_ratio),
        ]
    )
    cmd.extend(
        [
            "--component-prune-graph-delete-min-bridge-cov-ratio",
            str(args.component_prune_graph_delete_min_bridge_cov_ratio),
        ]
    )
    cmd.extend(
        [
            "--component-prune-short-relative-max-len-fraction",
            str(args.component_prune_short_relative_max_len_fraction),
        ]
    )
    cmd.extend(
        [
            "--component-prune-short-relative-min-longer-paths",
            str(args.component_prune_short_relative_min_longer_paths),
        ]
    )
    cmd.extend(
        [
            "--component-prune-short-relative-max-bridge-cov-ratio",
            str(args.component_prune_short_relative_max_bridge_cov_ratio),
        ]
    )
    if args.component_junction_stitch:
        cmd.append("--component-junction-stitch")
    cmd.extend(
        [
            "--component-junction-stitch-overlap-bases",
            str(args.component_junction_stitch_overlap_bases),
        ]
    )
    cmd.extend(
        [
            "--component-junction-delete-min-anchor-bases",
            str(args.component_junction_delete_min_anchor_bases),
            "--component-junction-delete-min-bases",
            str(args.component_junction_delete_min_bases),
            "--component-junction-delete-max-bases",
            str(args.component_junction_delete_max_bases),
            "--component-junction-delete-max-patches",
            str(args.component_junction_delete_max_patches),
            "--component-graph-delete-min-novel-kmers",
            str(args.component_graph_delete_min_novel_kmers),
            "--component-graph-delete-min-bases",
            str(args.component_graph_delete_min_bases),
            "--component-graph-delete-max-bases",
            str(args.component_graph_delete_max_bases),
            "--component-graph-delete-max-patches",
            str(args.component_graph_delete_max_patches),
            "--component-graph-delete-recycled-min-anchor-parts",
            str(args.component_graph_delete_recycled_min_anchor_parts),
            "--component-graph-delete-recycled-emit-min-anchor-parts",
            str(args.component_graph_delete_recycled_emit_min_anchor_parts),
            "--component-record-delete-min-source-novel-kmers",
            str(args.component_record_delete_min_source_novel_kmers),
            "--component-record-delete-min-bases",
            str(args.component_record_delete_min_bases),
            "--component-record-delete-max-bases",
            str(args.component_record_delete_max_bases),
            "--component-record-delete-max-patches",
            str(args.component_record_delete_max_patches),
            "--component-reciprocal-chain-min-overlap-bases",
            str(args.component_reciprocal_chain_min_overlap_bases),
            "--component-reciprocal-chain-min-prefix-bases",
            str(args.component_reciprocal_chain_min_prefix_bases),
            "--component-reciprocal-chain-min-suffix-bases",
            str(args.component_reciprocal_chain_min_suffix_bases),
            "--component-reciprocal-chain-min-discard-bases",
            str(args.component_reciprocal_chain_min_discard_bases),
            "--component-reciprocal-chain-max-patches",
            str(args.component_reciprocal_chain_max_patches),
            "--component-singleton-chain-min-length",
            str(args.component_singleton_chain_min_length),
            "--component-singleton-chain-min-bridge-support-sum",
            str(args.component_singleton_chain_min_bridge_support_sum),
            "--component-singleton-chain-max-patches",
            str(args.component_singleton_chain_max_patches),
            "--component-boundary-join-max-patches",
            str(args.component_boundary_join_max_patches),
            "--component-boundary-join-stage",
            args.component_boundary_join_stage,
            "--component-boundary-join-min-prefix-bases",
            str(args.component_boundary_join_min_prefix_bases),
            "--component-boundary-join-min-suffix-bases",
            str(args.component_boundary_join_min_suffix_bases),
            "--component-boundary-join-min-output-bases",
            str(args.component_boundary_join_min_output_bases),
            "--component-boundary-join-max-output-bases",
            str(args.component_boundary_join_max_output_bases),
            "--component-boundary-join-max-exact-overlap",
            str(args.component_boundary_join_max_exact_overlap),
            "--component-boundary-join-max-join-novel-kmers",
            str(args.component_boundary_join_max_join_novel_kmers),
            "--component-boundary-join-min-local-fit-improvement",
            str(args.component_boundary_join_min_local_fit_improvement),
            "--component-boundary-join-min-local-fit-abundance-fraction",
            str(args.component_boundary_join_min_local_fit_abundance_fraction),
            "--component-boundary-join-min-pair-consistency-fraction",
            str(args.component_boundary_join_min_pair_consistency_fraction),
            "--component-boundary-join-min-long-pair-fraction",
            str(args.component_boundary_join_min_long_pair_fraction),
            "--component-boundary-join-max-long-pair-fraction",
            str(args.component_boundary_join_max_long_pair_fraction),
            "--component-boundary-join-min-cross-pair-support-max",
            str(args.component_boundary_join_min_cross_pair_support_max),
            "--component-boundary-join-max-candidates-per-pair",
            str(args.component_boundary_join_max_candidates_per_pair),
            "--component-boundary-join-max-candidates-per-component",
            str(args.component_boundary_join_max_candidates_per_component),
            "--component-boundary-join-max-selected-per-component",
            str(args.component_boundary_join_max_selected_per_component),
            *(
                ["--component-boundary-join-diagnostics"]
                if args.component_boundary_join_diagnostics
                else []
            ),
            "--component-boundary-join-rescue-min-bridge-support-sum",
            str(args.component_boundary_join_rescue_min_bridge_support_sum),
            "--component-boundary-join-rescue-min-score",
            str(args.component_boundary_join_rescue_min_score),
            "--component-boundary-join-rescue-min-local-fit-abundance-fraction",
            str(args.component_boundary_join_rescue_min_local_fit_abundance_fraction),
            "--component-boundary-join-rescue-max-min-bridge-support",
            str(args.component_boundary_join_rescue_max_min_bridge_support),
            *(
                ["--component-boundary-join-rescue-allow-graph-fill-free"]
                if args.component_boundary_join_rescue_allow_graph_fill_free
                else []
            ),
            "--component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction",
            str(args.component_boundary_join_rescue_max_effect_prefix_suffix_overlap_fraction),
            "--component-boundary-join-rescue-max-effect-min-end-fraction",
            str(args.component_boundary_join_rescue_max_effect_min_end_fraction),
            "--component-internal-merge-min-overlap-bases",
            str(args.component_internal_merge_min_overlap_bases),
            "--component-internal-merge-max-overlap-bases",
            str(args.component_internal_merge_max_overlap_bases),
            "--component-internal-merge-min-added-bases",
            str(args.component_internal_merge_min_added_bases),
            "--component-internal-merge-max-patches",
            str(args.component_internal_merge_max_patches),
            "--component-prefix-graft-min-anchor-bases",
            str(args.component_prefix_graft_min_anchor_bases),
            "--component-prefix-graft-min-added-bases",
            str(args.component_prefix_graft_min_added_bases),
            "--component-prefix-graft-max-patches",
            str(args.component_prefix_graft_max_patches),
            "--component-suffix-graft-min-anchor-bases",
            str(args.component_suffix_graft_min_anchor_bases),
            "--component-suffix-graft-min-added-bases",
            str(args.component_suffix_graft_min_added_bases),
            "--component-suffix-graft-max-patches",
            str(args.component_suffix_graft_max_patches),
            "--component-bubble-merge-min-anchor-bases",
            str(args.component_bubble_merge_min_anchor_bases),
            "--component-bubble-merge-min-gap-bases",
            str(args.component_bubble_merge_min_gap_bases),
            "--component-bubble-merge-max-gap-bases",
            str(args.component_bubble_merge_max_gap_bases),
            "--component-bubble-merge-min-novel-kmers",
            str(args.component_bubble_merge_min_novel_kmers),
            "--component-bubble-merge-max-patches",
            str(args.component_bubble_merge_max_patches),
        ]
    )
    if args.component_graph_delete_allow_recycled:
        cmd.append("--component-graph-delete-allow-recycled")
    if args.component_record_delete_allow_plain_source:
        cmd.append("--component-record-delete-allow-plain-source")
    cmd.extend(["--component-terminal-extend-edges", str(args.component_terminal_extend_edges)])
    cmd.extend(
        [
            "--component-crossover-paths-per-component",
            str(args.component_crossover_paths_per_component),
        ]
    )
    cmd.extend(
        [
            "--component-crossover-min-length-fraction",
            str(args.component_crossover_min_length_fraction),
        ]
    )
    cmd.extend(
        [
            "--component-crossover-connector-edges",
            str(args.component_crossover_connector_edges),
        ]
    )
    cmd.extend(
        [
            "--component-crossover-connector-min-support",
            str(args.component_crossover_connector_min_support),
        ]
    )
    cmd.extend(
        [
            "--component-min-residual-coverage-fraction",
            str(args.component_min_residual_coverage_fraction),
        ]
    )
    cmd.extend(["--component-min-fit-abundance-fraction", str(args.component_min_fit_abundance_fraction)])
    cmd.extend(
        [
            "--component-prune-low-fit-abundance-fraction",
            str(args.component_prune_low_fit_abundance_fraction),
            "--component-prune-high-fit-residual-fraction",
            str(args.component_prune_high_fit_residual_fraction),
            *(
                ["--component-prune-fit-soft-only"]
                if args.component_prune_fit_soft_only
                else []
            ),
            "--component-prune-exact-delete-preset",
            args.component_prune_exact_delete_preset,
            "--component-prune-exact-delete-min-deleted-bases",
            str(args.component_prune_exact_delete_min_deleted_bases),
            "--component-prune-exact-delete-max-source-targets",
            str(args.component_prune_exact_delete_max_source_targets),
            "--component-prune-exact-delete-max-abundance-fraction-ratio",
            str(args.component_prune_exact_delete_max_abundance_fraction_ratio),
            "--component-prune-exact-delete-max-target-unique-kmers",
            str(args.component_prune_exact_delete_max_target_unique_kmers),
            *(
                ["--component-prune-exact-delete-soft-normal-only"]
                if args.component_prune_exact_delete_soft_normal_only
                else []
            ),
        ]
    )
    return cmd


class RunResult:
    def __init__(self, seconds: float, returncode: int, peak_rss_bytes: str | None):
        self.seconds = seconds
        self.returncode = returncode
        self.peak_rss_bytes = peak_rss_bytes


def run_command(name: str, cmd: list[str], outdir: Path) -> RunResult:
    log = outdir / f"{name}.log"
    start = time.perf_counter()
    timed_cmd = time_prefix() + cmd
    with log.open("w") as handle:
        handle.write("$ " + " ".join(timed_cmd) + "\n")
        handle.flush()
        proc = subprocess.run(timed_cmd, stdout=handle, stderr=subprocess.STDOUT, text=True)
    return RunResult(time.perf_counter() - start, proc.returncode, parse_peak_rss_bytes(log))


def time_prefix() -> list[str]:
    time_bin = shutil.which("time") or "/usr/bin/time"
    if sys.platform == "darwin":
        return [time_bin, "-l"]
    return [time_bin, "-v"]


def parse_peak_rss_bytes(log: Path) -> str | None:
    text = log.read_text(errors="replace")
    for line in text.splitlines():
        stripped = line.strip()
        lower = stripped.lower()
        if "maximum resident set size" in lower and ":" in stripped:
            value_kb = stripped.rsplit(":", 1)[-1].strip()
            return str(int(value_kb) * 1024)
        if "maximum resident set size" in lower:
            return stripped.split()[0]
    return None


def read_metric_tsv(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    rows = {}
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, None)
        if header != ["metric", "value"]:
            return {}
        for metric, value in reader:
            rows[metric] = value
    return rows


def prefix_keys(values: dict[str, str], prefix: str) -> dict[str, str]:
    return {prefix + key: value for key, value in values.items()}


def is_number(value: object) -> bool:
    if value in (None, ""):
        return False
    try:
        number = float(value)
    except (TypeError, ValueError):
        return False
    return math.isfinite(number)


def format_number(value: float) -> str:
    return f"{value:.12g}"


MATRIX_EVAL_METRICS = [
    "kmer_recall",
    "kmer_precision",
    "contained_contig_fraction",
    "uncontained_contigs",
    "record_inflation",
    "full_transcript_recall",
    "interval_covered_recall",
    "interval_covered_25_recall",
    "interval_covered_50_recall",
    "interval_covered_75_recall",
    "interval_covered_transcripts",
    "interval_covered_25_transcripts",
    "interval_covered_50_transcripts",
    "interval_covered_75_transcripts",
    "partial_interval_transcripts",
    "partial_interval_recall",
    "mean_transcript_coverage",
    "full_transcript_kmer_recall",
    "mean_transcript_kmer_coverage",
    "full_kmer_not_full_interval_transcripts",
    "missing_interval_full_kmer_transcripts",
    "partial_interval_full_kmer_transcripts",
    "mean_largest_gap_bases",
]


def prefixed_eval_fields(prefix: str) -> list[str]:
    return [f"{prefix}{metric}" for metric in MATRIX_EVAL_METRICS]


def write_matrix(path: Path, rows: list[dict[str, object]]) -> None:
    preferred = [
        "variant",
        "status",
        "seconds",
        "peak_rss_bytes",
        "returncode",
        "eval_status",
        "path_eval_status",
        "component_eval_status",
        "junction_eval_status",
        "component_junction_union_eval_status",
        "report_primary_output_mode",
        "report_component_preset",
        "report_component_read_terminal_extend_preset",
        "report_component_read_terminal_extend_select",
        "report_component_read_terminal_extend_singleton_require_source_local",
        "report_component_path_read_terminal_extend_prefix_max_same_component_shared_fraction",
        "report_component_path_read_terminal_extend_prefix_max_same_component_shared_fraction_increase",
        "report_component_path_read_terminal_extend_prefix_max_terminal_same_component_shared_fraction",
        "report_component_path_read_terminal_extend_suffix_max_same_component_shared_fraction_increase",
        "report_component_path_read_terminal_extend_suffix_max_terminal_same_component_shared_fraction",
        "report_component_path_read_terminal_extend_require_max_shared_path_relation",
        "report_component_path_read_terminal_extend_prefix_min_contained_records",
        "report_component_path_read_terminal_extend_suffix_min_contained_records",
        "report_component_path_read_terminal_prefix_terminal_same_component_shared_rejected_extensions",
        "report_component_path_read_terminal_prefix_same_component_path_relation_rejected_extensions",
        "report_component_path_read_terminal_suffix_terminal_same_component_shared_rejected_extensions",
        "report_component_path_read_terminal_suffix_same_component_path_relation_rejected_extensions",
        "report_component_path_read_terminal_post_prefix_graft_patch_candidates",
        "report_component_path_read_terminal_post_prefix_graft_patch_paths",
        "report_component_path_read_terminal_post_prefix_graft_contained_filtered_paths",
        "report_component_path_read_terminal_post_prefix_graft_terminal_overhang_filtered_paths",
        "report_component_path_read_terminal_post_prefix_graft_replacement_filtered_candidates",
        "report_component_path_read_terminal_post_prefix_graft_contained_record_filtered_candidates",
        "report_component_path_read_terminal_post_prefix_graft_replaced_source_records",
        "report_component_path_read_terminal_post_prefix_graft_one_source_patch_paths",
        "report_component_path_read_terminal_post_prefix_graft_two_source_patch_paths",
        "report_component_path_read_terminal_post_prefix_graft_contained_source_records",
        "report_component_path_read_terminal_post_prefix_graft_one_contained_record_patch_paths",
        "report_component_path_read_terminal_post_prefix_graft_multi_contained_record_patch_paths",
        "report_component_path_read_terminal_post_prefix_graft_min_anchor_bases",
        "report_component_path_read_terminal_post_prefix_graft_min_added_bases",
        "report_component_path_read_terminal_post_prefix_graft_max_patches",
        "report_component_path_read_terminal_post_prefix_graft_min_replaced_sources",
        "report_component_path_read_terminal_post_prefix_graft_min_contained_records",
        "report_component_prune_exact_delete_preset",
        "report_counter",
        "report_bucket_overflow",
        "report_bucket_temp_bytes",
        "report_bucket_split_files",
        "report_bucket_chunk_files",
        "report_max_loaded_bucket_kmers",
        "report_phase_total_ms",
        "report_phase_count_kmers_ms",
        "report_phase_build_unitigs_ms",
        "report_phase_write_unitigs_ms",
        "report_phase_write_gfa_ms",
        "report_phase_thread_bridges_ms",
        "report_phase_write_evidence_ms",
        "report_phase_junction_contigs_ms",
        "report_phase_infer_paths_ms",
        "report_phase_component_analysis_ms",
        "report_phase_write_paths_ms",
        "report_phase_infer_component_paths_ms",
        "report_phase_component_junction_paths_ms",
        "report_phase_write_component_paths_ms",
        "report_component_path_phase_preselect_approx_overlap_compact_ms",
        "report_component_path_phase_boundary_join_ms",
        "report_phase_write_source_sink_ms",
        "report_graph_unitigs",
        "report_graph_bases",
        "report_unitigs",
        "report_assembled_bases",
        "report_n50",
        "report_gfa_links",
        "report_bridge_index_kmers",
        "report_bridge_duplicate_kmers",
        "report_pair_fragments",
        "report_pair_link_edges",
        "report_pair_graph_compatible_link_edges",
        "report_path_mode",
        "report_path_min_len",
        "report_path_score_margin",
        "report_max_path_edges",
        "report_path_approx_overlap_compact_min_overlap",
        "report_path_approx_overlap_compact_max_overlap",
        "report_path_approx_overlap_compact_min_identity",
        "report_path_approx_overlap_compact_seed_k",
        "report_path_approx_overlap_compact_max_prefix_hits",
        "report_path_approx_overlap_compact_max_iterations",
        "report_path_approx_overlap_compact_min_candidate_score_margin",
        "report_path_approx_overlap_compact_noncompatible_min_pair_support",
        "report_path_approx_overlap_compact_noncompatible_pair_support_below_overlap",
        "report_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
        "report_path_approx_overlap_compact_noncompatible_min_pair_dominance",
        "report_path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum",
        "report_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum",
        "report_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction",
        "report_path_approx_overlap_compact_noncompatible_risk_preset",
        "report_path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap",
        "report_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers",
        "report_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap",
        "report_path_approx_overlap_compact_min_solid_junction_kmers",
        "report_path_approx_overlap_compact_min_solid_junction_fraction",
        "report_path_near_contained_identity",
        "report_path_near_contained_max_overhang",
        "report_path_near_contained_seed_k",
        "report_path_near_contained_max_len",
        "report_path_near_contained_forward_only",
        "report_path_prune_pure_graph_fill_max_len",
        "report_path_prune_pure_graph_fill_max_mean_cov",
        "report_path_prune_pure_graph_fill_keep_min_bridge_support_sum",
        "report_path_skip_pure_graph_fill_max_len",
        "report_path_skip_pure_graph_fill_max_mean_cov",
        "report_path_graph_fill_unbridged_endpoints",
        "report_path_graph_fill_after_bridge_cover",
        "report_path_graph_fill_max_coverage_ratio",
        "report_path_graph_fill_min_pair_support",
        "report_path_graph_fill_pair_span_bonus",
        "report_path_candidate_edges",
        "report_path_graph_fill_candidate_edges",
        "report_path_retained_candidate_edges",
        "report_path_unresolved_branch_points",
        "report_paths",
        "report_bridged_paths",
        "report_path_bridge_edges",
        "report_path_graph_fill_edges",
        "report_path_pure_graph_fill_skipped_paths",
        "report_path_pure_graph_fill_filtered_records",
        "report_path_bases",
        "report_path_n50",
        "report_junction_min_bridge_support",
        "report_junction_min_len",
        "report_junction_contigs",
        "report_junction_bridged_contigs",
        "report_junction_bridge_edges",
        "report_junction_graph_fill_edges",
        "report_junction_bases",
        "report_junction_n50",
        "report_junction_max_len",
        "report_path_components",
        "report_path_multi_unitig_components",
        "report_path_branchy_components",
        "report_path_largest_component_unitigs",
        "report_path_largest_component_bases",
        "report_path_largest_component_candidate_edges",
        "report_path_largest_component_pair_links",
        "report_path_component_internal_pair_links",
        "report_path_component_internal_pair_support",
        "report_path_component_external_pair_links",
        "report_path_component_external_pair_support",
        "report_component_path_components",
        "report_component_path_branchy_components",
        "report_component_path_seed_paths",
        "report_component_path_candidate_paths",
        "report_component_path_raw_extra_paths",
        "report_component_path_weak_novel_splits",
        "report_component_path_weak_end_trimmed_paths",
        "report_component_path_weak_end_trimmed_edges",
        "report_component_path_terminal_extended_paths",
        "report_component_path_terminal_extension_edges",
        "report_component_path_crossover_raw_paths",
        "report_component_path_crossover_paths",
        "report_component_path_crossover_rejected_paths",
        "report_component_path_crossover_connector_raw_paths",
        "report_component_path_crossover_connector_paths",
        "report_component_path_crossover_connector_rejected_paths",
        "report_component_path_overlap_stitched_paths",
        "report_component_path_overlap_stitch_edges",
        "report_component_path_overlap_stitch_min_bases",
        "report_component_path_contained_filtered_paths",
        "report_component_path_terminal_overhang_filtered_paths",
        "report_component_path_contained_trim_bases",
        "report_component_path_near_duplicate_filtered_paths",
        "report_component_path_near_duplicate_max_diffs",
        "report_component_path_preselect_approx_overlap_compacted_paths",
        "report_component_path_preselect_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_component_path_approx_overlap_compact_preselect",
        "report_component_path_approx_overlap_compacted_paths",
        "report_component_path_approx_overlap_compact_min_overlap",
        "report_component_path_approx_overlap_compact_max_overlap",
        "report_component_path_approx_overlap_compact_min_identity",
        "report_component_path_approx_overlap_compact_seed_k",
        "report_component_path_approx_overlap_compact_max_prefix_hits",
        "report_component_path_approx_overlap_compact_max_iterations",
        "report_component_path_approx_overlap_compact_cross_component",
        "report_component_path_approx_overlap_compact_cross_min_pair_support",
        "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_component_path_short_single_filtered_paths",
        "report_component_path_short_single_max_edges",
        "report_component_path_short_single_max_bases",
        "report_component_path_weak_single_filtered_paths",
        "report_component_path_weak_single_max_len_fraction",
        "report_component_path_weak_single_min_adj_pair_fraction",
        "report_component_path_weak_delete_patch_filtered_paths",
        "report_component_path_weak_graph_delete_filtered_paths",
        "report_component_path_underanchored_recycled_graph_delete_filtered_paths",
        "report_component_path_delete_patch_min_bridge_cov_ratio",
        "report_component_path_graph_delete_min_bridge_cov_ratio",
        "report_component_path_short_relative_filtered_paths",
        "report_component_path_short_relative_max_len_fraction",
        "report_component_path_short_relative_min_longer_paths",
        "report_component_path_short_relative_max_bridge_cov_ratio",
        "report_component_path_junction_stitch_input_paths",
        "report_component_path_junction_stitched_paths",
        "report_component_path_junction_stitch_edges",
        "report_component_path_junction_stitch_min_bases",
        "report_component_path_junction_unanchored_filtered_paths",
        "report_component_path_junction_delete_patch_candidates",
        "report_component_path_junction_delete_patch_paths",
        "report_component_path_junction_delete_patch_min_anchor_bases",
        "report_component_path_junction_delete_patch_min_bases",
        "report_component_path_junction_delete_patch_max_bases",
        "report_component_path_junction_delete_patch_max_patches",
        "report_component_path_graph_delete_patch_candidates",
        "report_component_path_graph_delete_patch_paths",
        "report_component_path_graph_delete_patch_min_novel_kmers",
        "report_component_path_graph_delete_patch_min_bases",
        "report_component_path_graph_delete_patch_max_bases",
        "report_component_path_graph_delete_patch_max_patches",
        "report_component_path_graph_delete_patch_allow_recycled",
        "report_component_path_graph_delete_patch_recycled_min_anchor_parts",
        "report_component_path_graph_delete_patch_recycled_emit_min_anchor_parts",
        "report_component_path_record_delete_patch_candidates",
        "report_component_path_record_delete_patch_paths",
        "report_component_path_record_delete_patch_min_source_novel_kmers",
        "report_component_path_record_delete_patch_min_bases",
        "report_component_path_record_delete_patch_max_bases",
        "report_component_path_record_delete_patch_max_patches",
        "report_component_path_record_delete_patch_allow_plain_source",
        "report_component_path_reciprocal_chain_patch_candidates",
        "report_component_path_reciprocal_chain_patch_paths",
        "report_component_path_reciprocal_chain_patch_min_overlap_bases",
        "report_component_path_reciprocal_chain_patch_min_prefix_bases",
        "report_component_path_reciprocal_chain_patch_min_suffix_bases",
        "report_component_path_reciprocal_chain_patch_min_discard_bases",
        "report_component_path_reciprocal_chain_patch_max_patches",
        "report_component_path_singleton_chain_patch_candidates",
        "report_component_path_singleton_chain_patch_paths",
        "report_component_path_singleton_chain_patch_min_length",
        "report_component_path_singleton_chain_patch_min_bridge_support_sum",
        "report_component_path_singleton_chain_patch_max_patches",
        "report_component_path_boundary_join_components",
        "report_component_path_boundary_join_stage",
        "report_component_path_boundary_join_component_records",
        "report_component_path_boundary_join_candidate_pairable_components",
        "report_component_path_boundary_join_pair_median_skipped_components",
        "report_component_path_boundary_join_pair_median_zero_allowed_components",
        "report_component_path_boundary_join_long_median_skipped_components",
        "report_component_path_boundary_join_long_median_zero_allowed_components",
        "report_component_path_boundary_join_prefix_cutpoint_records",
        "report_component_path_boundary_join_suffix_cutpoint_records",
        "report_component_path_boundary_join_candidate_pairs",
        "report_component_path_boundary_join_cross_supported_pairs",
        "report_component_path_boundary_join_rate_supported_pairs",
        "report_component_path_boundary_join_diagnostics",
        "report_component_path_boundary_join_cutpoint_candidates",
        "report_component_path_boundary_join_length_skipped_candidates",
        "report_component_path_boundary_join_pending_candidates",
        "report_component_path_boundary_join_existing_skipped_candidates",
        "report_component_path_boundary_join_duplicate_skipped_candidates",
        "report_component_path_boundary_join_top_bound_skipped_candidates",
        "report_component_path_boundary_join_novel_rejected_candidates",
        "report_component_path_boundary_join_first_novel_rejected_candidates",
        "report_component_path_boundary_join_last_novel_rejected_candidates",
        "report_component_path_boundary_join_middle_novel_rejected_candidates",
        "report_component_path_boundary_join_raw_candidates",
        "report_component_path_boundary_join_prefit_candidates",
        "report_component_path_phase_boundary_join_setup_ms",
        "report_component_path_phase_boundary_join_enumerate_ms",
        "report_component_path_phase_boundary_join_pair_scan_ms",
        "report_component_path_phase_boundary_join_pair_gate_ms",
        "report_component_path_phase_boundary_join_candidate_generation_ms",
        "report_component_path_phase_boundary_join_component_finalize_ms",
        "report_component_path_phase_boundary_join_fit_ms",
        "report_component_path_phase_boundary_join_select_ms",
        "report_component_path_phase_boundary_join_containment_ms",
        "report_component_path_boundary_join_patch_candidates",
        "report_component_path_boundary_join_patch_paths",
        "report_component_path_boundary_join_contained_filtered_paths",
        "report_component_path_boundary_join_terminal_overhang_filtered_paths",
        "report_component_path_boundary_join_no_containment_rejected_paths",
        "report_component_path_boundary_join_nonconsolidating_rescued_paths",
        "report_component_path_boundary_join_patch_max_patches",
        "report_component_path_boundary_join_patch_min_prefix_bases",
        "report_component_path_boundary_join_patch_min_suffix_bases",
        "report_component_path_boundary_join_patch_min_output_bases",
        "report_component_path_boundary_join_patch_max_output_bases",
        "report_component_path_boundary_join_patch_max_exact_overlap",
        "report_component_path_boundary_join_patch_max_join_novel_kmers",
        "report_component_path_boundary_join_patch_min_local_fit_improvement",
        "report_component_path_boundary_join_patch_min_local_fit_abundance_fraction",
        "report_component_path_boundary_join_patch_min_pair_consistency_fraction",
        "report_component_path_boundary_join_patch_min_long_pair_fraction",
        "report_component_path_boundary_join_patch_max_long_pair_fraction",
        "report_component_path_boundary_join_patch_min_cross_pair_support_max",
        "report_component_path_boundary_join_patch_max_candidates_per_pair",
        "report_component_path_boundary_join_patch_max_candidates_per_component",
        "report_component_path_boundary_join_patch_max_selected_per_component",
        "report_component_path_boundary_join_rescue_min_bridge_support_sum",
        "report_component_path_boundary_join_rescue_min_score",
        "report_component_path_boundary_join_rescue_min_local_fit_abundance_fraction",
        "report_component_path_boundary_join_rescue_max_min_bridge_support",
        "report_component_path_boundary_join_rescue_allow_graph_fill_free",
        "report_component_path_boundary_join_rescue_max_effect_prefix_suffix_overlap_fraction",
        "report_component_path_boundary_join_rescue_max_effect_min_end_fraction",
        "boundary_join_candidate_sweep_status",
        "boundary_join_candidate_sweep",
        "boundary_join_candidate_sweep_candidates",
        "boundary_join_candidate_sweep_records",
        "boundary_join_candidate_sweep_truth_status",
        "boundary_join_candidate_sweep_truth_eval",
        "boundary_join_candidate_sweep_truth_per_record",
        "boundary_join_candidate_sweep_gate_threshold",
        "boundary_join_candidate_sweep_gate_records",
        "boundary_join_candidate_sweep_gate_kept_records",
        "boundary_join_candidate_sweep_gate_dropped_records",
        "boundary_join_candidate_sweep_gate_positive_records",
        "boundary_join_candidate_sweep_gate_kept_positive_records",
        "boundary_join_candidate_sweep_gate_dropped_positive_records",
        "boundary_join_candidate_sweep_gate_positive_recall",
        "boundary_join_candidate_sweep_gate_rejected_records",
        "boundary_join_candidate_sweep_gate_kept_rejected_records",
        "boundary_join_candidate_sweep_gate_dropped_rejected_records",
        "boundary_join_candidate_sweep_gate_rejected_drop_rate",
        "boundary_join_candidate_sweep_gate_truth_evaluated_records",
        "boundary_join_candidate_sweep_gate_truth_supported_records",
        "boundary_join_candidate_sweep_gate_kept_truth_supported_records",
        "boundary_join_candidate_sweep_gate_dropped_truth_supported_records",
        "boundary_join_candidate_sweep_gate_truth_supported_recall",
        "boundary_join_candidate_sweep_gate_truth_contained_records",
        "boundary_join_candidate_sweep_gate_kept_truth_contained_records",
        "boundary_join_candidate_sweep_gate_dropped_truth_contained_records",
        "boundary_join_candidate_sweep_gate_truth_contained_recall",
        "boundary_join_candidate_sweep_gate_truth_uncontained_records",
        "boundary_join_candidate_sweep_gate_kept_truth_uncontained_records",
        "boundary_join_candidate_sweep_gate_dropped_truth_uncontained_records",
        "boundary_join_candidate_sweep_gate_truth_uncontained_drop_rate",
        "boundary_join_candidate_sweep_gate_consolidating_records",
        "boundary_join_candidate_sweep_gate_kept_consolidating_records",
        "boundary_join_candidate_sweep_gate_dropped_consolidating_records",
        "boundary_join_candidate_sweep_gate_consolidating_recall",
        "boundary_join_candidate_sweep_gate_positive_consolidating_records",
        "boundary_join_candidate_sweep_gate_kept_positive_consolidating_records",
        "boundary_join_candidate_sweep_gate_truth_supported_consolidating_records",
        "boundary_join_candidate_sweep_gate_kept_truth_supported_consolidating_records",
        "boundary_join_candidate_sweep_gate_truth_uncontained_consolidating_records",
        "boundary_join_candidate_sweep_gate_dropped_truth_uncontained_consolidating_records",
        "boundary_join_candidate_sweep_gate_truth_uncontained_consolidating_drop_rate",
        "boundary_join_candidate_sweep_gate_existing_container_records",
        "boundary_join_candidate_sweep_gate_existing_container_same_component_records",
        "boundary_join_candidate_sweep_gate_existing_container_exact_records",
        "boundary_join_candidate_sweep_gate_existing_container_prefix_records",
        "boundary_join_candidate_sweep_gate_existing_container_suffix_records",
        "boundary_join_candidate_sweep_gate_existing_container_internal_records",
        "boundary_join_candidate_sweep_gate_existing_container_left_overhang_records",
        "boundary_join_candidate_sweep_gate_existing_container_right_overhang_records",
        "boundary_join_candidate_sweep_gate_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_kept_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_dropped_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_non_existing_container_recall",
        "boundary_join_candidate_sweep_gate_truth_supported_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_kept_truth_supported_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_dropped_truth_supported_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_truth_supported_non_existing_container_recall",
        "boundary_join_candidate_sweep_gate_truth_uncontained_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_kept_truth_uncontained_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_dropped_truth_uncontained_non_existing_container_records",
        "boundary_join_candidate_sweep_gate_truth_uncontained_non_existing_container_drop_rate",
        "boundary_join_candidate_sweep_truth_log",
        "boundary_join_candidate_sweep_truth_command",
        "boundary_join_candidate_sweep_log",
        "boundary_join_candidate_sweep_command",
        "report_component_path_internal_merge_patch_candidates",
        "report_component_path_internal_merge_patch_paths",
        "report_component_path_internal_merge_patch_min_overlap_bases",
        "report_component_path_internal_merge_patch_max_overlap_bases",
        "report_component_path_internal_merge_patch_min_added_bases",
        "report_component_path_internal_merge_patch_max_patches",
        "report_component_path_prefix_graft_patch_candidates",
        "report_component_path_prefix_graft_patch_paths",
        "report_component_path_prefix_graft_patch_min_anchor_bases",
        "report_component_path_prefix_graft_patch_min_added_bases",
        "report_component_path_prefix_graft_patch_max_patches",
        "report_component_path_suffix_graft_patch_candidates",
        "report_component_path_suffix_graft_patch_paths",
        "report_component_path_suffix_graft_patch_min_anchor_bases",
        "report_component_path_suffix_graft_patch_min_added_bases",
        "report_component_path_suffix_graft_patch_max_patches",
        "report_component_path_bubble_merge_patch_candidates",
        "report_component_path_bubble_merge_patch_paths",
        "report_component_path_bubble_merge_patch_min_anchor_bases",
        "report_component_path_bubble_merge_patch_min_gap_bases",
        "report_component_path_bubble_merge_patch_max_gap_bases",
        "report_component_path_bubble_merge_patch_min_novel_kmers",
        "report_component_path_bubble_merge_patch_max_patches",
        "report_component_path_pruned_long_pair_paths",
        "report_component_path_pruned_low_novelty_paths",
        "report_component_path_pruned_short_extra_paths",
        "report_component_path_pruned_pair_inconsistent_paths",
        "report_component_path_pruned_low_residual_coverage_paths",
        "report_component_path_pruned_low_fit_abundance_paths",
        "report_component_path_exact_delete_prune_min_deleted_bases",
        "report_component_path_exact_delete_prune_max_source_targets",
        "report_component_path_exact_delete_prune_max_abundance_fraction_ratio",
        "report_component_path_exact_delete_prune_max_target_unique_kmers",
        "report_component_path_exact_delete_prune_soft_normal_only",
        "report_component_path_exact_delete_pruned_paths",
        "report_component_path_exact_delete_prune_protected_paths",
        "report_component_path_exact_delete_prune_tier_protected_paths",
        "report_component_path_exact_delete_prune_unique_kmer_protected_paths",
        "report_component_path_selected_paths",
        "report_component_path_beam",
        "report_component_paths_per_component",
        "report_component_path_max_edges",
        "report_component_path_expand_branch_points",
        "report_component_path_max_long_pair_rate",
        "report_component_path_recycled_pair_fraction",
        "report_component_path_min_novel_edge_support",
        "report_component_path_min_extra_edges",
        "report_component_path_trim_weak_end_bases",
        "report_component_path_trim_weak_end_max_cov_ratio",
        "report_component_path_terminal_extend_edges",
        "report_component_path_crossover_paths_per_component",
        "report_component_path_crossover_min_length_fraction",
        "report_component_path_crossover_connector_edges",
        "report_component_path_crossover_connector_min_support",
        "report_component_path_min_residual_coverage_fraction",
        "report_component_path_min_fit_abundance_fraction",
        "report_component_path_selected_pair_consistency_min",
        "report_component_path_selected_pair_consistency_median",
        "report_component_path_selected_pair_consistency_max",
        "report_component_path_selected_long_pair_rate_min",
        "report_component_path_selected_long_pair_rate_median",
        "report_component_path_selected_long_pair_rate_max",
        "report_component_path_selected_graph_fill_fraction_min",
        "report_component_path_selected_graph_fill_fraction_median",
        "report_component_path_selected_graph_fill_fraction_max",
        "report_component_path_source_sink_raw_candidates",
        "report_component_path_source_sink_unique_candidates",
        "report_component_path_source_sink_selected_similar_candidates",
        "report_component_path_source_sink_pair_consistent_candidates",
        "report_component_path_source_sink_pair_rejected_candidates",
        "report_component_path_source_sink_envelope_consistent_candidates",
        "report_component_path_source_sink_envelope_rejected_candidates",
        "report_component_path_source_sink_terminal_supported_candidates",
        "report_component_path_source_sink_terminal_rejected_candidates",
        "report_component_path_source_sink_terminal_graph_fill_candidates",
        "report_component_path_source_sink_strict_edge_supported_candidates",
        "report_component_path_source_sink_missing_baseline_candidates",
        "report_component_path_source_sink_pair_consistency_min",
        "report_component_path_source_sink_pair_consistency_median",
        "report_component_path_source_sink_pair_consistency_max",
        "report_component_path_source_sink_long_pair_rate_min",
        "report_component_path_source_sink_long_pair_rate_median",
        "report_component_path_source_sink_long_pair_rate_max",
        "report_component_path_source_sink_graph_fill_fraction_min",
        "report_component_path_source_sink_graph_fill_fraction_median",
        "report_component_path_source_sink_graph_fill_fraction_max",
        "report_component_path_source_sink_terminal_support_min",
        "report_component_path_source_sink_terminal_support_median",
        "report_component_path_source_sink_terminal_support_max",
        "report_component_path_source_sink_min_bridge_support_min",
        "report_component_path_source_sink_min_bridge_support_median",
        "report_component_path_source_sink_min_bridge_support_max",
        "report_component_path_source_sink_selected_tail_replay",
        "report_component_path_source_sink_selected_tail_replay_min_bridge_support",
        "report_component_path_source_sink_selected_tail_replay_min_tail_bases",
        "report_component_path_source_sink_selected_tail_replay_max_tail_bases",
        "report_component_path_source_sink_selected_tail_replay_candidate_records",
        "report_component_path_source_sink_selected_tail_replay_eligible_candidates",
        "report_component_path_source_sink_selected_tail_replay_terminal_match_candidates",
        "report_component_path_source_sink_selected_tail_replay_tail_length_rejected_candidates",
        "report_component_path_source_sink_selected_tail_replay_restored_records",
        "report_component_path_source_sink_selected_tail_replay_restored_bases",
        "report_component_path_source_sink_selected_tail_replay_prefix_bases",
        "report_component_path_source_sink_selected_tail_replay_suffix_bases",
        "report_component_paths",
        "report_component_bridged_paths",
        "report_component_path_bridge_edges",
        "report_component_path_graph_fill_edges",
        "report_component_path_bases",
        "report_component_path_n50",
        "report_component_path_max_len",
        *prefixed_eval_fields("eval_"),
        *prefixed_eval_fields("path_eval_"),
        *prefixed_eval_fields("component_eval_"),
        *prefixed_eval_fields("junction_eval_"),
        *prefixed_eval_fields("component_junction_union_eval_"),
        *prefixed_eval_fields("source_sink_eval_"),
        *prefixed_eval_fields("component_source_sink_union_eval_"),
        "command",
    ]
    all_keys = sorted({key for row in rows for key in row})
    fieldnames = preferred + [key for key in all_keys if key not in preferred]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
