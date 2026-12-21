#!/usr/bin/env python3
"""Run MinTx and apply read-supported terminal extension to component output."""

from __future__ import annotations

import argparse
import csv
import subprocess
from pathlib import Path


COMPONENT_PRESETS = [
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
]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("-m", "--min-count", type=int, default=4)
    parser.add_argument("--min-len", type=int, default=200)
    parser.add_argument("--component-preset", choices=COMPONENT_PRESETS, default="degraded-recall")
    parser.add_argument(
        "--component-prune-source-sink-rescue",
        action="store_true",
        help="forward MinTx --component-prune-source-sink-rescue for quality-gate probes",
    )
    parser.add_argument(
        "--component-prune-source-sink-rescue-jaccard-clusters",
        type=float,
        default=0.0,
        help="forward MinTx --component-prune-source-sink-rescue-jaccard-clusters",
    )
    parser.add_argument(
        "--component-prune-source-sink-rescue-jaccard-clusters-protect-prefix3",
        action="store_true",
        help="forward MinTx --component-prune-source-sink-rescue-jaccard-clusters-protect-prefix3",
    )
    parser.add_argument(
        "--component-cross-component-gene-groups",
        action="store_true",
        help="forward MinTx --component-cross-component-gene-groups",
    )
    parser.add_argument(
        "--primary-output-mode",
        choices=["unitigs", "component-paths"],
        default="component-paths",
        help="MinTx primary FASTA output mode used before read extension",
    )
    parser.add_argument("--counter", choices=["memory", "bucket"], default="memory")
    parser.add_argument("--minimizer-len", type=int, default=12)
    parser.add_argument("--buckets", type=int, default=256)
    parser.add_argument("--max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--split-buckets", type=int, default=16)
    parser.add_argument("--max-split-depth", type=int, default=8)
    parser.add_argument("--bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--merge-fan-in", type=int, default=64)
    parser.add_argument("--readext-k", type=int, default=25)
    parser.add_argument("--readext-min-anchor", type=int, default=35)
    parser.add_argument("--readext-max-overlap", type=int, default=140)
    parser.add_argument("--readext-min-support", type=int, default=1)
    parser.add_argument("--readext-suffix-min-support", type=int, default=0)
    parser.add_argument("--readext-min-raw-kmer-count", type=int, default=2)
    parser.add_argument("--readext-min-novel-kmer-fraction", type=float, default=0.0)
    parser.add_argument("--readext-max-iters", type=int, default=20)
    parser.add_argument("--readext-max-add-per-side", type=int, default=120)
    parser.add_argument("--readext-min-total-added-bases", type=int, default=20)
    parser.add_argument("--readext-suffix-max-add-per-side", type=int, default=120)
    parser.add_argument(
        "--readext-input",
        choices=["component-paths", "primary"],
        default="primary",
        help="which MinTx FASTA to extend",
    )
    parser.add_argument(
        "--readext-direction",
        choices=["prefix", "suffix", "both"],
        default="both",
    )
    parser.add_argument(
        "--no-post-extension-gene-regroup",
        action="store_true",
        help="disable final truth-free cross-component gene regrouping after read extension",
    )
    parser.add_argument("--post-regroup-seed-bases", type=int, default=24)
    parser.add_argument("--post-regroup-min-shared-seeds", type=int, default=24)
    parser.add_argument("--post-regroup-min-shared-seed-fraction", type=float, default=0.35)
    parser.add_argument("--post-regroup-terminal-overlap-bases", type=int, default=12)
    parser.add_argument("--post-regroup-intra-component-terminal-overlap-bases", type=int, default=80)
    parser.add_argument("--post-regroup-group-min-shared-seeds", type=int, default=80)
    parser.add_argument("--post-regroup-group-min-shared-seed-fraction", type=float, default=0.20)
    parser.add_argument("--post-regroup-max-mean-cov-ratio", type=float, default=4.0)
    parser.add_argument("--post-regroup-terminal-pair-anchor-bases", type=int, default=24)
    parser.add_argument("--post-regroup-terminal-pair-max-offset", type=int, default=80)
    parser.add_argument("--post-regroup-terminal-pair-min-support", type=int, default=2)
    return parser


def main() -> int:
    parser = build_parser()
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    raw_primary = outdir / "mintx_readext.raw.fa"
    raw_component = outdir / "mintx_readext.raw_component_paths.fa"
    raw_report = outdir / "mintx_readext.raw_mintx.report.tsv"
    final_fasta = outdir / "mintx_readext.fa"
    extension_report = outdir / "mintx_readext.extension.report.tsv"
    extension_record_report = outdir / "mintx_readext.extension.records.tsv"
    post_regroup_report = outdir / "mintx_readext.post_regroup.report.tsv"
    combined_report = outdir / "mintx_readext.report.tsv"

    mintx_cmd = build_mintx_command(args, outdir, raw_component, raw_report)
    mintx_proc = subprocess.run(mintx_cmd, text=True)
    if mintx_proc.returncode != 0:
        write_combined_report(
            combined_report,
            status="failed",
            mintx_returncode=mintx_proc.returncode,
            extension_returncode="",
            post_regroup_returncode="",
            mintx_report=raw_report,
            extension_report=extension_report,
            extension_record_report=extension_record_report,
            post_regroup_report=post_regroup_report,
            mintx_cmd=mintx_cmd,
            extension_cmd=[],
            post_regroup_cmd=[],
            output_fasta=final_fasta,
        )
        return mintx_proc.returncode

    extension_input = raw_component if args.readext_input == "component-paths" else raw_primary
    extension_cmd = build_extension_command(
        args, extension_input, final_fasta, extension_report, extension_record_report
    )
    extension_proc = subprocess.run(extension_cmd, text=True)
    post_regroup_cmd: list[str] = []
    post_regroup_returncode: int | str = ""
    if extension_proc.returncode == 0 and not args.no_post_extension_gene_regroup:
        post_regroup_fasta = outdir / "mintx_readext.post_regroup.fa"
        post_regroup_cmd = build_post_regroup_command(
            args, final_fasta, post_regroup_fasta, post_regroup_report
        )
        post_regroup_proc = subprocess.run(post_regroup_cmd, text=True)
        post_regroup_returncode = post_regroup_proc.returncode
        if post_regroup_proc.returncode == 0:
            post_regroup_fasta.replace(final_fasta)
    write_combined_report(
        combined_report,
        status="ok"
        if extension_proc.returncode == 0 and post_regroup_returncode in ("", 0)
        else "failed",
        mintx_returncode=mintx_proc.returncode,
        extension_returncode=extension_proc.returncode,
        post_regroup_returncode=post_regroup_returncode,
        mintx_report=raw_report,
        extension_report=extension_report,
        extension_record_report=extension_record_report,
        post_regroup_report=post_regroup_report,
        mintx_cmd=mintx_cmd,
        extension_cmd=extension_cmd,
        post_regroup_cmd=post_regroup_cmd,
        output_fasta=final_fasta,
    )
    if extension_proc.returncode != 0:
        return extension_proc.returncode
    if isinstance(post_regroup_returncode, int) and post_regroup_returncode != 0:
        return post_regroup_returncode
    return 0


def build_mintx_command(
    args: argparse.Namespace,
    outdir: Path,
    raw_component: Path,
    raw_report: Path,
) -> list[str]:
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
        args.counter,
        "--minimizer-len",
        str(args.minimizer_len),
        "--buckets",
        str(args.buckets),
        "--max-bucket-kmers",
        str(args.max_bucket_kmers),
        "--split-buckets",
        str(args.split_buckets),
        "--max-split-depth",
        str(args.max_split_depth),
        "--bucket-overflow",
        args.bucket_overflow,
        "--merge-fan-in",
        str(args.merge_fan_in),
        "--work-dir",
        str(outdir / "mintx_readext-buckets"),
        "-o",
        str(outdir / "mintx_readext.raw.fa"),
        "--report",
        str(raw_report),
        "--primary-output-mode",
        args.primary_output_mode,
        "--component-paths",
        str(raw_component),
        "--component-preset",
        args.component_preset,
    ]
    if getattr(args, "component_prune_source_sink_rescue", False):
        cmd.append("--component-prune-source-sink-rescue")
    jaccard_clusters = getattr(
        args, "component_prune_source_sink_rescue_jaccard_clusters", 0.0
    )
    if jaccard_clusters > 0.0:
        cmd.extend(
            [
                "--component-prune-source-sink-rescue-jaccard-clusters",
                f"{jaccard_clusters:.12g}",
            ]
        )
        if getattr(
            args,
            "component_prune_source_sink_rescue_jaccard_clusters_protect_prefix3",
            False,
        ):
            cmd.append("--component-prune-source-sink-rescue-jaccard-clusters-protect-prefix3")
    if getattr(args, "component_cross_component_gene_groups", False):
        cmd.append("--component-cross-component-gene-groups")
    if args.revcomp_left:
        cmd.append("--revcomp-left")
    if args.revcomp_right:
        cmd.append("--revcomp-right")
    return cmd


def build_extension_command(
    args: argparse.Namespace,
    raw_component: Path,
    final_fasta: Path,
    extension_report: Path,
    extension_record_report: Path,
) -> list[str]:
    script = Path(__file__).with_name("extend_terminal_reads.py")
    cmd = [
        "python3",
        str(script),
        "--assembly",
        str(raw_component),
        "--left",
        args.left,
        "--out",
        str(final_fasta),
        "--report",
        str(extension_report),
        "--record-report",
        str(extension_record_report),
        "--k",
        str(args.readext_k),
        "--min-anchor",
        str(args.readext_min_anchor),
        "--max-overlap",
        str(args.readext_max_overlap),
        "--min-support",
        str(args.readext_min_support),
        "--suffix-min-support",
        str(args.readext_suffix_min_support),
        "--min-raw-kmer-count",
        str(args.readext_min_raw_kmer_count),
        "--min-novel-kmer-fraction",
        str(args.readext_min_novel_kmer_fraction),
        "--max-iters",
        str(args.readext_max_iters),
        "--max-add-per-side",
        str(args.readext_max_add_per_side),
        "--min-total-added-bases",
        str(args.readext_min_total_added_bases),
        "--suffix-max-add-per-side",
        str(args.readext_suffix_max_add_per_side),
        "--direction",
        args.readext_direction,
    ]
    if args.right:
        cmd.extend(["--right", args.right])
    if args.revcomp_left:
        cmd.append("--revcomp-left")
    if args.revcomp_right:
        cmd.append("--revcomp-right")
    return cmd


def build_post_regroup_command(
    args: argparse.Namespace,
    final_fasta: Path,
    post_regroup_fasta: Path,
    post_regroup_report: Path,
) -> list[str]:
    script = Path(__file__).with_name("relabel_mintx_cross_component_gene_groups.py")
    cmd = [
        "python3",
        str(script),
        "--assembly",
        str(final_fasta),
        "--out",
        str(post_regroup_fasta),
        "--summary-out",
        str(post_regroup_report),
        "--seed-bases",
        str(args.post_regroup_seed_bases),
        "--min-shared-seeds",
        str(args.post_regroup_min_shared_seeds),
        "--min-shared-seed-fraction",
        str(args.post_regroup_min_shared_seed_fraction),
        "--terminal-overlap-bases",
        str(args.post_regroup_terminal_overlap_bases),
        "--intra-component-terminal-overlap-bases",
        str(args.post_regroup_intra_component_terminal_overlap_bases),
        "--group-min-shared-seeds",
        str(args.post_regroup_group_min_shared_seeds),
        "--group-min-shared-seed-fraction",
        str(args.post_regroup_group_min_shared_seed_fraction),
        "--max-mean-cov-ratio",
        str(args.post_regroup_max_mean_cov_ratio),
        "--component-scope",
        "cross-component-only",
    ]
    if args.right and args.post_regroup_terminal_pair_min_support > 0:
        cmd.extend(
            [
                "--terminal-pair-left",
                args.left,
                "--terminal-pair-right",
                args.right,
                "--terminal-pair-anchor-bases",
                str(args.post_regroup_terminal_pair_anchor_bases),
                "--terminal-pair-max-offset",
                str(args.post_regroup_terminal_pair_max_offset),
                "--terminal-pair-min-support",
                str(args.post_regroup_terminal_pair_min_support),
            ]
        )
    return cmd


def write_combined_report(
    path: Path,
    *,
    status: str,
    mintx_returncode: int | str,
    extension_returncode: int | str,
    post_regroup_returncode: int | str,
    mintx_report: Path,
    extension_report: Path,
    extension_record_report: Path,
    post_regroup_report: Path,
    mintx_cmd: list[str],
    extension_cmd: list[str],
    post_regroup_cmd: list[str],
    output_fasta: Path,
) -> None:
    rows: dict[str, str] = {
        "readext_status": status,
        "readext_mintx_returncode": str(mintx_returncode),
        "readext_extension_returncode": str(extension_returncode),
        "readext_post_regroup_returncode": str(post_regroup_returncode),
        "readext_output_fasta": str(output_fasta),
        "readext_extension_record_report": str(extension_record_report),
        "readext_post_regroup_report": str(post_regroup_report),
        "readext_extension_input": extension_cmd[extension_cmd.index("--assembly") + 1]
        if "--assembly" in extension_cmd
        else "",
        "readext_mintx_command": " ".join(mintx_cmd),
        "readext_extension_command": " ".join(extension_cmd),
        "readext_post_regroup_command": " ".join(post_regroup_cmd),
    }
    rows.update({f"base_{key}": value for key, value in read_metric_tsv(mintx_report).items()})
    rows.update(read_metric_tsv(extension_report))
    rows.update(
        {
            f"post_regroup_{key}": value
            for key, value in read_metric_tsv(post_regroup_report).items()
        }
    )
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key in sorted(rows):
            writer.writerow([key, rows[key]])


def read_metric_tsv(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "metric" not in (reader.fieldnames or []) or "value" not in (reader.fieldnames or []):
            return {}
        return {row["metric"]: row["value"] for row in reader}


if __name__ == "__main__":
    raise SystemExit(main())
