#!/usr/bin/env python3
"""Run a small assembler comparison and record command availability/results."""

from __future__ import annotations

import argparse
import csv
import gzip
import itertools
import math
import os
import re
import shlex
import shutil
import statistics
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path


READ_TERMINAL_APPLIED_REPLACEMENT_SIGNALS = [
    "all_final",
    "contains_same_component",
    "contained_by_same_component",
    "max_shared_ge_0_75",
    "max_shared_ge_0_90",
    "terminal_shared_ge_0_50",
    "extension_shared_ge_0_90",
    "shared_increase_gt_0",
    "low_relation_lt_0_75",
]

DEFAULT_TERMINAL_KMER_EXTEND_K = 17
DEFAULT_TERMINAL_KMER_EXTEND_MAX_ADD_PER_SIDE = 80
DEFAULT_TERMINAL_KMER_RESTITCH_EXTEND_MAX_ADD_PER_SIDE = 480
MINTX_DEFAULT_COMPONENT_PRESET = "degraded-recall-full-chase-noisy"
MINTX_PRECISE_COMPONENT_PRESET = "degraded-recall"
MINTX_DIRECT_TOOLS = {
    "mintx",
    "mintx_unitigs",
    "mintx_isoform_clean",
    "mintx_precise",
    "mintx_swissprot_diamond",
    "mintx_swissprot_diamond_bowtie2",
    "mintx_swissprot_diamond_internal",
    "mintx_swissprot_sketch",
    "mintx_swissprot_sketch_bowtie2",
    "mintx_swissprot_sketch_internal",
    "mintx_remap_bowtie2",
    "mintx_remap_internal",
}
MINTX_PROFILE_SWISSPROT_GUIDES = {
    "mintx_swissprot_diamond": "annotate",
    "mintx_swissprot_diamond_bowtie2": "annotate",
    "mintx_swissprot_diamond_internal": "annotate",
    "mintx_swissprot_sketch": "sketch",
    "mintx_swissprot_sketch_bowtie2": "sketch",
    "mintx_swissprot_sketch_internal": "sketch",
}
MINTX_PROFILE_REMAP_METHODS = {
    "mintx_swissprot_diamond_bowtie2": "bowtie2",
    "mintx_swissprot_diamond_internal": "internal",
    "mintx_swissprot_sketch_bowtie2": "bowtie2",
    "mintx_swissprot_sketch_internal": "internal",
    "mintx_remap_bowtie2": "bowtie2",
    "mintx_remap_internal": "internal",
}


def mintx_path_approx_overlap_candidates_tsv_args(
    value: str | None, outdir: Path, stem: str
) -> list[str]:
    if not value:
        return []
    path = outdir / f"{stem}.path_approx_overlap_candidates.tsv" if value == "auto" else Path(value)
    return ["--path-approx-overlap-candidates-tsv", str(path)]


def mintx_component_boundary_join_candidates_args(
    value: str | None, outdir: Path, stem: str
) -> list[str]:
    path = mintx_component_boundary_join_candidates_path(value, outdir, stem)
    if path is None:
        return []
    return ["--component-boundary-join-candidates", str(path)]


def mintx_component_source_sink_candidates_args(
    value: str | None, outdir: Path, stem: str
) -> list[str]:
    path = mintx_component_source_sink_candidates_path(value, outdir, stem)
    if path is None:
        return []
    return ["--component-source-sink-candidates", str(path)]


def mintx_component_source_sink_candidate_records_args(
    value: str | None, outdir: Path, stem: str
) -> list[str]:
    path = mintx_component_source_sink_candidate_records_path(value, outdir, stem)
    if path is None:
        return []
    return ["--component-source-sink-candidate-records", str(path)]


def mintx_swissprot_evidence_out_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.swissprot.tsv"
    return Path(value)


def mintx_swissprot_candidate_summary_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.swissprot.candidates.tsv"
    return Path(value)


def mintx_swissprot_candidate_summary_calibration_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.swissprot_candidate_summary.calibration.tsv"
    return Path(value)


def mintx_swissprot_candidate_replay_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.swissprot_candidate_replay.fa"
    return Path(value)


def mintx_swissprot_candidate_summary_calibration_requested(
    args: argparse.Namespace,
) -> bool:
    return bool(getattr(args, "mintx_swissprot_candidate_summary_calibration", None))


def mintx_swissprot_candidate_replay_requested(args: argparse.Namespace) -> bool:
    return bool(getattr(args, "mintx_swissprot_candidate_replay", None))


def mintx_swissprot_candidate_summary_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_swissprot_candidate_summary", None)
    if value:
        return value
    if mintx_swissprot_candidate_summary_calibration_requested(args):
        return "auto"
    if mintx_swissprot_candidate_replay_requested(args):
        return "auto"
    return None


def mintx_swissprot_component_candidate_auto_requested(
    args: argparse.Namespace,
) -> bool:
    if getattr(args, "mintx_swissprot_candidate_fasta", []):
        return False
    return bool(mintx_swissprot_candidate_summary_output_value(args))


def mintx_swissprot_guide_mode(args: argparse.Namespace) -> str:
    mode = getattr(args, "mintx_swissprot_guide", "off")
    if mode == "off" and mintx_swissprot_candidate_summary_output_value(args):
        return "annotate"
    return mode


def mintx_swissprot_args(
    args: argparse.Namespace,
    outdir: Path,
    stem: str,
) -> list[str]:
    mode = mintx_swissprot_guide_mode(args)
    if mode == "off":
        return []
    cmd = ["--swissprot-guide", mode]
    db_dir = getattr(args, "mintx_db_dir", None)
    if db_dir:
        cmd.extend(["--db-dir", db_dir])
    swissprot_fasta = getattr(args, "mintx_swissprot_fasta", None)
    if swissprot_fasta:
        cmd.extend(["--swissprot-fasta", swissprot_fasta])
    swissprot_release = getattr(args, "mintx_swissprot_release", None)
    if swissprot_release:
        cmd.extend(["--swissprot-release", swissprot_release])
    swissprot_url = getattr(args, "mintx_swissprot_url", None)
    if swissprot_url:
        cmd.extend(["--swissprot-url", swissprot_url])
    if getattr(args, "mintx_no_auto_download_db", False):
        cmd.append("--no-auto-download-db")
    diamond_bin = getattr(args, "mintx_diamond_bin", None)
    if diamond_bin:
        cmd.extend(["--diamond-bin", diamond_bin])
    diamond_threads = getattr(args, "mintx_swissprot_diamond_threads", None)
    if diamond_threads is not None:
        cmd.extend(["--swissprot-diamond-threads", str(diamond_threads)])
    evidence_path = mintx_swissprot_evidence_out_path(
        getattr(args, "mintx_swissprot_evidence_out", None),
        outdir,
        stem,
    )
    if evidence_path is not None:
        cmd.extend(["--swissprot-evidence-out", str(evidence_path)])
    for spec in getattr(args, "mintx_swissprot_candidate_fasta", []):
        cmd.extend(["--swissprot-candidate-fasta", spec])
    candidate_summary_path = mintx_swissprot_candidate_summary_path(
        mintx_swissprot_candidate_summary_output_value(args),
        outdir,
        stem,
    )
    if candidate_summary_path is not None:
        cmd.extend(["--swissprot-candidate-summary", str(candidate_summary_path)])
    top_hit_margin = getattr(args, "mintx_swissprot_top_hit_min_bitscore_margin", None)
    if top_hit_margin is not None:
        cmd.extend(["--swissprot-top-hit-min-bitscore-margin", str(top_hit_margin)])
    sketch_max_query_fanout = getattr(args, "mintx_swissprot_sketch_max_query_fanout", None)
    if sketch_max_query_fanout is not None:
        cmd.extend(["--swissprot-sketch-max-query-fanout", str(sketch_max_query_fanout)])
    return cmd


def mintx_component_read_terminal_candidates_args(
    value: str | None, outdir: Path, stem: str
) -> list[str]:
    path = mintx_component_read_terminal_candidates_path(value, outdir, stem)
    if path is None:
        return []
    return ["--component-read-terminal-candidates", str(path)]


def mintx_component_read_terminal_candidates_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    path = (
        outdir / f"{stem}.component_read_terminal_candidates.tsv"
        if value == "auto"
        else Path(value)
    )
    return path


def mintx_component_read_terminal_candidate_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_component_read_terminal_candidates", None)
    if value:
        return value
    if getattr(args, "mintx_component_read_terminal_candidate_summary", None):
        return "auto"
    if mintx_swissprot_component_candidate_auto_requested(args):
        return "auto"
    if mintx_component_read_terminal_support_rejected_replay_requested(args):
        return "auto"
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates",
        False,
    ):
        return "auto"
    return None


def mintx_component_read_terminal_candidate_summary_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_component_read_terminal_candidate_summary", None)
    if value:
        return value
    if mintx_swissprot_component_candidate_auto_requested(args):
        return "auto"
    if mintx_component_read_terminal_support_rejected_replay_requested(args):
        return "auto"
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates",
        False,
    ):
        return "auto"
    return None


def mintx_component_read_terminal_candidate_summary_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_read_terminal_candidates.summary.tsv"
    return Path(value)


def mintx_component_read_terminal_applied_args(
    value: str | None, outdir: Path, stem: str
) -> list[str]:
    path = mintx_component_read_terminal_applied_path(value, outdir, stem)
    if path is None:
        return []
    return ["--component-read-terminal-applied", str(path)]


def mintx_component_read_terminal_applied_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_read_terminal_applied.tsv"
    return Path(value)


def mintx_component_read_terminal_applied_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_component_read_terminal_applied", None)
    if value:
        return value
    if getattr(args, "mintx_component_read_terminal_applied_summary", None):
        return "auto"
    if mintx_component_read_terminal_mate_union_summary_output_value(args):
        return "auto"
    return None


def mintx_component_read_terminal_applied_summary_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_component_read_terminal_applied_summary", None)
    if value:
        return value
    if mintx_component_read_terminal_mate_union_summary_output_value(args):
        return "auto"
    return None


def mintx_component_read_terminal_applied_summary_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_read_terminal_applied.summary.tsv"
    return Path(value)


def mintx_component_read_terminal_mate_union_summary_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_read_terminal_mate_union.summary.tsv"
    return Path(value)


def mintx_component_read_terminal_mate_union_rescue_replay_requested(
    args: argparse.Namespace,
) -> bool:
    return bool(
        getattr(args, "mintx_component_read_terminal_mate_union_rescue_replay", None)
    )


def mintx_component_read_terminal_mate_union_summary_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_component_read_terminal_mate_union_summary", None)
    if value:
        return value
    if mintx_component_read_terminal_mate_union_rescue_replay_requested(args):
        return "auto"
    return None


def mintx_component_read_terminal_mate_union_rescue_replay_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_read_terminal_mate_union_rescue_replay.fa"
    return Path(value)


def mintx_component_boundary_join_candidates_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_boundary_join_candidates.fa"
    return Path(value)


def mintx_component_source_sink_candidates_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.source_sink_candidates.fa"
    return Path(value)


def mintx_component_source_sink_candidate_records_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.source_sink_candidates.records.tsv"
    return Path(value)


def mintx_component_source_sink_candidate_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_component_source_sink_candidates", None)
    if value:
        return value
    if mintx_swissprot_component_candidate_auto_requested(args):
        return "auto"
    if mintx_source_sink_terminal_tail_replay_requested(args):
        return "auto"
    if mintx_component_read_terminal_support_rejected_replay_requested(args):
        return "auto"
    return None


def mintx_component_source_sink_candidate_records_output_value(
    args: argparse.Namespace,
) -> str | None:
    value = getattr(args, "mintx_component_source_sink_candidate_records", None)
    if value:
        return value
    if mintx_component_source_sink_candidate_output_value(args):
        return "auto"
    return None


def mintx_component_boundary_join_candidate_output_value(args: argparse.Namespace) -> str | None:
    if args.mintx_component_boundary_join_candidates:
        return args.mintx_component_boundary_join_candidates
    if mintx_swissprot_component_candidate_auto_requested(args):
        return "auto"
    if args.mintx_component_boundary_join_candidate_sweep:
        return "auto"
    if mintx_component_read_terminal_support_rejected_replay_requested(args):
        return "auto"
    return None


def mintx_swissprot_open_read_terminal_flanks(args: argparse.Namespace) -> bool:
    return bool(
        getattr(args, "mintx_swissprot_candidate_replay_open_read_terminal_flanks", False)
        and not getattr(args, "mintx_component_read_terminal_extend", False)
    )


def mintx_read_terminal_candidate_direction(args: argparse.Namespace) -> str:
    if mintx_swissprot_open_read_terminal_flanks(args):
        return "both"
    return args.mintx_component_read_terminal_extend_direction


def mintx_read_terminal_candidate_min_support(args: argparse.Namespace) -> int:
    if mintx_swissprot_open_read_terminal_flanks(args):
        return 1
    return args.mintx_component_read_terminal_extend_min_support


def mintx_read_terminal_candidate_suffix_min_support(args: argparse.Namespace) -> int:
    if mintx_swissprot_open_read_terminal_flanks(args):
        return 1
    return args.mintx_component_read_terminal_extend_suffix_min_support


def mintx_read_terminal_candidate_min_raw_kmer_count(args: argparse.Namespace) -> int:
    if mintx_swissprot_open_read_terminal_flanks(args):
        return 1
    return args.mintx_component_read_terminal_extend_min_raw_kmer_count


def mintx_read_terminal_candidate_min_novel_kmer_fraction(args: argparse.Namespace) -> float:
    if mintx_swissprot_open_read_terminal_flanks(args):
        return 0.0
    return args.mintx_component_read_terminal_extend_min_novel_kmer_fraction


def mintx_component_boundary_join_candidate_sweep_output_value(
    args: argparse.Namespace,
) -> str | None:
    if args.mintx_component_boundary_join_candidate_sweep:
        return args.mintx_component_boundary_join_candidate_sweep
    if mintx_component_read_terminal_support_rejected_replay_requested(args):
        return "auto"
    return None


def mintx_component_boundary_join_candidate_sweep_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_boundary_join_candidate_sweep.tsv"
    return Path(value)


def mintx_component_read_terminal_support_rejected_replay_requested(
    args: argparse.Namespace,
) -> bool:
    return bool(
        getattr(args, "mintx_component_read_terminal_support_rejected_replay", None)
    )


def mintx_component_read_terminal_support_rejected_replay_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_read_terminal_support_rejected_replay.fa"
    return Path(value)


def mintx_component_read_terminal_support_rejected_stitch_requested(
    args: argparse.Namespace,
) -> bool:
    return bool(
        getattr(args, "mintx_component_read_terminal_support_rejected_stitch", None)
    )


def mintx_component_read_terminal_support_rejected_stitch_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.component_read_terminal_support_rejected_stitch.fa"
    return Path(value)


def mintx_source_sink_terminal_tail_replay_requested(args: argparse.Namespace) -> bool:
    return bool(getattr(args, "mintx_source_sink_terminal_tail_replay", None))


def mintx_source_sink_terminal_tail_replay_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.source_sink_terminal_tail_replay.fa"
    return Path(value)


def recall_failure_summary_path(value: str | None, outdir: Path, stem: str) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.recall_failures.tsv"
    return Path(value)


def recall_failure_opportunity_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.partial_completion_opportunities.tsv"
    return Path(value)


def recall_failure_opportunity_plan_path(
    value: str | None, outdir: Path, stem: str
) -> Path | None:
    if not value:
        return None
    if value == "auto":
        return outdir / f"{stem}.partial_completion_plan.tsv"
    return Path(value)


def recall_failure_summary_output_value(args: argparse.Namespace) -> str | None:
    value = getattr(args, "recall_failure_summary", None)
    if value:
        return value
    if getattr(args, "recall_failure_opportunity_out", None) or getattr(
        args, "recall_failure_opportunity_plan_out", None
    ):
        return "auto"
    return None


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--truth", help="optional truth transcript FASTA for simulated-data evaluation")
    parser.add_argument("--eval-k", type=int, help="k-mer size for --truth evaluation; defaults to --k")
    parser.add_argument(
        "--tools",
        default="mintx,rnaspades,trinity,rnabloom,translig",
        help=(
            "comma-separated tools to include: "
            "mintx,mintx_unitigs,mintx_isoform_clean,mintx_precise,mintx_swissprot_diamond,mintx_swissprot_sketch,"
            "mintx_swissprot_diamond_bowtie2,mintx_swissprot_diamond_internal,"
            "mintx_swissprot_sketch_bowtie2,mintx_swissprot_sketch_internal,"
            "mintx_remap_bowtie2,mintx_remap_internal,mintx_adaptive,mintx_multik,mintx_multimin,"
            "mintx_readext,rnaspades,trinity,rnabloom,translig"
        ),
    )
    parser.add_argument("--threads", type=int, default=os.cpu_count() or 1)
    parser.add_argument("--repeats", type=int, default=1, help="number of repeated runs per selected tool")
    parser.add_argument("--rnaspades-memory-gb", type=int, default=16)
    parser.add_argument("--trinity-max-memory", default="16G")
    parser.add_argument(
        "--translig-bin",
        default="TransLiG",
        help="TransLiG executable or wrapper accepting TransLiG-compatible CLI flags",
    )
    parser.add_argument(
        "--translig-read-type",
        choices=["fa", "fq"],
        default="fq",
        help="TransLiG -s read type; use fa for FASTA input, fq for FASTQ input",
    )
    parser.add_argument(
        "--translig-extra",
        action="append",
        default=[],
        help="Extra argument string appended to the TransLiG command; may be repeated",
    )
    parser.add_argument(
        "--trinity-no-salmon",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="pass --no_salmon to Trinity; useful with current Bioconda Salmon 2.x",
    )
    parser.add_argument(
        "--check-tools-only",
        action="store_true",
        help="only record executable/version availability; do not run assemblers",
    )
    parser.add_argument(
        "--per-transcript-details",
        action="store_true",
        help="write one per-transcript truth coverage TSV per evaluated assembler",
    )
    parser.add_argument(
        "--per-record-details",
        action="store_true",
        help="write one per-assembly-record truth/k-mer support TSV per evaluated assembler",
    )
    parser.add_argument(
        "--recall-failure-summary",
        nargs="?",
        const="auto",
        help=(
            "summarize per-transcript truth failures after evaluation; use auto for "
            "per-run TOOL.recall_failures.tsv and automatically writes per-transcript details"
        ),
    )
    parser.add_argument(
        "--recall-failure-opportunity-out",
        nargs="?",
        const="auto",
        help=(
            "write bridge/extend/stitch partial-completion opportunities from the recall "
            "failure summary; use auto for per-run TOOL.partial_completion_opportunities.tsv"
        ),
    )
    parser.add_argument(
        "--recall-failure-opportunity-plan-out",
        nargs="?",
        const="auto",
        help=(
            "write an aggregate bridge/extend/stitch partial-completion plan from "
            "recall failure opportunities; use auto for per-run TOOL.partial_completion_plan.tsv"
        ),
    )
    parser.add_argument("--recall-failure-full-threshold", type=float, default=0.9)
    parser.add_argument("--recall-failure-near-margin", type=float, default=0.1)
    parser.add_argument("--recall-failure-min-partial-coverage", type=float, default=0.5)
    parser.add_argument(
        "--read-remap",
        action="store_true",
        help="map input reads back to each assembly and record overall alignment metrics",
    )
    parser.add_argument(
        "--read-remap-method",
        choices=["bowtie2", "internal"],
        default="bowtie2",
        help="read remap backend: bowtie2 aligner or internal exact read/rc containment",
    )
    parser.add_argument(
        "--bowtie2",
        default="bowtie2",
        help="Bowtie2 executable used by --read-remap; may be a path or PATH-resolved name",
    )
    parser.add_argument(
        "--bowtie2-build",
        default="bowtie2-build",
        help="bowtie2-build executable used by --read-remap; may be a path or PATH-resolved name",
    )
    parser.add_argument("--mintx-bin", default="mintx")
    parser.add_argument("--mintx-revcomp-right", action="store_true")
    parser.add_argument("--mintx-revcomp-left", action="store_true")
    parser.add_argument(
        "--mintx-swissprot-guide",
        choices=["off", "annotate", "sketch"],
        default="off",
        help=(
            "forward Swiss-Prot guidance to MinTx; annotate mode uses DIAMOND, sketch uses "
            "the internal translated k-mer sketch, and annotate is also "
            "auto-enabled when Swiss-Prot candidate summary calibration is requested"
        ),
    )
    parser.add_argument("--mintx-db-dir", help="forward MinTx --db-dir")
    parser.add_argument(
        "--mintx-swissprot-fasta",
        help="forward an explicit Swiss-Prot FASTA(.gz) to MinTx",
    )
    parser.add_argument(
        "--mintx-swissprot-release",
        help="forward MinTx --swissprot-release for cache layout",
    )
    parser.add_argument(
        "--mintx-swissprot-url",
        help="forward MinTx --swissprot-url for mirrored/test DB downloads",
    )
    parser.add_argument(
        "--mintx-no-auto-download-db",
        action="store_true",
        help="forward MinTx --no-auto-download-db",
    )
    parser.add_argument(
        "--mintx-swissprot-sketch-max-query-fanout",
        type=int,
        help=(
            "forward MinTx --swissprot-sketch-max-query-fanout; zero disables the "
            "internal sketch high-fanout skip"
        ),
    )
    parser.add_argument(
        "--mintx-diamond-bin",
        default="diamond",
        help="DIAMOND executable forwarded to MinTx Swiss-Prot annotate mode",
    )
    parser.add_argument(
        "--mintx-swissprot-diamond-threads",
        type=int,
        default=1,
        help="DIAMOND threads forwarded to MinTx Swiss-Prot annotate mode",
    )
    parser.add_argument(
        "--mintx-swissprot-evidence-out",
        nargs="?",
        const="auto",
        help="write primary Swiss-Prot evidence; auto uses mintx.swissprot.tsv",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-fasta",
        action="append",
        default=[],
        help=(
            "extra Swiss-Prot candidate FASTA forwarded to MinTx as LABEL=PATH; "
            "may be repeated"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary",
        nargs="?",
        const="auto",
        help=(
            "write MinTx Swiss-Prot candidate summary; auto uses "
            "mintx.swissprot.candidates.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-top-hit-min-bitscore-margin",
        type=float,
        default=5.0,
        help="top-hit bitscore margin forwarded to MinTx Swiss-Prot candidate summary",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary-calibration",
        nargs="?",
        const="auto",
        help=(
            "summarize and truth-calibrate MinTx Swiss-Prot candidate summary; "
            "auto uses mintx.swissprot_candidate_summary.calibration.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary-gate-field",
        action="append",
        default=[],
        help=(
            "numeric Swiss-Prot candidate field passed to "
            "summarize_swissprot_candidate_summary.py"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary-min-truth-supported-recall",
        type=float,
        default=1.0,
        help="minimum truth-supported recall for Swiss-Prot gate recommendations",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary-min-truth-uncontained-drop-rate",
        type=float,
        default=0.0,
        help="minimum truth-uncontained drop rate for Swiss-Prot gate recommendations",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary-min-truth-supported-total",
        type=int,
        default=1,
        help="minimum truth-supported records for Swiss-Prot gate recommendations",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary-min-truth-uncontained-total",
        type=int,
        default=0,
        help="minimum truth-uncontained records for Swiss-Prot gate recommendations",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-summary-replay-preset",
        choices=["default", "full-chase", "full-chase-noisy"],
        default="default",
        help=(
            "MinTx replay preset embedded in Swiss-Prot candidate-summary "
            "recommendation compare_arg rows"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay",
        nargs="?",
        const="auto",
        help=(
            "write a replay FASTA by appending Swiss-Prot-gated candidate records; "
            "auto uses mintx.swissprot_candidate_replay.fa"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-as-assembly",
        action="store_true",
        help="evaluate the Swiss-Prot candidate replay FASTA as the MinTx assembly",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-require-recommendation",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="skip Swiss-Prot candidate replay unless calibration recommended a gate",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-dedupe-selected-contained",
        action="store_true",
        help=(
            "drop Swiss-Prot replay candidates contained in another selected "
            "candidate before materializing the replay FASTA"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-drop-base-contained-by-selected",
        action="store_true",
        help=(
            "drop base assembly records contained in retained Swiss-Prot replay "
            "candidates before materializing the replay FASTA"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-drop-unstitched-selected-when-stitching",
        action="store_true",
        help=(
            "forward --drop-unstitched-selected-when-stitching to Swiss-Prot "
            "candidate replay"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-require-protein-guidance-class",
        action="append",
        default=[],
        help=(
            "forward --require-protein-guidance-class to Swiss-Prot candidate replay; "
            "repeat to allow multiple classes"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-require-candidate-label",
        action="append",
        default=[],
        help=(
            "forward --require-candidate-label to Swiss-Prot candidate replay; "
            "repeat to allow multiple candidate FASTA labels"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-require-recommendation-label",
        action="append",
        default=[],
        help=(
            "forward --require-recommendation-label to Swiss-Prot candidate replay; "
            "repeat to allow multiple recommendation labels"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-min-top-query-cover-fraction",
        type=float,
        default=0.0,
        help=(
            "forward --min-top-query-cover-fraction to Swiss-Prot candidate replay"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-min-read-terminal-source-mean-cov",
        type=float,
        default=0.0,
        help=(
            "forward --min-read-terminal-source-mean-cov to Swiss-Prot candidate replay"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-require-paired-contained-base-flanks",
        action="store_true",
        help=(
            "forward --require-paired-contained-base-flanks to Swiss-Prot candidate replay"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-audit-rejected-stitch-groups",
        action="store_true",
        help="forward --audit-rejected-stitch-groups to Swiss-Prot candidate replay",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks",
        action="store_true",
        help=(
            "stitch compatible left and right Swiss-Prot replay candidate flanks "
            "around the same contained base assembly record"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-same-top-accession",
        action="store_true",
        help=(
            "only stitch Swiss-Prot replay flanks when every selected flank "
            "candidate around the same base record has the same non-empty "
            "top_accession"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-compatible-protein-coordinates",
        action="store_true",
        help=(
            "only stitch Swiss-Prot replay flanks when selected flank candidates "
            "share one accession and their protein coordinate spans overlap or "
            "are within --mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-max-gap-aa",
        type=int,
        default=0,
        help="maximum amino-acid gap allowed by the Swiss-Prot replay protein-coordinate stitch guard",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-protein-coordinate-flank-order",
        action="store_true",
        help=(
            "only stitch Swiss-Prot replay flanks when guarded left-flank "
            "protein intervals are not downstream of guarded right-flank intervals"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa",
        type=int,
        default=0,
        help="amino-acid slack allowed by the Swiss-Prot replay protein-coordinate flank-order stitch guard",
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-require-consistent-protein-frames",
        action="store_true",
        help=(
            "only stitch Swiss-Prot replay flanks when guarded rows have "
            "parseable non-zero top_frame values and top_frame_consistent=true"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-guard-scope",
        choices=["all-flanks", "required-flanks"],
        default="all-flanks",
        help=(
            "which Swiss-Prot replay flank candidates must satisfy stitch guards; "
            "required-flanks evaluates only rows retained by the effective stitch policy"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-recommendations",
        help=(
            "side-level stitch recommendation TSV from "
            "summarize_swissprot_stitch_audit.py; recommended sides are applied "
            "to the Swiss-Prot candidate replay. Use auto to run a probe replay, "
            "summarize its stitch audit, and replay again with the generated "
            "recommendations"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-left-policy",
        choices=[
            "longest",
            "shortest",
            "shortest-if-window",
            "shortest-if-terminal-window",
        ],
        default="longest",
        help=(
            "left-flank choice for Swiss-Prot contained-base replay stitching; "
            "shortest is conservative and shortest-if-window only becomes "
            "conservative within a configured left-flank length window. "
            "shortest-if-terminal-window also requires read-terminal prefix "
            "proxy fields to match the observed left flanks"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-left-window-min-bases",
        type=int,
        default=0,
        help=(
            "minimum shortest left-flank length for shortest-if-window "
            "Swiss-Prot replay stitching"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-left-window-max-bases",
        type=int,
        default=0,
        help=(
            "maximum longest left-flank length for shortest-if-window "
            "Swiss-Prot replay stitching"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-right-policy",
        choices=[
            "longest",
            "shortest",
            "shortest-if-window",
            "shortest-if-terminal-window",
        ],
        default="longest",
        help=(
            "right-flank choice for Swiss-Prot contained-base replay stitching; "
            "shortest is conservative and shortest-if-window only becomes "
            "conservative within a configured right-flank length window. "
            "shortest-if-terminal-window also requires read-terminal suffix "
            "proxy fields to match the observed right flanks"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-right-window-min-bases",
        type=int,
        default=0,
        help=(
            "minimum shortest right-flank length for shortest-if-window "
            "Swiss-Prot replay stitching"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-right-window-max-bases",
        type=int,
        default=0,
        help=(
            "maximum longest right-flank length for shortest-if-window "
            "Swiss-Prot replay stitching"
        ),
    )
    parser.add_argument(
        "--mintx-swissprot-candidate-replay-open-read-terminal-flanks",
        action="store_true",
        help=(
            "for candidate-only Swiss-Prot replay calibration, widen the auto "
            "read-terminal candidate surface to both sides with support-1 and "
            "no novelty floor so flank stitching can see complementary tails"
        ),
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-read-support-min-anchor",
        type=int,
        default=20,
        help="minimum component-side anchor for source-sink short-tail read-support diagnostics",
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-read-support-max-anchor",
        type=int,
        default=60,
        help="maximum component-side anchor for source-sink short-tail read-support diagnostics",
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-read-support-min-support",
        type=int,
        default=1,
        help="minimum exact bridge-read support counted as supported for source-sink short tails",
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay",
        nargs="?",
        const="auto",
        help=(
            "write a guarded replay FASTA from read-supported source-sink "
            "terminal-tail handoff rows; use auto for "
            "mintx.source_sink_terminal_tail_replay.fa"
        ),
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay-as-assembly",
        action="store_true",
        help="evaluate the source-sink terminal-tail replay FASTA as the mintx assembly",
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay-status",
        action="append",
        default=[],
        help=(
            "candidate status passed to replay_source_sink_terminal_tails.py "
            "--status; defaults to selected_similar and may be repeated or comma-separated"
        ),
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay-handoff-class",
        action="append",
        default=[],
        help=(
            "handoff class passed to replay_source_sink_terminal_tails.py "
            "--handoff-class; defaults to short_tail_read_pair"
        ),
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay-min-bridge-reads",
        type=int,
        default=1,
        help="minimum bridge-read matches required for source-sink terminal-tail replay",
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay-min-anchor",
        type=int,
        default=20,
        help="minimum component-side bridge anchor required for source-sink terminal-tail replay",
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay-min-tail-bases",
        type=int,
        default=1,
        help="minimum tail length required for source-sink terminal-tail replay",
    )
    parser.add_argument(
        "--mintx-source-sink-terminal-tail-replay-max-tail-bases",
        type=int,
        default=0,
        help="maximum tail length allowed for source-sink terminal-tail replay; zero disables the ceiling",
    )
    parser.add_argument(
        "--mintx-adaptive-selector-mode",
        choices=["public", "auto", "degraded"],
        default="public",
        help="selector used by bench/run_mintx_adaptive.py",
    )
    parser.add_argument("--mintx-adaptive-degraded-ratio-cutoff", type=float, default=0.15)
    parser.add_argument("--mintx-adaptive-degraded-read-len-cutoff", type=float, default=95.0)
    parser.add_argument("--mintx-multik-k-values", default="19,21,25,31")
    parser.add_argument("--mintx-multik-consensus-min-k", type=int, default=2)
    parser.add_argument(
        "--mintx-multik-compaction",
        choices=[
            "evidence-path-cover",
            "evidence-residual-cover",
            "evidence-read-rescue-cover",
            "maximal",
            "containment-tree",
            "none",
        ],
        default="evidence-read-rescue-cover",
    )
    parser.add_argument(
        "--mintx-multik-compaction-min-parent-ratio", type=float, default=0.925
    )
    parser.add_argument("--mintx-multik-path-cover-max-terminal-trim", type=int, default=20)
    parser.add_argument("--mintx-multik-residual-path-max-terminal-trim", type=int, default=75)
    parser.add_argument("--mintx-multik-residual-path-max-support-gap", type=int, default=1)
    parser.add_argument("--mintx-multik-read-rescue-min-len", type=int, default=550)
    parser.add_argument("--mintx-multik-read-rescue-marker-k", type=int, default=25)
    parser.add_argument(
        "--mintx-multik-read-rescue-bic-multiplier", type=float, default=0.1
    )
    parser.add_argument(
        "--mintx-multik-read-rescue-island-max-novel-kmers",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--mintx-multik-read-rescue-residual-max-terminal-trim",
        type=int,
        default=50,
    )
    parser.add_argument(
        "--mintx-multik-read-rescue-output-profile",
        choices=["standard", "compact", "max-recall", "uncompressed"],
        default="standard",
    )
    parser.add_argument("--mintx-multik-phase-min-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-multik-phase-marker-k", type=int, default=19)
    parser.add_argument("--mintx-multik-phase-boundary-step", type=int, default=50)
    parser.add_argument(
        "--mintx-multik-unitig-provider",
        choices=["native", "ggcat"],
        default="native",
    )
    parser.add_argument("--mintx-multik-ggcat-bin", default="ggcat")
    parser.add_argument("--mintx-multik-ggcat-memory-gb", type=float, default=1.0)
    parser.add_argument("--mintx-multik-ggcat-threads", type=int, default=1)
    parser.add_argument(
        "--mintx-multimin-counts-preset",
        choices=["manual", "high-recall", "low-resource"],
        default="manual",
        help="named min-count subset for mintx_multimin; manual uses --mintx-multimin-counts",
    )
    parser.add_argument("--mintx-multimin-counts", default="3,4,5,6")
    parser.add_argument("--mintx-multimin-k", type=int, default=31)
    parser.add_argument("--mintx-multimin-merge-min-len", type=int, default=500)
    parser.add_argument(
        "--mintx-multimin-drop-contained",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument(
        "--mintx-multimin-component-preset",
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
        default="large-clean",
    )
    parser.add_argument(
        "--mintx-multimin-terminal-trim-weak-kmers",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    parser.add_argument("--mintx-multimin-terminal-trim-k", type=int, default=31)
    parser.add_argument("--mintx-multimin-terminal-trim-scan-kmers", type=int, default=64)
    parser.add_argument("--mintx-multimin-terminal-trim-min-run", type=int, default=2)
    parser.add_argument("--mintx-multimin-terminal-trim-count-slack", type=int, default=1)
    parser.add_argument("--mintx-multimin-jobs", type=int, default=1)
    parser.add_argument("--mintx-readext-k", type=int, default=25)
    parser.add_argument("--mintx-readext-min-anchor", type=int, default=35)
    parser.add_argument("--mintx-readext-max-overlap", type=int, default=140)
    parser.add_argument("--mintx-readext-min-support", type=int, default=1)
    parser.add_argument("--mintx-readext-suffix-min-support", type=int, default=0)
    parser.add_argument("--mintx-readext-min-raw-kmer-count", type=int, default=2)
    parser.add_argument("--mintx-readext-min-novel-kmer-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-readext-max-iters", type=int, default=20)
    parser.add_argument("--mintx-readext-max-add-per-side", type=int, default=120)
    parser.add_argument("--mintx-readext-min-total-added-bases", type=int, default=20)
    parser.add_argument("--mintx-readext-suffix-max-add-per-side", type=int, default=120)
    parser.add_argument(
        "--mintx-readext-input",
        choices=["component-paths", "primary"],
        default="primary",
    )
    parser.add_argument(
        "--mintx-readext-direction",
        choices=["prefix", "suffix", "both"],
        default="both",
    )
    parser.add_argument("--mintx-counter", choices=["memory", "bucket"], default="memory")
    parser.add_argument("--mintx-minimizer-len", type=int, default=12)
    parser.add_argument("--mintx-buckets", type=int, default=256)
    parser.add_argument("--mintx-max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--mintx-split-buckets", type=int, default=16)
    parser.add_argument("--mintx-max-split-depth", type=int, default=8)
    parser.add_argument("--mintx-bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--mintx-merge-fan-in", type=int, default=64)
    parser.add_argument(
        "--mintx-low-depth-output",
        choices=["component", "paths"],
        default="component",
    )
    parser.add_argument("--mintx-gfa", action="store_true", help="write MinTx GFA output to mintx.gfa")
    parser.add_argument("--mintx-bridges", action="store_true", help="write MinTx read-thread bridges to mintx.bridges.tsv")
    parser.add_argument("--mintx-pair-links", action="store_true", help="write MinTx paired fragment links to mintx.pair_links.tsv")
    parser.add_argument("--mintx-components", action="store_true", help="write MinTx transcript candidate component TSV")
    parser.add_argument("--mintx-paths", action="store_true", help="write MinTx sparse path output to mintx.paths.fa")
    parser.add_argument("--mintx-junction-contigs", action="store_true", help="write MinTx high-confidence junction contig output")
    parser.add_argument("--mintx-component-paths", action="store_true", help="write MinTx component-solver path output to mintx.component_paths.fa")
    parser.add_argument(
        "--mintx-component-source-sink-candidates",
        help=(
            "write and evaluate gated source-to-sink component candidates; "
            "use auto for mintx.source_sink_candidates.fa"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-candidate-records",
        help=(
            "write source-to-sink component candidate gate records; "
            "use auto for mintx.source_sink_candidates.records.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-rescue-pair-rejected",
        action="store_true",
        help="opt in to near-threshold pair-rejected source-to-sink rescue",
    )
    parser.add_argument(
        "--mintx-component-source-sink-rescue-min-pair-fraction",
        type=float,
        default=0.90,
    )
    parser.add_argument(
        "--mintx-component-source-sink-rescue-min-bridge-support",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-source-sink-rescue-keep-terminal-overhang",
        action="store_true",
        help=(
            "keep pair-rescued source-to-sink paths through MinTx's "
            "terminal-overhang containment filter"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-rescue-restore-sequence",
        action="store_true",
        help=(
            "restore pair-rescued source-to-sink component records to the full "
            "candidate sequence when a terminal trim shortened the emitted record"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-rescue-restore-min-solid-tail-kmers",
        type=int,
        default=1,
        help=(
            "minimum solid k-mers wholly inside a source-to-sink rescued "
            "terminal tail before restoring it; set 0 for unguarded restore"
        ),
    )
    parser.add_argument(
        "--mintx-component-prune-source-sink-rescue",
        action="store_true",
        help="prune pair-rejected source/sink rescue records from final component output",
    )
    parser.add_argument(
        "--mintx-component-prune-source-sink-rescue-jaccard-clusters",
        type=float,
        default=0.0,
        help=(
            "collapse source/sink rescue records sharing a suffix family when "
            "their unitig Jaccard is at least this value; set 0 to disable"
        ),
    )
    parser.add_argument(
        "--mintx-component-prune-source-sink-rescue-jaccard-clusters-protect-prefix3",
        action="store_true",
        help=(
            "protect the best source/sink rescue record per component prefix3 "
            "family while applying Jaccard-cluster pruning"
        ),
    )
    parser.add_argument(
        "--mintx-component-cross-component-gene-groups",
        action="store_true",
        help=(
            "relabel component-path output gene groups across components when "
            "records share strong sequence-seed evidence"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-tail-replay",
        action="store_true",
        help=(
            "replay terminal tails from selected-similar source-to-sink "
            "candidates onto matching final component records"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-tail-replay-min-bridge-support",
        type=int,
        default=1,
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-tail-replay-min-bridge-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-tail-replay-min-tail-bases",
        type=int,
        default=1,
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-tail-replay-max-tail-bases",
        type=int,
        default=60,
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-tail-post-stitch",
        action="store_true",
        help=(
            "rerun exact same-component component-record stitching after "
            "selected-similar source-sink tail replay"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-similar-promote",
        action="store_true",
        help=(
            "emit guarded selected-similar source-sink candidate records that "
            "contain selected partial component records"
        ),
    )
    parser.add_argument(
        "--mintx-component-source-sink-selected-similar-promote-max-added-bases",
        type=int,
        default=360,
        help="maximum extra bases allowed for selected-similar source-sink promotion",
    )
    parser.add_argument(
        "--mintx-primary-output-mode",
        choices=["continuous-full", "unitigs", "component-paths"],
        default="continuous-full",
        help=(
            "primary MinTx FASTA mode; defaults to the product CLI mode. "
            "The mintx_unitigs alias provides a graph-threshold-matched unitig baseline"
        ),
    )
    parser.add_argument(
        "--mintx-component-preset",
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
        help=(
            "apply a MinTx component-path tuning preset; default uses the "
            "tool alias profile (mintx recall-oriented, mintx_precise conservative)"
        ),
    )
    parser.add_argument(
        "--mintx-path-mode",
        choices=[
            "auto",
            "greedy",
            "coverage",
            "bridge-length",
            "bridge-span",
            "adaptive",
            "confident",
            "safe",
        ],
        default="auto",
    )
    parser.add_argument("--mintx-path-score-margin", type=int, default=1000)
    parser.add_argument("--mintx-max-path-edges", type=int, default=0)
    parser.add_argument("--mintx-min-path-bridge-support", type=int, default=None)
    parser.add_argument("--mintx-min-path-len", type=int, default=0)
    parser.add_argument("--mintx-path-min-mean-cov", type=float, default=0.0)
    parser.add_argument("--mintx-path-min-bridge-support-sum", type=int, default=0)
    parser.add_argument("--mintx-path-max-output-bases", type=int, default=0)
    parser.add_argument("--mintx-path-max-output-read-base-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-path-compact-refill-passes", type=int, default=0)
    parser.add_argument("--mintx-path-min-novel-kmer-fraction", type=float, default=0.0)
    parser.add_argument(
        "--mintx-path-compact-preset",
        choices=[
            "manual",
            "d001624-density",
            "d067136-density",
            "d16-density",
            "d16-density-aggressive",
        ],
        default="manual",
        help="adaptive-wrapper compact-output preset; direct mintx runs ignore this",
    )
    parser.add_argument(
        "--mintx-path-output-mode",
        choices=[
            "ranked",
            "length-ranked",
            "read-kmer-cover",
            "support-read-kmer-cover",
            "bridge-read-kmer-cover",
        ],
        default="ranked",
    )
    parser.add_argument("--mintx-path-read-kmer-weight-cap", type=int, default=20)
    parser.add_argument("--mintx-path-read-kmer-cover-candidate-limit", type=int, default=0)
    parser.add_argument("--mintx-path-read-kmer-cover-record-penalty", type=int, default=0)
    parser.add_argument("--mintx-path-bridge-cover-tail-pure-graph-fill", action="store_true")
    parser.add_argument(
        "--mintx-path-bridge-cover-tail-pure-graph-fill-max-len",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-bridge-cover-tail-pure-graph-fill-max-mean-cov",
        type=float,
        default=0.0,
    )
    parser.add_argument("--mintx-path-overlap-compact-min-overlap", type=int, default=0)
    parser.add_argument("--mintx-path-overlap-compact-max-overlap", type=int, default=31)
    parser.add_argument("--mintx-path-approx-overlap-compact-min-overlap", type=int, default=0)
    parser.add_argument("--mintx-path-approx-overlap-compact-max-overlap", type=int, default=0)
    parser.add_argument("--mintx-path-approx-overlap-compact-min-identity", type=float, default=0.0)
    parser.add_argument("--mintx-path-approx-overlap-compact-seed-k", type=int)
    parser.add_argument("--mintx-path-approx-overlap-compact-max-prefix-hits", type=int, default=32)
    parser.add_argument("--mintx-path-approx-overlap-compact-max-iterations", type=int, default=1)
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-min-candidate-score-margin",
        type=int,
        default=0,
    )
    parser.add_argument("--mintx-path-approx-overlap-compact-revcomp", action="store_true")
    parser.add_argument("--mintx-path-approx-overlap-compact-revcomp-max-overlap", type=int, default=0)
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-require-path-compatible-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-min-pair-support",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-pair-reciprocal-best",
        action="store_true",
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-min-pair-dominance",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-risk-preset",
        choices=["none", "source-graph-low-evidence-v1", "source-graph-strict-low-evidence-v1"],
        default="none",
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-min-solid-junction-kmers",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-compact-min-solid-junction-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-path-approx-overlap-candidates-tsv",
        help=(
            "Write approximate path-overlap candidate diagnostics. Use 'auto' "
            "to place one TSV in each MinTx run directory."
        ),
    )
    parser.add_argument("--mintx-path-near-contained-identity", type=float, default=0.0)
    parser.add_argument("--mintx-path-near-contained-max-overhang", type=int, default=0)
    parser.add_argument("--mintx-path-near-contained-seed-k", type=int, default=15)
    parser.add_argument("--mintx-path-near-contained-max-len", type=int, default=0)
    parser.add_argument("--mintx-path-near-contained-forward-only", action="store_true")
    parser.add_argument("--mintx-path-prune-pure-graph-fill-max-len", type=int, default=0)
    parser.add_argument("--mintx-path-prune-pure-graph-fill-max-mean-cov", type=float, default=0.0)
    parser.add_argument(
        "--mintx-path-prune-pure-graph-fill-keep-min-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument("--mintx-path-skip-pure-graph-fill-max-len", type=int, default=0)
    parser.add_argument("--mintx-path-skip-pure-graph-fill-max-mean-cov", type=float, default=0.0)
    parser.add_argument("--mintx-path-fill-graph", action="store_true")
    parser.add_argument("--mintx-path-graph-fill-unbridged-endpoints", action="store_true")
    parser.add_argument("--mintx-path-graph-fill-after-bridge-cover", action="store_true")
    parser.add_argument("--mintx-path-graph-fill-reciprocal-best", action="store_true")
    parser.add_argument("--mintx-path-graph-fill-max-coverage-ratio", type=float, default=0.0)
    parser.add_argument("--mintx-path-graph-fill-min-pair-support", type=int, default=0)
    parser.add_argument("--mintx-path-graph-fill-pair-span-bonus", type=int, default=0)
    parser.add_argument("--mintx-junction-min-bridge-support", type=int, default=3)
    parser.add_argument("--mintx-junction-min-len", type=int, default=0)
    parser.add_argument("--mintx-component-paths-per-component", type=int, default=10)
    parser.add_argument("--mintx-component-beam", type=int, default=64)
    parser.add_argument("--mintx-component-max-edges", type=int, default=0)
    parser.add_argument("--mintx-component-expand-branch-points", type=int, default=16)
    parser.add_argument("--mintx-component-max-long-pair-rate", type=float, default=-1.0)
    parser.add_argument("--mintx-component-recycled-pair-fraction", type=float, default=0.95)
    parser.add_argument("--mintx-component-min-novel-edge-support", type=int, default=5)
    parser.add_argument("--mintx-component-min-extra-edges", type=int, default=5)
    parser.add_argument("--mintx-component-trim-weak-end-bases", type=int, default=32)
    parser.add_argument("--mintx-component-trim-weak-end-max-cov-ratio", type=float, default=0.55)
    parser.add_argument("--mintx-component-stitch-overlap-bases", type=int, default=16)
    parser.add_argument("--mintx-component-contained-trim-bases", type=int, default=4)
    parser.add_argument("--mintx-component-near-duplicate-max-diffs", type=int, default=1)
    parser.add_argument("--mintx-component-approx-overlap-compact-min-overlap", type=int, default=0)
    parser.add_argument("--mintx-component-approx-overlap-compact-max-overlap", type=int, default=0)
    parser.add_argument("--mintx-component-approx-overlap-compact-min-identity", type=float, default=0.0)
    parser.add_argument("--mintx-component-approx-overlap-compact-seed-k", type=int, default=10)
    parser.add_argument("--mintx-component-approx-overlap-compact-max-prefix-hits", type=int, default=32)
    parser.add_argument("--mintx-component-approx-overlap-compact-max-iterations", type=int, default=1)
    parser.add_argument("--mintx-component-approx-overlap-compact-cross-component", action="store_true")
    parser.add_argument("--mintx-component-approx-overlap-compact-cross-min-pair-support", type=int, default=1)
    parser.add_argument("--mintx-component-approx-overlap-compact-preselect", action="store_true")
    parser.add_argument(
        "--mintx-component-terminal-trim-preset",
        choices=["manual", "off", "degraded-clean"],
        default="manual",
    )
    parser.add_argument("--mintx-component-terminal-trim-weak-kmers", action="store_true")
    parser.add_argument("--mintx-component-terminal-trim-scan-kmers", type=int, default=64)
    parser.add_argument("--mintx-component-terminal-trim-min-run", type=int, default=2)
    parser.add_argument("--mintx-component-terminal-trim-count-slack", type=int, default=0)
    parser.add_argument("--mintx-component-terminal-trim-max-bases", type=int, default=8)
    parser.add_argument(
        "--mintx-component-read-terminal-extend-preset",
        choices=[
            "manual",
            "degraded-suffix-source",
            "degraded-prefix1-longest-source",
            "degraded-prefix1-partial-shared-source",
            "degraded-prefix1-partial-shared-contained-source",
            "degraded-prefix1-partial-shared-prefix-shared-source",
            "degraded-prefix1-partial-shared-prefix-shared-increase-source",
            "degraded-prefix1-partial-shared-prefix-shared-increase-source-loose",
            "degraded-both1-partial-shared-terminal-full-chase",
            "degraded-suffix1-partial-shared-source-full-chase",
            "degraded-suffix2-partial-shared-long-cap",
            "degraded-prefix1-longest-contained-source",
            "degraded-prefix1-longest-terminal-contained-source",
        ],
        default="manual",
    )
    parser.add_argument("--mintx-component-read-terminal-extend", action="store_true")
    parser.add_argument(
        "--mintx-component-read-terminal-extend-direction",
        choices=["prefix", "suffix", "both"],
        default="prefix",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-select",
        choices=["overlap", "longest", "partial-containing", "partial-shared"],
        default="overlap",
    )
    parser.add_argument("--mintx-component-read-terminal-extend-k", type=int, default=25)
    parser.add_argument("--mintx-component-read-terminal-extend-min-anchor", type=int, default=35)
    parser.add_argument("--mintx-component-read-terminal-extend-max-overlap", type=int, default=140)
    parser.add_argument("--mintx-component-read-terminal-extend-min-support", type=int, default=2)
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-min-support",
        type=int,
        default=2,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-min-raw-kmer-count",
        type=int,
        default=2,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-min-novel-kmer-fraction",
        type=float,
        default=0.12,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-min-local-novel-kmer-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-min-source-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-min-source-mean-cov",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-min-source-bridge-support-sum",
        type=int,
        default=-1,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-min-source-mean-cov",
        type=float,
        default=-1.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-singleton-require-source-local",
        action="store_true",
    )
    parser.add_argument("--mintx-component-read-terminal-extend-max-iters", type=int, default=20)
    parser.add_argument(
        "--mintx-component-read-terminal-extend-max-add-per-side",
        type=int,
        default=1000,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-max-add-per-side",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-require-max-shared-path-relation",
        choices=[
            "any",
            "non-internal-variant",
            "terminal-extension",
            "terminal-overlap",
            "terminal-extension-or-overlap",
        ],
        default="any",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-prefix-min-contained-records",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-extend-suffix-min-contained-records",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-anchor-bases",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-added-bases",
        type=int,
        default=80,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-max-patches",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-replaced-sources",
        type=int,
        default=0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-post-prefix-graft-min-contained-records",
        type=int,
        default=0,
    )
    parser.add_argument("--mintx-component-read-terminal-candidates")
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary",
        nargs="?",
        const="auto",
        help=(
            "write a summarized TSV bundle from the read-terminal candidate TSV; "
            "use auto for mintx.component_read_terminal_candidates.summary.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary-gate-field",
        action="append",
        default=[],
        help="numeric candidate field passed to summarize_read_terminal_candidates.py",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary-compound-gate",
        action="append",
        default=[],
        help=(
            "compound gate passed to summarize_read_terminal_candidates.py "
            "--compound-gate; may be repeated"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-candidate-summary-recommendation-require-max-shared-path-relation",
        choices=[
            "any",
            "non-internal-variant",
            "terminal-extension",
            "terminal-overlap",
            "terminal-extension-or-overlap",
        ],
        default="any",
        help=(
            "path-relation guard appended to read-terminal candidate summary "
            "recommendation replay args"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay",
        nargs="?",
        const="auto",
        help=(
            "write a guarded replay FASTA from boundary-container read-terminal "
            "candidate rows; use auto for "
            "mintx.component_read_terminal_support_rejected_replay.fa"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-as-assembly",
        action="store_true",
        help="evaluate the guarded support-rejected replay FASTA as the mintx assembly",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-status",
        action="append",
        default=[],
        help=(
            "candidate status passed to replay_read_terminal_support_rejected.py "
            "--status; may be repeated or comma-separated"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-surface-profile",
        help=(
            "forward --surface-profile to replay_read_terminal_support_rejected.py. "
            "Use open_terminal to audit Cycle 100-style support_rejected "
            "not_required rows without requiring a boundary-container source, "
            "open_terminal_max5 for the Cycle 101 safe short-tail band, or "
            "open_terminal_bridge12_max30 for the Cycle 104 strong-bridge "
            "primary-shorter tail band."
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-novelty-status",
        action="append",
        default=[],
        help=(
            "candidate novelty_status passed to replay_read_terminal_support_rejected.py "
            "--novelty-status; may be repeated or comma-separated"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-side",
        action="append",
        default=[],
        help=(
            "candidate side passed to replay_read_terminal_support_rejected.py "
            "--side; may be repeated or comma-separated"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-candidate-id",
        action="append",
        default=[],
        help=(
            "candidate_id passed to replay_read_terminal_support_rejected.py "
            "--candidate-id; may be repeated or comma-separated"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-candidate-filter-tsv",
        help=(
            "candidate allow-list TSV passed to replay_read_terminal_support_rejected.py "
            "--candidate-filter-tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-candidate-filter-from-partial-targets",
        nargs="?",
        const="auto",
        help=(
            "truth-guided benchmark helper: generate a same-run candidate-filter TSV "
            "from partial transcript targets before support-rejected replay; use auto "
            "for mintx.component_read_terminal_support_rejected_replay.partial_target_filter.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-boundary-container-records",
        type=int,
        default=None,
        help=(
            "minimum boundary-container records passed to "
            "replay_read_terminal_support_rejected.py; omit to keep the "
            "calibration replayer default"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-max-trimmed-extension-bases",
        type=int,
        default=None,
        help=(
            "forward --max-trimmed-extension-bases to the support-rejected "
            "replayer; omit to keep the calibration replayer default"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-selected-sides-per-record",
        type=int,
        default=None,
        help=(
            "forward --min-selected-sides-per-record to the support-rejected "
            "replayer; use 2 to require paired prefix/suffix replay evidence"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-source-bridge-support-sum",
        type=int,
        default=None,
        help=(
            "forward --min-source-bridge-support-sum to the support-rejected "
            "replayer"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-source-mean-cov",
        type=float,
        default=None,
        help=(
            "forward --min-source-mean-cov to the support-rejected replayer"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-max-component-introduced-novel-kmers",
        type=int,
        default=None,
        help=(
            "forward --max-component-introduced-novel-kmers to the "
            "support-rejected replayer"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contains-same-component-records",
        type=int,
        default=None,
        help="forward --min-candidate-contains-same-component-records",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-contained-by-same-component-records",
        type=int,
        default=None,
        help="forward --min-candidate-contained-by-same-component-records",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-max-same-component-shared-fraction",
        type=float,
        default=None,
        help="forward --min-candidate-max-same-component-shared-fraction",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-min-candidate-terminal-same-component-shared-fraction",
        type=float,
        default=None,
        help="forward --min-candidate-terminal-same-component-shared-fraction",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-primary-shorter-sequence-added-bases",
        action="store_true",
        help="forward --allow-primary-shorter-sequence-added-bases",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-shorter-sequence-added-bases",
        action="store_true",
        help="forward --allow-shorter-sequence-added-bases",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-max-same-component-shared-fraction",
        type=float,
        default=None,
        help=(
            "forward --same-component-rescue-min-candidate-max-same-component-shared-fraction"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
        type=float,
        default=None,
        help=(
            "forward --same-component-rescue-min-candidate-terminal-same-component-shared-fraction"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-min-source-mean-cov",
        type=float,
        default=None,
        help="forward --same-component-rescue-min-source-mean-cov",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-component-introduced-novel-kmers",
        type=int,
        default=None,
        help="forward --same-component-rescue-max-component-introduced-novel-kmers",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum",
        type=int,
        default=None,
        help=(
            "forward --same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-max-trimmed-extension-bases",
        type=int,
        default=None,
        help="forward --same-component-rescue-max-trimmed-extension-bases",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-max-same-component-shared-path-relation",
        action="append",
        default=[],
        help=(
            "forward --same-component-rescue-require-candidate-max-same-component-shared-path-relation"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
        action="append",
        default=[],
        help=(
            "forward --same-component-rescue-require-candidate-terminal-same-component-shared-path-relation"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-same-component-rescue-append-no-source-subsequence",
        action="store_true",
        help="forward --same-component-rescue-append-no-source-subsequence",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-resolve-record-idx-by-path",
        action="store_true",
        help="forward --resolve-record-idx-by-path",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-source-extension-rows",
        action="store_true",
        help="forward --copy-source-extension-rows",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-rows",
        action="store_true",
        help=(
            "forward --copy-contained-source-rows and keep contained-source "
            "partial-target filter rows for source-copy replay calibration"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend",
        action="store_true",
        help=(
            "extend copied contained-source rows with terminal read-overlap "
            "evidence during support-rejected replay calibration"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-k",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-min-anchor",
        type=int,
        default=35,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-max-overlap",
        type=int,
        default=140,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-min-support",
        type=int,
        default=1,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-min-raw-kmer-count",
        type=int,
        default=2,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-max-add-per-side",
        type=int,
        default=120,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-direction",
        choices=["source-side", "both"],
        default="source-side",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-copy-contained-source-terminal-read-extend-include-revcomp",
        action="store_true",
        help="include reverse-complement reads in contained-source terminal extension",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-non-boundary-source",
        action="store_true",
        help="forward --allow-non-boundary-source to the support-rejected replayer",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-non-exact-boundary",
        action="store_true",
        help="forward --allow-non-exact-boundary to the support-rejected replayer",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-replay-allow-cross-component-boundary",
        action="store_true",
        help="forward --allow-cross-component-boundary to the support-rejected replayer",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch",
        nargs="?",
        const="auto",
        help=(
            "stitch the support-rejected replay FASTA through exact suffix-prefix "
            "overlaps; use auto for "
            "mintx.component_read_terminal_support_rejected_stitch.fa"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-as-assembly",
        action="store_true",
        help="evaluate the stitched support-rejected FASTA as the mintx assembly",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-overlap-bases",
        type=int,
        default=8,
        help="minimum exact overlap for support-rejected replay stitching",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-max-overlap-bases",
        type=int,
        default=0,
        help=(
            "maximum exact overlap for support-rejected replay stitching; "
            "zero disables this ceiling"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-max-added-bases",
        type=int,
        default=0,
        help=(
            "maximum target-only bases added by support-rejected replay stitching; "
            "zero disables this ceiling"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-read-support",
        type=int,
        default=0,
        help="minimum read support for the support-rejected stitch junction",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-anchor",
        type=int,
        default=10,
        help="minimum source/target anchor searched for stitch read support",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-max-junction-anchor",
        type=int,
        default=60,
        help="maximum source/target anchor searched for stitch read support",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-supported-max-anchor",
        type=int,
        default=0,
        help=(
            "minimum largest anchor length with nonzero support for the "
            "support-rejected stitch junction"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-support",
        type=int,
        default=0,
        help="minimum oriented read-pair support for the support-rejected stitch junction",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-junction-pair-supported-max-anchor",
        type=int,
        default=0,
        help=(
            "minimum largest anchor length with nonzero oriented read-pair support "
            "for the support-rejected stitch junction"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-records",
        type=int,
        default=0,
        help=(
            "minimum input records newly contained by the stitch; the target "
            "record counts"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-extra-records",
        type=int,
        default=0,
        help="minimum input records newly contained beyond the stitch target",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-min-consolidated-read-pair-bridge-score",
        type=int,
        default=0,
        help="minimum consolidated-record read/pair bridge score for the stitch",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-candidates",
        nargs="?",
        const="auto",
        help=(
            "write support-rejected stitch accepted/rejected candidate diagnostics; "
            "use auto for mintx.component_read_terminal_support_rejected_stitch.candidates.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-source-context",
        nargs="?",
        const="auto",
        help=(
            "join read-terminal candidate records into stitch diagnostics; use auto "
            "for mintx.component_read_terminal_candidates.records.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-source-extension-copy-sources",
        action="store_true",
        help=(
            "stitch from source_extension_copy_* records when selected replay rows "
            "emitted source-preserving extension copies"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-contained-source-copy-sources",
        action="store_true",
        help=(
            "stitch from contained_source_copy_* records when selected replay rows "
            "emitted contained source copies"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-allow-prefix-stitches",
        action="store_true",
        help="also try target-suffix/source-prefix support-rejected stitches",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-require-overlap-covers-source-extension",
        action="store_true",
        help=(
            "for source-extension-copy stitch sources, require the target overlap "
            "to cover the copied terminal extension"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-stitch-drop-targets",
        action="store_true",
        help="drop stitched target records from the support-rejected stitch FASTA",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-native-replay",
        action="store_true",
        help=(
            "enable MinTx native support-rejected singleton read-terminal replay "
            "for exact same-component boundary containers"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-native-replay-min-extension-bases",
        type=int,
        default=1,
        help="minimum trimmed extension bases for native support-rejected replay",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-support-rejected-native-replay-max-extension-bases",
        type=int,
        default=60,
        help=(
            "maximum trimmed extension bases for native support-rejected replay; "
            "0 disables the ceiling"
        ),
    )
    parser.add_argument("--mintx-component-read-terminal-applied")
    parser.add_argument(
        "--mintx-component-read-terminal-applied-summary",
        nargs="?",
        const="auto",
        help=(
            "write a summarized TSV bundle from the read-terminal applied TSV; "
            "use auto for mintx.component_read_terminal_applied.summary.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-applied-summary-guard",
        choices=[
            "any",
            "non-internal-variant",
            "terminal-extension",
            "terminal-overlap",
            "terminal-extension-or-overlap",
        ],
        default="terminal-extension-or-overlap",
        help="guard row copied from the applied guard summary into compare summary.tsv",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-applied-summary-replacement-signal",
        choices=READ_TERMINAL_APPLIED_REPLACEMENT_SIGNALS,
        default="all_final",
        help=(
            "replacement/equivalence signal row copied from the applied replacement "
            "summary into compare summary.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary",
        nargs="?",
        const="auto",
        help=(
            "probe read-terminal applied rows against same-component mate records "
            "and write a candidate-vs-source truth summary; use auto for "
            "mintx.component_read_terminal_mate_union.summary.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-preset",
        choices=["off", "one-ended-full-chase", "one-ended-full-chase-additive"],
        default="off",
        help=(
            "apply a bundled read-terminal mate-union probe/replay setting; "
            "one-ended-full-chase enables guarded mate-union rescue replay for "
            "partial-to-full benchmark cycles, while the additive variant avoids "
            "restitch/pruning steps that can reduce partial coverage"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-min-overlap",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-alignment-mode",
        choices=["terminal", "offset", "anchor"],
        default="terminal",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-component-mate-scan",
        choices=["none", "terminal_path", "one_ended_terminal", "any_shared", "all"],
        default="none",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-mate-kind",
        action="append",
        default=[],
        choices=[
            "all",
            "source_max_shared",
            "sequence_after_max_shared",
            "sequence_after_terminal_shared",
            "extension_shared",
        ],
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-require-path-relation",
        choices=[
            "any",
            "mate_extends_source",
            "source_extends_mate",
            "terminal_extension",
            "terminal_overlap",
            "terminal_extension_or_overlap",
            "non_internal_variant",
        ],
        default="terminal_extension_or_overlap",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-fasta-include-contained",
        action="store_true",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-require-recommendation",
        action="store_true",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay",
        nargs="?",
        const="auto",
        help=(
            "materialize guarded read-terminal mate-union rescue rows as a replay "
            "FASTA; use auto for mintx.component_read_terminal_mate_union_rescue_replay.fa"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-select",
        choices=["one-ended-branch-risk-rescue", "all-union-candidates"],
        default="one-ended-branch-risk-rescue",
        help="mate-union record selector passed to the rescue materializer",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-base-assembly",
        choices=["final", "primary-output", "component-paths"],
        default="final",
        help=(
            "assembly FASTA used as the mate-union rescue replay base; final "
            "uses the assembly selected for tool evaluation, primary-output "
            "uses mintx.fa, and component-paths uses mintx.component_paths.fa"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "use the mate-union rescue replay FASTA as the evaluated assembly "
            "when guarded materialization appends at least one record"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-gate",
        choices=["materialized", "eval-safe"],
        default="materialized",
        help=(
            "promotion gate for --mintx-component-read-terminal-mate-union-rescue-replay-as-assembly; "
            "eval-safe requires truth evaluation to preserve precision, "
            "uncontained/chimeric counts, and partial/full recovery metrics"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-min-full-plus-delta",
        type=float,
        default=0.0,
        help="minimum replay minus baseline full_interval_or_truth_contained_recall delta for eval-safe promotion",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-min-partial-or-full-delta",
        type=float,
        default=0.0,
        help="minimum replay minus baseline partial_or_full_transcript_recall delta for eval-safe promotion",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-min-mean-coverage-delta",
        type=float,
        default=0.0,
        help="minimum replay minus baseline mean_transcript_coverage delta for eval-safe promotion",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-min-kmer-recall-delta",
        type=float,
        default=0.0,
        help="minimum replay minus baseline kmer_recall delta for eval-safe promotion",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-max-precision-loss",
        type=float,
        default=0.0,
        help="maximum allowed baseline minus replay kmer_precision loss for eval-safe promotion",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-max-uncontained-increase",
        type=float,
        default=0.0,
        help="maximum allowed replay minus baseline uncontained_contigs increase for eval-safe promotion",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-max-uncontained-increase-per-full-plus-delta",
        type=float,
        default=0.0,
        help=(
            "maximum allowed uncontained_contigs increase divided by "
            "full+contained recall gain; zero disables"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-max-path-chimeric-rate-increase",
        type=float,
        default=0.0,
        help="maximum allowed replay minus baseline path_chimeric_rate increase for eval-safe promotion",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-as-assembly-max-path-chimeric-rate-increase-per-full-plus-delta",
        type=float,
        default=0.0,
        help=(
            "maximum allowed path_chimeric_rate increase divided by "
            "full+contained recall gain; zero disables"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-require-recommendation",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="fail rescue materialization when the mate-union recommendation has no recommended row",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-allow-exact-duplicates",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="append candidates even when their sequence is already present in the assembly",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "append long exact-overlap stitches between input assembly records "
            "before materializing mate-union rescue candidates"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-records-min-overlap",
        type=int,
        default=100,
        help="minimum exact overlap for stitched input assembly records",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "also use guarded read-terminal candidate records as extra "
            "input-assembly exact-overlap stitch targets"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-status",
        action="append",
        default=[],
        help=(
            "read-terminal candidate status retained for guarded "
            "input-assembly stitching; defaults to accepted"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-overlap",
        type=int,
        default=100,
        help="minimum exact overlap for guarded read-terminal input stitches",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
        type=float,
        default=9.0,
        help=(
            "read-terminal stitch candidate source_mean_cov floor; set below 0 "
            "to disable this support arm"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
        type=float,
        default=1.0,
        help=(
            "read-terminal stitch candidate source_bridge_support_sum floor; "
            "set below 0 to disable this support arm"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "after mate-union rescue materialization, append exact-overlap "
            "stitches between appended rescue candidates"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-min-overlap",
        type=int,
        default=25,
        help="minimum exact overlap for stitched appended mate-union rescue candidates",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "after appended-candidate stitching, append exact-overlap stitches "
            "between replay-derived mate-union candidates and assembly records"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-assembly-records-min-overlap",
        type=int,
        default=25,
        help="minimum exact overlap for stitched mate-union candidates against assembly records",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-stitch-appended-candidates-with-component-path-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "when stitching replay-derived mate-union candidates to assembly "
            "records, also consider mintx.component_paths.fa records as stitch "
            "targets without copying them into the replay output"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-extra-component-records",
        type=float,
        default=1.0,
        help=(
            "minimum extra same-component records a mate-union candidate must "
            "contain before it can be materialized"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-component-records",
        type=float,
        help=(
            "minimum total same-component records a mate-union candidate must "
            "contain before materialization; use 2 to require source+mate "
            "consolidation without requiring an additional third partial"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-min-candidate-contains-extra-anchor-score",
        type=float,
        help=(
            "minimum extra same-component anchor score a mate-union candidate "
            "must carry before materialization"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-output-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "after mate-union replay stitching, extend output record termini "
            "with unique read k-mer predecessors/successors"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-k",
        type=int,
        default=DEFAULT_TERMINAL_KMER_EXTEND_K,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-min-count",
        type=int,
        default=2,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-max-add-per-side",
        type=int,
        default=DEFAULT_TERMINAL_KMER_EXTEND_MAX_ADD_PER_SIDE,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-reject-fallback-max-add-per-side",
        type=int,
        default=0,
        help=(
            "retry rejected terminal-kmer extensions with this smaller max-add "
            "cap before giving up"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-reject-high-overlap-fraction",
        type=float,
        default=0.0,
        help="reject terminal-kmer extensions that mostly duplicate another output record",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-reject-high-overlap-min-bases",
        type=int,
        default=0,
        help="minimum contiguous overlap for high-overlap terminal extension rejection",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-min-record-bases",
        type=int,
        default=None,
        help="minimum replay record length eligible for terminal-kmer extension",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-min-total-add-bases",
        type=int,
        default=None,
        help=(
            "minimum total prefix+suffix bases added before a terminal-kmer "
            "extension is emitted"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-reject-new-contained-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "reject terminal-kmer extensions that newly contain another replay "
            "output record"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-append",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "append terminal-kmer-extended records while retaining their source "
            "records"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-extend-require-both-sides",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "emit terminal-kmer-extended records only when both prefix and "
            "suffix bases are added"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "after terminal k-mer extension, append exact-overlap stitches "
            "between replay output records"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-min-overlap",
        type=int,
        default=50,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-extend-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "after terminal k-mer restitching, extend the newly restitched "
            "records again with unique read k-mers"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-terminal-kmer-restitch-extend-max-add-per-side",
        type=int,
        default=DEFAULT_TERMINAL_KMER_RESTITCH_EXTEND_MAX_ADD_PER_SIDE,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-contained-output-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "drop replay output records exactly contained in another output "
            "record after all materialization, stitching, and terminal "
            "extension steps"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-terminal-kmer-contained-output-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "drop replay output records exactly contained in a terminal-kmer "
            "extension record"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-path-overlap-alternative-output-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "drop replay output records with a reciprocal unitig-path overlap "
            "alternative that is sufficiently stronger or longer"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-tail-alternative-output-records",
        action=argparse.BooleanOptionalAction,
        default=None,
        help=(
            "drop selected read-terminal/source-sink tail alternatives with a "
            "supported longer or paired tail record"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-contained-output-records-min-bases",
        type=int,
        default=None,
        help=(
            "minimum replay output record length eligible for contained-output "
            "dropping"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-near-duplicate-output-records-max-diffs",
        type=int,
        default=None,
        help=(
            "drop same-length replay output near-duplicates whose Hamming "
            "distance to an earlier retained record is at most this value"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-near-duplicate-output-records-min-bases",
        type=int,
        default=None,
        help="minimum record length eligible for replay near-duplicate dropping",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-contained-rich-replay-records-min-contained-fraction",
        type=float,
        default=None,
        help=(
            "drop replay-derived output records that mostly contain a shorter "
            "retained output record"
        ),
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-rescue-replay-drop-contained-rich-replay-records-min-bases",
        type=int,
        default=None,
        help="minimum replay-derived record length eligible for contained-rich dropping",
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-evaluated",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-truth",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-component-records",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-component-records",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-candidate-contains-extra-anchor-score",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-terminal-path-terminal-gap-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-candidate-truth-supported",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-terminal-gap-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-coverage-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-extra-one-ended-path-same-truth-hit",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-one-ended-branch-risk-rescue-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-one-ended-branch-risk-rescue-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-truth-class-improved",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-terminal-gap-improved",
        type=float,
        default=1.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-min-coverage-delta-median",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-candidate-truth-uncontained",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-terminal-path-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-candidate-truth-uncontained",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-coverage-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-changed-truth-hit",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-rows",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-extra-one-ended-path-branch-risk-divergence-units",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-truth-class-worsened",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-coverage-worsened",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-one-ended-branch-risk-rescue-divergence-units",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-truth-class-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-terminal-gap-worsened",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-candidate-truth-uncontained",
        type=float,
    )
    parser.add_argument(
        "--mintx-component-read-terminal-mate-union-summary-max-candidate-uncontained-novel",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-output-mode",
        choices=["ranked", "read-kmer-cover"],
        default="ranked",
    )
    parser.add_argument("--mintx-component-max-output-bases", type=int, default=0)
    parser.add_argument("--mintx-component-read-kmer-weight-cap", type=int, default=20)
    parser.add_argument("--mintx-component-read-kmer-cover-candidate-limit", type=int, default=0)
    parser.add_argument("--mintx-component-read-kmer-cover-record-penalty", type=int, default=0)
    parser.add_argument(
        "--mintx-component-read-kmer-cover-repeat-component-penalty-fraction",
        type=float,
        default=1.0,
    )
    parser.add_argument("--mintx-component-read-kmer-cover-total-weight", type=float, default=0.0)
    parser.add_argument(
        "--mintx-component-read-kmer-cover-replacement-weight", type=float, default=0.0
    )
    parser.add_argument(
        "--mintx-component-read-kmer-cover-external-pair-bonus-weight",
        type=float,
        default=0.0,
    )
    parser.add_argument("--mintx-component-min-novel-kmer-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-component-prune-low-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-component-prune-high-fit-residual-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-component-prune-fit-soft-only", action="store_true")
    parser.add_argument(
        "--mintx-component-prune-exact-delete-preset",
        choices=["none", "guarded-isolated"],
        default="none",
    )
    parser.add_argument("--mintx-component-prune-exact-delete-min-deleted-bases", type=int, default=0)
    parser.add_argument("--mintx-component-prune-exact-delete-max-source-targets", type=int, default=0)
    parser.add_argument(
        "--mintx-component-prune-exact-delete-max-abundance-fraction-ratio",
        type=float,
        default=0.0,
    )
    parser.add_argument("--mintx-component-prune-exact-delete-max-target-unique-kmers", type=int, default=0)
    parser.add_argument("--mintx-component-prune-exact-delete-soft-normal-only", action="store_true")
    parser.add_argument(
        "--mintx-component-compact-preset",
        choices=["manual", "d001237-density"],
        default="manual",
    )
    parser.add_argument("--mintx-component-prune-short-single-max-edges", type=int, default=4)
    parser.add_argument("--mintx-component-prune-short-single-max-bases", type=int, default=0)
    parser.add_argument("--mintx-component-prune-short-low-bridge-max-bases", type=int, default=0)
    parser.add_argument(
        "--mintx-component-prune-short-low-bridge-max-bridge-support-sum",
        type=int,
        default=0,
    )
    parser.add_argument("--mintx-component-prune-weak-single-max-len-fraction", type=float, default=0.0)
    parser.add_argument(
        "--mintx-component-prune-weak-single-min-adj-pair-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-prune-delete-patch-min-bridge-cov-ratio",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-prune-graph-delete-min-bridge-cov-ratio",
        type=float,
        default=0.0,
    )
    parser.add_argument("--mintx-component-prune-short-relative-max-len-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-component-prune-short-relative-min-longer-paths", type=int, default=0)
    parser.add_argument("--mintx-component-prune-short-relative-max-bridge-cov-ratio", type=float, default=0.0)
    parser.add_argument("--mintx-component-junction-stitch", action="store_true")
    parser.add_argument("--mintx-component-junction-stitch-overlap-bases", type=int, default=16)
    parser.add_argument("--mintx-component-junction-delete-min-anchor-bases", type=int, default=80)
    parser.add_argument("--mintx-component-junction-delete-min-bases", type=int, default=40)
    parser.add_argument("--mintx-component-junction-delete-max-bases", type=int, default=360)
    parser.add_argument("--mintx-component-junction-delete-max-patches", type=int, default=8)
    parser.add_argument("--mintx-component-graph-delete-min-novel-kmers", type=int, default=20)
    parser.add_argument("--mintx-component-graph-delete-min-bases", type=int, default=40)
    parser.add_argument("--mintx-component-graph-delete-max-bases", type=int, default=360)
    parser.add_argument("--mintx-component-graph-delete-max-patches", type=int, default=8)
    parser.add_argument("--mintx-component-graph-delete-allow-recycled", action="store_true")
    parser.add_argument("--mintx-component-graph-delete-recycled-min-anchor-parts", type=int, default=2)
    parser.add_argument("--mintx-component-graph-delete-recycled-emit-min-anchor-parts", type=int, default=2)
    parser.add_argument("--mintx-component-record-delete-min-source-novel-kmers", type=int, default=20)
    parser.add_argument("--mintx-component-record-delete-min-bases", type=int, default=40)
    parser.add_argument("--mintx-component-record-delete-max-bases", type=int, default=360)
    parser.add_argument("--mintx-component-record-delete-max-patches", type=int, default=0)
    parser.add_argument("--mintx-component-record-delete-allow-plain-source", action="store_true")
    parser.add_argument("--mintx-component-reciprocal-chain-min-overlap-bases", type=int, default=0)
    parser.add_argument("--mintx-component-reciprocal-chain-min-prefix-bases", type=int, default=200)
    parser.add_argument("--mintx-component-reciprocal-chain-min-suffix-bases", type=int, default=120)
    parser.add_argument("--mintx-component-reciprocal-chain-min-discard-bases", type=int, default=80)
    parser.add_argument("--mintx-component-reciprocal-chain-max-patches", type=int, default=0)
    parser.add_argument("--mintx-component-singleton-chain-min-length", type=int, default=0)
    parser.add_argument("--mintx-component-singleton-chain-min-bridge-support-sum", type=int, default=0)
    parser.add_argument("--mintx-component-singleton-chain-max-patches", type=int, default=0)
    parser.add_argument("--mintx-component-boundary-join-max-patches", type=int, default=0)
    parser.add_argument(
        "--mintx-component-boundary-join-stage",
        choices=("final", "pre-containment"),
        default="final",
    )
    parser.add_argument("--mintx-component-boundary-join-min-prefix-bases", type=int, default=200)
    parser.add_argument("--mintx-component-boundary-join-min-suffix-bases", type=int, default=120)
    parser.add_argument("--mintx-component-boundary-join-min-output-bases", type=int, default=500)
    parser.add_argument("--mintx-component-boundary-join-max-output-bases", type=int, default=1800)
    parser.add_argument("--mintx-component-boundary-join-max-exact-overlap", type=int, default=80)
    parser.add_argument("--mintx-component-boundary-join-max-join-novel-kmers", type=int, default=0)
    parser.add_argument("--mintx-component-boundary-join-min-local-fit-improvement", type=float, default=0.10)
    parser.add_argument("--mintx-component-boundary-join-min-local-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-component-boundary-join-min-pair-consistency-fraction", type=float, default=1.20)
    parser.add_argument("--mintx-component-boundary-join-min-long-pair-fraction", type=float, default=2.0)
    parser.add_argument("--mintx-component-boundary-join-max-long-pair-fraction", type=float, default=100.0)
    parser.add_argument("--mintx-component-boundary-join-min-cross-pair-support-max", type=int, default=100)
    parser.add_argument("--mintx-component-boundary-join-max-candidates-per-pair", type=int, default=32)
    parser.add_argument("--mintx-component-boundary-join-max-candidates-per-component", type=int, default=100)
    parser.add_argument("--mintx-component-boundary-join-max-selected-per-component", type=int, default=2)
    parser.add_argument("--mintx-component-boundary-join-diagnostics", action="store_true")
    parser.add_argument("--mintx-component-boundary-join-candidates")
    parser.add_argument(
        "--mintx-component-boundary-join-candidate-sweep",
        nargs="?",
        const="auto",
        help=(
            "write an abundance-threshold sweep TSV from the boundary-join candidate FASTA; "
            "use auto for mintx.component_boundary_join_candidate_sweep.tsv"
        ),
    )
    parser.add_argument(
        "--mintx-component-boundary-join-candidate-sweep-thresholds",
        default="0,0.01,0.05,0.1,0.2,0.5,1",
        help="comma-separated abundance_fraction thresholds for the boundary-join candidate sweep",
    )
    parser.add_argument(
        "--mintx-component-boundary-join-candidate-sweep-observed",
        action="store_true",
        help="include every observed abundance_fraction value in the boundary-join candidate sweep",
    )
    parser.add_argument("--mintx-component-boundary-join-rescue-min-bridge-support-sum", type=int, default=0)
    parser.add_argument("--mintx-component-boundary-join-rescue-min-score", type=float, default=0.0)
    parser.add_argument("--mintx-component-boundary-join-rescue-min-local-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-component-boundary-join-rescue-max-min-bridge-support", type=int, default=1)
    parser.add_argument("--mintx-component-boundary-join-rescue-allow-graph-fill-free", action="store_true")
    parser.add_argument(
        "--mintx-component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument(
        "--mintx-component-boundary-join-rescue-max-effect-min-end-fraction",
        type=float,
        default=0.0,
    )
    parser.add_argument("--mintx-component-internal-merge-min-overlap-bases", type=int, default=0)
    parser.add_argument("--mintx-component-internal-merge-max-overlap-bases", type=int, default=160)
    parser.add_argument("--mintx-component-internal-merge-min-added-bases", type=int, default=100)
    parser.add_argument("--mintx-component-internal-merge-max-patches", type=int, default=8)
    parser.add_argument("--mintx-component-prefix-graft-min-anchor-bases", type=int, default=80)
    parser.add_argument("--mintx-component-prefix-graft-min-added-bases", type=int, default=80)
    parser.add_argument("--mintx-component-prefix-graft-max-patches", type=int, default=8)
    parser.add_argument("--mintx-component-suffix-graft-min-anchor-bases", type=int, default=80)
    parser.add_argument("--mintx-component-suffix-graft-min-added-bases", type=int, default=80)
    parser.add_argument("--mintx-component-suffix-graft-max-patches", type=int, default=8)
    parser.add_argument("--mintx-component-bubble-merge-min-anchor-bases", type=int, default=80)
    parser.add_argument("--mintx-component-bubble-merge-min-gap-bases", type=int, default=40)
    parser.add_argument("--mintx-component-bubble-merge-max-gap-bases", type=int, default=360)
    parser.add_argument("--mintx-component-bubble-merge-min-novel-kmers", type=int, default=20)
    parser.add_argument("--mintx-component-bubble-merge-max-patches", type=int, default=8)
    parser.add_argument("--mintx-component-terminal-extend-edges", type=int, default=2)
    parser.add_argument("--mintx-component-crossover-paths-per-component", type=int, default=8)
    parser.add_argument("--mintx-component-crossover-min-length-fraction", type=float, default=0.55)
    parser.add_argument("--mintx-component-crossover-connector-edges", type=int, default=2)
    parser.add_argument("--mintx-component-crossover-connector-min-support", type=int, default=5)
    parser.add_argument("--mintx-component-min-residual-coverage-fraction", type=float, default=0.0)
    parser.add_argument("--mintx-component-min-fit-abundance-fraction", type=float, default=0.0)
    parser.add_argument("--k", type=int, default=25)
    parser.add_argument("--min-count", type=int, default=4)
    parser.add_argument("--min-len", type=int, default=200)
    args = parser.parse_args()
    args._explicit_cli_args = explicit_cli_dests(parser, sys.argv[1:])
    apply_mintx_mate_union_preset(args)

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    rows = []
    selected_tools = parse_tool_selection(args.tools)
    threads = max(1, args.threads)
    repeats = max(1, args.repeats)

    repeat_ids = [1] if args.check_tools_only else list(range(1, repeats + 1))
    for repeat_id in repeat_ids:
        run_dir = outdir if repeats == 1 or args.check_tools_only else outdir / f"rep{repeat_id}"
        run_dir.mkdir(parents=True, exist_ok=True)
        tools = [tool for tool in build_tools(args, run_dir, threads) if tool[0] in selected_tools]

        for name, exe, version_cmd, cmd in tools:
            version = probe_version(exe, version_cmd)
            if not exe:
                rows.append(
                    {
                        "tool": name,
                        "replicate": repeat_id,
                        "status": "missing",
                        "executable": "",
                        "version_status": version["status"],
                        "version": version["version"],
                        "version_command": " ".join(version_cmd),
                        "seconds": "",
                        "peak_rss_bytes": "",
                        "returncode": "",
                        "assembly": "",
                        "eval_status": "",
                        "command": " ".join(cmd),
                    }
                )
                continue
            if args.check_tools_only:
                rows.append(
                    {
                        "tool": name,
                        "replicate": repeat_id,
                        "status": "available",
                        "executable": exe,
                        "version_status": version["status"],
                        "version": version["version"],
                        "version_command": " ".join(version_cmd),
                        "seconds": "",
                        "peak_rss_bytes": "",
                        "returncode": "",
                        "assembly": "",
                        "eval_status": "",
                        "command": " ".join(cmd),
                    }
                )
                continue
            result = run_command(name, cmd, run_dir)
            row = {
                "tool": name,
                "replicate": repeat_id,
                "status": "ok" if result.returncode == 0 else "failed",
                "executable": exe,
                "version_status": version["status"],
                "version": version["version"],
                "version_command": " ".join(version_cmd),
                "seconds": f"{result.seconds:.3f}",
                "peak_rss_bytes": result.peak_rss_bytes or "",
                "returncode": result.returncode,
                "assembly": "",
                "eval_status": "",
                "remap_status": "",
                "command": " ".join(cmd),
            }
            row.update(tool_output_stats(name, run_dir))
            if name in MINTX_DIRECT_TOOLS or name in {
                "mintx_adaptive",
                "mintx_multik",
                "mintx_multimin",
                "mintx_readext",
            }:
                report_name = f"{name}.report.tsv"
                row.update(prefix_keys(read_metric_tsv(run_dir / report_name), "report_"))
            if result.returncode == 0:
                source_sink_result: dict[str, str] = {}
                candidate_summary: dict[str, str] = {}
                if name == "mintx":
                    row.update(run_boundary_join_candidate_sweep(args, run_dir))
                    source_sink_result = run_source_sink_candidate_eval(args, run_dir)
                    row.update(source_sink_result)
                assembly = find_assembly_output(name, run_dir, args)
                component_per_record_path = None
                if name == "mintx":
                    replay_result = run_source_sink_terminal_tail_replay(
                        args,
                        run_dir,
                        assembly,
                        source_sink_result,
                    )
                    assembly_override = replay_result.pop("_assembly_override", "")
                    row.update(replay_result)
                    if assembly_override:
                        assembly = Path(assembly_override)
                if name in MINTX_DIRECT_TOOLS:
                    candidate_summary = run_read_terminal_candidate_summary(
                        args,
                        run_dir,
                        name,
                    )
                    row.update(candidate_summary)
                if name == "mintx":
                    row.update(
                        run_swissprot_read_terminal_candidate_annotation(
                            args,
                            run_dir,
                            assembly,
                            candidate_summary,
                        )
                    )
                    swissprot_calibration = run_swissprot_candidate_summary_calibration(
                        args,
                        run_dir,
                        row,
                    )
                    row.update(swissprot_calibration)
                    replay_result = run_read_terminal_support_rejected_replay(
                        args,
                        run_dir,
                        assembly,
                        candidate_summary,
                    )
                    assembly_override = replay_result.pop("_assembly_override", "")
                    row.update(replay_result)
                    if assembly_override:
                        assembly = Path(assembly_override)
                    stitch_result = run_read_terminal_support_rejected_stitch(
                        args,
                        run_dir,
                        replay_result,
                        candidate_summary,
                    )
                    assembly_override = stitch_result.pop("_assembly_override", "")
                    row.update(stitch_result)
                    if assembly_override:
                        assembly = Path(assembly_override)
                    swissprot_replay_result = run_swissprot_candidate_replay(
                        args,
                        run_dir,
                        assembly,
                        row,
                        swissprot_calibration,
                    )
                    assembly_override = swissprot_replay_result.pop(
                        "_assembly_override",
                        "",
                    )
                    row.update(swissprot_replay_result)
                    if assembly_override:
                        assembly = Path(assembly_override)
                if assembly is not None:
                    row["assembly"] = str(assembly)
                    row.update(assembly_stats(assembly))
                if args.read_remap or mintx_profile_requests_read_remap(name):
                    if assembly is None:
                        row["remap_status"] = "missing_assembly"
                    else:
                        row.update(
                            run_read_remap(
                                name,
                                assembly,
                                args,
                                run_dir,
                                threads,
                            )
                        )
                if args.truth:
                    eval_result, _, record_details_path = run_tool_truth_eval(
                        args,
                        name,
                        run_dir,
                        assembly,
                    )
                    row.update(eval_result)
                    row.update(run_gene_isoform_call_eval(args, name, run_dir, assembly))
                    if record_details_path is not None and record_details_path.exists():
                        component_per_record_path = record_details_path
                if name in MINTX_DIRECT_TOOLS:
                    applied_summary = run_read_terminal_applied_summary(
                        args,
                        run_dir,
                        component_per_record_path,
                        name,
                    )
                    row.update(applied_summary)
                    mate_union_summary = run_read_terminal_mate_union_summary(
                        args,
                        run_dir,
                        applied_summary,
                        name,
                    )
                    row.update(mate_union_summary)
                    mate_union_replay = run_read_terminal_mate_union_rescue_replay(
                        args,
                        run_dir,
                        assembly,
                        mate_union_summary,
                        candidate_summary,
                        row,
                        name,
                    )
                    assembly_override = mate_union_replay.pop("_assembly_override", "")
                    row.update(mate_union_replay)
                    if assembly_override:
                        assembly = Path(assembly_override)
                        row["assembly"] = str(assembly)
                        row.update(assembly_stats(assembly))
                        if args.read_remap or mintx_profile_requests_read_remap(name):
                            row.update(
                                run_read_remap(
                                    name,
                                    assembly,
                                    args,
                                    run_dir,
                                    threads,
                                )
                            )
                        if args.truth:
                            eval_result, _, _ = run_tool_truth_eval(
                                args,
                                name,
                                run_dir,
                                assembly,
                            )
                            row.update(eval_result)
                            row.update(run_gene_isoform_call_eval(args, name, run_dir, assembly))
            row.update(assembly_efficiency_stats(row))
            rows.append(row)

    write_summary(outdir / "summary.tsv", rows)
    if not args.check_tools_only and repeats > 1:
        write_aggregate_summary(outdir / "summary.aggregate.tsv", rows)

    print(outdir / "summary.tsv")
    return 0


def mintx_component_preset_for_tool(args: argparse.Namespace, tool: str) -> str:
    if tool == "mintx_unitigs":
        # Unitig output never consumes component-path tuning. Keeping the
        # product component preset here would still mutate graph-level
        # min-count/min-length values, so use the neutral preset for a matched
        # primary-output-mode ablation.
        return "default"
    requested = getattr(args, "mintx_component_preset", "default")
    if requested != "default":
        return requested
    if tool == "mintx_isoform_clean":
        return "default"
    if tool == "mintx_precise":
        return MINTX_PRECISE_COMPONENT_PRESET
    return MINTX_DEFAULT_COMPONENT_PRESET


def mintx_primary_output_mode_for_tool(
    args: argparse.Namespace, tool: str
) -> str:
    if tool == "mintx_unitigs":
        return "unitigs"
    return getattr(args, "mintx_primary_output_mode", "continuous-full")


def apply_mintx_mate_union_preset(args: argparse.Namespace) -> None:
    preset = getattr(args, "mintx_component_read_terminal_mate_union_preset", "off")
    if preset in ("", "off", None):
        return
    if preset not in {"one-ended-full-chase", "one-ended-full-chase-additive"}:
        raise ValueError(f"unknown mate-union preset: {preset}")
    additive = preset == "one-ended-full-chase-additive"

    set_default_arg(args, "mintx_component_read_terminal_applied_summary", "auto")
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary", "auto")
    set_default_arg(args, "mintx_component_read_terminal_mate_union_min_overlap", 12)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_alignment_mode", "anchor")
    set_default_arg(
        args,
        "mintx_component_read_terminal_mate_union_component_mate_scan",
        "one_ended_terminal",
    )
    append_default_values(
        args,
        "mintx_component_read_terminal_mate_union_mate_kind",
        ["sequence_after_max_shared", "extension_shared"],
    )
    set_default_arg(
        args,
        "mintx_component_read_terminal_mate_union_require_path_relation",
        "terminal_extension_or_overlap",
    )
    set_default_arg(args, "mintx_component_read_terminal_mate_union_fasta_include_contained", True)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_require_recommendation", False)

    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_candidate_truth_evaluated", 2.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_candidate_truth_supported", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_truth", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_component_records", 2.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_extra_component_records", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_extra_anchor_score", 50.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_candidate_truth_supported", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_truth_class_improved", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_terminal_gap_improved", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_coverage_improved", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_same_truth_hit", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_truth_class_improved", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_terminal_gap_improved", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_min_coverage_delta_median", 0.01)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_truth_class_worsened", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_terminal_gap_worsened", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_candidate_truth_uncontained", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_candidate_truth_uncontained", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_truth_class_worsened", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_terminal_gap_worsened", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_coverage_worsened", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_changed_truth_hit", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_branch_risk_rows", 0.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_branch_risk_divergence_units", 6.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_summary_max_candidate_uncontained_novel", 0.0)

    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay", "auto")
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_require_recommendation",
        False,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly",
        True,
    )
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_gate", "eval-safe")
    if additive:
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_precision_loss",
            0.0005,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_mean_coverage_delta",
            -0.001,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase",
            6.0,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase_per_full_plus_delta",
            300.0,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase",
            0.04,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase_per_full_plus_delta",
            2.0,
        )
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_component_records", 2.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_extra_component_records", 1.0)
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_extra_anchor_score", 50.0)
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records",
        not additive,
    )
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records_min_overlap", 80)
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates",
        True,
    )
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_min_overlap", 25)
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records",
        not additive,
    )
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records_min_overlap", 25)
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_component_path_records",
        not additive,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records",
        True,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_new_contained_records",
        True,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_append",
        additive,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_require_both_sides",
        additive,
    )
    if (
        getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_total_add_bases",
            None,
        )
        is None
    ):
        args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_total_add_bases = (
            100 if additive else 0
        )
    set_default_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side",
        90 if additive else 60,
    )
    set_default_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_fallback_max_add_per_side",
        60 if additive else 0,
    )
    set_default_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_fraction",
        0.90 if additive else 0.0,
    )
    set_default_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_min_bases",
        1000 if additive else 0,
    )
    if (
        getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_record_bases",
            None,
        )
        is None
    ):
        args.mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_record_bases = (
            200
        )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records",
        False,
    )
    set_default_arg(args, "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_min_overlap", 50)
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records",
        not additive,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_terminal_kmer_contained_output_records",
        additive,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_path_overlap_alternative_output_records",
        additive,
    )
    set_default_bool_arg(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_tail_alternative_output_records",
        additive,
    )
    if not additive:
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records_min_bases",
            1200,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_near_duplicate_output_records_max_diffs",
            2,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_near_duplicate_output_records_min_bases",
            1200,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_rich_replay_records_min_contained_fraction",
            0.8,
        )
        set_default_arg(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_rich_replay_records_min_bases",
            900,
        )


def explicit_cli_dests(parser: argparse.ArgumentParser, argv: list[str]) -> set[str]:
    option_to_dest: dict[str, str] = {}
    for action in parser._actions:
        for option in action.option_strings:
            option_to_dest[option] = action.dest
    explicit: set[str] = set()
    for token in argv:
        if not token.startswith("-") or token == "-":
            continue
        option = token.split("=", 1)[0]
        dest = option_to_dest.get(option)
        if dest:
            explicit.add(dest)
    return explicit


def set_default_arg(args: argparse.Namespace, name: str, value: object) -> None:
    if name in getattr(args, "_explicit_cli_args", set()):
        return
    setattr(args, name, value)


def set_default_bool_arg(args: argparse.Namespace, name: str, value: bool) -> None:
    if getattr(args, name, None) is None:
        setattr(args, name, value)


def append_default_values(
    args: argparse.Namespace,
    name: str,
    values: list[str],
) -> None:
    current = list(getattr(args, name, []) or [])
    for value in values:
        if value not in current:
            current.append(value)
    setattr(args, name, current)


def mintx_profile_swissprot_guide(tool: str) -> str | None:
    return MINTX_PROFILE_SWISSPROT_GUIDES.get(tool)


def mintx_profile_read_remap_method(args: argparse.Namespace, tool: str) -> str:
    return MINTX_PROFILE_REMAP_METHODS.get(
        tool,
        getattr(args, "read_remap_method", "bowtie2"),
    )


def mintx_profile_requests_read_remap(tool: str) -> bool:
    return tool in MINTX_PROFILE_REMAP_METHODS


def mintx_args_with_swissprot_guide(
    args: argparse.Namespace,
    guide: str,
) -> argparse.Namespace:
    profile_args = argparse.Namespace(**vars(args))
    profile_args.mintx_swissprot_guide = guide
    return profile_args


def mintx_profile_variant_command(
    args: argparse.Namespace,
    cmd: list[str],
    outdir: Path,
    target_stem: str,
) -> list[str]:
    variant = mintx_variant_command(
        cmd,
        outdir,
        "mintx",
        target_stem,
        mintx_component_preset_for_tool(args, target_stem),
        mintx_primary_output_mode_for_tool(args, target_stem),
    )
    guide = mintx_profile_swissprot_guide(target_stem)
    if guide is None:
        return variant

    if "--swissprot-guide" in variant:
        variant[variant.index("--swissprot-guide") + 1] = guide
        return variant

    profile_args = mintx_args_with_swissprot_guide(args, guide)
    variant.extend(mintx_swissprot_args(profile_args, outdir, target_stem))
    return variant


def mintx_variant_command(
    cmd: list[str],
    outdir: Path,
    source_stem: str,
    target_stem: str,
    component_preset: str,
    primary_output_mode: str,
) -> list[str]:
    source_prefix = str(outdir / source_stem)
    target_prefix = str(outdir / target_stem)
    variant = [
        target_prefix + token[len(source_prefix) :]
        if token.startswith(source_prefix)
        else token
        for token in cmd
    ]
    try:
        preset_index = variant.index("--component-preset") + 1
    except ValueError:
        variant.extend(["--component-preset", component_preset])
    else:
        variant[preset_index] = component_preset
    try:
        output_mode_index = variant.index("--primary-output-mode") + 1
    except ValueError:
        variant.extend(["--primary-output-mode", primary_output_mode])
    else:
        variant[output_mode_index] = primary_output_mode
    return variant


def build_tools(args: argparse.Namespace, outdir: Path, threads: int):
    rnabloom_exe = shutil.which("rnabloom") or shutil.which("RNA-Bloom")
    rnabloom_cmd = [rnabloom_exe or "rnabloom"]
    if args.right:
        rnabloom_cmd += ["-left", args.left, "-right", args.right, "-revcomp-right"]
    else:
        rnabloom_cmd += ["-sef", args.left]
    rnabloom_cmd += ["-t", str(threads), "-outdir", str(outdir / "rnabloom")]
    translig_exe = resolve_executable(args.translig_bin)
    translig_cmd = build_translig_command(args, outdir, translig_exe or args.translig_bin)

    mintx_exe = resolve_executable(args.mintx_bin)
    mintx_version_cmd = [args.mintx_bin, "--version"]
    mintx_cmd = [
                args.mintx_bin,
                "assemble",
                "-1",
                args.left,
                *([] if not args.right else ["-2", args.right]),
                "-k",
                str(args.k),
                "-m",
                str(args.min_count),
                "-l",
                str(args.min_len),
                "--counter",
                args.mintx_counter,
                "--minimizer-len",
                str(args.mintx_minimizer_len),
                "--buckets",
                str(args.mintx_buckets),
                "--max-bucket-kmers",
                str(args.mintx_max_bucket_kmers),
                "--split-buckets",
                str(args.mintx_split_buckets),
                "--max-split-depth",
                str(args.mintx_max_split_depth),
                "--bucket-overflow",
                args.mintx_bucket_overflow,
                "--merge-fan-in",
                str(args.mintx_merge_fan_in),
                "--work-dir",
                str(outdir / "mintx-buckets"),
                *(["--revcomp-left"] if args.mintx_revcomp_left else []),
                *(["--revcomp-right"] if args.mintx_revcomp_right else []),
                "-o",
                str(outdir / "mintx.fa"),
                "--primary-output-mode",
                args.mintx_primary_output_mode,
                "--report",
                str(outdir / "mintx.report.tsv"),
                *mintx_swissprot_args(args, outdir, "mintx"),
                *(["--gfa", str(outdir / "mintx.gfa")] if args.mintx_gfa else []),
                *(["--bridges", str(outdir / "mintx.bridges.tsv")] if args.mintx_bridges else []),
                *(
                    ["--pair-links", str(outdir / "mintx.pair_links.tsv")]
                    if args.mintx_pair_links
                    else []
                ),
                *(
                    ["--components", str(outdir / "mintx.components.tsv")]
                    if args.mintx_components
                    else []
                ),
                *(["--paths", str(outdir / "mintx.paths.fa")] if args.mintx_paths else []),
                *(
                    ["--junction-contigs", str(outdir / "mintx.junction_contigs.fa")]
                    if args.mintx_junction_contigs
                    else []
                ),
                *(
                    ["--component-paths", str(outdir / "mintx.component_paths.fa")]
                    if args.mintx_component_paths
                    or mintx_component_read_terminal_mate_union_summary_output_value(args)
                    or mintx_component_source_sink_candidate_output_value(args)
                    or mintx_component_source_sink_candidate_records_output_value(args)
                    or mintx_component_read_terminal_support_rejected_replay_requested(args)
                    or args.mintx_component_read_terminal_support_rejected_native_replay
                    or mintx_source_sink_terminal_tail_replay_requested(args)
                    else []
                ),
                *mintx_component_source_sink_candidates_args(
                    mintx_component_source_sink_candidate_output_value(args),
                    outdir,
                    "mintx",
                ),
                *mintx_component_source_sink_candidate_records_args(
                    mintx_component_source_sink_candidate_records_output_value(args),
                    outdir,
                    "mintx",
                ),
                "--component-preset",
                mintx_component_preset_for_tool(args, "mintx"),
                "--path-mode",
                args.mintx_path_mode if args.mintx_path_mode != "auto" else "coverage",
                "--path-score-margin",
                str(args.mintx_path_score_margin),
                "--max-path-edges",
                str(args.mintx_max_path_edges),
                "--min-path-bridge-support",
                str(args.mintx_min_path_bridge_support or 2),
                "--min-path-len",
                str(args.mintx_min_path_len),
                "--path-min-mean-cov",
                str(args.mintx_path_min_mean_cov),
                "--path-min-bridge-support-sum",
                str(args.mintx_path_min_bridge_support_sum),
                "--path-max-output-bases",
                str(args.mintx_path_max_output_bases),
                "--path-max-output-read-base-fraction",
                str(args.mintx_path_max_output_read_base_fraction),
                "--path-compact-refill-passes",
                str(args.mintx_path_compact_refill_passes),
                "--path-min-novel-kmer-fraction",
                str(args.mintx_path_min_novel_kmer_fraction),
                "--path-output-mode",
                args.mintx_path_output_mode,
                "--path-read-kmer-weight-cap",
                str(args.mintx_path_read_kmer_weight_cap),
                "--path-read-kmer-cover-candidate-limit",
                str(args.mintx_path_read_kmer_cover_candidate_limit),
                "--path-read-kmer-cover-record-penalty",
                str(args.mintx_path_read_kmer_cover_record_penalty),
                *(
                    ["--path-bridge-cover-tail-pure-graph-fill"]
                    if args.mintx_path_bridge_cover_tail_pure_graph_fill
                    else []
                ),
                "--path-bridge-cover-tail-pure-graph-fill-max-len",
                str(args.mintx_path_bridge_cover_tail_pure_graph_fill_max_len),
                "--path-bridge-cover-tail-pure-graph-fill-max-mean-cov",
                f"{args.mintx_path_bridge_cover_tail_pure_graph_fill_max_mean_cov:.12g}",
                "--path-overlap-compact-min-overlap",
                str(args.mintx_path_overlap_compact_min_overlap),
                "--path-overlap-compact-max-overlap",
                str(args.mintx_path_overlap_compact_max_overlap),
                "--path-approx-overlap-compact-min-overlap",
                str(args.mintx_path_approx_overlap_compact_min_overlap),
                "--path-approx-overlap-compact-max-overlap",
                str(args.mintx_path_approx_overlap_compact_max_overlap),
                "--path-approx-overlap-compact-min-identity",
                str(args.mintx_path_approx_overlap_compact_min_identity),
                "--path-approx-overlap-compact-seed-k",
                str(args.mintx_path_approx_overlap_compact_seed_k or 15),
                "--path-approx-overlap-compact-max-prefix-hits",
                str(args.mintx_path_approx_overlap_compact_max_prefix_hits),
                "--path-approx-overlap-compact-max-iterations",
                str(args.mintx_path_approx_overlap_compact_max_iterations),
                "--path-approx-overlap-compact-min-candidate-score-margin",
                str(args.mintx_path_approx_overlap_compact_min_candidate_score_margin),
                *(
                    ["--path-approx-overlap-compact-revcomp"]
                    if args.mintx_path_approx_overlap_compact_revcomp
                    else []
                ),
                "--path-approx-overlap-compact-revcomp-max-overlap",
                str(args.mintx_path_approx_overlap_compact_revcomp_max_overlap),
                "--path-approx-overlap-compact-require-path-compatible-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_require_path_compatible_below_overlap
                ),
                "--path-approx-overlap-compact-noncompatible-min-pair-support",
                str(args.mintx_path_approx_overlap_compact_noncompatible_min_pair_support),
                "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_pair_support_below_overlap
                ),
                *(
                    ["--path-approx-overlap-compact-noncompatible-pair-reciprocal-best"]
                    if args.mintx_path_approx_overlap_compact_noncompatible_pair_reciprocal_best
                    else []
                ),
                "--path-approx-overlap-compact-noncompatible-min-pair-dominance",
                str(args.mintx_path_approx_overlap_compact_noncompatible_min_pair_dominance),
                "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum
                ),
                "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum
                ),
                "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction
                ),
                "--path-approx-overlap-compact-noncompatible-risk-preset",
                args.mintx_path_approx_overlap_compact_noncompatible_risk_preset,
                "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap
                ),
                "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers
                ),
                "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap
                ),
                "--path-approx-overlap-compact-min-solid-junction-kmers",
                str(args.mintx_path_approx_overlap_compact_min_solid_junction_kmers),
                "--path-approx-overlap-compact-min-solid-junction-fraction",
                str(args.mintx_path_approx_overlap_compact_min_solid_junction_fraction),
                *mintx_path_approx_overlap_candidates_tsv_args(
                    args.mintx_path_approx_overlap_candidates_tsv,
                    outdir,
                    "mintx",
                ),
                "--path-near-contained-identity",
                str(args.mintx_path_near_contained_identity),
                "--path-near-contained-max-overhang",
                str(args.mintx_path_near_contained_max_overhang),
                "--path-near-contained-seed-k",
                str(args.mintx_path_near_contained_seed_k),
                "--path-near-contained-max-len",
                str(args.mintx_path_near_contained_max_len),
                *(
                    ["--path-near-contained-forward-only"]
                    if args.mintx_path_near_contained_forward_only
                    else []
                ),
                "--path-prune-pure-graph-fill-max-len",
                str(args.mintx_path_prune_pure_graph_fill_max_len),
                "--path-prune-pure-graph-fill-max-mean-cov",
                str(args.mintx_path_prune_pure_graph_fill_max_mean_cov),
                "--path-prune-pure-graph-fill-keep-min-bridge-support-sum",
                str(args.mintx_path_prune_pure_graph_fill_keep_min_bridge_support_sum),
                "--path-skip-pure-graph-fill-max-len",
                str(args.mintx_path_skip_pure_graph_fill_max_len),
                "--path-skip-pure-graph-fill-max-mean-cov",
                str(args.mintx_path_skip_pure_graph_fill_max_mean_cov),
                *(["--path-fill-graph"] if args.mintx_path_fill_graph else []),
                *(
                    ["--path-graph-fill-unbridged-endpoints"]
                    if args.mintx_path_graph_fill_unbridged_endpoints
                    else []
                ),
                *(
                    ["--path-graph-fill-after-bridge-cover"]
                    if args.mintx_path_graph_fill_after_bridge_cover
                    else []
                ),
                *(
                    ["--path-graph-fill-reciprocal-best"]
                    if args.mintx_path_graph_fill_reciprocal_best
                    else []
                ),
                "--path-graph-fill-max-coverage-ratio",
                str(args.mintx_path_graph_fill_max_coverage_ratio),
                "--path-graph-fill-min-pair-support",
                str(args.mintx_path_graph_fill_min_pair_support),
                "--path-graph-fill-pair-span-bonus",
                str(args.mintx_path_graph_fill_pair_span_bonus),
                "--junction-min-bridge-support",
                str(args.mintx_junction_min_bridge_support),
                "--junction-min-len",
                str(args.mintx_junction_min_len),
                "--component-paths-per-component",
                str(args.mintx_component_paths_per_component),
                "--component-beam",
                str(args.mintx_component_beam),
                "--component-max-edges",
                str(args.mintx_component_max_edges),
                "--component-expand-branch-points",
                str(args.mintx_component_expand_branch_points),
                f"--component-max-long-pair-rate={args.mintx_component_max_long_pair_rate}",
                "--component-recycled-pair-fraction",
                str(args.mintx_component_recycled_pair_fraction),
                *(
                    ["--component-source-sink-rescue-pair-rejected"]
                    if args.mintx_component_source_sink_rescue_pair_rejected
                    else []
                ),
                "--component-source-sink-rescue-min-pair-fraction",
                str(args.mintx_component_source_sink_rescue_min_pair_fraction),
                "--component-source-sink-rescue-min-bridge-support",
                str(args.mintx_component_source_sink_rescue_min_bridge_support),
                *(
                    ["--component-source-sink-rescue-keep-terminal-overhang"]
                    if args.mintx_component_source_sink_rescue_keep_terminal_overhang
                    else []
                ),
                *(
                    ["--component-source-sink-rescue-restore-sequence"]
                    if args.mintx_component_source_sink_rescue_restore_sequence
                    else []
                ),
                "--component-source-sink-rescue-restore-min-solid-tail-kmers",
                str(args.mintx_component_source_sink_rescue_restore_min_solid_tail_kmers),
                *(
                    ["--component-prune-source-sink-rescue"]
                    if args.mintx_component_prune_source_sink_rescue
                    else []
                ),
                *(
                    [
                        "--component-prune-source-sink-rescue-jaccard-clusters",
                        str(args.mintx_component_prune_source_sink_rescue_jaccard_clusters),
                    ]
                    if args.mintx_component_prune_source_sink_rescue_jaccard_clusters > 0.0
                    else []
                ),
                *(
                    ["--component-prune-source-sink-rescue-jaccard-clusters-protect-prefix3"]
                    if args.mintx_component_prune_source_sink_rescue_jaccard_clusters > 0.0
                    and args.mintx_component_prune_source_sink_rescue_jaccard_clusters_protect_prefix3
                    else []
                ),
                *(
                    ["--component-cross-component-gene-groups"]
                    if args.mintx_component_cross_component_gene_groups
                    else []
                ),
                *(
                    ["--component-source-sink-selected-tail-replay"]
                    if args.mintx_component_source_sink_selected_tail_replay
                    else []
                ),
                "--component-source-sink-selected-tail-replay-min-bridge-support",
                str(args.mintx_component_source_sink_selected_tail_replay_min_bridge_support),
                "--component-source-sink-selected-tail-replay-min-bridge-sum",
                str(args.mintx_component_source_sink_selected_tail_replay_min_bridge_sum),
                "--component-source-sink-selected-tail-replay-min-tail-bases",
                str(args.mintx_component_source_sink_selected_tail_replay_min_tail_bases),
                "--component-source-sink-selected-tail-replay-max-tail-bases",
                str(args.mintx_component_source_sink_selected_tail_replay_max_tail_bases),
                *(
                    ["--component-source-sink-selected-tail-post-stitch"]
                    if args.mintx_component_source_sink_selected_tail_post_stitch
                    else []
                ),
                *(
                    ["--component-source-sink-selected-similar-promote"]
                    if args.mintx_component_source_sink_selected_similar_promote
                    else []
                ),
                "--component-source-sink-selected-similar-promote-max-added-bases",
                str(args.mintx_component_source_sink_selected_similar_promote_max_added_bases),
                "--component-min-novel-edge-support",
                str(args.mintx_component_min_novel_edge_support),
                "--component-min-extra-edges",
                str(args.mintx_component_min_extra_edges),
                "--component-trim-weak-end-bases",
                str(args.mintx_component_trim_weak_end_bases),
                "--component-trim-weak-end-max-cov-ratio",
                str(args.mintx_component_trim_weak_end_max_cov_ratio),
                "--component-stitch-overlap-bases",
                str(args.mintx_component_stitch_overlap_bases),
                "--component-contained-trim-bases",
                str(args.mintx_component_contained_trim_bases),
                "--component-near-duplicate-max-diffs",
                str(args.mintx_component_near_duplicate_max_diffs),
                "--component-approx-overlap-compact-min-overlap",
                str(args.mintx_component_approx_overlap_compact_min_overlap),
                "--component-approx-overlap-compact-max-overlap",
                str(args.mintx_component_approx_overlap_compact_max_overlap),
                "--component-approx-overlap-compact-min-identity",
                str(args.mintx_component_approx_overlap_compact_min_identity),
                "--component-approx-overlap-compact-seed-k",
                str(args.mintx_component_approx_overlap_compact_seed_k),
                "--component-approx-overlap-compact-max-prefix-hits",
                str(args.mintx_component_approx_overlap_compact_max_prefix_hits),
                "--component-approx-overlap-compact-max-iterations",
                str(args.mintx_component_approx_overlap_compact_max_iterations),
                *(
                    ["--component-approx-overlap-compact-cross-component"]
                    if args.mintx_component_approx_overlap_compact_cross_component
                    else []
                ),
                "--component-approx-overlap-compact-cross-min-pair-support",
                str(args.mintx_component_approx_overlap_compact_cross_min_pair_support),
                *(
                    ["--component-approx-overlap-compact-preselect"]
                    if args.mintx_component_approx_overlap_compact_preselect
                    else []
                ),
                "--component-terminal-trim-preset",
                args.mintx_component_terminal_trim_preset,
                *(
                    ["--component-terminal-trim-weak-kmers"]
                    if args.mintx_component_terminal_trim_weak_kmers
                    else []
                ),
                "--component-terminal-trim-scan-kmers",
                str(args.mintx_component_terminal_trim_scan_kmers),
                "--component-terminal-trim-min-run",
                str(args.mintx_component_terminal_trim_min_run),
                "--component-terminal-trim-count-slack",
                str(args.mintx_component_terminal_trim_count_slack),
                "--component-terminal-trim-max-bases",
                str(args.mintx_component_terminal_trim_max_bases),
                "--component-read-terminal-extend-preset",
                args.mintx_component_read_terminal_extend_preset,
                *(
                    ["--component-read-terminal-extend"]
                    if args.mintx_component_read_terminal_extend
                    else []
                ),
                "--component-read-terminal-extend-k",
                str(args.mintx_component_read_terminal_extend_k),
                "--component-read-terminal-extend-direction",
                mintx_read_terminal_candidate_direction(args),
                "--component-read-terminal-extend-select",
                args.mintx_component_read_terminal_extend_select,
                "--component-read-terminal-extend-min-anchor",
                str(args.mintx_component_read_terminal_extend_min_anchor),
                "--component-read-terminal-extend-max-overlap",
                str(args.mintx_component_read_terminal_extend_max_overlap),
                "--component-read-terminal-extend-min-support",
                str(mintx_read_terminal_candidate_min_support(args)),
                "--component-read-terminal-extend-suffix-min-support",
                str(mintx_read_terminal_candidate_suffix_min_support(args)),
                "--component-read-terminal-extend-min-raw-kmer-count",
                str(mintx_read_terminal_candidate_min_raw_kmer_count(args)),
                "--component-read-terminal-extend-min-novel-kmer-fraction",
                str(mintx_read_terminal_candidate_min_novel_kmer_fraction(args)),
                "--component-read-terminal-extend-min-local-novel-kmer-fraction",
                str(args.mintx_component_read_terminal_extend_min_local_novel_kmer_fraction),
                "--component-read-terminal-extend-min-source-bridge-support-sum",
                str(
                    args.mintx_component_read_terminal_extend_min_source_bridge_support_sum
                ),
                "--component-read-terminal-extend-min-source-mean-cov",
                str(args.mintx_component_read_terminal_extend_min_source_mean_cov),
                "--component-read-terminal-extend-suffix-min-source-bridge-support-sum="
                f"{args.mintx_component_read_terminal_extend_suffix_min_source_bridge_support_sum}",
                "--component-read-terminal-extend-suffix-min-source-mean-cov="
                f"{args.mintx_component_read_terminal_extend_suffix_min_source_mean_cov}",
                *(
                    ["--component-read-terminal-extend-singleton-require-source-local"]
                    if args.mintx_component_read_terminal_extend_singleton_require_source_local
                    else []
                ),
                "--component-read-terminal-extend-max-iters",
                str(args.mintx_component_read_terminal_extend_max_iters),
                "--component-read-terminal-extend-max-add-per-side",
                str(args.mintx_component_read_terminal_extend_max_add_per_side),
                "--component-read-terminal-extend-suffix-max-add-per-side",
                str(args.mintx_component_read_terminal_extend_suffix_max_add_per_side),
                "--component-read-terminal-extend-prefix-max-same-component-shared-fraction",
                str(
                    args.mintx_component_read_terminal_extend_prefix_max_same_component_shared_fraction
                ),
                "--component-read-terminal-extend-suffix-max-same-component-shared-fraction",
                str(
                    args.mintx_component_read_terminal_extend_suffix_max_same_component_shared_fraction
                ),
                "--component-read-terminal-extend-prefix-max-same-component-shared-fraction-increase",
                str(
                    args.mintx_component_read_terminal_extend_prefix_max_same_component_shared_fraction_increase
                ),
                "--component-read-terminal-extend-suffix-max-same-component-shared-fraction-increase",
                str(
                    args.mintx_component_read_terminal_extend_suffix_max_same_component_shared_fraction_increase
                ),
                "--component-read-terminal-extend-prefix-max-terminal-same-component-shared-fraction",
                str(
                    args.mintx_component_read_terminal_extend_prefix_max_terminal_same_component_shared_fraction
                ),
                "--component-read-terminal-extend-suffix-max-terminal-same-component-shared-fraction",
                str(
                    args.mintx_component_read_terminal_extend_suffix_max_terminal_same_component_shared_fraction
                ),
                "--component-read-terminal-extend-require-max-shared-path-relation",
                args.mintx_component_read_terminal_extend_require_max_shared_path_relation,
                "--component-read-terminal-extend-prefix-min-contained-records",
                str(args.mintx_component_read_terminal_extend_prefix_min_contained_records),
                "--component-read-terminal-extend-suffix-min-contained-records",
                str(args.mintx_component_read_terminal_extend_suffix_min_contained_records),
                "--component-read-terminal-post-prefix-graft-min-anchor-bases",
                str(args.mintx_component_read_terminal_post_prefix_graft_min_anchor_bases),
                "--component-read-terminal-post-prefix-graft-min-added-bases",
                str(args.mintx_component_read_terminal_post_prefix_graft_min_added_bases),
                "--component-read-terminal-post-prefix-graft-max-patches",
                str(args.mintx_component_read_terminal_post_prefix_graft_max_patches),
                "--component-read-terminal-post-prefix-graft-min-replaced-sources",
                str(
                    args.mintx_component_read_terminal_post_prefix_graft_min_replaced_sources
                ),
                "--component-read-terminal-post-prefix-graft-min-contained-records",
                str(
                    args.mintx_component_read_terminal_post_prefix_graft_min_contained_records
                ),
                *(
                    [
                        "--component-read-terminal-support-rejected-replay",
                        "--component-read-terminal-support-rejected-replay-min-extension-bases",
                        str(
                            args.mintx_component_read_terminal_support_rejected_native_replay_min_extension_bases
                        ),
                        "--component-read-terminal-support-rejected-replay-max-extension-bases",
                        str(
                            args.mintx_component_read_terminal_support_rejected_native_replay_max_extension_bases
                        ),
                    ]
                    if args.mintx_component_read_terminal_support_rejected_native_replay
                    else []
                ),
                *mintx_component_read_terminal_candidates_args(
                    mintx_component_read_terminal_candidate_output_value(args),
                    outdir,
                    "mintx",
                ),
                *mintx_component_read_terminal_applied_args(
                    mintx_component_read_terminal_applied_output_value(args),
                    outdir,
                    "mintx",
                ),
                "--component-output-mode",
                args.mintx_component_output_mode,
                "--component-max-output-bases",
                str(args.mintx_component_max_output_bases),
                "--component-read-kmer-weight-cap",
                str(args.mintx_component_read_kmer_weight_cap),
                "--component-read-kmer-cover-candidate-limit",
                str(args.mintx_component_read_kmer_cover_candidate_limit),
                "--component-read-kmer-cover-record-penalty",
                str(args.mintx_component_read_kmer_cover_record_penalty),
                "--component-read-kmer-cover-repeat-component-penalty-fraction",
                str(args.mintx_component_read_kmer_cover_repeat_component_penalty_fraction),
                "--component-read-kmer-cover-total-weight",
                str(args.mintx_component_read_kmer_cover_total_weight),
                "--component-read-kmer-cover-replacement-weight",
                str(args.mintx_component_read_kmer_cover_replacement_weight),
                "--component-read-kmer-cover-external-pair-bonus-weight",
                str(args.mintx_component_read_kmer_cover_external_pair_bonus_weight),
                "--component-min-novel-kmer-fraction",
                str(args.mintx_component_min_novel_kmer_fraction),
                "--component-min-residual-coverage-fraction",
                str(args.mintx_component_min_residual_coverage_fraction),
                "--component-min-fit-abundance-fraction",
                str(args.mintx_component_min_fit_abundance_fraction),
                "--component-prune-low-fit-abundance-fraction",
                str(args.mintx_component_prune_low_fit_abundance_fraction),
                "--component-prune-high-fit-residual-fraction",
                str(args.mintx_component_prune_high_fit_residual_fraction),
                *(["--component-prune-fit-soft-only"] if args.mintx_component_prune_fit_soft_only else []),
                "--component-prune-exact-delete-preset",
                args.mintx_component_prune_exact_delete_preset,
                "--component-prune-exact-delete-min-deleted-bases",
                str(args.mintx_component_prune_exact_delete_min_deleted_bases),
                "--component-prune-exact-delete-max-source-targets",
                str(args.mintx_component_prune_exact_delete_max_source_targets),
                "--component-prune-exact-delete-max-abundance-fraction-ratio",
                str(args.mintx_component_prune_exact_delete_max_abundance_fraction_ratio),
                "--component-prune-exact-delete-max-target-unique-kmers",
                str(args.mintx_component_prune_exact_delete_max_target_unique_kmers),
                *(
                    ["--component-prune-exact-delete-soft-normal-only"]
                    if args.mintx_component_prune_exact_delete_soft_normal_only
                    else []
                ),
                "--component-prune-short-single-max-edges",
                str(args.mintx_component_prune_short_single_max_edges),
                "--component-prune-short-single-max-bases",
                str(args.mintx_component_prune_short_single_max_bases),
                "--component-prune-short-low-bridge-max-bases",
                str(args.mintx_component_prune_short_low_bridge_max_bases),
                "--component-prune-short-low-bridge-max-bridge-support-sum",
                str(args.mintx_component_prune_short_low_bridge_max_bridge_support_sum),
                "--component-prune-weak-single-max-len-fraction",
                str(args.mintx_component_prune_weak_single_max_len_fraction),
                "--component-prune-weak-single-min-adj-pair-fraction",
                str(args.mintx_component_prune_weak_single_min_adj_pair_fraction),
                "--component-prune-delete-patch-min-bridge-cov-ratio",
                str(args.mintx_component_prune_delete_patch_min_bridge_cov_ratio),
                "--component-prune-graph-delete-min-bridge-cov-ratio",
                str(args.mintx_component_prune_graph_delete_min_bridge_cov_ratio),
                "--component-prune-short-relative-max-len-fraction",
                str(args.mintx_component_prune_short_relative_max_len_fraction),
                "--component-prune-short-relative-min-longer-paths",
                str(args.mintx_component_prune_short_relative_min_longer_paths),
                "--component-prune-short-relative-max-bridge-cov-ratio",
                str(args.mintx_component_prune_short_relative_max_bridge_cov_ratio),
                *(["--component-junction-stitch"] if args.mintx_component_junction_stitch else []),
                "--component-junction-stitch-overlap-bases",
                str(args.mintx_component_junction_stitch_overlap_bases),
                "--component-junction-delete-min-anchor-bases",
                str(args.mintx_component_junction_delete_min_anchor_bases),
                "--component-junction-delete-min-bases",
                str(args.mintx_component_junction_delete_min_bases),
                "--component-junction-delete-max-bases",
                str(args.mintx_component_junction_delete_max_bases),
                "--component-junction-delete-max-patches",
                str(args.mintx_component_junction_delete_max_patches),
                "--component-graph-delete-min-novel-kmers",
                str(args.mintx_component_graph_delete_min_novel_kmers),
                "--component-graph-delete-min-bases",
                str(args.mintx_component_graph_delete_min_bases),
                "--component-graph-delete-max-bases",
                str(args.mintx_component_graph_delete_max_bases),
                "--component-graph-delete-max-patches",
                str(args.mintx_component_graph_delete_max_patches),
                *(
                    ["--component-graph-delete-allow-recycled"]
                    if args.mintx_component_graph_delete_allow_recycled
                    else []
                ),
                "--component-graph-delete-recycled-min-anchor-parts",
                str(args.mintx_component_graph_delete_recycled_min_anchor_parts),
                "--component-graph-delete-recycled-emit-min-anchor-parts",
                str(args.mintx_component_graph_delete_recycled_emit_min_anchor_parts),
                "--component-record-delete-min-source-novel-kmers",
                str(args.mintx_component_record_delete_min_source_novel_kmers),
                "--component-record-delete-min-bases",
                str(args.mintx_component_record_delete_min_bases),
                "--component-record-delete-max-bases",
                str(args.mintx_component_record_delete_max_bases),
                "--component-record-delete-max-patches",
                str(args.mintx_component_record_delete_max_patches),
                *(
                    ["--component-record-delete-allow-plain-source"]
                    if args.mintx_component_record_delete_allow_plain_source
                    else []
                ),
                "--component-reciprocal-chain-min-overlap-bases",
                str(args.mintx_component_reciprocal_chain_min_overlap_bases),
                "--component-reciprocal-chain-min-prefix-bases",
                str(args.mintx_component_reciprocal_chain_min_prefix_bases),
                "--component-reciprocal-chain-min-suffix-bases",
                str(args.mintx_component_reciprocal_chain_min_suffix_bases),
                "--component-reciprocal-chain-min-discard-bases",
                str(args.mintx_component_reciprocal_chain_min_discard_bases),
                "--component-reciprocal-chain-max-patches",
                str(args.mintx_component_reciprocal_chain_max_patches),
                "--component-singleton-chain-min-length",
                str(args.mintx_component_singleton_chain_min_length),
                "--component-singleton-chain-min-bridge-support-sum",
                str(args.mintx_component_singleton_chain_min_bridge_support_sum),
                "--component-singleton-chain-max-patches",
                str(args.mintx_component_singleton_chain_max_patches),
                "--component-boundary-join-max-patches",
                str(args.mintx_component_boundary_join_max_patches),
                "--component-boundary-join-stage",
                args.mintx_component_boundary_join_stage,
                "--component-boundary-join-min-prefix-bases",
                str(args.mintx_component_boundary_join_min_prefix_bases),
                "--component-boundary-join-min-suffix-bases",
                str(args.mintx_component_boundary_join_min_suffix_bases),
                "--component-boundary-join-min-output-bases",
                str(args.mintx_component_boundary_join_min_output_bases),
                "--component-boundary-join-max-output-bases",
                str(args.mintx_component_boundary_join_max_output_bases),
                "--component-boundary-join-max-exact-overlap",
                str(args.mintx_component_boundary_join_max_exact_overlap),
                "--component-boundary-join-max-join-novel-kmers",
                str(args.mintx_component_boundary_join_max_join_novel_kmers),
                "--component-boundary-join-min-local-fit-improvement",
                str(args.mintx_component_boundary_join_min_local_fit_improvement),
                "--component-boundary-join-min-local-fit-abundance-fraction",
                str(args.mintx_component_boundary_join_min_local_fit_abundance_fraction),
                "--component-boundary-join-min-pair-consistency-fraction",
                str(args.mintx_component_boundary_join_min_pair_consistency_fraction),
                "--component-boundary-join-min-long-pair-fraction",
                str(args.mintx_component_boundary_join_min_long_pair_fraction),
                "--component-boundary-join-max-long-pair-fraction",
                str(args.mintx_component_boundary_join_max_long_pair_fraction),
                "--component-boundary-join-min-cross-pair-support-max",
                str(args.mintx_component_boundary_join_min_cross_pair_support_max),
                "--component-boundary-join-max-candidates-per-pair",
                str(args.mintx_component_boundary_join_max_candidates_per_pair),
                "--component-boundary-join-max-candidates-per-component",
                str(args.mintx_component_boundary_join_max_candidates_per_component),
                "--component-boundary-join-max-selected-per-component",
                str(args.mintx_component_boundary_join_max_selected_per_component),
                *(
                    ["--component-boundary-join-diagnostics"]
                    if args.mintx_component_boundary_join_diagnostics
                    else []
                ),
                *mintx_component_boundary_join_candidates_args(
                    mintx_component_boundary_join_candidate_output_value(args),
                    outdir,
                    "mintx",
                ),
                "--component-boundary-join-rescue-min-bridge-support-sum",
                str(args.mintx_component_boundary_join_rescue_min_bridge_support_sum),
                "--component-boundary-join-rescue-min-score",
                str(args.mintx_component_boundary_join_rescue_min_score),
                "--component-boundary-join-rescue-min-local-fit-abundance-fraction",
                str(args.mintx_component_boundary_join_rescue_min_local_fit_abundance_fraction),
                "--component-boundary-join-rescue-max-min-bridge-support",
                str(args.mintx_component_boundary_join_rescue_max_min_bridge_support),
                *(
                    ["--component-boundary-join-rescue-allow-graph-fill-free"]
                    if args.mintx_component_boundary_join_rescue_allow_graph_fill_free
                    else []
                ),
                "--component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction",
                str(args.mintx_component_boundary_join_rescue_max_effect_prefix_suffix_overlap_fraction),
                "--component-boundary-join-rescue-max-effect-min-end-fraction",
                str(args.mintx_component_boundary_join_rescue_max_effect_min_end_fraction),
                "--component-internal-merge-min-overlap-bases",
                str(args.mintx_component_internal_merge_min_overlap_bases),
                "--component-internal-merge-max-overlap-bases",
                str(args.mintx_component_internal_merge_max_overlap_bases),
                "--component-internal-merge-min-added-bases",
                str(args.mintx_component_internal_merge_min_added_bases),
                "--component-internal-merge-max-patches",
                str(args.mintx_component_internal_merge_max_patches),
                "--component-prefix-graft-min-anchor-bases",
                str(args.mintx_component_prefix_graft_min_anchor_bases),
                "--component-prefix-graft-min-added-bases",
                str(args.mintx_component_prefix_graft_min_added_bases),
                "--component-prefix-graft-max-patches",
                str(args.mintx_component_prefix_graft_max_patches),
                "--component-suffix-graft-min-anchor-bases",
                str(args.mintx_component_suffix_graft_min_anchor_bases),
                "--component-suffix-graft-min-added-bases",
                str(args.mintx_component_suffix_graft_min_added_bases),
                "--component-suffix-graft-max-patches",
                str(args.mintx_component_suffix_graft_max_patches),
                "--component-bubble-merge-min-anchor-bases",
                str(args.mintx_component_bubble_merge_min_anchor_bases),
                "--component-bubble-merge-min-gap-bases",
                str(args.mintx_component_bubble_merge_min_gap_bases),
                "--component-bubble-merge-max-gap-bases",
                str(args.mintx_component_bubble_merge_max_gap_bases),
                "--component-bubble-merge-min-novel-kmers",
                str(args.mintx_component_bubble_merge_min_novel_kmers),
                "--component-bubble-merge-max-patches",
                str(args.mintx_component_bubble_merge_max_patches),
                "--component-terminal-extend-edges",
                str(args.mintx_component_terminal_extend_edges),
                "--component-crossover-paths-per-component",
                str(args.mintx_component_crossover_paths_per_component),
                "--component-crossover-min-length-fraction",
                str(args.mintx_component_crossover_min_length_fraction),
                "--component-crossover-connector-edges",
                str(args.mintx_component_crossover_connector_edges),
                "--component-crossover-connector-min-support",
                str(args.mintx_component_crossover_connector_min_support),
            ]
    mintx_tool = ("mintx", mintx_exe, mintx_version_cmd, mintx_cmd)
    mintx_unitigs_tool = (
        "mintx_unitigs",
        mintx_exe,
        mintx_version_cmd,
        mintx_profile_variant_command(args, mintx_cmd, outdir, "mintx_unitigs"),
    )
    mintx_precise_tool = (
        "mintx_precise",
        mintx_exe,
        mintx_version_cmd,
        mintx_profile_variant_command(args, mintx_cmd, outdir, "mintx_precise"),
    )
    mintx_isoform_clean_tool = (
        "mintx_isoform_clean",
        mintx_exe,
        mintx_version_cmd,
        mintx_profile_variant_command(args, mintx_cmd, outdir, "mintx_isoform_clean"),
    )
    mintx_profile_tools = [
        (
            tool,
            mintx_exe,
            mintx_version_cmd,
            mintx_profile_variant_command(args, mintx_cmd, outdir, tool),
        )
        for tool in (
            "mintx_swissprot_diamond",
            "mintx_swissprot_diamond_bowtie2",
            "mintx_swissprot_diamond_internal",
            "mintx_swissprot_sketch",
            "mintx_swissprot_sketch_bowtie2",
            "mintx_swissprot_sketch_internal",
            "mintx_remap_bowtie2",
            "mintx_remap_internal",
        )
    ]

    return [
        mintx_tool,
        mintx_unitigs_tool,
        mintx_isoform_clean_tool,
        mintx_precise_tool,
        *mintx_profile_tools,
        (
            "mintx_adaptive",
            resolve_executable(args.mintx_bin),
            [args.mintx_bin, "--version"],
            [
                "python3",
                str(Path(__file__).with_name("run_mintx_adaptive.py")),
                "--left",
                args.left,
                *([] if not args.right else ["--right", args.right]),
                "--outdir",
                str(outdir),
                "--mintx-bin",
                args.mintx_bin,
                *(["--revcomp-left"] if args.mintx_revcomp_left else []),
                *(["--revcomp-right"] if args.mintx_revcomp_right else []),
                "--selector-mode",
                args.mintx_adaptive_selector_mode,
                "--degraded-ratio-cutoff",
                str(args.mintx_adaptive_degraded_ratio_cutoff),
                "--degraded-read-len-cutoff",
                str(args.mintx_adaptive_degraded_read_len_cutoff),
                "--counter",
                args.mintx_counter,
                "--minimizer-len",
                str(args.mintx_minimizer_len),
                "--buckets",
                str(args.mintx_buckets),
                "--max-bucket-kmers",
                str(args.mintx_max_bucket_kmers),
                "--split-buckets",
                str(args.mintx_split_buckets),
                "--max-split-depth",
                str(args.mintx_max_split_depth),
                "--bucket-overflow",
                args.mintx_bucket_overflow,
                "--merge-fan-in",
                str(args.mintx_merge_fan_in),
                *(["--bridges"] if args.mintx_bridges else []),
                *(["--pair-links"] if args.mintx_pair_links else []),
                *(["--components"] if args.mintx_components else []),
                "--low-depth-output",
                args.mintx_low_depth_output,
                "--component-output-mode",
                args.mintx_component_output_mode,
                "--component-max-output-bases",
                str(args.mintx_component_max_output_bases),
                "--component-read-kmer-weight-cap",
                str(args.mintx_component_read_kmer_weight_cap),
                "--component-read-kmer-cover-candidate-limit",
                str(args.mintx_component_read_kmer_cover_candidate_limit),
                "--component-read-kmer-cover-record-penalty",
                str(args.mintx_component_read_kmer_cover_record_penalty),
                "--component-read-kmer-cover-repeat-component-penalty-fraction",
                str(args.mintx_component_read_kmer_cover_repeat_component_penalty_fraction),
                "--component-read-kmer-cover-total-weight",
                str(args.mintx_component_read_kmer_cover_total_weight),
                "--component-read-kmer-cover-replacement-weight",
                str(args.mintx_component_read_kmer_cover_replacement_weight),
                "--component-read-kmer-cover-external-pair-bonus-weight",
                str(args.mintx_component_read_kmer_cover_external_pair_bonus_weight),
                "--component-min-novel-kmer-fraction",
                str(args.mintx_component_min_novel_kmer_fraction),
                "--component-min-residual-coverage-fraction",
                str(args.mintx_component_min_residual_coverage_fraction),
                "--component-min-fit-abundance-fraction",
                str(args.mintx_component_min_fit_abundance_fraction),
                "--component-prune-low-fit-abundance-fraction",
                str(args.mintx_component_prune_low_fit_abundance_fraction),
                "--component-prune-high-fit-residual-fraction",
                str(args.mintx_component_prune_high_fit_residual_fraction),
                *(["--component-prune-fit-soft-only"] if args.mintx_component_prune_fit_soft_only else []),
                "--component-prune-exact-delete-preset",
                args.mintx_component_prune_exact_delete_preset,
                "--component-prune-exact-delete-min-deleted-bases",
                str(args.mintx_component_prune_exact_delete_min_deleted_bases),
                "--component-prune-exact-delete-max-source-targets",
                str(args.mintx_component_prune_exact_delete_max_source_targets),
                "--component-prune-exact-delete-max-abundance-fraction-ratio",
                str(args.mintx_component_prune_exact_delete_max_abundance_fraction_ratio),
                "--component-prune-exact-delete-max-target-unique-kmers",
                str(args.mintx_component_prune_exact_delete_max_target_unique_kmers),
                *(
                    ["--component-prune-exact-delete-soft-normal-only"]
                    if args.mintx_component_prune_exact_delete_soft_normal_only
                    else []
                ),
                "--component-compact-preset",
                args.mintx_component_compact_preset,
                "--component-stitch-overlap-bases",
                str(args.mintx_component_stitch_overlap_bases),
                "--component-contained-trim-bases",
                str(args.mintx_component_contained_trim_bases),
                "--component-near-duplicate-max-diffs",
                str(args.mintx_component_near_duplicate_max_diffs),
                "--component-approx-overlap-compact-min-overlap",
                str(args.mintx_component_approx_overlap_compact_min_overlap),
                "--component-approx-overlap-compact-max-overlap",
                str(args.mintx_component_approx_overlap_compact_max_overlap),
                "--component-approx-overlap-compact-min-identity",
                str(args.mintx_component_approx_overlap_compact_min_identity),
                "--component-approx-overlap-compact-seed-k",
                str(args.mintx_component_approx_overlap_compact_seed_k),
                "--component-approx-overlap-compact-max-prefix-hits",
                str(args.mintx_component_approx_overlap_compact_max_prefix_hits),
                "--component-approx-overlap-compact-max-iterations",
                str(args.mintx_component_approx_overlap_compact_max_iterations),
                *(
                    ["--component-approx-overlap-compact-cross-component"]
                    if args.mintx_component_approx_overlap_compact_cross_component
                    else []
                ),
                "--component-approx-overlap-compact-cross-min-pair-support",
                str(args.mintx_component_approx_overlap_compact_cross_min_pair_support),
                *(
                    ["--component-approx-overlap-compact-preselect"]
                    if args.mintx_component_approx_overlap_compact_preselect
                    else []
                ),
                "--component-terminal-trim-preset",
                args.mintx_component_terminal_trim_preset,
                *(
                    ["--component-terminal-trim-weak-kmers"]
                    if args.mintx_component_terminal_trim_weak_kmers
                    else []
                ),
                "--component-terminal-trim-scan-kmers",
                str(args.mintx_component_terminal_trim_scan_kmers),
                "--component-terminal-trim-min-run",
                str(args.mintx_component_terminal_trim_min_run),
                "--component-terminal-trim-count-slack",
                str(args.mintx_component_terminal_trim_count_slack),
                "--component-terminal-trim-max-bases",
                str(args.mintx_component_terminal_trim_max_bases),
                "--path-mode",
                args.mintx_path_mode,
                *(
                    [
                        "--min-path-bridge-support",
                        str(args.mintx_min_path_bridge_support),
                    ]
                    if args.mintx_min_path_bridge_support is not None
                    else []
                ),
                "--path-max-output-bases",
                str(args.mintx_path_max_output_bases),
                "--path-max-output-read-base-fraction",
                str(args.mintx_path_max_output_read_base_fraction),
                "--path-compact-refill-passes",
                str(args.mintx_path_compact_refill_passes),
                "--path-min-novel-kmer-fraction",
                str(args.mintx_path_min_novel_kmer_fraction),
                "--path-compact-preset",
                args.mintx_path_compact_preset,
                "--path-output-mode",
                args.mintx_path_output_mode,
                "--path-read-kmer-weight-cap",
                str(args.mintx_path_read_kmer_weight_cap),
                "--path-read-kmer-cover-candidate-limit",
                str(args.mintx_path_read_kmer_cover_candidate_limit),
                "--path-read-kmer-cover-record-penalty",
                str(args.mintx_path_read_kmer_cover_record_penalty),
                *(
                    ["--path-bridge-cover-tail-pure-graph-fill"]
                    if args.mintx_path_bridge_cover_tail_pure_graph_fill
                    else []
                ),
                "--path-bridge-cover-tail-pure-graph-fill-max-len",
                str(args.mintx_path_bridge_cover_tail_pure_graph_fill_max_len),
                "--path-bridge-cover-tail-pure-graph-fill-max-mean-cov",
                f"{args.mintx_path_bridge_cover_tail_pure_graph_fill_max_mean_cov:.12g}",
                "--path-overlap-compact-min-overlap",
                str(args.mintx_path_overlap_compact_min_overlap),
                "--path-overlap-compact-max-overlap",
                str(args.mintx_path_overlap_compact_max_overlap),
                "--path-approx-overlap-compact-min-overlap",
                str(args.mintx_path_approx_overlap_compact_min_overlap),
                "--path-approx-overlap-compact-max-overlap",
                str(args.mintx_path_approx_overlap_compact_max_overlap),
                "--path-approx-overlap-compact-min-identity",
                str(args.mintx_path_approx_overlap_compact_min_identity),
                *(
                    [
                        "--path-approx-overlap-compact-seed-k",
                        str(args.mintx_path_approx_overlap_compact_seed_k),
                    ]
                    if args.mintx_path_approx_overlap_compact_seed_k is not None
                    else []
                ),
                "--path-approx-overlap-compact-max-prefix-hits",
                str(args.mintx_path_approx_overlap_compact_max_prefix_hits),
                "--path-approx-overlap-compact-max-iterations",
                str(args.mintx_path_approx_overlap_compact_max_iterations),
                "--path-approx-overlap-compact-min-candidate-score-margin",
                str(args.mintx_path_approx_overlap_compact_min_candidate_score_margin),
                *(
                    ["--path-approx-overlap-compact-revcomp"]
                    if args.mintx_path_approx_overlap_compact_revcomp
                    else []
                ),
                "--path-approx-overlap-compact-revcomp-max-overlap",
                str(args.mintx_path_approx_overlap_compact_revcomp_max_overlap),
                "--path-approx-overlap-compact-require-path-compatible-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_require_path_compatible_below_overlap
                ),
                "--path-approx-overlap-compact-noncompatible-min-pair-support",
                str(args.mintx_path_approx_overlap_compact_noncompatible_min_pair_support),
                "--path-approx-overlap-compact-noncompatible-pair-support-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_pair_support_below_overlap
                ),
                *(
                    ["--path-approx-overlap-compact-noncompatible-pair-reciprocal-best"]
                    if args.mintx_path_approx_overlap_compact_noncompatible_pair_reciprocal_best
                    else []
                ),
                "--path-approx-overlap-compact-noncompatible-min-pair-dominance",
                str(args.mintx_path_approx_overlap_compact_noncompatible_min_pair_dominance),
                "--path-approx-overlap-compact-noncompatible-min-source-bridge-support-sum",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum
                ),
                "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum
                ),
                "--path-approx-overlap-compact-noncompatible-max-source-bridge-support-sum-min-graph-fill-fraction",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction
                ),
                "--path-approx-overlap-compact-noncompatible-risk-preset",
                args.mintx_path_approx_overlap_compact_noncompatible_risk_preset,
                "--path-approx-overlap-compact-noncompatible-source-bridge-support-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap
                ),
                "--path-approx-overlap-compact-noncompatible-min-solid-junction-kmers",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers
                ),
                "--path-approx-overlap-compact-noncompatible-solid-junction-below-overlap",
                str(
                    args.mintx_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap
                ),
                "--path-approx-overlap-compact-min-solid-junction-kmers",
                str(args.mintx_path_approx_overlap_compact_min_solid_junction_kmers),
                "--path-approx-overlap-compact-min-solid-junction-fraction",
                str(args.mintx_path_approx_overlap_compact_min_solid_junction_fraction),
                *mintx_path_approx_overlap_candidates_tsv_args(
                    args.mintx_path_approx_overlap_candidates_tsv,
                    outdir,
                    "mintx_adaptive",
                ),
                "--path-near-contained-identity",
                str(args.mintx_path_near_contained_identity),
                "--path-near-contained-max-overhang",
                str(args.mintx_path_near_contained_max_overhang),
                "--path-near-contained-seed-k",
                str(args.mintx_path_near_contained_seed_k),
                "--path-near-contained-max-len",
                str(args.mintx_path_near_contained_max_len),
                *(
                    ["--path-near-contained-forward-only"]
                    if args.mintx_path_near_contained_forward_only
                    else []
                ),
                "--path-prune-pure-graph-fill-max-len",
                str(args.mintx_path_prune_pure_graph_fill_max_len),
                "--path-prune-pure-graph-fill-max-mean-cov",
                str(args.mintx_path_prune_pure_graph_fill_max_mean_cov),
                "--path-prune-pure-graph-fill-keep-min-bridge-support-sum",
                str(args.mintx_path_prune_pure_graph_fill_keep_min_bridge_support_sum),
                "--path-skip-pure-graph-fill-max-len",
                str(args.mintx_path_skip_pure_graph_fill_max_len),
                "--path-skip-pure-graph-fill-max-mean-cov",
                str(args.mintx_path_skip_pure_graph_fill_max_mean_cov),
                *(
                    ["--path-graph-fill-unbridged-endpoints"]
                    if args.mintx_path_graph_fill_unbridged_endpoints
                    else []
                ),
                *(
                    ["--path-graph-fill-after-bridge-cover"]
                    if args.mintx_path_graph_fill_after_bridge_cover
                    else []
                ),
                *(
                    ["--path-graph-fill-reciprocal-best"]
                    if args.mintx_path_graph_fill_reciprocal_best
                    else []
                ),
                "--path-graph-fill-max-coverage-ratio",
                str(args.mintx_path_graph_fill_max_coverage_ratio),
                "--path-graph-fill-min-pair-support",
                str(args.mintx_path_graph_fill_min_pair_support),
                "--path-graph-fill-pair-span-bonus",
                str(args.mintx_path_graph_fill_pair_span_bonus),
            ],
        ),
        (
            "mintx_multik",
            resolve_executable(args.mintx_bin),
            [args.mintx_bin, "--version"],
            [
                "python3",
                str(Path(__file__).with_name("run_mintx_multik.py")),
                "--left",
                args.left,
                *([] if not args.right else ["--right", args.right]),
                "--outdir",
                str(outdir),
                "--mintx-bin",
                args.mintx_bin,
                *(["--revcomp-left"] if args.mintx_revcomp_left else []),
                *(["--revcomp-right"] if args.mintx_revcomp_right else []),
                "--k-values",
                args.mintx_multik_k_values,
                "--min-count",
                str(args.min_count),
                "--min-len",
                str(args.min_len),
                "--counter",
                args.mintx_counter,
                "--buckets",
                str(args.mintx_buckets),
                "--unitig-provider",
                args.mintx_multik_unitig_provider,
                "--ggcat-bin",
                args.mintx_multik_ggcat_bin,
                "--ggcat-memory-gb",
                str(args.mintx_multik_ggcat_memory_gb),
                "--ggcat-threads",
                str(args.mintx_multik_ggcat_threads),
                "--consensus-min-k",
                str(args.mintx_multik_consensus_min_k),
                "--compaction",
                args.mintx_multik_compaction,
                "--compaction-min-parent-ratio",
                str(args.mintx_multik_compaction_min_parent_ratio),
                "--path-cover-max-terminal-trim",
                str(args.mintx_multik_path_cover_max_terminal_trim),
                "--residual-path-max-terminal-trim",
                str(args.mintx_multik_residual_path_max_terminal_trim),
                "--residual-path-max-support-gap",
                str(args.mintx_multik_residual_path_max_support_gap),
                "--read-rescue-min-len",
                str(args.mintx_multik_read_rescue_min_len),
                "--read-rescue-marker-k",
                str(args.mintx_multik_read_rescue_marker_k),
                "--read-rescue-bic-multiplier",
                str(args.mintx_multik_read_rescue_bic_multiplier),
                "--read-rescue-island-max-novel-kmers",
                str(args.mintx_multik_read_rescue_island_max_novel_kmers),
                "--read-rescue-residual-max-terminal-trim",
                str(args.mintx_multik_read_rescue_residual_max_terminal_trim),
                "--read-rescue-output-profile",
                args.mintx_multik_read_rescue_output_profile,
                "--phase-min-fraction",
                str(args.mintx_multik_phase_min_fraction),
                "--phase-marker-k",
                str(args.mintx_multik_phase_marker_k),
                "--phase-boundary-step",
                str(args.mintx_multik_phase_boundary_step),
            ],
        ),
        (
            "mintx_multimin",
            resolve_executable(args.mintx_bin),
            [args.mintx_bin, "--version"],
            [
                "python3",
                str(Path(__file__).with_name("run_mintx_multimin.py")),
                "--left",
                args.left,
                *([] if not args.right else ["--right", args.right]),
                "--outdir",
                str(outdir),
                "--mintx-bin",
                args.mintx_bin,
                *(["--revcomp-left"] if args.mintx_revcomp_left else []),
                *(["--revcomp-right"] if args.mintx_revcomp_right else []),
                "-k",
                str(args.mintx_multimin_k),
                "--counts-preset",
                args.mintx_multimin_counts_preset,
                "--min-counts",
                args.mintx_multimin_counts,
                "--min-len",
                str(args.min_len),
                "--merge-min-len",
                str(args.mintx_multimin_merge_min_len),
                (
                    "--drop-contained"
                    if args.mintx_multimin_drop_contained
                    else "--no-drop-contained"
                ),
                "--component-preset",
                args.mintx_multimin_component_preset,
                (
                    "--terminal-trim-weak-kmers"
                    if args.mintx_multimin_terminal_trim_weak_kmers
                    else "--no-terminal-trim-weak-kmers"
                ),
                "--terminal-trim-k",
                str(args.mintx_multimin_terminal_trim_k),
                "--terminal-trim-scan-kmers",
                str(args.mintx_multimin_terminal_trim_scan_kmers),
                "--terminal-trim-min-run",
                str(args.mintx_multimin_terminal_trim_min_run),
                "--terminal-trim-count-slack",
                str(args.mintx_multimin_terminal_trim_count_slack),
                "--jobs",
                str(args.mintx_multimin_jobs),
                "--counter",
                args.mintx_counter,
                "--minimizer-len",
                str(args.mintx_minimizer_len),
                "--buckets",
                str(args.mintx_buckets),
                "--max-bucket-kmers",
                str(args.mintx_max_bucket_kmers),
                "--split-buckets",
                str(args.mintx_split_buckets),
                "--max-split-depth",
                str(args.mintx_max_split_depth),
                "--bucket-overflow",
                args.mintx_bucket_overflow,
                "--merge-fan-in",
                str(args.mintx_merge_fan_in),
            ],
        ),
        (
            "mintx_readext",
            resolve_executable(args.mintx_bin),
            [args.mintx_bin, "--version"],
            [
                "python3",
                str(Path(__file__).with_name("run_mintx_readext.py")),
                "--left",
                args.left,
                *([] if not args.right else ["--right", args.right]),
                "--outdir",
                str(outdir),
                "--mintx-bin",
                args.mintx_bin,
                *(["--revcomp-left"] if args.mintx_revcomp_left else []),
                *(["--revcomp-right"] if args.mintx_revcomp_right else []),
                "-k",
                str(args.k),
                "-m",
                str(args.min_count),
                "--min-len",
                str(args.min_len),
                "--component-preset",
                mintx_component_preset_for_tool(args, "mintx_readext"),
                "--counter",
                args.mintx_counter,
                "--minimizer-len",
                str(args.mintx_minimizer_len),
                "--buckets",
                str(args.mintx_buckets),
                "--max-bucket-kmers",
                str(args.mintx_max_bucket_kmers),
                "--split-buckets",
                str(args.mintx_split_buckets),
                "--max-split-depth",
                str(args.mintx_max_split_depth),
                "--bucket-overflow",
                args.mintx_bucket_overflow,
                "--merge-fan-in",
                str(args.mintx_merge_fan_in),
                "--readext-k",
                str(args.mintx_readext_k),
                "--readext-min-anchor",
                str(args.mintx_readext_min_anchor),
                "--readext-max-overlap",
                str(args.mintx_readext_max_overlap),
                "--readext-min-support",
                str(args.mintx_readext_min_support),
                "--readext-suffix-min-support",
                str(args.mintx_readext_suffix_min_support),
                "--readext-min-raw-kmer-count",
                str(args.mintx_readext_min_raw_kmer_count),
                "--readext-min-novel-kmer-fraction",
                str(args.mintx_readext_min_novel_kmer_fraction),
                "--readext-max-iters",
                str(args.mintx_readext_max_iters),
                "--readext-max-add-per-side",
                str(args.mintx_readext_max_add_per_side),
                "--readext-min-total-added-bases",
                str(args.mintx_readext_min_total_added_bases),
                "--readext-suffix-max-add-per-side",
                str(args.mintx_readext_suffix_max_add_per_side),
                "--readext-input",
                args.mintx_readext_input,
                "--readext-direction",
                args.mintx_readext_direction,
            ],
        ),
        (
            "rnaspades",
            shutil.which("rnaspades.py"),
            ["rnaspades.py", "--version"],
            [
                "rnaspades.py",
                "-1",
                args.left,
                *([] if not args.right else ["-2", args.right]),
                "-t",
                str(threads),
                "-m",
                str(args.rnaspades_memory_gb),
                "-o",
                str(outdir / "rnaspades"),
            ],
        ),
        (
            "trinity",
            shutil.which("Trinity"),
            ["Trinity", "--version"],
            [
                "Trinity",
                "--seqType",
                "fq",
                "--left",
                args.left,
                *([] if not args.right else ["--right", args.right]),
                "--CPU",
                str(threads),
                "--max_memory",
                args.trinity_max_memory,
                *(["--no_salmon"] if args.trinity_no_salmon else []),
                "--output",
                str(outdir / "trinity"),
            ],
        ),
        (
            "rnabloom",
            rnabloom_exe,
            [rnabloom_exe or "rnabloom", "--version"],
            rnabloom_cmd,
        ),
        (
            "translig",
            translig_exe,
            [translig_exe or args.translig_bin, "-v"],
            translig_cmd,
        ),
    ]


def build_translig_command(args: argparse.Namespace, outdir: Path, executable: str) -> list[str]:
    cmd = [
        executable,
        "-s",
        args.translig_read_type,
        "-p",
        "pair" if args.right else "single",
    ]
    if args.right:
        cmd.extend(["-l", args.left, "-r", args.right])
    else:
        cmd.extend(["-u", args.left])
    cmd.extend(["-o", str(outdir / "translig"), "-t", str(args.min_len), "-k", str(args.k)])
    for extra in args.translig_extra:
        cmd.extend(shlex.split(extra))
    return cmd


def run_boundary_join_candidate_sweep(
    args: argparse.Namespace,
    run_dir: Path,
) -> dict[str, str]:
    sweep_path = mintx_component_boundary_join_candidate_sweep_path(
        mintx_component_boundary_join_candidate_sweep_output_value(args),
        run_dir,
        "mintx",
    )
    if sweep_path is None:
        return {}

    candidate_path = mintx_component_boundary_join_candidates_path(
        mintx_component_boundary_join_candidate_output_value(args),
        run_dir,
        "mintx",
    )
    records_path = run_dir / "mintx.component_boundary_join_candidate_records.tsv"
    log_path = run_dir / "mintx.component_boundary_join_candidate_sweep.log"
    result = {
        "boundary_join_candidate_sweep_status": "",
        "boundary_join_candidate_sweep": str(sweep_path),
        "boundary_join_candidate_sweep_candidates": str(candidate_path or ""),
        "boundary_join_candidate_sweep_records": str(records_path),
        "boundary_join_candidate_sweep_truth_status": "",
        "boundary_join_candidate_sweep_truth_eval": "",
        "boundary_join_candidate_sweep_truth_per_record": "",
        "boundary_join_candidate_sweep_truth_log": "",
        "boundary_join_candidate_sweep_truth_command": "",
        "boundary_join_candidate_sweep_log": str(log_path),
        "boundary_join_candidate_sweep_command": "",
    }
    if candidate_path is None or not candidate_path.exists():
        result["boundary_join_candidate_sweep_status"] = "missing_candidates"
        log_path.write_text(f"missing boundary-join candidate FASTA: {candidate_path}\n")
        return result

    per_record_path = None
    if args.truth:
        truth_result = run_boundary_join_candidate_truth_eval(args, run_dir, candidate_path)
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
        args.mintx_component_boundary_join_candidate_sweep_thresholds,
        "--threshold",
        str(args.mintx_component_boundary_join_min_local_fit_abundance_fraction),
    ]
    if per_record_path is not None:
        cmd.extend(["--per-record", str(per_record_path)])
    if args.mintx_component_boundary_join_candidate_sweep_observed:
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
            args.mintx_component_boundary_join_min_local_fit_abundance_fraction,
        )
    )
    return result


def run_boundary_join_candidate_truth_eval(
    args: argparse.Namespace,
    run_dir: Path,
    candidate_path: Path,
) -> dict[str, str]:
    eval_path = run_dir / "mintx.component_boundary_join_candidates.eval.tsv"
    per_record_path = run_dir / "mintx.component_boundary_join_candidates.per_record.tsv"
    log_path = run_dir / "mintx.component_boundary_join_candidates.evaluate_sim.log"
    cmd = [
        "python3",
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        args.truth,
        "--assembly",
        str(candidate_path),
        "--out",
        str(eval_path),
        "--per-record-out",
        str(per_record_path),
        "-k",
        str(args.eval_k or args.k),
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


def run_source_sink_candidate_eval(
    args: argparse.Namespace,
    run_dir: Path,
) -> dict[str, str]:
    candidate_path = mintx_component_source_sink_candidates_path(
        mintx_component_source_sink_candidate_output_value(args),
        run_dir,
        "mintx",
    )
    if candidate_path is None:
        return {}
    records_path = mintx_component_source_sink_candidate_records_path(
        mintx_component_source_sink_candidate_records_output_value(args),
        run_dir,
        "mintx",
    )

    eval_path = run_dir / "mintx.source_sink_candidates.eval.tsv"
    per_transcript_path = run_dir / "mintx.source_sink_candidates.per_transcript.tsv"
    per_record_path = run_dir / "mintx.source_sink_candidates.per_record.tsv"
    log_path = run_dir / "mintx.source_sink_candidates.evaluate_sim.log"
    result = {
        "source_sink_candidate_status": "",
        "source_sink_candidates": str(candidate_path),
        "source_sink_candidate_eval_status": "",
        "source_sink_candidate_eval": str(eval_path),
        "source_sink_candidate_per_transcript": str(per_transcript_path),
        "source_sink_candidate_per_record": str(per_record_path),
        "source_sink_candidate_eval_log": str(log_path),
        "source_sink_candidate_eval_command": "",
        "source_sink_candidate_records": str(records_path) if records_path else "",
        "source_sink_candidate_records_status": "",
        "source_sink_candidate_records_component_relation": str(
            run_dir / "mintx.source_sink_candidates.component_relation.tsv"
        )
        if records_path
        else "",
        "source_sink_candidate_records_terminal_tail_handoff": str(
            run_dir / "mintx.source_sink_terminal_tail_handoff.tsv"
        )
        if records_path
        else "",
        "source_sink_candidate_records_terminal_tail_read_support": str(
            run_dir / "mintx.source_sink_terminal_tail_read_support.tsv"
        )
        if records_path
        else "",
        "source_sink_candidate_records_component_relation_status": "",
    }
    if not candidate_path.exists():
        result["source_sink_candidate_status"] = "missing_candidates"
        log_path.write_text(f"missing source-sink candidate FASTA: {candidate_path}\n")
        return result

    result["source_sink_candidate_status"] = "ok"
    result.update(prefix_keys(assembly_stats(candidate_path), "source_sink_candidate_"))
    if records_path is not None:
        if records_path.exists():
            result["source_sink_candidate_records_status"] = "ok"
            result.update(
                source_sink_candidate_record_metrics(
                    records_path,
                    run_dir / "mintx.component_paths.fa",
                    run_dir / "mintx.source_sink_candidates.component_relation.tsv",
                    run_dir / "mintx.source_sink_terminal_tail_handoff.tsv",
                    int(getattr(args, "k", 0) or 0),
                )
            )
            result.update(
                source_sink_terminal_tail_read_support_metrics(
                    args,
                    run_dir / "mintx.source_sink_terminal_tail_handoff.tsv",
                    run_dir / "mintx.source_sink_terminal_tail_read_support.tsv",
                )
            )
        else:
            result["source_sink_candidate_records_status"] = "missing_records"
    if not getattr(args, "truth", None):
        result["source_sink_candidate_eval_status"] = "missing_truth"
        return result

    cmd = [
        "python3",
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        args.truth,
        "--assembly",
        str(candidate_path),
        "--out",
        str(eval_path),
        "--per-transcript-out",
        str(per_transcript_path),
        "--per-record-out",
        str(per_record_path),
        "-k",
        str(args.eval_k or args.k),
    ]
    result["source_sink_candidate_eval_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["source_sink_candidate_eval_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["source_sink_candidate_eval_status"] = "ok"
    result.update(prefix_keys(read_metric_tsv(eval_path), "source_sink_candidate_eval_"))
    return result


def source_sink_candidate_record_metrics(
    path: Path,
    component_fasta_path: Path | None = None,
    relation_out: Path | None = None,
    terminal_tail_handoff_out: Path | None = None,
    k: int = 0,
) -> dict[str, str]:
    rows = read_tsv_rows(path)
    statuses = Counter(row.get("status", "") or "missing_status" for row in rows)
    result = {"source_sink_candidate_records_rows": str(len(rows))}
    for status in [
        "selected_similar",
        "missing_baseline",
        "pair_rejected",
        "pair_rescued",
        "envelope_rejected",
        "terminal_supported",
        "terminal_rejected",
        "missing_status",
    ]:
        result[f"source_sink_candidate_records_{status}"] = str(statuses.get(status, 0))
    for field in [
        "source_terminal_supported",
        "sink_terminal_supported",
        "terminal_supported",
        "terminal_graph_fill",
        "strict_edge_supported",
        "selected_similar",
    ]:
        result[f"source_sink_candidate_records_{field}_true"] = str(
            sum(1 for row in rows if row.get(field) == "true")
        )
    if component_fasta_path is not None:
        result.update(
            source_sink_candidate_component_relation_metrics(
                rows,
                component_fasta_path,
                relation_out,
                terminal_tail_handoff_out,
                k,
            )
        )
    return result


def source_sink_candidate_component_relation_metrics(
    rows: list[dict[str, str]],
    component_fasta_path: Path,
    relation_out: Path | None,
    terminal_tail_handoff_out: Path | None = None,
    k: int = 0,
) -> dict[str, str]:
    result = {
        "source_sink_candidate_records_component_relation_status": "",
        "source_sink_candidate_records_with_sequence": str(
            sum(1 for row in rows if row.get("sequence"))
        ),
    }
    if not any(row.get("sequence") for row in rows):
        result["source_sink_candidate_records_component_relation_status"] = "missing_sequence"
        return result
    if not component_fasta_path.exists():
        result["source_sink_candidate_records_component_relation_status"] = (
            "missing_component_fasta"
        )
        return result

    component_records = read_fasta_records(component_fasta_path)
    relation_rows: list[dict[str, str]] = []
    contained = 0
    uncontained = 0
    max_shared_fraction = 0.0
    max_component_shared_fraction = 0.0
    by_status: dict[str, dict[str, float | int]] = {}
    relation_counts: Counter[str] = Counter()
    status_relation_counts: dict[str, Counter[str]] = {}
    terminal_tail_handoff_rows: list[dict[str, str]] = []
    terminal_restore_records = 0
    terminal_restore_bases = 0
    terminal_restore_tail_kmer_windows = 0
    terminal_restore_k_possible_records = 0
    terminal_restore_short_tail_records = 0
    for row in rows:
        status = row.get("status", "") or "missing_status"
        sequence = (row.get("sequence") or "").upper()
        relation = best_component_relation(sequence, component_records, k)
        relation_name = str(relation["relation"])
        relation_counts[relation_name] += 1
        status_relation_counts.setdefault(status, Counter())[relation_name] += 1
        candidate_only_bases = int(relation["candidate_only_bases"])
        component_only_bases = int(relation["component_only_bases"])
        candidate_length_delta_bases = int(relation["candidate_length_delta_bases"])
        terminal_restore_bases_for_row = int(relation["terminal_restore_bases"])
        terminal_restore_tail_kmer_windows_for_row = int(
            relation["terminal_restore_tail_kmer_windows"]
        )
        terminal_restore_sequence = str(relation["terminal_restore_sequence"])
        terminal_restore_possible = terminal_restore_bases_for_row > 0
        terminal_restore_k_possible = terminal_restore_tail_kmer_windows_for_row > 0
        relation_rows.append(
            {
                "candidate_idx": row.get("candidate_idx", ""),
                "status": status,
                "component_id": row.get("component_id", ""),
                "path": row.get("path", ""),
                "sequence_bases": str(len(sequence)),
                "best_component_record_idx": relation["record_idx"],
                "best_component_name": relation["name"],
                "relation": relation_name,
                "shared_bases": str(relation["shared_bases"]),
                "shared_fraction": format_number(relation["shared_fraction"]),
                "component_shared_fraction": format_number(
                    relation["component_shared_fraction"]
                ),
                "candidate_only_bases": str(candidate_only_bases),
                "component_only_bases": str(component_only_bases),
                "candidate_length_delta_bases": str(candidate_length_delta_bases),
                "terminal_restore_side": str(relation["terminal_restore_side"]),
                "terminal_restore_bases": str(terminal_restore_bases_for_row),
                "terminal_restore_tail_kmer_windows": str(
                    terminal_restore_tail_kmer_windows_for_row
                ),
                "terminal_restore_k_possible": (
                    "true" if terminal_restore_k_possible else "false"
                ),
                "terminal_restore_sequence": terminal_restore_sequence,
                "component_bases": str(relation["component_bases"]),
                "component_header": relation["header"],
            }
        )
        status_summary = by_status.setdefault(
            status,
            {
                "contained": 0,
                "uncontained": 0,
                "max_shared_fraction": 0.0,
                "max_component_shared_fraction": 0.0,
                "candidate_only_bases": 0,
                "component_only_bases": 0,
                "candidate_longer_records": 0,
                "component_longer_records": 0,
                "terminal_restore_records": 0,
                "terminal_restore_bases": 0,
                "terminal_restore_tail_kmer_windows": 0,
                "terminal_restore_k_possible_records": 0,
                "terminal_restore_short_tail_records": 0,
            },
        )
        max_shared_fraction = max(max_shared_fraction, relation["shared_fraction"])
        max_component_shared_fraction = max(
            max_component_shared_fraction, relation["component_shared_fraction"]
        )
        status_summary["max_shared_fraction"] = max(
            float(status_summary["max_shared_fraction"]), relation["shared_fraction"]
        )
        status_summary["max_component_shared_fraction"] = max(
            float(status_summary["max_component_shared_fraction"]),
            relation["component_shared_fraction"],
        )
        status_summary["candidate_only_bases"] = (
            int(status_summary["candidate_only_bases"]) + candidate_only_bases
        )
        status_summary["component_only_bases"] = (
            int(status_summary["component_only_bases"]) + component_only_bases
        )
        if candidate_length_delta_bases > 0:
            status_summary["candidate_longer_records"] = (
                int(status_summary["candidate_longer_records"]) + 1
            )
        elif candidate_length_delta_bases < 0:
            status_summary["component_longer_records"] = (
                int(status_summary["component_longer_records"]) + 1
            )
        if relation_name in {"equal", "contained"}:
            contained += 1
            status_summary["contained"] = int(status_summary["contained"]) + 1
        else:
            uncontained += 1
            status_summary["uncontained"] = int(status_summary["uncontained"]) + 1
        if terminal_restore_possible:
            terminal_restore_records += 1
            terminal_restore_bases += terminal_restore_bases_for_row
            terminal_restore_tail_kmer_windows += terminal_restore_tail_kmer_windows_for_row
            status_summary["terminal_restore_records"] = (
                int(status_summary["terminal_restore_records"]) + 1
            )
            status_summary["terminal_restore_bases"] = (
                int(status_summary["terminal_restore_bases"])
                + terminal_restore_bases_for_row
            )
            status_summary["terminal_restore_tail_kmer_windows"] = (
                int(status_summary["terminal_restore_tail_kmer_windows"])
                + terminal_restore_tail_kmer_windows_for_row
            )
            if terminal_restore_k_possible:
                terminal_restore_k_possible_records += 1
                status_summary["terminal_restore_k_possible_records"] = (
                    int(status_summary["terminal_restore_k_possible_records"]) + 1
                )
            else:
                terminal_restore_short_tail_records += 1
                status_summary["terminal_restore_short_tail_records"] = (
                    int(status_summary["terminal_restore_short_tail_records"]) + 1
                )
            terminal_tail_handoff_rows.append(
                {
                    "candidate_idx": row.get("candidate_idx", ""),
                    "status": status,
                    "component_id": row.get("component_id", ""),
                    "path": row.get("path", ""),
                    "best_component_record_idx": str(relation["record_idx"]),
                    "best_component_name": str(relation["name"]),
                    "tail_side": str(relation["terminal_restore_side"]),
                    "tail_bases": str(terminal_restore_bases_for_row),
                    "tail_kmer_windows": str(terminal_restore_tail_kmer_windows_for_row),
                    "tail_k_possible": "true" if terminal_restore_k_possible else "false",
                    "handoff_class": (
                        "solid_tail_restore_candidate"
                        if terminal_restore_k_possible
                        else "short_tail_read_pair"
                    ),
                    "tail_sequence": terminal_restore_sequence,
                    "candidate_sequence": sequence,
                    "component_sequence_bases": str(relation["component_bases"]),
                    "candidate_sequence_bases": str(len(sequence)),
                }
            )

    if relation_out is not None:
        relation_out.parent.mkdir(parents=True, exist_ok=True)
        with relation_out.open("w", newline="") as handle:
            fieldnames = [
                "candidate_idx",
                "status",
                "component_id",
                "path",
                "sequence_bases",
                "best_component_record_idx",
                "best_component_name",
                "relation",
                "shared_bases",
                "shared_fraction",
                "component_shared_fraction",
                "candidate_only_bases",
                "component_only_bases",
                "candidate_length_delta_bases",
                "terminal_restore_side",
                "terminal_restore_bases",
                "terminal_restore_tail_kmer_windows",
                "terminal_restore_k_possible",
                "terminal_restore_sequence",
                "component_bases",
                "component_header",
            ]
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(relation_rows)

    if terminal_tail_handoff_out is not None:
        terminal_tail_handoff_out.parent.mkdir(parents=True, exist_ok=True)
        with terminal_tail_handoff_out.open("w", newline="") as handle:
            fieldnames = [
                "candidate_idx",
                "status",
                "component_id",
                "path",
                "best_component_record_idx",
                "best_component_name",
                "tail_side",
                "tail_bases",
                "tail_kmer_windows",
                "tail_k_possible",
                "handoff_class",
                "tail_sequence",
                "candidate_sequence",
                "component_sequence_bases",
                "candidate_sequence_bases",
            ]
            writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
            writer.writeheader()
            writer.writerows(terminal_tail_handoff_rows)

    result["source_sink_candidate_records_component_relation_status"] = "ok"
    result["source_sink_candidate_records_component_relation_k"] = str(k)
    if terminal_tail_handoff_out is not None:
        result["source_sink_candidate_records_terminal_tail_handoff"] = str(
            terminal_tail_handoff_out
        )
    result["source_sink_candidate_records_terminal_tail_handoff_records"] = str(
        len(terminal_tail_handoff_rows)
    )
    result["source_sink_candidate_records_terminal_tail_handoff_short_tail_records"] = str(
        sum(
            1
            for row in terminal_tail_handoff_rows
            if row.get("handoff_class") == "short_tail_read_pair"
        )
    )
    result[
        "source_sink_candidate_records_terminal_tail_handoff_solid_tail_candidate_records"
    ] = str(
        sum(
            1
            for row in terminal_tail_handoff_rows
            if row.get("handoff_class") == "solid_tail_restore_candidate"
        )
    )
    result["source_sink_candidate_records_contained_by_component_records"] = str(contained)
    result["source_sink_candidate_records_uncontained_by_component_records"] = str(uncontained)
    result["source_sink_candidate_records_terminal_restore_component_records"] = str(
        terminal_restore_records
    )
    result["source_sink_candidate_records_terminal_restore_bases"] = str(
        terminal_restore_bases
    )
    result["source_sink_candidate_records_terminal_restore_tail_kmer_windows"] = str(
        terminal_restore_tail_kmer_windows
    )
    result[
        "source_sink_candidate_records_terminal_restore_k_possible_component_records"
    ] = str(terminal_restore_k_possible_records)
    result[
        "source_sink_candidate_records_terminal_restore_short_tail_component_records"
    ] = str(terminal_restore_short_tail_records)
    result["source_sink_candidate_records_max_component_shared_fraction"] = format_number(
        max_shared_fraction
    )
    result[
        "source_sink_candidate_records_max_component_record_shared_fraction"
    ] = format_number(max_component_shared_fraction)
    for relation in [
        "equal",
        "contained",
        "contains_component",
        "shared_prefix",
        "shared_suffix",
        "terminal_overlap",
        "none",
        "missing_sequence",
    ]:
        result[f"source_sink_candidate_records_{relation}_component_records"] = str(
            relation_counts.get(relation, 0)
        )
    for status in [
        "selected_similar",
        "pair_rejected",
        "pair_rescued",
        "terminal_supported",
        "terminal_rejected",
    ]:
        summary = by_status.get(status, {})
        result[
            f"source_sink_candidate_records_{status}_contained_by_component_records"
        ] = str(int(summary.get("contained", 0)))
        result[
            f"source_sink_candidate_records_{status}_uncontained_by_component_records"
        ] = str(int(summary.get("uncontained", 0)))
        result[
            f"source_sink_candidate_records_{status}_max_component_shared_fraction"
        ] = format_number(float(summary.get("max_shared_fraction", 0.0)))
        result[
            f"source_sink_candidate_records_{status}_max_component_record_shared_fraction"
        ] = format_number(float(summary.get("max_component_shared_fraction", 0.0)))
        result[f"source_sink_candidate_records_{status}_candidate_only_bases"] = str(
            int(summary.get("candidate_only_bases", 0))
        )
        result[f"source_sink_candidate_records_{status}_component_only_bases"] = str(
            int(summary.get("component_only_bases", 0))
        )
        result[
            f"source_sink_candidate_records_{status}_candidate_longer_component_records"
        ] = str(int(summary.get("candidate_longer_records", 0)))
        result[
            f"source_sink_candidate_records_{status}_component_longer_candidate_records"
        ] = str(int(summary.get("component_longer_records", 0)))
        result[
            f"source_sink_candidate_records_{status}_terminal_restore_component_records"
        ] = str(int(summary.get("terminal_restore_records", 0)))
        result[f"source_sink_candidate_records_{status}_terminal_restore_bases"] = str(
            int(summary.get("terminal_restore_bases", 0))
        )
        result[
            f"source_sink_candidate_records_{status}_terminal_restore_tail_kmer_windows"
        ] = str(int(summary.get("terminal_restore_tail_kmer_windows", 0)))
        result[
            f"source_sink_candidate_records_{status}_terminal_restore_k_possible_component_records"
        ] = str(int(summary.get("terminal_restore_k_possible_records", 0)))
        result[
            f"source_sink_candidate_records_{status}_terminal_restore_short_tail_component_records"
        ] = str(int(summary.get("terminal_restore_short_tail_records", 0)))
        for relation in [
            "equal",
            "contained",
            "contains_component",
            "shared_prefix",
            "shared_suffix",
            "terminal_overlap",
            "none",
            "missing_sequence",
        ]:
            result[
                f"source_sink_candidate_records_{status}_{relation}_component_records"
            ] = str(status_relation_counts.get(status, Counter()).get(relation, 0))
    return result


def read_fasta_records(path: Path) -> list[tuple[str, str, str]]:
    records: list[tuple[str, str, str]] = []
    header = ""
    parts: list[str] = []

    def finish_record() -> None:
        nonlocal header, parts
        if not header:
            return
        name = header.split()[0] if header.split() else header
        records.append((name, header, "".join(parts).upper()))
        header = ""
        parts = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish_record()
                header = line[1:]
            else:
                parts.append(line)
    finish_record()
    return records


def best_component_relation(
    sequence: str,
    component_records: list[tuple[str, str, str]],
    k: int = 0,
) -> dict[str, str | int | float]:
    if not sequence:
        return empty_component_relation("missing_sequence")
    best = empty_component_relation("none")
    best_score = (-1, -1.0, -1, -1)
    relation_rank = {
        "equal": 5,
        "contained": 4,
        "contains_component": 3,
        "shared_prefix": 2,
        "shared_suffix": 2,
        "terminal_overlap": 2,
        "none": 1,
    }
    for index, (name, header, component_sequence) in enumerate(component_records, start=1):
        relation = "none"
        shared_bases = 0
        if sequence == component_sequence:
            relation = "equal"
            shared_bases = len(sequence)
        elif sequence in component_sequence:
            relation = "contained"
            shared_bases = len(sequence)
        elif component_sequence and component_sequence in sequence:
            relation = "contains_component"
            shared_bases = len(component_sequence)
        else:
            relation, shared_bases = best_partial_shared_relation(sequence, component_sequence)
        shared_fraction = shared_bases / len(sequence) if sequence else 0.0
        score = (
            relation_rank[relation],
            shared_fraction,
            shared_bases,
            len(component_sequence),
        )
        if score > best_score:
            best_score = score
            best = {
                "record_idx": str(index),
                "name": name,
                "header": header,
                "relation": relation,
                "shared_bases": shared_bases,
                "shared_fraction": shared_fraction,
                "component_shared_fraction": (
                    shared_bases / len(component_sequence) if component_sequence else 0.0
                ),
                "candidate_only_bases": len(sequence) - shared_bases,
                "component_only_bases": len(component_sequence) - shared_bases,
                "candidate_length_delta_bases": len(sequence) - len(component_sequence),
                **terminal_restore_relation_fields(sequence, component_sequence, k),
                "component_bases": len(component_sequence),
            }
    return best


def empty_component_relation(relation: str) -> dict[str, str | int | float]:
    return {
        "record_idx": "",
        "name": "",
        "header": "",
        "relation": relation,
        "shared_bases": 0,
        "shared_fraction": 0.0,
        "component_shared_fraction": 0.0,
        "candidate_only_bases": 0,
        "component_only_bases": 0,
        "candidate_length_delta_bases": 0,
        "terminal_restore_side": "",
        "terminal_restore_bases": 0,
        "terminal_restore_tail_kmer_windows": 0,
        "terminal_restore_sequence": "",
        "component_bases": 0,
    }


def terminal_restore_relation_fields(
    sequence: str,
    component_sequence: str,
    k: int,
) -> dict[str, str | int]:
    if not sequence or not component_sequence or len(sequence) <= len(component_sequence):
        return {
            "terminal_restore_side": "",
            "terminal_restore_bases": 0,
            "terminal_restore_tail_kmer_windows": 0,
            "terminal_restore_sequence": "",
        }
    tail = ""
    side = ""
    if sequence.startswith(component_sequence):
        side = "suffix"
        tail = sequence[len(component_sequence) :]
    elif sequence.endswith(component_sequence):
        side = "prefix"
        tail = sequence[: len(sequence) - len(component_sequence)]
    if not tail:
        return {
            "terminal_restore_side": "",
            "terminal_restore_bases": 0,
            "terminal_restore_tail_kmer_windows": 0,
            "terminal_restore_sequence": "",
        }
    tail_kmer_windows = max(0, len(tail) - k + 1) if k > 0 else 0
    return {
        "terminal_restore_side": side,
        "terminal_restore_bases": len(tail),
        "terminal_restore_tail_kmer_windows": tail_kmer_windows,
        "terminal_restore_sequence": tail,
    }


def source_sink_terminal_tail_read_support_metrics(
    args: argparse.Namespace,
    handoff_path: Path,
    out_path: Path,
) -> dict[str, str]:
    min_anchor = int(
        getattr(args, "mintx_source_sink_terminal_tail_read_support_min_anchor", 20)
        or 20
    )
    max_anchor = int(
        getattr(args, "mintx_source_sink_terminal_tail_read_support_max_anchor", 60)
        or 60
    )
    min_support = int(
        getattr(args, "mintx_source_sink_terminal_tail_read_support_min_support", 1)
        or 1
    )
    result = {
        "source_sink_candidate_records_terminal_tail_read_support": str(out_path),
        "source_sink_candidate_records_terminal_tail_read_support_status": "",
        "source_sink_candidate_records_terminal_tail_read_support_rows": "0",
        "source_sink_candidate_records_terminal_tail_read_support_supported_rows": "0",
        "source_sink_candidate_records_terminal_tail_read_support_supported_bases": "0",
        "source_sink_candidate_records_terminal_tail_read_support_short_tail_supported_rows": "0",
        "source_sink_candidate_records_terminal_tail_read_support_pair_rescued_supported_rows": "0",
        "source_sink_candidate_records_terminal_tail_read_support_max_bridge_reads": "0",
        "source_sink_candidate_records_terminal_tail_read_support_min_anchor": str(
            min_anchor
        ),
        "source_sink_candidate_records_terminal_tail_read_support_max_anchor": str(
            max_anchor
        ),
        "source_sink_candidate_records_terminal_tail_read_support_min_support": str(
            min_support
        ),
    }
    if not handoff_path.exists():
        result["source_sink_candidate_records_terminal_tail_read_support_status"] = (
            "missing_handoff"
        )
        return result
    handoff_rows = read_tsv_rows(handoff_path)
    if not handoff_rows:
        write_tsv_rows(out_path, [], SOURCE_SINK_TERMINAL_TAIL_READ_SUPPORT_FIELDS)
        result["source_sink_candidate_records_terminal_tail_read_support_status"] = "no_rows"
        return result
    if not getattr(args, "left", None):
        result["source_sink_candidate_records_terminal_tail_read_support_status"] = (
            "missing_reads"
        )
        return result
    reads = read_oriented_read_sequences_for_compare(args)
    support_rows = [
        source_sink_terminal_tail_read_support_row(
            row,
            reads,
            min_anchor,
            max_anchor,
            min_support,
        )
        for row in handoff_rows
    ]
    write_tsv_rows(out_path, support_rows, SOURCE_SINK_TERMINAL_TAIL_READ_SUPPORT_FIELDS)
    supported = [
        row
        for row in support_rows
        if row.get("bridge_read_supported") == "true"
    ]
    result["source_sink_candidate_records_terminal_tail_read_support_status"] = "ok"
    result["source_sink_candidate_records_terminal_tail_read_support_rows"] = str(
        len(support_rows)
    )
    result["source_sink_candidate_records_terminal_tail_read_support_supported_rows"] = str(
        len(supported)
    )
    result["source_sink_candidate_records_terminal_tail_read_support_supported_bases"] = str(
        sum(parse_int_value(row.get("tail_bases", "")) for row in supported)
    )
    result[
        "source_sink_candidate_records_terminal_tail_read_support_short_tail_supported_rows"
    ] = str(
        sum(
            1
            for row in supported
            if row.get("handoff_class") == "short_tail_read_pair"
        )
    )
    result[
        "source_sink_candidate_records_terminal_tail_read_support_pair_rescued_supported_rows"
    ] = str(sum(1 for row in supported if row.get("status") == "pair_rescued"))
    result["source_sink_candidate_records_terminal_tail_read_support_max_bridge_reads"] = str(
        max(
            (parse_int_value(row.get("best_bridge_read_matches", "")) for row in support_rows),
            default=0,
        )
    )
    return result


SOURCE_SINK_TERMINAL_TAIL_READ_SUPPORT_FIELDS = [
    "candidate_idx",
    "status",
    "best_component_name",
    "tail_side",
    "tail_bases",
    "handoff_class",
    "configured_min_anchor",
    "configured_max_anchor",
    "configured_min_support",
    "best_anchor",
    "best_bridge_read_matches",
    "bridge_read_supported",
    "best_bridge_sequence",
    "tail_sequence",
    "candidate_sequence_bases",
]


def source_sink_terminal_tail_read_support_row(
    row: dict[str, str],
    reads: list[str],
    min_anchor: int,
    max_anchor: int,
    min_support: int,
) -> dict[str, str]:
    tail = (row.get("tail_sequence") or "").upper()
    candidate = (row.get("candidate_sequence") or "").upper()
    side = row.get("tail_side", "")
    tail_bases = len(tail)
    best_anchor = 0
    best_support = 0
    best_bridge_sequence = ""
    if tail and candidate and side in {"prefix", "suffix"}:
        component_bases = max(0, len(candidate) - tail_bases)
        max_effective_anchor = min(max_anchor, component_bases)
        for anchor in range(max(1, min_anchor), max_effective_anchor + 1):
            bridge = source_sink_terminal_tail_bridge_sequence(
                candidate,
                tail_bases,
                side,
                anchor,
            )
            if not bridge:
                continue
            support = sum(1 for read in reads if bridge in read)
            if support > best_support or (
                support == best_support and anchor > best_anchor
            ):
                best_anchor = anchor
                best_support = support
                best_bridge_sequence = bridge
    return {
        "candidate_idx": row.get("candidate_idx", ""),
        "status": row.get("status", ""),
        "best_component_name": row.get("best_component_name", ""),
        "tail_side": side,
        "tail_bases": str(tail_bases),
        "handoff_class": row.get("handoff_class", ""),
        "configured_min_anchor": str(min_anchor),
        "configured_max_anchor": str(max_anchor),
        "configured_min_support": str(min_support),
        "best_anchor": str(best_anchor),
        "best_bridge_read_matches": str(best_support),
        "bridge_read_supported": "true" if best_support >= min_support else "false",
        "best_bridge_sequence": best_bridge_sequence,
        "tail_sequence": tail,
        "candidate_sequence_bases": str(len(candidate)),
    }


def source_sink_terminal_tail_bridge_sequence(
    candidate: str,
    tail_bases: int,
    side: str,
    anchor: int,
) -> str:
    if tail_bases <= 0 or anchor <= 0 or len(candidate) < tail_bases + anchor:
        return ""
    if side == "suffix":
        return candidate[-(tail_bases + anchor) :]
    if side == "prefix":
        return candidate[: tail_bases + anchor]
    return ""


def read_oriented_read_sequences_for_compare(args: argparse.Namespace) -> list[str]:
    reads = [
        orient_read_for_compare(seq, args.mintx_revcomp_left)
        for seq in read_fastx_sequences_for_compare(Path(args.left))
        if is_acgt_sequence(seq)
    ]
    if args.right:
        reads.extend(
            orient_read_for_compare(seq, args.mintx_revcomp_right)
            for seq in read_fastx_sequences_for_compare(Path(args.right))
            if is_acgt_sequence(seq)
        )
    return reads


def read_fastx_sequences_for_compare(path: Path) -> list[str]:
    return list(iter_fastx_sequences_for_compare(path))


def iter_fastx_sequences_for_compare(path: Path):
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return
        handle.seek(0)
        if first.startswith("@"):
            yield from iter_fastq_sequences_for_compare(handle)
        else:
            yield from iter_fasta_sequences_for_compare(handle)


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fasta_sequences_for_compare(handle) -> list[str]:
    return list(iter_fasta_sequences_for_compare(handle))


def iter_fasta_sequences_for_compare(handle):
    parts: list[str] = []

    def finish_record() -> str | None:
        nonlocal parts
        if parts:
            record = "".join(parts).upper()
            parts = []
            return record
        return None

    for raw_line in handle:
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            record = finish_record()
            if record is not None:
                yield record
        else:
            parts.append(line)
    record = finish_record()
    if record is not None:
        yield record


def read_fastq_sequences_for_compare(handle) -> list[str]:
    return list(iter_fastq_sequences_for_compare(handle))


def iter_fastq_sequences_for_compare(handle):
    while True:
        name = handle.readline()
        if not name:
            break
        seq = handle.readline()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            break
        yield seq.strip().upper()


def orient_read_for_compare(seq: str, revcomp: bool) -> str:
    seq = seq.upper()
    return reverse_complement_for_compare(seq) if revcomp else seq


def reverse_complement_for_compare(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1].upper()


def is_acgt_sequence(seq: str) -> bool:
    return bool(seq) and all(base in "ACGT" for base in seq.upper())


def iter_valid_fastx_sequences_for_compare(path: Path):
    for seq in iter_fastx_sequences_for_compare(path):
        if is_acgt_sequence(seq):
            yield seq


def write_tsv_rows(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def parse_int_value(value: str | None) -> int:
    if value in (None, ""):
        return 0
    try:
        return int(float(value))
    except ValueError:
        return 0


def terminal_overlap_len(left: str, right: str) -> int:
    max_len = min(len(left), len(right))
    for length in range(max_len, 0, -1):
        if left.endswith(right[:length]):
            return length
    return 0


def best_partial_shared_relation(left: str, right: str) -> tuple[str, int]:
    candidates = [
        ("terminal_overlap", terminal_overlap_len(left, right)),
        ("terminal_overlap", terminal_overlap_len(right, left)),
        ("shared_prefix", common_prefix_len(left, right)),
        ("shared_suffix", common_suffix_len(left, right)),
    ]
    relation, bases = max(candidates, key=lambda item: item[1])
    if bases == 0:
        return "none", 0
    return relation, bases


def common_prefix_len(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    for index in range(limit):
        if left[index] != right[index]:
            return index
    return limit


def common_suffix_len(left: str, right: str) -> int:
    limit = min(len(left), len(right))
    for index in range(1, limit + 1):
        if left[-index] != right[-index]:
            return index - 1
    return limit


def boundary_join_candidate_sweep_gate_metrics(
    path: Path,
    threshold: float,
) -> dict[str, str]:
    result = {
        "boundary_join_candidate_sweep_gate_threshold": format_number(threshold),
    }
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


def run_read_terminal_applied_summary(
    args: argparse.Namespace,
    run_dir: Path,
    component_per_record_path: Path | None = None,
    stem: str = "mintx",
) -> dict[str, str]:
    summary_path = mintx_component_read_terminal_applied_summary_path(
        mintx_component_read_terminal_applied_summary_output_value(args),
        run_dir,
        stem,
    )
    if summary_path is None:
        return {}

    applied_path = mintx_component_read_terminal_applied_path(
        mintx_component_read_terminal_applied_output_value(args),
        run_dir,
        stem,
    )
    records_path = run_dir / f"{stem}.component_read_terminal_applied.records.tsv"
    fasta_path = run_dir / f"{stem}.component_read_terminal_applied.fa"
    replacement_path = (
        run_dir / f"{stem}.component_read_terminal_applied.replacement_summary.tsv"
    )
    mate_path = run_dir / f"{stem}.component_read_terminal_applied.mate_summary.tsv"
    mate_relation_path = (
        run_dir / f"{stem}.component_read_terminal_applied.mate_relation_summary.tsv"
    )
    guard_path = (
        run_dir / f"{stem}.component_read_terminal_applied.mate_relation_guard_summary.tsv"
    )
    eval_path = run_dir / f"{stem}.component_read_terminal_applied.eval.tsv"
    per_record_path = run_dir / f"{stem}.component_read_terminal_applied.per_record.tsv"
    log_path = run_dir / f"{stem}.component_read_terminal_applied.summary.log"
    result = {
        "read_terminal_applied_summary_status": "",
        "read_terminal_applied_summary": str(summary_path),
        "read_terminal_applied_summary_applied": str(applied_path or ""),
        "read_terminal_applied_summary_records": str(records_path),
        "read_terminal_applied_summary_fasta": str(fasta_path),
        "read_terminal_applied_summary_replacement": str(replacement_path),
        "read_terminal_applied_summary_mate": str(mate_path),
        "read_terminal_applied_summary_mate_relation": str(mate_relation_path),
        "read_terminal_applied_summary_guard": str(guard_path),
        "read_terminal_applied_summary_truth_status": "",
        "read_terminal_applied_summary_truth_eval": "",
        "read_terminal_applied_summary_truth_per_record": "",
        "read_terminal_applied_summary_truth_log": "",
        "read_terminal_applied_summary_truth_command": "",
        "read_terminal_applied_summary_log": str(log_path),
        "read_terminal_applied_summary_command": "",
        "read_terminal_applied_summary_guard_target": (
            args.mintx_component_read_terminal_applied_summary_guard
        ),
    }
    if applied_path is None or not applied_path.exists():
        result["read_terminal_applied_summary_status"] = "missing_applied"
        log_path.write_text(f"missing read-terminal applied TSV: {applied_path}\n")
        return result

    cmd = read_terminal_applied_summary_command(
        args,
        applied_path,
        summary_path,
        records_path,
        fasta_path,
        replacement_path,
        mate_path,
        mate_relation_path,
        guard_path,
        None,
        component_per_record_path,
    )
    result["read_terminal_applied_summary_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_applied_summary_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    truth_per_record_path = None
    if args.truth:
        if fasta_has_records(fasta_path):
            truth_result = run_read_terminal_applied_truth_eval(
                args,
                fasta_path,
                eval_path,
                per_record_path,
                run_dir / f"{stem}.component_read_terminal_applied.evaluate_sim.log",
            )
            result.update(truth_result)
            if truth_result.get("read_terminal_applied_summary_truth_status") != "ok":
                result["read_terminal_applied_summary_status"] = "truth_failed"
                return result
            truth_per_record_path = per_record_path
        else:
            result["read_terminal_applied_summary_truth_status"] = "no_records"
            result["read_terminal_applied_summary_truth_eval"] = str(eval_path)
            result["read_terminal_applied_summary_truth_per_record"] = str(per_record_path)

    if truth_per_record_path is not None:
        cmd = read_terminal_applied_summary_command(
            args,
            applied_path,
            summary_path,
            records_path,
            fasta_path,
            replacement_path,
            mate_path,
            mate_relation_path,
            guard_path,
            truth_per_record_path,
            component_per_record_path,
        )
        result["read_terminal_applied_summary_command"] = " ".join(cmd)
        proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if proc.returncode != 0:
            result["read_terminal_applied_summary_status"] = "failed"
            log_path.write_text(proc.stdout + proc.stderr)
            return result
        if proc.stdout or proc.stderr:
            log_path.write_text(proc.stdout + proc.stderr)

    result["read_terminal_applied_summary_status"] = "ok"
    result.update(
        read_terminal_applied_summary_metrics(
            summary_path,
            replacement_path,
            guard_path,
            args.mintx_component_read_terminal_applied_summary_guard,
            getattr(
                args,
                "mintx_component_read_terminal_applied_summary_replacement_signal",
                "all_final",
            ),
        )
    )
    return result


def run_read_terminal_mate_union_summary(
    args: argparse.Namespace,
    run_dir: Path,
    applied_result: dict[str, str],
    stem: str = "mintx",
) -> dict[str, str]:
    summary_path = mintx_component_read_terminal_mate_union_summary_path(
        mintx_component_read_terminal_mate_union_summary_output_value(args),
        run_dir,
        stem,
    )
    if summary_path is None:
        return {}

    applied_path = mintx_component_read_terminal_applied_path(
        mintx_component_read_terminal_applied_output_value(args),
        run_dir,
        stem,
    )
    component_fasta_path = run_dir / f"{stem}.component_paths.fa"
    candidates_path = run_dir / f"{stem}.component_read_terminal_mate_union_candidates.tsv"
    fasta_path = run_dir / f"{stem}.component_read_terminal_mate_union_candidates.fa"
    probe_summary_path = (
        run_dir / f"{stem}.component_read_terminal_mate_union_probe.summary.tsv"
    )
    records_path = run_dir / f"{stem}.component_read_terminal_mate_union.records.tsv"
    recommendation_path = (
        run_dir / f"{stem}.component_read_terminal_mate_union.recommendations.tsv"
    )
    eval_path = run_dir / f"{stem}.component_read_terminal_mate_union_candidates.eval.tsv"
    per_record_path = (
        run_dir / f"{stem}.component_read_terminal_mate_union_candidates.per_record.tsv"
    )
    probe_log_path = run_dir / f"{stem}.component_read_terminal_mate_union.probe.log"
    eval_log_path = run_dir / f"{stem}.component_read_terminal_mate_union.evaluate_sim.log"
    log_path = run_dir / f"{stem}.component_read_terminal_mate_union.summary.log"
    result = {
        "read_terminal_mate_union_summary_status": "",
        "read_terminal_mate_union_summary": str(summary_path),
        "read_terminal_mate_union_candidates": str(candidates_path),
        "read_terminal_mate_union_fasta": str(fasta_path),
        "read_terminal_mate_union_probe_summary": str(probe_summary_path),
        "read_terminal_mate_union_records": str(records_path),
        "read_terminal_mate_union_recommendations": str(recommendation_path),
        "read_terminal_mate_union_component_fasta": str(component_fasta_path),
        "read_terminal_mate_union_applied": str(applied_path or ""),
        "read_terminal_mate_union_probe_status": "",
        "read_terminal_mate_union_probe_log": str(probe_log_path),
        "read_terminal_mate_union_probe_command": "",
        "read_terminal_mate_union_candidate_truth_status": "",
        "read_terminal_mate_union_candidate_truth_eval": "",
        "read_terminal_mate_union_candidate_truth_per_record": "",
        "read_terminal_mate_union_candidate_truth_log": "",
        "read_terminal_mate_union_candidate_truth_command": "",
        "read_terminal_mate_union_summary_log": str(log_path),
        "read_terminal_mate_union_summary_command": "",
    }
    if applied_path is None or not applied_path.exists():
        result["read_terminal_mate_union_summary_status"] = "missing_applied"
        log_path.write_text(f"missing read-terminal applied TSV: {applied_path}\n")
        return result
    if not component_fasta_path.exists():
        result["read_terminal_mate_union_summary_status"] = "missing_component_fasta"
        log_path.write_text(f"missing component FASTA: {component_fasta_path}\n")
        return result

    cmd = read_terminal_mate_union_probe_command(
        args,
        applied_path,
        component_fasta_path,
        candidates_path,
        fasta_path,
        probe_summary_path,
    )
    result["read_terminal_mate_union_probe_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_mate_union_probe_status"] = "failed"
        result["read_terminal_mate_union_summary_status"] = "probe_failed"
        probe_log_path.write_text(proc.stdout + proc.stderr)
        return result
    result["read_terminal_mate_union_probe_status"] = "ok"
    if proc.stdout or proc.stderr:
        probe_log_path.write_text(proc.stdout + proc.stderr)

    if not getattr(args, "truth", None):
        result["read_terminal_mate_union_summary_status"] = "missing_truth"
        log_path.write_text("mate-union candidate/source summary requires --truth\n")
        return result
    if not fasta_has_records(fasta_path):
        result["read_terminal_mate_union_summary_status"] = "no_candidates"
        result["read_terminal_mate_union_candidate_truth_status"] = "no_records"
        result["read_terminal_mate_union_candidate_truth_eval"] = str(eval_path)
        result["read_terminal_mate_union_candidate_truth_per_record"] = str(
            per_record_path
        )
        return result

    truth_result = run_read_terminal_mate_union_candidate_truth_eval(
        args,
        fasta_path,
        eval_path,
        per_record_path,
        eval_log_path,
    )
    result.update(truth_result)
    if truth_result.get("read_terminal_mate_union_candidate_truth_status") != "ok":
        result["read_terminal_mate_union_summary_status"] = "truth_failed"
        return result

    source_per_record_raw = applied_result.get(
        "read_terminal_applied_summary_truth_per_record", ""
    )
    source_per_record = Path(source_per_record_raw) if source_per_record_raw else None
    if (
        applied_result.get("read_terminal_applied_summary_truth_status") != "ok"
        or source_per_record is None
        or not source_per_record.exists()
    ):
        result["read_terminal_mate_union_summary_status"] = "missing_source_truth"
        log_path.write_text(
            "missing read-terminal applied per-record truth TSV for source rows\n"
        )
        return result

    cmd = read_terminal_mate_union_summary_command(
        args,
        candidates_path,
        per_record_path,
        source_per_record,
        summary_path,
        records_path,
        recommendation_path,
    )
    result["read_terminal_mate_union_summary_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_mate_union_summary_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    result["read_terminal_mate_union_summary_status"] = "ok"
    result.update(
        read_terminal_mate_union_summary_metrics(summary_path, recommendation_path)
    )
    return result


def read_terminal_mate_union_rescue_replay_base_assembly_path(
    args: argparse.Namespace,
    run_dir: Path,
    final_assembly_path: Path | None,
    stem: str = "mintx",
) -> tuple[str, Path | None]:
    mode = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_base_assembly",
        "final",
    )
    if mode in (None, ""):
        mode = "final"
    if mode == "primary-output":
        return mode, run_dir / f"{stem}.fa"
    if mode == "component-paths":
        return mode, run_dir / f"{stem}.component_paths.fa"
    if mode != "final":
        raise ValueError(f"unknown mate-union replay base assembly mode: {mode}")
    return mode, final_assembly_path


def run_read_terminal_mate_union_rescue_replay(
    args: argparse.Namespace,
    run_dir: Path,
    assembly_path: Path | None,
    mate_union_result: dict[str, str],
    read_terminal_candidate_summary: dict[str, str] | None = None,
    baseline_result: dict[str, object] | None = None,
    stem: str = "mintx",
) -> dict[str, str]:
    replay_path = mintx_component_read_terminal_mate_union_rescue_replay_path(
        getattr(args, "mintx_component_read_terminal_mate_union_rescue_replay", None),
        run_dir,
        stem,
    )
    if replay_path is None:
        return {}

    base_assembly_mode, base_assembly_path = (
        read_terminal_mate_union_rescue_replay_base_assembly_path(
            args,
            run_dir,
            assembly_path,
            stem,
        )
    )
    records_raw = mate_union_result.get("read_terminal_mate_union_records", "")
    records_path = Path(records_raw) if records_raw else None
    candidates_raw = mate_union_result.get("read_terminal_mate_union_candidates", "")
    candidates_path = Path(candidates_raw) if candidates_raw else None
    recommendations_raw = mate_union_result.get(
        "read_terminal_mate_union_recommendations", ""
    )
    recommendations_path = Path(recommendations_raw) if recommendations_raw else None
    summary_path = (
        run_dir / f"{stem}.component_read_terminal_mate_union_rescue_replay.summary.tsv"
    )
    selected_records_path = (
        run_dir
        / f"{stem}.component_read_terminal_mate_union_rescue_replay.selected_records.tsv"
    )
    selected_candidates_path = (
        run_dir
        / f"{stem}.component_read_terminal_mate_union_rescue_replay.selected_candidates.tsv"
    )
    log_path = run_dir / f"{stem}.component_read_terminal_mate_union_rescue_replay.log"
    eval_path = run_dir / f"{stem}.component_read_terminal_mate_union_rescue_replay.eval.tsv"
    per_record_path = (
        run_dir / f"{stem}.component_read_terminal_mate_union_rescue_replay.per_record.tsv"
    )
    per_transcript_path = (
        run_dir / f"{stem}.component_read_terminal_mate_union_rescue_replay.per_transcript.tsv"
    )
    eval_log_path = (
        run_dir / f"{stem}.component_read_terminal_mate_union_rescue_replay.evaluate_sim.log"
    )
    result = {
        "read_terminal_mate_union_rescue_replay_status": "",
        "read_terminal_mate_union_rescue_replay": str(replay_path),
        "read_terminal_mate_union_rescue_replay_as_assembly": "false",
        "read_terminal_mate_union_rescue_replay_as_assembly_gate": getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_gate",
            "materialized",
        ),
        "read_terminal_mate_union_rescue_replay_as_assembly_gate_status": "",
        "read_terminal_mate_union_rescue_replay_base_assembly_mode": (
            base_assembly_mode
        ),
        "read_terminal_mate_union_rescue_replay_base_assembly": str(
            base_assembly_path or ""
        ),
        "read_terminal_mate_union_rescue_replay_records": str(records_path or ""),
        "read_terminal_mate_union_rescue_replay_candidates": str(
            candidates_path or ""
        ),
        "read_terminal_mate_union_rescue_replay_recommendations": str(
            recommendations_path or ""
        ),
        "read_terminal_mate_union_rescue_replay_summary": str(summary_path),
        "read_terminal_mate_union_rescue_replay_selected_records": str(
            selected_records_path
        ),
        "read_terminal_mate_union_rescue_replay_selected_candidates": str(
            selected_candidates_path
        ),
        "read_terminal_mate_union_rescue_replay_eval_status": "",
        "read_terminal_mate_union_rescue_replay_eval": str(eval_path),
        "read_terminal_mate_union_rescue_replay_per_record": str(per_record_path),
        "read_terminal_mate_union_rescue_replay_per_transcript": str(
            per_transcript_path
        ),
        "read_terminal_mate_union_rescue_replay_eval_log": str(eval_log_path),
        "read_terminal_mate_union_rescue_replay_eval_command": "",
        "read_terminal_mate_union_rescue_replay_log": str(log_path),
        "read_terminal_mate_union_rescue_replay_command": "",
    }
    if base_assembly_path is None or not base_assembly_path.exists():
        result["read_terminal_mate_union_rescue_replay_status"] = (
            "missing_base_assembly"
        )
        log_path.write_text(f"missing base assembly: {base_assembly_path}\n")
        return result
    if records_path is None or not records_path.exists():
        result["read_terminal_mate_union_rescue_replay_status"] = "missing_records"
        log_path.write_text(f"missing mate-union records TSV: {records_path}\n")
        return result
    if candidates_path is None or not candidates_path.exists():
        result["read_terminal_mate_union_rescue_replay_status"] = "missing_candidates"
        log_path.write_text(f"missing mate-union candidate TSV: {candidates_path}\n")
        return result
    require_recommendation = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_require_recommendation",
        False,
    )
    if require_recommendation and (
        recommendations_path is None or not recommendations_path.exists()
    ):
        result["read_terminal_mate_union_rescue_replay_status"] = (
            "missing_recommendation"
        )
        log_path.write_text(
            f"missing mate-union recommendation TSV: {recommendations_path}\n"
        )
        return result

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("materialize_read_terminal_mate_union_rescue.py")),
        "--records",
        str(records_path),
        "--candidates",
        str(candidates_path),
        "--assembly",
        str(base_assembly_path),
        "--out",
        str(replay_path),
        "--summary-out",
        str(summary_path),
        "--selected-records-out",
        str(selected_records_path),
        "--selected-candidates-out",
        str(selected_candidates_path),
    ]
    if recommendations_path is not None and recommendations_path.exists():
        cmd.extend(["--recommendation", str(recommendations_path)])
    if require_recommendation:
        cmd.append("--require-recommendation")
    select_mode = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_select",
        "one-ended-branch-risk-rescue",
    )
    if select_mode == "one-ended-branch-risk-rescue":
        cmd.append("--select-one-ended-branch-risk-rescue")
    elif select_mode == "all-union-candidates":
        cmd.append("--select-all-union-candidates")
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_allow_exact_duplicates",
        False,
    ):
        cmd.append("--allow-exact-duplicates")
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records",
        False,
    ):
        cmd.append("--stitch-input-assembly-records")
        cmd.extend(
            [
                "--stitch-input-assembly-records-min-overlap",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_records_min_overlap",
                        100,
                    )
                ),
            ]
        )
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates",
        False,
    ):
        read_terminal_records_raw = ""
        if read_terminal_candidate_summary is not None:
            read_terminal_records_raw = read_terminal_candidate_summary.get(
                "read_terminal_candidate_summary_records", ""
            )
        read_terminal_records_path = (
            Path(read_terminal_records_raw)
            if read_terminal_records_raw
            else run_dir / "mintx.component_read_terminal_candidates.records.tsv"
        )
        if not read_terminal_records_path.exists():
            result["read_terminal_mate_union_rescue_replay_status"] = (
                "missing_read_terminal_stitch_candidates"
            )
            log_path.write_text(
                "missing read-terminal candidate records TSV: "
                f"{read_terminal_records_path}\n"
            )
            return result
        cmd.extend(
            [
                "--stitch-input-assembly-read-terminal-candidates",
                str(read_terminal_records_path),
                "--stitch-input-assembly-read-terminal-candidates-min-overlap",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_overlap",
                        100,
                    )
                ),
                "--stitch-input-assembly-read-terminal-candidates-min-source-mean-cov",
                f"{getattr(args, 'mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_mean_cov', 9.0):.12g}",
                "--stitch-input-assembly-read-terminal-candidates-min-source-bridge-support-sum",
                f"{getattr(args, 'mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_min_source_bridge_support_sum', 1.0):.12g}",
            ]
        )
        for status in getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_stitch_input_assembly_read_terminal_candidates_status",
            [],
        ):
            cmd.extend(
                [
                    "--stitch-input-assembly-read-terminal-candidates-status",
                    status,
                ]
            )
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates",
        False,
    ):
        cmd.append("--stitch-appended-candidates")
        cmd.extend(
            [
                "--stitch-appended-candidates-min-overlap",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_min_overlap",
                        25,
                    )
                ),
            ]
        )
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records",
        False,
    ):
        cmd.append("--stitch-appended-candidates-with-assembly-records")
        cmd.extend(
            [
                "--stitch-appended-candidates-with-assembly-records-min-overlap",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_assembly_records_min_overlap",
                        25,
                    )
                ),
            ]
        )
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_stitch_appended_candidates_with_component_path_records",
        False,
    ):
        component_paths = run_dir / "mintx.component_paths.fa"
        cmd.extend(["--stitch-appended-candidates-extra-assembly", str(component_paths)])
    min_component_records = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_component_records",
        None,
    )
    if min_component_records is not None:
        cmd.extend(
            [
                "--min-materialize-candidate-contains-component-records",
                f"{min_component_records:.12g}",
            ]
        )
    min_extra_records = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_extra_component_records",
        None,
    )
    if min_extra_records is not None:
        cmd.extend(
            [
                "--min-materialize-candidate-contains-extra-component-records",
                f"{min_extra_records:.12g}",
            ]
        )
    min_extra_anchor_score = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_min_candidate_contains_extra_anchor_score",
        None,
    )
    if min_extra_anchor_score is not None:
        cmd.extend(
            [
                "--min-materialize-candidate-contains-extra-anchor-score",
                f"{min_extra_anchor_score:.12g}",
            ]
        )
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_output_records",
        False,
    ):
        if getattr(args, "left", ""):
            cmd.extend(["--terminal-kmer-extend-left", str(args.left)])
        if getattr(args, "right", ""):
            cmd.extend(["--terminal-kmer-extend-right", str(args.right)])
        cmd.extend(
            [
                "--terminal-kmer-extend-k",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_k",
                        DEFAULT_TERMINAL_KMER_EXTEND_K,
                    )
                ),
                "--terminal-kmer-extend-min-count",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_count",
                        2,
                    )
                ),
                "--terminal-kmer-extend-max-add-per-side",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side",
                        DEFAULT_TERMINAL_KMER_EXTEND_MAX_ADD_PER_SIDE,
                    )
                ),
                "--terminal-kmer-extend-min-record-bases",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_record_bases",
                        0,
                    )
                ),
            ]
        )
        min_total_add_bases = getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_total_add_bases",
            None,
        )
        if min_total_add_bases is not None:
            cmd.extend(
                [
                    "--terminal-kmer-extend-min-total-add-bases",
                    str(min_total_add_bases),
                ]
            )
        if getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_new_contained_records",
            False,
        ):
            cmd.append("--terminal-kmer-extend-reject-new-contained-records")
            fallback_max_add = getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_fallback_max_add_per_side",
                0,
            )
            if fallback_max_add:
                cmd.extend(
                    [
                        "--terminal-kmer-extend-reject-fallback-max-add-per-side",
                        str(fallback_max_add),
                    ]
                )
        high_overlap_fraction = getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_fraction",
            0.0,
        )
        if high_overlap_fraction:
            cmd.extend(
                [
                    "--terminal-kmer-extend-reject-high-overlap-fraction",
                    str(high_overlap_fraction),
                    "--terminal-kmer-extend-reject-high-overlap-min-bases",
                    str(
                        getattr(
                            args,
                            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_min_bases",
                            0,
                        )
                    ),
                ]
            )
        if getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_append",
            False,
        ):
            cmd.append("--terminal-kmer-extend-append")
        if getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_extend_require_both_sides",
            False,
        ):
            cmd.append("--terminal-kmer-extend-require-both-sides")
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records",
        False,
    ):
        cmd.append("--terminal-kmer-restitch-records")
        cmd.extend(
            [
                "--terminal-kmer-restitch-min-overlap",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_min_overlap",
                        50,
                    )
                ),
            ]
        )
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_records",
        False,
    ):
        cmd.append("--terminal-kmer-restitch-extend-records")
        cmd.extend(
            [
                "--terminal-kmer-restitch-extend-max-add-per-side",
                str(
                    getattr(
                        args,
                        "mintx_component_read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_max_add_per_side",
                        DEFAULT_TERMINAL_KMER_RESTITCH_EXTEND_MAX_ADD_PER_SIDE,
                    )
                ),
            ]
        )
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_terminal_kmer_contained_output_records",
        False,
    ):
        cmd.append("--drop-terminal-kmer-contained-output-records")
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_path_overlap_alternative_output_records",
        False,
    ):
        cmd.append("--drop-path-overlap-alternative-output-records")
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_tail_alternative_output_records",
        False,
    ):
        cmd.append("--drop-tail-alternative-output-records")
    if getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records",
        False,
    ):
        cmd.append("--drop-contained-output-records")
        min_bases = getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_output_records_min_bases",
            None,
        )
        if min_bases is not None:
            cmd.extend(["--drop-contained-output-records-min-bases", str(min_bases)])
    near_duplicate_max_diffs = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_near_duplicate_output_records_max_diffs",
        None,
    )
    if near_duplicate_max_diffs is not None and near_duplicate_max_diffs > 0:
        cmd.extend(
            [
                "--drop-near-duplicate-output-records-max-diffs",
                str(near_duplicate_max_diffs),
            ]
        )
        near_duplicate_min_bases = getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_near_duplicate_output_records_min_bases",
            None,
        )
        if near_duplicate_min_bases is not None:
            cmd.extend(
                [
                    "--drop-near-duplicate-output-records-min-bases",
                    str(near_duplicate_min_bases),
                ]
            )
    contained_rich_min_fraction = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_rich_replay_records_min_contained_fraction",
        None,
    )
    if contained_rich_min_fraction is not None and contained_rich_min_fraction > 0.0:
        cmd.extend(
            [
                "--drop-contained-rich-replay-records-min-contained-fraction",
                f"{contained_rich_min_fraction:.12g}",
            ]
        )
        contained_rich_min_bases = getattr(
            args,
            "mintx_component_read_terminal_mate_union_rescue_replay_drop_contained_rich_replay_records_min_bases",
            None,
        )
        if contained_rich_min_bases is not None:
            cmd.extend(
                [
                    "--drop-contained-rich-replay-records-min-bases",
                    str(contained_rich_min_bases),
                ]
            )

    result["read_terminal_mate_union_rescue_replay_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_mate_union_rescue_replay_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    summary_row = first_tsv_row(summary_path)
    if summary_row is None:
        result["read_terminal_mate_union_rescue_replay_status"] = "missing_summary"
        return result
    result["read_terminal_mate_union_rescue_replay_status"] = "ok"
    result.update(
        prefix_keys(summary_row, "read_terminal_mate_union_rescue_replay_")
    )
    if getattr(args, "truth", None) and replay_path.exists():
        eval_cmd = [
            sys.executable,
            str(Path(__file__).with_name("evaluate_sim.py")),
            "--truth",
            args.truth,
            "--assembly",
            str(replay_path),
            "--out",
            str(eval_path),
            "--per-record-out",
            str(per_record_path),
            "--per-transcript-out",
            str(per_transcript_path),
            "-k",
            str(args.eval_k or args.k),
        ]
        result["read_terminal_mate_union_rescue_replay_eval_command"] = " ".join(
            eval_cmd
        )
        eval_proc = subprocess.run(
            eval_cmd,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
        )
        if eval_proc.returncode != 0:
            result["read_terminal_mate_union_rescue_replay_eval_status"] = "failed"
            eval_log_path.write_text(eval_proc.stdout + eval_proc.stderr)
            return result
        if eval_proc.stdout or eval_proc.stderr:
            eval_log_path.write_text(eval_proc.stdout + eval_proc.stderr)
        result["read_terminal_mate_union_rescue_replay_eval_status"] = "ok"
        result.update(
            prefix_keys(
                read_metric_tsv(eval_path),
                "read_terminal_mate_union_rescue_replay_eval_",
            )
        )
    if read_terminal_mate_union_rescue_replay_as_assembly_allowed(
        args,
        result,
        baseline_result,
        replay_path,
    ):
        result["read_terminal_mate_union_rescue_replay_as_assembly"] = "true"
        result["_assembly_override"] = str(replay_path)
    return result


def read_terminal_mate_union_rescue_replay_as_assembly_allowed(
    args: argparse.Namespace,
    result: dict[str, str],
    baseline_result: dict[str, object] | None,
    replay_path: Path,
) -> bool:
    if not getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly",
        False,
    ):
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "not_requested"
        )
        return False
    if result.get("read_terminal_mate_union_rescue_replay_status") != "ok":
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "replay_not_ok"
        )
        return False
    if read_terminal_mate_union_rescue_replay_output_change_count(result) <= 0:
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "no_output_changes"
        )
        return False
    if not replay_path.exists():
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "missing_replay_fasta"
        )
        return False

    gate = getattr(
        args,
        "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_gate",
        "materialized",
    )
    result["read_terminal_mate_union_rescue_replay_as_assembly_gate"] = gate
    if gate == "materialized":
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "passed_materialized"
        )
        return True
    if gate != "eval-safe":
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            f"unknown_gate:{gate}"
        )
        return False
    return read_terminal_mate_union_rescue_replay_eval_safe_gate(
        args,
        result,
        baseline_result,
    )


def read_terminal_mate_union_rescue_replay_output_change_count(
    result: dict[str, str],
) -> int:
    keys = [
        "read_terminal_mate_union_rescue_replay_appended_records",
        "read_terminal_mate_union_rescue_replay_input_assembly_stitched_records",
        "read_terminal_mate_union_rescue_replay_read_terminal_input_stitched_records",
        "read_terminal_mate_union_rescue_replay_stitched_candidate_records",
        "read_terminal_mate_union_rescue_replay_assembly_stitched_records",
        "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records",
        "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records",
        "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_records",
        "read_terminal_mate_union_rescue_replay_contained_output_pruned_records",
    ]
    return sum(parse_int_value(result.get(key, "0")) for key in keys)


def read_terminal_mate_union_rescue_replay_eval_safe_gate(
    args: argparse.Namespace,
    result: dict[str, str],
    baseline_result: dict[str, object] | None,
) -> bool:
    if not getattr(args, "truth", None):
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "missing_truth"
        )
        return False
    if result.get("read_terminal_mate_union_rescue_replay_eval_status") != "ok":
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "replay_eval_not_ok"
        )
        return False
    if baseline_result is None or baseline_result.get("eval_status") != "ok":
        result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
            "baseline_eval_not_ok"
        )
        return False

    checks = [
        (
            "full_plus",
            "eval_full_interval_or_truth_contained_recall",
            "read_terminal_mate_union_rescue_replay_eval_full_interval_or_truth_contained_recall",
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_full_plus_delta",
                0.0,
            ),
            None,
        ),
        (
            "partial_or_full",
            "eval_partial_or_full_transcript_recall",
            "read_terminal_mate_union_rescue_replay_eval_partial_or_full_transcript_recall",
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_partial_or_full_delta",
                0.0,
            ),
            None,
        ),
        (
            "mean_coverage",
            "eval_mean_transcript_coverage",
            "read_terminal_mate_union_rescue_replay_eval_mean_transcript_coverage",
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_mean_coverage_delta",
                0.0,
            ),
            None,
        ),
        (
            "kmer_recall",
            "eval_kmer_recall",
            "read_terminal_mate_union_rescue_replay_eval_kmer_recall",
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_min_kmer_recall_delta",
                0.0,
            ),
            None,
        ),
        (
            "precision",
            "eval_kmer_precision",
            "read_terminal_mate_union_rescue_replay_eval_kmer_precision",
            -getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_precision_loss",
                0.0,
            ),
            None,
        ),
        (
            "uncontained",
            "eval_uncontained_contigs",
            "read_terminal_mate_union_rescue_replay_eval_uncontained_contigs",
            None,
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase",
                0.0,
            ),
        ),
        (
            "path_chimeric_rate",
            "eval_path_chimeric_rate",
            "read_terminal_mate_union_rescue_replay_eval_path_chimeric_rate",
            None,
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase",
                0.0,
            ),
        ),
    ]
    deltas: dict[str, float] = {}
    for label, baseline_key, replay_key, min_delta, max_delta in checks:
        baseline_value = float_metric(baseline_result, baseline_key)
        replay_value = float_metric(result, replay_key)
        if baseline_value is None or replay_value is None:
            result[
                "read_terminal_mate_union_rescue_replay_as_assembly_gate_status"
            ] = f"missing_metric:{label}"
            return False
        delta = replay_value - baseline_value
        deltas[label] = delta
        result[
            f"read_terminal_mate_union_rescue_replay_as_assembly_delta_{label}"
        ] = format_number(delta)
        if min_delta is not None and delta < float(min_delta):
            result[
                "read_terminal_mate_union_rescue_replay_as_assembly_gate_status"
            ] = f"failed_{label}_delta"
            return False
        if max_delta is not None and delta > float(max_delta):
            result[
                "read_terminal_mate_union_rescue_replay_as_assembly_gate_status"
            ] = f"failed_{label}_delta"
            return False

    full_plus_delta = deltas.get("full_plus", 0.0)
    ratio_checks = [
        (
            "uncontained_per_full_plus",
            "uncontained",
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_uncontained_increase_per_full_plus_delta",
                0.0,
            ),
        ),
        (
            "path_chimeric_rate_per_full_plus",
            "path_chimeric_rate",
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_rescue_replay_as_assembly_max_path_chimeric_rate_increase_per_full_plus_delta",
                0.0,
            ),
        ),
    ]
    for label, delta_label, max_ratio in ratio_checks:
        if not max_ratio or deltas.get(delta_label, 0.0) <= 0.0:
            continue
        if full_plus_delta <= 0.0:
            result[
                "read_terminal_mate_union_rescue_replay_as_assembly_gate_status"
            ] = f"failed_{label}_delta"
            return False
        ratio = deltas[delta_label] / full_plus_delta
        result[
            f"read_terminal_mate_union_rescue_replay_as_assembly_delta_{label}"
        ] = format_number(ratio)
        if ratio > float(max_ratio):
            result[
                "read_terminal_mate_union_rescue_replay_as_assembly_gate_status"
            ] = f"failed_{label}_delta"
            return False

    result["read_terminal_mate_union_rescue_replay_as_assembly_gate_status"] = (
        "passed_eval_safe"
    )
    return True


def float_metric(values: dict[str, object], key: str) -> float | None:
    value = values.get(key)
    if not is_number(value):
        return None
    return float(value)


def run_swissprot_read_terminal_candidate_annotation(
    args: argparse.Namespace,
    run_dir: Path,
    assembly_path: Path | None,
    candidate_summary_result: dict[str, str],
) -> dict[str, str]:
    if not mintx_swissprot_component_candidate_auto_requested(args):
        return {}
    if not mintx_swissprot_candidate_summary_output_value(args):
        return {}

    fasta_raw = candidate_summary_result.get("read_terminal_candidate_summary_fasta", "")
    fasta_path = Path(fasta_raw) if fasta_raw else None
    summary_path = run_dir / "mintx.component_read_terminal_candidates.swissprot.candidates.tsv"
    primary_evidence_path = (
        run_dir / "mintx.component_read_terminal_candidates.swissprot.primary.tsv"
    )
    log_path = run_dir / "mintx.component_read_terminal_candidates.swissprot.log"
    candidate_label = "component_read_terminal_candidates"
    result = {
        "swissprot_read_terminal_candidate_annotation_status": "",
        "swissprot_read_terminal_candidate_annotation_fasta": str(fasta_path or ""),
        "swissprot_read_terminal_candidate_annotation_summary": str(summary_path),
        "swissprot_read_terminal_candidate_annotation_primary_evidence": str(
            primary_evidence_path
        ),
        "swissprot_read_terminal_candidate_annotation_log": str(log_path),
        "swissprot_read_terminal_candidate_annotation_command": "",
    }
    if assembly_path is None or not assembly_path.exists():
        result["swissprot_read_terminal_candidate_annotation_status"] = (
            "missing_base_assembly"
        )
        log_path.write_text(f"missing base assembly: {assembly_path}\n")
        return result
    if fasta_path is None or not fasta_path.exists():
        result["swissprot_read_terminal_candidate_annotation_status"] = "missing_fasta"
        log_path.write_text(f"missing read-terminal candidate FASTA: {fasta_path}\n")
        return result
    if not fasta_has_records(fasta_path):
        result["swissprot_read_terminal_candidate_annotation_status"] = "no_records"
        log_path.write_text(f"empty read-terminal candidate FASTA: {fasta_path}\n")
        return result

    cmd = [
        args.mintx_bin,
        "swissprot",
        "annotate",
        "--query",
        str(assembly_path),
        "--mode",
        mintx_swissprot_guide_mode(args),
        "--evidence-out",
        str(primary_evidence_path),
        "--candidate-fasta",
        f"{candidate_label}={fasta_path}",
        "--candidate-summary",
        str(summary_path),
        "--diamond-bin",
        getattr(args, "mintx_diamond_bin", "diamond"),
        "--diamond-threads",
        str(getattr(args, "mintx_swissprot_diamond_threads", 1)),
        "--top-hit-min-bitscore-margin",
        str(getattr(args, "mintx_swissprot_top_hit_min_bitscore_margin", 5.0)),
    ]
    db_dir = getattr(args, "mintx_db_dir", None)
    if db_dir:
        cmd.extend(["--db-dir", db_dir])
    swissprot_fasta = getattr(args, "mintx_swissprot_fasta", None)
    if swissprot_fasta:
        cmd.extend(["--swissprot-fasta", swissprot_fasta])
    swissprot_release = getattr(args, "mintx_swissprot_release", None)
    if swissprot_release:
        cmd.extend(["--swissprot-release", swissprot_release])
    swissprot_url = getattr(args, "mintx_swissprot_url", None)
    if swissprot_url:
        cmd.extend(["--swissprot-url", swissprot_url])
    if getattr(args, "mintx_no_auto_download_db", False):
        cmd.append("--no-auto-download-db")

    result["swissprot_read_terminal_candidate_annotation_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["swissprot_read_terminal_candidate_annotation_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    result["swissprot_read_terminal_candidate_annotation_status"] = "ok"
    result["swissprot_extra_candidate_1_label"] = candidate_label
    result["swissprot_extra_candidate_1_query"] = str(fasta_path)
    result["swissprot_extra_candidate_summary_1_label"] = "read_terminal"
    result["swissprot_extra_candidate_summary_1_path"] = str(summary_path)
    return result


def run_swissprot_candidate_summary_calibration(
    args: argparse.Namespace,
    run_dir: Path,
    report_row: dict[str, object],
) -> dict[str, str]:
    calibration_path = mintx_swissprot_candidate_summary_calibration_path(
        getattr(args, "mintx_swissprot_candidate_summary_calibration", None),
        run_dir,
        "mintx",
    )
    if calibration_path is None:
        return {}

    candidate_summary_sources = swissprot_candidate_summary_sources(
        args,
        run_dir,
        report_row,
    )
    candidate_summary_source_text = ";".join(
        f"{label}={path}" for label, path in candidate_summary_sources
    )
    records_path = run_dir / "mintx.swissprot_candidate_summary.records.tsv"
    strata_path = run_dir / "mintx.swissprot_candidate_summary.strata.tsv"
    gates_path = run_dir / "mintx.swissprot_candidate_summary.gates.tsv"
    recommendation_path = (
        run_dir / "mintx.swissprot_candidate_summary.recommendations.tsv"
    )
    truth_dir = run_dir / "mintx.swissprot_candidate_summary.truth"
    log_path = run_dir / "mintx.swissprot_candidate_summary.calibration.log"
    result = {
        "swissprot_candidate_calibration_status": "",
        "swissprot_candidate_calibration": str(calibration_path),
        "swissprot_candidate_calibration_source": candidate_summary_source_text,
        "swissprot_candidate_calibration_records": str(records_path),
        "swissprot_candidate_calibration_strata": str(strata_path),
        "swissprot_candidate_calibration_gates": str(gates_path),
        "swissprot_candidate_calibration_recommendations": str(recommendation_path),
        "swissprot_candidate_calibration_truth_status": "",
        "swissprot_candidate_calibration_truth_eval_count": "",
        "swissprot_candidate_calibration_truth_dir": str(truth_dir),
        "swissprot_candidate_calibration_log": str(log_path),
        "swissprot_candidate_calibration_command": "",
        "swissprot_candidate_calibration_truth_command": "",
    }
    if not candidate_summary_sources:
        result["swissprot_candidate_calibration_status"] = "missing_summary"
        log_path.write_text("missing Swiss-Prot candidate summary\n")
        return result

    per_record_specs: list[tuple[str, Path]] = []
    if getattr(args, "truth", None):
        truth_result = run_swissprot_candidate_truth_evals(
            args,
            run_dir,
            report_row,
            truth_dir,
        )
        per_record_specs = truth_result.pop("_per_record_specs", [])  # type: ignore[assignment]
        result.update(truth_result)
        if truth_result.get("swissprot_candidate_calibration_truth_status") == "failed":
            result["swissprot_candidate_calibration_status"] = "truth_failed"
            return result

    cmd = swissprot_candidate_summary_calibration_command(
        args,
        candidate_summary_sources,
        calibration_path,
        records_path,
        strata_path,
        gates_path,
        recommendation_path,
        per_record_specs,
        swissprot_candidate_record_annotation_specs(report_row),
    )
    result["swissprot_candidate_calibration_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["swissprot_candidate_calibration_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    result["swissprot_candidate_calibration_status"] = "ok"
    result.update(
        swissprot_candidate_calibration_metrics(
            calibration_path,
            recommendation_path,
        )
    )
    return result


def swissprot_candidate_summary_sources(
    args: argparse.Namespace,
    run_dir: Path,
    report_row: dict[str, object],
) -> list[tuple[str, Path]]:
    sources: list[tuple[str, Path]] = []
    report_path = str(report_row.get("report_swissprot_candidate_summary", "") or "")
    if report_path:
        sources.append(("mintx", Path(report_path)))
    else:
        path = mintx_swissprot_candidate_summary_path(
            mintx_swissprot_candidate_summary_output_value(args),
            run_dir,
            "mintx",
        )
        if path is not None:
            sources.append(("mintx", path))

    pattern = re.compile(r"^swissprot_extra_candidate_summary_(\d+)_path$")
    indexes: set[int] = set()
    for key in report_row:
        match = pattern.match(str(key))
        if match:
            indexes.add(int(match.group(1)))
    for index in sorted(indexes):
        raw_path = str(
            report_row.get(f"swissprot_extra_candidate_summary_{index}_path", "") or ""
        )
        if not raw_path:
            continue
        label = str(
            report_row.get(f"swissprot_extra_candidate_summary_{index}_label", "")
            or f"extra_{index}"
        )
        sources.append((label, Path(raw_path)))

    return [(label, path) for label, path in sources if path.exists()]


def swissprot_candidate_summary_calibration_command(
    args: argparse.Namespace,
    candidate_summary_sources: list[tuple[str, Path]],
    calibration_path: Path,
    records_path: Path,
    strata_path: Path,
    gates_path: Path,
    recommendation_path: Path,
    per_record_specs: list[tuple[str, Path]],
    record_annotation_specs: list[tuple[str, Path]] | None = None,
) -> list[str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_swissprot_candidate_summary.py")),
        *[f"{label}={path}" for label, path in candidate_summary_sources],
        "--out",
        str(calibration_path),
        "--records-out",
        str(records_path),
        "--strata-out",
        str(strata_path),
        "--gate-summary-out",
        str(gates_path),
        "--recommendation-out",
        str(recommendation_path),
        "--min-truth-supported-recall",
        f"{args.mintx_swissprot_candidate_summary_min_truth_supported_recall:.12g}",
        "--min-truth-uncontained-drop-rate",
        f"{args.mintx_swissprot_candidate_summary_min_truth_uncontained_drop_rate:.12g}",
        "--min-truth-supported-total",
        str(args.mintx_swissprot_candidate_summary_min_truth_supported_total),
        "--min-truth-uncontained-total",
        str(args.mintx_swissprot_candidate_summary_min_truth_uncontained_total),
        "--replay-compare-preset",
        getattr(args, "mintx_swissprot_candidate_summary_replay_preset", "default"),
    ]
    for field in args.mintx_swissprot_candidate_summary_gate_field:
        cmd.extend(["--gate-field", field])
    for label, per_record_path in per_record_specs:
        cmd.extend(["--per-record", f"{label}={per_record_path}"])
    for label, annotation_path in record_annotation_specs or []:
        cmd.extend(["--read-terminal-records", f"{label}={annotation_path}"])
    return cmd


def swissprot_candidate_record_annotation_specs(
    report_row: dict[str, object],
) -> list[tuple[str, Path]]:
    specs: list[tuple[str, Path]] = []
    records_raw = str(report_row.get("read_terminal_candidate_summary_records", "") or "")
    if records_raw:
        records_path = Path(records_raw)
        if records_path.exists():
            specs.append(("read_terminal", records_path))
    return specs


def run_swissprot_candidate_truth_evals(
    args: argparse.Namespace,
    run_dir: Path,
    report_row: dict[str, object],
    truth_dir: Path,
) -> dict[str, object]:
    result: dict[str, object] = {
        "swissprot_candidate_calibration_truth_status": "",
        "swissprot_candidate_calibration_truth_eval_count": "0",
        "swissprot_candidate_calibration_truth_command": "",
        "_per_record_specs": [],
    }
    query_specs = swissprot_candidate_query_specs(report_row)
    if not query_specs:
        result["swissprot_candidate_calibration_truth_status"] = "missing_candidates"
        return result

    truth_dir.mkdir(parents=True, exist_ok=True)
    command_texts: list[str] = []
    per_record_specs: list[tuple[str, Path]] = []
    logs: list[str] = []
    eval_count = 0
    for index, (label, query_path) in enumerate(query_specs, start=1):
        if not fasta_has_records(query_path):
            continue
        safe_label = safe_path_part(f"{index}_{label}")
        eval_path = truth_dir / f"{safe_label}.eval.tsv"
        per_record_path = truth_dir / f"{safe_label}.per_record.tsv"
        cmd = [
            sys.executable,
            str(Path(__file__).with_name("evaluate_sim.py")),
            "--truth",
            args.truth,
            "--assembly",
            str(query_path),
            "--out",
            str(eval_path),
            "--per-record-out",
            str(per_record_path),
            "-k",
            str(args.eval_k or args.k),
        ]
        command_texts.append(" ".join(cmd))
        proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if proc.stdout or proc.stderr:
            logs.append(proc.stdout + proc.stderr)
        if proc.returncode != 0:
            result["swissprot_candidate_calibration_truth_status"] = "failed"
            result["swissprot_candidate_calibration_truth_command"] = " && ".join(
                command_texts
            )
            (run_dir / "mintx.swissprot_candidate_summary.truth.log").write_text(
                "".join(logs)
            )
            return result
        eval_count += 1
        per_record_specs.append((label, per_record_path))

    if logs:
        (run_dir / "mintx.swissprot_candidate_summary.truth.log").write_text(
            "".join(logs)
        )
    result["swissprot_candidate_calibration_truth_status"] = (
        "ok" if eval_count else "no_records"
    )
    result["swissprot_candidate_calibration_truth_eval_count"] = str(eval_count)
    result["swissprot_candidate_calibration_truth_command"] = " && ".join(command_texts)
    result["_per_record_specs"] = per_record_specs
    return result


def swissprot_candidate_query_specs(
    report_row: dict[str, object],
) -> list[tuple[str, Path]]:
    indexes: set[int] = set()
    count = parse_int_value(
        str(report_row.get("report_swissprot_candidate_annotations", "") or "")
    )
    indexes.update(range(1, count + 1))
    pattern = re.compile(r"^report_swissprot_candidate_(\d+)_query$")
    for key in report_row:
        match = pattern.match(str(key))
        if match:
            indexes.add(int(match.group(1)))

    specs: list[tuple[str, Path]] = []
    for index in sorted(indexes):
        label = str(
            report_row.get(f"report_swissprot_candidate_{index}_label", "") or ""
        )
        query = str(
            report_row.get(f"report_swissprot_candidate_{index}_query", "") or ""
        )
        if not query:
            continue
        specs.append((label or f"candidate_{index}", Path(query)))

    extra_pattern = re.compile(r"^swissprot_extra_candidate_(\d+)_query$")
    extra_indexes: set[int] = set()
    for key in report_row:
        match = extra_pattern.match(str(key))
        if match:
            extra_indexes.add(int(match.group(1)))
    for index in sorted(extra_indexes):
        label = str(report_row.get(f"swissprot_extra_candidate_{index}_label", "") or "")
        query = str(report_row.get(f"swissprot_extra_candidate_{index}_query", "") or "")
        if not query:
            continue
        specs.append((label or f"extra_candidate_{index}", Path(query)))
    return specs


def swissprot_candidate_calibration_metrics(
    calibration_path: Path,
    recommendation_path: Path,
) -> dict[str, str]:
    result: dict[str, str] = {}
    summary_row = first_tsv_row(calibration_path)
    if summary_row is not None:
        for source_key, target_key in [
            ("rows", "rows"),
            ("records_with_hits", "records_with_hits"),
            ("no_hit_records", "no_hit_records"),
            ("strong_unique_records", "strong_unique_records"),
            ("ambiguous_top_hit_records", "ambiguous_top_hit_records"),
            ("discordant_hsps_records", "discordant_hsps_records"),
            ("top_hit_ambiguous_records", "top_hit_ambiguous_records"),
            ("top_subject_monotonic_records", "top_subject_monotonic_records"),
            ("top_frame_consistent_records", "top_frame_consistent_records"),
            ("top_bitscore_median", "top_bitscore_median"),
            ("top_bitscore_margin_median", "top_bitscore_margin_median"),
            ("top_query_cover_fraction_median", "top_query_cover_fraction_median"),
            ("top_query_span_nt_median", "top_query_span_nt_median"),
            ("truth_evaluated_records", "truth_evaluated_records"),
            ("truth_supported_records", "truth_supported_records"),
            ("truth_contained_records", "truth_contained_records"),
            ("contains_truth_records", "contains_truth_records"),
            ("truth_uncontained_records", "truth_uncontained_records"),
            (
                "truth_uncontained_truth_kmer_supported_records",
                "truth_uncontained_truth_kmer_supported_records",
            ),
            (
                "strong_unique_truth_supported_records",
                "strong_unique_truth_supported_records",
            ),
            (
                "strong_unique_truth_uncontained_records",
                "strong_unique_truth_uncontained_records",
            ),
            (
                "ambiguous_top_hit_truth_supported_records",
                "ambiguous_top_hit_truth_supported_records",
            ),
            (
                "ambiguous_top_hit_truth_uncontained_records",
                "ambiguous_top_hit_truth_uncontained_records",
            ),
            (
                "discordant_hsps_truth_supported_records",
                "discordant_hsps_truth_supported_records",
            ),
            (
                "discordant_hsps_truth_uncontained_records",
                "discordant_hsps_truth_uncontained_records",
            ),
            ("no_hit_truth_supported_records", "no_hit_truth_supported_records"),
            ("no_hit_truth_uncontained_records", "no_hit_truth_uncontained_records"),
        ]:
            result[f"swissprot_candidate_calibration_{target_key}"] = summary_row.get(
                source_key, ""
            )

    recommendation_row = preferred_swissprot_recommendation_row(recommendation_path)
    if recommendation_row is not None:
        for source_key, target_key in [
            ("label", "recommended_label"),
            ("source", "recommended_source"),
            ("recommended", "recommended"),
            ("reason", "recommended_reason"),
            ("field", "recommended_field"),
            ("direction", "recommended_direction"),
            ("threshold", "recommended_threshold"),
            ("filter_expression", "recommended_filter_expression"),
            ("compare_variant", "recommended_compare_variant"),
            ("compare_variant_arg", "recommended_compare_variant_arg"),
            ("compare_arg", "recommended_compare_arg"),
            ("panel_arg", "recommended_panel_arg"),
            ("truth_supported_total", "recommended_truth_supported_total"),
            ("truth_supported_kept", "recommended_truth_supported_kept"),
            ("truth_supported_recall", "recommended_truth_supported_recall"),
            ("kept_hit_records", "recommended_kept_hit_records"),
            ("truth_uncontained_total", "recommended_truth_uncontained_total"),
            ("truth_uncontained_dropped", "recommended_truth_uncontained_dropped"),
            ("truth_uncontained_drop_rate", "recommended_truth_uncontained_drop_rate"),
            (
                "truth_uncontained_truth_kmer_supported_dropped",
                "recommended_truth_uncontained_truth_kmer_supported_dropped",
            ),
        ]:
            result[f"swissprot_candidate_calibration_{target_key}"] = (
                recommendation_row.get(source_key, "")
            )
    return result


def preferred_swissprot_recommendation_row(path: Path) -> dict[str, str] | None:
    rows = read_tsv_rows(path)
    if not rows:
        return None
    for row in rows:
        if is_truthy(row.get("recommended", "")):
            return row
    return rows[0]


def is_truthy(value: str | None) -> bool:
    return str(value or "").strip().lower() in {"1", "true", "yes", "y"}


def safe_path_part(value: str) -> str:
    safe = re.sub(r"[^A-Za-z0-9._-]+", "_", value).strip("._-")
    return safe or "candidate"


def run_swissprot_candidate_replay(
    args: argparse.Namespace,
    run_dir: Path,
    assembly_path: Path | None,
    report_row: dict[str, object],
    calibration_result: dict[str, str],
) -> dict[str, str]:
    replay_path = mintx_swissprot_candidate_replay_path(
        getattr(args, "mintx_swissprot_candidate_replay", None),
        run_dir,
        "mintx",
    )
    if replay_path is None:
        return {}

    records_raw = calibration_result.get("swissprot_candidate_calibration_records", "")
    recommendation_raw = calibration_result.get(
        "swissprot_candidate_calibration_recommendations",
        "",
    )
    records_path = Path(records_raw) if records_raw else None
    recommendation_path = Path(recommendation_raw) if recommendation_raw else None
    selected_path = run_dir / "mintx.swissprot_candidate_replay.selected.tsv"
    summary_path = run_dir / "mintx.swissprot_candidate_replay.summary.tsv"
    stitch_audit_path = run_dir / "mintx.swissprot_candidate_replay.stitch_audit.tsv"
    stitch_audit_summary_path = (
        run_dir / "mintx.swissprot_candidate_replay.stitch_audit.summary.tsv"
    )
    stitch_audit_records_path = (
        run_dir / "mintx.swissprot_candidate_replay.stitch_audit.records.tsv"
    )
    stitch_audit_recommendations_path = (
        run_dir / "mintx.swissprot_candidate_replay.stitch_audit.recommendations.tsv"
    )
    log_path = run_dir / "mintx.swissprot_candidate_replay.log"
    truth_eval_path = run_dir / "mintx.swissprot_candidate_replay.eval.tsv"
    truth_per_record_path = run_dir / "mintx.swissprot_candidate_replay.per_record.tsv"
    selected_truth_records_path = (
        run_dir / "mintx.swissprot_candidate_replay.selected_truth.tsv"
    )
    truth_eval_log_path = run_dir / "mintx.swissprot_candidate_replay.evaluate_sim.log"
    result = {
        "swissprot_candidate_replay_status": "",
        "swissprot_candidate_replay": str(replay_path),
        "swissprot_candidate_replay_base_assembly": str(assembly_path or ""),
        "swissprot_candidate_replay_records": str(records_path or ""),
        "swissprot_candidate_replay_recommendations": str(recommendation_path or ""),
        "swissprot_candidate_replay_selected": str(selected_path),
        "swissprot_candidate_replay_summary": str(summary_path),
        "swissprot_candidate_replay_stitch_audit": str(stitch_audit_path),
        "swissprot_candidate_replay_stitch_audit_summary_status": "",
        "swissprot_candidate_replay_stitch_audit_summary": str(
            stitch_audit_summary_path
        ),
        "swissprot_candidate_replay_stitch_audit_records": str(
            stitch_audit_records_path
        ),
        "swissprot_candidate_replay_stitch_audit_recommendations": str(
            stitch_audit_recommendations_path
        ),
        "swissprot_candidate_replay_stitch_audit_summary_command": "",
        "swissprot_candidate_replay_stitch_recommendation_auto_probe_status": "",
        "swissprot_candidate_replay_stitch_recommendation_auto_probe": "",
        "swissprot_candidate_replay_stitch_recommendation_auto_recommendations": "",
        "swissprot_candidate_replay_stitch_recommendation_auto_summary_status": "",
        "swissprot_candidate_replay_stitch_recommendation_auto_recommended_sides": "",
        "swissprot_candidate_replay_stitch_recommendation_auto_command": "",
        "swissprot_candidate_replay_selected_truth_status": "",
        "swissprot_candidate_replay_selected_truth_eval": str(truth_eval_path),
        "swissprot_candidate_replay_selected_truth_per_record": str(
            truth_per_record_path
        ),
        "swissprot_candidate_replay_selected_truth_records_out": str(
            selected_truth_records_path
        ),
        "swissprot_candidate_replay_log": str(log_path),
        "swissprot_candidate_replay_command": "",
    }
    if records_path is None or not records_path.exists():
        result["swissprot_candidate_replay_status"] = "missing_records"
        log_path.write_text(f"missing Swiss-Prot calibration records: {records_path}\n")
        return result
    if recommendation_path is None or not recommendation_path.exists():
        result["swissprot_candidate_replay_status"] = "missing_recommendation"
        log_path.write_text(
            f"missing Swiss-Prot calibration recommendation: {recommendation_path}\n"
        )
        return result
    if assembly_path is None or not assembly_path.exists():
        result["swissprot_candidate_replay_status"] = "missing_base_assembly"
        log_path.write_text(f"missing base assembly: {assembly_path}\n")
        return result

    candidate_specs = swissprot_candidate_fasta_specs(report_row, args)
    if not candidate_specs:
        result["swissprot_candidate_replay_status"] = "missing_candidate_fastas"
        log_path.write_text("missing Swiss-Prot candidate FASTA specs\n")
        return result

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("replay_swissprot_candidates.py")),
        "--records",
        str(records_path),
        "--recommendation",
        str(recommendation_path),
        "--base-assembly",
        str(assembly_path),
        "--out",
        str(replay_path),
        "--selected-out",
        str(selected_path),
        "--summary-out",
        str(summary_path),
    ]
    for label, path in candidate_specs:
        cmd.extend(["--candidate-fasta", f"{label}={path}"])
    if not getattr(args, "mintx_swissprot_candidate_replay_require_recommendation", True):
        cmd.append("--no-require-recommendation")
    if getattr(args, "mintx_swissprot_candidate_replay_dedupe_selected_contained", False):
        cmd.append("--dedupe-selected-contained")
    if getattr(args, "mintx_swissprot_candidate_replay_drop_base_contained_by_selected", False):
        cmd.append("--drop-base-contained-by-selected")
    if getattr(
        args,
        "mintx_swissprot_candidate_replay_drop_unstitched_selected_when_stitching",
        False,
    ):
        cmd.append("--drop-unstitched-selected-when-stitching")
    for protein_class in getattr(
        args,
        "mintx_swissprot_candidate_replay_require_protein_guidance_class",
        [],
    ):
        cmd.extend(["--require-protein-guidance-class", protein_class])
    for candidate_label in getattr(
        args,
        "mintx_swissprot_candidate_replay_require_candidate_label",
        [],
    ):
        cmd.extend(["--require-candidate-label", candidate_label])
    for recommendation_label in getattr(
        args,
        "mintx_swissprot_candidate_replay_require_recommendation_label",
        [],
    ):
        cmd.extend(["--require-recommendation-label", recommendation_label])
    min_top_query_cover = getattr(
        args,
        "mintx_swissprot_candidate_replay_min_top_query_cover_fraction",
        0.0,
    )
    if min_top_query_cover > 0.0:
        cmd.extend(["--min-top-query-cover-fraction", format_number(min_top_query_cover)])
    min_read_terminal_source_mean_cov = getattr(
        args,
        "mintx_swissprot_candidate_replay_min_read_terminal_source_mean_cov",
        0.0,
    )
    if min_read_terminal_source_mean_cov > 0.0:
        cmd.extend(
            [
                "--min-read-terminal-source-mean-cov",
                format_number(min_read_terminal_source_mean_cov),
            ]
        )
    if getattr(
        args,
        "mintx_swissprot_candidate_replay_require_paired_contained_base_flanks",
        False,
    ):
        cmd.append("--require-paired-contained-base-flanks")
    if getattr(
        args,
        "mintx_swissprot_candidate_replay_audit_rejected_stitch_groups",
        False,
    ):
        cmd.append("--audit-rejected-stitch-groups")
    stitch_recommendations = getattr(
        args,
        "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_recommendations",
        "",
    )
    if stitch_recommendations == "auto":
        probe_dir = run_dir / "mintx.swissprot_candidate_replay.auto_probe"
        probe_dir.mkdir(parents=True, exist_ok=True)
        probe_args = argparse.Namespace(**vars(args))
        probe_args.mintx_swissprot_candidate_replay = "auto"
        probe_args.mintx_swissprot_candidate_replay_as_assembly = False
        probe_args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks = True
        probe_args.mintx_swissprot_candidate_replay_stitch_contained_base_flanks_recommendations = (
            ""
        )
        probe_result = run_swissprot_candidate_replay(
            probe_args,
            probe_dir,
            assembly_path,
            report_row,
            calibration_result,
        )
        stitch_recommendations = probe_result.get(
            "swissprot_candidate_replay_stitch_audit_recommendations",
            "",
        )
        result["swissprot_candidate_replay_stitch_recommendation_auto_probe_status"] = (
            probe_result.get("swissprot_candidate_replay_status", "")
        )
        result["swissprot_candidate_replay_stitch_recommendation_auto_probe"] = (
            probe_result.get("swissprot_candidate_replay", "")
        )
        result[
            "swissprot_candidate_replay_stitch_recommendation_auto_recommendations"
        ] = stitch_recommendations
        result[
            "swissprot_candidate_replay_stitch_recommendation_auto_summary_status"
        ] = probe_result.get(
            "swissprot_candidate_replay_stitch_audit_summary_status",
            "",
        )
        result[
            "swissprot_candidate_replay_stitch_recommendation_auto_recommended_sides"
        ] = probe_result.get(
            "swissprot_candidate_replay_stitch_audit_recommended_sides",
            "",
        )
        result["swissprot_candidate_replay_stitch_recommendation_auto_command"] = (
            probe_result.get("swissprot_candidate_replay_command", "")
        )
    stitch_requested = bool(stitch_recommendations) or getattr(
        args,
        "mintx_swissprot_candidate_replay_stitch_contained_base_flanks",
        False,
    ) or getattr(
        args,
        "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_same_top_accession",
        False,
    ) or getattr(
        args,
        "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_compatible_protein_coordinates",
        False,
    ) or getattr(
        args,
        "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_protein_coordinate_flank_order",
        False,
    ) or getattr(
        args,
        "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_consistent_protein_frames",
        False,
    )
    if stitch_requested:
        cmd.append("--stitch-contained-base-flanks")
        cmd.extend(
            [
                "--stitch-contained-base-flanks-audit-out",
                str(stitch_audit_path),
            ]
        )
        if stitch_recommendations:
            cmd.extend(
                [
                    "--stitch-contained-base-flanks-recommendations",
                    str(stitch_recommendations),
                ]
            )
        if getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_same_top_accession",
            False,
        ):
            cmd.append("--stitch-contained-base-flanks-require-same-top-accession")
        if getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_compatible_protein_coordinates",
            False,
        ):
            cmd.append(
                "--stitch-contained-base-flanks-require-compatible-protein-coordinates"
            )
            max_gap = getattr(
                args,
                "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_protein_coordinate_max_gap_aa",
                0,
            )
            if max_gap:
                cmd.extend(
                    [
                        "--stitch-contained-base-flanks-protein-coordinate-max-gap-aa",
                        str(max_gap),
                    ]
                )
        if getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_protein_coordinate_flank_order",
            False,
        ):
            cmd.append(
                "--stitch-contained-base-flanks-require-protein-coordinate-flank-order"
            )
            order_slack = getattr(
                args,
                "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_protein_coordinate_flank_order_slack_aa",
                0,
            )
            if order_slack:
                cmd.extend(
                    [
                        "--stitch-contained-base-flanks-protein-coordinate-flank-order-slack-aa",
                        str(order_slack),
                    ]
                )
        if getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_consistent_protein_frames",
            False,
        ):
            cmd.append("--stitch-contained-base-flanks-require-consistent-protein-frames")
        if getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_compatible_protein_coordinates",
            False,
        ) or getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_protein_coordinate_flank_order",
            False,
        ) or getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_require_consistent_protein_frames",
            False,
        ):
            guard_scope = getattr(
                args,
                "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_guard_scope",
                "all-flanks",
            )
            if guard_scope != "all-flanks":
                cmd.extend(
                    [
                        "--stitch-contained-base-flanks-guard-scope",
                        guard_scope,
                    ]
                )
        left_policy = getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_policy",
            "longest",
        )
        if left_policy != "longest":
            cmd.extend(
                [
                    "--stitch-contained-base-flanks-left-policy",
                    left_policy,
                ]
            )
            min_bases = getattr(
                args,
                "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_window_min_bases",
                0,
            )
            max_bases = getattr(
                args,
                "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_left_window_max_bases",
                0,
            )
            if min_bases:
                cmd.extend(
                    [
                        "--stitch-contained-base-flanks-left-window-min-bases",
                        str(min_bases),
                    ]
                )
            if max_bases:
                cmd.extend(
                    [
                        "--stitch-contained-base-flanks-left-window-max-bases",
                        str(max_bases),
                    ]
                )
        right_policy = getattr(
            args,
            "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_policy",
            "longest",
        )
        if right_policy != "longest":
            cmd.extend(
                [
                    "--stitch-contained-base-flanks-right-policy",
                    right_policy,
                ]
            )
            min_bases = getattr(
                args,
                "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_window_min_bases",
                0,
            )
            max_bases = getattr(
                args,
                "mintx_swissprot_candidate_replay_stitch_contained_base_flanks_right_window_max_bases",
                0,
            )
            if min_bases:
                cmd.extend(
                    [
                        "--stitch-contained-base-flanks-right-window-min-bases",
                        str(min_bases),
                    ]
                )
            if max_bases:
                cmd.extend(
                    [
                        "--stitch-contained-base-flanks-right-window-max-bases",
                        str(max_bases),
                    ]
                )
    result["swissprot_candidate_replay_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["swissprot_candidate_replay_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    summary_row = first_tsv_row(summary_path)
    if summary_row is None:
        result["swissprot_candidate_replay_status"] = "missing_summary"
        return result
    result["swissprot_candidate_replay_status"] = summary_row.get("status", "")
    result.update(prefix_keys(summary_row, "swissprot_candidate_replay_"))
    result.update(
        run_swissprot_candidate_replay_selected_truth_summary(
            args,
            replay_path,
            selected_path,
            truth_eval_path,
            truth_per_record_path,
            selected_truth_records_path,
            truth_eval_log_path,
        )
    )
    if stitch_requested:
        result.update(
            run_swissprot_candidate_replay_stitch_audit_summary(
                run_dir,
                stitch_audit_path,
                records_path,
                stitch_audit_summary_path,
                stitch_audit_records_path,
                stitch_audit_recommendations_path,
            )
        )
    if (
        getattr(args, "mintx_swissprot_candidate_replay_as_assembly", False)
        and result["swissprot_candidate_replay_status"] == "ok"
        and parse_int_value(
            result.get(
                "swissprot_candidate_replay_materialized_selected_records",
                result.get("swissprot_candidate_replay_selected_records", "0"),
            )
        )
        > 0
        and replay_path.exists()
    ):
        result["_assembly_override"] = str(replay_path)
    return result


def run_swissprot_candidate_replay_selected_truth_summary(
    args: argparse.Namespace,
    replay_path: Path,
    selected_path: Path,
    eval_path: Path,
    per_record_path: Path,
    records_out_path: Path,
    log_path: Path,
) -> dict[str, str]:
    result = {
        "swissprot_candidate_replay_selected_truth_status": "",
        "swissprot_candidate_replay_selected_truth_eval": str(eval_path),
        "swissprot_candidate_replay_selected_truth_per_record": str(per_record_path),
        "swissprot_candidate_replay_selected_truth_records_out": str(records_out_path),
        "swissprot_candidate_replay_selected_truth_command": "",
    }
    truth = getattr(args, "truth", "")
    if not truth:
        result["swissprot_candidate_replay_selected_truth_status"] = "missing_truth"
        return result
    if not replay_path.exists():
        result["swissprot_candidate_replay_selected_truth_status"] = "missing_replay"
        return result
    if not selected_path.exists():
        result["swissprot_candidate_replay_selected_truth_status"] = "missing_selected"
        return result

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        str(truth),
        "--assembly",
        str(replay_path),
        "--out",
        str(eval_path),
        "--per-record-out",
        str(per_record_path),
        "-k",
        str(getattr(args, "eval_k", None) or getattr(args, "k", 25)),
    ]
    result["swissprot_candidate_replay_selected_truth_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["swissprot_candidate_replay_selected_truth_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    result["swissprot_candidate_replay_selected_truth_status"] = "ok"
    result.update(
        prefix_keys(
            summarize_swissprot_candidate_replay_selected_truth(
                selected_path,
                per_record_path,
                records_out_path,
            ),
            "swissprot_candidate_replay_",
        )
    )
    return result


def summarize_swissprot_candidate_replay_selected_truth(
    selected_path: Path,
    per_record_path: Path,
    records_out_path: Path | None = None,
) -> dict[str, str]:
    selected_rows = [
        row for row in read_tsv_rows(selected_path) if row.get("output_id", "")
    ]
    selected_ids = {row.get("output_id", "") for row in selected_rows}
    per_record_by_id = {
        row.get("record", "").split()[0]: row
        for row in read_tsv_rows(per_record_path)
        if row.get("record", "").split()[0] in selected_ids
    }
    rows = [
        per_record_by_id[row["output_id"]]
        for row in selected_rows
        if row["output_id"] in per_record_by_id
    ]
    joined_rows = swissprot_candidate_replay_selected_truth_joined_rows(
        selected_rows,
        per_record_by_id,
    )
    if records_out_path is not None:
        write_tsv_rows(
            records_out_path,
            joined_rows,
            SWISSPROT_CANDIDATE_REPLAY_SELECTED_TRUTH_FIELDS,
        )
    coverages = [
        float(row["best_truth_kmer_coverage"])
        for row in rows
        if is_number(row.get("best_truth_kmer_coverage", ""))
    ]
    record_fractions = [
        float(row["best_truth_record_kmer_fraction"])
        for row in rows
        if is_number(row.get("best_truth_record_kmer_fraction", ""))
    ]
    truth_precisions = [
        float(row["truth_kmer_precision"])
        for row in rows
        if is_number(row.get("truth_kmer_precision", ""))
    ]

    def count_status(status: str) -> int:
        return sum(1 for row in rows if row.get("status", "") == status)

    def count_positive(field: str) -> int:
        return sum(
            1
            for row in rows
            if is_number(row.get(field, "")) and float(row.get(field, "0")) > 0.0
        )

    return {
        "selected_truth_records": str(len(rows)),
        "selected_truth_missing_records": str(max(0, len(selected_ids) - len(rows))),
        "selected_truth_contained_records": str(count_status("truth_contained")),
        "selected_truth_uncontained_records": str(count_status("uncontained")),
        "selected_truth_contains_truth_records": str(count_positive("contains_truth")),
        "selected_truth_near_full_records": str(
            sum(1 for value in coverages if value >= 0.9)
        ),
        "selected_truth_high_partial_records": str(
            sum(1 for value in coverages if 0.75 <= value < 0.9)
        ),
        "selected_truth_mid_partial_records": str(
            sum(1 for value in coverages if 0.5 <= value < 0.75)
        ),
        "selected_truth_low_partial_records": str(
            sum(1 for value in coverages if value < 0.5)
        ),
        "selected_truth_near_full_output_ids": ",".join(
            row["output_id"]
            for row in joined_rows
            if row.get("selected_truth_completion_class", "") == "near_full"
        ),
        "selected_truth_extension_worklist_output_ids": ",".join(
            row["output_id"]
            for row in joined_rows
            if row.get("selected_truth_extension_priority", "") in {"1", "2"}
        ),
        "selected_truth_min_best_truth_kmer_coverage": (
            format_number(min(coverages)) if coverages else ""
        ),
        "selected_truth_mean_best_truth_kmer_coverage": (
            format_number(statistics.fmean(coverages)) if coverages else ""
        ),
        "selected_truth_max_best_truth_kmer_coverage": (
            format_number(max(coverages)) if coverages else ""
        ),
        "selected_truth_mean_best_truth_record_kmer_fraction": (
            format_number(statistics.fmean(record_fractions))
            if record_fractions
            else ""
        ),
        "selected_truth_max_best_truth_record_kmer_fraction": (
            format_number(max(record_fractions)) if record_fractions else ""
        ),
        "selected_truth_mean_truth_kmer_precision": (
            format_number(statistics.fmean(truth_precisions))
            if truth_precisions
            else ""
        ),
        "selected_truth_min_truth_kmer_precision": (
            format_number(min(truth_precisions)) if truth_precisions else ""
        ),
    }


SWISSPROT_CANDIDATE_REPLAY_SELECTED_TRUTH_FIELDS = [
    "candidate_label",
    "run_label",
    "record_id",
    "output_id",
    "sequence_bases",
    "protein_guidance_class",
    "top_accession",
    "top_query_cover_fraction",
    "top_subject_span_aa",
    "read_terminal_side",
    "read_terminal_source_mean_cov",
    "truth_status",
    "truth_class",
    "selected_truth_status",
    "contains_truth",
    "contained_in_truth",
    "best_truth_kmer_transcript",
    "best_truth_kmer_coverage",
    "best_truth_record_kmer_fraction",
    "truth_kmer_precision",
    "record_kmers",
    "truth_kmer_hits",
    "novel_kmers",
    "selected_truth_completion_class",
    "selected_truth_coverage_gap_fraction",
    "selected_truth_extension_priority",
    "selected_truth_extension_action",
]


def swissprot_candidate_replay_selected_truth_joined_rows(
    selected_rows: list[dict[str, str]],
    per_record_by_id: dict[str, dict[str, str]],
) -> list[dict[str, str]]:
    joined = []
    for selected in selected_rows:
        truth = per_record_by_id.get(selected.get("output_id", ""), {})
        coverage = parse_optional_float(truth.get("best_truth_kmer_coverage", ""))
        completion_class = selected_truth_completion_class(coverage)
        priority, action = selected_truth_extension_recommendation(
            truth.get("status", ""),
            coverage,
            parse_optional_float(truth.get("truth_kmer_precision", "")),
        )
        joined.append(
            {
                "candidate_label": selected.get("candidate_label", ""),
                "run_label": selected.get("run_label", ""),
                "record_id": selected.get("record_id", ""),
                "output_id": selected.get("output_id", ""),
                "sequence_bases": selected.get("sequence_bases", ""),
                "protein_guidance_class": selected.get("protein_guidance_class", ""),
                "top_accession": selected.get("top_accession", ""),
                "top_query_cover_fraction": selected.get("top_query_cover_fraction", ""),
                "top_subject_span_aa": selected.get("top_subject_span_aa", ""),
                "read_terminal_side": selected.get("read_terminal_side", ""),
                "read_terminal_source_mean_cov": selected.get(
                    "read_terminal_source_mean_cov",
                    "",
                ),
                "truth_status": selected.get("truth_status", ""),
                "truth_class": selected.get("truth_class", ""),
                "selected_truth_status": truth.get("status", "missing_truth_eval"),
                "contains_truth": truth.get("contains_truth", ""),
                "contained_in_truth": truth.get("contained_in_truth", ""),
                "best_truth_kmer_transcript": truth.get(
                    "best_truth_kmer_transcript",
                    "",
                ),
                "best_truth_kmer_coverage": truth.get("best_truth_kmer_coverage", ""),
                "best_truth_record_kmer_fraction": truth.get(
                    "best_truth_record_kmer_fraction",
                    "",
                ),
                "truth_kmer_precision": truth.get("truth_kmer_precision", ""),
                "record_kmers": truth.get("record_kmers", ""),
                "truth_kmer_hits": truth.get("truth_kmer_hits", ""),
                "novel_kmers": truth.get("novel_kmers", ""),
                "selected_truth_completion_class": completion_class,
                "selected_truth_coverage_gap_fraction": (
                    format_number(1.0 - coverage) if coverage is not None else ""
                ),
                "selected_truth_extension_priority": priority,
                "selected_truth_extension_action": action,
            }
        )
    return joined


def parse_optional_float(value: str | None) -> float | None:
    if not is_number(value):
        return None
    return float(value)  # type: ignore[arg-type]


def selected_truth_completion_class(coverage: float | None) -> str:
    if coverage is None:
        return "missing_truth_eval"
    if coverage >= 0.9:
        return "near_full"
    if coverage >= 0.75:
        return "high_partial"
    if coverage >= 0.5:
        return "mid_partial"
    return "low_partial"


def selected_truth_extension_recommendation(
    status: str,
    coverage: float | None,
    precision: float | None,
) -> tuple[str, str]:
    if status != "truth_contained" or coverage is None:
        return "", "not_selected"
    if precision is not None and precision < 0.99:
        return "", "inspect_precision"
    if coverage >= 0.9:
        return "1", "extend_near_full"
    if coverage >= 0.75:
        return "2", "extend_high_partial"
    if coverage >= 0.5:
        return "3", "inspect_mid_partial"
    return "4", "defer_low_partial"


def run_swissprot_candidate_replay_stitch_audit_summary(
    run_dir: Path,
    stitch_audit_path: Path,
    records_path: Path | None,
    summary_path: Path,
    records_out_path: Path,
    recommendations_path: Path,
) -> dict[str, str]:
    log_path = run_dir / "mintx.swissprot_candidate_replay.stitch_audit.summary.log"
    result = {
        "swissprot_candidate_replay_stitch_audit_summary_status": "",
        "swissprot_candidate_replay_stitch_audit_summary": str(summary_path),
        "swissprot_candidate_replay_stitch_audit_records": str(records_out_path),
        "swissprot_candidate_replay_stitch_audit_recommendations": str(
            recommendations_path
        ),
        "swissprot_candidate_replay_stitch_audit_summary_log": str(log_path),
        "swissprot_candidate_replay_stitch_audit_summary_command": "",
    }
    if not stitch_audit_path.exists():
        result["swissprot_candidate_replay_stitch_audit_summary_status"] = (
            "missing_audit"
        )
        log_path.write_text(f"missing stitch audit: {stitch_audit_path}\n")
        return result
    if records_path is None or not records_path.exists():
        result["swissprot_candidate_replay_stitch_audit_summary_status"] = (
            "missing_records"
        )
        log_path.write_text(f"missing calibration records: {records_path}\n")
        return result

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_swissprot_stitch_audit.py")),
        "--audit",
        str(stitch_audit_path),
        "--records",
        str(records_path),
        "--out",
        str(summary_path),
        "--records-out",
        str(records_out_path),
        "--recommendation-out",
        str(recommendations_path),
    ]
    result["swissprot_candidate_replay_stitch_audit_summary_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["swissprot_candidate_replay_stitch_audit_summary_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    summary_row = first_tsv_row(summary_path)
    if summary_row is None:
        result["swissprot_candidate_replay_stitch_audit_summary_status"] = (
            "missing_summary"
        )
        return result
    result["swissprot_candidate_replay_stitch_audit_summary_status"] = "ok"
    result.update(
        prefix_keys(
            summary_row,
            "swissprot_candidate_replay_stitch_audit_summary_",
        )
    )
    result.update(
        swissprot_stitch_audit_recommendation_metrics(recommendations_path)
    )
    return result


def swissprot_stitch_audit_recommendation_metrics(path: Path) -> dict[str, str]:
    rows = read_tsv_rows(path)
    result: dict[str, str] = {
        "swissprot_candidate_replay_stitch_audit_recommended_sides": "",
        "swissprot_candidate_replay_stitch_audit_recommended_compare_args": "",
    }
    recommended_sides: list[str] = []
    recommended_compare_args: list[str] = []
    for row in rows:
        side = row.get("side", "")
        if not side:
            continue
        prefix = f"swissprot_candidate_replay_stitch_audit_{side}_recommendation_"
        for field in [
            "recommended",
            "recommendation_status",
            "recommendation_reason",
            "safe_shortest_groups",
            "unsafe_shortest_groups",
            "window_min_bases",
            "window_max_bases",
            "compare_arg",
        ]:
            result[prefix + field] = row.get(field, "")
        if is_truthy(row.get("recommended", "")):
            recommended_sides.append(side)
            compare_arg = row.get("compare_arg", "")
            if compare_arg:
                recommended_compare_args.append(compare_arg)
    result["swissprot_candidate_replay_stitch_audit_recommended_sides"] = (
        ";".join(recommended_sides)
    )
    result["swissprot_candidate_replay_stitch_audit_recommended_compare_args"] = (
        " || ".join(recommended_compare_args)
    )
    return result


def swissprot_candidate_fasta_specs(
    report_row: dict[str, object],
    args: argparse.Namespace,
) -> list[tuple[str, Path]]:
    specs = swissprot_candidate_query_specs(report_row)
    if specs:
        return specs
    out: list[tuple[str, Path]] = []
    for spec in getattr(args, "mintx_swissprot_candidate_fasta", []):
        if "=" not in spec:
            continue
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            out.append((label, Path(raw_path)))
    return out


def run_read_terminal_candidate_summary(
    args: argparse.Namespace,
    run_dir: Path,
    stem: str = "mintx",
) -> dict[str, str]:
    summary_path = mintx_component_read_terminal_candidate_summary_path(
        mintx_component_read_terminal_candidate_summary_output_value(args),
        run_dir,
        stem,
    )
    if summary_path is None:
        return {}

    candidates_path = mintx_component_read_terminal_candidates_path(
        mintx_component_read_terminal_candidate_output_value(args),
        run_dir,
        stem,
    )
    records_path = run_dir / f"{stem}.component_read_terminal_candidates.records.tsv"
    fasta_path = run_dir / f"{stem}.component_read_terminal_candidates.fa"
    strata_path = run_dir / f"{stem}.component_read_terminal_candidates.strata.tsv"
    boundary_container_unmatched_path = (
        run_dir / f"{stem}.component_read_terminal_candidates.boundary_container_unmatched.tsv"
    )
    gates_path = run_dir / f"{stem}.component_read_terminal_candidates.gates.tsv"
    compound_gates_path = (
        run_dir / f"{stem}.component_read_terminal_candidates.compound_gates.tsv"
    )
    recommendation_path = (
        run_dir / f"{stem}.component_read_terminal_candidates.recommendations.tsv"
    )
    variant_plan_path = (
        run_dir / f"{stem}.component_read_terminal_candidates.variant_plan.tsv"
    )
    eval_path = run_dir / f"{stem}.component_read_terminal_candidates.eval.tsv"
    per_record_path = run_dir / f"{stem}.component_read_terminal_candidates.per_record.tsv"
    boundary_container_records_path = (
        run_dir / f"{stem}.component_boundary_join_candidate_records.tsv"
    )
    log_path = run_dir / f"{stem}.component_read_terminal_candidates.summary.log"
    result = {
        "read_terminal_candidate_summary_status": "",
        "read_terminal_candidate_summary": str(summary_path),
        "read_terminal_candidate_summary_candidates": str(candidates_path or ""),
        "read_terminal_candidate_summary_records": str(records_path),
        "read_terminal_candidate_summary_boundary_container_records": (
            str(boundary_container_records_path)
            if boundary_container_records_path.exists()
            else ""
        ),
        "read_terminal_candidate_summary_boundary_container_unmatched": (
            str(boundary_container_unmatched_path)
            if boundary_container_records_path.exists()
            else ""
        ),
        "read_terminal_candidate_summary_fasta": str(fasta_path),
        "read_terminal_candidate_summary_strata": str(strata_path),
        "read_terminal_candidate_summary_gates": str(gates_path),
        "read_terminal_candidate_summary_compound_gates": str(compound_gates_path),
        "read_terminal_candidate_summary_recommendations": str(recommendation_path),
        "read_terminal_candidate_summary_variant_plan": str(variant_plan_path),
        "read_terminal_candidate_summary_truth_status": "",
        "read_terminal_candidate_summary_truth_eval": "",
        "read_terminal_candidate_summary_truth_per_record": "",
        "read_terminal_candidate_summary_truth_log": "",
        "read_terminal_candidate_summary_truth_command": "",
        "read_terminal_candidate_summary_log": str(log_path),
        "read_terminal_candidate_summary_command": "",
    }
    if candidates_path is None or not candidates_path.exists():
        result["read_terminal_candidate_summary_status"] = "missing_candidates"
        log_path.write_text(f"missing read-terminal candidate TSV: {candidates_path}\n")
        return result

    cmd = read_terminal_candidate_summary_command(
        args,
        candidates_path,
        summary_path,
        records_path,
        fasta_path,
        strata_path,
        gates_path,
        compound_gates_path,
        recommendation_path,
        variant_plan_path,
        boundary_container_records_path=(
            boundary_container_records_path
            if boundary_container_records_path.exists()
            else None
        ),
        boundary_container_unmatched_path=(
            boundary_container_unmatched_path
            if boundary_container_records_path.exists()
            else None
        ),
    )
    result["read_terminal_candidate_summary_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_candidate_summary_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    truth_per_record_path = None
    if args.truth:
        if fasta_has_records(fasta_path):
            truth_result = run_read_terminal_candidate_truth_eval(
                args,
                fasta_path,
                eval_path,
                per_record_path,
                run_dir / f"{stem}.component_read_terminal_candidates.evaluate_sim.log",
            )
            result.update(truth_result)
            if truth_result.get("read_terminal_candidate_summary_truth_status") != "ok":
                result["read_terminal_candidate_summary_status"] = "truth_failed"
                return result
            truth_per_record_path = per_record_path
        else:
            result["read_terminal_candidate_summary_truth_status"] = "no_records"
            result["read_terminal_candidate_summary_truth_eval"] = str(eval_path)
            result["read_terminal_candidate_summary_truth_per_record"] = str(
                per_record_path
            )

    if truth_per_record_path is not None:
        cmd = read_terminal_candidate_summary_command(
            args,
            candidates_path,
            summary_path,
            records_path,
            fasta_path,
            strata_path,
            gates_path,
            compound_gates_path,
            recommendation_path,
            variant_plan_path,
            truth_per_record_path,
            boundary_container_records_path=(
                boundary_container_records_path
                if boundary_container_records_path.exists()
                else None
            ),
            boundary_container_unmatched_path=(
                boundary_container_unmatched_path
                if boundary_container_records_path.exists()
                else None
            ),
        )
        result["read_terminal_candidate_summary_command"] = " ".join(cmd)
        proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if proc.returncode != 0:
            result["read_terminal_candidate_summary_status"] = "failed"
            log_path.write_text(proc.stdout + proc.stderr)
            return result
        if proc.stdout or proc.stderr:
            log_path.write_text(proc.stdout + proc.stderr)

    result["read_terminal_candidate_summary_status"] = "ok"
    result.update(
        read_terminal_candidate_summary_metrics(
            summary_path,
            compound_gates_path,
            recommendation_path,
        )
    )
    return result


def run_read_terminal_support_rejected_replay(
    args: argparse.Namespace,
    run_dir: Path,
    component_fasta_path: Path | None,
    candidate_summary_result: dict[str, str],
) -> dict[str, str]:
    replay_path = mintx_component_read_terminal_support_rejected_replay_path(
        getattr(args, "mintx_component_read_terminal_support_rejected_replay", None),
        run_dir,
        "mintx",
    )
    if replay_path is None:
        return {}

    records_raw = candidate_summary_result.get("read_terminal_candidate_summary_records", "")
    records_path = Path(records_raw) if records_raw else None
    summary_path = run_dir / "mintx.component_read_terminal_support_rejected_replay.summary.tsv"
    selected_path = run_dir / "mintx.component_read_terminal_support_rejected_replay.selected.tsv"
    rejected_path = run_dir / "mintx.component_read_terminal_support_rejected_replay.rejected.tsv"
    applied_path = run_dir / "mintx.component_read_terminal_support_rejected_replay.applied.tsv"
    baseline_eval_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_replay.baseline.eval.tsv"
    )
    baseline_per_transcript_path = (
        run_dir
        / "mintx.component_read_terminal_support_rejected_replay.baseline.per_transcript.tsv"
    )
    replay_eval_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_replay.eval.tsv"
    )
    replay_per_transcript_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_replay.per_transcript.tsv"
    )
    delta_summary_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_replay.delta_summary.tsv"
    )
    delta_records_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_replay.delta_records.tsv"
    )
    log_path = run_dir / "mintx.component_read_terminal_support_rejected_replay.log"
    eval_log_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_replay.evaluate_sim.log"
    )
    delta_log_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_replay.delta.log"
    )
    result = {
        "read_terminal_support_rejected_replay_status": "",
        "read_terminal_support_rejected_replay": str(replay_path),
        "read_terminal_support_rejected_replay_component_fasta": (
            str(component_fasta_path or "")
        ),
        "read_terminal_support_rejected_replay_records": str(records_path or ""),
        "read_terminal_support_rejected_replay_summary": str(summary_path),
        "read_terminal_support_rejected_replay_selected": str(selected_path),
        "read_terminal_support_rejected_replay_rejected": str(rejected_path),
        "read_terminal_support_rejected_replay_applied": str(applied_path),
        "read_terminal_support_rejected_replay_baseline_eval": str(
            baseline_eval_path
        ),
        "read_terminal_support_rejected_replay_baseline_per_transcript": str(
            baseline_per_transcript_path
        ),
        "read_terminal_support_rejected_replay_eval": str(replay_eval_path),
        "read_terminal_support_rejected_replay_per_transcript": str(
            replay_per_transcript_path
        ),
        "read_terminal_support_rejected_replay_delta_summary": str(
            delta_summary_path
        ),
        "read_terminal_support_rejected_replay_delta_records": str(delta_records_path),
        "read_terminal_support_rejected_replay_log": str(log_path),
        "read_terminal_support_rejected_replay_eval_log": str(eval_log_path),
        "read_terminal_support_rejected_replay_delta_log": str(delta_log_path),
        "read_terminal_support_rejected_replay_command": "",
        "read_terminal_support_rejected_replay_eval_status": "",
        "read_terminal_support_rejected_replay_eval_command": "",
        "read_terminal_support_rejected_replay_delta_status": "",
        "read_terminal_support_rejected_replay_delta_command": "",
    }
    if component_fasta_path is None or not component_fasta_path.exists():
        result["read_terminal_support_rejected_replay_status"] = "missing_component_fasta"
        log_path.write_text(f"missing component FASTA: {component_fasta_path}\n")
        return result
    if records_path is None or not records_path.exists():
        result["read_terminal_support_rejected_replay_status"] = "missing_records"
        log_path.write_text(f"missing read-terminal candidate records TSV: {records_path}\n")
        return result

    partial_filter_result = run_support_rejected_partial_target_filter(
        args,
        run_dir,
        component_fasta_path,
        records_path,
        baseline_eval_path,
        baseline_per_transcript_path,
        log_path,
    )
    result.update(partial_filter_result)

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("replay_read_terminal_support_rejected.py")),
        str(records_path),
        "--component-fasta",
        str(component_fasta_path),
        "--out",
        str(replay_path),
        "--summary-out",
        str(summary_path),
        "--selected-out",
        str(selected_path),
        "--rejected-out",
        str(rejected_path),
        "--applied-out",
        str(applied_path),
    ]
    surface_profile = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_surface_profile",
        None,
    )
    if surface_profile:
        cmd.extend(["--surface-profile", surface_profile])
    for status in getattr(
        args, "mintx_component_read_terminal_support_rejected_replay_status", []
    ):
        cmd.extend(["--status", status])
    for novelty_status in getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_novelty_status",
        [],
    ):
        cmd.extend(["--novelty-status", novelty_status])
    for side in getattr(
        args, "mintx_component_read_terminal_support_rejected_replay_side", []
    ):
        cmd.extend(["--side", side])
    for candidate_id in getattr(
        args, "mintx_component_read_terminal_support_rejected_replay_candidate_id", []
    ):
        cmd.extend(["--candidate-id", candidate_id])
    candidate_filter_tsv = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_candidate_filter_tsv",
        None,
    )
    if (
        not candidate_filter_tsv
        and partial_filter_result.get(
            "read_terminal_support_rejected_replay_partial_target_filter_status"
        )
        == "ok"
    ):
        candidate_filter_tsv = partial_filter_result.get(
            "read_terminal_support_rejected_replay_partial_target_filter", ""
        )
    if candidate_filter_tsv:
        cmd.extend(["--candidate-filter-tsv", candidate_filter_tsv])
    min_boundary_container_records = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_min_boundary_container_records",
        None,
    )
    if min_boundary_container_records is not None:
        cmd.extend(
            [
                "--min-boundary-container-records",
                str(min_boundary_container_records),
            ]
        )
    max_trimmed_extension_bases = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_max_trimmed_extension_bases",
        None,
    )
    if max_trimmed_extension_bases is not None:
        cmd.extend(
            [
                "--max-trimmed-extension-bases",
                str(max_trimmed_extension_bases),
            ]
        )
    min_selected_sides_per_record = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_min_selected_sides_per_record",
        None,
    )
    if min_selected_sides_per_record is not None:
        cmd.extend(
            [
                "--min-selected-sides-per-record",
                str(min_selected_sides_per_record),
            ]
        )
    min_source_bridge_support_sum = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_min_source_bridge_support_sum",
        None,
    )
    if min_source_bridge_support_sum is not None:
        cmd.extend(
            [
                "--min-source-bridge-support-sum",
                str(min_source_bridge_support_sum),
            ]
        )
    min_source_mean_cov = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_min_source_mean_cov",
        None,
    )
    if min_source_mean_cov is not None:
        cmd.extend(
            [
                "--min-source-mean-cov",
                f"{min_source_mean_cov:.12g}",
            ]
        )
    max_component_introduced_novel_kmers = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_max_component_introduced_novel_kmers",
        None,
    )
    if max_component_introduced_novel_kmers is not None:
        cmd.extend(
            [
                "--max-component-introduced-novel-kmers",
                str(max_component_introduced_novel_kmers),
            ]
        )
    for attr, option, formatter in [
        (
            "mintx_component_read_terminal_support_rejected_replay_min_candidate_contains_same_component_records",
            "--min-candidate-contains-same-component-records",
            str,
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_min_candidate_contained_by_same_component_records",
            "--min-candidate-contained-by-same-component-records",
            str,
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_min_candidate_max_same_component_shared_fraction",
            "--min-candidate-max-same-component-shared-fraction",
            lambda value: f"{value:.12g}",
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_min_candidate_terminal_same_component_shared_fraction",
            "--min-candidate-terminal-same-component-shared-fraction",
            lambda value: f"{value:.12g}",
        ),
    ]:
        value = getattr(args, attr, None)
        if value is not None:
            cmd.extend([option, formatter(value)])
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_allow_primary_shorter_sequence_added_bases",
        False,
    ):
        cmd.append("--allow-primary-shorter-sequence-added-bases")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_allow_shorter_sequence_added_bases",
        False,
    ):
        cmd.append("--allow-shorter-sequence-added-bases")
    for attr, option, formatter in [
        (
            "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_min_candidate_max_same_component_shared_fraction",
            "--same-component-rescue-min-candidate-max-same-component-shared-fraction",
            lambda value: f"{value:.12g}",
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_min_candidate_terminal_same_component_shared_fraction",
            "--same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
            lambda value: f"{value:.12g}",
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_min_source_mean_cov",
            "--same-component-rescue-min-source-mean-cov",
            lambda value: f"{value:.12g}",
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_max_component_introduced_novel_kmers",
            "--same-component-rescue-max-component-introduced-novel-kmers",
            str,
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum",
            "--same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum",
            str,
        ),
        (
            "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_max_trimmed_extension_bases",
            "--same-component-rescue-max-trimmed-extension-bases",
            str,
        ),
    ]:
        value = getattr(args, attr, None)
        if value is not None:
            cmd.extend([option, formatter(value)])
    for value in getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_require_candidate_max_same_component_shared_path_relation",
        [],
    ):
        cmd.extend(
            [
                "--same-component-rescue-require-candidate-max-same-component-shared-path-relation",
                value,
            ]
        )
    for value in getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_require_candidate_terminal_same_component_shared_path_relation",
        [],
    ):
        cmd.extend(
            [
                "--same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
                value,
            ]
        )
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_same_component_rescue_append_no_source_subsequence",
        False,
    ):
        cmd.append("--same-component-rescue-append-no-source-subsequence")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_resolve_record_idx_by_path",
        False,
    ):
        cmd.append("--resolve-record-idx-by-path")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_copy_source_extension_rows",
        False,
    ):
        cmd.append("--copy-source-extension-rows")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_rows",
        False,
    ):
        cmd.append("--copy-contained-source-rows")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend",
        False,
    ):
        cmd.append("--copy-contained-source-terminal-read-extend")
        if getattr(args, "left", None):
            cmd.extend(
                [
                    "--copy-contained-source-terminal-read-extend-left",
                    str(args.left),
                ]
            )
        if getattr(args, "right", None):
            cmd.extend(
                [
                    "--copy-contained-source-terminal-read-extend-right",
                    str(args.right),
                ]
            )
        if getattr(args, "mintx_revcomp_left", False):
            cmd.append("--copy-contained-source-terminal-read-extend-revcomp-left")
        if getattr(args, "mintx_revcomp_right", False):
            cmd.append("--copy-contained-source-terminal-read-extend-revcomp-right")
        if getattr(
            args,
            "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_include_revcomp",
            False,
        ):
            cmd.append("--copy-contained-source-terminal-read-extend-include-revcomp")
        for attr, option in [
            (
                "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_k",
                "--copy-contained-source-terminal-read-extend-k",
            ),
            (
                "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_min_anchor",
                "--copy-contained-source-terminal-read-extend-min-anchor",
            ),
            (
                "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_max_overlap",
                "--copy-contained-source-terminal-read-extend-max-overlap",
            ),
            (
                "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_min_support",
                "--copy-contained-source-terminal-read-extend-min-support",
            ),
            (
                "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_min_raw_kmer_count",
                "--copy-contained-source-terminal-read-extend-min-raw-kmer-count",
            ),
            (
                "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_max_add_per_side",
                "--copy-contained-source-terminal-read-extend-max-add-per-side",
            ),
            (
                "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_terminal_read_extend_direction",
                "--copy-contained-source-terminal-read-extend-direction",
            ),
        ]:
            cmd.extend([option, str(getattr(args, attr))])
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_allow_non_boundary_source",
        False,
    ):
        cmd.append("--allow-non-boundary-source")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_allow_non_exact_boundary",
        False,
    ):
        cmd.append("--allow-non-exact-boundary")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_allow_cross_component_boundary",
        False,
    ):
        cmd.append("--allow-cross-component-boundary")
    result["read_terminal_support_rejected_replay_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_support_rejected_replay_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["read_terminal_support_rejected_replay_status"] = "ok"
    summary_row = first_tsv_row(summary_path)
    if summary_row is not None:
        result.update(
            prefix_keys(summary_row, "read_terminal_support_rejected_replay_")
        )

    if getattr(args, "truth", None):
        eval_result = run_read_terminal_support_rejected_replay_eval(
            args,
            component_fasta_path,
            baseline_eval_path,
            baseline_per_transcript_path,
            replay_path,
            replay_eval_path,
            replay_per_transcript_path,
            eval_log_path,
        )
        result.update(eval_result)
        if eval_result.get("read_terminal_support_rejected_replay_eval_status") == "ok":
            delta_result = run_read_terminal_support_rejected_replay_delta(
                baseline_per_transcript_path,
                replay_per_transcript_path,
                selected_path,
                delta_summary_path,
                delta_records_path,
                delta_log_path,
            )
            result.update(delta_result)

    if (
        getattr(
            args,
            "mintx_component_read_terminal_support_rejected_replay_as_assembly",
            False,
        )
        and result["read_terminal_support_rejected_replay_status"] == "ok"
        and replay_path.exists()
    ):
        result["_assembly_override"] = str(replay_path)
    return result


def run_read_terminal_support_rejected_stitch(
    args: argparse.Namespace,
    run_dir: Path,
    replay_result: dict[str, str],
    candidate_summary: dict[str, str] | None = None,
) -> dict[str, str]:
    stitch_path = mintx_component_read_terminal_support_rejected_stitch_path(
        getattr(args, "mintx_component_read_terminal_support_rejected_stitch", None),
        run_dir,
        "mintx",
    )
    if stitch_path is None:
        return {}

    replay_raw = replay_result.get("read_terminal_support_rejected_replay", "")
    selected_raw = replay_result.get("read_terminal_support_rejected_replay_selected", "")
    replay_path = Path(replay_raw) if replay_raw else None
    selected_path = Path(selected_raw) if selected_raw else None
    summary_path = run_dir / "mintx.component_read_terminal_support_rejected_stitch.summary.tsv"
    stitched_selected_path = (
        run_dir / "mintx.component_read_terminal_support_rejected_stitch.selected.tsv"
    )
    candidates_value = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_stitch_candidates",
        None,
    )
    candidates_path = None
    if candidates_value:
        candidates_path = (
            run_dir / "mintx.component_read_terminal_support_rejected_stitch.candidates.tsv"
            if candidates_value == "auto"
            else Path(candidates_value)
        )
    log_path = run_dir / "mintx.component_read_terminal_support_rejected_stitch.log"
    result = {
        "read_terminal_support_rejected_stitch_status": "",
        "read_terminal_support_rejected_stitch": str(stitch_path),
        "read_terminal_support_rejected_stitch_component_fasta": str(replay_path or ""),
        "read_terminal_support_rejected_stitch_selected_source": str(
            selected_path or ""
        ),
        "read_terminal_support_rejected_stitch_summary": str(summary_path),
        "read_terminal_support_rejected_stitch_selected": str(
            stitched_selected_path
        ),
        "read_terminal_support_rejected_stitch_candidates": str(
            candidates_path or ""
        ),
        "read_terminal_support_rejected_stitch_log": str(log_path),
        "read_terminal_support_rejected_stitch_command": "",
    }
    if replay_path is None or not replay_path.exists():
        result["read_terminal_support_rejected_stitch_status"] = "missing_replay_fasta"
        log_path.write_text(f"missing support-rejected replay FASTA: {replay_path}\n")
        return result
    if selected_path is None or not selected_path.exists():
        result["read_terminal_support_rejected_stitch_status"] = "missing_selected"
        log_path.write_text(f"missing support-rejected selected TSV: {selected_path}\n")
        return result

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("stitch_support_rejected_replay.py")),
        "--component-fasta",
        str(replay_path),
        "--selected",
        str(selected_path),
        "--out",
        str(stitch_path),
        "--summary-out",
        str(summary_path),
        "--selected-out",
        str(stitched_selected_path),
        "--min-overlap-bases",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_overlap_bases",
                8,
            )
        ),
        "--max-overlap-bases",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_max_overlap_bases",
                0,
            )
        ),
        "--max-added-bases",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_max_added_bases",
                0,
            )
        ),
        "--min-junction-read-support",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_junction_read_support",
                0,
            )
        ),
        "--min-junction-anchor",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_junction_anchor",
                10,
            )
        ),
        "--max-junction-anchor",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_max_junction_anchor",
                60,
            )
        ),
        "--min-junction-supported-max-anchor",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_junction_supported_max_anchor",
                0,
            )
        ),
        "--min-junction-pair-support",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_junction_pair_support",
                0,
            )
        ),
        "--min-junction-pair-supported-max-anchor",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_junction_pair_supported_max_anchor",
                0,
            )
        ),
        "--min-consolidated-records",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_consolidated_records",
                0,
            )
        ),
        "--min-consolidated-extra-records",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_consolidated_extra_records",
                0,
            )
        ),
        "--min-consolidated-read-pair-bridge-score",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_support_rejected_stitch_min_consolidated_read_pair_bridge_score",
                0,
            )
        ),
    ]
    if candidates_path is not None:
        cmd.extend(["--candidates-out", str(candidates_path)])
    source_context = stitch_source_context_path(args, run_dir, candidate_summary or {})
    if source_context is not None:
        cmd.extend(["--source-context", str(source_context)])
    if getattr(args, "left", None):
        cmd.extend(["--left", str(args.left)])
    if getattr(args, "right", None):
        cmd.extend(["--right", str(args.right)])
    if getattr(args, "mintx_revcomp_left", False):
        cmd.append("--revcomp-left")
    if getattr(args, "mintx_revcomp_right", False):
        cmd.append("--revcomp-right")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_stitch_source_extension_copy_sources",
        False,
    ):
        cmd.append("--source-extension-copy-sources")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_stitch_contained_source_copy_sources",
        False,
    ):
        cmd.append("--contained-source-copy-sources")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_stitch_allow_prefix_stitches",
        False,
    ):
        cmd.append("--allow-prefix-stitches")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_stitch_require_overlap_covers_source_extension",
        False,
    ):
        cmd.append("--require-overlap-covers-source-extension")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_stitch_drop_targets",
        False,
    ):
        cmd.append("--drop-targets")
    result["read_terminal_support_rejected_stitch_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_support_rejected_stitch_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["read_terminal_support_rejected_stitch_status"] = "ok"
    summary_row = first_tsv_row(summary_path)
    if summary_row is not None:
        result.update(prefix_keys(summary_row, "read_terminal_support_rejected_stitch_"))

    if (
        getattr(
            args,
            "mintx_component_read_terminal_support_rejected_stitch_as_assembly",
            False,
        )
        and stitch_path.exists()
    ):
        result["_assembly_override"] = str(stitch_path)
    return result


def stitch_source_context_path(
    args: argparse.Namespace,
    run_dir: Path,
    candidate_summary: dict[str, str],
) -> Path | None:
    value = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_stitch_source_context",
        None,
    )
    if not value:
        return None
    if value == "auto":
        records = candidate_summary.get("read_terminal_candidate_summary_records", "")
        return Path(records) if records else run_dir / "mintx.component_read_terminal_candidates.records.tsv"
    return Path(value)


def run_source_sink_terminal_tail_replay(
    args: argparse.Namespace,
    run_dir: Path,
    component_fasta_path: Path | None,
    source_sink_result: dict[str, str],
) -> dict[str, str]:
    replay_path = mintx_source_sink_terminal_tail_replay_path(
        getattr(args, "mintx_source_sink_terminal_tail_replay", None),
        run_dir,
        "mintx",
    )
    if replay_path is None:
        return {}

    handoff_raw = source_sink_result.get(
        "source_sink_candidate_records_terminal_tail_handoff", ""
    )
    support_raw = source_sink_result.get(
        "source_sink_candidate_records_terminal_tail_read_support", ""
    )
    handoff_path = Path(handoff_raw) if handoff_raw else None
    support_path = Path(support_raw) if support_raw else None
    summary_path = run_dir / "mintx.source_sink_terminal_tail_replay.summary.tsv"
    selected_path = run_dir / "mintx.source_sink_terminal_tail_replay.selected.tsv"
    baseline_eval_path = run_dir / "mintx.source_sink_terminal_tail_replay.baseline.eval.tsv"
    baseline_per_transcript_path = (
        run_dir / "mintx.source_sink_terminal_tail_replay.baseline.per_transcript.tsv"
    )
    replay_eval_path = run_dir / "mintx.source_sink_terminal_tail_replay.eval.tsv"
    replay_per_transcript_path = (
        run_dir / "mintx.source_sink_terminal_tail_replay.per_transcript.tsv"
    )
    delta_summary_path = (
        run_dir / "mintx.source_sink_terminal_tail_replay.delta_summary.tsv"
    )
    delta_records_path = (
        run_dir / "mintx.source_sink_terminal_tail_replay.delta_records.tsv"
    )
    log_path = run_dir / "mintx.source_sink_terminal_tail_replay.log"
    eval_log_path = run_dir / "mintx.source_sink_terminal_tail_replay.evaluate_sim.log"
    delta_log_path = run_dir / "mintx.source_sink_terminal_tail_replay.delta.log"
    result = {
        "source_sink_terminal_tail_replay_status": "",
        "source_sink_terminal_tail_replay": str(replay_path),
        "source_sink_terminal_tail_replay_component_fasta": str(
            component_fasta_path or ""
        ),
        "source_sink_terminal_tail_replay_handoff": str(handoff_path or ""),
        "source_sink_terminal_tail_replay_read_support": str(support_path or ""),
        "source_sink_terminal_tail_replay_summary": str(summary_path),
        "source_sink_terminal_tail_replay_selected": str(selected_path),
        "source_sink_terminal_tail_replay_baseline_eval": str(baseline_eval_path),
        "source_sink_terminal_tail_replay_baseline_per_transcript": str(
            baseline_per_transcript_path
        ),
        "source_sink_terminal_tail_replay_eval": str(replay_eval_path),
        "source_sink_terminal_tail_replay_per_transcript": str(
            replay_per_transcript_path
        ),
        "source_sink_terminal_tail_replay_delta_summary": str(delta_summary_path),
        "source_sink_terminal_tail_replay_delta_records": str(delta_records_path),
        "source_sink_terminal_tail_replay_log": str(log_path),
        "source_sink_terminal_tail_replay_eval_log": str(eval_log_path),
        "source_sink_terminal_tail_replay_delta_log": str(delta_log_path),
        "source_sink_terminal_tail_replay_command": "",
        "source_sink_terminal_tail_replay_eval_status": "",
        "source_sink_terminal_tail_replay_eval_command": "",
        "source_sink_terminal_tail_replay_delta_status": "",
        "source_sink_terminal_tail_replay_delta_command": "",
    }
    if component_fasta_path is None or not component_fasta_path.exists():
        result["source_sink_terminal_tail_replay_status"] = "missing_component_fasta"
        log_path.write_text(f"missing component FASTA: {component_fasta_path}\n")
        return result
    if handoff_path is None or not handoff_path.exists():
        result["source_sink_terminal_tail_replay_status"] = "missing_handoff"
        log_path.write_text(f"missing source-sink terminal-tail handoff TSV: {handoff_path}\n")
        return result
    if support_path is None or not support_path.exists():
        result["source_sink_terminal_tail_replay_status"] = "missing_read_support"
        log_path.write_text(
            f"missing source-sink terminal-tail read-support TSV: {support_path}\n"
        )
        return result

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("replay_source_sink_terminal_tails.py")),
        "--handoff",
        str(handoff_path),
        "--read-support",
        str(support_path),
        "--component-fasta",
        str(component_fasta_path),
        "--out",
        str(replay_path),
        "--summary-out",
        str(summary_path),
        "--selected-out",
        str(selected_path),
        "--min-bridge-reads",
        str(getattr(args, "mintx_source_sink_terminal_tail_replay_min_bridge_reads", 1)),
        "--min-anchor",
        str(getattr(args, "mintx_source_sink_terminal_tail_replay_min_anchor", 20)),
        "--min-tail-bases",
        str(getattr(args, "mintx_source_sink_terminal_tail_replay_min_tail_bases", 1)),
        "--max-tail-bases",
        str(getattr(args, "mintx_source_sink_terminal_tail_replay_max_tail_bases", 0)),
    ]
    for status in getattr(args, "mintx_source_sink_terminal_tail_replay_status", []):
        cmd.extend(["--status", status])
    for handoff_class in getattr(
        args, "mintx_source_sink_terminal_tail_replay_handoff_class", []
    ):
        cmd.extend(["--handoff-class", handoff_class])
    result["source_sink_terminal_tail_replay_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["source_sink_terminal_tail_replay_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["source_sink_terminal_tail_replay_status"] = "ok"
    summary_row = first_tsv_row(summary_path)
    if summary_row is not None:
        result.update(prefix_keys(summary_row, "source_sink_terminal_tail_replay_"))

    if getattr(args, "truth", None):
        eval_result = run_source_sink_terminal_tail_replay_eval(
            args,
            component_fasta_path,
            baseline_eval_path,
            baseline_per_transcript_path,
            replay_path,
            replay_eval_path,
            replay_per_transcript_path,
            eval_log_path,
        )
        result.update(eval_result)
        if eval_result.get("source_sink_terminal_tail_replay_eval_status") == "ok":
            delta_result = run_source_sink_terminal_tail_replay_delta(
                baseline_per_transcript_path,
                replay_per_transcript_path,
                selected_path,
                delta_summary_path,
                delta_records_path,
                delta_log_path,
            )
            result.update(delta_result)

    if (
        getattr(args, "mintx_source_sink_terminal_tail_replay_as_assembly", False)
        and result["source_sink_terminal_tail_replay_status"] == "ok"
        and replay_path.exists()
    ):
        result["_assembly_override"] = str(replay_path)
    return result


def run_source_sink_terminal_tail_replay_eval(
    args: argparse.Namespace,
    baseline_fasta: Path,
    baseline_eval_path: Path,
    baseline_per_transcript_path: Path,
    replay_fasta: Path,
    replay_eval_path: Path,
    replay_per_transcript_path: Path,
    log_path: Path,
) -> dict[str, str]:
    result = {
        "source_sink_terminal_tail_replay_eval_status": "",
        "source_sink_terminal_tail_replay_eval_command": "",
    }
    commands = [
        (baseline_fasta, baseline_eval_path, baseline_per_transcript_path),
        (replay_fasta, replay_eval_path, replay_per_transcript_path),
    ]
    logs: list[str] = []
    command_texts: list[str] = []
    for assembly, eval_path, per_transcript_path in commands:
        cmd = [
            sys.executable,
            str(Path(__file__).with_name("evaluate_sim.py")),
            "--truth",
            args.truth,
            "--assembly",
            str(assembly),
            "--out",
            str(eval_path),
            "--per-transcript-out",
            str(per_transcript_path),
            "-k",
            str(args.eval_k or args.k),
        ]
        command_texts.append(" ".join(cmd))
        proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if proc.stdout or proc.stderr:
            logs.append(proc.stdout + proc.stderr)
        if proc.returncode != 0:
            result["source_sink_terminal_tail_replay_eval_status"] = "failed"
            result["source_sink_terminal_tail_replay_eval_command"] = " && ".join(
                command_texts
            )
            log_path.write_text("".join(logs))
            return result
    if logs:
        log_path.write_text("".join(logs))
    result["source_sink_terminal_tail_replay_eval_status"] = "ok"
    result["source_sink_terminal_tail_replay_eval_command"] = " && ".join(command_texts)
    result.update(
        prefix_keys(
            read_metric_tsv(replay_eval_path),
            "source_sink_terminal_tail_replay_eval_",
        )
    )
    return result


def run_source_sink_terminal_tail_replay_delta(
    baseline_per_transcript_path: Path,
    replay_per_transcript_path: Path,
    selected_path: Path,
    delta_summary_path: Path,
    delta_records_path: Path,
    log_path: Path,
) -> dict[str, str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_support_rejected_replay_deltas.py")),
        "--baseline-per-transcript",
        str(baseline_per_transcript_path),
        "--replay-per-transcript",
        str(replay_per_transcript_path),
        "--selected",
        str(selected_path),
        "--out",
        str(delta_summary_path),
        "--records-out",
        str(delta_records_path),
        "--label",
        "mintx",
    ]
    result = {
        "source_sink_terminal_tail_replay_delta_status": "",
        "source_sink_terminal_tail_replay_delta_command": " ".join(cmd),
    }
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["source_sink_terminal_tail_replay_delta_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["source_sink_terminal_tail_replay_delta_status"] = "ok"
    summary_row = first_tsv_row(delta_summary_path)
    if summary_row is not None:
        result.update(
            prefix_keys(summary_row, "source_sink_terminal_tail_replay_delta_")
        )
    return result


def run_read_terminal_support_rejected_replay_eval(
    args: argparse.Namespace,
    baseline_fasta: Path,
    baseline_eval_path: Path,
    baseline_per_transcript_path: Path,
    replay_fasta: Path,
    replay_eval_path: Path,
    replay_per_transcript_path: Path,
    log_path: Path,
) -> dict[str, str]:
    result = {
        "read_terminal_support_rejected_replay_eval_status": "",
        "read_terminal_support_rejected_replay_eval_command": "",
    }
    commands = [
        (
            baseline_fasta,
            baseline_eval_path,
            baseline_per_transcript_path,
        ),
        (
            replay_fasta,
            replay_eval_path,
            replay_per_transcript_path,
        ),
    ]
    logs: list[str] = []
    command_texts: list[str] = []
    for assembly, eval_path, per_transcript_path in commands:
        cmd = [
            sys.executable,
            str(Path(__file__).with_name("evaluate_sim.py")),
            "--truth",
            args.truth,
            "--assembly",
            str(assembly),
            "--out",
            str(eval_path),
            "--per-transcript-out",
            str(per_transcript_path),
            "-k",
            str(args.eval_k or args.k),
        ]
        command_texts.append(" ".join(cmd))
        proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        if proc.stdout or proc.stderr:
            logs.append(proc.stdout + proc.stderr)
        if proc.returncode != 0:
            result["read_terminal_support_rejected_replay_eval_status"] = "failed"
            result["read_terminal_support_rejected_replay_eval_command"] = " && ".join(
                command_texts
            )
            log_path.write_text("".join(logs))
            return result
    if logs:
        log_path.write_text("".join(logs))
    result["read_terminal_support_rejected_replay_eval_status"] = "ok"
    result["read_terminal_support_rejected_replay_eval_command"] = " && ".join(
        command_texts
    )
    result.update(
        prefix_keys(
            read_metric_tsv(replay_eval_path),
            "read_terminal_support_rejected_replay_eval_",
        )
    )
    return result


def run_read_terminal_support_rejected_replay_delta(
    baseline_per_transcript_path: Path,
    replay_per_transcript_path: Path,
    selected_path: Path,
    delta_summary_path: Path,
    delta_records_path: Path,
    log_path: Path,
) -> dict[str, str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_support_rejected_replay_deltas.py")),
        "--baseline-per-transcript",
        str(baseline_per_transcript_path),
        "--replay-per-transcript",
        str(replay_per_transcript_path),
        "--selected",
        str(selected_path),
        "--out",
        str(delta_summary_path),
        "--records-out",
        str(delta_records_path),
        "--label",
        "mintx",
    ]
    result = {
        "read_terminal_support_rejected_replay_delta_status": "",
        "read_terminal_support_rejected_replay_delta_command": " ".join(cmd),
    }
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_support_rejected_replay_delta_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["read_terminal_support_rejected_replay_delta_status"] = "ok"
    summary_row = first_tsv_row(delta_summary_path)
    if summary_row is not None:
        result.update(
            prefix_keys(
                summary_row,
                "read_terminal_support_rejected_replay_delta_",
            )
        )
    return result


def run_support_rejected_partial_target_filter(
    args: argparse.Namespace,
    run_dir: Path,
    component_fasta_path: Path,
    records_path: Path,
    baseline_eval_path: Path,
    baseline_per_transcript_path: Path,
    log_path: Path,
) -> dict[str, str]:
    request = getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_candidate_filter_from_partial_targets",
        None,
    )
    if not request:
        return {}
    filter_path = (
        run_dir
        / "mintx.component_read_terminal_support_rejected_replay.partial_target_filter.tsv"
        if request == "auto"
        else Path(request)
    )
    summary_path = (
        run_dir
        / "mintx.component_read_terminal_support_rejected_replay.partial_targets.summary.tsv"
    )
    details_path = (
        run_dir
        / "mintx.component_read_terminal_support_rejected_replay.partial_targets.details.tsv"
    )
    result = {
        "read_terminal_support_rejected_replay_partial_target_filter_status": "",
        "read_terminal_support_rejected_replay_partial_target_filter": str(filter_path),
        "read_terminal_support_rejected_replay_partial_target_filter_summary": str(
            summary_path
        ),
        "read_terminal_support_rejected_replay_partial_target_filter_details": str(
            details_path
        ),
        "read_terminal_support_rejected_replay_partial_target_filter_command": "",
    }
    if getattr(args, "mintx_component_read_terminal_support_rejected_replay_candidate_filter_tsv", None):
        result["read_terminal_support_rejected_replay_partial_target_filter_status"] = (
            "skipped_explicit_filter"
        )
        return result
    if not getattr(args, "truth", None):
        result["read_terminal_support_rejected_replay_partial_target_filter_status"] = (
            "missing_truth"
        )
        return result

    eval_cmd = [
        sys.executable,
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        args.truth,
        "--assembly",
        str(component_fasta_path),
        "--out",
        str(baseline_eval_path),
        "--per-transcript-out",
        str(baseline_per_transcript_path),
        "-k",
        str(args.eval_k or args.k),
    ]
    proc = subprocess.run(eval_cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_support_rejected_replay_partial_target_filter_status"] = (
            "failed_eval"
        )
        log_path.write_text(proc.stdout + proc.stderr)
        return result

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_read_terminal_partial_targets.py")),
        "--per-transcript",
        str(baseline_per_transcript_path),
        "--candidate-records",
        str(records_path),
        "--out",
        str(summary_path),
        "--details-out",
        str(details_path),
        "--replay-candidates-out",
        str(filter_path),
        "--component-fasta",
        str(component_fasta_path),
        "--truth-fasta",
        args.truth,
        "-k",
        str(args.eval_k or args.k),
    ]
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_rows",
        False,
    ):
        cmd.append("--include-post-apply-contained")
    if getattr(
        args,
        "mintx_component_read_terminal_support_rejected_replay_resolve_record_idx_by_path",
        False,
    ):
        cmd.append("--resolve-record-idx-by-path")
    result["read_terminal_support_rejected_replay_partial_target_filter_command"] = " ".join(
        cmd
    )
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_support_rejected_replay_partial_target_filter_status"] = (
            "failed_summary"
        )
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    prune_result = prune_support_rejected_partial_target_filter_by_relation(
        filter_path,
        records_path,
        component_fasta_path,
        resolve_by_path=getattr(
            args,
            "mintx_component_read_terminal_support_rejected_replay_resolve_record_idx_by_path",
            False,
        ),
        keep_contained_source=getattr(
            args,
            "mintx_component_read_terminal_support_rejected_replay_copy_contained_source_rows",
            False,
        ),
    )
    result["read_terminal_support_rejected_replay_partial_target_filter_status"] = "ok"
    result.update(
        prefix_keys(
            prune_result,
            "read_terminal_support_rejected_replay_partial_target_filter_",
        )
    )
    result["read_terminal_support_rejected_replay_partial_target_filter_rows"] = str(
        len(read_tsv_rows(filter_path))
    )
    summary_rows = read_tsv_rows(summary_path)
    result[
        "read_terminal_support_rejected_replay_partial_target_filter_summary_rows"
    ] = str(len(summary_rows))
    result[
        "read_terminal_support_rejected_replay_partial_target_filter_replay_candidate_rows"
    ] = sum_tsv_number(summary_rows, "expected_side_replay_candidate_rows")
    return result


def prune_support_rejected_partial_target_filter_by_relation(
    filter_path: Path,
    records_path: Path,
    component_fasta_path: Path,
    resolve_by_path: bool,
    keep_contained_source: bool = False,
) -> dict[str, str]:
    filter_rows, filter_fields = read_tsv_rows_with_fieldnames(filter_path)
    records_by_candidate_id = {
        row.get("candidate_id", ""): row
        for row in read_tsv_rows(records_path)
        if row.get("candidate_id", "")
    }
    component_records = read_fasta_records(component_fasta_path)
    path_index = component_record_path_index(component_records)
    relation_counts: Counter[str] = Counter()
    resolution_counts: Counter[str] = Counter()
    kept_rows: list[dict[str, str]] = []
    annotated_rows: list[dict[str, str]] = []
    for filter_row in filter_rows:
        candidate_id = filter_row.get("candidate_id", "")
        record_row = records_by_candidate_id.get(candidate_id, {})
        relation_row = dict(record_row)
        relation_row.update(filter_row)
        relation_row.update(
            {
                key: value
                for key, value in record_row.items()
                if key not in relation_row or relation_row[key] == ""
            }
        )
        resolved_idx, source_resolution, original_idx = resolve_component_record_idx(
            relation_row,
            path_index,
            resolve_by_path,
        )
        relation, added_bases = support_rejected_candidate_sequence_relation(
            relation_row,
            component_records,
            resolved_idx,
        )
        relation_counts[relation] += 1
        resolution_counts[source_resolution] += 1
        annotated = dict(filter_row)
        annotated["replay_candidate_sequence_relation"] = relation
        annotated["replay_candidate_sequence_added_bases"] = added_bases
        annotated["replay_source_resolution"] = source_resolution
        annotated["replay_resolved_record_idx"] = str(resolved_idx)
        annotated["replay_original_record_idx"] = str(original_idx)
        annotated_rows.append(annotated)
        if is_replay_extension_relation(
            relation_row.get("side", ""), relation, added_bases
        ) or (keep_contained_source and relation == "candidate_contained_by_source"):
            kept_rows.append(annotated)
    fields = list(filter_fields)
    for field in [
        "replay_candidate_sequence_relation",
        "replay_candidate_sequence_added_bases",
        "replay_source_resolution",
        "replay_resolved_record_idx",
        "replay_original_record_idx",
    ]:
        if field not in fields:
            fields.append(field)
    write_tsv_rows(filter_path, kept_rows, fields)
    audit_path = filter_path.with_suffix(".relation_audit.tsv")
    write_tsv_rows(audit_path, annotated_rows, fields)
    return {
        "raw_rows": str(len(filter_rows)),
        "relation_kept_rows": str(len(kept_rows)),
        "relation_pruned_rows": str(len(filter_rows) - len(kept_rows)),
        "relation_counts": format_counts(relation_counts),
        "source_resolution_counts": format_counts(resolution_counts),
        "relation_audit": str(audit_path),
    }


def read_tsv_rows_with_fieldnames(path: Path) -> tuple[list[dict[str, str]], list[str]]:
    if not path.exists():
        return [], []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        rows = list(reader)
        return rows, list(reader.fieldnames or [])


def component_record_path_index(
    records: list[tuple[str, str, str]]
) -> tuple[dict[str, int], set[str], dict[str, int], set[str]]:
    exact_positions: dict[str, list[int]] = {}
    normalized_positions: dict[str, list[int]] = {}
    for idx, (_name, header, _seq) in enumerate(records):
        record_path = component_record_path_from_header(header)
        if not record_path:
            continue
        exact_positions.setdefault(record_path, []).append(idx)
        normalized = normalize_component_record_path(record_path)
        if normalized:
            normalized_positions.setdefault(normalized, []).append(idx)
    exact = {
        record_path: positions[0]
        for record_path, positions in exact_positions.items()
        if len(positions) == 1
    }
    exact_ambiguous = {
        record_path for record_path, positions in exact_positions.items() if len(positions) > 1
    }
    normalized = {
        record_path: positions[0]
        for record_path, positions in normalized_positions.items()
        if len(positions) == 1
    }
    normalized_ambiguous = {
        record_path
        for record_path, positions in normalized_positions.items()
        if len(positions) > 1
    }
    return exact, exact_ambiguous, normalized, normalized_ambiguous


def component_record_path_from_header(header: str) -> str:
    match = re.search(r"(?:^|\s)path=([^\s]+)", header)
    return match.group(1) if match else ""


def normalize_component_record_path(record_path: str) -> str:
    return record_path.strip().split("|", 1)[0]


def resolve_component_record_idx(
    row: dict[str, str],
    path_index: tuple[dict[str, int], set[str], dict[str, int], set[str]],
    resolve_by_path: bool,
) -> tuple[int, str, int]:
    original_idx = parse_int_value(row.get("record_idx", "-1"))
    if resolve_by_path:
        exact, exact_ambiguous, normalized, normalized_ambiguous = path_index
        row_path = row.get("record_path", "").strip()
        if row_path:
            if row_path in exact_ambiguous:
                return original_idx, "path_ambiguous", original_idx
            if row_path in exact:
                return exact[row_path], "path_exact", original_idx
            normalized_path = normalize_component_record_path(row_path)
            if normalized_path in normalized_ambiguous:
                return original_idx, "path_normalized_ambiguous", original_idx
            if normalized_path in normalized:
                return normalized[normalized_path], "path_normalized", original_idx
            return original_idx, "path_missing", original_idx
    return original_idx, "record_idx", original_idx


def support_rejected_candidate_sequence_relation(
    row: dict[str, str],
    records: list[tuple[str, str, str]],
    record_idx: int,
) -> tuple[str, str]:
    if record_idx < 0 or record_idx >= len(records):
        return "record_idx_invalid", ""
    source = records[record_idx][2].upper()
    candidate_sequence = row.get("candidate_sequence", "").upper()
    side = row.get("side", "")
    if side == "prefix" and candidate_sequence.endswith(source):
        return "prefix_added", str(len(candidate_sequence) - len(source))
    if side == "suffix" and candidate_sequence.startswith(source):
        return "suffix_added", str(len(candidate_sequence) - len(source))
    if candidate_sequence.startswith(source):
        return "starts_with_source", str(len(candidate_sequence) - len(source))
    if candidate_sequence.endswith(source):
        return "ends_with_source", str(len(candidate_sequence) - len(source))
    if source and source in candidate_sequence:
        return "contains_source_internal", ""
    if candidate_sequence and candidate_sequence in source:
        return "candidate_contained_by_source", ""
    return "no_source_subsequence", ""


def is_replay_extension_relation(side: str, relation: str, added_bases: str) -> bool:
    if not parse_int_value(added_bases):
        return False
    return (side == "prefix" and relation == "prefix_added") or (
        side == "suffix" and relation == "suffix_added"
    )


def format_counts(counts: Counter[str]) -> str:
    return ";".join(f"{key}:{counts[key]}" for key in sorted(counts) if key)


def run_recall_failure_summary(
    args: argparse.Namespace,
    name: str,
    run_dir: Path,
    per_transcript_path: Path | None,
    per_record_path: Path | None,
) -> dict[str, str]:
    summary_path = recall_failure_summary_path(
        recall_failure_summary_output_value(args), run_dir, name
    )
    if summary_path is None:
        return {}

    opportunities_path = recall_failure_opportunity_path(
        getattr(args, "recall_failure_opportunity_out", None), run_dir, name
    )
    opportunity_plan_path = recall_failure_opportunity_plan_path(
        getattr(args, "recall_failure_opportunity_plan_out", None), run_dir, name
    )
    log_path = run_dir / f"{name}.recall_failures.log"
    result = {
        "recall_failure_summary_status": "",
        "recall_failure_summary": str(summary_path),
        "recall_failure_opportunities": str(opportunities_path or ""),
        "recall_failure_opportunity_plan": str(opportunity_plan_path or ""),
        "recall_failure_summary_log": str(log_path),
        "recall_failure_summary_command": "",
    }
    if per_transcript_path is None or not per_transcript_path.exists():
        result["recall_failure_summary_status"] = "missing_per_transcript"
        log_path.write_text(f"missing per-transcript detail TSV: {per_transcript_path}\n")
        return result

    case = f"{name}:{per_transcript_path}"
    if per_record_path is not None and per_record_path.exists():
        case = f"{case}:{per_record_path}"
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_recall_failures.py")),
        "--case",
        case,
        "--out",
        str(summary_path),
        "--full-threshold",
        f"{args.recall_failure_full_threshold:.12g}",
        "--near-margin",
        f"{args.recall_failure_near_margin:.12g}",
        "--min-partial-coverage",
        f"{args.recall_failure_min_partial_coverage:.12g}",
    ]
    if opportunities_path is not None:
        cmd.extend(["--opportunity-out", str(opportunities_path)])
    if opportunity_plan_path is not None:
        cmd.extend(["--opportunity-plan-out", str(opportunity_plan_path)])
    result["recall_failure_summary_command"] = " ".join(cmd)
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["recall_failure_summary_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)

    result["recall_failure_summary_status"] = "ok"
    summary_row = first_tsv_row(summary_path)
    if summary_row is not None:
        result.update(prefix_keys(summary_row, "recall_failure_"))
    return result


def run_tool_truth_eval(
    args: argparse.Namespace,
    name: str,
    run_dir: Path,
    assembly: Path | None,
) -> tuple[dict[str, str], Path | None, Path | None]:
    if assembly is None:
        return {"eval_status": "missing_assembly"}, None, None

    eval_path = run_dir / f"{name}.eval.tsv"
    details_path = (
        run_dir / f"{name}.per_transcript.tsv"
        if args.per_transcript_details or recall_failure_summary_output_value(args)
        else None
    )
    record_details_path = (
        run_dir / f"{name}.per_record.tsv" if args.per_record_details else None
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
        str(args.eval_k or args.k),
    ]
    if details_path is not None:
        eval_cmd.extend(["--per-transcript-out", str(details_path)])
    if record_details_path is not None:
        eval_cmd.extend(["--per-record-out", str(record_details_path)])

    result: dict[str, str] = {
        "eval_status": "",
        "eval_command": " ".join(eval_cmd),
    }
    eval_proc = subprocess.run(
        eval_cmd,
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
    )
    result["eval_status"] = "ok" if eval_proc.returncode == 0 else "failed"
    if eval_proc.returncode != 0:
        (run_dir / f"{name}.evaluate_sim.log").write_text(
            eval_proc.stdout + eval_proc.stderr
        )
        return result, details_path, record_details_path

    result.update(prefix_keys(read_metric_tsv(eval_path), "eval_"))
    if details_path is not None and details_path.exists():
        result["eval_per_transcript"] = str(details_path)
    if record_details_path is not None and record_details_path.exists():
        result["eval_per_record"] = str(record_details_path)
    result.update(
        run_recall_failure_summary(
            args,
            name,
            run_dir,
            details_path,
            record_details_path,
        )
    )
    return result, details_path, record_details_path


def run_gene_isoform_call_eval(
    args: argparse.Namespace,
    name: str,
    run_dir: Path,
    assembly: Path | None,
) -> dict[str, str]:
    if assembly is None:
        return {"eval_gene_isoform_status": "missing_assembly"}

    eval_path = run_dir / f"{name}.gene_isoform_eval.tsv"
    per_record_path = run_dir / f"{name}.gene_isoform.per_record.tsv"
    split_diagnostics_path = run_dir / f"{name}.gene_isoform.splits.tsv"
    log_path = run_dir / f"{name}.gene_isoform_eval.log"
    cmd = [
        "python3",
        str(Path(__file__).with_name("evaluate_gene_isoform_calls.py")),
        "--truth",
        args.truth,
        "--assembly",
        str(assembly),
        "--tool",
        name,
        "--out",
        str(eval_path),
        "--per-record-out",
        str(per_record_path),
        "--split-diagnostics-out",
        str(split_diagnostics_path),
        "-k",
        str(args.eval_k or args.k),
    ]
    result = {
        "eval_gene_isoform_status": "",
        "eval_gene_isoform": str(eval_path),
        "eval_gene_isoform_per_record": str(per_record_path),
        "eval_gene_isoform_split_diagnostics": str(split_diagnostics_path),
        "eval_gene_isoform_log": str(log_path),
        "eval_gene_isoform_command": " ".join(cmd),
    }
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    result["eval_gene_isoform_status"] = "ok" if proc.returncode == 0 else "failed"
    if proc.returncode != 0:
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    result.update(prefix_keys(read_metric_tsv(eval_path), "eval_gene_isoform_"))
    return result


def read_terminal_candidate_summary_command(
    args: argparse.Namespace,
    candidates_path: Path,
    summary_path: Path,
    records_path: Path,
    fasta_path: Path,
    strata_path: Path,
    gates_path: Path,
    compound_gates_path: Path,
    recommendation_path: Path,
    variant_plan_path: Path,
    per_record_path: Path | None = None,
    boundary_container_records_path: Path | None = None,
    boundary_container_unmatched_path: Path | None = None,
) -> list[str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_read_terminal_candidates.py")),
        f"mintx={candidates_path}",
        "--out",
        str(summary_path),
        "--records-out",
        str(records_path),
        "--candidate-fasta-out",
        str(fasta_path),
        "--strata-out",
        str(strata_path),
        "--gate-summary-out",
        str(gates_path),
        "--recommendation-out",
        str(recommendation_path),
        "--variant-plan-out",
        str(variant_plan_path),
    ]
    for field in args.mintx_component_read_terminal_candidate_summary_gate_field:
        cmd.extend(["--gate-field", field])
    compound_gates = args.mintx_component_read_terminal_candidate_summary_compound_gate
    if compound_gates:
        cmd.extend(["--compound-gate-summary-out", str(compound_gates_path)])
        for gate in compound_gates:
            cmd.extend(["--compound-gate", gate])
    relation_guard = getattr(
        args,
        "mintx_component_read_terminal_candidate_summary_recommendation_require_max_shared_path_relation",
        "any",
    )
    if relation_guard != "any":
        cmd.extend(
            [
                "--recommendation-require-max-shared-path-relation",
                relation_guard,
            ]
        )
    if per_record_path is not None:
        cmd.extend(["--per-record", f"mintx={per_record_path}"])
    if boundary_container_records_path is not None:
        cmd.extend(
            [
                "--boundary-container-records",
                f"mintx={boundary_container_records_path}",
            ]
        )
        if boundary_container_unmatched_path is not None:
            cmd.extend(
                [
                    "--boundary-container-unmatched-out",
                    str(boundary_container_unmatched_path),
                ]
            )
    return cmd


def run_read_terminal_candidate_truth_eval(
    args: argparse.Namespace,
    fasta_path: Path,
    eval_path: Path,
    per_record_path: Path,
    log_path: Path,
) -> dict[str, str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        args.truth,
        "--assembly",
        str(fasta_path),
        "--out",
        str(eval_path),
        "--per-record-out",
        str(per_record_path),
        "-k",
        str(args.eval_k or args.k),
    ]
    result = {
        "read_terminal_candidate_summary_truth_status": "",
        "read_terminal_candidate_summary_truth_eval": str(eval_path),
        "read_terminal_candidate_summary_truth_per_record": str(per_record_path),
        "read_terminal_candidate_summary_truth_log": str(log_path),
        "read_terminal_candidate_summary_truth_command": " ".join(cmd),
    }
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_candidate_summary_truth_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["read_terminal_candidate_summary_truth_status"] = "ok"
    return result


def read_terminal_candidate_summary_metrics(
    summary_path: Path,
    compound_gates_path: Path,
    recommendation_path: Path,
) -> dict[str, str]:
    result: dict[str, str] = {}
    summary_row = first_tsv_row(summary_path)
    if summary_row is not None:
        for source_key, target_key in [
            ("rows", "rows"),
            ("accepted", "accepted"),
            ("novelty_rejected", "novelty_rejected"),
            ("support_rejected", "support_rejected"),
            ("boundary_container_source_rows", "boundary_container_source_rows"),
            ("boundary_container_source_accepted", "boundary_container_source_accepted"),
            (
                "boundary_container_source_novelty_rejected",
                "boundary_container_source_novelty_rejected",
            ),
            (
                "boundary_container_source_support_rejected",
                "boundary_container_source_support_rejected",
            ),
            (
                "boundary_container_source_extension_bases_sum",
                "boundary_container_source_extension_bases_sum",
            ),
            ("boundary_container_records_sum", "boundary_container_records_sum"),
            (
                "boundary_container_truth_supported_records_sum",
                "boundary_container_truth_supported_records_sum",
            ),
            (
                "boundary_container_truth_uncontained_records_sum",
                "boundary_container_truth_uncontained_records_sum",
            ),
            ("boundary_container_input_records", "boundary_container_input_records"),
            (
                "boundary_container_input_unique_containers",
                "boundary_container_input_unique_containers",
            ),
            ("boundary_container_matched_records", "boundary_container_matched_records"),
            (
                "boundary_container_matched_unique_containers",
                "boundary_container_matched_unique_containers",
            ),
            (
                "boundary_container_unmatched_records",
                "boundary_container_unmatched_records",
            ),
            (
                "boundary_container_unmatched_unique_containers",
                "boundary_container_unmatched_unique_containers",
            ),
            (
                "boundary_container_unmatched_truth_supported_records",
                "boundary_container_unmatched_truth_supported_records",
            ),
            (
                "boundary_container_unmatched_truth_uncontained_records",
                "boundary_container_unmatched_truth_uncontained_records",
            ),
            ("truth_evaluated_records", "truth_evaluated_records"),
            ("truth_supported_records", "truth_supported_records"),
            ("truth_uncontained_records", "truth_uncontained_records"),
            ("local_pass_truth_supported_records", "local_pass_truth_supported_records"),
            ("local_pass_truth_uncontained_records", "local_pass_truth_uncontained_records"),
            (
                "source_local_pass_truth_supported_records",
                "source_local_pass_truth_supported_records",
            ),
            (
                "source_local_pass_truth_uncontained_records",
                "source_local_pass_truth_uncontained_records",
            ),
        ]:
            result[f"read_terminal_candidate_summary_{target_key}"] = summary_row.get(
                source_key, ""
            )

    compound_row = first_tsv_row(compound_gates_path)
    if compound_row is not None:
        for source_key, target_key in [
            ("gate", "best_compound_gate"),
            ("term_count", "best_compound_gate_term_count"),
            ("numeric_records", "best_compound_gate_numeric_records"),
            ("truth_evaluated_records", "best_compound_gate_truth_evaluated_records"),
            ("truth_supported_total", "best_compound_gate_truth_supported_total"),
            ("truth_supported_kept", "best_compound_gate_truth_supported_kept"),
            ("truth_supported_dropped", "best_compound_gate_truth_supported_dropped"),
            ("truth_supported_recall", "best_compound_gate_truth_supported_recall"),
            ("truth_uncontained_total", "best_compound_gate_truth_uncontained_total"),
            ("truth_uncontained_kept", "best_compound_gate_truth_uncontained_kept"),
            ("truth_uncontained_dropped", "best_compound_gate_truth_uncontained_dropped"),
            (
                "truth_uncontained_drop_rate",
                "best_compound_gate_truth_uncontained_drop_rate",
            ),
            ("accepted_kept", "best_compound_gate_accepted_kept"),
            ("novelty_rejected_kept", "best_compound_gate_novelty_rejected_kept"),
        ]:
            result[f"read_terminal_candidate_summary_{target_key}"] = compound_row.get(
                source_key, ""
            )
    recommendation_row = first_tsv_row(recommendation_path)
    if recommendation_row is not None:
        for source_key, target_key in [
            ("recommended", "recommended"),
            ("recommendation_status", "recommended_status"),
            ("recommendation_reason", "recommended_reason"),
            ("recommendation_score", "recommended_score"),
            ("gate", "recommended_gate"),
            ("term_count", "recommended_gate_term_count"),
            ("mintx_arg", "recommended_mintx_arg"),
            ("compare_arg", "recommended_compare_arg"),
            ("panel_arg", "recommended_panel_arg"),
            ("compare_variant", "recommended_compare_variant"),
            ("compare_variant_arg", "recommended_compare_variant_arg"),
            ("truth_supported_recall", "recommended_truth_supported_recall"),
            ("truth_uncontained_dropped", "recommended_truth_uncontained_dropped"),
            ("truth_uncontained_drop_rate", "recommended_truth_uncontained_drop_rate"),
        ]:
            result[f"read_terminal_candidate_summary_{target_key}"] = (
                recommendation_row.get(source_key, "")
            )
    return result


def read_terminal_mate_union_probe_command(
    args: argparse.Namespace,
    applied_path: Path,
    component_fasta_path: Path,
    candidates_path: Path,
    fasta_path: Path,
    probe_summary_path: Path,
) -> list[str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("probe_read_terminal_mate_unions.py")),
        f"mintx={applied_path}",
        "--component-fasta",
        f"mintx={component_fasta_path}",
        "--out",
        str(candidates_path),
        "--fasta-out",
        str(fasta_path),
        "--summary-out",
        str(probe_summary_path),
        "--min-overlap",
        str(getattr(args, "mintx_component_read_terminal_mate_union_min_overlap", 25)),
        "--alignment-mode",
        getattr(args, "mintx_component_read_terminal_mate_union_alignment_mode", "terminal"),
        "--component-mate-scan",
        getattr(args, "mintx_component_read_terminal_mate_union_component_mate_scan", "none"),
        "--require-path-relation",
        getattr(
            args,
            "mintx_component_read_terminal_mate_union_require_path_relation",
            "terminal_extension_or_overlap",
        ),
    ]
    for mate_kind in getattr(args, "mintx_component_read_terminal_mate_union_mate_kind", []):
        cmd.extend(["--mate-kind", mate_kind])
    if getattr(args, "mintx_component_read_terminal_mate_union_fasta_include_contained", False):
        cmd.append("--fasta-include-contained")
    return cmd


def run_read_terminal_mate_union_candidate_truth_eval(
    args: argparse.Namespace,
    fasta_path: Path,
    eval_path: Path,
    per_record_path: Path,
    log_path: Path,
) -> dict[str, str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        args.truth,
        "--assembly",
        str(fasta_path),
        "--out",
        str(eval_path),
        "--per-record-out",
        str(per_record_path),
        "-k",
        str(args.eval_k or args.k),
    ]
    result = {
        "read_terminal_mate_union_candidate_truth_status": "",
        "read_terminal_mate_union_candidate_truth_eval": str(eval_path),
        "read_terminal_mate_union_candidate_truth_per_record": str(per_record_path),
        "read_terminal_mate_union_candidate_truth_log": str(log_path),
        "read_terminal_mate_union_candidate_truth_command": " ".join(cmd),
    }
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_mate_union_candidate_truth_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["read_terminal_mate_union_candidate_truth_status"] = "ok"
    return result


def read_terminal_mate_union_summary_command(
    args: argparse.Namespace,
    candidates_path: Path,
    candidate_per_record_path: Path,
    source_per_record_path: Path,
    summary_path: Path,
    records_path: Path,
    recommendation_path: Path,
) -> list[str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_read_terminal_mate_union_candidates.py")),
        f"mintx={candidates_path}",
        "--candidate-per-record",
        f"mintx={candidate_per_record_path}",
        "--source-per-record",
        f"mintx={source_per_record_path}",
        "--out",
        str(summary_path),
        "--records-out",
        str(records_path),
        "--recommendation-out",
        str(recommendation_path),
        "--min-candidate-truth-evaluated",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_candidate_truth_evaluated",
                1.0,
            )
        ),
        "--min-candidate-truth-supported",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_candidate_truth_supported",
                0.0,
            )
        ),
        "--min-candidate-contains-truth",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_truth",
                0.0,
            )
        ),
        "--min-candidate-contains-component-records",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_component_records",
                0.0,
            )
        ),
        "--min-candidate-contains-extra-component-records",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_extra_component_records",
                0.0,
            )
        ),
        "--min-candidate-contains-extra-anchor-score",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_candidate_contains_extra_anchor_score",
                0.0,
            )
        ),
        "--min-extra-terminal-path-candidate-truth-supported",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_candidate_truth_supported",
                0.0,
            )
        ),
        "--min-extra-terminal-path-truth-class-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_truth_class_improved",
                0.0,
            )
        ),
        "--min-extra-terminal-path-terminal-gap-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_terminal_path_terminal_gap_improved",
                0.0,
            )
        ),
        "--min-extra-one-ended-path-candidate-truth-supported",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_candidate_truth_supported",
                0.0,
            )
        ),
        "--min-extra-one-ended-path-truth-class-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_truth_class_improved",
                0.0,
            )
        ),
        "--min-extra-one-ended-path-terminal-gap-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_terminal_gap_improved",
                0.0,
            )
        ),
        "--min-extra-one-ended-path-coverage-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_coverage_improved",
                0.0,
            )
        ),
        "--min-extra-one-ended-path-same-truth-hit",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_extra_one_ended_path_same_truth_hit",
                0.0,
            )
        ),
        "--min-one-ended-branch-risk-rescue-rows",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_one_ended_branch_risk_rescue_rows",
                0.0,
            )
        ),
        "--min-one-ended-branch-risk-rescue-truth-class-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_one_ended_branch_risk_rescue_truth_class_improved",
                0.0,
            )
        ),
        "--min-truth-class-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_truth_class_improved",
                0.0,
            )
        ),
        "--min-terminal-gap-improved",
        str(
            getattr(
                args,
                "mintx_component_read_terminal_mate_union_summary_min_terminal_gap_improved",
                1.0,
            )
        ),
    ]
    optional_thresholds = [
        (
            "mintx_component_read_terminal_mate_union_summary_min_coverage_delta_median",
            "--min-coverage-delta-median",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_candidate_truth_uncontained",
            "--max-extra-terminal-path-candidate-truth-uncontained",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_truth_class_worsened",
            "--max-extra-terminal-path-truth-class-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_terminal_path_terminal_gap_worsened",
            "--max-extra-terminal-path-terminal-gap-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_candidate_truth_uncontained",
            "--max-extra-one-ended-path-candidate-truth-uncontained",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_truth_class_worsened",
            "--max-extra-one-ended-path-truth-class-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_terminal_gap_worsened",
            "--max-extra-one-ended-path-terminal-gap-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_coverage_worsened",
            "--max-extra-one-ended-path-coverage-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_changed_truth_hit",
            "--max-extra-one-ended-path-changed-truth-hit",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_branch_risk_rows",
            "--max-extra-one-ended-path-branch-risk-rows",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_extra_one_ended_path_branch_risk_divergence_units",
            "--max-extra-one-ended-path-branch-risk-divergence-units",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_one_ended_branch_risk_rescue_truth_class_worsened",
            "--max-one-ended-branch-risk-rescue-truth-class-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_one_ended_branch_risk_rescue_coverage_worsened",
            "--max-one-ended-branch-risk-rescue-coverage-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_one_ended_branch_risk_rescue_divergence_units",
            "--max-one-ended-branch-risk-rescue-divergence-units",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_truth_class_worsened",
            "--max-truth-class-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_terminal_gap_worsened",
            "--max-terminal-gap-worsened",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_candidate_truth_uncontained",
            "--max-candidate-truth-uncontained",
        ),
        (
            "mintx_component_read_terminal_mate_union_summary_max_candidate_uncontained_novel",
            "--max-candidate-uncontained-novel",
        ),
    ]
    for attr, flag in optional_thresholds:
        value = getattr(args, attr, None)
        if value is not None:
            cmd.extend([flag, str(value)])
    if getattr(args, "mintx_component_read_terminal_mate_union_summary_require_recommendation", False):
        cmd.append("--require-recommendation")
    if getattr(args, "truth", None):
        cmd.extend(["--truth", f"mintx={args.truth}"])
    return cmd


def read_terminal_mate_union_summary_metrics(
    summary_path: Path,
    recommendation_path: Path,
) -> dict[str, str]:
    result: dict[str, str] = {}
    rows = read_tsv_rows(summary_path)
    for source_key, target_key in [
        ("rows", "rows"),
        ("unique_candidate_sequences", "unique_candidate_sequences"),
        ("source_truth_evaluated", "source_truth_evaluated"),
        ("candidate_truth_evaluated", "candidate_truth_evaluated"),
        ("source_truth_supported", "source_truth_supported"),
        ("candidate_truth_supported", "candidate_truth_supported"),
        ("source_truth_contained", "source_truth_contained"),
        ("candidate_truth_contained", "candidate_truth_contained"),
        ("source_contains_truth", "source_contains_truth"),
        ("candidate_contains_truth", "candidate_contains_truth"),
        ("source_truth_uncontained", "source_truth_uncontained"),
        ("candidate_truth_uncontained", "candidate_truth_uncontained"),
        (
            "candidate_uncontained_truth_kmer_supported",
            "candidate_uncontained_truth_kmer_supported",
        ),
        ("candidate_uncontained_novel", "candidate_uncontained_novel"),
        ("extra_candidate_rows", "extra_candidate_rows"),
        ("extra_candidate_truth_evaluated", "extra_candidate_truth_evaluated"),
        ("extra_candidate_truth_supported", "extra_candidate_truth_supported"),
        ("extra_candidate_contains_truth", "extra_candidate_contains_truth"),
        ("extra_candidate_truth_uncontained", "extra_candidate_truth_uncontained"),
        ("extra_candidate_uncontained_novel", "extra_candidate_uncontained_novel"),
        ("extra_truth_class_improved", "extra_truth_class_improved"),
        ("extra_truth_class_worsened", "extra_truth_class_worsened"),
        ("extra_truth_class_unchanged", "extra_truth_class_unchanged"),
        ("extra_terminal_gap_improved", "extra_terminal_gap_improved"),
        ("extra_terminal_gap_worsened", "extra_terminal_gap_worsened"),
        ("extra_terminal_gap_unchanged", "extra_terminal_gap_unchanged"),
        ("extra_terminal_gap_delta_evaluated", "extra_terminal_gap_delta_evaluated"),
        ("extra_terminal_path_candidate_rows", "extra_terminal_path_candidate_rows"),
        (
            "extra_terminal_path_candidate_truth_evaluated",
            "extra_terminal_path_candidate_truth_evaluated",
        ),
        (
            "extra_terminal_path_candidate_truth_supported",
            "extra_terminal_path_candidate_truth_supported",
        ),
        (
            "extra_terminal_path_candidate_contains_truth",
            "extra_terminal_path_candidate_contains_truth",
        ),
        (
            "extra_terminal_path_candidate_truth_uncontained",
            "extra_terminal_path_candidate_truth_uncontained",
        ),
        (
            "extra_terminal_path_candidate_uncontained_novel",
            "extra_terminal_path_candidate_uncontained_novel",
        ),
        (
            "extra_terminal_path_truth_class_improved",
            "extra_terminal_path_truth_class_improved",
        ),
        (
            "extra_terminal_path_truth_class_worsened",
            "extra_terminal_path_truth_class_worsened",
        ),
        (
            "extra_terminal_path_truth_class_unchanged",
            "extra_terminal_path_truth_class_unchanged",
        ),
        (
            "extra_terminal_path_terminal_gap_improved",
            "extra_terminal_path_terminal_gap_improved",
        ),
        (
            "extra_terminal_path_terminal_gap_worsened",
            "extra_terminal_path_terminal_gap_worsened",
        ),
        (
            "extra_terminal_path_terminal_gap_unchanged",
            "extra_terminal_path_terminal_gap_unchanged",
        ),
        (
            "extra_terminal_path_terminal_gap_delta_evaluated",
            "extra_terminal_path_terminal_gap_delta_evaluated",
        ),
        (
            "extra_one_ended_path_candidate_rows",
            "extra_one_ended_path_candidate_rows",
        ),
        (
            "extra_one_ended_path_candidate_truth_evaluated",
            "extra_one_ended_path_candidate_truth_evaluated",
        ),
        (
            "extra_one_ended_path_candidate_truth_supported",
            "extra_one_ended_path_candidate_truth_supported",
        ),
        (
            "extra_one_ended_path_candidate_truth_uncontained",
            "extra_one_ended_path_candidate_truth_uncontained",
        ),
        (
            "extra_one_ended_path_truth_class_improved",
            "extra_one_ended_path_truth_class_improved",
        ),
        (
            "extra_one_ended_path_truth_class_worsened",
            "extra_one_ended_path_truth_class_worsened",
        ),
        (
            "extra_one_ended_path_terminal_gap_improved",
            "extra_one_ended_path_terminal_gap_improved",
        ),
        (
            "extra_one_ended_path_terminal_gap_worsened",
            "extra_one_ended_path_terminal_gap_worsened",
        ),
        (
            "extra_one_ended_path_coverage_improved",
            "extra_one_ended_path_coverage_improved",
        ),
        (
            "extra_one_ended_path_coverage_worsened",
            "extra_one_ended_path_coverage_worsened",
        ),
        (
            "extra_one_ended_path_coverage_delta_evaluated",
            "extra_one_ended_path_coverage_delta_evaluated",
        ),
        (
            "extra_one_ended_path_same_truth_hit",
            "extra_one_ended_path_same_truth_hit",
        ),
        (
            "extra_one_ended_path_changed_truth_hit",
            "extra_one_ended_path_changed_truth_hit",
        ),
        (
            "extra_one_ended_path_truth_hit_evaluated",
            "extra_one_ended_path_truth_hit_evaluated",
        ),
        (
            "extra_one_ended_path_branch_risk_rows",
            "extra_one_ended_path_branch_risk_rows",
        ),
        (
            "extra_one_ended_path_branch_risk_candidate_truth_uncontained",
            "extra_one_ended_path_branch_risk_candidate_truth_uncontained",
        ),
        (
            "extra_one_ended_path_branch_risk_truth_class_worsened",
            "extra_one_ended_path_branch_risk_truth_class_worsened",
        ),
        (
            "extra_one_ended_path_branch_risk_coverage_worsened",
            "extra_one_ended_path_branch_risk_coverage_worsened",
        ),
        (
            "extra_one_ended_path_branch_risk_divergence_units_max",
            "extra_one_ended_path_branch_risk_divergence_units_max",
        ),
        (
            "extra_one_ended_path_branch_risk_source_unique_units_max",
            "extra_one_ended_path_branch_risk_source_unique_units_max",
        ),
        (
            "extra_one_ended_path_branch_risk_mate_unique_units_max",
            "extra_one_ended_path_branch_risk_mate_unique_units_max",
        ),
        (
            "extra_one_ended_path_branch_risk_extra_anchor_score_max",
            "extra_one_ended_path_branch_risk_extra_anchor_score_max",
        ),
        (
            "one_ended_branch_risk_rescue_rows",
            "one_ended_branch_risk_rescue_rows",
        ),
        (
            "one_ended_branch_risk_rescue_candidate_truth_supported",
            "one_ended_branch_risk_rescue_candidate_truth_supported",
        ),
        (
            "one_ended_branch_risk_rescue_truth_class_improved",
            "one_ended_branch_risk_rescue_truth_class_improved",
        ),
        (
            "one_ended_branch_risk_rescue_truth_class_worsened",
            "one_ended_branch_risk_rescue_truth_class_worsened",
        ),
        (
            "one_ended_branch_risk_rescue_coverage_improved",
            "one_ended_branch_risk_rescue_coverage_improved",
        ),
        (
            "one_ended_branch_risk_rescue_coverage_worsened",
            "one_ended_branch_risk_rescue_coverage_worsened",
        ),
        (
            "one_ended_branch_risk_rescue_divergence_units_max",
            "one_ended_branch_risk_rescue_divergence_units_max",
        ),
        ("truth_class_improved", "truth_class_improved"),
        ("truth_class_worsened", "truth_class_worsened"),
        ("terminal_gap_improved", "terminal_gap_improved"),
        ("terminal_gap_worsened", "terminal_gap_worsened"),
        ("terminal_gap_unchanged", "terminal_gap_unchanged"),
        ("terminal_gap_delta_evaluated", "terminal_gap_delta_evaluated"),
    ]:
        value = sum_tsv_number(rows, source_key)
        if value != "":
            result[f"read_terminal_mate_union_summary_{target_key}"] = value
    for source_key, target_key in [
        (
            "candidate_contains_component_records_max",
            "candidate_contains_component_records_max",
        ),
        (
            "candidate_contains_extra_component_records_max",
            "candidate_contains_extra_component_records_max",
        ),
        (
            "candidate_bridge_evidence_bases_max",
            "candidate_bridge_evidence_bases_max",
        ),
        (
            "candidate_contains_component_anchor_score_max",
            "candidate_contains_component_anchor_score_max",
        ),
        (
            "candidate_contains_extra_anchor_score_max",
            "candidate_contains_extra_anchor_score_max",
        ),
    ]:
        value = max_tsv_number(rows, source_key)
        if value != "":
            result[f"read_terminal_mate_union_summary_{target_key}"] = value

    recommendation_row = first_tsv_row(recommendation_path)
    if recommendation_row is not None:
        for source_key, target_key in [
            ("recommended", "recommended"),
            ("recommendation_status", "recommended_status"),
            ("recommendation_reason", "recommended_reason"),
            ("recommendation_rank", "recommended_rank"),
            ("group", "recommended_group"),
            ("summary_filter_args", "recommended_summary_filter_args"),
            ("mate_kind", "recommended_mate_kind"),
            ("alignment_mode", "recommended_alignment_mode"),
            ("candidate_status", "recommended_candidate_status"),
            ("rows", "recommended_rows"),
            ("candidate_truth_evaluated", "recommended_candidate_truth_evaluated"),
            ("candidate_truth_supported", "recommended_candidate_truth_supported"),
            ("candidate_contains_truth", "recommended_candidate_contains_truth"),
            ("candidate_truth_uncontained", "recommended_candidate_truth_uncontained"),
            ("candidate_uncontained_novel", "recommended_candidate_uncontained_novel"),
            ("extra_candidate_rows", "recommended_extra_candidate_rows"),
            (
                "extra_candidate_truth_supported",
                "recommended_extra_candidate_truth_supported",
            ),
            (
                "extra_candidate_truth_uncontained",
                "recommended_extra_candidate_truth_uncontained",
            ),
            ("extra_truth_class_improved", "recommended_extra_truth_class_improved"),
            ("extra_truth_class_worsened", "recommended_extra_truth_class_worsened"),
            (
                "extra_terminal_path_candidate_rows",
                "recommended_extra_terminal_path_candidate_rows",
            ),
            (
                "extra_terminal_path_candidate_truth_supported",
                "recommended_extra_terminal_path_candidate_truth_supported",
            ),
            (
                "extra_terminal_path_candidate_truth_uncontained",
                "recommended_extra_terminal_path_candidate_truth_uncontained",
            ),
            (
                "extra_terminal_path_truth_class_improved",
                "recommended_extra_terminal_path_truth_class_improved",
            ),
            (
                "extra_terminal_path_truth_class_worsened",
                "recommended_extra_terminal_path_truth_class_worsened",
            ),
            (
                "extra_one_ended_path_candidate_rows",
                "recommended_extra_one_ended_path_candidate_rows",
            ),
            (
                "extra_one_ended_path_candidate_truth_supported",
                "recommended_extra_one_ended_path_candidate_truth_supported",
            ),
            (
                "extra_one_ended_path_candidate_truth_uncontained",
                "recommended_extra_one_ended_path_candidate_truth_uncontained",
            ),
            (
                "extra_one_ended_path_truth_class_improved",
                "recommended_extra_one_ended_path_truth_class_improved",
            ),
            (
                "extra_one_ended_path_truth_class_worsened",
                "recommended_extra_one_ended_path_truth_class_worsened",
            ),
            (
                "extra_one_ended_path_coverage_improved",
                "recommended_extra_one_ended_path_coverage_improved",
            ),
            (
                "extra_one_ended_path_coverage_worsened",
                "recommended_extra_one_ended_path_coverage_worsened",
            ),
            (
                "extra_one_ended_path_same_truth_hit",
                "recommended_extra_one_ended_path_same_truth_hit",
            ),
            (
                "extra_one_ended_path_changed_truth_hit",
                "recommended_extra_one_ended_path_changed_truth_hit",
            ),
            (
                "extra_one_ended_path_branch_risk_rows",
                "recommended_extra_one_ended_path_branch_risk_rows",
            ),
            (
                "extra_one_ended_path_branch_risk_divergence_units_max",
                "recommended_extra_one_ended_path_branch_risk_divergence_units_max",
            ),
            (
                "extra_one_ended_path_branch_risk_extra_anchor_score_max",
                "recommended_extra_one_ended_path_branch_risk_extra_anchor_score_max",
            ),
            (
                "one_ended_branch_risk_rescue_rows",
                "recommended_one_ended_branch_risk_rescue_rows",
            ),
            (
                "one_ended_branch_risk_rescue_truth_class_improved",
                "recommended_one_ended_branch_risk_rescue_truth_class_improved",
            ),
            (
                "one_ended_branch_risk_rescue_coverage_improved",
                "recommended_one_ended_branch_risk_rescue_coverage_improved",
            ),
            (
                "one_ended_branch_risk_rescue_divergence_units_max",
                "recommended_one_ended_branch_risk_rescue_divergence_units_max",
            ),
            ("truth_class_improved", "recommended_truth_class_improved"),
            ("truth_class_worsened", "recommended_truth_class_worsened"),
            ("terminal_gap_improved", "recommended_terminal_gap_improved"),
            ("terminal_gap_worsened", "recommended_terminal_gap_worsened"),
            ("coverage_delta_median", "recommended_coverage_delta_median"),
            ("terminal_gap_delta_median", "recommended_terminal_gap_delta_median"),
            (
                "candidate_contains_component_records_max",
                "recommended_candidate_contains_component_records_max",
            ),
            (
                "candidate_contains_extra_component_records_max",
                "recommended_candidate_contains_extra_component_records_max",
            ),
            (
                "candidate_contains_extra_anchor_score_max",
                "recommended_candidate_contains_extra_anchor_score_max",
            ),
        ]:
            result[f"read_terminal_mate_union_summary_{target_key}"] = (
                recommendation_row.get(source_key, "")
            )
    return result


def read_terminal_applied_summary_command(
    args: argparse.Namespace,
    applied_path: Path,
    summary_path: Path,
    records_path: Path,
    fasta_path: Path,
    replacement_path: Path,
    mate_path: Path,
    mate_relation_path: Path,
    guard_path: Path,
    per_record_path: Path | None = None,
    component_per_record_path: Path | None = None,
) -> list[str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_read_terminal_applied.py")),
        f"mintx={applied_path}",
        "--out",
        str(summary_path),
        "--records-out",
        str(records_path),
        "--applied-fasta-out",
        str(fasta_path),
        "--replacement-summary-out",
        str(replacement_path),
        "--mate-summary-out",
        str(mate_path),
        "--mate-relation-summary-out",
        str(mate_relation_path),
        "--mate-relation-guard-summary-out",
        str(guard_path),
    ]
    if per_record_path is not None:
        cmd.extend(["--per-record", f"mintx={per_record_path}"])
    if args.truth:
        cmd.extend(["--truth", f"mintx={args.truth}"])
    if component_per_record_path is not None:
        cmd.extend(["--component-per-record", f"mintx={component_per_record_path}"])
    return cmd


def run_read_terminal_applied_truth_eval(
    args: argparse.Namespace,
    fasta_path: Path,
    eval_path: Path,
    per_record_path: Path,
    log_path: Path,
) -> dict[str, str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("evaluate_sim.py")),
        "--truth",
        args.truth,
        "--assembly",
        str(fasta_path),
        "--out",
        str(eval_path),
        "--per-record-out",
        str(per_record_path),
        "-k",
        str(args.eval_k or args.k),
    ]
    result = {
        "read_terminal_applied_summary_truth_status": "",
        "read_terminal_applied_summary_truth_eval": str(eval_path),
        "read_terminal_applied_summary_truth_per_record": str(per_record_path),
        "read_terminal_applied_summary_truth_log": str(log_path),
        "read_terminal_applied_summary_truth_command": " ".join(cmd),
    }
    proc = subprocess.run(cmd, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if proc.returncode != 0:
        result["read_terminal_applied_summary_truth_status"] = "failed"
        log_path.write_text(proc.stdout + proc.stderr)
        return result
    if proc.stdout or proc.stderr:
        log_path.write_text(proc.stdout + proc.stderr)
    result["read_terminal_applied_summary_truth_status"] = "ok"
    return result


def read_terminal_applied_summary_metrics(
    summary_path: Path,
    replacement_path: Path,
    guard_path: Path,
    guard: str,
    replacement_signal: str,
) -> dict[str, str]:
    result: dict[str, str] = {}
    summary_row = first_tsv_row(summary_path)
    if summary_row is not None:
        for source_key, target_key in [
            ("rows", "rows"),
            ("final_step_rows", "final_step_rows"),
            ("final_record_extension_bases_sum", "final_record_extension_bases_sum"),
            ("final_step_truth_evaluated", "final_step_truth_evaluated"),
            ("final_step_truth_supported", "final_step_truth_supported"),
            ("final_step_truth_contained", "final_step_truth_contained"),
            ("final_step_contains_truth", "final_step_contains_truth"),
            ("final_step_truth_uncontained", "final_step_truth_uncontained"),
            (
                "final_step_truth_uncontained_truth_kmer_supported",
                "final_step_truth_uncontained_truth_kmer_supported",
            ),
            ("final_step_terminal_truth_gap_median", "final_step_terminal_truth_gap_median"),
            ("record_truth_coverage_delta_median", "record_truth_coverage_delta_median"),
        ]:
            result[f"read_terminal_applied_summary_{target_key}"] = summary_row.get(
                source_key, ""
            )

    replacement_row = first_replacement_signal_row(replacement_path, replacement_signal)
    if replacement_row is not None:
        result["read_terminal_applied_summary_replacement_signal"] = replacement_signal
        for source_key, target_key in [
            ("final_step_rows", "replacement_final_step_rows"),
            ("truth_evaluated", "replacement_truth_evaluated"),
            ("truth_supported", "replacement_truth_supported"),
            ("truth_contained", "replacement_truth_contained"),
            ("contains_truth", "replacement_contains_truth"),
            ("truth_uncontained", "replacement_truth_uncontained"),
            (
                "truth_uncontained_truth_kmer_supported",
                "replacement_truth_uncontained_truth_kmer_supported",
            ),
            ("truth_uncontained_novel", "replacement_truth_uncontained_novel"),
            ("missing_truth_left", "replacement_missing_truth_left"),
            ("missing_truth_right", "replacement_missing_truth_right"),
            ("missing_truth_both", "replacement_missing_truth_both"),
            ("missing_truth_none", "replacement_missing_truth_none"),
            ("terminal_truth_gap_median", "replacement_terminal_truth_gap_median"),
            (
                "sequence_after_contains_same_component_rows",
                "replacement_sequence_after_contains_same_component_rows",
            ),
            (
                "sequence_after_contained_by_same_component_rows",
                "replacement_sequence_after_contained_by_same_component_rows",
            ),
            (
                "sequence_after_max_same_component_shared_fraction_median",
                "replacement_sequence_after_max_same_component_shared_fraction_median",
            ),
            (
                "sequence_after_max_same_component_shared_fraction_increase_median",
                "replacement_sequence_after_max_same_component_shared_fraction_increase_median",
            ),
            (
                "sequence_after_terminal_same_component_shared_fraction_median",
                "replacement_sequence_after_terminal_same_component_shared_fraction_median",
            ),
            (
                "extension_same_component_shared_fraction_median",
                "replacement_extension_same_component_shared_fraction_median",
            ),
            ("source_bridge_support_sum_median", "replacement_source_bridge_support_sum_median"),
            ("source_mean_cov_median", "replacement_source_mean_cov_median"),
            ("extension_bases_median", "replacement_extension_bases_median"),
            ("sequence_after_bases_median", "replacement_sequence_after_bases_median"),
        ]:
            result[f"read_terminal_applied_summary_{target_key}"] = (
                replacement_row.get(source_key, "")
            )

    guard_row = first_guard_row(guard_path, guard)
    if guard_row is not None:
        for source_key, target_key in [
            ("final_step_rows", "guard_final_step_rows"),
            ("mate_evaluated_rows", "guard_mate_evaluated_rows"),
            ("no_mate_rows", "guard_no_mate_rows"),
            ("guard_pass_rows", "guard_pass_rows"),
            ("guard_fail_rows", "guard_fail_rows"),
            ("effective_pass_rows", "guard_effective_pass_rows"),
            ("effective_reject_rows", "guard_effective_reject_rows"),
            ("truth_evaluated", "guard_truth_evaluated"),
            ("truth_supported", "guard_truth_supported"),
            ("truth_contained", "guard_truth_contained"),
            ("contains_truth", "guard_contains_truth"),
            ("truth_uncontained", "guard_truth_uncontained"),
            ("guard_fail_truth_supported", "guard_fail_truth_supported"),
            ("guard_fail_truth_contained", "guard_fail_truth_contained"),
            ("guard_fail_contains_truth", "guard_fail_contains_truth"),
            ("guard_fail_truth_uncontained", "guard_fail_truth_uncontained"),
            ("effective_pass_truth_supported", "guard_effective_pass_truth_supported"),
            ("effective_pass_truth_contained", "guard_effective_pass_truth_contained"),
            ("effective_pass_contains_truth", "guard_effective_pass_contains_truth"),
            ("effective_pass_truth_uncontained", "guard_effective_pass_truth_uncontained"),
            ("mate_relation_counts", "guard_mate_relation_counts"),
            ("guard_fail_relation_counts", "guard_fail_relation_counts"),
        ]:
            result[f"read_terminal_applied_summary_{target_key}"] = guard_row.get(
                source_key, ""
            )
    return result


def first_replacement_signal_row(path: Path, signal: str) -> dict[str, str] | None:
    for row in read_tsv_rows(path):
        if row.get("signal") == signal:
            return row
    return None


def first_tsv_row(path: Path) -> dict[str, str] | None:
    if not path.exists():
        return None
    with path.open(newline="") as handle:
        return next(csv.DictReader(handle, delimiter="\t"), None)


def read_tsv_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sum_tsv_number(rows: list[dict[str, str]], field: str) -> str:
    total = 0.0
    seen = False
    integral = True
    for row in rows:
        raw = row.get(field, "")
        if not is_number(raw):
            continue
        value = float(raw)
        total += value
        seen = True
        integral = integral and value.is_integer()
    if not seen:
        return ""
    if integral:
        return str(int(total))
    return format_number(total)


def max_tsv_number(rows: list[dict[str, str]], field: str) -> str:
    values = [
        float(row[field])
        for row in rows
        if row.get(field, "") and is_number(row.get(field, ""))
    ]
    if not values:
        return ""
    maximum = max(values)
    if maximum.is_integer():
        return str(int(maximum))
    return format_number(maximum)


def first_guard_row(path: Path, guard: str) -> dict[str, str] | None:
    if not path.exists():
        return None
    with path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("guard") == guard:
                return row
    return None


def fasta_has_records(path: Path) -> bool:
    if not path.exists():
        return False
    with path.open() as handle:
        return any(line.startswith(">") for line in handle)


def run_read_remap(
    tool: str,
    assembly: Path,
    args: argparse.Namespace,
    run_dir: Path,
    threads: int,
) -> dict[str, str]:
    if mintx_profile_read_remap_method(args, tool) == "internal":
        return run_internal_exact_read_remap(tool, assembly, args, run_dir)

    bowtie2_build = resolve_executable(args.bowtie2_build)
    bowtie2 = resolve_executable(args.bowtie2)
    log = run_dir / f"{tool}.remap.log"
    result = {
        "remap_method": "bowtie2",
        "remap_status": "",
        "remap_seconds": "",
        "remap_bowtie2": bowtie2 or "",
        "remap_bowtie2_build": bowtie2_build or "",
        "remap_query_unit": "",
        "remap_query_records": "",
        "remap_query_pairs": "",
        "remap_bowtie2_input_reads": "",
        "remap_overall_alignment_rate": "",
        "remap_pair_any_mate_rate": "",
        "remap_pair_both_mates_rate": "",
        "remap_log": str(log),
        "remap_index_command": "",
        "remap_command": "",
    }
    if not bowtie2_build or not bowtie2:
        result["remap_status"] = "missing_tool"
        missing = []
        if not bowtie2_build:
            missing.append(args.bowtie2_build)
        if not bowtie2:
            missing.append(args.bowtie2)
        log.write_text("missing: " + ", ".join(missing) + "\n")
        return result

    index_prefix = run_dir / f"{tool}.remap.bt2"
    build_cmd = [bowtie2_build, str(assembly), str(index_prefix)]
    align_cmd = [
        bowtie2,
        "-x",
        str(index_prefix),
        "-p",
        str(max(1, threads)),
        "-S",
        os.devnull,
    ]
    if args.right:
        align_cmd.extend(["-1", args.left, "-2", args.right])
    else:
        align_cmd.extend(["-U", args.left])
    result["remap_index_command"] = " ".join(build_cmd)
    result["remap_command"] = " ".join(align_cmd)

    start = time.perf_counter()
    with log.open("w") as handle:
        handle.write("$ " + " ".join(build_cmd) + "\n")
        handle.flush()
        build_proc = subprocess.run(
            build_cmd,
            env=tool_env(),
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
        )
        if build_proc.returncode != 0:
            result["remap_status"] = "failed_build"
            result["remap_seconds"] = f"{time.perf_counter() - start:.3f}"
            return result

        handle.write("$ " + " ".join(align_cmd) + "\n")
        handle.flush()
        align_proc = subprocess.run(
            align_cmd,
            env=tool_env(),
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
        )

    result["remap_seconds"] = f"{time.perf_counter() - start:.3f}"
    result["remap_status"] = "ok" if align_proc.returncode == 0 else "failed_align"
    result.update(parse_bowtie2_remap_log(log.read_text(errors="replace")))
    return result


def run_internal_exact_read_remap(
    tool: str,
    assembly: Path,
    args: argparse.Namespace,
    run_dir: Path,
) -> dict[str, str]:
    log = run_dir / f"{tool}.remap.log"
    result = {
        "remap_method": "internal",
        "remap_status": "",
        "remap_seconds": "",
        "remap_bowtie2": "internal-exact",
        "remap_bowtie2_build": "",
        "remap_query_unit": "",
        "remap_query_records": "",
        "remap_query_pairs": "",
        "remap_bowtie2_input_reads": "",
        "remap_overall_alignment_rate": "",
        "remap_pair_any_mate_rate": "",
        "remap_pair_both_mates_rate": "",
        "remap_log": str(log),
        "remap_index_command": "",
        "remap_command": "internal exact read/rc containment",
    }
    start = time.perf_counter()
    try:
        contigs = [
            seq
            for seq in read_fastx_sequences_for_compare(assembly)
            if is_acgt_sequence(seq)
        ]
        queries_by_len: dict[int, set[str]] = {}

        def add_query(read: str) -> None:
            queries = queries_by_len.setdefault(len(read), set())
            queries.add(read)
            queries.add(reverse_complement_for_compare(read))

        left_n = 0
        for read in iter_valid_fastx_sequences_for_compare(Path(args.left)):
            left_n += 1
            add_query(read)
        right_n = 0
        if args.right:
            for read in iter_valid_fastx_sequences_for_compare(Path(args.right)):
                right_n += 1
                add_query(read)

        matched_queries_by_len: dict[int, set[str]] = {
            length: set() for length in queries_by_len
        }
        estimated_windows = sum(
            max(0, len(contig) - length + 1)
            for length in queries_by_len
            for contig in contigs
        )
        query_orientations = sum(len(queries) for queries in queries_by_len.values())
        matcher_mode = internal_exact_remap_matcher_mode(
            estimated_windows,
            query_orientations,
            len(contigs),
        )
        use_seed_buckets = matcher_mode == "seed_bucket_exact"
        use_query_find = matcher_mode == "query_find_exact"
        seed_bucket_count = 0
        seed_candidate_checks = 0
        full_window_checks = 0
        query_find_checks = 0
        scanned_windows = 0
        for length, queries in sorted(queries_by_len.items()):
            matched_queries = matched_queries_by_len[length]
            if use_query_find:
                for query in queries:
                    query_find_checks += 1
                    if any(query in contig for contig in contigs if len(contig) >= length):
                        matched_queries.add(query)
                continue
            seed_len = min(16, length)
            seed_buckets: dict[str, set[str]] = {}
            if use_seed_buckets:
                for query in queries:
                    seed_buckets.setdefault(query[:seed_len], set()).add(query)
                seed_bucket_count += len(seed_buckets)
            for contig in contigs:
                if len(contig) < length:
                    continue
                for offset in range(0, len(contig) - length + 1):
                    scanned_windows += 1
                    if use_seed_buckets:
                        seed = contig[offset : offset + seed_len]
                        candidates = seed_buckets.get(seed)
                        if not candidates:
                            continue
                        seed_candidate_checks += len(candidates)
                        if length == seed_len:
                            window = seed
                        else:
                            full_window_checks += 1
                            window = contig[offset : offset + length]
                        matched = window in candidates
                    else:
                        full_window_checks += 1
                        window = contig[offset : offset + length]
                        matched = window in queries
                    if matched:
                        matched_queries.add(window)
                        if use_seed_buckets:
                            candidates.discard(window)
                        if len(matched_queries) == len(queries):
                            break
                if len(matched_queries) == len(queries):
                    break

        def read_matches(read: str) -> bool:
            matched_queries = matched_queries_by_len.get(len(read), set())
            return (
                read in matched_queries
                or reverse_complement_for_compare(read) in matched_queries
            )

        matched = 0
        if args.right:
            pair_total = min(left_n, right_n)
            pair_any = 0
            pair_both = 0
            left_iter = iter_valid_fastx_sequences_for_compare(Path(args.left))
            right_iter = iter_valid_fastx_sequences_for_compare(Path(args.right))
            for index, pair in enumerate(
                itertools.zip_longest(left_iter, right_iter, fillvalue=None)
            ):
                left_read, right_read = pair
                left_hit = read_matches(left_read) if left_read is not None else False
                right_hit = read_matches(right_read) if right_read is not None else False
                if left_read is not None:
                    matched += 1 if left_hit else 0
                if right_read is not None:
                    matched += 1 if right_hit else 0
                if index < pair_total:
                    pair_any += 1 if left_hit or right_hit else 0
                    pair_both += 1 if left_hit and right_hit else 0
        else:
            pair_total = 0
            pair_any = 0
            pair_both = 0
            for read in iter_valid_fastx_sequences_for_compare(Path(args.left)):
                matched += 1 if read_matches(read) else 0
        total = left_n + right_n
        result["remap_query_unit"] = "mates" if args.right else "reads"
        result["remap_query_records"] = str(total)
        result["remap_bowtie2_input_reads"] = str(total)
        result["remap_overall_alignment_rate"] = format_number(matched / total if total else 0.0)
        if args.right:
            result["remap_query_pairs"] = str(pair_total)
            result["remap_pair_any_mate_rate"] = format_number(
                pair_any / pair_total if pair_total else 0.0
            )
            result["remap_pair_both_mates_rate"] = format_number(
                pair_both / pair_total if pair_total else 0.0
            )
        result["remap_status"] = "ok"
        log.write_text(
            "\n".join(
                [
                    "method: internal exact read/rc containment",
                    f"assembly: {assembly}",
                    f"contigs: {len(contigs)}",
                    f"reads: {total}",
                    "read_storage: streamed_two_pass",
                    f"unique_query_orientations: {query_orientations}",
                    f"window_matcher: {matcher_mode}",
                    "window_seed_bases: <=16",
                    f"estimated_windows: {estimated_windows}",
                    f"seed_buckets: {seed_bucket_count}",
                    f"query_find_checks: {query_find_checks}",
                    f"scanned_windows: {scanned_windows}",
                    f"seed_candidate_checks: {seed_candidate_checks}",
                    f"full_window_checks: {full_window_checks}",
                    f"matched: {matched}",
                    f"overall_alignment_rate: {result['remap_overall_alignment_rate']}",
                    f"query_unit: {result['remap_query_unit']}",
                    f"query_pairs: {result['remap_query_pairs']}",
                    f"pair_any_mate_rate: {result['remap_pair_any_mate_rate']}",
                    f"pair_both_mates_rate: {result['remap_pair_both_mates_rate']}",
                    "",
                ]
            )
        )
    except Exception as exc:
        result["remap_status"] = "failed_internal"
        log.write_text(f"failed_internal: {exc}\n")
    result["remap_seconds"] = f"{time.perf_counter() - start:.3f}"
    return result


def internal_exact_remap_matcher_mode(
    estimated_windows: int,
    query_orientations: int,
    contigs: int,
) -> str:
    if estimated_windows <= 250_000:
        return "direct_exact"
    query_find_work = query_orientations * max(1, contigs)
    if query_find_work * 8 < estimated_windows:
        return "query_find_exact"
    return "seed_bucket_exact"


def parse_bowtie2_remap_log(text: str) -> dict[str, str]:
    metrics = {
        "remap_query_unit": "",
        "remap_query_records": "",
        "remap_query_pairs": "",
        "remap_bowtie2_input_reads": "",
        "remap_overall_alignment_rate": "",
        "remap_pair_any_mate_rate": "",
        "remap_pair_both_mates_rate": "",
    }
    read_match = re.search(r"^\s*([0-9,]+)\s+reads; of these:", text, re.MULTILINE)
    if read_match:
        input_reads = read_match.group(1).replace(",", "")
        metrics["remap_bowtie2_input_reads"] = input_reads
        metrics["remap_query_records"] = input_reads
        if re.search(r"^\s*[0-9,]+\s+\([0-9.]+%\)\s+were paired;", text, re.MULTILINE):
            metrics["remap_query_unit"] = "pairs"
            metrics["remap_query_pairs"] = input_reads
        else:
            metrics["remap_query_unit"] = "reads"
    rate_match = re.search(r"^\s*([0-9.]+)%\s+overall alignment rate", text, re.MULTILINE)
    if rate_match:
        rate = format_number(float(rate_match.group(1)) / 100.0)
        metrics["remap_overall_alignment_rate"] = rate
        if metrics["remap_query_unit"] == "pairs":
            metrics["remap_pair_any_mate_rate"] = rate
    return metrics


def write_summary(path: Path, rows: list[dict[str, object]]) -> None:
    with path.open("w", newline="") as handle:
        preferred = [
            "tool",
            "replicate",
            "status",
            "seconds",
            "assembler_seconds",
            "workflow_seconds_with_remap",
            "remap_fraction_of_workflow",
            "peak_rss_bytes",
            "tool_output_bytes",
            "tool_output_files",
            "returncode",
            "executable",
            "version_status",
            "version",
            "assembly",
            "assembly_file_bytes",
            "assembly_records",
            "assembly_bases",
            "assembly_unique_sequences",
            "assembly_exact_duplicate_records",
            "assembly_exact_duplicate_bases",
            "assembly_contained_unique_sequences",
            "assembly_contained_records",
            "assembly_contained_bases",
            "assembly_nonredundant_records",
            "assembly_nonredundant_bases",
            "assembly_redundant_records",
            "assembly_redundant_bases",
            "assembly_redundant_record_fraction",
            "assembly_redundant_base_fraction",
            "assembly_n50",
            "assembly_l50",
            "assembly_n90",
            "assembly_l90",
            "assembly_max_len",
            "assembly_mean_len",
            "assembly_gc_fraction",
            "eval_status",
            "remap_method",
            "remap_status",
            "remap_seconds",
            "remap_bowtie2",
            "remap_bowtie2_build",
            "remap_query_unit",
            "remap_query_records",
            "remap_query_pairs",
            "remap_bowtie2_input_reads",
            "remap_overall_alignment_rate",
            "remap_pair_any_mate_rate",
            "remap_pair_both_mates_rate",
            "remap_per_assembly_mbase",
            "remap_per_nonredundant_mbase",
            "assembly_mbase_per_remap",
            "assembly_nonredundant_mbase_per_remap",
            "report_counter",
            "report_k",
            "report_min_count",
            "report_min_len",
            "report_primary_output_mode",
            "report_component_preset",
            "report_component_prune_exact_delete_preset",
            "report_component_cross_component_gene_groups",
            "report_component_terminal_trim_preset",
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
            "report_component_path_read_terminal_prefix_contained_record_rejected_extensions",
            "report_component_path_read_terminal_suffix_terminal_same_component_shared_rejected_extensions",
            "report_component_path_read_terminal_suffix_same_component_path_relation_rejected_extensions",
            "report_component_path_read_terminal_suffix_contained_record_rejected_extensions",
            "read_terminal_candidate_summary_status",
            "read_terminal_candidate_summary",
            "read_terminal_candidate_summary_candidates",
            "read_terminal_candidate_summary_records",
            "read_terminal_candidate_summary_boundary_container_records",
            "read_terminal_candidate_summary_boundary_container_unmatched",
            "read_terminal_candidate_summary_fasta",
            "read_terminal_candidate_summary_gates",
            "read_terminal_candidate_summary_compound_gates",
            "read_terminal_candidate_summary_recommendations",
            "read_terminal_candidate_summary_variant_plan",
            "read_terminal_candidate_summary_truth_status",
            "read_terminal_candidate_summary_truth_eval",
            "read_terminal_candidate_summary_truth_per_record",
            "read_terminal_candidate_summary_rows",
            "read_terminal_candidate_summary_accepted",
            "read_terminal_candidate_summary_novelty_rejected",
            "read_terminal_candidate_summary_support_rejected",
            "read_terminal_candidate_summary_boundary_container_source_rows",
            "read_terminal_candidate_summary_boundary_container_source_accepted",
            "read_terminal_candidate_summary_boundary_container_source_novelty_rejected",
            "read_terminal_candidate_summary_boundary_container_source_support_rejected",
            "read_terminal_candidate_summary_boundary_container_source_extension_bases_sum",
            "read_terminal_candidate_summary_boundary_container_records_sum",
            "read_terminal_candidate_summary_boundary_container_truth_supported_records_sum",
            "read_terminal_candidate_summary_boundary_container_truth_uncontained_records_sum",
            "read_terminal_candidate_summary_boundary_container_input_records",
            "read_terminal_candidate_summary_boundary_container_input_unique_containers",
            "read_terminal_candidate_summary_boundary_container_matched_records",
            "read_terminal_candidate_summary_boundary_container_matched_unique_containers",
            "read_terminal_candidate_summary_boundary_container_unmatched_records",
            "read_terminal_candidate_summary_boundary_container_unmatched_unique_containers",
            "read_terminal_candidate_summary_boundary_container_unmatched_truth_supported_records",
            "read_terminal_candidate_summary_boundary_container_unmatched_truth_uncontained_records",
            "read_terminal_candidate_summary_truth_evaluated_records",
            "read_terminal_candidate_summary_truth_supported_records",
            "read_terminal_candidate_summary_truth_uncontained_records",
            "read_terminal_candidate_summary_local_pass_truth_supported_records",
            "read_terminal_candidate_summary_local_pass_truth_uncontained_records",
            "read_terminal_candidate_summary_best_compound_gate",
            "read_terminal_candidate_summary_best_compound_gate_term_count",
            "read_terminal_candidate_summary_best_compound_gate_truth_supported_recall",
            "read_terminal_candidate_summary_best_compound_gate_truth_uncontained_dropped",
            "read_terminal_candidate_summary_best_compound_gate_truth_uncontained_drop_rate",
            "read_terminal_candidate_summary_recommended",
            "read_terminal_candidate_summary_recommended_status",
            "read_terminal_candidate_summary_recommended_reason",
            "read_terminal_candidate_summary_recommended_gate",
            "read_terminal_candidate_summary_recommended_gate_term_count",
            "read_terminal_candidate_summary_recommended_truth_supported_recall",
            "read_terminal_candidate_summary_recommended_truth_uncontained_dropped",
            "read_terminal_candidate_summary_recommended_truth_uncontained_drop_rate",
            "read_terminal_candidate_summary_recommended_compare_variant",
            "read_terminal_candidate_summary_recommended_mintx_arg",
            "read_terminal_candidate_summary_recommended_compare_arg",
            "read_terminal_candidate_summary_recommended_panel_arg",
            "read_terminal_candidate_summary_recommended_compare_variant_arg",
            "swissprot_read_terminal_candidate_annotation_status",
            "swissprot_read_terminal_candidate_annotation_fasta",
            "swissprot_read_terminal_candidate_annotation_summary",
            "swissprot_candidate_calibration_status",
            "swissprot_candidate_calibration",
            "swissprot_candidate_calibration_source",
            "swissprot_candidate_calibration_records",
            "swissprot_candidate_calibration_strata",
            "swissprot_candidate_calibration_gates",
            "swissprot_candidate_calibration_recommendations",
            "swissprot_candidate_calibration_truth_status",
            "swissprot_candidate_calibration_truth_eval_count",
            "swissprot_candidate_calibration_rows",
            "swissprot_candidate_calibration_records_with_hits",
            "swissprot_candidate_calibration_strong_unique_records",
            "swissprot_candidate_calibration_ambiguous_top_hit_records",
            "swissprot_candidate_calibration_discordant_hsps_records",
            "swissprot_candidate_calibration_no_hit_records",
            "swissprot_candidate_calibration_truth_evaluated_records",
            "swissprot_candidate_calibration_truth_supported_records",
            "swissprot_candidate_calibration_truth_uncontained_records",
            "swissprot_candidate_calibration_recommended_label",
            "swissprot_candidate_calibration_recommended_source",
            "swissprot_candidate_calibration_recommended",
            "swissprot_candidate_calibration_recommended_reason",
            "swissprot_candidate_calibration_recommended_filter_expression",
            "swissprot_candidate_calibration_recommended_compare_variant",
            "swissprot_candidate_calibration_recommended_compare_variant_arg",
            "swissprot_candidate_calibration_recommended_compare_arg",
            "swissprot_candidate_calibration_recommended_panel_arg",
            "swissprot_candidate_calibration_recommended_truth_supported_recall",
            "swissprot_candidate_calibration_recommended_kept_hit_records",
            "swissprot_candidate_calibration_recommended_truth_uncontained_dropped",
            "swissprot_candidate_calibration_recommended_truth_uncontained_drop_rate",
            "swissprot_candidate_replay_status",
            "swissprot_candidate_replay",
            "swissprot_candidate_replay_base_assembly",
            "swissprot_candidate_replay_records",
            "swissprot_candidate_replay_recommendations",
            "swissprot_candidate_replay_selected",
            "swissprot_candidate_replay_summary",
            "swissprot_candidate_replay_stitch_audit",
            "swissprot_candidate_replay_stitch_audit_summary_status",
            "swissprot_candidate_replay_stitch_audit_summary",
            "swissprot_candidate_replay_stitch_audit_records",
            "swissprot_candidate_replay_stitch_audit_recommendations",
            "swissprot_candidate_replay_stitch_audit_summary_log",
            "swissprot_candidate_replay_stitch_recommendation_auto_probe_status",
            "swissprot_candidate_replay_stitch_recommendation_auto_probe",
            "swissprot_candidate_replay_stitch_recommendation_auto_recommendations",
            "swissprot_candidate_replay_stitch_recommendation_auto_summary_status",
            "swissprot_candidate_replay_stitch_recommendation_auto_recommended_sides",
            "swissprot_candidate_replay_selected_truth_status",
            "swissprot_candidate_replay_selected_truth_eval",
            "swissprot_candidate_replay_selected_truth_per_record",
            "swissprot_candidate_replay_selected_truth_records_out",
            "swissprot_candidate_replay_selected_truth_records",
            "swissprot_candidate_replay_selected_truth_missing_records",
            "swissprot_candidate_replay_selected_truth_contained_records",
            "swissprot_candidate_replay_selected_truth_uncontained_records",
            "swissprot_candidate_replay_selected_truth_contains_truth_records",
            "swissprot_candidate_replay_selected_truth_near_full_records",
            "swissprot_candidate_replay_selected_truth_high_partial_records",
            "swissprot_candidate_replay_selected_truth_mid_partial_records",
            "swissprot_candidate_replay_selected_truth_low_partial_records",
            "swissprot_candidate_replay_selected_truth_near_full_output_ids",
            "swissprot_candidate_replay_selected_truth_extension_worklist_output_ids",
            "swissprot_candidate_replay_selected_truth_min_best_truth_kmer_coverage",
            "swissprot_candidate_replay_selected_truth_mean_best_truth_kmer_coverage",
            "swissprot_candidate_replay_selected_truth_max_best_truth_kmer_coverage",
            "swissprot_candidate_replay_selected_truth_mean_best_truth_record_kmer_fraction",
            "swissprot_candidate_replay_selected_truth_max_best_truth_record_kmer_fraction",
            "swissprot_candidate_replay_selected_truth_mean_truth_kmer_precision",
            "swissprot_candidate_replay_selected_truth_min_truth_kmer_precision",
            "swissprot_candidate_replay_recommendation_label",
            "swissprot_candidate_replay_recommendation_source",
            "swissprot_candidate_replay_recommendation_recommended",
            "swissprot_candidate_replay_filter_expression",
            "swissprot_candidate_replay_selected_records",
            "swissprot_candidate_replay_selected_bases",
            "swissprot_candidate_replay_materialized_selected_records",
            "swissprot_candidate_replay_materialized_selected_bases",
            "swissprot_candidate_replay_dropped_selected_contained_records",
            "swissprot_candidate_replay_dropped_selected_contained_bases",
            "swissprot_candidate_replay_stitched_selected_records",
            "swissprot_candidate_replay_stitched_selected_bases",
            "swissprot_candidate_replay_stitched_selected_added_bases",
            "swissprot_candidate_replay_stitched_selected_left_policy_longest_groups",
            "swissprot_candidate_replay_stitched_selected_left_policy_shortest_groups",
            "swissprot_candidate_replay_stitched_selected_left_outlier_records",
            "swissprot_candidate_replay_stitched_selected_left_outlier_record_bases",
            "swissprot_candidate_replay_stitched_selected_right_policy_longest_groups",
            "swissprot_candidate_replay_stitched_selected_right_policy_shortest_groups",
            "swissprot_candidate_replay_stitched_selected_right_outlier_records",
            "swissprot_candidate_replay_stitched_selected_right_outlier_record_bases",
            "swissprot_candidate_replay_stitched_selected_guard_scope",
            "swissprot_candidate_replay_stitched_selected_same_top_accession_required",
            "swissprot_candidate_replay_stitched_selected_same_top_accession_rejected_groups",
            "swissprot_candidate_replay_stitched_selected_protein_coordinate_guard_required",
            "swissprot_candidate_replay_stitched_selected_protein_coordinate_max_gap_aa",
            "swissprot_candidate_replay_stitched_selected_protein_coordinate_rejected_groups",
            "swissprot_candidate_replay_stitched_selected_protein_frame_guard_required",
            "swissprot_candidate_replay_stitched_selected_protein_frame_rejected_groups",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_status",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_applied_sides",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_left_policy",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_left_window_min_bases",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_left_window_max_bases",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_right_policy",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_right_window_min_bases",
            "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_right_window_max_bases",
            "swissprot_candidate_replay_dropped_selected_stitched_records",
            "swissprot_candidate_replay_dropped_selected_stitched_bases",
            "swissprot_candidate_replay_retained_base_records",
            "swissprot_candidate_replay_retained_base_bases",
            "swissprot_candidate_replay_dropped_base_contained_records",
            "swissprot_candidate_replay_dropped_base_contained_bases",
            "swissprot_candidate_replay_output_records",
            "swissprot_candidate_replay_output_bases",
            "swissprot_candidate_replay_stitch_audit_summary_rows",
            "swissprot_candidate_replay_stitch_audit_summary_effective_longest_groups",
            "swissprot_candidate_replay_stitch_audit_summary_effective_shortest_groups",
            "swissprot_candidate_replay_stitch_audit_summary_right_outlier_records",
            "swissprot_candidate_replay_stitch_audit_summary_truth_safe_shortest_groups",
            "swissprot_candidate_replay_stitch_audit_summary_truth_unsafe_shortest_groups",
            "swissprot_candidate_replay_stitch_audit_summary_left_effective_longest_groups",
            "swissprot_candidate_replay_stitch_audit_summary_left_effective_shortest_groups",
            "swissprot_candidate_replay_stitch_audit_summary_left_outlier_records",
            "swissprot_candidate_replay_stitch_audit_summary_left_truth_safe_shortest_groups",
            "swissprot_candidate_replay_stitch_audit_summary_left_truth_unsafe_shortest_groups",
            "swissprot_candidate_replay_stitch_audit_recommended_sides",
            "swissprot_candidate_replay_stitch_audit_left_recommendation_recommended",
            "swissprot_candidate_replay_stitch_audit_left_recommendation_status",
            "swissprot_candidate_replay_stitch_audit_left_recommendation_compare_arg",
            "swissprot_candidate_replay_stitch_audit_right_recommendation_recommended",
            "swissprot_candidate_replay_stitch_audit_right_recommendation_status",
            "swissprot_candidate_replay_stitch_audit_right_recommendation_compare_arg",
            "read_terminal_applied_summary_status",
            "read_terminal_applied_summary",
            "read_terminal_applied_summary_applied",
            "read_terminal_applied_summary_records",
            "read_terminal_applied_summary_fasta",
            "read_terminal_applied_summary_replacement",
            "read_terminal_applied_summary_guard",
            "read_terminal_applied_summary_truth_status",
            "read_terminal_applied_summary_truth_eval",
            "read_terminal_applied_summary_truth_per_record",
            "read_terminal_applied_summary_rows",
            "read_terminal_applied_summary_final_step_rows",
            "read_terminal_applied_summary_final_record_extension_bases_sum",
            "read_terminal_applied_summary_final_step_truth_evaluated",
            "read_terminal_applied_summary_final_step_truth_supported",
            "read_terminal_applied_summary_final_step_truth_contained",
            "read_terminal_applied_summary_final_step_contains_truth",
            "read_terminal_applied_summary_final_step_truth_uncontained",
            "read_terminal_applied_summary_final_step_truth_uncontained_truth_kmer_supported",
            "read_terminal_applied_summary_final_step_terminal_truth_gap_median",
            "read_terminal_applied_summary_record_truth_coverage_delta_median",
            "read_terminal_applied_summary_replacement_signal",
            "read_terminal_applied_summary_replacement_final_step_rows",
            "read_terminal_applied_summary_replacement_truth_evaluated",
            "read_terminal_applied_summary_replacement_truth_supported",
            "read_terminal_applied_summary_replacement_truth_contained",
            "read_terminal_applied_summary_replacement_contains_truth",
            "read_terminal_applied_summary_replacement_truth_uncontained",
            "read_terminal_applied_summary_replacement_truth_uncontained_truth_kmer_supported",
            "read_terminal_applied_summary_replacement_truth_uncontained_novel",
            "read_terminal_applied_summary_replacement_missing_truth_left",
            "read_terminal_applied_summary_replacement_missing_truth_right",
            "read_terminal_applied_summary_replacement_missing_truth_both",
            "read_terminal_applied_summary_replacement_missing_truth_none",
            "read_terminal_applied_summary_replacement_terminal_truth_gap_median",
            "read_terminal_applied_summary_replacement_sequence_after_contains_same_component_rows",
            "read_terminal_applied_summary_replacement_sequence_after_contained_by_same_component_rows",
            "read_terminal_applied_summary_replacement_sequence_after_max_same_component_shared_fraction_median",
            "read_terminal_applied_summary_replacement_sequence_after_max_same_component_shared_fraction_increase_median",
            "read_terminal_applied_summary_replacement_sequence_after_terminal_same_component_shared_fraction_median",
            "read_terminal_applied_summary_replacement_extension_same_component_shared_fraction_median",
            "read_terminal_applied_summary_replacement_source_bridge_support_sum_median",
            "read_terminal_applied_summary_replacement_source_mean_cov_median",
            "read_terminal_applied_summary_replacement_extension_bases_median",
            "read_terminal_applied_summary_replacement_sequence_after_bases_median",
            "read_terminal_applied_summary_guard_target",
            "read_terminal_applied_summary_guard_final_step_rows",
            "read_terminal_applied_summary_guard_mate_evaluated_rows",
            "read_terminal_applied_summary_guard_no_mate_rows",
            "read_terminal_applied_summary_guard_pass_rows",
            "read_terminal_applied_summary_guard_fail_rows",
            "read_terminal_applied_summary_guard_effective_pass_rows",
            "read_terminal_applied_summary_guard_effective_reject_rows",
            "read_terminal_applied_summary_guard_truth_evaluated",
            "read_terminal_applied_summary_guard_truth_supported",
            "read_terminal_applied_summary_guard_truth_contained",
            "read_terminal_applied_summary_guard_contains_truth",
            "read_terminal_applied_summary_guard_truth_uncontained",
            "read_terminal_applied_summary_guard_fail_truth_supported",
            "read_terminal_applied_summary_guard_fail_truth_contained",
            "read_terminal_applied_summary_guard_fail_contains_truth",
            "read_terminal_applied_summary_guard_fail_truth_uncontained",
            "read_terminal_applied_summary_guard_effective_pass_truth_supported",
            "read_terminal_applied_summary_guard_effective_pass_truth_contained",
            "read_terminal_applied_summary_guard_effective_pass_contains_truth",
            "read_terminal_applied_summary_guard_effective_pass_truth_uncontained",
            "read_terminal_applied_summary_guard_mate_relation_counts",
            "read_terminal_applied_summary_guard_fail_relation_counts",
            "read_terminal_mate_union_summary_status",
            "read_terminal_mate_union_summary",
            "read_terminal_mate_union_candidates",
            "read_terminal_mate_union_fasta",
            "read_terminal_mate_union_probe_summary",
            "read_terminal_mate_union_records",
            "read_terminal_mate_union_recommendations",
            "read_terminal_mate_union_component_fasta",
            "read_terminal_mate_union_applied",
            "read_terminal_mate_union_probe_status",
            "read_terminal_mate_union_candidate_truth_status",
            "read_terminal_mate_union_candidate_truth_eval",
            "read_terminal_mate_union_candidate_truth_per_record",
            "read_terminal_mate_union_summary_rows",
            "read_terminal_mate_union_summary_unique_candidate_sequences",
            "read_terminal_mate_union_summary_candidate_truth_evaluated",
            "read_terminal_mate_union_summary_candidate_truth_supported",
            "read_terminal_mate_union_summary_candidate_contains_truth",
            "read_terminal_mate_union_summary_candidate_truth_uncontained",
            "read_terminal_mate_union_summary_candidate_uncontained_novel",
            "read_terminal_mate_union_summary_extra_candidate_rows",
            "read_terminal_mate_union_summary_extra_candidate_truth_evaluated",
            "read_terminal_mate_union_summary_extra_candidate_truth_supported",
            "read_terminal_mate_union_summary_extra_candidate_contains_truth",
            "read_terminal_mate_union_summary_extra_candidate_truth_uncontained",
            "read_terminal_mate_union_summary_extra_candidate_uncontained_novel",
            "read_terminal_mate_union_summary_extra_truth_class_improved",
            "read_terminal_mate_union_summary_extra_truth_class_worsened",
            "read_terminal_mate_union_summary_extra_truth_class_unchanged",
            "read_terminal_mate_union_summary_extra_terminal_gap_improved",
            "read_terminal_mate_union_summary_extra_terminal_gap_worsened",
            "read_terminal_mate_union_summary_extra_terminal_gap_unchanged",
            "read_terminal_mate_union_summary_extra_terminal_gap_delta_evaluated",
            "read_terminal_mate_union_summary_extra_terminal_path_candidate_rows",
            "read_terminal_mate_union_summary_extra_terminal_path_candidate_truth_evaluated",
            "read_terminal_mate_union_summary_extra_terminal_path_candidate_truth_supported",
            "read_terminal_mate_union_summary_extra_terminal_path_candidate_contains_truth",
            "read_terminal_mate_union_summary_extra_terminal_path_candidate_truth_uncontained",
            "read_terminal_mate_union_summary_extra_terminal_path_candidate_uncontained_novel",
            "read_terminal_mate_union_summary_extra_terminal_path_truth_class_improved",
            "read_terminal_mate_union_summary_extra_terminal_path_truth_class_worsened",
            "read_terminal_mate_union_summary_extra_terminal_path_truth_class_unchanged",
            "read_terminal_mate_union_summary_extra_terminal_path_terminal_gap_improved",
            "read_terminal_mate_union_summary_extra_terminal_path_terminal_gap_worsened",
            "read_terminal_mate_union_summary_extra_terminal_path_terminal_gap_unchanged",
            "read_terminal_mate_union_summary_extra_terminal_path_terminal_gap_delta_evaluated",
            "read_terminal_mate_union_summary_truth_class_improved",
            "read_terminal_mate_union_summary_truth_class_worsened",
            "read_terminal_mate_union_summary_terminal_gap_improved",
            "read_terminal_mate_union_summary_terminal_gap_worsened",
            "read_terminal_mate_union_summary_candidate_contains_component_records_max",
            "read_terminal_mate_union_summary_candidate_contains_extra_component_records_max",
            "read_terminal_mate_union_summary_recommended",
            "read_terminal_mate_union_summary_recommended_status",
            "read_terminal_mate_union_summary_recommended_reason",
            "read_terminal_mate_union_summary_recommended_mate_kind",
            "read_terminal_mate_union_summary_recommended_alignment_mode",
            "read_terminal_mate_union_summary_recommended_candidate_status",
            "read_terminal_mate_union_summary_recommended_candidate_truth_evaluated",
            "read_terminal_mate_union_summary_recommended_candidate_truth_supported",
            "read_terminal_mate_union_summary_recommended_candidate_contains_truth",
            "read_terminal_mate_union_summary_recommended_candidate_truth_uncontained",
            "read_terminal_mate_union_summary_recommended_candidate_uncontained_novel",
            "read_terminal_mate_union_summary_recommended_extra_candidate_rows",
            "read_terminal_mate_union_summary_recommended_extra_candidate_truth_supported",
            "read_terminal_mate_union_summary_recommended_extra_candidate_truth_uncontained",
            "read_terminal_mate_union_summary_recommended_extra_truth_class_improved",
            "read_terminal_mate_union_summary_recommended_extra_truth_class_worsened",
            "read_terminal_mate_union_summary_recommended_extra_terminal_path_candidate_rows",
            "read_terminal_mate_union_summary_recommended_extra_terminal_path_candidate_truth_supported",
            "read_terminal_mate_union_summary_recommended_extra_terminal_path_candidate_truth_uncontained",
            "read_terminal_mate_union_summary_recommended_extra_terminal_path_truth_class_improved",
            "read_terminal_mate_union_summary_recommended_extra_terminal_path_truth_class_worsened",
            "read_terminal_mate_union_summary_recommended_truth_class_improved",
            "read_terminal_mate_union_summary_recommended_terminal_gap_improved",
            "read_terminal_mate_union_summary_recommended_candidate_contains_component_records_max",
            "read_terminal_mate_union_summary_recommended_candidate_contains_extra_component_records_max",
            "read_terminal_mate_union_rescue_replay_status",
            "read_terminal_mate_union_rescue_replay",
            "read_terminal_mate_union_rescue_replay_as_assembly",
            "read_terminal_mate_union_rescue_replay_as_assembly_gate",
            "read_terminal_mate_union_rescue_replay_as_assembly_gate_status",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_full_plus",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_mean_coverage",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_kmer_recall",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_precision",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained_per_full_plus",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_path_chimeric_rate",
            "read_terminal_mate_union_rescue_replay_as_assembly_delta_path_chimeric_rate_per_full_plus",
            "read_terminal_mate_union_rescue_replay_base_assembly_mode",
            "read_terminal_mate_union_rescue_replay_base_assembly",
            "read_terminal_mate_union_rescue_replay_records",
            "read_terminal_mate_union_rescue_replay_candidates",
            "read_terminal_mate_union_rescue_replay_recommendations",
            "read_terminal_mate_union_rescue_replay_summary",
            "read_terminal_mate_union_rescue_replay_selected_records",
            "read_terminal_mate_union_rescue_replay_selected_candidates",
            "read_terminal_mate_union_rescue_replay_eval_status",
            "read_terminal_mate_union_rescue_replay_eval",
            "read_terminal_mate_union_rescue_replay_per_record",
            "read_terminal_mate_union_rescue_replay_per_transcript",
            "read_terminal_mate_union_rescue_replay_selected_record_rows",
            "read_terminal_mate_union_rescue_replay_selected_candidate_rows",
            "read_terminal_mate_union_rescue_replay_selected_unique_candidate_sequences",
            "read_terminal_mate_union_rescue_replay_input_assembly_records",
            "read_terminal_mate_union_rescue_replay_input_assembly_bases",
            "read_terminal_mate_union_rescue_replay_input_assembly_stitched_records",
            "read_terminal_mate_union_rescue_replay_input_assembly_stitched_bases",
            "read_terminal_mate_union_rescue_replay_input_assembly_stitched_overlap_min",
            "read_terminal_mate_union_rescue_replay_input_assembly_stitched_overlap_max",
            "read_terminal_mate_union_rescue_replay_read_terminal_stitch_candidate_records",
            "read_terminal_mate_union_rescue_replay_read_terminal_stitch_candidate_bases",
            "read_terminal_mate_union_rescue_replay_read_terminal_input_stitched_records",
            "read_terminal_mate_union_rescue_replay_read_terminal_input_stitched_bases",
            "read_terminal_mate_union_rescue_replay_read_terminal_input_stitched_overlap_min",
            "read_terminal_mate_union_rescue_replay_read_terminal_input_stitched_overlap_max",
            "read_terminal_mate_union_rescue_replay_appended_records",
            "read_terminal_mate_union_rescue_replay_appended_bases",
            "read_terminal_mate_union_rescue_replay_stitched_candidate_records",
            "read_terminal_mate_union_rescue_replay_stitched_candidate_bases",
            "read_terminal_mate_union_rescue_replay_stitched_candidate_overlap_min",
            "read_terminal_mate_union_rescue_replay_stitched_candidate_overlap_max",
            "read_terminal_mate_union_rescue_replay_assembly_stitch_target_records",
            "read_terminal_mate_union_rescue_replay_assembly_stitch_target_bases",
            "read_terminal_mate_union_rescue_replay_assembly_stitch_extra_target_records",
            "read_terminal_mate_union_rescue_replay_assembly_stitch_extra_target_bases",
            "read_terminal_mate_union_rescue_replay_assembly_stitched_records",
            "read_terminal_mate_union_rescue_replay_assembly_stitched_bases",
            "read_terminal_mate_union_rescue_replay_assembly_stitched_overlap_min",
            "read_terminal_mate_union_rescue_replay_assembly_stitched_overlap_max",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_prefix_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_suffix_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_total_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_rejected_new_contained_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_rejected_new_contained_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_fallback_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_fallback_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_rejected_high_overlap_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_rejected_high_overlap_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_high_overlap_fallback_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_high_overlap_fallback_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_skipped_short_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_skipped_short_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_k",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_count",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_fallback_max_add_per_side",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_fraction",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_reject_high_overlap_min_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_min_record_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_read_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_overlap_min",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_overlap_max",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_min_overlap",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_prefix_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_suffix_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_total_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_rejected_new_contained_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_rejected_new_contained_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_skipped_short_records",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_skipped_short_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_k",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_min_count",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_max_add_per_side",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_min_record_bases",
            "read_terminal_mate_union_rescue_replay_terminal_kmer_restitch_extend_read_records",
            "read_terminal_mate_union_rescue_replay_contained_output_pruned_records",
            "read_terminal_mate_union_rescue_replay_contained_output_pruned_bases",
            "read_terminal_mate_union_rescue_replay_skipped_exact_duplicate_candidates",
            "read_terminal_mate_union_rescue_replay_skipped_input_assembly_stitched_exact_duplicate_candidates",
            "read_terminal_mate_union_rescue_replay_skipped_read_terminal_input_stitched_exact_duplicate_candidates",
            "read_terminal_mate_union_rescue_replay_skipped_stitched_exact_duplicate_candidates",
            "read_terminal_mate_union_rescue_replay_skipped_assembly_stitched_exact_duplicate_candidates",
            "read_terminal_mate_union_rescue_replay_skipped_terminal_kmer_restitched_exact_duplicate_records",
            "read_terminal_mate_union_rescue_replay_skipped_materialize_gate_candidates",
            "read_terminal_mate_union_rescue_replay_replay_records",
            "read_terminal_mate_union_rescue_replay_replay_bases",
            "read_terminal_mate_union_rescue_replay_selected_candidate_truth_supported",
            "read_terminal_mate_union_rescue_replay_selected_candidate_truth_uncontained",
            "read_terminal_mate_union_rescue_replay_appended_candidate_truth_supported",
            "read_terminal_mate_union_rescue_replay_appended_candidate_truth_uncontained",
            "read_terminal_mate_union_rescue_replay_eval_path_full_recall",
            "read_terminal_mate_union_rescue_replay_eval_full_transcript_recall",
            "read_terminal_mate_union_rescue_replay_eval_truth_contained_in_assembly_recall",
            "read_terminal_mate_union_rescue_replay_eval_full_interval_or_truth_contained_recall",
            "read_terminal_mate_union_rescue_replay_eval_mean_transcript_coverage",
            "read_terminal_mate_union_rescue_replay_eval_single_record_covered_25_recall",
            "read_terminal_mate_union_rescue_replay_eval_single_record_covered_50_recall",
            "read_terminal_mate_union_rescue_replay_eval_single_record_covered_75_recall",
            "read_terminal_mate_union_rescue_replay_eval_single_record_full_recall",
            "read_terminal_mate_union_rescue_replay_eval_mean_single_record_coverage",
            "read_terminal_mate_union_rescue_replay_eval_kmer_recall",
            "read_terminal_mate_union_rescue_replay_eval_kmer_precision",
            "read_terminal_mate_union_rescue_replay_eval_uncontained_contigs",
            "read_terminal_mate_union_rescue_replay_eval_path_chimeric_rate",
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
            "report_component_auto_degraded_selected_preset",
            "report_component_auto_degraded_decision_reason",
            "report_component_auto_degraded_preflight_solid_distinct_ratio",
            "report_component_auto_degraded_preflight_mean_read_len",
            "report_component_auto_degraded_preflight_ms",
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
            "report_component_path_phase_boundary_join_ms",
            "report_phase_write_source_sink_ms",
            "report_path_output_mode",
            "report_path_min_mean_cov",
            "report_path_min_bridge_support_sum",
            "report_path_max_output_read_base_fraction",
            "report_path_compact_refill_passes",
            "report_path_min_novel_kmer_fraction",
            "report_path_read_kmer_weight_cap",
            "report_path_read_kmer_cover_candidate_limit",
            "report_path_read_kmer_cover_record_penalty",
            "report_path_bridge_cover_tail_pure_graph_fill",
            "report_path_bridge_cover_tail_pure_graph_fill_max_len",
            "report_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
            "report_path_overlap_compact_min_overlap",
            "report_path_overlap_compact_max_overlap",
            "report_path_approx_overlap_compact_min_overlap",
            "report_path_approx_overlap_compact_max_overlap",
            "report_path_approx_overlap_compact_min_identity",
            "report_path_approx_overlap_compact_seed_k",
            "report_path_approx_overlap_compact_max_prefix_hits",
            "report_path_approx_overlap_compact_max_iterations",
            "report_path_approx_overlap_compact_min_candidate_score_margin",
            "report_path_approx_overlap_compact_revcomp",
            "report_path_approx_overlap_compact_revcomp_max_overlap",
            "report_path_approx_overlap_compact_require_path_compatible_below_overlap",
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
            "report_path_graph_fill_reciprocal_best",
            "report_path_graph_fill_max_coverage_ratio",
            "report_path_graph_fill_min_pair_support",
            "report_path_graph_fill_pair_span_bonus",
            "report_path_max_output_bases",
            "report_adaptive_selector_mode",
            "report_adaptive_degraded_ratio_cutoff",
            "report_adaptive_degraded_read_len_cutoff",
            "report_adaptive_revcomp_left",
            "report_adaptive_revcomp_right",
            "report_adaptive_low_depth_output",
            "report_adaptive_component_output_mode",
            "report_adaptive_component_compact_preset",
            "report_adaptive_component_max_output_bases",
            "report_adaptive_component_read_kmer_weight_cap",
            "report_adaptive_component_read_kmer_cover_candidate_limit",
            "report_adaptive_component_read_kmer_cover_record_penalty",
            "report_adaptive_component_read_kmer_cover_repeat_component_penalty_fraction",
            "report_adaptive_component_read_kmer_cover_total_weight",
            "report_adaptive_component_read_kmer_cover_replacement_weight",
            "report_adaptive_component_read_kmer_cover_external_pair_bonus_weight",
            "report_adaptive_component_min_novel_kmer_fraction",
            "report_adaptive_component_min_residual_coverage_fraction",
            "report_adaptive_component_min_fit_abundance_fraction",
            "report_adaptive_component_prune_low_fit_abundance_fraction",
            "report_adaptive_component_prune_high_fit_residual_fraction",
            "report_adaptive_component_prune_fit_soft_only",
            "report_adaptive_component_prune_exact_delete_preset",
            "report_adaptive_component_prune_exact_delete_min_deleted_bases",
            "report_adaptive_component_prune_exact_delete_max_source_targets",
            "report_adaptive_component_prune_exact_delete_max_abundance_fraction_ratio",
            "report_adaptive_component_prune_exact_delete_max_target_unique_kmers",
            "report_adaptive_component_prune_exact_delete_soft_normal_only",
            "report_adaptive_component_stitch_overlap_bases",
            "report_adaptive_component_contained_trim_bases",
            "report_adaptive_component_near_duplicate_max_diffs",
            "report_adaptive_component_approx_overlap_compact_min_overlap",
            "report_adaptive_component_approx_overlap_compact_max_overlap",
            "report_adaptive_component_approx_overlap_compact_min_identity",
            "report_adaptive_component_approx_overlap_compact_seed_k",
            "report_adaptive_component_approx_overlap_compact_max_prefix_hits",
            "report_adaptive_component_approx_overlap_compact_max_iterations",
            "report_adaptive_component_approx_overlap_compact_cross_component",
            "report_adaptive_component_approx_overlap_compact_cross_min_pair_support",
            "report_adaptive_component_approx_overlap_compact_preselect",
            "report_adaptive_component_terminal_trim_preset",
            "report_adaptive_component_terminal_trim_weak_kmers",
            "report_adaptive_component_terminal_trim_scan_kmers",
            "report_adaptive_component_terminal_trim_min_run",
            "report_adaptive_component_terminal_trim_count_slack",
            "report_adaptive_component_terminal_trim_max_bases",
            "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_len",
            "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
            "report_path_output_filtered_paths",
            "report_path_novelty_filtered_paths",
            "report_path_budget_filtered_paths",
            "report_path_overlap_compacted_records",
            "report_path_approx_overlap_compacted_records",
            "report_path_approx_overlap_revcomp_compacted_records",
            "report_path_near_contained_filtered_records",
            "report_path_pure_graph_fill_skipped_paths",
            "report_path_pure_graph_fill_filtered_records",
            "report_path_zero_bridge_support_records",
            "report_path_zero_bridge_support_bases",
            "report_path_no_edge_records",
            "report_path_no_edge_bases",
            "report_path_graph_fill_records",
            "report_path_graph_fill_bases",
            "report_path_pure_graph_fill_records",
            "report_path_pure_graph_fill_bases",
            "report_paths",
            "report_path_bases",
            "report_path_n50",
            "report_junction_min_bridge_support",
            "report_junction_min_len",
            "report_junction_contigs",
            "report_junction_bases",
            "report_junction_n50",
            "report_component_paths",
            "report_component_path_output_mode",
            "report_component_path_max_output_bases",
            "report_component_path_read_kmer_weight_cap",
            "report_component_path_read_kmer_cover_candidate_limit",
            "report_component_path_read_kmer_cover_record_penalty",
            "report_component_path_read_kmer_cover_repeat_component_penalty_fraction",
            "report_component_path_read_kmer_cover_total_weight",
            "report_component_path_read_kmer_cover_replacement_weight",
            "report_component_path_min_novel_kmer_fraction",
            "report_component_path_output_filtered_paths",
            "report_component_path_novelty_filtered_paths",
            "report_component_path_budget_filtered_paths",
            "report_component_path_fit_prune_low_abundance_fraction",
            "report_component_path_fit_prune_high_residual_fraction",
            "report_component_path_fit_prune_low_abundance_paths",
            "report_component_path_fit_prune_high_residual_paths",
            "report_component_path_fit_prune_protected_paths",
            "report_component_path_fit_prune_tier_protected_paths",
            "report_component_path_fit_prune_soft_only",
            "report_component_path_exact_delete_prune_min_deleted_bases",
            "report_component_path_exact_delete_prune_max_source_targets",
            "report_component_path_exact_delete_prune_max_abundance_fraction_ratio",
            "report_component_path_exact_delete_prune_max_target_unique_kmers",
            "report_component_path_exact_delete_prune_soft_normal_only",
            "report_component_path_exact_delete_pruned_paths",
            "report_component_path_exact_delete_prune_protected_paths",
            "report_component_path_exact_delete_prune_tier_protected_paths",
            "report_component_path_exact_delete_prune_unique_kmer_protected_paths",
            "report_component_path_fit_abundance_sum",
            "report_component_path_fit_zero_abundance_paths",
            "report_component_path_fit_abundance_fraction_median",
            "report_component_path_fit_residual_fraction_median",
            "report_component_path_final_pair_consistency_median",
            "report_component_path_final_long_pair_rate_median",
            "report_component_path_confidence_hard_paths",
            "report_component_path_confidence_normal_paths",
            "report_component_path_confidence_soft_paths",
            "report_component_path_beam",
            "report_component_paths_per_component",
            "report_component_path_max_edges",
            "report_component_path_expand_branch_points",
            "report_component_path_bases",
            "report_component_path_n50",
            "report_component_path_crossover_paths",
            "report_component_path_crossover_min_length_fraction",
            "report_component_path_crossover_connector_edges",
            "report_component_path_crossover_connector_min_support",
            "report_component_path_crossover_connector_raw_paths",
            "report_component_path_crossover_connector_paths",
            "report_component_path_crossover_connector_rejected_paths",
            "report_component_path_contained_filtered_paths",
            "report_component_path_terminal_overhang_filtered_paths",
            "report_component_path_contained_trim_bases",
            "report_component_path_near_duplicate_filtered_paths",
            "report_component_path_near_duplicate_max_diffs",
            "report_component_path_preselect_approx_overlap_compacted_paths",
            "report_component_path_preselect_approx_overlap_compact_cross_pair_rejected_candidates",
            "report_component_path_approx_overlap_compacted_paths",
            "report_component_path_approx_overlap_compact_min_overlap",
            "report_component_path_approx_overlap_compact_max_overlap",
            "report_component_path_approx_overlap_compact_min_identity",
            "report_component_path_approx_overlap_compact_seed_k",
            "report_component_path_approx_overlap_compact_max_prefix_hits",
            "report_component_path_approx_overlap_compact_max_iterations",
            "report_component_path_approx_overlap_compact_cross_component",
            "report_component_path_approx_overlap_compact_cross_min_pair_support",
            "report_component_path_approx_overlap_compact_preselect",
            "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates",
            "report_component_path_terminal_trimmed_paths",
            "report_component_path_terminal_trimmed_bases",
            "report_component_path_terminal_trim_scan_kmers",
            "report_component_path_terminal_trim_min_run",
            "report_component_path_terminal_trim_count_slack",
            "report_component_path_terminal_trim_max_count",
            "report_component_path_terminal_trim_max_bases",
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
            "report_component_path_source_sink_rescue_jaccard_cluster_filtered_paths",
            "report_component_path_source_sink_rescue_jaccard_cluster_min_unitig_jaccard",
            "report_component_path_source_sink_rescue_jaccard_cluster_protect_prefix3",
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
            "boundary_join_candidate_sweep_gate_unknown_records",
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
            "report_component_path_min_novel_edge_support",
            "report_component_path_min_extra_edges",
            "report_component_path_selected_paths",
            "report_component_path_selected_pair_consistency_median",
            "report_component_path_selected_long_pair_rate_median",
            "report_component_path_selected_graph_fill_fraction_median",
            "eval_kmer_recall",
            "eval_kmer_precision",
            "eval_contained_contig_fraction",
            "eval_uncontained_contigs",
            "eval_record_inflation",
            "eval_path_exact_recall",
            "eval_path_full_recall",
            "eval_path_full_record_fraction",
            "eval_path_isoform_inflation",
            "eval_path_chimeric_rate",
            "eval_kmer_multi_gene_records",
            "eval_kmer_multi_gene_record_fraction",
            "eval_kmer_multi_copy_group_records",
            "eval_kmer_multi_copy_group_record_fraction",
            "eval_kmer_multi_gene_noncontained_records",
            "eval_kmer_multi_copy_group_noncontained_records",
            "eval_kmer_chimeric_candidate_records",
            "eval_kmer_chimeric_candidate_record_fraction",
            "eval_full_transcript_recall",
            "eval_interval_covered_recall",
            "eval_partial_or_full_transcript_recall",
            "eval_interval_covered_25_recall",
            "eval_interval_covered_50_recall",
            "eval_interval_covered_75_recall",
            "eval_interval_covered_transcripts",
            "eval_partial_or_full_transcripts",
            "eval_interval_covered_25_transcripts",
            "eval_interval_covered_50_transcripts",
            "eval_interval_covered_75_transcripts",
            "eval_partial_interval_transcripts",
            "eval_partial_interval_recall",
            "eval_high_partial_interval_transcripts",
            "eval_high_partial_interval_recall",
            "eval_mid_partial_interval_transcripts",
            "eval_mid_partial_interval_recall",
            "eval_low_partial_interval_transcripts",
            "eval_low_partial_interval_recall",
            "eval_mean_transcript_coverage",
            "eval_single_record_covered_25_recall",
            "eval_single_record_covered_50_recall",
            "eval_single_record_covered_75_recall",
            "eval_single_record_covered_95_recall",
            "eval_single_record_full_recall",
            "eval_mean_single_record_coverage",
            "eval_full_transcript_kmer_recall",
            "eval_mean_transcript_kmer_coverage",
            "eval_full_kmer_not_full_interval_transcripts",
            "eval_missing_interval_full_kmer_transcripts",
            "eval_partial_interval_full_kmer_transcripts",
            "eval_mean_largest_gap_bases",
            "eval_per_transcript",
            "eval_per_record",
            "eval_gene_isoform_status",
            "eval_gene_isoform_truth_genes",
            "eval_gene_isoform_truth_transcripts",
            "eval_gene_isoform_truth_multi_isoform_genes",
            "eval_gene_isoform_assembly_records",
            "eval_gene_isoform_output_gene_groups",
            "eval_gene_isoform_output_isoforms",
            "eval_gene_isoform_assigned_records",
            "eval_gene_isoform_assigned_record_fraction",
            "eval_gene_isoform_called_truth_gene_recall",
            "eval_gene_isoform_called_truth_transcript_recall",
            "eval_gene_isoform_output_gene_group_purity",
            "eval_gene_isoform_output_gene_group_merge_rate",
            "eval_gene_isoform_truth_gene_split_rate",
            "eval_gene_isoform_same_output_gene_pair_precision",
            "eval_gene_isoform_same_truth_gene_pair_recall",
            "eval_gene_isoform_truth_transcript_overcall_rate",
            "eval_gene_isoform_multi_isoform_gene_complete_call_recall",
            "eval_gene_isoform_multi_isoform_gene_mean_best_isoform_fraction",
            "eval_gene_isoform_multi_hit_called_truth_transcript_recall",
            "eval_gene_isoform_multi_hit_output_gene_group_purity",
            "eval_gene_isoform_multi_hit_output_gene_group_merge_rate",
            "eval_gene_isoform_multi_hit_truth_gene_split_rate",
            "eval_gene_isoform_multi_hit_multi_isoform_gene_complete_call_recall",
            "eval_gene_isoform_multi_hit_multi_isoform_gene_mean_best_isoform_fraction",
            "eval_gene_isoform_tool_id_parser",
            "eval_gene_isoform",
            "eval_gene_isoform_per_record",
            "eval_gene_isoform_split_diagnostics",
            "eval_gene_isoform_log",
            "eval_gene_isoform_command",
            "recall_failure_summary_status",
            "recall_failure_summary",
            "recall_failure_opportunities",
            "recall_failure_opportunity_plan",
            "recall_failure_completion_hit_partial_transcripts",
            "recall_failure_completion_high_coverage_partial_transcripts",
            "recall_failure_completion_near_full_partial_transcripts",
            "recall_failure_completion_extend_transcripts",
            "recall_failure_completion_extend_left_transcripts",
            "recall_failure_completion_extend_right_transcripts",
            "recall_failure_completion_extend_both_transcripts",
            "recall_failure_completion_extend_then_stitch_transcripts",
            "recall_failure_completion_stitch_bridge_transcripts",
            "recall_failure_completion_kmer_ordering_transcripts",
            "recall_failure_completion_missing_sequence_transcripts",
            "recall_failure_completion_low_coverage_expand_transcripts",
            "recall_failure_completion_no_hit_full_kmer_transcripts",
            "recall_failure_completion_mean_residual_gap_bases",
            "recall_failure_completion_mean_terminal_gap_bases",
            "recall_failure_completion_mean_internal_gap_bases",
            "recall_failure_summary_log",
            "recall_failure_summary_command",
            "remap_log",
            "remap_index_command",
            "remap_command",
            "version_command",
            "command",
        ]
        fieldnames = preferred + sorted({key for row in rows for key in row if key not in preferred})
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def write_aggregate_summary(path: Path, rows: list[dict[str, object]]) -> None:
    preferred_metrics = [
        "seconds",
        "peak_rss_bytes",
        "tool_output_bytes",
        "tool_output_files",
        "assembly_file_bytes",
        "assembly_records",
        "assembly_bases",
        "assembly_unique_sequences",
        "assembly_exact_duplicate_records",
        "assembly_exact_duplicate_bases",
        "assembly_contained_unique_sequences",
        "assembly_contained_records",
        "assembly_contained_bases",
        "assembly_nonredundant_records",
        "assembly_nonredundant_bases",
        "assembly_redundant_records",
        "assembly_redundant_bases",
        "assembly_redundant_record_fraction",
        "assembly_redundant_base_fraction",
        "assembly_n50",
        "assembly_l50",
        "assembly_n90",
        "assembly_l90",
        "assembly_max_len",
        "assembly_mean_len",
        "assembly_gc_fraction",
        "report_primary_output_mode",
        "report_component_auto_degraded_preflight_solid_distinct_ratio",
        "report_component_auto_degraded_preflight_mean_read_len",
        "report_component_auto_degraded_preflight_ms",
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
        "report_component_path_phase_boundary_join_ms",
        "report_phase_write_source_sink_ms",
        "report_path_output_mode",
        "report_path_min_mean_cov",
        "report_path_min_bridge_support_sum",
        "report_path_max_output_read_base_fraction",
        "report_path_compact_refill_passes",
        "report_path_min_novel_kmer_fraction",
        "report_path_read_kmer_weight_cap",
        "report_path_read_kmer_cover_candidate_limit",
        "report_path_read_kmer_cover_record_penalty",
        "report_path_bridge_cover_tail_pure_graph_fill",
        "report_path_bridge_cover_tail_pure_graph_fill_max_len",
        "report_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
        "report_path_overlap_compact_min_overlap",
        "report_path_overlap_compact_max_overlap",
        "report_path_approx_overlap_compact_min_overlap",
        "report_path_approx_overlap_compact_max_overlap",
        "report_path_approx_overlap_compact_min_identity",
        "report_path_approx_overlap_compact_seed_k",
        "report_path_approx_overlap_compact_max_prefix_hits",
        "report_path_approx_overlap_compact_max_iterations",
        "report_path_approx_overlap_compact_min_candidate_score_margin",
        "report_path_approx_overlap_compact_revcomp",
        "report_path_approx_overlap_compact_revcomp_max_overlap",
        "report_path_approx_overlap_compact_require_path_compatible_below_overlap",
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
        "report_path_graph_fill_reciprocal_best",
        "report_path_graph_fill_max_coverage_ratio",
        "report_path_graph_fill_min_pair_support",
        "report_path_graph_fill_pair_span_bonus",
        "report_path_max_output_bases",
        "report_adaptive_degraded_ratio_cutoff",
        "report_adaptive_degraded_read_len_cutoff",
        "report_adaptive_low_depth_output",
        "report_adaptive_component_output_mode",
        "report_adaptive_component_compact_preset",
        "report_adaptive_component_max_output_bases",
        "report_adaptive_component_read_kmer_weight_cap",
        "report_adaptive_component_read_kmer_cover_candidate_limit",
        "report_adaptive_component_read_kmer_cover_record_penalty",
        "report_adaptive_component_read_kmer_cover_repeat_component_penalty_fraction",
        "report_adaptive_component_read_kmer_cover_total_weight",
        "report_adaptive_component_read_kmer_cover_replacement_weight",
        "report_adaptive_component_read_kmer_cover_external_pair_bonus_weight",
        "report_adaptive_component_read_kmer_cover_total_weight",
        "report_adaptive_component_read_kmer_cover_replacement_weight",
        "report_adaptive_component_min_novel_kmer_fraction",
        "report_adaptive_component_min_residual_coverage_fraction",
        "report_adaptive_component_min_fit_abundance_fraction",
        "report_adaptive_component_prune_low_fit_abundance_fraction",
        "report_adaptive_component_prune_high_fit_residual_fraction",
        "report_adaptive_component_prune_fit_soft_only",
        "report_adaptive_component_prune_exact_delete_preset",
        "report_adaptive_component_prune_exact_delete_min_deleted_bases",
        "report_adaptive_component_prune_exact_delete_max_source_targets",
        "report_adaptive_component_prune_exact_delete_max_abundance_fraction_ratio",
        "report_adaptive_component_prune_exact_delete_max_target_unique_kmers",
        "report_adaptive_component_prune_exact_delete_soft_normal_only",
        "report_adaptive_component_stitch_overlap_bases",
        "report_adaptive_component_contained_trim_bases",
        "report_adaptive_component_near_duplicate_max_diffs",
        "report_adaptive_component_approx_overlap_compact_min_overlap",
        "report_adaptive_component_approx_overlap_compact_max_overlap",
        "report_adaptive_component_approx_overlap_compact_min_identity",
        "report_adaptive_component_approx_overlap_compact_seed_k",
        "report_adaptive_component_approx_overlap_compact_max_prefix_hits",
        "report_adaptive_component_approx_overlap_compact_max_iterations",
        "report_adaptive_component_approx_overlap_compact_cross_component",
        "report_adaptive_component_approx_overlap_compact_cross_min_pair_support",
        "report_adaptive_component_approx_overlap_compact_preselect",
        "report_adaptive_component_terminal_trim_preset",
        "report_adaptive_component_terminal_trim_weak_kmers",
        "report_adaptive_component_terminal_trim_scan_kmers",
        "report_adaptive_component_terminal_trim_min_run",
        "report_adaptive_component_terminal_trim_count_slack",
        "report_adaptive_component_terminal_trim_max_bases",
        "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_len",
        "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
        "report_path_output_filtered_paths",
        "report_path_novelty_filtered_paths",
        "report_path_budget_filtered_paths",
        "report_path_overlap_compacted_records",
        "report_path_approx_overlap_compacted_records",
        "report_path_approx_overlap_revcomp_compacted_records",
        "report_path_near_contained_filtered_records",
        "report_path_pure_graph_fill_skipped_paths",
        "report_path_pure_graph_fill_filtered_records",
        "report_path_zero_bridge_support_records",
        "report_path_zero_bridge_support_bases",
        "report_path_no_edge_records",
        "report_path_no_edge_bases",
        "report_path_graph_fill_records",
        "report_path_graph_fill_bases",
        "report_path_pure_graph_fill_records",
        "report_path_pure_graph_fill_bases",
        "report_paths",
        "report_path_bases",
        "report_path_n50",
        "report_junction_contigs",
        "report_junction_bases",
        "report_junction_n50",
        "report_component_paths",
        "report_component_path_output_mode",
        "report_component_path_max_output_bases",
        "report_component_path_read_kmer_weight_cap",
        "report_component_path_read_kmer_cover_candidate_limit",
        "report_component_path_read_kmer_cover_record_penalty",
        "report_component_path_read_kmer_cover_repeat_component_penalty_fraction",
        "report_component_path_min_novel_kmer_fraction",
        "report_component_path_output_filtered_paths",
        "report_component_path_novelty_filtered_paths",
        "report_component_path_budget_filtered_paths",
        "report_component_path_fit_prune_low_abundance_fraction",
        "report_component_path_fit_prune_high_residual_fraction",
        "report_component_path_fit_prune_low_abundance_paths",
        "report_component_path_fit_prune_high_residual_paths",
        "report_component_path_fit_prune_protected_paths",
        "report_component_path_fit_prune_tier_protected_paths",
        "report_component_path_fit_prune_soft_only",
        "report_component_path_exact_delete_prune_min_deleted_bases",
        "report_component_path_exact_delete_prune_max_source_targets",
        "report_component_path_exact_delete_prune_max_abundance_fraction_ratio",
        "report_component_path_exact_delete_prune_max_target_unique_kmers",
        "report_component_path_exact_delete_prune_soft_normal_only",
        "report_component_path_exact_delete_pruned_paths",
        "report_component_path_exact_delete_prune_protected_paths",
        "report_component_path_exact_delete_prune_tier_protected_paths",
        "report_component_path_exact_delete_prune_unique_kmer_protected_paths",
        "report_component_path_fit_abundance_sum",
        "report_component_path_fit_zero_abundance_paths",
        "report_component_path_fit_abundance_fraction_median",
        "report_component_path_fit_residual_fraction_median",
        "report_component_path_final_pair_consistency_median",
        "report_component_path_final_long_pair_rate_median",
        "report_component_path_confidence_hard_paths",
        "report_component_path_confidence_normal_paths",
        "report_component_path_confidence_soft_paths",
        "report_component_path_beam",
        "report_component_paths_per_component",
        "report_component_path_max_edges",
        "report_component_path_expand_branch_points",
        "report_component_path_bases",
        "report_component_path_n50",
        "report_component_path_crossover_paths",
        "report_component_path_crossover_min_length_fraction",
        "report_component_path_crossover_connector_edges",
        "report_component_path_crossover_connector_min_support",
        "report_component_path_crossover_connector_raw_paths",
        "report_component_path_crossover_connector_paths",
        "report_component_path_crossover_connector_rejected_paths",
        "report_component_path_contained_filtered_paths",
        "report_component_path_terminal_overhang_filtered_paths",
        "report_component_path_contained_trim_bases",
        "report_component_path_near_duplicate_filtered_paths",
        "report_component_path_near_duplicate_max_diffs",
        "report_component_path_preselect_approx_overlap_compacted_paths",
        "report_component_path_preselect_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_component_path_approx_overlap_compacted_paths",
        "report_component_path_approx_overlap_compact_min_overlap",
        "report_component_path_approx_overlap_compact_max_overlap",
        "report_component_path_approx_overlap_compact_min_identity",
        "report_component_path_approx_overlap_compact_seed_k",
        "report_component_path_approx_overlap_compact_max_prefix_hits",
        "report_component_path_approx_overlap_compact_max_iterations",
        "report_component_path_approx_overlap_compact_cross_component",
        "report_component_path_approx_overlap_compact_cross_min_pair_support",
        "report_component_path_approx_overlap_compact_preselect",
        "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates",
        "report_component_path_terminal_trimmed_paths",
        "report_component_path_terminal_trimmed_bases",
        "report_component_path_terminal_trim_scan_kmers",
        "report_component_path_terminal_trim_min_run",
        "report_component_path_terminal_trim_count_slack",
        "report_component_path_terminal_trim_max_count",
        "report_component_path_terminal_trim_max_bases",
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
        "report_component_path_source_sink_rescue_jaccard_cluster_filtered_paths",
        "report_component_path_source_sink_rescue_jaccard_cluster_min_unitig_jaccard",
        "report_component_path_source_sink_rescue_jaccard_cluster_protect_prefix3",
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
        "report_component_path_record_delete_patch_candidates",
        "report_component_path_record_delete_patch_paths",
        "report_component_path_record_delete_patch_min_source_novel_kmers",
        "report_component_path_record_delete_patch_min_bases",
        "report_component_path_record_delete_patch_max_bases",
        "report_component_path_record_delete_patch_max_patches",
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
        "report_component_path_boundary_join_rescue_min_bridge_support_sum",
        "report_component_path_boundary_join_rescue_min_score",
        "report_component_path_boundary_join_rescue_min_local_fit_abundance_fraction",
        "report_component_path_boundary_join_rescue_max_min_bridge_support",
        "report_component_path_boundary_join_rescue_allow_graph_fill_free",
        "report_component_path_boundary_join_rescue_max_effect_prefix_suffix_overlap_fraction",
        "report_component_path_boundary_join_rescue_max_effect_min_end_fraction",
        "read_terminal_candidate_summary_rows",
        "read_terminal_candidate_summary_accepted",
        "read_terminal_candidate_summary_novelty_rejected",
        "read_terminal_candidate_summary_support_rejected",
        "read_terminal_candidate_summary_boundary_container_source_rows",
        "read_terminal_candidate_summary_boundary_container_source_accepted",
        "read_terminal_candidate_summary_boundary_container_source_novelty_rejected",
        "read_terminal_candidate_summary_boundary_container_source_support_rejected",
        "read_terminal_candidate_summary_boundary_container_source_extension_bases_sum",
        "read_terminal_candidate_summary_boundary_container_records_sum",
        "read_terminal_candidate_summary_boundary_container_truth_supported_records_sum",
        "read_terminal_candidate_summary_boundary_container_truth_uncontained_records_sum",
        "read_terminal_candidate_summary_boundary_container_input_records",
        "read_terminal_candidate_summary_boundary_container_input_unique_containers",
        "read_terminal_candidate_summary_boundary_container_matched_records",
        "read_terminal_candidate_summary_boundary_container_matched_unique_containers",
        "read_terminal_candidate_summary_boundary_container_unmatched_records",
        "read_terminal_candidate_summary_boundary_container_unmatched_unique_containers",
        "read_terminal_candidate_summary_boundary_container_unmatched_truth_supported_records",
        "read_terminal_candidate_summary_boundary_container_unmatched_truth_uncontained_records",
        "read_terminal_candidate_summary_truth_evaluated_records",
        "read_terminal_candidate_summary_truth_supported_records",
        "read_terminal_candidate_summary_truth_uncontained_records",
        "read_terminal_candidate_summary_local_pass_truth_supported_records",
        "read_terminal_candidate_summary_local_pass_truth_uncontained_records",
        "read_terminal_candidate_summary_best_compound_gate_term_count",
        "read_terminal_candidate_summary_best_compound_gate_truth_supported_recall",
        "read_terminal_candidate_summary_best_compound_gate_truth_uncontained_dropped",
        "read_terminal_candidate_summary_best_compound_gate_truth_uncontained_drop_rate",
        "read_terminal_candidate_summary_recommended_gate_term_count",
        "read_terminal_candidate_summary_recommended_truth_supported_recall",
        "read_terminal_candidate_summary_recommended_truth_uncontained_dropped",
        "read_terminal_candidate_summary_recommended_truth_uncontained_drop_rate",
        "swissprot_candidate_calibration_truth_eval_count",
        "swissprot_candidate_calibration_rows",
        "swissprot_candidate_calibration_records_with_hits",
        "swissprot_candidate_calibration_strong_unique_records",
        "swissprot_candidate_calibration_ambiguous_top_hit_records",
        "swissprot_candidate_calibration_discordant_hsps_records",
        "swissprot_candidate_calibration_no_hit_records",
        "swissprot_candidate_calibration_truth_evaluated_records",
        "swissprot_candidate_calibration_truth_supported_records",
        "swissprot_candidate_calibration_truth_uncontained_records",
        "swissprot_candidate_calibration_recommended_truth_supported_recall",
        "swissprot_candidate_calibration_recommended_kept_hit_records",
        "swissprot_candidate_calibration_recommended_truth_uncontained_dropped",
        "swissprot_candidate_calibration_recommended_truth_uncontained_drop_rate",
        "swissprot_candidate_calibration_recommended_compare_variant",
        "swissprot_candidate_replay_base_records",
        "swissprot_candidate_replay_base_bases",
        "swissprot_candidate_replay_calibration_records",
        "swissprot_candidate_replay_candidate_records",
        "swissprot_candidate_replay_numeric_records",
        "swissprot_candidate_replay_selected_records",
        "swissprot_candidate_replay_selected_bases",
        "swissprot_candidate_replay_materialized_selected_records",
        "swissprot_candidate_replay_materialized_selected_bases",
        "swissprot_candidate_replay_dropped_selected_contained_records",
        "swissprot_candidate_replay_dropped_selected_contained_bases",
        "swissprot_candidate_replay_stitched_selected_records",
        "swissprot_candidate_replay_stitched_selected_bases",
        "swissprot_candidate_replay_stitched_selected_added_bases",
        "swissprot_candidate_replay_stitched_selected_left_policy_longest_groups",
        "swissprot_candidate_replay_stitched_selected_left_policy_shortest_groups",
        "swissprot_candidate_replay_stitched_selected_left_outlier_records",
        "swissprot_candidate_replay_stitched_selected_left_outlier_record_bases",
        "swissprot_candidate_replay_stitched_selected_right_policy_longest_groups",
        "swissprot_candidate_replay_stitched_selected_right_policy_shortest_groups",
        "swissprot_candidate_replay_stitched_selected_right_outlier_records",
        "swissprot_candidate_replay_stitched_selected_right_outlier_record_bases",
        "swissprot_candidate_replay_stitched_selected_guard_scope",
        "swissprot_candidate_replay_stitched_selected_same_top_accession_required",
        "swissprot_candidate_replay_stitched_selected_same_top_accession_rejected_groups",
        "swissprot_candidate_replay_stitched_selected_protein_coordinate_guard_required",
        "swissprot_candidate_replay_stitched_selected_protein_coordinate_max_gap_aa",
        "swissprot_candidate_replay_stitched_selected_protein_coordinate_rejected_groups",
        "swissprot_candidate_replay_stitched_selected_protein_frame_guard_required",
        "swissprot_candidate_replay_stitched_selected_protein_frame_rejected_groups",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_left_window_min_bases",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_left_window_max_bases",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_right_window_min_bases",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_right_window_max_bases",
        "swissprot_candidate_replay_dropped_selected_stitched_records",
        "swissprot_candidate_replay_dropped_selected_stitched_bases",
        "swissprot_candidate_replay_retained_base_records",
        "swissprot_candidate_replay_retained_base_bases",
        "swissprot_candidate_replay_dropped_base_contained_records",
        "swissprot_candidate_replay_dropped_base_contained_bases",
        "swissprot_candidate_replay_output_records",
        "swissprot_candidate_replay_output_bases",
        "swissprot_candidate_replay_stitch_audit_summary_rows",
        "swissprot_candidate_replay_stitch_audit_summary_effective_longest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_effective_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_right_outlier_records",
        "swissprot_candidate_replay_stitch_audit_summary_right_outlier_truth_supported_records",
        "swissprot_candidate_replay_stitch_audit_summary_right_outlier_truth_uncontained_records",
        "swissprot_candidate_replay_stitch_audit_summary_truth_safe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_truth_unsafe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_left_effective_longest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_left_effective_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_left_outlier_records",
        "swissprot_candidate_replay_stitch_audit_summary_left_outlier_truth_supported_records",
        "swissprot_candidate_replay_stitch_audit_summary_left_outlier_truth_uncontained_records",
        "swissprot_candidate_replay_stitch_audit_summary_left_truth_safe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_left_truth_unsafe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_chosen_left_truth_supported_groups",
        "swissprot_candidate_replay_stitch_audit_left_recommendation_safe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_left_recommendation_unsafe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_right_recommendation_safe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_right_recommendation_unsafe_shortest_groups",
        "swissprot_candidate_replay_stitch_recommendation_auto_recommended_sides",
        "swissprot_candidate_replay_selected_truth_records",
        "swissprot_candidate_replay_selected_truth_missing_records",
        "swissprot_candidate_replay_selected_truth_contained_records",
        "swissprot_candidate_replay_selected_truth_uncontained_records",
        "swissprot_candidate_replay_selected_truth_contains_truth_records",
        "swissprot_candidate_replay_selected_truth_near_full_records",
        "swissprot_candidate_replay_selected_truth_high_partial_records",
        "swissprot_candidate_replay_selected_truth_mid_partial_records",
        "swissprot_candidate_replay_selected_truth_low_partial_records",
        "swissprot_candidate_replay_selected_truth_min_best_truth_kmer_coverage",
        "swissprot_candidate_replay_selected_truth_mean_best_truth_kmer_coverage",
        "swissprot_candidate_replay_selected_truth_max_best_truth_kmer_coverage",
        "swissprot_candidate_replay_selected_truth_mean_best_truth_record_kmer_fraction",
        "swissprot_candidate_replay_selected_truth_max_best_truth_record_kmer_fraction",
        "swissprot_candidate_replay_selected_truth_mean_truth_kmer_precision",
        "swissprot_candidate_replay_selected_truth_min_truth_kmer_precision",
        "read_terminal_applied_summary_rows",
        "read_terminal_applied_summary_final_step_rows",
        "read_terminal_applied_summary_final_record_extension_bases_sum",
        "read_terminal_applied_summary_final_step_truth_evaluated",
        "read_terminal_applied_summary_final_step_truth_supported",
        "read_terminal_applied_summary_final_step_truth_contained",
        "read_terminal_applied_summary_final_step_contains_truth",
        "read_terminal_applied_summary_final_step_truth_uncontained",
        "read_terminal_applied_summary_final_step_truth_uncontained_truth_kmer_supported",
        "read_terminal_applied_summary_final_step_terminal_truth_gap_median",
        "read_terminal_applied_summary_record_truth_coverage_delta_median",
        "read_terminal_applied_summary_replacement_final_step_rows",
        "read_terminal_applied_summary_replacement_truth_evaluated",
        "read_terminal_applied_summary_replacement_truth_supported",
        "read_terminal_applied_summary_replacement_truth_contained",
        "read_terminal_applied_summary_replacement_contains_truth",
        "read_terminal_applied_summary_replacement_truth_uncontained",
        "read_terminal_applied_summary_replacement_truth_uncontained_truth_kmer_supported",
        "read_terminal_applied_summary_replacement_truth_uncontained_novel",
        "read_terminal_applied_summary_replacement_terminal_truth_gap_median",
        "read_terminal_applied_summary_replacement_sequence_after_max_same_component_shared_fraction_median",
        "read_terminal_applied_summary_replacement_sequence_after_max_same_component_shared_fraction_increase_median",
        "read_terminal_applied_summary_guard_final_step_rows",
        "read_terminal_applied_summary_guard_mate_evaluated_rows",
        "read_terminal_applied_summary_guard_no_mate_rows",
        "read_terminal_applied_summary_guard_pass_rows",
        "read_terminal_applied_summary_guard_fail_rows",
        "read_terminal_applied_summary_guard_effective_pass_rows",
        "read_terminal_applied_summary_guard_effective_reject_rows",
        "read_terminal_applied_summary_guard_truth_evaluated",
        "read_terminal_applied_summary_guard_truth_supported",
        "read_terminal_applied_summary_guard_truth_contained",
        "read_terminal_applied_summary_guard_contains_truth",
        "read_terminal_applied_summary_guard_truth_uncontained",
        "read_terminal_applied_summary_guard_fail_truth_supported",
        "read_terminal_applied_summary_guard_fail_truth_contained",
        "read_terminal_applied_summary_guard_fail_contains_truth",
        "read_terminal_applied_summary_guard_fail_truth_uncontained",
        "read_terminal_applied_summary_guard_effective_pass_truth_supported",
        "read_terminal_applied_summary_guard_effective_pass_truth_contained",
        "read_terminal_applied_summary_guard_effective_pass_contains_truth",
        "read_terminal_applied_summary_guard_effective_pass_truth_uncontained",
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
        "boundary_join_candidate_sweep_gate_unknown_records",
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
        "report_component_path_min_novel_edge_support",
        "report_component_path_min_extra_edges",
        "report_component_path_selected_paths",
        "report_component_path_selected_pair_consistency_median",
        "report_component_path_selected_long_pair_rate_median",
        "report_component_path_selected_graph_fill_fraction_median",
        "assembler_seconds",
        "workflow_seconds_with_remap",
        "remap_fraction_of_workflow",
        "remap_seconds",
        "remap_query_unit",
        "remap_query_records",
        "remap_query_pairs",
        "remap_bowtie2_input_reads",
        "remap_overall_alignment_rate",
        "remap_pair_any_mate_rate",
        "remap_pair_both_mates_rate",
        "remap_per_assembly_mbase",
        "remap_per_nonredundant_mbase",
        "assembly_mbase_per_remap",
        "assembly_nonredundant_mbase_per_remap",
        "eval_kmer_recall",
        "eval_kmer_precision",
        "eval_contained_contig_fraction",
        "eval_uncontained_contigs",
        "eval_record_inflation",
        "eval_path_exact_recall",
        "eval_path_full_recall",
        "eval_path_full_record_fraction",
        "eval_path_isoform_inflation",
        "eval_path_chimeric_rate",
        "eval_kmer_multi_gene_records",
        "eval_kmer_multi_gene_record_fraction",
        "eval_kmer_multi_copy_group_records",
        "eval_kmer_multi_copy_group_record_fraction",
        "eval_kmer_multi_gene_noncontained_records",
        "eval_kmer_multi_copy_group_noncontained_records",
        "eval_kmer_chimeric_candidate_records",
        "eval_kmer_chimeric_candidate_record_fraction",
        "eval_full_transcript_recall",
        "eval_interval_covered_recall",
        "eval_partial_or_full_transcript_recall",
        "eval_interval_covered_25_recall",
        "eval_interval_covered_50_recall",
        "eval_interval_covered_75_recall",
        "eval_interval_covered_transcripts",
        "eval_partial_or_full_transcripts",
        "eval_interval_covered_25_transcripts",
        "eval_interval_covered_50_transcripts",
        "eval_interval_covered_75_transcripts",
        "eval_partial_interval_transcripts",
        "eval_partial_interval_recall",
        "eval_high_partial_interval_transcripts",
        "eval_high_partial_interval_recall",
        "eval_mid_partial_interval_transcripts",
        "eval_mid_partial_interval_recall",
        "eval_low_partial_interval_transcripts",
        "eval_low_partial_interval_recall",
        "eval_mean_transcript_coverage",
        "eval_single_record_covered_25_recall",
        "eval_single_record_covered_50_recall",
        "eval_single_record_covered_75_recall",
        "eval_single_record_covered_95_recall",
        "eval_single_record_full_recall",
        "eval_mean_single_record_coverage",
        "eval_full_transcript_kmer_recall",
        "eval_mean_transcript_kmer_coverage",
        "eval_full_kmer_not_full_interval_transcripts",
        "eval_missing_interval_full_kmer_transcripts",
        "eval_partial_interval_full_kmer_transcripts",
        "eval_mean_largest_gap_bases",
        "recall_failure_completion_hit_partial_transcripts",
        "recall_failure_completion_high_coverage_partial_transcripts",
        "recall_failure_completion_near_full_partial_transcripts",
        "recall_failure_completion_extend_transcripts",
        "recall_failure_completion_extend_left_transcripts",
        "recall_failure_completion_extend_right_transcripts",
        "recall_failure_completion_extend_both_transcripts",
        "recall_failure_completion_extend_then_stitch_transcripts",
        "recall_failure_completion_stitch_bridge_transcripts",
        "recall_failure_completion_kmer_ordering_transcripts",
        "recall_failure_completion_missing_sequence_transcripts",
        "recall_failure_completion_low_coverage_expand_transcripts",
        "recall_failure_completion_no_hit_full_kmer_transcripts",
        "recall_failure_completion_mean_residual_gap_bases",
        "recall_failure_completion_mean_terminal_gap_bases",
        "recall_failure_completion_mean_internal_gap_bases",
    ]
    ignored_numeric = {"replicate", "returncode"}
    numeric_metrics = {
        key
        for row in rows
        for key, value in row.items()
        if key not in ignored_numeric and is_number(value)
    }
    metrics = [key for key in preferred_metrics if key in numeric_metrics]
    metrics.extend(sorted(numeric_metrics - set(preferred_metrics)))

    representative_fields = [
        "report_adaptive_selector",
        "report_adaptive_selector_mode",
        "report_adaptive_variant",
        "report_adaptive_low_depth_output",
        "report_adaptive_decision_reason",
        "report_adaptive_preflight_skipped",
        "report_adaptive_degraded_ratio_cutoff",
        "report_adaptive_degraded_read_len_cutoff",
        "report_adaptive_revcomp_left",
        "report_adaptive_revcomp_right",
        "report_component_preset",
        "report_component_prune_exact_delete_preset",
        "report_component_cross_component_gene_groups",
        "report_component_terminal_trim_preset",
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
        "report_component_path_read_terminal_prefix_contained_record_rejected_extensions",
        "report_component_path_read_terminal_suffix_terminal_same_component_shared_rejected_extensions",
        "report_component_path_read_terminal_suffix_same_component_path_relation_rejected_extensions",
        "report_component_path_read_terminal_suffix_contained_record_rejected_extensions",
        "read_terminal_candidate_summary_status",
        "read_terminal_candidate_summary",
        "read_terminal_candidate_summary_candidates",
        "read_terminal_candidate_summary_recommendations",
        "read_terminal_candidate_summary_variant_plan",
        "read_terminal_candidate_summary_truth_status",
        "read_terminal_candidate_summary_truth_eval",
        "read_terminal_candidate_summary_truth_per_record",
        "read_terminal_candidate_summary_best_compound_gate",
        "read_terminal_candidate_summary_recommended",
        "read_terminal_candidate_summary_recommended_status",
        "read_terminal_candidate_summary_recommended_reason",
        "read_terminal_candidate_summary_recommended_gate",
        "read_terminal_candidate_summary_recommended_compare_variant",
        "read_terminal_candidate_summary_recommended_mintx_arg",
        "read_terminal_candidate_summary_recommended_compare_arg",
        "read_terminal_candidate_summary_recommended_panel_arg",
        "read_terminal_candidate_summary_recommended_compare_variant_arg",
        "swissprot_read_terminal_candidate_annotation_status",
        "swissprot_read_terminal_candidate_annotation_summary",
        "swissprot_candidate_calibration_status",
        "swissprot_candidate_calibration",
        "swissprot_candidate_calibration_source",
        "swissprot_candidate_calibration_records",
        "swissprot_candidate_calibration_strata",
        "swissprot_candidate_calibration_gates",
        "swissprot_candidate_calibration_recommendations",
        "swissprot_candidate_calibration_truth_status",
        "swissprot_candidate_calibration_recommended_label",
        "swissprot_candidate_calibration_recommended",
        "swissprot_candidate_calibration_recommended_reason",
        "swissprot_candidate_calibration_recommended_filter_expression",
        "swissprot_candidate_calibration_recommended_compare_variant",
        "swissprot_candidate_calibration_recommended_kept_hit_records",
        "swissprot_candidate_calibration_recommended_compare_arg",
        "swissprot_candidate_calibration_recommended_panel_arg",
        "swissprot_candidate_replay_status",
        "swissprot_candidate_replay",
        "swissprot_candidate_replay_selected",
        "swissprot_candidate_replay_summary",
        "swissprot_candidate_replay_stitch_audit",
        "swissprot_candidate_replay_stitch_audit_summary_status",
        "swissprot_candidate_replay_stitch_audit_summary",
        "swissprot_candidate_replay_stitch_audit_records",
        "swissprot_candidate_replay_stitch_audit_recommendations",
        "swissprot_candidate_replay_stitch_recommendation_auto_probe_status",
        "swissprot_candidate_replay_stitch_recommendation_auto_recommendations",
        "swissprot_candidate_replay_stitch_recommendation_auto_summary_status",
        "swissprot_candidate_replay_stitch_recommendation_auto_recommended_sides",
        "swissprot_candidate_replay_selected_truth_status",
        "swissprot_candidate_replay_selected_truth_records",
        "swissprot_candidate_replay_selected_truth_contained_records",
        "swissprot_candidate_replay_selected_truth_uncontained_records",
        "swissprot_candidate_replay_selected_truth_contains_truth_records",
        "swissprot_candidate_replay_selected_truth_near_full_records",
        "swissprot_candidate_replay_selected_truth_high_partial_records",
        "swissprot_candidate_replay_selected_truth_mid_partial_records",
        "swissprot_candidate_replay_selected_truth_low_partial_records",
        "swissprot_candidate_replay_selected_truth_near_full_output_ids",
        "swissprot_candidate_replay_selected_truth_extension_worklist_output_ids",
        "swissprot_candidate_replay_selected_truth_min_best_truth_kmer_coverage",
        "swissprot_candidate_replay_selected_truth_mean_best_truth_kmer_coverage",
        "swissprot_candidate_replay_selected_truth_max_best_truth_kmer_coverage",
        "swissprot_candidate_replay_recommendation_label",
        "swissprot_candidate_replay_recommendation_recommended",
        "swissprot_candidate_replay_filter_expression",
        "swissprot_candidate_replay_selected_records",
        "swissprot_candidate_replay_materialized_selected_records",
        "swissprot_candidate_replay_dropped_selected_contained_records",
        "swissprot_candidate_replay_stitched_selected_records",
        "swissprot_candidate_replay_stitched_selected_left_policy_longest_groups",
        "swissprot_candidate_replay_stitched_selected_left_policy_shortest_groups",
        "swissprot_candidate_replay_stitched_selected_left_outlier_records",
        "swissprot_candidate_replay_stitched_selected_left_outlier_record_bases",
        "swissprot_candidate_replay_stitched_selected_right_policy_longest_groups",
        "swissprot_candidate_replay_stitched_selected_right_policy_shortest_groups",
        "swissprot_candidate_replay_stitched_selected_right_outlier_records",
        "swissprot_candidate_replay_stitched_selected_right_outlier_record_bases",
        "swissprot_candidate_replay_stitched_selected_guard_scope",
        "swissprot_candidate_replay_stitched_selected_same_top_accession_required",
        "swissprot_candidate_replay_stitched_selected_same_top_accession_rejected_groups",
        "swissprot_candidate_replay_stitched_selected_protein_coordinate_guard_required",
        "swissprot_candidate_replay_stitched_selected_protein_coordinate_max_gap_aa",
        "swissprot_candidate_replay_stitched_selected_protein_coordinate_rejected_groups",
        "swissprot_candidate_replay_stitched_selected_protein_frame_guard_required",
        "swissprot_candidate_replay_stitched_selected_protein_frame_rejected_groups",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_status",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_applied_sides",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_left_policy",
        "swissprot_candidate_replay_stitch_contained_base_flanks_recommendation_right_policy",
        "swissprot_candidate_replay_dropped_selected_stitched_records",
        "swissprot_candidate_replay_dropped_base_contained_records",
        "swissprot_candidate_replay_output_records",
        "swissprot_candidate_replay_output_bases",
        "swissprot_candidate_replay_stitch_audit_summary_rows",
        "swissprot_candidate_replay_stitch_audit_summary_left_effective_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_left_outlier_records",
        "swissprot_candidate_replay_stitch_audit_summary_left_truth_safe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_left_truth_unsafe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_truth_safe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_summary_truth_unsafe_shortest_groups",
        "swissprot_candidate_replay_stitch_audit_recommended_sides",
        "swissprot_candidate_replay_stitch_audit_left_recommendation_recommended",
        "swissprot_candidate_replay_stitch_audit_left_recommendation_compare_arg",
        "swissprot_candidate_replay_stitch_audit_right_recommendation_recommended",
        "swissprot_candidate_replay_stitch_audit_right_recommendation_compare_arg",
        "read_terminal_applied_summary_status",
        "read_terminal_applied_summary",
        "read_terminal_applied_summary_applied",
        "read_terminal_applied_summary_guard",
        "read_terminal_applied_summary_truth_status",
        "read_terminal_applied_summary_truth_eval",
        "read_terminal_applied_summary_truth_per_record",
        "read_terminal_applied_summary_guard_target",
        "read_terminal_applied_summary_guard_mate_relation_counts",
        "read_terminal_applied_summary_guard_fail_relation_counts",
        "recall_failure_summary_status",
        "recall_failure_summary",
        "recall_failure_opportunities",
        "recall_failure_opportunity_plan",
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
        "report_component_auto_degraded_selected_preset",
        "report_component_auto_degraded_decision_reason",
        "report_multimin_min_counts",
        "report_multimin_counts_preset",
        "report_multimin_component_preset",
        "report_multimin_jobs",
        "report_multimin_drop_contained",
        "report_multimin_terminal_trim_weak_kmers",
        "report_multimin_output_records_by_count",
        "report_multimin_output_bases_by_count",
        "report_multimin_contained_filtered_records_by_count",
        "report_multimin_terminal_trimmed_records_by_count",
        "report_adaptive_path_compact_preset",
        "report_adaptive_path_mode_requested",
        "report_adaptive_path_mode",
        "report_adaptive_path_mode_reason",
        "report_adaptive_path_output_mode",
        "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_len",
        "report_adaptive_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
        "report_adaptive_path_approx_overlap_compact_revcomp",
        "report_adaptive_path_approx_overlap_compact_revcomp_max_overlap",
        "report_adaptive_path_approx_overlap_compact_require_path_compatible_below_overlap",
        "report_adaptive_path_approx_overlap_compact_noncompatible_min_pair_support",
        "report_adaptive_path_approx_overlap_compact_noncompatible_pair_support_below_overlap",
        "report_adaptive_path_approx_overlap_compact_noncompatible_pair_reciprocal_best",
        "report_adaptive_path_approx_overlap_compact_noncompatible_min_pair_dominance",
        "report_adaptive_path_approx_overlap_compact_noncompatible_min_source_bridge_support_sum",
        "report_adaptive_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum",
        "report_adaptive_path_approx_overlap_compact_noncompatible_max_source_bridge_support_sum_min_graph_fill_fraction",
        "report_adaptive_path_approx_overlap_compact_noncompatible_risk_preset",
        "report_adaptive_path_approx_overlap_compact_noncompatible_source_bridge_support_below_overlap",
        "report_adaptive_path_approx_overlap_compact_noncompatible_min_solid_junction_kmers",
        "report_adaptive_path_approx_overlap_compact_noncompatible_solid_junction_below_overlap",
        "report_adaptive_path_approx_overlap_compact_min_candidate_score_margin",
        "report_adaptive_path_approx_overlap_compact_min_solid_junction_kmers",
        "report_adaptive_path_approx_overlap_compact_min_solid_junction_fraction",
        "report_adaptive_path_graph_fill_unbridged_endpoints",
        "report_adaptive_path_graph_fill_after_bridge_cover",
        "report_adaptive_path_graph_fill_reciprocal_best",
        "report_adaptive_component_output_mode",
        "report_adaptive_component_compact_preset",
        "report_adaptive_component_max_output_bases",
        "report_adaptive_component_read_kmer_cover_candidate_limit",
        "report_adaptive_component_read_kmer_cover_record_penalty",
        "report_adaptive_component_read_kmer_cover_repeat_component_penalty_fraction",
        "report_adaptive_component_read_kmer_cover_total_weight",
        "report_adaptive_component_read_kmer_cover_replacement_weight",
        "report_adaptive_component_read_kmer_cover_external_pair_bonus_weight",
        "report_adaptive_component_min_novel_kmer_fraction",
        "report_adaptive_component_min_residual_coverage_fraction",
        "report_adaptive_component_min_fit_abundance_fraction",
        "report_adaptive_component_approx_overlap_compact_min_overlap",
        "report_adaptive_component_approx_overlap_compact_max_overlap",
        "report_adaptive_component_approx_overlap_compact_min_identity",
        "report_adaptive_component_approx_overlap_compact_seed_k",
        "report_adaptive_component_approx_overlap_compact_cross_component",
        "report_adaptive_component_approx_overlap_compact_cross_min_pair_support",
        "report_adaptive_component_approx_overlap_compact_preselect",
        "report_path_mode",
        "report_path_output_mode",
        "report_path_bridge_cover_tail_pure_graph_fill",
        "report_path_bridge_cover_tail_pure_graph_fill_max_len",
        "report_path_bridge_cover_tail_pure_graph_fill_max_mean_cov",
        "report_path_approx_overlap_compact_revcomp",
        "report_path_approx_overlap_compact_revcomp_max_overlap",
        "report_path_approx_overlap_compact_require_path_compatible_below_overlap",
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
        "report_path_graph_fill_unbridged_endpoints",
        "report_path_graph_fill_after_bridge_cover",
        "report_path_graph_fill_reciprocal_best",
        "report_component_path_output_mode",
        "report_component_path_approx_overlap_compact_cross_component",
        "report_component_path_approx_overlap_compact_cross_min_pair_support",
        "report_component_path_approx_overlap_compact_preselect",
        "report_component_path_preselect_approx_overlap_compacted_paths",
        "report_component_path_approx_overlap_compact_cross_pair_rejected_candidates",
        "boundary_join_candidate_sweep_status",
        "boundary_join_candidate_sweep",
        "boundary_join_candidate_sweep_candidates",
        "boundary_join_candidate_sweep_records",
        "boundary_join_candidate_sweep_truth_status",
        "boundary_join_candidate_sweep_truth_eval",
        "boundary_join_candidate_sweep_truth_per_record",
        "boundary_join_candidate_sweep_truth_log",
        "boundary_join_candidate_sweep_truth_command",
        "boundary_join_candidate_sweep_log",
        "boundary_join_candidate_sweep_command",
        "remap_bowtie2",
        "remap_bowtie2_build",
        "remap_index_command",
        "remap_command",
    ]
    fieldnames = [
        "tool",
        "runs",
        "ok_runs",
        "failed_runs",
        "missing_runs",
        "statuses",
        "executable",
        "version_status",
        "version",
    ]
    fieldnames.extend(
        field
        for field in representative_fields
        if any(row.get(field) not in (None, "") for row in rows)
    )
    for metric in metrics:
        fieldnames.extend(
            [
                f"{metric}_mean",
                f"{metric}_stdev",
                f"{metric}_min",
                f"{metric}_max",
                f"{metric}_n",
            ]
        )

    groups: dict[str, list[dict[str, object]]] = {}
    for row in rows:
        groups.setdefault(str(row.get("tool", "")), []).append(row)

    aggregate_rows = []
    for tool in sorted(groups):
        tool_rows = groups[tool]
        statuses = status_counts(tool_rows)
        aggregate = {
            "tool": tool,
            "runs": len(tool_rows),
            "ok_runs": statuses.get("ok", 0),
            "failed_runs": statuses.get("failed", 0),
            "missing_runs": statuses.get("missing", 0),
            "statuses": ";".join(f"{status}:{count}" for status, count in sorted(statuses.items())),
            "executable": first_nonempty(tool_rows, "executable"),
            "version_status": first_nonempty(tool_rows, "version_status"),
            "version": first_nonempty(tool_rows, "version"),
        }
        for field in representative_fields:
            if field in fieldnames:
                aggregate[field] = first_nonempty(tool_rows, field)
        for metric in metrics:
            values = [float(row[metric]) for row in tool_rows if is_number(row.get(metric))]
            if not values:
                continue
            aggregate[f"{metric}_mean"] = format_number(statistics.fmean(values))
            aggregate[f"{metric}_stdev"] = format_number(statistics.stdev(values) if len(values) > 1 else 0.0)
            aggregate[f"{metric}_min"] = format_number(min(values))
            aggregate[f"{metric}_max"] = format_number(max(values))
            aggregate[f"{metric}_n"] = len(values)
        aggregate_rows.append(aggregate)

    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(aggregate_rows)


def status_counts(rows: list[dict[str, object]]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for row in rows:
        status = str(row.get("status", ""))
        counts[status] = counts.get(status, 0) + 1
    return counts


def first_nonempty(rows: list[dict[str, object]], key: str) -> str:
    for row in rows:
        value = row.get(key)
        if value not in (None, ""):
            return str(value)
    return ""


def assembly_efficiency_stats(row: dict[str, object]) -> dict[str, str]:
    stats = timing_efficiency_stats(row)
    if not is_number(row.get("remap_overall_alignment_rate")) or not is_number(
        row.get("assembly_bases")
    ):
        return stats
    remap = float(row["remap_overall_alignment_rate"])
    assembly_mbase = float(row["assembly_bases"]) / 1_000_000.0
    stats.update(
        {
            "remap_per_assembly_mbase": format_number(
                remap / assembly_mbase if assembly_mbase else 0.0
            ),
            "assembly_mbase_per_remap": format_number(
                assembly_mbase / remap if remap else 0.0
            ),
        }
    )
    if is_number(row.get("assembly_nonredundant_bases")):
        nonredundant_mbase = float(row["assembly_nonredundant_bases"]) / 1_000_000.0
        stats["remap_per_nonredundant_mbase"] = format_number(
            remap / nonredundant_mbase if nonredundant_mbase else 0.0
        )
        stats["assembly_nonredundant_mbase_per_remap"] = format_number(
            nonredundant_mbase / remap if remap else 0.0
        )
    return stats


def timing_efficiency_stats(row: dict[str, object]) -> dict[str, str]:
    if not is_number(row.get("seconds")):
        return {}
    assembler_seconds = float(row["seconds"])
    stats = {"assembler_seconds": format_number(assembler_seconds)}
    if is_number(row.get("remap_seconds")):
        remap_seconds = float(row["remap_seconds"])
        workflow_seconds = assembler_seconds + remap_seconds
        stats["workflow_seconds_with_remap"] = format_number(workflow_seconds)
        stats["remap_fraction_of_workflow"] = format_number(
            remap_seconds / workflow_seconds if workflow_seconds else 0.0
        )
    return stats


def tool_output_stats(tool: str, outdir: Path) -> dict[str, str]:
    files: set[Path] = set()
    for path in tool_output_roots(tool, outdir):
        collect_files(path, files)
    total_bytes = 0
    existing_files = 0
    for path in files:
        try:
            total_bytes += path.stat().st_size
            existing_files += 1
        except OSError:
            continue
    return {
        "tool_output_bytes": str(total_bytes),
        "tool_output_files": str(existing_files),
    }


def tool_output_roots(tool: str, outdir: Path) -> list[Path]:
    if tool in MINTX_DIRECT_TOOLS:
        stem = tool
        names = [
            f"{stem}.fa",
            f"{stem}.report.tsv",
            f"{stem}.gfa",
            f"{stem}.bridges.tsv",
            f"{stem}.pair_links.tsv",
            f"{stem}.components.tsv",
            f"{stem}.paths.fa",
            f"{stem}.junction_contigs.fa",
            f"{stem}.component_paths.fa",
            f"{stem}.source_sink_candidates.fa",
            f"{stem}.source_sink_candidates.records.tsv",
            f"{stem}.source_sink_candidates.component_relation.tsv",
            f"{stem}-buckets",
        ]
        return [outdir / name for name in names]
    if tool == "mintx_adaptive":
        names = [
            "mintx_adaptive.fa",
            "mintx_adaptive.report.tsv",
            "mintx_adaptive.decision.tsv",
            "mintx_adaptive.preflight.report.tsv",
            "mintx_adaptive.pair_links.tsv",
            "mintx_adaptive.components.tsv",
            "mintx_adaptive.paths.fa",
            "mintx_adaptive.component_paths.fa",
            "mintx_adaptive-buckets",
            "mintx_adaptive-preflight-buckets",
        ]
        return [outdir / name for name in names]
    if tool == "mintx_multimin":
        names = [
            "mintx_multimin.fa",
            "mintx_multimin.report.tsv",
            "mintx_multimin.runs.tsv",
            "mintx_multimin.contribution.tsv",
        ]
        roots = [outdir / name for name in names]
        roots.extend(sorted(outdir.glob("m[0-9]*")))
        return roots
    if tool == "mintx_multik":
        names = [
            "mintx_multik.fa",
            "mintx_multik.report.tsv",
            "mintx_multik.runs.tsv",
            "mintx_multik.evidence.tsv",
        ]
        roots = [outdir / name for name in names]
        roots.extend(sorted(outdir.glob("k[0-9]*")))
        return roots
    if tool == "mintx_readext":
        names = [
            "mintx_readext.fa",
            "mintx_readext.report.tsv",
            "mintx_readext.extension.report.tsv",
            "mintx_readext.raw.fa",
            "mintx_readext.raw_component_paths.fa",
            "mintx_readext.raw_mintx.report.tsv",
            "mintx_readext-buckets",
        ]
        return [outdir / name for name in names]
    if tool == "rnaspades":
        return [outdir / "rnaspades"]
    if tool == "trinity":
        return [
            outdir / "trinity",
            *sorted(outdir.glob("trinity.Trinity.fasta*")),
            *sorted(outdir.glob("Trinity.fasta*")),
        ]
    if tool == "rnabloom":
        return [outdir / "rnabloom"]
    if tool == "translig":
        return [outdir / "translig"]
    return []


def collect_files(path: Path, files: set[Path]) -> None:
    if not path.exists():
        return
    if path.is_file():
        files.add(path.resolve())
        return
    if path.is_dir():
        for child in path.rglob("*"):
            if child.is_file():
                files.add(child.resolve())


def assembly_stats(path: Path) -> dict[str, str]:
    sequences: list[str] = []
    lengths: list[int] = []
    current_parts: list[str] = []
    gc_bases = 0
    acgt_bases = 0

    def finish_record() -> None:
        if not current_parts:
            return
        sequence = "".join(current_parts)
        sequences.append(sequence)
        lengths.append(len(sequence))
        current_parts.clear()

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish_record()
                continue
            seq = line.upper()
            current_parts.append(seq)
            gc_bases += seq.count("G") + seq.count("C")
            acgt_bases += seq.count("A") + seq.count("C") + seq.count("G") + seq.count("T")
    finish_record()

    total_bases = sum(lengths)
    n50, l50 = nx_lx(lengths, 0.5)
    n90, l90 = nx_lx(lengths, 0.9)
    mean_len = total_bases / len(lengths) if lengths else 0.0
    gc_fraction = gc_bases / acgt_bases if acgt_bases else 0.0
    stats = {
        "assembly_file_bytes": str(path.stat().st_size),
        "assembly_records": str(len(lengths)),
        "assembly_bases": str(total_bases),
        "assembly_n50": str(n50),
        "assembly_l50": str(l50),
        "assembly_n90": str(n90),
        "assembly_l90": str(l90),
        "assembly_max_len": str(max(lengths) if lengths else 0),
        "assembly_mean_len": format_number(mean_len),
        "assembly_gc_fraction": format_number(gc_fraction),
    }
    stats.update(assembly_redundancy_stats(sequences))
    return stats


def assembly_redundancy_stats(sequences: list[str]) -> dict[str, str]:
    counts = Counter(sequences)
    by_length: dict[int, list[str]] = {}
    for sequence in counts:
        by_length.setdefault(len(sequence), []).append(sequence)

    contained_sequences: set[str] = set()
    longer_sequences: list[str] = []
    seed_index: dict[str, list[int]] = {}
    seed_len = 24

    def add_longer_sequence(sequence: str) -> None:
        index = len(longer_sequences)
        longer_sequences.append(sequence)
        if len(sequence) < seed_len:
            return
        seen_seeds: set[str] = set()
        for offset in range(0, len(sequence) - seed_len + 1):
            seed = sequence[offset : offset + seed_len]
            if seed in seen_seeds:
                continue
            seed_index.setdefault(seed, []).append(index)
            seen_seeds.add(seed)

    def is_contained_in_longer(sequence: str) -> bool:
        if len(sequence) >= seed_len:
            candidates = seed_index.get(sequence[:seed_len], [])
            return any(sequence in longer_sequences[index] for index in candidates)
        return any(sequence in longer for longer in longer_sequences)

    for length in sorted(by_length, reverse=True):
        for sequence in by_length[length]:
            if is_contained_in_longer(sequence):
                contained_sequences.add(sequence)
        for sequence in by_length[length]:
            add_longer_sequence(sequence)

    exact_duplicate_records = sum(count - 1 for count in counts.values())
    exact_duplicate_bases = sum((count - 1) * len(sequence) for sequence, count in counts.items())
    contained_records = sum(counts[sequence] for sequence in contained_sequences)
    contained_bases = sum(counts[sequence] * len(sequence) for sequence in contained_sequences)
    nonredundant_records = sum(1 for sequence in counts if sequence not in contained_sequences)
    nonredundant_bases = sum(len(sequence) for sequence in counts if sequence not in contained_sequences)
    redundant_records = sum(
        counts[sequence] if sequence in contained_sequences else counts[sequence] - 1
        for sequence in counts
    )
    redundant_bases = sum(
        counts[sequence] * len(sequence)
        if sequence in contained_sequences
        else (counts[sequence] - 1) * len(sequence)
        for sequence in counts
    )
    total_records = len(sequences)
    total_bases = sum(len(sequence) for sequence in sequences)
    return {
        "assembly_unique_sequences": str(len(counts)),
        "assembly_exact_duplicate_records": str(exact_duplicate_records),
        "assembly_exact_duplicate_bases": str(exact_duplicate_bases),
        "assembly_contained_unique_sequences": str(len(contained_sequences)),
        "assembly_contained_records": str(contained_records),
        "assembly_contained_bases": str(contained_bases),
        "assembly_nonredundant_records": str(nonredundant_records),
        "assembly_nonredundant_bases": str(nonredundant_bases),
        "assembly_redundant_records": str(redundant_records),
        "assembly_redundant_bases": str(redundant_bases),
        "assembly_redundant_record_fraction": format_number(
            redundant_records / total_records if total_records else 0.0
        ),
        "assembly_redundant_base_fraction": format_number(redundant_bases / total_bases if total_bases else 0.0),
    }


def nx_lx(lengths: list[int], fraction: float) -> tuple[int, int]:
    if not lengths:
        return 0, 0
    target = sum(lengths) * fraction
    cumulative = 0
    for index, length in enumerate(sorted(lengths, reverse=True), start=1):
        cumulative += length
        if cumulative >= target:
            return length, index
    return 0, 0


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


def resolve_executable(value: str) -> str | None:
    path = Path(value)
    if path.exists():
        return str(path)
    return shutil.which(value)


def parse_tool_selection(value: str) -> set[str]:
    known = {
        "mintx",
        "mintx_unitigs",
        "mintx_isoform_clean",
        "mintx_precise",
        "mintx_swissprot_diamond",
        "mintx_swissprot_diamond_bowtie2",
        "mintx_swissprot_diamond_internal",
        "mintx_swissprot_sketch",
        "mintx_swissprot_sketch_bowtie2",
        "mintx_swissprot_sketch_internal",
        "mintx_remap_bowtie2",
        "mintx_remap_internal",
        "mintx_adaptive",
        "mintx_multik",
        "mintx_multimin",
        "mintx_readext",
        "rnaspades",
        "trinity",
        "rnabloom",
        "translig",
    }
    selected = {part.strip().lower() for part in value.split(",") if part.strip()}
    unknown = selected - known
    if unknown:
        raise SystemExit(f"unknown --tools entries: {', '.join(sorted(unknown))}")
    if not selected:
        raise SystemExit("--tools must select at least one tool")
    return selected


def find_assembly_output(tool: str, outdir: Path, args: argparse.Namespace) -> Path | None:
    if tool in MINTX_DIRECT_TOOLS:
        stem = tool
        candidates = [
            outdir / f"{stem}.component_paths.fa",
            outdir / f"{stem}.paths.fa",
            outdir / f"{stem}.fa",
        ]
        return first_existing(candidates)
    if tool == "mintx_adaptive":
        candidates = [
            outdir / "mintx_adaptive.component_paths.fa",
            outdir / "mintx_adaptive.paths.fa",
            outdir / "mintx_adaptive.fa",
        ]
        return first_existing(candidates)
    if tool == "mintx_multimin":
        return first_existing([outdir / "mintx_multimin.fa"])
    if tool == "mintx_multik":
        return first_existing([outdir / "mintx_multik.fa"])
    if tool == "mintx_readext":
        return first_existing([outdir / "mintx_readext.fa"])
    if tool == "rnaspades":
        tool_dir = outdir / "rnaspades"
        candidates = [
            tool_dir / "transcripts.fasta",
            tool_dir / "hard_filtered_transcripts.fasta",
        ]
        return first_existing(candidates) or largest_fasta_under(tool_dir)
    if tool == "trinity":
        tool_dir = outdir / "trinity"
        candidates = [
            outdir / "trinity.Trinity.fasta",
            outdir / "Trinity.fasta",
            tool_dir / "Trinity.fasta",
            tool_dir / "trinity_out_dir" / "Trinity.fasta",
        ]
        return first_existing(candidates) or largest_fasta_under(tool_dir)
    if tool == "rnabloom":
        tool_dir = outdir / "rnabloom"
        candidates = [
            tool_dir / "transcripts.fa",
            tool_dir / "transcripts.fasta",
            tool_dir / "assembly.fa",
            tool_dir / "assembly.fasta",
        ]
        return first_existing(candidates) or largest_fasta_under(tool_dir)
    if tool == "translig":
        tool_dir = outdir / "translig"
        candidates = [
            tool_dir / "transcripts.fa",
            tool_dir / "transcripts.fasta",
            tool_dir / "TransLiG.fa",
            tool_dir / "TransLiG.fasta",
        ]
        return first_existing(candidates) or largest_fasta_under(tool_dir)
    return None


def first_existing(paths: list[Path]) -> Path | None:
    for path in paths:
        if path.exists() and path.stat().st_size > 0:
            return path
    return None


def largest_fasta_under(path: Path) -> Path | None:
    if not path.exists():
        return None
    suffixes = {".fa", ".fasta", ".fna"}
    candidates = [
        candidate
        for candidate in path.rglob("*")
        if candidate.is_file() and candidate.suffix.lower() in suffixes and candidate.stat().st_size > 0
    ]
    if not candidates:
        return None
    candidates.sort(key=lambda candidate: (candidate.stat().st_size, str(candidate)), reverse=True)
    return candidates[0]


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


def probe_version(exe: str | None, cmd: list[str]) -> dict[str, str]:
    if not exe:
        return {"status": "missing", "version": ""}
    try:
        proc = subprocess.run(
            cmd,
            env=tool_env(),
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=15,
        )
    except FileNotFoundError:
        return {"status": "missing", "version": ""}
    except subprocess.TimeoutExpired as exc:
        text = exc.stdout or ""
        return {"status": "timeout", "version": normalize_version_text(text)}
    except OSError as exc:
        return {"status": "failed", "version": str(exc)}
    status = "ok" if proc.returncode == 0 else f"failed:{proc.returncode}"
    return {"status": status, "version": normalize_version_text(proc.stdout)}


def normalize_version_text(text: str | bytes | None) -> str:
    if isinstance(text, bytes):
        text = text.decode(errors="replace")
    words = (text or "").replace("\t", " ").split()
    return " ".join(words)[:500]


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
        proc = subprocess.run(
            timed_cmd,
            env=tool_env(),
            stdout=handle,
            stderr=subprocess.STDOUT,
            text=True,
        )
    seconds = time.perf_counter() - start
    return RunResult(seconds, proc.returncode, parse_peak_rss_bytes(log))


def tool_env() -> dict[str, str]:
    env = os.environ.copy()
    env["PYTHONNOUSERSITE"] = "1"
    env.pop("PYTHONPATH", None)
    env.pop("PYTHONHOME", None)
    conda_prefix = env.get("CONDA_PREFIX")
    if conda_prefix:
        conda_bin = str(Path(conda_prefix) / "bin")
        path_parts = [part for part in env.get("PATH", "").split(os.pathsep) if part]
        env["PATH"] = os.pathsep.join([conda_bin] + [part for part in path_parts if part != conda_bin])
    return env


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


if __name__ == "__main__":
    raise SystemExit(main())
