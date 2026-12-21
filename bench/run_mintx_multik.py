#!/usr/bin/env python3
"""Run MinTx at several k values and retain cross-k-consensus transcripts.

The merger is deliberately truth-free.  A sequence is retained when the same
sequence, or an exact containment-relative sequence, is reconstructed by at
least ``--consensus-min-k`` independent k runs.  Optional paired-read phasing
can then reject long candidates with insufficient fragment continuity.  The
default evidence-path-cover compaction builds exact-containment families and
emits one representative path per family.  It uses accumulated cross-k support
to reject weak extensions, then prefers the shortest equally supported path
within a bounded terminal-uncertainty window.  This avoids redundant
suffix/prefix ladders without consulting a reference transcriptome.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import math
import re
import subprocess
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")


@dataclass
class SequenceEvidence:
    sequence: str
    name: str
    source_header: str = ""
    direct_k: set[int] = field(default_factory=set)
    related_k: set[int] = field(default_factory=set)
    phase_boundaries: int = 0
    phase_covered: int = 0
    phase_pairs: int = 0
    output_selected: bool = False

    @property
    def consensus_support(self) -> int:
        return len(self.related_k)

    @property
    def phase_fraction(self) -> float:
        if self.phase_boundaries == 0:
            return 1.0
        return self.phase_covered / self.phase_boundaries


def main() -> int:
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
    parser.add_argument("--k-values", default="19,21,25,31")
    parser.add_argument("-m", "--min-count", type=int, default=4)
    parser.add_argument("--min-len", type=int, default=200)
    parser.add_argument("--counter", choices=["memory", "bucket"], default="bucket")
    parser.add_argument("--buckets", type=int, default=256)
    parser.add_argument("--unitig-provider", choices=["native", "ggcat"], default="native")
    parser.add_argument("--ggcat-bin", default="ggcat")
    parser.add_argument("--ggcat-memory-gb", type=float, default=1.0)
    parser.add_argument("--ggcat-threads", type=int, default=1)
    parser.add_argument("--component-preset", default="default")
    parser.add_argument(
        "--assembler-arg",
        action="append",
        default=[],
        help=(
            "extra argument forwarded to every mintx assemble invocation; "
            "repeat as needed and use --assembler-arg=--flag for leading dashes"
        ),
    )
    parser.add_argument("--consensus-min-k", type=int, default=2)
    parser.add_argument(
        "--compaction",
        choices=[
            "evidence-path-cover",
            "evidence-residual-cover",
            "internal-isoform-cover",
            "evidence-read-rescue-cover",
            "maximal",
            "containment-tree",
            "none",
        ],
        default="evidence-read-rescue-cover",
        help=(
            "truth-free compaction applied after consensus and phase filtering; "
            "evidence-read-rescue-cover is the high-recall compact default"
        ),
    )
    parser.add_argument(
        "--compaction-min-parent-ratio",
        type=float,
        default=0.925,
        help=(
            "retain a containment-tree child only when child length divided by "
            "its shortest exact parent length reaches this threshold"
        ),
    )
    parser.add_argument(
        "--path-cover-max-terminal-trim",
        type=int,
        default=20,
        help=(
            "maximum length difference from a maximal containment-family root "
            "when choosing its cross-k-supported representative"
        ),
    )
    parser.add_argument(
        "--residual-path-max-terminal-trim",
        type=int,
        default=75,
        help=(
            "maximum length difference from a containment-family root for the "
            "optional residual path"
        ),
    )
    parser.add_argument(
        "--residual-path-max-support-gap",
        type=int,
        default=1,
        help=(
            "maximum cross-k support deficit allowed for an optional residual "
            "path relative to the primary path"
        ),
    )
    parser.add_argument(
        "--internal-isoform-min-len",
        type=int,
        default=550,
        help=(
            "minimum length of an internally contained, independently "
            "reconstructed path rescued by internal-isoform-cover"
        ),
    )
    parser.add_argument(
        "--internal-isoform-min-terminal-trim",
        type=int,
        default=100,
        help=(
            "minimum number of parent bases required on both sides of an "
            "internal-isoform-cover residual"
        ),
    )
    parser.add_argument(
        "--read-rescue-min-len",
        type=int,
        default=550,
        help="minimum length of a single-k path considered for read rescue",
    )
    parser.add_argument(
        "--read-rescue-marker-k",
        type=int,
        default=25,
        help="canonical k-mer size used for read-rescue equivalence classes",
    )
    parser.add_argument(
        "--read-rescue-bic-multiplier",
        type=float,
        default=0.1,
        help="multiplier applied to the local 0.5*log(fragment count) BIC penalty",
    )
    parser.add_argument(
        "--read-rescue-island-max-novel-kmers",
        type=int,
        default=25,
        help=(
            "reject single-k paths whose novel-marker count is between marker-k "
            "and this inclusive ceiling; 25 is maximum-recall, 100 is balanced"
        ),
    )
    parser.add_argument(
        "--read-rescue-residual-max-terminal-trim",
        type=int,
        default=50,
        help="terminal-trim bound for the final joint read-rescue path cover",
    )
    parser.add_argument(
        "--read-rescue-output-profile",
        choices=["standard", "compact", "max-recall", "uncompressed"],
        default="standard",
        help=(
            "post-rescue near-overlap compaction: standard is the "
            "cardinality-oriented default, compact is the higher-recall "
            "balanced option, and max-recall preserves the most panel recall"
        ),
    )
    parser.add_argument(
        "--read-rescue-min-phase-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum paired-read phase coverage for a single-k read-rescue "
            "candidate before it can enter the joint path cover; zero disables"
        ),
    )
    parser.add_argument(
        "--component-rescue-min-phase-fraction",
        type=float,
        default=0.5,
        help=(
            "minimum paired-read phase coverage for component-spanning "
            "evidence-rescue candidates before multi-k consensus; the paired "
            "default is 0.5 and zero disables"
        ),
    )
    parser.add_argument(
        "--input-fasta",
        action="append",
        default=[],
        metavar="K=PATH",
        help="reuse a completed k-specific FASTA; may be repeated",
    )
    parser.add_argument(
        "--phase-min-fraction",
        type=float,
        default=0.0,
        help="minimum fraction of internal phase boundaries spanned by read pairs",
    )
    parser.add_argument("--phase-marker-k", type=int, default=19)
    parser.add_argument("--phase-marker-step", type=int, default=8)
    parser.add_argument("--phase-boundary-step", type=int, default=50)
    parser.add_argument("--phase-min-span", type=int, default=80)
    parser.add_argument("--phase-max-span", type=int, default=700)
    parser.add_argument("--phase-max-marker-fanout", type=int, default=128)
    parser.add_argument(
        "--cross-k-stitch-min-overlap",
        type=int,
        default=0,
        help=(
            "minimum exact suffix-prefix overlap for reciprocal-best cross-k "
            "fragment stitching; zero disables"
        ),
    )
    parser.add_argument(
        "--cross-k-stitch-min-phase-fraction",
        type=float,
        default=0.5,
        help="minimum paired-read phase coverage for cross-k stitched paths",
    )
    parser.add_argument("--cross-k-stitch-max-rounds", type=int, default=4)
    parser.add_argument("--cross-k-stitch-max-prefix-fanout", type=int, default=64)
    args = parser.parse_args()

    k_values = parse_positive_ints(args.k_values, "--k-values")
    if args.consensus_min_k < 1 or args.consensus_min_k > len(k_values):
        raise SystemExit("--consensus-min-k must be between 1 and the number of k values")
    if not 0.0 <= args.phase_min_fraction <= 1.0:
        raise SystemExit("--phase-min-fraction must be between 0 and 1")
    if not 0.0 <= args.compaction_min_parent_ratio <= 1.0:
        raise SystemExit("--compaction-min-parent-ratio must be between 0 and 1")
    if args.path_cover_max_terminal_trim < 0:
        raise SystemExit("--path-cover-max-terminal-trim must be non-negative")
    if args.residual_path_max_terminal_trim < 0:
        raise SystemExit("--residual-path-max-terminal-trim must be non-negative")
    if args.residual_path_max_support_gap < 0:
        raise SystemExit("--residual-path-max-support-gap must be non-negative")
    if args.internal_isoform_min_len < 1:
        raise SystemExit("--internal-isoform-min-len must be positive")
    if args.internal_isoform_min_terminal_trim < 1:
        raise SystemExit("--internal-isoform-min-terminal-trim must be positive")
    if args.read_rescue_min_len < 1:
        raise SystemExit("--read-rescue-min-len must be positive")
    if args.read_rescue_marker_k < 1 or args.read_rescue_marker_k > 31:
        raise SystemExit("--read-rescue-marker-k must be between 1 and 31")
    if args.read_rescue_bic_multiplier < 0.0:
        raise SystemExit("--read-rescue-bic-multiplier must be non-negative")
    if args.read_rescue_island_max_novel_kmers < args.read_rescue_marker_k:
        raise SystemExit(
            "--read-rescue-island-max-novel-kmers must be at least marker-k"
        )
    if args.read_rescue_residual_max_terminal_trim < 0:
        raise SystemExit(
            "--read-rescue-residual-max-terminal-trim must be non-negative"
        )
    if not 0.0 <= args.read_rescue_min_phase_fraction <= 1.0:
        raise SystemExit(
            "--read-rescue-min-phase-fraction must be between 0 and 1"
        )
    if not 0.0 <= args.component_rescue_min_phase_fraction <= 1.0:
        raise SystemExit(
            "--component-rescue-min-phase-fraction must be between 0 and 1"
        )
    if args.cross_k_stitch_min_overlap < 0:
        raise SystemExit("--cross-k-stitch-min-overlap must be non-negative")
    if not 0.0 <= args.cross_k_stitch_min_phase_fraction <= 1.0:
        raise SystemExit(
            "--cross-k-stitch-min-phase-fraction must be between 0 and 1"
        )
    if args.cross_k_stitch_max_rounds < 1:
        raise SystemExit("--cross-k-stitch-max-rounds must be positive")
    if args.cross_k_stitch_max_prefix_fanout < 1:
        raise SystemExit("--cross-k-stitch-max-prefix-fanout must be positive")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    reused = parse_input_fastas(args.input_fasta)
    unexpected = sorted(set(reused) - set(k_values))
    if unexpected:
        raise SystemExit(f"--input-fasta has k values absent from --k-values: {unexpected}")

    run_rows: list[dict[str, str]] = []
    fastas: dict[int, Path] = {}
    for k in k_values:
        if k in reused:
            fastas[k] = reused[k]
            run_rows.append(run_row(k, reused[k], 0, 0.0, "reused", ""))
            continue
        row = run_mintx(args, outdir, k)
        run_rows.append(row)
        if row["returncode"] != "0":
            write_rows(outdir / "mintx_multik.runs.tsv", run_rows)
            return int(row["returncode"])
        fastas[k] = Path(row["fasta"])

    evidence, merge_counts = collect_cross_k_consensus(fastas)
    component_rescues = [
        item
        for item in evidence
        if "component_spanning_evidence_rescue=1" in item.source_header
        and (
            item.consensus_support >= args.consensus_min_k
            or (
                item.consensus_support == 1
                and len(item.sequence) >= args.read_rescue_min_len
            )
        )
    ]
    merge_counts["component_rescue_phase_candidates"] = len(component_rescues)
    if args.component_rescue_min_phase_fraction > 0.0:
        if args.right:
            assign_pair_phase_evidence(
                component_rescues,
                Path(args.left),
                Path(args.right),
                marker_k=args.phase_marker_k,
                marker_step=args.phase_marker_step,
                boundary_step=args.phase_boundary_step,
                min_span=args.phase_min_span,
                max_span=args.phase_max_span,
                max_marker_fanout=args.phase_max_marker_fanout,
            )
            rejected_component_rescues = {
                id(item)
                for item in component_rescues
                if item.phase_fraction < args.component_rescue_min_phase_fraction
            }
        else:
            rejected_component_rescues = {id(item) for item in component_rescues}
        evidence = [
            item for item in evidence if id(item) not in rejected_component_rescues
        ]
        merge_counts["post_component_phase_containment_relations"] = (
            recompute_containment_evidence(evidence)
        )
        merge_counts["component_rescue_phase_filtered"] = len(
            rejected_component_rescues
        )
    else:
        merge_counts["component_rescue_phase_filtered"] = 0
    consensus = [
        item for item in evidence if item.consensus_support >= args.consensus_min_k
    ]
    pre_phase_records = len(consensus)
    if args.phase_min_fraction > 0.0:
        assign_pair_phase_evidence(
            consensus,
            Path(args.left),
            Path(args.right) if args.right else None,
            marker_k=args.phase_marker_k,
            marker_step=args.phase_marker_step,
            boundary_step=args.phase_boundary_step,
            min_span=args.phase_min_span,
            max_span=args.phase_max_span,
            max_marker_fanout=args.phase_max_marker_fanout,
        )
        consensus = [
            item for item in consensus if item.phase_fraction >= args.phase_min_fraction
        ]
    post_phase_records = len(consensus)
    merge_counts["cross_k_stitch_input_records"] = len(consensus)
    merge_counts["cross_k_stitch_candidates"] = 0
    merge_counts["cross_k_stitch_phase_filtered"] = 0
    merge_counts["cross_k_stitch_selected"] = 0
    if args.cross_k_stitch_min_overlap > 0:
        stitched = reciprocal_best_overlap_stitches(
            consensus,
            min_overlap=args.cross_k_stitch_min_overlap,
            max_rounds=args.cross_k_stitch_max_rounds,
            max_prefix_fanout=args.cross_k_stitch_max_prefix_fanout,
        )
        merge_counts["cross_k_stitch_candidates"] = len(stitched)
        if args.cross_k_stitch_min_phase_fraction > 0.0:
            assign_pair_phase_evidence(
                stitched,
                Path(args.left),
                Path(args.right) if args.right else None,
                marker_k=args.phase_marker_k,
                marker_step=args.phase_marker_step,
                boundary_step=args.phase_boundary_step,
                min_span=args.phase_min_span,
                max_span=args.phase_max_span,
                max_marker_fanout=args.phase_max_marker_fanout,
            )
            before = len(stitched)
            stitched = [
                item
                for item in stitched
                if item.phase_fraction >= args.cross_k_stitch_min_phase_fraction
            ]
            merge_counts["cross_k_stitch_phase_filtered"] = before - len(stitched)
        consensus.extend(stitched)
        recompute_containment_evidence(consensus)
        merge_counts["cross_k_stitch_selected"] = len(stitched)
    read_rescue_counts: dict[str, int | float] = {}
    compaction_input_records = len(consensus)
    if args.compaction == "evidence-path-cover":
        consensus = compact_evidence_path_cover(
            consensus,
            max_terminal_trim=args.path_cover_max_terminal_trim,
        )
    elif args.compaction == "evidence-residual-cover":
        consensus = compact_evidence_residual_cover(
            consensus,
            primary_max_terminal_trim=args.path_cover_max_terminal_trim,
            residual_max_terminal_trim=args.residual_path_max_terminal_trim,
            residual_max_support_gap=args.residual_path_max_support_gap,
        )
    elif args.compaction == "internal-isoform-cover":
        consensus = compact_internal_isoform_cover(
            consensus,
            primary_max_terminal_trim=args.path_cover_max_terminal_trim,
            min_isoform_len=args.internal_isoform_min_len,
            min_terminal_trim=args.internal_isoform_min_terminal_trim,
            max_support_gap=args.residual_path_max_support_gap,
        )
    elif args.compaction == "evidence-read-rescue-cover":
        consensus, read_rescue_counts = compact_evidence_read_rescue_cover(
            consensus,
            evidence,
            Path(args.left),
            Path(args.right) if args.right else None,
            base_primary_max_terminal_trim=args.path_cover_max_terminal_trim,
            base_residual_max_terminal_trim=args.residual_path_max_terminal_trim,
            final_residual_max_terminal_trim=(
                args.read_rescue_residual_max_terminal_trim
            ),
            residual_max_support_gap=args.residual_path_max_support_gap,
            min_len=args.read_rescue_min_len,
            marker_k=args.read_rescue_marker_k,
            bic_multiplier=args.read_rescue_bic_multiplier,
            island_max_novel_kmers=args.read_rescue_island_max_novel_kmers,
            output_profile=args.read_rescue_output_profile,
            rescue_min_phase_fraction=args.read_rescue_min_phase_fraction,
            phase_marker_k=args.phase_marker_k,
            phase_marker_step=args.phase_marker_step,
            phase_boundary_step=args.phase_boundary_step,
            phase_min_span=args.phase_min_span,
            phase_max_span=args.phase_max_span,
            phase_max_marker_fanout=args.phase_max_marker_fanout,
        )
        compaction_input_records = int(read_rescue_counts["joint_candidates"])
    elif args.compaction == "maximal":
        consensus = compact_maximal_exact(consensus)
    elif args.compaction == "containment-tree":
        consensus = compact_containment_tree(
            consensus,
            min_parent_ratio=args.compaction_min_parent_ratio,
        )
    for item in consensus:
        item.output_selected = True

    output = outdir / "mintx_multik.fa"
    write_fasta(output, consensus)
    write_rows(outdir / "mintx_multik.runs.tsv", run_rows)
    write_evidence(outdir / "mintx_multik.evidence.tsv", evidence)
    write_report(
        outdir / "mintx_multik.report.tsv",
        args,
        k_values,
        merge_counts,
        pre_phase_records,
        post_phase_records,
        compaction_input_records,
        consensus,
        read_rescue_counts,
    )
    print(output)
    return 0


def parse_positive_ints(value: str, option: str) -> list[int]:
    try:
        values = [int(part.strip()) for part in value.split(",") if part.strip()]
    except ValueError as error:
        raise SystemExit(f"{option} must be a comma-separated integer list") from error
    values = sorted(dict.fromkeys(values))
    if not values or any(value < 1 for value in values):
        raise SystemExit(f"{option} must contain positive integers")
    return values


def parse_input_fastas(values: list[str]) -> dict[int, Path]:
    parsed: dict[int, Path] = {}
    for value in values:
        if "=" not in value:
            raise SystemExit("--input-fasta must use K=PATH")
        k_text, path_text = value.split("=", 1)
        try:
            k = int(k_text)
        except ValueError as error:
            raise SystemExit(f"invalid --input-fasta k: {k_text}") from error
        path = Path(path_text)
        if not path.is_file():
            raise SystemExit(f"--input-fasta does not exist: {path}")
        if k in parsed:
            raise SystemExit(f"duplicate --input-fasta k: {k}")
        parsed[k] = path
    return parsed


def run_mintx(args: argparse.Namespace, outdir: Path, k: int) -> dict[str, str]:
    run_dir = outdir / f"k{k}"
    run_dir.mkdir(parents=True, exist_ok=True)
    fasta = run_dir / "mintx.fa"
    report = run_dir / "mintx.report.tsv"
    command = [
        args.mintx_bin,
        "assemble",
        "--engine", "legacy",
        "-1",
        args.left,
        *(["-2", args.right, "--check-pair-ids"] if args.right else []),
        "-k",
        str(k),
        "--keep-requested-k",
        "-m",
        str(args.min_count),
        "-l",
        str(args.min_len),
        "--counter",
        args.counter,
        "--buckets",
        str(args.buckets),
        "--work-dir",
        str(run_dir / "buckets"),
        "--unitig-provider",
        args.unitig_provider,
        "--ggcat-bin",
        args.ggcat_bin,
        "--ggcat-memory-gb",
        str(args.ggcat_memory_gb),
        "--ggcat-threads",
        str(args.ggcat_threads),
        "--component-preset",
        args.component_preset,
        "--primary-output-mode",
        "continuous-full",
        "-o",
        str(fasta),
        "--report",
        str(report),
    ]
    if args.revcomp_left:
        command.append("--revcomp-left")
    if args.revcomp_right:
        command.append("--revcomp-right")
    rescue_flags = {
        "--continuous-full-evidence-rescue",
        "--no-continuous-full-evidence-rescue",
    }
    if args.right and rescue_flags.isdisjoint(args.assembler_arg):
        command.append("--continuous-full-evidence-rescue")
    command.extend(args.assembler_arg)
    started = time.perf_counter()
    process = subprocess.run(command, text=True)
    seconds = time.perf_counter() - started
    return run_row(k, fasta, process.returncode, seconds, "assembled", " ".join(command))


def run_row(
    k: int, fasta: Path, returncode: int, seconds: float, status: str, command: str
) -> dict[str, str]:
    return {
        "k": str(k),
        "returncode": str(returncode),
        "seconds": f"{seconds:.6f}",
        "status": status,
        "fasta": str(fasta),
        "command": command,
    }


def collect_cross_k_consensus(
    fastas: dict[int, Path],
) -> tuple[list[SequenceEvidence], dict[str, int]]:
    by_sequence: dict[str, SequenceEvidence] = {}
    input_records = 0
    for k, path in sorted(fastas.items()):
        for name, header, sequence in read_fasta_records(path):
            input_records += 1
            if sequence not in by_sequence:
                by_sequence[sequence] = SequenceEvidence(
                    sequence=sequence,
                    name=f"k{k}|{name}",
                    source_header=header,
                )
            by_sequence[sequence].direct_k.add(k)

    evidence = list(by_sequence.values())
    containment_relations = recompute_containment_evidence(evidence)
    return sorted(evidence, key=lambda item: (-len(item.sequence), item.sequence)), {
        "input_records": input_records,
        "unique_sequences": len(evidence),
        "exact_duplicate_records": input_records - len(evidence),
        "containment_relations": containment_relations,
    }


def recompute_containment_evidence(evidence: list[SequenceEvidence]) -> int:
    """Rebuild related-k support after candidates have been rejected.

    A removed component-rescue candidate must not leave its direct-k signature
    behind on a contained candidate as ghost consensus evidence.
    """
    for item in evidence:
        item.related_k.clear()
        item.related_k.update(item.direct_k)
    ordered = sorted(evidence, key=lambda item: (-len(item.sequence), item.sequence))
    containment_relations = 0
    # Index a fixed prefix of every candidate, then verify full exact
    # containment. This remains deterministic and false-positive-free without
    # a quadratic all-pairs scan.
    marker_len = min(31, min(len(item.sequence) for item in ordered)) if ordered else 0
    prefix_postings: dict[str, list[int]] = collections.defaultdict(list)
    for index, item in enumerate(ordered):
        prefix_postings[item.sequence[:marker_len]].append(index)
    for index, longer in enumerate(ordered):
        seen_shorter_indexes: set[int] = set()
        for offset in range(len(longer.sequence) - marker_len + 1):
            marker = longer.sequence[offset : offset + marker_len]
            for shorter_index in prefix_postings.get(marker, ()):
                if shorter_index <= index or shorter_index in seen_shorter_indexes:
                    continue
                shorter = ordered[shorter_index]
                if len(shorter.sequence) == len(longer.sequence):
                    continue
                if shorter.sequence not in longer.sequence:
                    continue
                seen_shorter_indexes.add(shorter_index)
                containment_relations += 1
                longer.related_k.update(shorter.direct_k)
                shorter.related_k.update(longer.direct_k)
    return containment_relations


def compact_containment_tree(
    candidates: list[SequenceEvidence], *, min_parent_ratio: float
) -> list[SequenceEvidence]:
    """Remove deep exact-containment ladders while preserving boundary variants.

    Each candidate is linked to its shortest strictly longer exact container.
    Maximal candidates are always retained.  A child is retained only when its
    length is sufficiently close to a retained parent, and traversal stops
    below a rejected edge.  The policy uses assembly sequences alone and is
    deterministic.
    """
    if not candidates:
        return []
    ordered = sorted(candidates, key=lambda item: (-len(item.sequence), item.sequence))
    marker_len = min(31, min(len(item.sequence) for item in ordered))
    prefix_postings: dict[str, list[int]] = collections.defaultdict(list)
    for index, item in enumerate(ordered):
        prefix_postings[item.sequence[:marker_len]].append(index)

    parents: list[int | None] = [None] * len(ordered)
    for parent_index, longer in enumerate(ordered):
        seen_children: set[int] = set()
        for offset in range(len(longer.sequence) - marker_len + 1):
            marker = longer.sequence[offset : offset + marker_len]
            for child_index in prefix_postings.get(marker, ()):
                if child_index <= parent_index or child_index in seen_children:
                    continue
                shorter = ordered[child_index]
                if len(shorter.sequence) == len(longer.sequence):
                    continue
                if shorter.sequence not in longer.sequence:
                    continue
                seen_children.add(child_index)
                previous = parents[child_index]
                if previous is None or len(longer.sequence) < len(ordered[previous].sequence):
                    parents[child_index] = parent_index

    children: dict[int, list[int]] = collections.defaultdict(list)
    retained: set[int] = set()
    queue: list[int] = []
    for child_index, parent_index in enumerate(parents):
        if parent_index is None:
            retained.add(child_index)
            queue.append(child_index)
        else:
            children[parent_index].append(child_index)
    while queue:
        parent_index = queue.pop()
        parent_length = len(ordered[parent_index].sequence)
        for child_index in children.get(parent_index, ()):
            child = ordered[child_index]
            if len(child.sequence) / parent_length < min_parent_ratio:
                continue
            retained.add(child_index)
            queue.append(child_index)
    return [item for index, item in enumerate(ordered) if index in retained]


def compact_maximal_exact(
    candidates: list[SequenceEvidence],
) -> list[SequenceEvidence]:
    """Keep only sequences not exactly contained in a longer candidate."""
    return compact_containment_tree(candidates, min_parent_ratio=1.0)


def reciprocal_best_overlap_stitches(
    records: list[SequenceEvidence],
    *,
    min_overlap: int,
    max_rounds: int,
    max_prefix_fanout: int,
) -> list[SequenceEvidence]:
    """Build bounded cross-k chains from unambiguous exact overlaps.

    Every accepted edge must be the unique longest suffix-prefix overlap for
    its left record and the unique longest incoming overlap for its right
    record. Both records must contribute sequence outside the overlap and the
    combined provenance must contain at least two k values. The caller applies
    paired-read phase validation before any stitched path reaches compaction.
    """
    if len(records) < 2 or min_overlap < 1:
        return []
    seed_k = min(31, min_overlap)
    min_added_bases = max(1, min(25, min_overlap // 4))
    current = list(records)
    generated: list[SequenceEvidence] = []
    seen_sequences = {item.sequence for item in records}
    serial = 0
    for round_index in range(1, max_rounds + 1):
        prefix_postings: dict[str, list[int]] = collections.defaultdict(list)
        for index, item in enumerate(current):
            if len(item.sequence) >= seed_k:
                prefix_postings[item.sequence[:seed_k]].append(index)
        prefix_postings = {
            seed: indexes
            for seed, indexes in prefix_postings.items()
            if len(indexes) <= max_prefix_fanout
        }

        proposals: list[tuple[int, int, int]] = []
        for left_index, left in enumerate(current):
            sequence = left.sequence
            if len(sequence) < min_overlap + min_added_bases:
                continue
            matches: dict[int, int] = {}
            last_start = len(sequence) - min_overlap
            for start in range(min_added_bases, last_start + 1):
                seed = sequence[start : start + seed_k]
                for right_index in prefix_postings.get(seed, ()):
                    if right_index == left_index:
                        continue
                    right = current[right_index]
                    overlap = len(sequence) - start
                    if (
                        overlap > len(right.sequence) - min_added_bases
                        or len(left.direct_k | right.direct_k) < 2
                        or sequence[start:] != right.sequence[:overlap]
                    ):
                        continue
                    matches[right_index] = max(matches.get(right_index, 0), overlap)
            proposals.extend(
                (left_index, right_index, overlap)
                for right_index, overlap in matches.items()
            )
        if not proposals:
            break

        best_out: dict[int, tuple[int, int] | None] = {}
        best_in: dict[int, tuple[int, int] | None] = {}
        for left, right, overlap in proposals:
            previous = best_out.get(left)
            if previous is None and left in best_out:
                pass
            elif previous is None or overlap > previous[1]:
                best_out[left] = (right, overlap)
            elif overlap == previous[1] and right != previous[0]:
                best_out[left] = None

            previous = best_in.get(right)
            if previous is None and right in best_in:
                pass
            elif previous is None or overlap > previous[1]:
                best_in[right] = (left, overlap)
            elif overlap == previous[1] and left != previous[0]:
                best_in[right] = None

        outgoing: dict[int, tuple[int, int]] = {}
        incoming: dict[int, int] = {}
        for left, selected in best_out.items():
            if selected is None:
                continue
            right, overlap = selected
            if best_in.get(right) == (left, overlap):
                outgoing[left] = (right, overlap)
                incoming[right] = left
        if not outgoing:
            break

        consumed: set[int] = set()
        next_round: list[SequenceEvidence] = []
        for start in sorted(outgoing):
            if start in incoming or start in consumed:
                continue
            path = [start]
            overlaps: list[int] = []
            cursor = start
            while cursor in outgoing:
                right, overlap = outgoing[cursor]
                if right in path or right in consumed:
                    break
                overlaps.append(overlap)
                path.append(right)
                cursor = right
            if len(path) < 2:
                continue
            consumed.update(path)
            merged_sequence = current[path[0]].sequence
            direct_k: set[int] = set()
            related_k: set[int] = set()
            for item_index in path:
                direct_k.update(current[item_index].direct_k)
                related_k.update(current[item_index].related_k)
            for item_index, overlap in zip(path[1:], overlaps):
                merged_sequence += current[item_index].sequence[overlap:]
            if merged_sequence in seen_sequences:
                continue
            seen_sequences.add(merged_sequence)
            serial += 1
            stitched = SequenceEvidence(
                sequence=merged_sequence,
                name=f"cross_k_stitch_r{round_index}_{serial}",
                source_header=(
                    f"cross_k_overlap_stitch=1 stitch_round={round_index} "
                    f"stitch_records={len(path)} "
                    f"stitch_min_overlap={min(overlaps)}"
                ),
                direct_k=direct_k,
                related_k=related_k,
            )
            generated.append(stitched)
            next_round.append(stitched)
        next_round.extend(
            item for index, item in enumerate(current) if index not in consumed
        )
        if not consumed:
            break
        current = next_round
    return generated


def compact_evidence_path_cover(
    candidates: list[SequenceEvidence], *, max_terminal_trim: int
) -> list[SequenceEvidence]:
    """Emit one accumulated-evidence representative per containment family.

    Maximal sequences define exact-containment families.  Among family members
    no more than ``max_terminal_trim`` bases shorter than the root, accumulated
    cross-k support is preferred first and the shortest equally supported path
    second.  This is a sparse path cover over the truth-free multi-k evidence
    graph: output cardinality is identical to maximal compaction, while a weak
    terminal extension cannot displace a better-supported contained path.
    """
    if not candidates:
        return []
    ordered = sorted(candidates, key=lambda item: (-len(item.sequence), item.sequence))
    marker_len = min(31, min(len(item.sequence) for item in ordered))
    maximal: list[SequenceEvidence] = []
    postings: dict[str, set[int]] = collections.defaultdict(set)
    family: dict[int, list[SequenceEvidence]] = collections.defaultdict(list)
    for item in ordered:
        roots = [
            maximal[index]
            for index in postings.get(item.sequence[:marker_len], set())
            if item.sequence in maximal[index].sequence
        ]
        if roots:
            root = min(roots, key=lambda row: (len(row.sequence), row.sequence))
        else:
            root = item
            root_index = len(maximal)
            maximal.append(root)
            for offset in range(len(root.sequence) - marker_len + 1):
                postings[root.sequence[offset : offset + marker_len]].add(root_index)
        family[id(root)].append(item)

    output = []
    for root in maximal:
        eligible = [
            item
            for item in family[id(root)]
            if len(root.sequence) - len(item.sequence) <= max_terminal_trim
        ]
        output.append(
            max(
                eligible,
                key=lambda item: (
                    item.consensus_support,
                    -len(item.sequence),
                    item.sequence,
                ),
            )
        )
    return sorted(output, key=lambda item: (-len(item.sequence), item.sequence))


def compact_evidence_residual_cover(
    candidates: list[SequenceEvidence],
    *,
    primary_max_terminal_trim: int,
    residual_max_terminal_trim: int,
    residual_max_support_gap: int,
) -> list[SequenceEvidence]:
    """Emit a primary path plus at most one independent-k residual per family.

    The primary is identical to :func:`compact_evidence_path_cover`.  A second
    path is retained only when its direct-k signature differs, prioritizing k
    values absent from the primary, and its accumulated support is close to
    the primary.  This is a bounded two-flow decomposition: distinct evidence
    modes survive while exact-containment ladders remain compact.
    """
    if not candidates:
        return []
    ordered = sorted(candidates, key=lambda item: (-len(item.sequence), item.sequence))
    marker_len = min(31, min(len(item.sequence) for item in ordered))
    maximal: list[SequenceEvidence] = []
    postings: dict[str, set[int]] = collections.defaultdict(set)
    family: dict[int, list[SequenceEvidence]] = collections.defaultdict(list)
    for item in ordered:
        roots = [
            maximal[index]
            for index in postings.get(item.sequence[:marker_len], set())
            if item.sequence in maximal[index].sequence
        ]
        if roots:
            root = min(roots, key=lambda row: (len(row.sequence), row.sequence))
        else:
            root = item
            root_index = len(maximal)
            maximal.append(root)
            for offset in range(len(root.sequence) - marker_len + 1):
                postings[root.sequence[offset : offset + marker_len]].add(root_index)
        family[id(root)].append(item)

    output: set[int] = set()
    by_id = {id(item): item for item in candidates}
    for root in maximal:
        members = family[id(root)]
        primary_eligible = [
            item
            for item in members
            if len(root.sequence) - len(item.sequence) <= primary_max_terminal_trim
        ]
        primary = max(
            primary_eligible,
            key=lambda item: (
                item.consensus_support,
                -len(item.sequence),
                item.sequence,
            ),
        )
        output.add(id(primary))

        residual_eligible = [
            item
            for item in members
            if item is not primary
            and len(root.sequence) - len(item.sequence) <= residual_max_terminal_trim
        ]
        if not residual_eligible:
            continue
        residual = max(
            residual_eligible,
            key=lambda item: (
                len(item.direct_k - primary.direct_k),
                len(item.direct_k ^ primary.direct_k),
                item.consensus_support,
                len(item.sequence),
                item.sequence,
            ),
        )
        if (
            residual.direct_k != primary.direct_k
            and residual.consensus_support
            >= primary.consensus_support - residual_max_support_gap
        ):
            output.add(id(residual))
    return sorted(
        (by_id[item_id] for item_id in output),
        key=lambda item: (-len(item.sequence), item.sequence),
    )


def compact_internal_isoform_cover(
    candidates: list[SequenceEvidence],
    *,
    primary_max_terminal_trim: int,
    min_isoform_len: int,
    min_terminal_trim: int,
    max_support_gap: int,
) -> list[SequenceEvidence]:
    """Keep one strongly supported internal residual per containment family.

    Ordinary exact-containment ladders usually differ at one transcript end and
    are represented by the evidence path cover.  A path buried well inside a
    longer root is qualitatively different: in compact organellar loci and
    nested transcription units it can be a complete shorter transcript rather
    than an incomplete end.  Rescue is deliberately bounded to one path per
    family and requires an independent direct-k signature, near-primary
    accumulated support, and sequence on both sides in the root.
    """
    if not candidates:
        return []
    ordered = sorted(candidates, key=lambda item: (-len(item.sequence), item.sequence))
    marker_len = min(31, min(len(item.sequence) for item in ordered))
    maximal: list[SequenceEvidence] = []
    postings: dict[str, set[int]] = collections.defaultdict(set)
    family: dict[int, list[SequenceEvidence]] = collections.defaultdict(list)
    for item in ordered:
        roots = [
            maximal[index]
            for index in postings.get(item.sequence[:marker_len], set())
            if item.sequence in maximal[index].sequence
        ]
        if roots:
            root = min(roots, key=lambda row: (len(row.sequence), row.sequence))
        else:
            root = item
            root_index = len(maximal)
            maximal.append(root)
            for offset in range(len(root.sequence) - marker_len + 1):
                postings[root.sequence[offset : offset + marker_len]].add(root_index)
        family[id(root)].append(item)

    output: set[int] = set()
    by_id = {id(item): item for item in candidates}
    for root in maximal:
        members = family[id(root)]
        primary_eligible = [
            item
            for item in members
            if len(root.sequence) - len(item.sequence) <= primary_max_terminal_trim
        ]
        primary = max(
            primary_eligible,
            key=lambda item: (
                item.consensus_support,
                -len(item.sequence),
                item.sequence,
            ),
        )
        output.add(id(primary))

        residuals: list[tuple[int, int, SequenceEvidence]] = []
        for item in members:
            if item is primary or len(item.sequence) < min_isoform_len:
                continue
            if item.direct_k == primary.direct_k:
                continue
            if item.consensus_support < primary.consensus_support - max_support_gap:
                continue
            start = root.sequence.find(item.sequence)
            if start < min_terminal_trim:
                continue
            right_trim = len(root.sequence) - start - len(item.sequence)
            if right_trim < min_terminal_trim:
                continue
            residuals.append((min(start, right_trim), len(item.sequence), item))
        if residuals:
            residual = max(
                residuals,
                key=lambda row: (
                    row[2].consensus_support,
                    len(row[2].direct_k - primary.direct_k),
                    row[0],
                    row[1],
                    row[2].sequence,
                ),
            )[2]
            output.add(id(residual))
    return sorted(
        (by_id[item_id] for item_id in output),
        key=lambda item: (-len(item.sequence), item.sequence),
    )


READ_RESCUE_PATH_FLAGS = (
    "read_thread_path",
    "exact_overlap_path",
    "component_spanning_evidence_rescue",
    "component_spanning_proper_mate_selected",
)
DNA_BITS = {"A": 0, "C": 1, "G": 2, "T": 3}


def header_number(header: str, field: str) -> float:
    match = re.search(rf"\b{re.escape(field)}=([0-9.]+)", header)
    return float(match.group(1)) if match else 0.0


def is_read_rescue_path(candidate: SequenceEvidence) -> bool:
    return any(f"{flag}=1" in candidate.source_header for flag in READ_RESCUE_PATH_FLAGS)


def read_rescue_path_score(candidate: SequenceEvidence) -> float:
    header = candidate.source_header
    prefix = header_number(header, "terminal_prefix_min_support")
    suffix = header_number(header, "terminal_suffix_min_support")
    terminal = min(prefix, suffix) if prefix and suffix else 0.0
    return max(
        header_number(header, "path_min_thread_support"),
        header_number(header, "proper_mate_support"),
        header_number(header, "proper_mate_unique_support"),
        terminal,
    )


def canonical_kmer_codes(sequence: str, k: int) -> set[int]:
    """Return canonical 2-bit k-mers without allocating substring objects."""
    if len(sequence) < k:
        return set()
    mask = (1 << (2 * k)) - 1
    high_shift = 2 * (k - 1)
    forward = 0
    reverse = 0
    valid = 0
    result: set[int] = set()
    for base in sequence:
        code = DNA_BITS.get(base)
        if code is None:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << high_shift)
        valid += 1
        if valid >= k:
            result.add(min(forward, reverse))
    return result


def target_kmer_codes(sequence: str, targets: set[int], k: int) -> set[int]:
    if len(sequence) < k or not targets:
        return set()
    mask = (1 << (2 * k)) - 1
    high_shift = 2 * (k - 1)
    forward = 0
    reverse = 0
    valid = 0
    result: set[int] = set()
    for base in sequence:
        code = DNA_BITS.get(base)
        if code is None:
            forward = reverse = valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << high_shift)
        valid += 1
        if valid >= k:
            marker = min(forward, reverse)
            if marker in targets:
                result.add(marker)
    return result


def single_k_fractional_fragment_support(
    candidates: list[SequenceEvidence],
    base: list[SequenceEvidence],
    left: Path,
    right: Path | None,
    *,
    marker_k: int,
) -> tuple[list[int], list[float], int, int]:
    """Collapse read pairs into candidate equivalence classes.

    Markers shared with the supported multi-k base are ignored.  Each fragment
    contributes total weight one across every single-k candidate it marks,
    matching Salmon-style fractional equivalence-class evidence.
    """
    base_kmers: set[int] = set()
    for item in base:
        base_kmers.update(canonical_kmer_codes(item.sequence, marker_k))
    novel_counts: list[int] = []
    marker_candidates: dict[int, list[int]] = collections.defaultdict(list)
    for index, item in enumerate(candidates):
        markers = canonical_kmer_codes(item.sequence, marker_k) - base_kmers
        novel_counts.append(len(markers))
        for marker in markers:
            marker_candidates[marker].append(index)
    targets = set(marker_candidates)
    fractional_support = [0.0] * len(candidates)
    fragments = 0
    right_reads: Iterable[str]
    if right is None:
        right_reads = ("" for _ in iter(int, 1))
    else:
        right_reads = read_sequences(right)
    for left_sequence, right_sequence in zip(
        read_sequences(left), right_reads, strict=right is not None
    ):
        fragments += 1
        markers = target_kmer_codes(left_sequence, targets, marker_k)
        if right_sequence:
            markers.update(target_kmer_codes(right_sequence, targets, marker_k))
        supported_indexes: set[int] = set()
        for marker in markers:
            supported_indexes.update(marker_candidates[marker])
        if not supported_indexes:
            continue
        weight = 1.0 / len(supported_indexes)
        for index in supported_indexes:
            fractional_support[index] += weight
    return novel_counts, fractional_support, fragments, len(targets)


def compact_evidence_read_rescue_cover(
    supported: list[SequenceEvidence],
    all_evidence: list[SequenceEvidence],
    left: Path,
    right: Path | None,
    *,
    base_primary_max_terminal_trim: int,
    base_residual_max_terminal_trim: int,
    final_residual_max_terminal_trim: int,
    residual_max_support_gap: int,
    min_len: int,
    marker_k: int,
    bic_multiplier: float,
    island_max_novel_kmers: int,
    output_profile: str,
    rescue_min_phase_fraction: float = 0.0,
    phase_marker_k: int = 19,
    phase_marker_step: int = 8,
    phase_boundary_step: int = 50,
    phase_min_span: int = 80,
    phase_max_span: int = 700,
    phase_max_marker_fanout: int = 128,
) -> tuple[list[SequenceEvidence], dict[str, int | float]]:
    """Rescue long single-k paths with read likelihood and a k-mer-island guard.

    This truth-free policy combines four ideas: cross-k residual flow for the
    base, unique k-mers for candidate likelihood, paired-fragment equivalence
    classes, and a local BIC parameter penalty.  An isolated novel-marker
    island from ``marker_k`` through ``island_max_novel_kmers`` is rejected as
    a likely unsupported substitution.  The default 25..25 guard is the
    maximum-recall profile; a ceiling of 100 is the balanced profile.
    """
    base = compact_evidence_residual_cover(
        supported,
        primary_max_terminal_trim=base_primary_max_terminal_trim,
        residual_max_terminal_trim=base_residual_max_terminal_trim,
        residual_max_support_gap=residual_max_support_gap,
    )
    rescues = [
        item
        for item in all_evidence
        if item.consensus_support == 1
        and len(item.sequence) >= min_len
        and is_read_rescue_path(item)
    ]
    novel_counts, fractional_support, fragments, target_markers = (
        single_k_fractional_fragment_support(
            rescues,
            base,
            left,
            right,
            marker_k=marker_k,
        )
    )
    threshold = bic_multiplier * 0.5 * math.log(max(fragments, 2))
    selected_rescues = [
        item
        for index, item in enumerate(rescues)
        if max(fractional_support[index], read_rescue_path_score(item)) >= threshold
        and not (
            marker_k <= novel_counts[index] <= island_max_novel_kmers
        )
    ]
    pre_phase_rescues = len(selected_rescues)
    if rescue_min_phase_fraction > 0.0:
        assign_pair_phase_evidence(
            selected_rescues,
            left,
            right,
            marker_k=phase_marker_k,
            marker_step=phase_marker_step,
            boundary_step=phase_boundary_step,
            min_span=phase_min_span,
            max_span=phase_max_span,
            max_marker_fanout=phase_max_marker_fanout,
        )
        selected_rescues = [
            item
            for item in selected_rescues
            if item.phase_fraction >= rescue_min_phase_fraction
        ]
    joint = supported + selected_rescues
    output = compact_evidence_residual_cover(
        joint,
        primary_max_terminal_trim=base_primary_max_terminal_trim,
        residual_max_terminal_trim=final_residual_max_terminal_trim,
        residual_max_support_gap=residual_max_support_gap,
    )
    pre_output_compaction_records = len(output)
    output = compact_read_rescue_output(output, output_profile)
    return output, {
        "base_records": len(base),
        "rescue_candidates": len(rescues),
        "rescue_pre_phase": pre_phase_rescues,
        "rescue_phase_filtered": pre_phase_rescues - len(selected_rescues),
        "rescue_selected": len(selected_rescues),
        "target_markers": target_markers,
        "fragments": fragments,
        "bic_threshold": threshold,
        "joint_candidates": len(joint),
        "pre_output_compaction_records": pre_output_compaction_records,
        "output_near_filtered_records": pre_output_compaction_records - len(output),
    }


def near_contains_at_offset(
    target: str,
    query: str,
    offset: int,
    *,
    min_identity: float,
    max_overhang: int,
) -> bool:
    left_overhang = max(-offset, 0)
    right_overhang = max(offset + len(query) - len(target), 0)
    if left_overhang > max_overhang or right_overhang > max_overhang:
        return False
    query_start = left_overhang
    target_start = max(offset, 0)
    overlap = min(len(query) - query_start, len(target) - target_start)
    if overlap <= 0:
        return False
    required = int(min_identity * overlap - 1e-12)
    if required < min_identity * overlap - 1e-9:
        required += 1
    matches = sum(
        left == right
        for left, right in zip(
            query[query_start : query_start + overlap],
            target[target_start : target_start + overlap],
        )
    )
    return matches >= required


def compact_near_contained_evidence(
    records: list[SequenceEvidence],
    *,
    min_identity: float,
    max_overhang: int,
    reverse: bool,
    order_mode: str,
    seed_k: int = 15,
) -> list[SequenceEvidence]:
    """Collapse ungapped near-containment with evidence-aware representatives."""
    if len(records) < 2:
        return records
    order_keys = {
        "length_support": lambda index: (
            -len(records[index].sequence),
            -records[index].consensus_support,
            records[index].sequence,
        ),
        "support_short": lambda index: (
            -records[index].consensus_support,
            len(records[index].sequence),
            records[index].sequence,
        ),
    }
    order = sorted(range(len(records)), key=order_keys[order_mode])
    rank = {index: value for value, index in enumerate(order)}
    postings: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    for index, record in enumerate(records):
        sequence = record.sequence
        for position in range(len(sequence) - seed_k + 1):
            seed = sequence[position : position + seed_k]
            if "N" not in seed:
                postings[seed].append((index, position))

    removed: set[int] = set()
    kept: list[int] = []
    for current_rank, index in enumerate(order):
        orientations = [records[index].sequence]
        if reverse:
            orientations.append(
                records[index].sequence.translate(DNA_COMPLEMENT)[::-1]
            )
        is_contained = False
        for query in orientations:
            query_seeds = []
            for query_position in range(0, len(query) - seed_k + 1, 5):
                seed = query[query_position : query_position + seed_k]
                hits = postings.get(seed, ())
                if hits:
                    query_seeds.append(
                        (len(hits), seed, query_position, hits)
                    )
            offset_votes: collections.Counter[tuple[int, int]] = collections.Counter()
            for _, _, query_position, hits in sorted(query_seeds)[:24]:
                for target_index, target_position in hits:
                    if (
                        rank[target_index] >= current_rank
                        or target_index in removed
                        or len(records[target_index].sequence) + 2 * max_overhang
                        < len(query)
                    ):
                        continue
                    offset_votes[
                        (target_index, target_position - query_position)
                    ] += 1
            for (target_index, offset), _ in offset_votes.most_common(32):
                if near_contains_at_offset(
                    records[target_index].sequence,
                    query,
                    offset,
                    min_identity=min_identity,
                    max_overhang=max_overhang,
                ):
                    is_contained = True
                    break
            if is_contained:
                break
        if is_contained:
            removed.add(index)
        else:
            kept.append(index)
    return [records[index] for index in kept]


def union_evidence_records(
    selected: list[SequenceEvidence], protected: Iterable[SequenceEvidence]
) -> list[SequenceEvidence]:
    selected_sequences = {record.sequence for record in selected}
    return selected + [
        record for record in protected if record.sequence not in selected_sequences
    ]


def compact_read_rescue_output(
    records: list[SequenceEvidence], profile: str
) -> list[SequenceEvidence]:
    if profile == "uncompressed":
        return records
    if profile in {"max-recall", "compact"}:
        selected = compact_near_contained_evidence(
            records,
            min_identity=0.999,
            max_overhang=10,
            reverse=True,
            order_mode="support_short",
        )
        if profile == "max-recall":
            selected = union_evidence_records(
                selected,
                (
                    record
                    for record in records
                    if (
                        record.consensus_support == 1
                        and len(record.sequence) >= 675
                    )
                    or (
                        record.consensus_support >= 3
                        and len(record.sequence) >= 625
                    )
                ),
            )
        return sorted(
            selected, key=lambda record: (-len(record.sequence), record.sequence)
        )
    if profile == "standard":
        selected = compact_near_contained_evidence(
            records,
            min_identity=0.99,
            max_overhang=10,
            reverse=True,
            order_mode="length_support",
        )
        selected = union_evidence_records(
            selected,
            (
                record
                for record in records
                if record.consensus_support == 1 and len(record.sequence) >= 700
            ),
        )
        return sorted(
            selected, key=lambda record: (-len(record.sequence), record.sequence)
        )
    raise ValueError(f"unknown read-rescue output profile: {profile}")


def assign_pair_phase_evidence(
    candidates: list[SequenceEvidence],
    left: Path,
    right: Path | None,
    *,
    marker_k: int,
    marker_step: int,
    boundary_step: int,
    min_span: int,
    max_span: int,
    max_marker_fanout: int,
) -> None:
    if right is None or not candidates:
        return
    postings: dict[str, list[tuple[int, int]]] = collections.defaultdict(list)
    for candidate_index, candidate in enumerate(candidates):
        length = len(candidate.sequence)
        candidate.phase_boundaries = max(0, (length - 1) // boundary_step)
        seen: set[str] = set()
        for position in range(0, max(0, length - marker_k + 1), marker_step):
            marker = canonical(candidate.sequence[position : position + marker_k])
            if marker in seen or "N" in marker:
                continue
            seen.add(marker)
            postings[marker].append((candidate_index, position))
    postings = {
        marker: hits
        for marker, hits in postings.items()
        if len(hits) <= max_marker_fanout
    }
    covered_masks = [0] * len(candidates)
    phase_pairs = [0] * len(candidates)
    for left_sequence, right_sequence in zip(
        read_sequences(left), read_sequences(right), strict=True
    ):
        left_hits = read_candidate_positions(left_sequence, postings, marker_k, marker_step)
        right_hits = read_candidate_positions(right_sequence, postings, marker_k, marker_step)
        for candidate_index in left_hits.keys() & right_hits.keys():
            positions = left_hits[candidate_index] + right_hits[candidate_index]
            start = min(positions)
            end = max(positions) + marker_k
            span = end - start
            if span < min_span or span > max_span:
                continue
            phase_pairs[candidate_index] += 1
            first_boundary = start // boundary_step + 1
            last_boundary = (end - 1) // boundary_step
            for boundary in range(first_boundary, last_boundary + 1):
                covered_masks[candidate_index] |= 1 << (boundary - 1)
    for index, candidate in enumerate(candidates):
        allowed = (1 << candidate.phase_boundaries) - 1
        candidate.phase_covered = (covered_masks[index] & allowed).bit_count()
        candidate.phase_pairs = phase_pairs[index]


def read_candidate_positions(
    sequence: str,
    postings: dict[str, list[tuple[int, int]]],
    marker_k: int,
    marker_step: int,
) -> dict[int, list[int]]:
    hits: dict[int, list[int]] = collections.defaultdict(list)
    for offset in range(0, max(0, len(sequence) - marker_k + 1), marker_step):
        marker = canonical(sequence[offset : offset + marker_k])
        for candidate, position in postings.get(marker, ()):
            hits[candidate].append(position)
    return hits


def read_fasta_records(path: Path) -> Iterator[tuple[str, str, str]]:
    name: str | None = None
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, header, "".join(parts).upper()
                header = line[1:]
                name = header.split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        yield name, header, "".join(parts).upper()


def read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    for name, _, sequence in read_fasta_records(path):
        yield name, sequence


def read_sequences(path: Path) -> Iterator[str]:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        first = handle.readline()
        if not first:
            return
        handle.seek(0)
        if first.startswith(">"):
            yield from (sequence for _, sequence in read_fasta(path))
            return
        while True:
            name = handle.readline()
            if not name:
                break
            sequence = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            yield sequence


def canonical(sequence: str) -> str:
    reverse = sequence.translate(DNA_COMPLEMENT)[::-1]
    return sequence if sequence <= reverse else reverse


def write_fasta(path: Path, records: Iterable[SequenceEvidence]) -> None:
    with path.open("w") as handle:
        for index, record in enumerate(records, 1):
            handle.write(
                f">MinTx_multik_{index} source={record.name} "
                f"cross_k_support={record.consensus_support} "
                f"direct_k={','.join(map(str, sorted(record.direct_k)))} "
                f"phase_fraction={record.phase_fraction:.6f} "
                f"phase_pairs={record.phase_pairs}\n"
            )
            for offset in range(0, len(record.sequence), 80):
                handle.write(record.sequence[offset : offset + 80] + "\n")


def write_evidence(path: Path, records: Iterable[SequenceEvidence]) -> None:
    rows = []
    for record in records:
        rows.append(
            {
                "name": record.name,
                "length": len(record.sequence),
                "direct_k": ",".join(map(str, sorted(record.direct_k))),
                "related_k": ",".join(map(str, sorted(record.related_k))),
                "cross_k_support": record.consensus_support,
                "phase_boundaries": record.phase_boundaries,
                "phase_covered": record.phase_covered,
                "phase_fraction": f"{record.phase_fraction:.6f}",
                "phase_pairs": record.phase_pairs,
                "output_selected": int(record.output_selected),
            }
        )
    write_rows(path, rows)


def write_report(
    path: Path,
    args: argparse.Namespace,
    k_values: list[int],
    merge_counts: dict[str, int],
    pre_phase_records: int,
    post_phase_records: int,
    compaction_input_records: int,
    output: list[SequenceEvidence],
    read_rescue_counts: dict[str, int | float],
) -> None:
    rows = {
        "multik_status": "ok",
        "multik_k_values": ",".join(map(str, k_values)),
        "multik_consensus_min_k": str(args.consensus_min_k),
        "multik_unitig_provider": args.unitig_provider,
        "multik_phase_min_fraction": str(args.phase_min_fraction),
        "multik_compaction": args.compaction,
        "multik_compaction_min_parent_ratio": str(args.compaction_min_parent_ratio),
        "multik_path_cover_max_terminal_trim": str(args.path_cover_max_terminal_trim),
        "multik_residual_path_max_terminal_trim": str(
            args.residual_path_max_terminal_trim
        ),
        "multik_residual_path_max_support_gap": str(
            args.residual_path_max_support_gap
        ),
        "multik_internal_isoform_min_len": str(args.internal_isoform_min_len),
        "multik_internal_isoform_min_terminal_trim": str(
            args.internal_isoform_min_terminal_trim
        ),
        "multik_read_rescue_min_len": str(args.read_rescue_min_len),
        "multik_read_rescue_marker_k": str(args.read_rescue_marker_k),
        "multik_read_rescue_bic_multiplier": str(args.read_rescue_bic_multiplier),
        "multik_read_rescue_island_max_novel_kmers": str(
            args.read_rescue_island_max_novel_kmers
        ),
        "multik_read_rescue_residual_max_terminal_trim": str(
            args.read_rescue_residual_max_terminal_trim
        ),
        "multik_read_rescue_output_profile": args.read_rescue_output_profile,
        "multik_read_rescue_min_phase_fraction": str(
            args.read_rescue_min_phase_fraction
        ),
        "multik_component_rescue_min_phase_fraction": str(
            args.component_rescue_min_phase_fraction
        ),
        "multik_cross_k_stitch_min_overlap": str(args.cross_k_stitch_min_overlap),
        "multik_cross_k_stitch_min_phase_fraction": str(
            args.cross_k_stitch_min_phase_fraction
        ),
        "multik_cross_k_stitch_max_rounds": str(args.cross_k_stitch_max_rounds),
        "multik_cross_k_stitch_max_prefix_fanout": str(
            args.cross_k_stitch_max_prefix_fanout
        ),
        "multik_assembler_args": " ".join(args.assembler_arg),
        **{f"multik_{key}": str(value) for key, value in merge_counts.items()},
        **{
            f"multik_read_rescue_{key}": str(value)
            for key, value in read_rescue_counts.items()
        },
        "multik_pre_phase_records": str(pre_phase_records),
        "multik_phase_filtered_records": str(pre_phase_records - post_phase_records),
        "multik_pre_compaction_records": str(compaction_input_records),
        "multik_compaction_filtered_records": str(
            compaction_input_records - len(output)
        ),
        "multik_output_records": str(len(output)),
        "multik_output_bases": str(sum(len(record.sequence) for record in output)),
    }
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerows(rows.items())


def write_rows(path: Path, rows: list[dict[str, object]]) -> None:
    if not rows:
        path.write_text("")
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
