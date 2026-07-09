#!/usr/bin/env python3
"""Materialize read-derived bridge patch records for strict95 targets."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from pathlib import Path


ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i(?P<isoform>\d+)(?:\b|$)")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--targets", type=Path)
    parser.add_argument(
        "--scan-all-output-genes",
        action="store_true",
        help="scan every output gene in the assembly instead of reading a target TSV",
    )
    parser.add_argument("--reads", action="append", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--candidate-out", required=True, type=Path)
    parser.add_argument("--gene-summary-out", type=Path)
    parser.add_argument(
        "--target-gene-allowlist",
        type=Path,
        help=(
            "optional TSV/list of output_gene IDs to scan; useful for "
            "truth-free coverage-deficit bridge targeting"
        ),
    )
    parser.add_argument(
        "--target-gene-allowlist-positive-column",
        help="when reading a TSV allowlist, keep only rows where this numeric column is positive",
    )
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--default-patch-bases", default="47,48")
    parser.add_argument("--min-anchor-kmers", type=int, default=2)
    parser.add_argument("--min-support", type=int, default=2)
    parser.add_argument("--min-novel-kmers", type=int, default=1)
    parser.add_argument("--min-unique-novel-kmers", type=int, default=0)
    parser.add_argument("--min-mate-sides", type=int, default=0)
    parser.add_argument("--min-pair-mate-anchor-kmers", type=int, default=0)
    parser.add_argument("--min-pair-mate-anchor-support", type=int, default=0)
    parser.add_argument("--min-window-flank-anchor-kmers", type=int, default=0)
    parser.add_argument("--min-window-flank-sides", type=int, default=0)
    parser.add_argument("--min-window-flank-support", type=int, default=0)
    parser.add_argument("--min-window-flank-union-sides", type=int, default=0)
    parser.add_argument("--min-window-flank-side-support", type=int, default=0)
    parser.add_argument("--rescue-window-flank-side-support", type=int, default=0)
    parser.add_argument("--rescue-window-flank-pair-mate-support", type=int, default=0)
    parser.add_argument("--min-marginal-novel-kmers", type=int, default=0)
    parser.add_argument("--candidate-multiplier", type=int, default=1)
    parser.add_argument("--min-relative-support", type=float, default=0.0)
    parser.add_argument("--collapse-overlap-bases", type=int, default=0)
    parser.add_argument(
        "--collapse-novel-jaccard",
        type=float,
        default=0.0,
        help=(
            "drop selected candidates whose gene-novel k-mer set is this "
            "similar to an already selected candidate"
        ),
    )
    parser.add_argument("--max-candidates-per-gene", type=int, default=16)
    args = parser.parse_args()
    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_anchor_kmers < 0:
        parser.error("--min-anchor-kmers must be non-negative")
    if args.min_support <= 0:
        parser.error("--min-support must be positive")
    if args.candidate_multiplier <= 0:
        parser.error("--candidate-multiplier must be positive")
    if args.min_unique_novel_kmers < 0:
        parser.error("--min-unique-novel-kmers must be non-negative")
    if not 0 <= args.min_mate_sides <= 2:
        parser.error("--min-mate-sides must be 0, 1, or 2")
    if args.min_pair_mate_anchor_kmers < 0:
        parser.error("--min-pair-mate-anchor-kmers must be non-negative")
    if args.min_pair_mate_anchor_support < 0:
        parser.error("--min-pair-mate-anchor-support must be non-negative")
    if args.min_window_flank_anchor_kmers < 0:
        parser.error("--min-window-flank-anchor-kmers must be non-negative")
    if not 0 <= args.min_window_flank_sides <= 2:
        parser.error("--min-window-flank-sides must be 0, 1, or 2")
    if args.min_window_flank_support < 0:
        parser.error("--min-window-flank-support must be non-negative")
    if not 0 <= args.min_window_flank_union_sides <= 2:
        parser.error("--min-window-flank-union-sides must be 0, 1, or 2")
    if args.min_window_flank_side_support < 0:
        parser.error("--min-window-flank-side-support must be non-negative")
    if args.rescue_window_flank_side_support < 0:
        parser.error("--rescue-window-flank-side-support must be non-negative")
    if args.rescue_window_flank_pair_mate_support < 0:
        parser.error("--rescue-window-flank-pair-mate-support must be non-negative")
    if args.min_marginal_novel_kmers < 0:
        parser.error("--min-marginal-novel-kmers must be non-negative")
    if (
        args.min_window_flank_anchor_kmers <= 0
        and (
            args.min_window_flank_sides
            or args.min_window_flank_support
            or args.min_window_flank_union_sides
            or args.min_window_flank_side_support
            or args.rescue_window_flank_side_support
        )
    ):
        parser.error(
            "--min-window-flank-anchor-kmers must be positive when requiring window flanks"
        )
    if not 0.0 <= args.min_relative_support <= 1.0:
        parser.error("--min-relative-support must be between 0 and 1")
    if args.collapse_overlap_bases < 0:
        parser.error("--collapse-overlap-bases must be non-negative")
    if not 0.0 <= args.collapse_novel_jaccard <= 1.0:
        parser.error("--collapse-novel-jaccard must be between 0 and 1")
    if args.targets is None and not args.scan_all_output_genes:
        parser.error("--targets is required unless --scan-all-output-genes is set")
    if args.targets is not None and args.scan_all_output_genes:
        parser.error("--targets and --scan-all-output-genes are mutually exclusive")

    records = read_fasta_records(args.assembly)
    default_patch_bases = parse_int_list(args.default_patch_bases)
    targets = (
        scan_all_output_gene_rows(records, default_patch_bases)
        if args.scan_all_output_genes
        else read_tsv(args.targets)
    )
    allowlist = (
        read_gene_allowlist(
            args.target_gene_allowlist,
            args.target_gene_allowlist_positive_column,
        )
        if args.target_gene_allowlist
        else None
    )
    reads = []
    for idx, path in enumerate(args.reads, start=1):
        reads.extend(read_fastq_entries(path, str(idx)))
    patches, candidates, gene_rows, summary = materialize_patches(
        records,
        targets,
        reads,
        args.k,
        default_patch_bases,
        args.min_anchor_kmers,
        args.min_support,
        args.min_novel_kmers,
        args.min_unique_novel_kmers,
        args.min_mate_sides,
        args.min_pair_mate_anchor_kmers,
        args.min_pair_mate_anchor_support,
        args.min_window_flank_anchor_kmers,
        args.min_window_flank_sides,
        args.min_window_flank_support,
        args.min_window_flank_union_sides,
        args.min_window_flank_side_support,
        args.rescue_window_flank_side_support,
        args.rescue_window_flank_pair_mate_support,
        args.min_marginal_novel_kmers,
        args.candidate_multiplier,
        args.min_relative_support,
        args.collapse_overlap_bases,
        args.collapse_novel_jaccard,
        args.max_candidates_per_gene,
        allowlist,
        "scan_all_output_genes" if args.scan_all_output_genes else "target_tsv",
    )
    write_fasta(args.out, records + patches)
    write_tsv(args.candidate_out, candidates)
    if args.gene_summary_out:
        write_tsv(args.gene_summary_out, gene_rows)
    write_summary(args.summary_out, summary)
    print(args.out)
    print(args.candidate_out)
    print(args.summary_out)
    return 0


def materialize_patches(
    records: list[dict[str, str]],
    target_rows: list[dict[str, str]],
    reads: list[tuple[str, str, str]],
    k: int,
    default_patch_bases: list[int],
    min_anchor_kmers: int,
    min_support: int,
    min_novel_kmers: int,
    min_unique_novel_kmers: int,
    min_mate_sides: int,
    min_pair_mate_anchor_kmers: int,
    min_pair_mate_anchor_support: int,
    min_window_flank_anchor_kmers: int,
    min_window_flank_sides: int,
    min_window_flank_support: int,
    min_window_flank_union_sides: int,
    min_window_flank_side_support: int,
    rescue_window_flank_side_support: int,
    rescue_window_flank_pair_mate_support: int,
    min_marginal_novel_kmers: int,
    candidate_multiplier: int,
    min_relative_support: float,
    collapse_overlap_bases: int,
    collapse_novel_jaccard: float,
    max_candidates_per_gene: int,
    target_gene_allowlist: set[str] | None = None,
    target_mode: str = "target_tsv",
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], dict[str, str]]:
    by_gene = records_by_gene(records)
    kmers_by_gene = {
        gene: kmers_for_sequences((record["seq"] for record in gene_records), k)
        for gene, gene_records in by_gene.items()
    }
    other_gene_kmers_by_gene = other_gene_kmers(kmers_by_gene)
    next_isoforms = next_isoform_by_gene(records)
    seen_by_gene: dict[str, set[str]] = defaultdict(set)
    for record in records:
        seen_by_gene[record.get("gene", "")].add(record["seq"])

    patches = []
    candidate_rows = []
    gene_summary_rows = []
    target_genes = 0
    skipped_not_in_allowlist = 0
    skipped_no_gene_records = 0
    skipped_no_candidates = 0
    skipped_duplicate_sequences = 0
    for row in target_rows:
        gene = row.get("output_gene", "")
        if target_gene_allowlist is not None and gene not in target_gene_allowlist:
            skipped_not_in_allowlist += 1
            continue
        gene_records = by_gene.get(gene, [])
        if not gene_records:
            skipped_no_gene_records += 1
            continue
        target_genes += 1
        gene_kmers = kmers_by_gene[gene]
        patch_lengths = parse_patch_lengths(row, default_patch_bases)
        need_by_length = Counter(patch_lengths)
        if not need_by_length:
            need_by_length.update(default_patch_bases)
        for length in list(need_by_length):
            need_by_length[length] *= candidate_multiplier
        selected = select_gene_candidates(
            reads,
            gene_kmers,
            seen_by_gene[gene],
            need_by_length,
            k,
            min_anchor_kmers,
            min_support,
            min_novel_kmers,
            min_unique_novel_kmers,
            min_mate_sides,
            min_pair_mate_anchor_kmers,
            min_pair_mate_anchor_support,
            min_window_flank_anchor_kmers,
            min_window_flank_sides,
            min_window_flank_support,
            min_window_flank_union_sides,
            min_window_flank_side_support,
            rescue_window_flank_side_support,
            rescue_window_flank_pair_mate_support,
            min_marginal_novel_kmers,
            min_relative_support,
            collapse_overlap_bases,
            collapse_novel_jaccard,
            max_candidates_per_gene,
            other_gene_kmers_by_gene.get(gene, set()),
        )
        if not selected:
            skipped_no_candidates += 1
        gene_summary_rows.append(
            gene_summary_row(
                gene,
                gene_records,
                selected,
                min_window_flank_side_support,
                rescue_window_flank_side_support,
                rescue_window_flank_pair_mate_support,
            )
        )
        for candidate in selected:
            flank_side_support_rescued = is_window_flank_side_support_rescued(
                candidate,
                min_window_flank_side_support,
                rescue_window_flank_side_support,
                rescue_window_flank_pair_mate_support,
            )
            candidate_rows.append(
                {
                    "output_gene": gene,
                    "sequence": candidate.sequence,
                    "patch_bases": str(len(candidate.sequence)),
                    "support": str(candidate.support),
                    "anchor_kmers": str(candidate.anchor_kmers),
                    "novel_kmers": str(candidate.novel_kmers),
                    "unique_novel_kmers": str(candidate.unique_novel_kmers),
                    "other_gene_novel_kmers": str(candidate.other_gene_novel_kmers),
                    "mate_sides": str(candidate.mate_sides),
                    "mate1_support": str(candidate.mate1_support),
                    "mate2_support": str(candidate.mate2_support),
                    "pair_mate_anchor_support": str(candidate.pair_mate_anchor_support),
                    "window_left_flank_support": str(candidate.window_left_flank_support),
                    "window_right_flank_support": str(candidate.window_right_flank_support),
                    "window_both_flank_support": str(candidate.window_both_flank_support),
                    "window_flank_union_sides": str(candidate.window_flank_union_sides),
                    "window_flank_min_side_support": str(candidate.window_flank_min_side_support),
                    "flank_side_support_rescued": str(int(flank_side_support_rescued)),
                    "selection_ordinal": str(candidate.selection_ordinal),
                    "marginal_novel_kmers": str(candidate.marginal_novel_kmers),
                }
            )
            if candidate.sequence in seen_by_gene[gene]:
                skipped_duplicate_sequences += 1
                continue
            seen_by_gene[gene].add(candidate.sequence)
            isoform = next_isoforms.get(gene, 1)
            next_isoforms[gene] = isoform + 1
            patches.append(
                {
                    "header": (
                        f"{gene}_i{isoform} "
                        f"read_bridge_patch=1 "
                        f"support={candidate.support} "
                        f"anchor_kmers={candidate.anchor_kmers} "
                        f"novel_kmers={candidate.novel_kmers} "
                        f"unique_novel_kmers={candidate.unique_novel_kmers} "
                        f"mate_sides={candidate.mate_sides} "
                        f"pair_mate_anchor_support={candidate.pair_mate_anchor_support} "
                        f"window_both_flank_support={candidate.window_both_flank_support} "
                        f"window_flank_union_sides={candidate.window_flank_union_sides} "
                        f"flank_side_support_rescued={int(flank_side_support_rescued)} "
                        f"marginal_novel_kmers={candidate.marginal_novel_kmers} "
                        f"patch_bases={len(candidate.sequence)}"
                    ),
                    "name": f"{gene}_i{isoform}",
                    "seq": candidate.sequence,
                    "gene": gene,
                    "isoform": str(isoform),
                }
            )
    return patches, candidate_rows, gene_summary_rows, {
        "input_records": str(len(records)),
        "patch_records": str(len(patches)),
        "output_records": str(len(records) + len(patches)),
        "target_rows": str(len(target_rows)),
        "target_mode": target_mode,
        "target_genes": str(target_genes),
        "target_gene_allowlist": str(len(target_gene_allowlist) if target_gene_allowlist is not None else 0),
        "skipped_not_in_allowlist": str(skipped_not_in_allowlist),
        "reads": str(len(reads)),
        "skipped_no_gene_records": str(skipped_no_gene_records),
        "skipped_no_candidates": str(skipped_no_candidates),
        "skipped_duplicate_sequences": str(skipped_duplicate_sequences),
        "k": str(k),
        "min_anchor_kmers": str(min_anchor_kmers),
        "min_support": str(min_support),
        "min_novel_kmers": str(min_novel_kmers),
        "min_unique_novel_kmers": str(min_unique_novel_kmers),
        "min_mate_sides": str(min_mate_sides),
        "min_pair_mate_anchor_kmers": str(min_pair_mate_anchor_kmers),
        "min_pair_mate_anchor_support": str(min_pair_mate_anchor_support),
        "min_window_flank_anchor_kmers": str(min_window_flank_anchor_kmers),
        "min_window_flank_sides": str(min_window_flank_sides),
        "min_window_flank_support": str(min_window_flank_support),
        "min_window_flank_union_sides": str(min_window_flank_union_sides),
        "min_window_flank_side_support": str(min_window_flank_side_support),
        "rescue_window_flank_side_support": str(rescue_window_flank_side_support),
        "rescue_window_flank_pair_mate_support": str(rescue_window_flank_pair_mate_support),
        "min_marginal_novel_kmers": str(min_marginal_novel_kmers),
        "candidate_multiplier": str(candidate_multiplier),
        "min_relative_support": str(min_relative_support),
        "collapse_overlap_bases": str(collapse_overlap_bases),
        "collapse_novel_jaccard": str(collapse_novel_jaccard),
    }


def gene_summary_row(
    gene: str,
    gene_records: list[dict[str, str]],
    selected: list["Candidate"],
    min_window_flank_side_support: int = 0,
    rescue_window_flank_side_support: int = 0,
    rescue_window_flank_pair_mate_support: int = 0,
) -> dict[str, str]:
    supports = [candidate.support for candidate in selected]
    novel_kmers = [candidate.novel_kmers for candidate in selected]
    unique_novel_kmers = [candidate.unique_novel_kmers for candidate in selected]
    other_gene_novel_kmers = [candidate.other_gene_novel_kmers for candidate in selected]
    anchor_kmers = [candidate.anchor_kmers for candidate in selected]
    mate_sides = [candidate.mate_sides for candidate in selected]
    pair_mate_anchor_support = [candidate.pair_mate_anchor_support for candidate in selected]
    window_both_flank_support = [candidate.window_both_flank_support for candidate in selected]
    window_flank_union_sides = [candidate.window_flank_union_sides for candidate in selected]
    window_flank_min_side_support = [
        candidate.window_flank_min_side_support for candidate in selected
    ]
    marginal_novel_kmers = [candidate.marginal_novel_kmers for candidate in selected]
    flank_side_support_rescued = [
        candidate
        for candidate in selected
        if is_window_flank_side_support_rescued(
            candidate,
            min_window_flank_side_support,
            rescue_window_flank_side_support,
            rescue_window_flank_pair_mate_support,
        )
    ]
    by_length = Counter(len(candidate.sequence) for candidate in selected)
    record_lengths = [len(record["seq"]) for record in gene_records]
    return {
        "output_gene": gene,
        "input_records": str(len(gene_records)),
        "input_max_record_bases": str(max(record_lengths) if record_lengths else 0),
        "input_min_record_bases": str(min(record_lengths) if record_lengths else 0),
        "selected_candidates": str(len(selected)),
        "selected_lengths": ",".join(
            f"{length}:{count}" for length, count in sorted(by_length.items())
        ),
        "min_support": str(min(supports) if supports else 0),
        "max_support": str(max(supports) if supports else 0),
        "min_novel_kmers": str(min(novel_kmers) if novel_kmers else 0),
        "max_novel_kmers": str(max(novel_kmers) if novel_kmers else 0),
        "min_unique_novel_kmers": str(min(unique_novel_kmers) if unique_novel_kmers else 0),
        "max_unique_novel_kmers": str(max(unique_novel_kmers) if unique_novel_kmers else 0),
        "min_other_gene_novel_kmers": str(min(other_gene_novel_kmers) if other_gene_novel_kmers else 0),
        "max_other_gene_novel_kmers": str(max(other_gene_novel_kmers) if other_gene_novel_kmers else 0),
        "min_anchor_kmers": str(min(anchor_kmers) if anchor_kmers else 0),
        "max_anchor_kmers": str(max(anchor_kmers) if anchor_kmers else 0),
        "min_mate_sides": str(min(mate_sides) if mate_sides else 0),
        "max_mate_sides": str(max(mate_sides) if mate_sides else 0),
        "min_pair_mate_anchor_support": str(min(pair_mate_anchor_support) if pair_mate_anchor_support else 0),
        "max_pair_mate_anchor_support": str(max(pair_mate_anchor_support) if pair_mate_anchor_support else 0),
        "min_window_both_flank_support": str(min(window_both_flank_support) if window_both_flank_support else 0),
        "max_window_both_flank_support": str(max(window_both_flank_support) if window_both_flank_support else 0),
        "min_window_flank_union_sides": str(min(window_flank_union_sides) if window_flank_union_sides else 0),
        "max_window_flank_union_sides": str(max(window_flank_union_sides) if window_flank_union_sides else 0),
        "min_window_flank_min_side_support": str(min(window_flank_min_side_support) if window_flank_min_side_support else 0),
        "max_window_flank_min_side_support": str(max(window_flank_min_side_support) if window_flank_min_side_support else 0),
        "flank_side_support_rescued_candidates": str(len(flank_side_support_rescued)),
        "min_marginal_novel_kmers": str(min(marginal_novel_kmers) if marginal_novel_kmers else 0),
        "max_marginal_novel_kmers": str(max(marginal_novel_kmers) if marginal_novel_kmers else 0),
    }


class Candidate:
    def __init__(
        self,
        sequence: str,
        support: int,
        anchor_kmers: int,
        novel_kmers: int,
        unique_novel_kmers: int,
        other_gene_novel_kmers: int,
        mate1_support: int,
        mate2_support: int,
        pair_mate_anchor_support: int,
        window_left_flank_support: int,
        window_right_flank_support: int,
        window_both_flank_support: int,
    ) -> None:
        self.sequence = sequence
        self.support = support
        self.anchor_kmers = anchor_kmers
        self.novel_kmers = novel_kmers
        self.unique_novel_kmers = unique_novel_kmers
        self.other_gene_novel_kmers = other_gene_novel_kmers
        self.mate1_support = mate1_support
        self.mate2_support = mate2_support
        self.mate_sides = int(mate1_support > 0) + int(mate2_support > 0)
        self.pair_mate_anchor_support = pair_mate_anchor_support
        self.window_left_flank_support = window_left_flank_support
        self.window_right_flank_support = window_right_flank_support
        self.window_both_flank_support = window_both_flank_support
        self.window_flank_union_sides = int(window_left_flank_support > 0) + int(
            window_right_flank_support > 0
        )
        self.window_flank_min_side_support = min(
            window_left_flank_support,
            window_right_flank_support,
        )
        self.selection_ordinal = 0
        self.marginal_novel_kmers = 0


def select_gene_candidates(
    reads: list[tuple[str, str, str]],
    gene_kmers: set[str],
    existing_sequences: set[str],
    need_by_length: Counter[int],
    k: int,
    min_anchor_kmers: int,
    min_support: int,
    min_novel_kmers: int,
    min_unique_novel_kmers: int,
    min_mate_sides: int,
    min_pair_mate_anchor_kmers: int,
    min_pair_mate_anchor_support: int,
    min_window_flank_anchor_kmers: int,
    min_window_flank_sides: int,
    min_window_flank_support: int,
    min_window_flank_union_sides: int,
    min_window_flank_side_support: int,
    rescue_window_flank_side_support: int,
    rescue_window_flank_pair_mate_support: int,
    min_marginal_novel_kmers: int,
    min_relative_support: float,
    collapse_overlap_bases: int,
    collapse_novel_jaccard: float,
    max_candidates_per_gene: int,
    other_gene_kmers_for_gene: set[str] | None = None,
) -> list[Candidate]:
    counts: Counter[str] = Counter()
    anchor_by_seq: dict[str, int] = {}
    novel_by_seq: dict[str, int] = {}
    unique_novel_by_seq: dict[str, int] = {}
    other_gene_novel_by_seq: dict[str, int] = {}
    mate_support_by_seq: dict[str, Counter[str]] = defaultdict(Counter)
    pair_mate_anchor_support_by_seq: Counter[str] = Counter()
    window_left_flank_support_by_seq: Counter[str] = Counter()
    window_right_flank_support_by_seq: Counter[str] = Counter()
    window_both_flank_support_by_seq: Counter[str] = Counter()
    other_gene_kmers_for_gene = other_gene_kmers_for_gene or set()
    mate_entries = mate_entry_by_pair(reads)
    lengths = sorted(length for length, need in need_by_length.items() if need > 0 and length >= k)
    if not lengths:
        return []
    for read, mate, pair_id in reads:
        read = read.upper()
        read_kmers = [canonical(read[idx : idx + k]) for idx in range(0, len(read) - k + 1)]
        anchor_count = sum(1 for item in set(read_kmers) if item in gene_kmers)
        if anchor_count < min_anchor_kmers:
            continue
        pair_mate_anchor_count = paired_mate_anchor_count(
            pair_id,
            mate,
            mate_entries,
            gene_kmers,
            k,
        )
        for length in lengths:
            if len(read) < length:
                continue
            for start in range(0, len(read) - length + 1):
                seq = read[start : start + length]
                if seq in existing_sequences or revcomp(seq) in existing_sequences:
                    continue
                novel = novel_kmer_count(seq, gene_kmers, k)
                if novel < min_novel_kmers:
                    continue
                unique_novel, other_gene_novel = unique_novel_counts(
                    seq,
                    gene_kmers,
                    other_gene_kmers_for_gene,
                    k,
                )
                if unique_novel < min_unique_novel_kmers:
                    continue
                if min_window_flank_anchor_kmers:
                    left_flank_anchors, right_flank_anchors = window_flank_anchor_counts(
                        read,
                        start,
                        length,
                        gene_kmers,
                        k,
                    )
                    window_flank_sides = int(
                        left_flank_anchors >= min_window_flank_anchor_kmers
                    ) + int(right_flank_anchors >= min_window_flank_anchor_kmers)
                else:
                    left_flank_anchors = 0
                    right_flank_anchors = 0
                    window_flank_sides = 0
                if min_window_flank_sides and window_flank_sides < min_window_flank_sides:
                    continue
                counts[seq] += 1
                mate_support_by_seq[seq][mate] += 1
                if pair_mate_anchor_count >= min_pair_mate_anchor_kmers:
                    pair_mate_anchor_support_by_seq[seq] += 1
                if (
                    min_window_flank_anchor_kmers
                    and left_flank_anchors >= min_window_flank_anchor_kmers
                ):
                    window_left_flank_support_by_seq[seq] += 1
                if (
                    min_window_flank_anchor_kmers
                    and right_flank_anchors >= min_window_flank_anchor_kmers
                ):
                    window_right_flank_support_by_seq[seq] += 1
                if (
                    min_window_flank_anchor_kmers
                    and left_flank_anchors >= min_window_flank_anchor_kmers
                    and right_flank_anchors >= min_window_flank_anchor_kmers
                ):
                    window_both_flank_support_by_seq[seq] += 1
                anchor_by_seq[seq] = max(anchor_by_seq.get(seq, 0), anchor_count)
                novel_by_seq[seq] = novel
                unique_novel_by_seq[seq] = unique_novel
                other_gene_novel_by_seq[seq] = other_gene_novel
    ranked = [
        Candidate(
            seq,
            support,
            anchor_by_seq.get(seq, 0),
            novel_by_seq.get(seq, 0),
            unique_novel_by_seq.get(seq, 0),
            other_gene_novel_by_seq.get(seq, 0),
            mate_support_by_seq[seq].get("1", 0),
            mate_support_by_seq[seq].get("2", 0),
            pair_mate_anchor_support_by_seq.get(seq, 0),
            window_left_flank_support_by_seq.get(seq, 0),
            window_right_flank_support_by_seq.get(seq, 0),
            window_both_flank_support_by_seq.get(seq, 0),
        )
        for seq, support in counts.items()
        if support >= min_support
    ]
    if min_mate_sides:
        ranked = [item for item in ranked if item.mate_sides >= min_mate_sides]
    if min_pair_mate_anchor_support:
        ranked = [
            item
            for item in ranked
            if item.pair_mate_anchor_support >= min_pair_mate_anchor_support
        ]
    if min_window_flank_support:
        ranked = [
            item
            for item in ranked
            if item.window_both_flank_support >= min_window_flank_support
        ]
    if min_window_flank_union_sides:
        ranked = [
            item
            for item in ranked
            if item.window_flank_union_sides >= min_window_flank_union_sides
        ]
    if min_window_flank_side_support:
        ranked = [
            item
            for item in ranked
            if passes_window_flank_side_support(
                item,
                min_window_flank_side_support,
                rescue_window_flank_side_support,
                rescue_window_flank_pair_mate_support,
            )
        ]
    if min_relative_support > 0:
        best_support_by_length: dict[int, int] = defaultdict(int)
        for item in ranked:
            best_support_by_length[len(item.sequence)] = max(
                best_support_by_length[len(item.sequence)],
                item.support,
            )
        ranked = [
            item
            for item in ranked
            if item.support >= best_support_by_length[len(item.sequence)] * min_relative_support
        ]
    ranked.sort(
        key=lambda item: (
            -item.unique_novel_kmers,
            item.other_gene_novel_kmers,
            -item.novel_kmers,
            -item.support,
            -item.window_flank_union_sides,
            -item.window_flank_min_side_support,
            -item.window_both_flank_support,
            -item.pair_mate_anchor_support,
            -item.mate_sides,
            -item.anchor_kmers,
            item.sequence,
        )
    )
    selected = []
    used_existing = set(existing_sequences)
    used_candidates: set[str] = set()
    used_novel_kmer_sets: list[set[str]] = []
    used_novel_kmers: set[str] = set()
    remaining = Counter(need_by_length)
    for candidate in ranked:
        length = len(candidate.sequence)
        if remaining[length] <= 0:
            continue
        if is_redundant_with_existing(candidate.sequence, used_existing):
            continue
        if is_redundant_with_candidates(
            candidate.sequence,
            used_candidates,
            collapse_overlap_bases,
        ):
            continue
        novel_kmers = novel_kmer_set(candidate.sequence, gene_kmers, k)
        if is_redundant_novel_family(
            novel_kmers,
            used_novel_kmer_sets,
            collapse_novel_jaccard,
        ):
            continue
        marginal_novel_kmers = len(novel_kmers - used_novel_kmers)
        if marginal_novel_kmers < min_marginal_novel_kmers:
            continue
        candidate.selection_ordinal = len(selected) + 1
        candidate.marginal_novel_kmers = marginal_novel_kmers
        selected.append(candidate)
        used_candidates.add(candidate.sequence)
        used_novel_kmer_sets.append(novel_kmers)
        used_novel_kmers.update(novel_kmers)
        remaining[length] -= 1
        if len(selected) >= max_candidates_per_gene or all(value <= 0 for value in remaining.values()):
            break
    return selected


def is_redundant_with_existing(seq: str, used: set[str]) -> bool:
    rc = revcomp(seq)
    return any(seq in item or item in seq or rc in item or item in rc for item in used)


def passes_window_flank_side_support(
    candidate: Candidate,
    min_side_support: int,
    rescue_side_support: int,
    rescue_pair_mate_support: int,
) -> bool:
    if candidate.window_flank_min_side_support >= min_side_support:
        return True
    return is_window_flank_side_support_rescued(
        candidate,
        min_side_support,
        rescue_side_support,
        rescue_pair_mate_support,
    )


def is_window_flank_side_support_rescued(
    candidate: Candidate,
    min_side_support: int,
    rescue_side_support: int,
    rescue_pair_mate_support: int,
) -> bool:
    return (
        min_side_support > 0
        and rescue_side_support > 0
        and rescue_pair_mate_support > 0
        and candidate.window_flank_min_side_support < min_side_support
        and candidate.window_flank_min_side_support >= rescue_side_support
        and candidate.pair_mate_anchor_support >= rescue_pair_mate_support
    )


def is_redundant_with_candidates(seq: str, used: set[str], overlap_bases: int) -> bool:
    rc = revcomp(seq)
    for item in used:
        item_rc = revcomp(item)
        if seq in item or item in seq or rc in item or item in rc:
            return True
        if overlap_bases and (
            max_terminal_overlap(seq, item) >= overlap_bases
            or max_terminal_overlap(rc, item) >= overlap_bases
            or max_terminal_overlap(seq, item_rc) >= overlap_bases
        ):
            return True
    return False


def max_terminal_overlap(left: str, right: str) -> int:
    best = 0
    limit = min(len(left), len(right))
    for size in range(1, limit + 1):
        if left[-size:] == right[:size]:
            best = size
        if right[-size:] == left[:size]:
            best = size
    return best


def novel_kmer_count(seq: str, gene_kmers: set[str], k: int) -> int:
    return sum(
        1
        for idx in range(0, len(seq) - k + 1)
        if canonical(seq[idx : idx + k]) not in gene_kmers
    )


def novel_kmer_set(seq: str, gene_kmers: set[str], k: int) -> set[str]:
    novel = set()
    for idx in range(0, len(seq) - k + 1):
        kmer = canonical(seq[idx : idx + k])
        if kmer not in gene_kmers:
            novel.add(kmer)
    return novel


def is_redundant_novel_family(
    novel_kmers: set[str],
    used_novel_kmer_sets: list[set[str]],
    min_jaccard: float,
) -> bool:
    if min_jaccard <= 0.0 or not novel_kmers:
        return False
    for used in used_novel_kmer_sets:
        union = novel_kmers | used
        if not union:
            continue
        if len(novel_kmers & used) / len(union) >= min_jaccard:
            return True
    return False


def unique_novel_counts(
    seq: str,
    gene_kmers: set[str],
    other_gene_kmers_for_gene: set[str],
    k: int,
) -> tuple[int, int]:
    unique = 0
    other_gene = 0
    for idx in range(0, len(seq) - k + 1):
        kmer = canonical(seq[idx : idx + k])
        if kmer in gene_kmers:
            continue
        if kmer in other_gene_kmers_for_gene:
            other_gene += 1
        else:
            unique += 1
    return unique, other_gene


def other_gene_kmers(kmers_by_gene: dict[str, set[str]]) -> dict[str, set[str]]:
    counts: Counter[str] = Counter()
    for gene_kmers in kmers_by_gene.values():
        counts.update(gene_kmers)
    return {
        gene: {kmer for kmer, count in counts.items() if count > (1 if kmer in gene_kmers else 0)}
        for gene, gene_kmers in kmers_by_gene.items()
    }


def mate_entry_by_pair(reads: list[tuple[str, str, str]]) -> dict[str, dict[str, str]]:
    pairs: dict[str, dict[str, str]] = defaultdict(dict)
    for seq, mate, pair_id in reads:
        if pair_id and mate:
            pairs[pair_id][mate] = seq
    return pairs


def paired_mate_anchor_count(
    pair_id: str,
    mate: str,
    mate_entries: dict[str, dict[str, str]],
    gene_kmers: set[str],
    k: int,
) -> int:
    if not pair_id or not mate:
        return 0
    other_mate = "2" if mate == "1" else "1" if mate == "2" else ""
    seq = mate_entries.get(pair_id, {}).get(other_mate, "")
    if not seq:
        return 0
    return sum(
        1
        for idx in range(0, len(seq) - k + 1)
        if canonical(seq[idx : idx + k]) in gene_kmers
    )


def window_flank_anchor_counts(
    read: str,
    start: int,
    length: int,
    gene_kmers: set[str],
    k: int,
) -> tuple[int, int]:
    left = read[:start]
    right = read[start + length :]
    return (
        sequence_anchor_count(left, gene_kmers, k),
        sequence_anchor_count(right, gene_kmers, k),
    )


def sequence_anchor_count(seq: str, gene_kmers: set[str], k: int) -> int:
    if len(seq) < k:
        return 0
    return sum(
        1
        for idx in range(0, len(seq) - k + 1)
        if canonical(seq[idx : idx + k]) in gene_kmers
    )


def parse_patch_lengths(row: dict[str, str], default_patch_bases: list[int]) -> list[int]:
    values = parse_int_list(row.get("near_target_bridge_patch_bases", ""))
    if values:
        return values
    count = int(row.get("near_target_count") or "0")
    if count > 0 and default_patch_bases:
        return [default_patch_bases[0]] * count
    return list(default_patch_bases)


def scan_all_output_gene_rows(
    records: list[dict[str, str]],
    default_patch_bases: list[int],
) -> list[dict[str, str]]:
    return [
        {
            "output_gene": gene,
            "near_target_bridge_patch_bases": ",".join(str(value) for value in default_patch_bases),
        }
        for gene in sorted(records_by_gene(records))
        if gene
    ]


def parse_int_list(value: str) -> list[int]:
    output = []
    for item in value.replace(";", ",").split(","):
        item = item.strip()
        if not item:
            continue
        try:
            output.append(int(item))
        except ValueError:
            continue
    return output


def kmers_for_sequences(sequences, k: int) -> set[str]:
    kmers = set()
    for seq in sequences:
        for idx in range(0, len(seq) - k + 1):
            kmers.add(canonical(seq[idx : idx + k]))
    return kmers


def canonical(seq: str) -> str:
    rc = revcomp(seq)
    return min(seq, rc)


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def records_by_gene(records: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    output: dict[str, list[dict[str, str]]] = defaultdict(list)
    for record in records:
        output[record.get("gene", "")].append(record)
    return output


def next_isoform_by_gene(records: list[dict[str, str]]) -> dict[str, int]:
    next_isoforms = {}
    for record in records:
        gene = record.get("gene", "")
        isoform = record.get("isoform", "")
        if not gene or not isoform.isdigit():
            continue
        next_isoforms[gene] = max(next_isoforms.get(gene, 1), int(isoform) + 1)
    return next_isoforms


def read_fasta_records(path: Path) -> list[dict[str, str]]:
    records = []
    header = None
    parts = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(record_from_parts(header, parts))
                header = line[1:].strip()
                parts = []
            elif header is not None:
                parts.append(line)
    if header is not None:
        records.append(record_from_parts(header, parts))
    return records


def record_from_parts(header: str, parts: list[str]) -> dict[str, str]:
    name = header.split()[0]
    match = ID_RE.match(name)
    return {
        "header": header,
        "name": name,
        "seq": "".join(parts).upper(),
        "gene": match.group("gene") if match else name,
        "isoform": match.group("isoform") if match else "",
    }


def read_fastq_sequences(path: Path) -> list[str]:
    return [seq for seq, _mate, _pair_id in read_fastq_entries(path, "")]


def read_fastq_entries(path: Path, default_mate: str = "") -> list[tuple[str, str, str]]:
    reads = []
    with path.open() as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            mate, pair_id = read_identity_from_header(header, default_mate)
            reads.append((seq, mate, pair_id))
    return reads


def mate_from_header(header: str, default_mate: str = "") -> str:
    return read_identity_from_header(header, default_mate)[0]


def read_identity_from_header(header: str, default_mate: str = "") -> tuple[str, str]:
    token = header.strip().split()[0].lstrip("@")
    if token.endswith("/1"):
        return "1", token[:-2]
    if token.endswith("/2"):
        return "2", token[:-2]
    return default_mate, token


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_gene_allowlist(path: Path, positive_column: str | None = None) -> set[str]:
    genes: set[str] = set()
    with path.open(newline="") as handle:
        sample = handle.readline()
        if not sample:
            return genes
        handle.seek(0)
        first_fields = sample.rstrip("\n").split("\t")
        if "output_gene" in first_fields:
            for row in csv.DictReader(handle, delimiter="\t"):
                if positive_column and as_float(row.get(positive_column, "0")) <= 0:
                    continue
                gene = row.get("output_gene", "").strip()
                if gene:
                    genes.add(gene)
        else:
            for line in handle:
                gene = line.strip().split("\t", 1)[0]
                if gene:
                    genes.add(gene)
    return genes


def as_float(value: str) -> float:
    try:
        return float(value or "0")
    except ValueError:
        return 0.0


def write_fasta(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record['header']}\n")
            seq = record["seq"]
            for idx in range(0, len(seq), 80):
                handle.write(f"{seq[idx:idx + 80]}\n")


def write_summary(path: Path, summary: dict[str, str]) -> None:
    write_tsv(path, [{"metric": key, "value": value} for key, value in summary.items()])


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        if fieldnames:
            writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
