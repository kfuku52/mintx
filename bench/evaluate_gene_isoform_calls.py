#!/usr/bin/env python3
"""Evaluate output gene/isoform call structure against simulated truth."""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import defaultdict
from pathlib import Path


class FastaRecord:
    def __init__(self, name: str, seq: str, metadata: dict[str, str]):
        self.name = name
        self.seq = seq
        self.metadata = metadata


class Assignment:
    def __init__(
        self,
        record: str,
        output_gene: str,
        output_isoform: str,
        truth_transcript: str,
        truth_gene: str,
        record_fraction: float,
        transcript_fraction: float,
        shared_kmers: int,
    ):
        self.record = record
        self.output_gene = output_gene
        self.output_isoform = output_isoform
        self.truth_transcript = truth_transcript
        self.truth_gene = truth_gene
        self.record_fraction = record_fraction
        self.transcript_fraction = transcript_fraction
        self.shared_kmers = shared_kmers


class MultiHit:
    def __init__(
        self,
        record: str,
        output_gene: str,
        output_isoform: str,
        truth_transcript: str,
        truth_gene: str,
        record_fraction: float,
        transcript_fraction: float,
        shared_kmers: int,
    ):
        self.record = record
        self.output_gene = output_gene
        self.output_isoform = output_isoform
        self.truth_transcript = truth_transcript
        self.truth_gene = truth_gene
        self.record_fraction = record_fraction
        self.transcript_fraction = transcript_fraction
        self.shared_kmers = shared_kmers


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True, help="truth transcript FASTA")
    parser.add_argument("--assembly", required=True, help="assembled FASTA")
    parser.add_argument("--tool", required=True, help="assembler/tool name")
    parser.add_argument(
        "--id-parser",
        choices=["auto", "mintx", "trinity", "rnaspades", "rnabloom", "translig", "record"],
        default="auto",
        help="override FASTA ID parser; auto selects from --tool",
    )
    parser.add_argument("--out", required=True, help="metric TSV")
    parser.add_argument("--per-record-out", help="optional record assignment TSV")
    parser.add_argument(
        "--split-diagnostics-out",
        help="optional truth-assisted gene split diagnostic TSV",
    )
    parser.add_argument(
        "--coverage-hit-diagnostics-out",
        help="optional output-gene union coverage-hit diagnostic TSV",
    )
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument(
        "--min-record-kmer-fraction",
        type=float,
        default=0.20,
        help="minimum record k-mer fraction for assigning a record to truth",
    )
    parser.add_argument(
        "--multi-hit-min-record-kmer-fraction",
        type=float,
        default=0.95,
        help="record k-mer fraction for secondary multi-hit isoform support metrics",
    )
    parser.add_argument(
        "--coverage-hit-min-transcript-kmer-fraction",
        type=float,
        default=0.90,
        help=(
            "transcript k-mer fraction for output-gene union coverage isoform "
            "support metrics"
        ),
    )
    args = parser.parse_args(argv)
    if not 0.0 <= args.min_record_kmer_fraction <= 1.0:
        parser.error("--min-record-kmer-fraction must be between 0 and 1")
    if not 0.0 <= args.multi_hit_min_record_kmer_fraction <= 1.0:
        parser.error("--multi-hit-min-record-kmer-fraction must be between 0 and 1")
    if not 0.0 <= args.coverage_hit_min_transcript_kmer_fraction <= 1.0:
        parser.error("--coverage-hit-min-transcript-kmer-fraction must be between 0 and 1")

    truth_records = read_fasta_records(Path(args.truth))
    assembly_records = read_fasta_records(Path(args.assembly))
    truth_gene = {
        name: metadata_first(record, ["gene_id", "gene"]) or name
        for name, record in truth_records.items()
    }
    truth_kmers = {name: kmers(record.seq, args.k) for name, record in truth_records.items()}
    calls = {
        name: parse_output_call(name, args.tool, args.id_parser)
        for name in assembly_records
    }
    assignments = [
        assignment
        for record_name, record in assembly_records.items()
        if (
            assignment := assign_record(
                record_name,
                record.seq,
                calls[record_name],
                truth_kmers,
                truth_gene,
                args.k,
                args.min_record_kmer_fraction,
            )
        )
        is not None
    ]
    multi_hits = [
        hit
        for record_name, record in assembly_records.items()
        for hit in multi_hit_records(
            record_name,
            record.seq,
            calls[record_name],
            truth_kmers,
            truth_gene,
            args.k,
            args.multi_hit_min_record_kmer_fraction,
        )
    ]
    metrics = summarize(
        assignments,
        truth_records,
        truth_gene,
        assembly_records,
        calls,
        truth_kmers,
        args.k,
        args.coverage_hit_min_transcript_kmer_fraction,
        multi_hits,
    )
    metrics["tool_id_parser"] = parser_name(args.tool, args.id_parser)
    metrics["min_record_kmer_fraction"] = args.min_record_kmer_fraction
    metrics["multi_hit_min_record_kmer_fraction"] = args.multi_hit_min_record_kmer_fraction
    metrics["coverage_hit_min_transcript_kmer_fraction"] = (
        args.coverage_hit_min_transcript_kmer_fraction
    )
    metrics["k"] = args.k

    write_metric_tsv(Path(args.out), metrics)
    if args.per_record_out:
        write_per_record_tsv(Path(args.per_record_out), assembly_records, calls, assignments)
    if args.split_diagnostics_out:
        write_split_diagnostics_tsv(
            Path(args.split_diagnostics_out),
            assembly_records,
            assignments,
            truth_records,
            truth_gene,
            args.k,
        )
    if args.coverage_hit_diagnostics_out:
        write_coverage_hit_diagnostics_tsv(
            Path(args.coverage_hit_diagnostics_out),
            assembly_records,
            calls,
            truth_records,
            truth_gene,
            truth_kmers,
            args.k,
            args.coverage_hit_min_transcript_kmer_fraction,
        )
    return 0


def parse_output_call(record: str, tool: str, id_parser: str = "auto") -> tuple[str, str]:
    parser = parser_name(tool, id_parser)
    if parser == "mintx":
        match = re.match(r"^(MinTx_c\d+_g\d+)_i(\d+)(?:\b|$)", record)
        if match:
            return match.group(1), f"{match.group(1)}_i{match.group(2)}"
    if parser == "trinity":
        match = re.match(r"^(.+?_g\d+)_i(\d+)(?:\b|$)", record)
        if match:
            return match.group(1), f"{match.group(1)}_i{match.group(2)}"
    if parser == "rnaspades":
        match = re.match(r"^(.+?_g\d+)_i(\d+)(?:\b|$)", record)
        if match:
            return match.group(1), f"{match.group(1)}_i{match.group(2)}"
    if parser == "rnabloom":
        match = re.match(r"^(rb_E\d+)(?:\.[^.]+)?\.(\d+)(?:\b|$)", record)
        if match:
            return match.group(1), f"{match.group(1)}_i{match.group(2)}"
    if parser == "translig":
        match = re.match(r"^(Graph_\d+)_(\d+)(?:[_\s.]|$)", record)
        if match:
            return match.group(1), f"{match.group(1)}_i{match.group(2)}"
    return record, record


def parser_name(tool: str, id_parser: str = "auto") -> str:
    if id_parser != "auto":
        return id_parser
    lowered = tool.lower()
    if lowered.startswith("mintx"):
        return "mintx"
    if lowered == "trinity":
        return "trinity"
    if lowered in {"rnaspades", "rna_spades", "spades"}:
        return "rnaspades"
    if lowered in {"rnabloom", "rna-bloom", "rna_bloom"}:
        return "rnabloom"
    if lowered in {"translig", "translig2"}:
        return "translig"
    return "record"


def assign_record(
    record: str,
    seq: str,
    call: tuple[str, str],
    truth_kmers: dict[str, set[str]],
    truth_gene: dict[str, str],
    k: int,
    min_record_fraction: float,
) -> Assignment | None:
    record_kmers = kmers(seq, k)
    if not record_kmers:
        return None
    best: tuple[str, float, float, int] | None = None
    for transcript, tx_kmers in truth_kmers.items():
        if not tx_kmers:
            continue
        shared = len(record_kmers & tx_kmers)
        if not shared:
            continue
        record_fraction = shared / len(record_kmers)
        transcript_fraction = shared / len(tx_kmers)
        candidate = (transcript, record_fraction, transcript_fraction, shared)
        if best is None or assignment_better(candidate, best):
            best = candidate
    if best is None or best[1] < min_record_fraction:
        return None
    transcript, record_fraction, transcript_fraction, shared = best
    return Assignment(
        record,
        call[0],
        call[1],
        transcript,
        truth_gene[transcript],
        record_fraction,
        transcript_fraction,
        shared,
    )


def multi_hit_records(
    record: str,
    seq: str,
    call: tuple[str, str],
    truth_kmers: dict[str, set[str]],
    truth_gene: dict[str, str],
    k: int,
    min_record_fraction: float,
) -> list[MultiHit]:
    record_kmers = kmers(seq, k)
    if not record_kmers:
        return []
    hits = []
    for transcript, tx_kmers in truth_kmers.items():
        if not tx_kmers:
            continue
        shared = len(record_kmers & tx_kmers)
        if not shared:
            continue
        record_fraction = shared / len(record_kmers)
        if record_fraction < min_record_fraction:
            continue
        transcript_fraction = shared / len(tx_kmers)
        hits.append(
            MultiHit(
                record,
                call[0],
                call[1],
                transcript,
                truth_gene[transcript],
                record_fraction,
                transcript_fraction,
                shared,
            )
        )
    return hits


def assignment_better(
    candidate: tuple[str, float, float, int],
    current: tuple[str, float, float, int],
) -> bool:
    return (
        candidate[1] > current[1]
        or (candidate[1] == current[1] and candidate[2] > current[2])
        or (
            candidate[1] == current[1]
            and candidate[2] == current[2]
            and candidate[3] > current[3]
        )
        or (
            candidate[1] == current[1]
            and candidate[2] == current[2]
            and candidate[3] == current[3]
            and candidate[0] < current[0]
        )
    )


def summarize(
    assignments: list[Assignment],
    truth_records: dict[str, FastaRecord],
    truth_gene: dict[str, str],
    assembly_records: dict[str, FastaRecord],
    calls: dict[str, tuple[str, str]],
    truth_kmers: dict[str, set[str]] | None = None,
    k: int = 25,
    coverage_hit_min_transcript_fraction: float = 0.90,
    multi_hits: list[MultiHit] | None = None,
) -> dict[str, int | float]:
    multi_hits = multi_hits or []
    truth_kmers = truth_kmers or {name: kmers(record.seq, k) for name, record in truth_records.items()}
    truth_transcripts_by_gene = group_values(truth_gene)
    assignments_by_output_gene = group_assignments(assignments, "output_gene")
    assignments_by_truth_gene = group_assignments(assignments, "truth_gene")
    assigned_records = {assignment.record for assignment in assignments}
    assigned_truth_transcripts = {
        assignment.truth_transcript for assignment in assignments
    }
    assigned_truth_genes = {assignment.truth_gene for assignment in assignments}
    output_gene_groups = {call[0] for call in calls.values()}
    output_isoforms = {call[1] for call in calls.values()}

    pure_groups = 0
    merged_groups = 0
    group_truth_gene_counts: list[int] = []
    for group_assignments_ in assignments_by_output_gene.values():
        genes = {assignment.truth_gene for assignment in group_assignments_}
        group_truth_gene_counts.append(len(genes))
        if len(genes) <= 1:
            pure_groups += 1
        else:
            merged_groups += 1

    split_truth_genes = sum(
        len({assignment.output_gene for assignment in gene_assignments}) > 1
        for gene_assignments in assignments_by_truth_gene.values()
    )
    overcalled_truth_transcripts = sum(
        len({assignment.output_isoform for assignment in tx_assignments}) > 1
        for tx_assignments in group_assignments(assignments, "truth_transcript").values()
    )

    pair_same_group_total = 0
    pair_same_group_same_truth_gene = 0
    pair_same_truth_gene_total = 0
    pair_same_truth_gene_same_group = 0
    for assignment_group in assignments_by_output_gene.values():
        pairs = pair_count(len(assignment_group))
        pair_same_group_total += pairs
        by_gene = group_assignments(assignment_group, "truth_gene")
        pair_same_group_same_truth_gene += sum(
            pair_count(len(gene_assignments)) for gene_assignments in by_gene.values()
        )
    for assignment_group in assignments_by_truth_gene.values():
        pairs = pair_count(len(assignment_group))
        pair_same_truth_gene_total += pairs
        by_output = group_assignments(assignment_group, "output_gene")
        pair_same_truth_gene_same_group += sum(
            pair_count(len(output_assignments)) for output_assignments in by_output.values()
        )

    multi_isoform_genes = {
        gene: transcripts
        for gene, transcripts in truth_transcripts_by_gene.items()
        if len(transcripts) > 1
    }
    best_isoform_fractions = []
    complete_multi_isoform_genes = 0
    for gene, transcripts in multi_isoform_genes.items():
        transcript_set = set(transcripts)
        best = 0
        for group_assignments_ in assignments_by_output_gene.values():
            genes = {assignment.truth_gene for assignment in group_assignments_}
            if genes != {gene}:
                continue
            called = {
                assignment.truth_transcript
                for assignment in group_assignments_
                if assignment.truth_transcript in transcript_set
            }
            best = max(best, len(called))
        if best == len(transcript_set):
            complete_multi_isoform_genes += 1
        best_isoform_fractions.append(ratio(best, len(transcript_set)))

    multi_hit_metrics = summarize_multi_hit_isoform_support(
        multi_hits,
        truth_records,
        truth_gene,
        truth_transcripts_by_gene,
        multi_isoform_genes,
    )
    coverage_hit_metrics = summarize_coverage_hit_isoform_support(
        assembly_records,
        calls,
        truth_records,
        truth_gene,
        truth_kmers,
        truth_transcripts_by_gene,
        multi_isoform_genes,
        k,
        coverage_hit_min_transcript_fraction,
    )

    metrics = {
        "truth_genes": len(truth_transcripts_by_gene),
        "truth_transcripts": len(truth_records),
        "truth_multi_isoform_genes": len(multi_isoform_genes),
        "assembly_records": len(assembly_records),
        "output_gene_groups": len(output_gene_groups),
        "output_isoforms": len(output_isoforms),
        "assigned_records": len(assigned_records),
        "assigned_record_fraction": ratio(len(assigned_records), len(assembly_records)),
        "called_truth_genes": len(assigned_truth_genes),
        "called_truth_gene_recall": ratio(
            len(assigned_truth_genes), len(truth_transcripts_by_gene)
        ),
        "called_truth_transcripts": len(assigned_truth_transcripts),
        "called_truth_transcript_recall": ratio(
            len(assigned_truth_transcripts), len(truth_records)
        ),
        "pure_output_gene_groups": pure_groups,
        "merged_output_gene_groups": merged_groups,
        "output_gene_group_purity": ratio(pure_groups, len(assignments_by_output_gene)),
        "output_gene_group_merge_rate": ratio(merged_groups, len(assignments_by_output_gene)),
        "mean_truth_genes_per_assigned_output_group": (
            sum(group_truth_gene_counts) / len(group_truth_gene_counts)
            if group_truth_gene_counts
            else 0.0
        ),
        "split_truth_genes": split_truth_genes,
        "truth_gene_split_rate": ratio(split_truth_genes, len(assigned_truth_genes)),
        "same_output_gene_pair_precision": ratio(
            pair_same_group_same_truth_gene, pair_same_group_total
        ),
        "same_truth_gene_pair_recall": ratio(
            pair_same_truth_gene_same_group, pair_same_truth_gene_total
        ),
        "overcalled_truth_transcripts": overcalled_truth_transcripts,
        "truth_transcript_overcall_rate": ratio(
            overcalled_truth_transcripts, len(assigned_truth_transcripts)
        ),
        "multi_isoform_gene_complete_call_recall": ratio(
            complete_multi_isoform_genes, len(multi_isoform_genes)
        ),
        "multi_isoform_gene_mean_best_isoform_fraction": (
            sum(best_isoform_fractions) / len(best_isoform_fractions)
            if best_isoform_fractions
            else 0.0
        ),
    }
    metrics.update(multi_hit_metrics)
    metrics.update(coverage_hit_metrics)
    return metrics


def summarize_multi_hit_isoform_support(
    multi_hits: list[MultiHit],
    truth_records: dict[str, FastaRecord],
    truth_gene: dict[str, str],
    truth_transcripts_by_gene: dict[str, list[str]],
    multi_isoform_genes: dict[str, list[str]],
) -> dict[str, int | float]:
    by_output_gene = group_objects(multi_hits, "output_gene")
    pure_groups = 0
    merged_groups = 0
    for hits in by_output_gene.values():
        genes = {hit.truth_gene for hit in hits}
        if len(genes) <= 1:
            pure_groups += 1
        else:
            merged_groups += 1

    called_truth_transcripts = {hit.truth_transcript for hit in multi_hits}
    by_truth_gene = group_objects(multi_hits, "truth_gene")
    split_truth_genes = sum(
        len({hit.output_gene for hit in hits}) > 1
        for hits in by_truth_gene.values()
    )

    complete_multi_isoform_genes = 0
    best_isoform_fractions = []
    for gene, transcripts in multi_isoform_genes.items():
        transcript_set = set(transcripts)
        best = 0
        for hits in by_output_gene.values():
            genes = {hit.truth_gene for hit in hits}
            if genes != {gene}:
                continue
            called = {
                hit.truth_transcript
                for hit in hits
                if hit.truth_transcript in transcript_set
            }
            best = max(best, len(called))
        if best == len(transcript_set):
            complete_multi_isoform_genes += 1
        best_isoform_fractions.append(ratio(best, len(transcript_set)))

    return {
        "multi_hit_called_truth_transcripts": len(called_truth_transcripts),
        "multi_hit_called_truth_transcript_recall": ratio(
            len(called_truth_transcripts), len(truth_records)
        ),
        "multi_hit_output_gene_group_purity": ratio(pure_groups, len(by_output_gene)),
        "multi_hit_output_gene_group_merge_rate": ratio(merged_groups, len(by_output_gene)),
        "multi_hit_split_truth_genes": split_truth_genes,
        "multi_hit_truth_gene_split_rate": ratio(split_truth_genes, len(by_truth_gene)),
        "multi_hit_multi_isoform_gene_complete_call_recall": ratio(
            complete_multi_isoform_genes, len(multi_isoform_genes)
        ),
        "multi_hit_multi_isoform_gene_mean_best_isoform_fraction": (
            sum(best_isoform_fractions) / len(best_isoform_fractions)
            if best_isoform_fractions
            else 0.0
        ),
    }


def summarize_coverage_hit_isoform_support(
    assembly_records: dict[str, FastaRecord],
    calls: dict[str, tuple[str, str]],
    truth_records: dict[str, FastaRecord],
    truth_gene: dict[str, str],
    truth_kmers: dict[str, set[str]],
    truth_transcripts_by_gene: dict[str, list[str]],
    multi_isoform_genes: dict[str, list[str]],
    k: int,
    min_transcript_fraction: float,
) -> dict[str, int | float]:
    group_rows = coverage_hit_group_rows(
        assembly_records,
        calls,
        truth_gene,
        truth_kmers,
        truth_records,
        k,
        min_transcript_fraction,
    )
    supported_by_group = {
        row["output_gene"]: set(row["supported_transcripts"])
        for row in group_rows
    }
    transcript_fraction_by_group = {
        row["output_gene"]: dict(row["supported_transcript_fractions"])
        for row in group_rows
    }
    cover_counts_by_group = {
        row["output_gene"]: dict(row["supported_transcript_min_cover_records"])
        for row in group_rows
    }

    pure_groups = 0
    merged_groups = 0
    called_truth_transcripts: set[str] = set()
    called_truth_genes: set[str] = set()
    for transcripts in supported_by_group.values():
        genes = {truth_gene[transcript] for transcript in transcripts}
        called_truth_transcripts.update(transcripts)
        called_truth_genes.update(genes)
        if not transcripts:
            continue
        if len(genes) <= 1:
            pure_groups += 1
        else:
            merged_groups += 1

    by_truth_gene: dict[str, set[str]] = defaultdict(set)
    for output_gene, transcripts in supported_by_group.items():
        for transcript in transcripts:
            by_truth_gene[truth_gene[transcript]].add(output_gene)
    split_truth_genes = sum(len(output_genes) > 1 for output_genes in by_truth_gene.values())

    complete_multi_isoform_genes = 0
    best_isoform_fractions = []
    mean_supported_transcript_fractions = []
    supported_transcript_cover_counts = []
    for gene, transcripts in multi_isoform_genes.items():
        transcript_set = set(transcripts)
        best = 0
        best_fractions: list[float] = []
        best_cover_counts: list[int] = []
        for output_gene, supported in supported_by_group.items():
            genes = {truth_gene[transcript] for transcript in supported}
            if genes != {gene}:
                continue
            called = supported & transcript_set
            if len(called) > best:
                best = len(called)
                best_fractions = [
                    transcript_fraction_by_group[output_gene][transcript]
                    for transcript in called
                ]
                best_cover_counts = [
                    cover_counts_by_group[output_gene][transcript]
                    for transcript in called
                ]
        if best == len(transcript_set):
            complete_multi_isoform_genes += 1
        best_isoform_fractions.append(ratio(best, len(transcript_set)))
        mean_supported_transcript_fractions.extend(best_fractions)
        supported_transcript_cover_counts.extend(best_cover_counts)

    return {
        "coverage_hit_called_truth_genes": len(called_truth_genes),
        "coverage_hit_called_truth_gene_recall": ratio(
            len(called_truth_genes), len(truth_transcripts_by_gene)
        ),
        "coverage_hit_called_truth_transcripts": len(called_truth_transcripts),
        "coverage_hit_called_truth_transcript_recall": ratio(
            len(called_truth_transcripts), len(truth_records)
        ),
        "coverage_hit_output_gene_group_purity": ratio(pure_groups, len(supported_by_group)),
        "coverage_hit_output_gene_group_merge_rate": ratio(merged_groups, len(supported_by_group)),
        "coverage_hit_split_truth_genes": split_truth_genes,
        "coverage_hit_truth_gene_split_rate": ratio(split_truth_genes, len(by_truth_gene)),
        "coverage_hit_multi_isoform_gene_complete_call_recall": ratio(
            complete_multi_isoform_genes, len(multi_isoform_genes)
        ),
        "coverage_hit_multi_isoform_gene_mean_best_isoform_fraction": (
            sum(best_isoform_fractions) / len(best_isoform_fractions)
            if best_isoform_fractions
            else 0.0
        ),
        "coverage_hit_mean_supported_transcript_fraction": (
            sum(mean_supported_transcript_fractions) / len(mean_supported_transcript_fractions)
            if mean_supported_transcript_fractions
            else 0.0
        ),
        "coverage_hit_mean_records_per_supported_transcript": (
            sum(supported_transcript_cover_counts) / len(supported_transcript_cover_counts)
            if supported_transcript_cover_counts
            else 0.0
        ),
        "coverage_hit_single_record_supported_transcript_fraction": ratio(
            sum(1 for count in supported_transcript_cover_counts if count <= 1),
            len(supported_transcript_cover_counts),
        ),
        "coverage_hit_mean_extra_records_per_supported_transcript": (
            sum(max(0, count - 1) for count in supported_transcript_cover_counts)
            / len(supported_transcript_cover_counts)
            if supported_transcript_cover_counts
            else 0.0
        ),
    }


def coverage_hit_group_rows(
    assembly_records: dict[str, FastaRecord],
    calls: dict[str, tuple[str, str]],
    truth_gene: dict[str, str],
    truth_kmers: dict[str, set[str]],
    truth_records: dict[str, FastaRecord] | None,
    k: int,
    min_transcript_fraction: float,
) -> list[dict[str, object]]:
    record_kmers = {name: kmers(record.seq, k) for name, record in assembly_records.items()}
    records_by_output_gene: dict[str, list[str]] = defaultdict(list)
    for record, call in calls.items():
        records_by_output_gene[call[0]].append(record)

    rows = []
    for output_gene in sorted(records_by_output_gene):
        records = records_by_output_gene[output_gene]
        all_fractions = {}
        supported_fractions = {}
        supported_min_cover_records = {}
        for transcript, tx_kmers in truth_kmers.items():
            if not tx_kmers:
                continue
            covered: set[str] = set()
            contributing_records = []
            record_shared_kmers: list[tuple[str, set[str]]] = []
            for record in records:
                shared = record_kmers[record] & tx_kmers
                if shared:
                    covered.update(shared)
                    contributing_records.append(record)
                    record_shared_kmers.append((record, shared))
            fraction = ratio(len(covered), len(tx_kmers))
            if fraction > 0:
                gaps = coverage_gap_summary(
                    truth_records[transcript].seq
                    if truth_records and transcript in truth_records
                    else "",
                    covered,
                    k,
                )
                min_cover_count, min_cover_records = greedy_min_cover_records(
                    record_shared_kmers,
                    covered,
                )
                all_fractions[transcript] = (
                    fraction,
                    len(covered),
                    contributing_records,
                    min_cover_count,
                    min_cover_records,
                    gaps,
                )
            if fraction >= min_transcript_fraction:
                supported_fractions[transcript] = fraction
                supported_min_cover_records[transcript] = all_fractions[transcript][3]
        supported_transcripts = set(supported_fractions)
        supported_genes = {truth_gene[transcript] for transcript in supported_transcripts}
        rows.append(
            {
                "output_gene": output_gene,
                "records": records,
                "supported_transcripts": supported_transcripts,
                "supported_genes": supported_genes,
                "supported_transcript_fractions": supported_fractions,
                "supported_transcript_min_cover_records": supported_min_cover_records,
                "all_transcript_fractions": all_fractions,
                "pure": len(supported_genes) <= 1,
                "merged": len(supported_genes) > 1,
                "min_transcript_fraction": min_transcript_fraction,
            }
        )
    return rows


def greedy_min_cover_records(
    record_shared_kmers: list[tuple[str, set[str]]],
    covered_kmers: set[str],
) -> tuple[int, list[str]]:
    """Estimate the fewest records needed to explain a group's covered transcript kmers."""
    remaining = set(covered_kmers)
    candidates = [(record, set(shared)) for record, shared in record_shared_kmers if shared]
    used: list[str] = []
    while remaining and candidates:
        best_idx = max(
            range(len(candidates)),
            key=lambda idx: (len(candidates[idx][1] & remaining), candidates[idx][0]),
        )
        newly_covered = candidates[best_idx][1] & remaining
        if not newly_covered:
            break
        remaining -= newly_covered
        used.append(candidates[best_idx][0])
        candidates.pop(best_idx)
    return len(used), used


def group_values(labels: dict[str, str]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = defaultdict(list)
    for name, label in labels.items():
        groups[label].append(name)
    return dict(groups)


def group_assignments(assignments: list[Assignment], attr: str) -> dict[str, list[Assignment]]:
    groups: dict[str, list[Assignment]] = defaultdict(list)
    for assignment in assignments:
        groups[getattr(assignment, attr)].append(assignment)
    return dict(groups)


def group_objects(objects: list[object], attr: str) -> dict[str, list[object]]:
    groups: dict[str, list[object]] = defaultdict(list)
    for item in objects:
        groups[getattr(item, attr)].append(item)
    return dict(groups)


def pair_count(size: int) -> int:
    return size * (size - 1) // 2


def read_fasta_records(path: Path) -> dict[str, FastaRecord]:
    records: dict[str, FastaRecord] = {}
    name = None
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records[name] = FastaRecord(name, "".join(parts).upper(), parse_metadata(header))
                header = line[1:]
                name = header.split()[0]
                parts = []
            elif name is not None:
                parts.append(line)
    if name is not None:
        records[name] = FastaRecord(name, "".join(parts).upper(), parse_metadata(header))
    return records


def parse_metadata(header: str) -> dict[str, str]:
    metadata = {}
    for field in header.split()[1:]:
        if "=" not in field:
            continue
        key, value = field.split("=", 1)
        metadata[key] = value
    return metadata


def metadata_first(record: FastaRecord, keys: list[str]) -> str | None:
    for key in keys:
        value = record.metadata.get(key)
        if value and value != ".":
            return value
    return None


def kmers(seq: str, k: int) -> set[str]:
    if len(seq) < k:
        return set()
    return {
        canonical_kmer(seq[idx : idx + k])
        for idx in range(len(seq) - k + 1)
        if set(seq[idx : idx + k]) <= {"A", "C", "G", "T"}
    }


def coverage_gap_summary(seq: str, covered_kmers: set[str], k: int) -> dict[str, int | str]:
    if len(seq) < k:
        return empty_gap_summary()
    covered_flags = [
        canonical_kmer(seq[idx : idx + k]) in covered_kmers
        if set(seq[idx : idx + k]) <= {"A", "C", "G", "T"}
        else False
        for idx in range(len(seq) - k + 1)
    ]
    left_missing = 0
    for flag in covered_flags:
        if flag:
            break
        left_missing += 1
    right_missing = 0
    for flag in reversed(covered_flags):
        if flag:
            break
        right_missing += 1
    internal_start = left_missing
    internal_end = len(covered_flags) - right_missing
    internal_missing = sum(1 for flag in covered_flags[internal_start:internal_end] if not flag)
    covered_runs = 0
    previous = False
    for flag in covered_flags:
        if flag and not previous:
            covered_runs += 1
        previous = flag
    missing_runs = flag_runs(covered_flags, wanted=False)
    internal_missing_runs = [
        run for run in missing_runs if run[0] >= internal_start and run[1] <= internal_end
    ]
    return {
        "left_missing_kmers": left_missing,
        "right_missing_kmers": right_missing,
        "internal_missing_kmers": internal_missing,
        "covered_runs": covered_runs,
        "total_kmers": len(covered_flags),
        "internal_missing_spans": format_runs(internal_missing_runs),
        "missing_spans": format_runs(missing_runs),
    }


def empty_gap_summary() -> dict[str, int | str]:
    return {
        "left_missing_kmers": 0,
        "right_missing_kmers": 0,
        "internal_missing_kmers": 0,
        "covered_runs": 0,
        "total_kmers": 0,
        "internal_missing_spans": "",
        "missing_spans": "",
    }


def flag_runs(flags: list[bool], wanted: bool) -> list[tuple[int, int]]:
    runs = []
    start = None
    for idx, flag in enumerate(flags):
        if flag == wanted and start is None:
            start = idx
        elif flag != wanted and start is not None:
            runs.append((start, idx - 1))
            start = None
    if start is not None:
        runs.append((start, len(flags) - 1))
    return runs


def format_runs(runs: list[tuple[int, int]]) -> str:
    return ",".join(f"{start}-{end}" for start, end in runs)


def canonical_kmer(kmer: str) -> str:
    rc = revcomp(kmer)
    return min(kmer, rc)


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


def ratio(numerator: int | float, denominator: int | float) -> float:
    return numerator / denominator if denominator else 0.0


def write_metric_tsv(path: Path, metrics: dict[str, int | float | str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in metrics.items():
            writer.writerow([key, value])


def write_per_record_tsv(
    path: Path,
    assembly_records: dict[str, FastaRecord],
    calls: dict[str, tuple[str, str]],
    assignments: list[Assignment],
) -> None:
    by_record = {assignment.record: assignment for assignment in assignments}
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "record_id",
                "output_gene",
                "output_isoform",
                "assigned",
                "truth_gene",
                "truth_transcript",
                "record_kmer_fraction",
                "transcript_kmer_fraction",
                "shared_kmers",
            ],
            delimiter="\t",
        )
        writer.writeheader()
        for record_id in assembly_records:
            assignment = by_record.get(record_id)
            output_gene, output_isoform = calls[record_id]
            writer.writerow(
                {
                    "record_id": record_id,
                    "output_gene": output_gene,
                    "output_isoform": output_isoform,
                    "assigned": "1" if assignment else "0",
                    "truth_gene": assignment.truth_gene if assignment else "",
                    "truth_transcript": assignment.truth_transcript if assignment else "",
                    "record_kmer_fraction": (
                        f"{assignment.record_fraction:.8f}" if assignment else ""
                    ),
                    "transcript_kmer_fraction": (
                        f"{assignment.transcript_fraction:.8f}" if assignment else ""
                    ),
                    "shared_kmers": assignment.shared_kmers if assignment else "",
                }
            )


def write_split_diagnostics_tsv(
    path: Path,
    assembly_records: dict[str, FastaRecord],
    assignments: list[Assignment],
    truth_records: dict[str, FastaRecord],
    truth_gene: dict[str, str],
    k: int,
) -> None:
    del truth_records
    by_truth_gene = group_assignments(assignments, "truth_gene")
    truth_transcripts_by_gene = group_values(truth_gene)
    with path.open("w", newline="") as handle:
        fieldnames = [
            "truth_gene",
            "truth_transcripts",
            "called_truth_transcripts",
            "output_gene_groups",
            "components",
            "records",
            "split",
            "best_group_transcripts",
            "best_group_fraction",
            "mean_record_fraction",
            "mean_transcript_fraction",
            "max_inter_group_shared_kmers",
            "max_inter_group_shared_kmer_fraction",
            "max_inter_group_terminal_overlap",
            "group_records",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for gene in sorted(truth_transcripts_by_gene):
            gene_assignments = by_truth_gene.get(gene, [])
            output_groups = sorted({assignment.output_gene for assignment in gene_assignments})
            called_transcripts = sorted(
                {assignment.truth_transcript for assignment in gene_assignments}
            )
            components = sorted({component_from_output_gene(group) for group in output_groups})
            group_to_transcripts = defaultdict(set)
            group_to_records = defaultdict(list)
            for assignment in gene_assignments:
                group_to_transcripts[assignment.output_gene].add(
                    assignment.truth_transcript
                )
                group_to_records[assignment.output_gene].append(assignment)
            best_group_transcripts = max(
                (len(transcripts) for transcripts in group_to_transcripts.values()),
                default=0,
            )
            fractions = [
                assignment.record_fraction
                for assignment in gene_assignments
            ]
            transcript_fractions = [
                assignment.transcript_fraction
                for assignment in gene_assignments
            ]
            shared = inter_group_sequence_support(
                assembly_records,
                gene_assignments,
                k,
            )
            writer.writerow(
                {
                    "truth_gene": gene,
                    "truth_transcripts": len(truth_transcripts_by_gene[gene]),
                    "called_truth_transcripts": len(called_transcripts),
                    "output_gene_groups": len(output_groups),
                    "components": ",".join(components),
                    "records": len(gene_assignments),
                    "split": str(len(output_groups) > 1).lower(),
                    "best_group_transcripts": best_group_transcripts,
                    "best_group_fraction": format_float(
                        ratio(best_group_transcripts, len(truth_transcripts_by_gene[gene]))
                    ),
                    "mean_record_fraction": format_float(mean(fractions)),
                    "mean_transcript_fraction": format_float(mean(transcript_fractions)),
                    "max_inter_group_shared_kmers": shared["max_shared_kmers"],
                    "max_inter_group_shared_kmer_fraction": format_float(
                        shared["max_shared_kmer_fraction"]
                    ),
                    "max_inter_group_terminal_overlap": shared[
                        "max_terminal_overlap"
                    ],
                    "group_records": format_group_records(group_to_records),
                }
            )


def write_coverage_hit_diagnostics_tsv(
    path: Path,
    assembly_records: dict[str, FastaRecord],
    calls: dict[str, tuple[str, str]],
    truth_records: dict[str, FastaRecord],
    truth_gene: dict[str, str],
    truth_kmers: dict[str, set[str]],
    k: int,
    min_transcript_fraction: float,
) -> None:
    rows = coverage_hit_group_rows(
        assembly_records,
        calls,
        truth_gene,
        truth_kmers,
        truth_records,
        k,
        min_transcript_fraction,
    )
    fieldnames = [
        "output_gene",
        "records",
        "record_ids",
        "supported_transcripts",
        "supported_genes",
        "supported_transcript_count",
        "supported_gene_count",
        "pure",
        "merged",
        "min_transcript_fraction",
        "mean_supported_transcript_fraction",
        "mean_min_cover_records_per_supported_transcript",
        "single_record_supported_transcript_fraction",
        "supported_transcript_fractions",
        "supported_transcript_min_cover_records",
        "supported_transcript_min_cover_record_ids",
        "top_transcript_fractions",
        "top_transcript_gaps",
        "contributing_records",
        "top_transcript_contributing_records",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            supported_transcripts = sorted(row["supported_transcripts"])
            supported_genes = sorted(row["supported_genes"])
            supported_fractions: dict[str, float] = row["supported_transcript_fractions"]
            supported_min_cover_records: dict[str, int] = row[
                "supported_transcript_min_cover_records"
            ]
            all_fractions: dict[str, tuple[float, int, list[str], int, list[str], dict[str, int]]] = row[
                "all_transcript_fractions"
            ]
            supported_cover_counts = [
                supported_min_cover_records[transcript]
                for transcript in supported_transcripts
            ]
            writer.writerow(
                {
                    "output_gene": row["output_gene"],
                    "records": len(row["records"]),
                    "record_ids": ",".join(row["records"]),
                    "supported_transcripts": ",".join(supported_transcripts),
                    "supported_genes": ",".join(supported_genes),
                    "supported_transcript_count": len(supported_transcripts),
                    "supported_gene_count": len(supported_genes),
                    "pure": str(row["pure"]).lower(),
                    "merged": str(row["merged"]).lower(),
                    "min_transcript_fraction": format_float(min_transcript_fraction),
                    "mean_supported_transcript_fraction": format_float(
                        mean(list(supported_fractions.values()))
                    ),
                    "mean_min_cover_records_per_supported_transcript": format_float(
                        mean(supported_cover_counts)
                    ),
                    "single_record_supported_transcript_fraction": format_float(
                        ratio(
                            sum(1 for count in supported_cover_counts if count <= 1),
                            len(supported_cover_counts),
                        )
                    ),
                    "supported_transcript_fractions": format_transcript_fractions(
                        supported_fractions
                    ),
                    "supported_transcript_min_cover_records": format_transcript_ints(
                        supported_min_cover_records
                    ),
                    "supported_transcript_min_cover_record_ids": format_min_cover_record_ids(
                        all_fractions,
                        supported_transcripts,
                    ),
                    "top_transcript_fractions": format_top_transcript_fractions(
                        all_fractions
                    ),
                    "top_transcript_gaps": format_top_transcript_gaps(all_fractions),
                    "contributing_records": format_contributing_records(
                        all_fractions,
                        supported_transcripts,
                    ),
                    "top_transcript_contributing_records": format_top_contributing_records(
                        all_fractions,
                    ),
                }
            )


def format_transcript_fractions(fractions: dict[str, float]) -> str:
    return ";".join(
        f"{transcript}:{format_float(fraction)}"
        for transcript, fraction in sorted(fractions.items())
    )


def format_transcript_ints(values: dict[str, int]) -> str:
    return ";".join(
        f"{transcript}:{value}"
        for transcript, value in sorted(values.items())
    )


def format_top_transcript_fractions(
    fractions: dict[str, tuple[float, int, list[str], int, list[str], dict[str, int]]],
    limit: int = 8,
) -> str:
    ranked = sorted(
        fractions.items(),
        key=lambda item: (-item[1][0], item[0]),
    )
    return ";".join(
        f"{transcript}:{format_float(fraction)}:{covered_kmers}:cover_records={cover_records}"
        for transcript, (fraction, covered_kmers, _records, cover_records, _cover_ids, _gaps) in ranked[:limit]
    )


def format_top_transcript_gaps(
    fractions: dict[str, tuple[float, int, list[str], int, list[str], dict[str, int]]],
    limit: int = 8,
) -> str:
    ranked = sorted(
        fractions.items(),
        key=lambda item: (-item[1][0], item[0]),
    )
    return ";".join(
        (
            f"{transcript}:left={gaps['left_missing_kmers']}:"
            f"right={gaps['right_missing_kmers']}:"
            f"internal={gaps['internal_missing_kmers']}:"
            f"covered_runs={gaps['covered_runs']}:"
            f"internal_spans={gaps['internal_missing_spans']}"
        )
        for transcript, (_fraction, _covered_kmers, _records, _cover_records, _cover_ids, gaps) in ranked[:limit]
    )


def format_contributing_records(
    fractions: dict[str, tuple[float, int, list[str], int, list[str], dict[str, int]]],
    supported_transcripts: list[str],
) -> str:
    return ";".join(
        f"{transcript}:{','.join(records)}"
        for transcript in supported_transcripts
        for _fraction, _covered_kmers, records, _cover_records, _cover_ids, _gaps in [
            fractions.get(transcript, (0.0, 0, [], 0, [], empty_gap_summary()))
        ]
    )


def format_min_cover_record_ids(
    fractions: dict[str, tuple[float, int, list[str], int, list[str], dict[str, int]]],
    supported_transcripts: list[str],
) -> str:
    return ";".join(
        f"{transcript}:{','.join(cover_ids)}"
        for transcript in supported_transcripts
        for _fraction, _covered_kmers, _records, _cover_records, cover_ids, _gaps in [
            fractions.get(transcript, (0.0, 0, [], 0, [], empty_gap_summary()))
        ]
    )


def format_top_contributing_records(
    fractions: dict[str, tuple[float, int, list[str], int, list[str], dict[str, int]]],
    limit: int = 8,
) -> str:
    ranked = sorted(
        fractions.items(),
        key=lambda item: (-item[1][0], item[0]),
    )
    return ";".join(
        f"{transcript}:{','.join(records)}"
        for transcript, (_fraction, _covered_kmers, records, _cover_records, _cover_ids, _gaps) in ranked[:limit]
    )


def component_from_output_gene(output_gene: str) -> str:
    match = re.match(r"^MinTx_c(\d+)_g\d+$", output_gene)
    if match:
        return f"MinTx_c{match.group(1)}"
    return output_gene


def inter_group_sequence_support(
    assembly_records: dict[str, FastaRecord],
    assignments: list[Assignment],
    k: int,
) -> dict[str, int | float]:
    best_shared = 0
    best_fraction = 0.0
    best_overlap = 0
    for left_idx, left in enumerate(assignments):
        left_seq = assembly_records[left.record].seq
        left_kmers = kmers(left_seq, k)
        for right in assignments[left_idx + 1 :]:
            if left.output_gene == right.output_gene:
                continue
            right_seq = assembly_records[right.record].seq
            right_kmers = kmers(right_seq, k)
            shared = len(left_kmers & right_kmers)
            denom = min(len(left_kmers), len(right_kmers))
            fraction = shared / denom if denom else 0.0
            overlap = max(
                suffix_prefix_overlap(left_seq, right_seq),
                suffix_prefix_overlap(right_seq, left_seq),
            )
            if shared > best_shared:
                best_shared = shared
            if fraction > best_fraction:
                best_fraction = fraction
            if overlap > best_overlap:
                best_overlap = overlap
    return {
        "max_shared_kmers": best_shared,
        "max_shared_kmer_fraction": best_fraction,
        "max_terminal_overlap": best_overlap,
    }


def suffix_prefix_overlap(left: str, right: str) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, 0, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def format_group_records(group_to_records: dict[str, list[Assignment]]) -> str:
    parts = []
    for group in sorted(group_to_records):
        records = sorted(
            group_to_records[group],
            key=lambda assignment: (assignment.truth_transcript, assignment.record),
        )
        record_text = ",".join(
            (
                f"{assignment.record}:{assignment.truth_transcript}:"
                f"{format_float(assignment.record_fraction)}/"
                f"{format_float(assignment.transcript_fraction)}"
            )
            for assignment in records
        )
        parts.append(f"{group}={record_text}")
    return ";".join(parts)


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
