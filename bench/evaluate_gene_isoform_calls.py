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


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True, help="truth transcript FASTA")
    parser.add_argument("--assembly", required=True, help="assembled FASTA")
    parser.add_argument("--tool", required=True, help="assembler/tool name")
    parser.add_argument("--out", required=True, help="metric TSV")
    parser.add_argument("--per-record-out", help="optional record assignment TSV")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument(
        "--min-record-kmer-fraction",
        type=float,
        default=0.20,
        help="minimum record k-mer fraction for assigning a record to truth",
    )
    args = parser.parse_args(argv)
    if not 0.0 <= args.min_record_kmer_fraction <= 1.0:
        parser.error("--min-record-kmer-fraction must be between 0 and 1")

    truth_records = read_fasta_records(Path(args.truth))
    assembly_records = read_fasta_records(Path(args.assembly))
    truth_gene = {
        name: metadata_first(record, ["gene_id", "gene"]) or name
        for name, record in truth_records.items()
    }
    truth_kmers = {name: kmers(record.seq, args.k) for name, record in truth_records.items()}
    calls = {
        name: parse_output_call(name, args.tool)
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
    metrics = summarize(assignments, truth_records, truth_gene, assembly_records, calls)
    metrics["tool_id_parser"] = parser_name(args.tool)
    metrics["min_record_kmer_fraction"] = args.min_record_kmer_fraction
    metrics["k"] = args.k

    write_metric_tsv(Path(args.out), metrics)
    if args.per_record_out:
        write_per_record_tsv(Path(args.per_record_out), assembly_records, calls, assignments)
    return 0


def parse_output_call(record: str, tool: str) -> tuple[str, str]:
    parser = parser_name(tool)
    if parser == "mintx":
        match = re.match(r"^(MinTx_c\d+_g\d+)_i(\d+)(?:\b|$)", record)
        if match:
            return match.group(1), f"{match.group(1)}_i{match.group(2)}"
    if parser == "trinity":
        match = re.match(r"^(.+?_g\d+)_i(\d+)(?:\b|$)", record)
        if match:
            return match.group(1), f"{match.group(1)}_i{match.group(2)}"
    return record, record


def parser_name(tool: str) -> str:
    lowered = tool.lower()
    if lowered.startswith("mintx"):
        return "mintx"
    if lowered == "trinity":
        return "trinity"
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
) -> dict[str, int | float]:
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

    return {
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


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
