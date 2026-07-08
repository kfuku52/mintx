#!/usr/bin/env python3
"""Evaluate an assembly against MinTx simulated transcript truth."""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
from difflib import SequenceMatcher
from pathlib import Path


class FastaRecord:
    def __init__(self, name: str, seq: str, metadata: dict[str, str]):
        self.name = name
        self.seq = seq
        self.metadata = metadata


class AssemblyHit:
    def __init__(self, record: str, start: int, end: int, orientation: str):
        self.record = record
        self.start = start
        self.end = end
        self.orientation = orientation


class RecordKmerProfile:
    def __init__(
        self,
        record_kmers: set[str],
        transcript_hits: list[tuple[str, float, int]],
        gene_hits: set[str],
        copy_group_hits: set[str],
        best_record_fraction: float,
    ):
        self.record_kmers = record_kmers
        self.transcript_hits = transcript_hits
        self.gene_hits = gene_hits
        self.copy_group_hits = copy_group_hits
        self.best_record_fraction = best_record_fraction


@dataclass(frozen=True)
class ExactBlockSupport:
    block_bases: int = 0
    transcript_fraction: float = 0.0
    record_fraction: float = 0.0
    record_trim_left_bases: int = 0
    record_trim_right_bases: int = 0
    truth_left_gap_bases: int = 0
    truth_right_gap_bases: int = 0
    orientation: str = ""


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True, help="truth transcript FASTA")
    parser.add_argument("--assembly", required=True, help="assembled FASTA")
    parser.add_argument("--out", required=True, help="metrics TSV")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--full-threshold", type=float, default=0.9)
    parser.add_argument(
        "--per-transcript-out",
        help="optional TSV with transcript-level interval/k-mer coverage and hit details",
    )
    parser.add_argument(
        "--per-record-out",
        help="optional TSV with assembly-record truth containment and hit details",
    )
    parser.add_argument(
        "--record-kmer-hit-min-fraction",
        type=float,
        default=0.20,
        help=(
            "minimum fraction of an assembly record's canonical k-mers that must hit a truth "
            "transcript for that transcript to count as a per-record k-mer hit"
        ),
    )
    args = parser.parse_args()
    if args.record_kmer_hit_min_fraction < 0.0 or args.record_kmer_hit_min_fraction > 1.0:
        parser.error("--record-kmer-hit-min-fraction must be between 0 and 1")

    truth_records = read_fasta_records(Path(args.truth))
    truth = {name: record.seq for name, record in truth_records.items()}
    assembly = read_fasta(Path(args.assembly))
    truth_gene = {
        name: metadata_first(record, ["gene_id", "gene"]) or name
        for name, record in truth_records.items()
    }
    truth_copy_group = {
        name: metadata_first(record, ["copy_group", "paralog_group", "gene_family"]) or name
        for name, record in truth_records.items()
    }
    truth_fragment_count = {
        name: metadata_int(record, ["fragment_count", "fragments"], 0)
        for name, record in truth_records.items()
    }
    truth_expression_weight = {
        name: metadata_float(record, ["expression_weight", "expression"], 0.0)
        for name, record in truth_records.items()
    }

    truth_kmers_by_tx = {name: kmers(seq, args.k) for name, seq in truth.items()}
    truth_kmers = set().union(*truth_kmers_by_tx.values()) if truth_kmers_by_tx else set()
    asm_kmers = set().union(*(kmers(seq, args.k) for seq in assembly.values())) if assembly else set()

    covered = {name: [] for name in truth}
    transcript_hits = {name: [] for name in truth}
    assembly_record_hits: dict[str, list[tuple[str, int, int, str]]] = {}
    contained_contigs = 0
    rc_contained_contigs = 0
    for record, seq in assembly.items():
        # Shared exons can make one contained contig valid evidence for several isoforms.
        hits, orientation = find_record_hits_in_truth(seq, truth)
        assembly_record_hits[record] = [
            (tx_name, start, end, orientation) for tx_name, start, end in hits
        ]
        if hits and orientation == "+":
            contained_contigs += 1
        elif hits and orientation == "-":
            rc_contained_contigs += 1
        for tx_name, start, end in hits:
            covered[tx_name].append((start, end))
            transcript_hits[tx_name].append(AssemblyHit(record, start, end, orientation))

    truth_containment_hits = {
        name: find_truth_in_assembly(seq, assembly) for name, seq in truth.items()
    }
    truth_contained_in_assembly = {
        name: bool(hits) for name, hits in truth_containment_hits.items()
    }
    truth_exact_path_hits = find_truth_exact_paths(truth, assembly)
    truth_exact_path = {name: bool(hits) for name, hits in truth_exact_path_hits.items()}
    assembly_truth_containment = find_truths_contained_by_records(assembly, truth)
    path_full_records = sum(1 for hits in assembly_truth_containment.values() if hits)
    path_truth_supported_records = sum(
        1
        for record in assembly
        if assembly_record_hits.get(record) or assembly_truth_containment.get(record)
    )
    path_chimeric_records = len(assembly) - path_truth_supported_records
    coverage_fracs = {
        name: interval_coverage(intervals, len(truth[name])) for name, intervals in covered.items()
    }
    full_recovered = sum(1 for frac in coverage_fracs.values() if frac >= args.full_threshold)
    interval_covered = sum(1 for frac in coverage_fracs.values() if frac > 0.0)
    partial_interval = sum(
        1 for frac in coverage_fracs.values() if 0.0 < frac < args.full_threshold
    )
    high_partial_interval = sum(
        1 for frac in coverage_fracs.values() if 0.75 <= frac < args.full_threshold
    )
    mid_partial_interval = sum(
        1 for frac in coverage_fracs.values() if 0.50 <= frac < min(0.75, args.full_threshold)
    )
    low_partial_interval = sum(
        1 for frac in coverage_fracs.values() if 0.0 < frac < min(0.50, args.full_threshold)
    )
    interval_coverage_threshold_metrics = interval_threshold_metrics(
        coverage_fracs, len(truth), (0.25, 0.50, 0.75)
    )
    single_record_coverage_fracs = {
        name: single_record_coverage_fraction(
            transcript_hits[name],
            len(seq),
            truth_contained_in_assembly[name],
        )
        for name, seq in truth.items()
    }
    single_record_coverage_threshold_metrics = coverage_threshold_metrics(
        single_record_coverage_fracs,
        len(truth),
        (0.25, 0.50, 0.75, args.full_threshold),
        "single_record_covered",
    )
    single_record_full = sum(
        frac >= args.full_threshold for frac in single_record_coverage_fracs.values()
    )
    mean_tx_coverage = sum(coverage_fracs.values()) / len(coverage_fracs) if coverage_fracs else 0.0
    mean_single_record_coverage = (
        sum(single_record_coverage_fracs.values()) / len(single_record_coverage_fracs)
        if single_record_coverage_fracs
        else 0.0
    )
    kmer_coverage_fracs = {
        name: kmer_coverage(seq, asm_kmers, args.k) for name, seq in truth.items()
    }
    full_kmer_recovered = sum(
        1 for frac in kmer_coverage_fracs.values() if frac >= args.full_threshold
    )
    full_kmer_not_full_interval = sum(
        1
        for name in truth
        if kmer_coverage_fracs[name] >= args.full_threshold
        and coverage_fracs[name] < args.full_threshold
    )
    missing_interval_full_kmer = sum(
        1
        for name in truth
        if not covered[name] and kmer_coverage_fracs[name] >= args.full_threshold
    )
    partial_interval_full_kmer = sum(
        1
        for name in truth
        if covered[name]
        and coverage_fracs[name] < args.full_threshold
        and kmer_coverage_fracs[name] >= args.full_threshold
    )
    largest_gaps = [gap_stats(covered[name], len(seq))[4] for name, seq in truth.items()]
    mean_largest_gap = sum(largest_gaps) / len(largest_gaps) if largest_gaps else 0.0
    mean_tx_kmer_coverage = (
        sum(kmer_coverage_fracs.values()) / len(kmer_coverage_fracs)
        if kmer_coverage_fracs
        else 0.0
    )
    fragment_metrics = summarize_fragment_metrics(
        truth,
        truth_fragment_count,
        coverage_fracs,
        kmer_coverage_fracs,
        truth_contained_in_assembly,
        args.full_threshold,
    )
    expression_metrics = summarize_weighted_truth_metrics(
        "expression",
        truth,
        truth_expression_weight,
        coverage_fracs,
        kmer_coverage_fracs,
        truth_contained_in_assembly,
        args.full_threshold,
    )
    gene_metrics = summarize_gene_metrics(
        truth,
        truth_gene,
        truth_copy_group,
        coverage_fracs,
        kmer_coverage_fracs,
        asm_kmers,
        args.k,
        args.full_threshold,
    )
    copy_ambiguous_records = count_copy_ambiguous_records(assembly, truth, truth_copy_group)
    transcript_kmer_support: dict[str, tuple[str, float, float, int]] = {}
    record_kmer_profiles = {
        record: build_record_kmer_profile(
            record,
            seq,
            truth_kmers_by_tx,
            truth_gene,
            truth_copy_group,
            args.k,
            args.record_kmer_hit_min_fraction,
            transcript_kmer_support,
        )
        for record, seq in assembly.items()
    }
    kmer_mixing_metrics = summarize_record_kmer_mixing(
        record_kmer_profiles, assembly_record_hits
    )
    uncontained_kmer_metrics = summarize_uncontained_kmer_support(
        assembly,
        assembly_record_hits,
        truth_kmers,
        args.k,
    )

    rows = {
        "truth_transcripts": len(truth),
        "assembly_records": len(assembly),
        "truth_bases": sum(map(len, truth.values())),
        "assembly_bases": sum(map(len, assembly.values())),
        "truth_kmers": len(truth_kmers),
        "assembly_kmers": len(asm_kmers),
        "kmer_recall": ratio(len(truth_kmers & asm_kmers), len(truth_kmers)),
        "kmer_precision": ratio(len(truth_kmers & asm_kmers), len(asm_kmers)),
        "contained_contigs": contained_contigs,
        "reverse_complement_contigs": rc_contained_contigs,
        "uncontained_contigs": len(assembly) - contained_contigs - rc_contained_contigs,
        "truth_containing_contigs": sum(
            1 for hits in assembly_truth_containment.values() if hits
        ),
        "contained_contig_fraction": ratio(contained_contigs + rc_contained_contigs, len(assembly)),
        "truth_containing_contig_fraction": ratio(
            sum(1 for hits in assembly_truth_containment.values() if hits), len(assembly)
        ),
        "record_inflation": ratio(len(assembly), len(truth)),
        "base_inflation": ratio(sum(map(len, assembly.values())), sum(map(len, truth.values()))),
        "path_exact_transcripts": sum(truth_exact_path.values()),
        "path_exact_recall": ratio(sum(truth_exact_path.values()), len(truth)),
        "path_full_transcripts": sum(truth_contained_in_assembly.values()),
        "path_full_recall": ratio(sum(truth_contained_in_assembly.values()), len(truth)),
        "path_full_records": path_full_records,
        "path_full_record_fraction": ratio(path_full_records, len(assembly)),
        "path_full_record_inflation": ratio(path_full_records, len(truth)),
        "path_isoform_inflation": ratio(len(assembly), len(truth)),
        "path_chimeric_records": path_chimeric_records,
        "path_chimeric_rate": ratio(path_chimeric_records, len(assembly)),
        "full_transcript_recall": ratio(full_recovered, len(truth)),
        "interval_covered_transcripts": interval_covered,
        "interval_covered_recall": ratio(interval_covered, len(truth)),
        "partial_or_full_transcripts": interval_covered,
        "partial_or_full_transcript_recall": ratio(interval_covered, len(truth)),
        "partial_interval_transcripts": partial_interval,
        "partial_interval_recall": ratio(partial_interval, len(truth)),
        "high_partial_interval_transcripts": high_partial_interval,
        "high_partial_interval_recall": ratio(high_partial_interval, len(truth)),
        "mid_partial_interval_transcripts": mid_partial_interval,
        "mid_partial_interval_recall": ratio(mid_partial_interval, len(truth)),
        "low_partial_interval_transcripts": low_partial_interval,
        "low_partial_interval_recall": ratio(low_partial_interval, len(truth)),
        **interval_coverage_threshold_metrics,
        "mean_transcript_coverage": mean_tx_coverage,
        **single_record_coverage_threshold_metrics,
        "single_record_full_transcripts": single_record_full,
        "single_record_full_recall": ratio(single_record_full, len(truth)),
        "mean_single_record_coverage": mean_single_record_coverage,
        "full_transcript_kmer_recall": ratio(full_kmer_recovered, len(truth)),
        "mean_transcript_kmer_coverage": mean_tx_kmer_coverage,
        "truth_contained_in_assembly_transcripts": sum(truth_contained_in_assembly.values()),
        "truth_contained_in_assembly_recall": ratio(
            sum(truth_contained_in_assembly.values()), len(truth)
        ),
        "full_interval_or_truth_contained_recall": ratio(
            sum(
                coverage_fracs[name] >= args.full_threshold or truth_contained_in_assembly[name]
                for name in truth
            ),
            len(truth),
        ),
        "full_kmer_not_full_interval_transcripts": full_kmer_not_full_interval,
        "missing_interval_full_kmer_transcripts": missing_interval_full_kmer,
        "partial_interval_full_kmer_transcripts": partial_interval_full_kmer,
        "mean_largest_gap_bases": mean_largest_gap,
        **fragment_metrics,
        **expression_metrics,
        **gene_metrics,
        "copy_ambiguous_records": copy_ambiguous_records,
        "copy_ambiguous_record_fraction": ratio(copy_ambiguous_records, len(assembly)),
        "record_kmer_hit_min_fraction": args.record_kmer_hit_min_fraction,
        **kmer_mixing_metrics,
        **uncontained_kmer_metrics,
    }

    with Path(args.out).open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        for key, value in rows.items():
            writer.writerow([key, value])
    if args.per_transcript_out:
        write_per_transcript_tsv(
            Path(args.per_transcript_out),
            truth_records,
            truth,
            truth_gene,
            truth_copy_group,
            covered,
            transcript_hits,
            coverage_fracs,
            single_record_coverage_fracs,
            kmer_coverage_fracs,
            truth_exact_path,
            truth_contained_in_assembly,
            truth_containment_hits,
            transcript_kmer_support,
            assembly,
            args.full_threshold,
        )
    if args.per_record_out:
        write_per_record_tsv(
            Path(args.per_record_out),
            assembly,
            truth,
            truth_gene,
            truth_copy_group,
            assembly_record_hits,
            assembly_truth_containment,
            truth_kmers,
            truth_kmers_by_tx,
            record_kmer_profiles,
            args.k,
        )
    return 0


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


def metadata_int(record: FastaRecord, keys: list[str], default: int = 0) -> int:
    value = metadata_first(record, keys)
    if value is None:
        return default
    try:
        parsed = int(value)
    except ValueError:
        return default
    return parsed if parsed >= 0 else default


def metadata_float(record: FastaRecord, keys: list[str], default: float = 0.0) -> float:
    value = metadata_first(record, keys)
    if value is None:
        return default
    try:
        parsed = float(value)
    except ValueError:
        return default
    if parsed != parsed or parsed < 0 or parsed in {float("inf"), float("-inf")}:
        return default
    return parsed


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name = None
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                records[name] = []
            elif name is not None:
                records[name].append(line.upper())
    return {name: "".join(parts) for name, parts in records.items()}


def kmers(seq: str, k: int) -> set[str]:
    if len(seq) < k:
        return set()
    return {
        canonical_kmer(seq[i : i + k])
        for i in range(len(seq) - k + 1)
        if set(seq[i : i + k]) <= {"A", "C", "G", "T"}
    }


def canonical_kmer(kmer: str) -> str:
    rc = revcomp(kmer)
    return min(kmer, rc)


def kmer_coverage(seq: str, assembly_kmers: set[str], k: int) -> float:
    truth_kmers = kmers(seq, k)
    return ratio(len(truth_kmers & assembly_kmers), len(truth_kmers))


def find_all_in_truth(seq: str, truth: dict[str, str]) -> list[tuple[str, int, int]]:
    hits = []
    for name, tx in truth.items():
        start = tx.find(seq)
        if start >= 0:
            hits.append((name, start, start + len(seq)))
    return hits


def find_record_hits_in_truth(
    seq: str, truth: dict[str, str]
) -> tuple[list[tuple[str, int, int]], str]:
    hits = find_all_in_truth(seq, truth)
    if hits:
        return hits, "+"
    hits = find_all_in_truth(revcomp(seq), truth)
    if hits:
        return hits, "-"
    return [], "."


def find_truth_in_assembly(seq: str, assembly: dict[str, str]) -> list[AssemblyHit]:
    hits = []
    for record, assembled in assembly.items():
        start = assembled.find(seq)
        if start >= 0:
            hits.append(AssemblyHit(record, start, start + len(seq), "+"))
    if hits:
        return hits
    rc = revcomp(seq)
    for record, assembled in assembly.items():
        start = assembled.find(rc)
        if start >= 0:
            hits.append(AssemblyHit(record, start, start + len(seq), "-"))
    return hits


def find_truths_contained_by_records(
    assembly: dict[str, str], truth: dict[str, str]
) -> dict[str, list[tuple[str, str]]]:
    contained = {record: [] for record in assembly}
    for record, seq in assembly.items():
        for name, tx in truth.items():
            if tx in seq:
                contained[record].append((name, "+"))
            elif revcomp(tx) in seq:
                contained[record].append((name, "-"))
    return contained


def find_truth_exact_paths(
    truth: dict[str, str], assembly: dict[str, str]
) -> dict[str, list[AssemblyHit]]:
    exact = {name: [] for name in truth}
    for name, tx in truth.items():
        rc = revcomp(tx)
        for record, seq in assembly.items():
            if seq == tx:
                exact[name].append(AssemblyHit(record, 0, len(tx), "+"))
            elif seq == rc:
                exact[name].append(AssemblyHit(record, 0, len(tx), "-"))
    return exact


def summarize_gene_metrics(
    truth: dict[str, str],
    truth_gene: dict[str, str],
    truth_copy_group: dict[str, str],
    coverage_fracs: dict[str, float],
    kmer_coverage_fracs: dict[str, float],
    assembly_kmers: set[str],
    k: int,
    full_threshold: float,
) -> dict[str, float | int]:
    genes = group_names(truth_gene)
    copy_groups = {
        group: names for group, names in group_names(truth_copy_group).items() if len(names) > 1
    }
    full_by_tx = {name: coverage_fracs[name] >= full_threshold for name in truth}
    full_kmer_by_tx = {name: kmer_coverage_fracs[name] >= full_threshold for name in truth}

    duplicate_transcripts = sorted({name for names in copy_groups.values() for name in names})
    copy_specific_total = 0
    copy_specific_recovered = 0
    copy_specific_full = 0
    copy_specific_with_markers = 0
    for names in copy_groups.values():
        group_kmers = {name: kmers(truth[name], k) for name in names}
        for name in names:
            other_kmers = set().union(
                *(kmers_for_tx for other, kmers_for_tx in group_kmers.items() if other != name)
            )
            diagnostic = group_kmers[name] - other_kmers
            if not diagnostic:
                continue
            recovered = len(diagnostic & assembly_kmers)
            copy_specific_total += len(diagnostic)
            copy_specific_recovered += recovered
            copy_specific_with_markers += 1
            if recovered / len(diagnostic) >= full_threshold:
                copy_specific_full += 1

    return {
        "truth_genes": len(genes),
        "gene_full_recall": ratio(
            sum(any(full_by_tx[name] for name in names) for names in genes.values()), len(genes)
        ),
        "gene_full_kmer_recall": ratio(
            sum(any(full_kmer_by_tx[name] for name in names) for names in genes.values()),
            len(genes),
        ),
        "duplicate_copy_groups": len(copy_groups),
        "duplicate_transcripts": len(duplicate_transcripts),
        "duplicate_transcript_full_recall": ratio(
            sum(full_by_tx[name] for name in duplicate_transcripts), len(duplicate_transcripts)
        ),
        "duplicate_group_all_full_recall": ratio(
            sum(all(full_by_tx[name] for name in names) for names in copy_groups.values()),
            len(copy_groups),
        ),
        "copy_specific_kmers": copy_specific_total,
        "copy_specific_kmer_recall": ratio(copy_specific_recovered, copy_specific_total),
        "copy_specific_full_kmer_recall": ratio(
            copy_specific_full, copy_specific_with_markers
        ),
        "copy_specific_transcripts_with_markers": copy_specific_with_markers,
    }


def summarize_fragment_metrics(
    truth: dict[str, str],
    fragment_counts: dict[str, int],
    coverage_fracs: dict[str, float],
    kmer_coverage_fracs: dict[str, float],
    truth_contained_in_assembly: dict[str, bool],
    full_threshold: float,
) -> dict[str, float | int]:
    supported = [name for name in truth if fragment_counts.get(name, 0) > 0]
    total_fragments = sum(fragment_counts.values())
    interval_or_contained = {
        name: coverage_fracs[name] >= full_threshold or truth_contained_in_assembly[name]
        for name in truth
    }
    return {
        "truth_observed_fragments": total_fragments,
        "fragment_supported_transcripts": len(supported),
        "fragment_supported_transcript_fraction": ratio(len(supported), len(truth)),
        "fragment_supported_full_transcript_recall": ratio(
            sum(coverage_fracs[name] >= full_threshold for name in supported), len(supported)
        ),
        "fragment_supported_full_transcript_kmer_recall": ratio(
            sum(kmer_coverage_fracs[name] >= full_threshold for name in supported), len(supported)
        ),
        "fragment_weighted_full_transcript_recall": weighted_indicator_mean(
            coverage_fracs,
            fragment_counts,
            full_threshold,
        ),
        "fragment_weighted_full_transcript_kmer_recall": weighted_indicator_mean(
            kmer_coverage_fracs,
            fragment_counts,
            full_threshold,
        ),
        "fragment_weighted_truth_contained_in_assembly_recall": weighted_bool_mean(
            truth_contained_in_assembly,
            fragment_counts,
        ),
        "fragment_weighted_full_interval_or_truth_contained_recall": weighted_bool_mean(
            interval_or_contained,
            fragment_counts,
        ),
        "fragment_weighted_mean_transcript_coverage": weighted_value_mean(
            coverage_fracs,
            fragment_counts,
        ),
        "fragment_weighted_mean_transcript_kmer_coverage": weighted_value_mean(
            kmer_coverage_fracs,
            fragment_counts,
        ),
    }


def summarize_weighted_truth_metrics(
    prefix: str,
    truth: dict[str, str],
    weights: dict[str, float],
    coverage_fracs: dict[str, float],
    kmer_coverage_fracs: dict[str, float],
    truth_contained_in_assembly: dict[str, bool],
    full_threshold: float,
) -> dict[str, float | int]:
    supported = [name for name in truth if weights.get(name, 0.0) > 0.0]
    interval_or_contained = {
        name: coverage_fracs[name] >= full_threshold or truth_contained_in_assembly[name]
        for name in truth
    }
    return {
        f"truth_{prefix}_weight_sum": sum(weights.values()),
        f"{prefix}_weighted_transcripts": len(supported),
        f"{prefix}_weighted_transcript_fraction": ratio(len(supported), len(truth)),
        f"{prefix}_weighted_full_transcript_recall": weighted_indicator_mean(
            coverage_fracs,
            weights,
            full_threshold,
        ),
        f"{prefix}_weighted_full_transcript_kmer_recall": weighted_indicator_mean(
            kmer_coverage_fracs,
            weights,
            full_threshold,
        ),
        f"{prefix}_weighted_truth_contained_in_assembly_recall": weighted_bool_mean(
            truth_contained_in_assembly,
            weights,
        ),
        f"{prefix}_weighted_full_interval_or_truth_contained_recall": weighted_bool_mean(
            interval_or_contained,
            weights,
        ),
        f"{prefix}_weighted_mean_transcript_coverage": weighted_value_mean(
            coverage_fracs,
            weights,
        ),
        f"{prefix}_weighted_mean_transcript_kmer_coverage": weighted_value_mean(
            kmer_coverage_fracs,
            weights,
        ),
    }


def weighted_bool_mean(values: dict[str, bool], weights: dict[str, float]) -> float:
    total = sum(weights.get(name, 0) for name in values)
    if total == 0:
        return 0.0
    recovered = sum(weights.get(name, 0) for name, value in values.items() if value)
    return recovered / total


def weighted_indicator_mean(
    values: dict[str, float], weights: dict[str, float], threshold: float
) -> float:
    total = sum(weights.get(name, 0) for name in values)
    if total == 0:
        return 0.0
    recovered = sum(weights.get(name, 0) for name, value in values.items() if value >= threshold)
    return recovered / total


def weighted_value_mean(values: dict[str, float], weights: dict[str, float]) -> float:
    total = sum(weights.get(name, 0) for name in values)
    if total == 0:
        return 0.0
    return sum(value * weights.get(name, 0) for name, value in values.items()) / total


def group_names(labels: dict[str, str]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = {}
    for name, label in labels.items():
        groups.setdefault(label, []).append(name)
    return groups


def build_record_kmer_profile(
    record: str,
    seq: str,
    truth_kmers_by_tx: dict[str, set[str]],
    truth_gene: dict[str, str],
    truth_copy_group: dict[str, str],
    k: int,
    min_record_fraction: float,
    transcript_kmer_support: dict[str, tuple[str, float, float, int]],
) -> RecordKmerProfile:
    record_kmers = kmers(seq, k)
    transcript_hits: list[tuple[str, float, int]] = []
    best_record_fraction = 0.0
    for name, truth_kmers in truth_kmers_by_tx.items():
        shared = len(record_kmers & truth_kmers)
        record_fraction = ratio(shared, len(record_kmers))
        transcript_fraction = ratio(shared, len(truth_kmers))
        best_record_fraction = max(best_record_fraction, record_fraction)
        candidate = (record, transcript_fraction, record_fraction, shared)
        current = transcript_kmer_support.get(name)
        if shared and (
            current is None or transcript_kmer_support_better(candidate, current)
        ):
            transcript_kmer_support[name] = candidate
        if shared and record_fraction >= min_record_fraction:
            transcript_hits.append((name, record_fraction, shared))
    transcript_hits.sort(key=lambda item: (-item[1], -item[2], item[0]))
    hit_names = [name for name, _, _ in transcript_hits]
    return RecordKmerProfile(
        record_kmers,
        transcript_hits,
        {truth_gene[name] for name in hit_names},
        {truth_copy_group[name] for name in hit_names},
        best_record_fraction,
    )


def transcript_kmer_support_better(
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


def best_kmer_exact_block(record_seq: str, truth_seq: str) -> ExactBlockSupport:
    if not record_seq or not truth_seq:
        return ExactBlockSupport()
    best = ExactBlockSupport()
    for orientation, oriented_record in (("+", record_seq), ("-", revcomp(record_seq))):
        match = SequenceMatcher(
            None, oriented_record, truth_seq, autojunk=False
        ).find_longest_match(0, len(oriented_record), 0, len(truth_seq))
        candidate = ExactBlockSupport(
            block_bases=match.size,
            transcript_fraction=ratio(match.size, len(truth_seq)),
            record_fraction=ratio(match.size, len(oriented_record)),
            record_trim_left_bases=match.a,
            record_trim_right_bases=len(oriented_record) - match.a - match.size,
            truth_left_gap_bases=match.b,
            truth_right_gap_bases=len(truth_seq) - match.b - match.size,
            orientation=orientation if match.size else "",
        )
        if exact_block_support_better(candidate, best):
            best = candidate
    return best


def exact_block_support_better(
    candidate: ExactBlockSupport,
    current: ExactBlockSupport,
) -> bool:
    return (
        candidate.transcript_fraction > current.transcript_fraction
        or (
            candidate.transcript_fraction == current.transcript_fraction
            and candidate.record_fraction > current.record_fraction
        )
        or (
            candidate.transcript_fraction == current.transcript_fraction
            and candidate.record_fraction == current.record_fraction
            and candidate.block_bases > current.block_bases
        )
        or (
            candidate.transcript_fraction == current.transcript_fraction
            and candidate.record_fraction == current.record_fraction
            and candidate.block_bases == current.block_bases
            and candidate.orientation < current.orientation
        )
    )


def summarize_record_kmer_mixing(
    profiles: dict[str, RecordKmerProfile],
    assembly_record_hits: dict[str, list[tuple[str, int, int, str]]],
) -> dict[str, float | int]:
    multi_gene = [record for record, profile in profiles.items() if len(profile.gene_hits) > 1]
    multi_copy_group = [
        record for record, profile in profiles.items() if len(profile.copy_group_hits) > 1
    ]
    multi_gene_noncontained = [
        record for record in multi_gene if not assembly_record_hits.get(record)
    ]
    multi_copy_group_noncontained = [
        record for record in multi_copy_group if not assembly_record_hits.get(record)
    ]
    chimeric_candidates = sorted(set(multi_gene_noncontained) | set(multi_copy_group_noncontained))
    records = len(profiles)
    return {
        "kmer_multi_gene_records": len(multi_gene),
        "kmer_multi_gene_record_fraction": ratio(len(multi_gene), records),
        "kmer_multi_copy_group_records": len(multi_copy_group),
        "kmer_multi_copy_group_record_fraction": ratio(len(multi_copy_group), records),
        "kmer_multi_gene_noncontained_records": len(multi_gene_noncontained),
        "kmer_multi_gene_noncontained_record_fraction": ratio(
            len(multi_gene_noncontained), records
        ),
        "kmer_multi_copy_group_noncontained_records": len(multi_copy_group_noncontained),
        "kmer_multi_copy_group_noncontained_record_fraction": ratio(
            len(multi_copy_group_noncontained), records
        ),
        "kmer_chimeric_candidate_records": len(chimeric_candidates),
        "kmer_chimeric_candidate_record_fraction": ratio(len(chimeric_candidates), records),
    }


def summarize_uncontained_kmer_support(
    assembly: dict[str, str],
    assembly_record_hits: dict[str, list[tuple[str, int, int, str]]],
    truth_kmers: set[str],
    k: int,
) -> dict[str, float | int]:
    uncontained = [record for record in assembly if not assembly_record_hits.get(record)]
    truth_supported = []
    novel = []
    no_kmers = []
    for record in uncontained:
        record_kmers = kmers(assembly[record], k)
        if not record_kmers:
            no_kmers.append(record)
        elif record_kmers <= truth_kmers:
            truth_supported.append(record)
        else:
            novel.append(record)
    return {
        "uncontained_truth_kmer_supported_contigs": len(truth_supported),
        "uncontained_truth_kmer_supported_fraction": ratio(len(truth_supported), len(uncontained)),
        "uncontained_novel_kmer_contigs": len(novel),
        "uncontained_novel_kmer_fraction": ratio(len(novel), len(uncontained)),
        "uncontained_no_kmer_contigs": len(no_kmers),
        "uncontained_no_kmer_fraction": ratio(len(no_kmers), len(uncontained)),
    }


def count_copy_ambiguous_records(
    assembly: dict[str, str], truth: dict[str, str], truth_copy_group: dict[str, str]
) -> int:
    ambiguous = 0
    for seq in assembly.values():
        hits = find_all_in_truth(seq, truth)
        if not hits:
            hits = find_all_in_truth(revcomp(seq), truth)
        group_counts: dict[str, int] = {}
        for name, _, _ in hits:
            group_counts[truth_copy_group[name]] = group_counts.get(truth_copy_group[name], 0) + 1
        if any(count > 1 for count in group_counts.values()):
            ambiguous += 1
    return ambiguous


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTUN", "TGCAAN"))[::-1]


def interval_coverage(intervals: list[tuple[int, int]], length: int) -> float:
    if length == 0:
        return 0.0
    merged = merge_intervals(intervals)
    covered = sum(end - start for start, end in merged)
    return covered / length


def merge_intervals(intervals: list[tuple[int, int]]) -> list[tuple[int, int]]:
    if not intervals:
        return []
    intervals = sorted(intervals)
    merged = []
    for start, end in intervals:
        if not merged or start > merged[-1][1]:
            merged.append([start, end])
        else:
            merged[-1][1] = max(merged[-1][1], end)
    return [(start, end) for start, end in merged]


def gap_stats(intervals: list[tuple[int, int]], length: int) -> tuple[int, int, int, int, int]:
    merged = merge_intervals(intervals)
    if length == 0:
        return 0, 0, 0, 0, 0
    covered_bases = sum(end - start for start, end in merged)
    uncovered_bases = max(0, length - covered_bases)
    if not merged:
        return covered_bases, uncovered_bases, length, length, length
    left_gap = merged[0][0]
    right_gap = length - merged[-1][1]
    largest_gap = max(left_gap, right_gap)
    for (_, previous_end), (next_start, _) in zip(merged, merged[1:]):
        largest_gap = max(largest_gap, next_start - previous_end)
    return covered_bases, uncovered_bases, left_gap, right_gap, largest_gap


def write_per_transcript_tsv(
    path: Path,
    truth_records: dict[str, FastaRecord],
    truth: dict[str, str],
    truth_gene: dict[str, str],
    truth_copy_group: dict[str, str],
    covered: dict[str, list[tuple[int, int]]],
    transcript_hits: dict[str, list[AssemblyHit]],
    coverage_fracs: dict[str, float],
    single_record_coverage_fracs: dict[str, float],
    kmer_coverage_fracs: dict[str, float],
    truth_exact_path: dict[str, bool],
    truth_contained_in_assembly: dict[str, bool],
    truth_containment_hits: dict[str, list[AssemblyHit]],
    transcript_kmer_support: dict[str, tuple[str, float, float, int]],
    assembly: dict[str, str],
    full_threshold: float,
) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "transcript",
                "gene_id",
                "copy_group",
                "expression_weight",
                "expression_fraction",
                "fragment_count",
                "fragment_fraction",
                "length",
                "status",
                "partial_completion_class",
                "partial_completion_priority",
                "partial_completion_action",
                "partial_missing_side",
                "interval_coverage",
                "single_record_coverage",
                "kmer_coverage",
                "full_interval",
                "full_kmer",
                "truth_exact_path",
                "truth_contained_in_assembly",
                "hit_contigs",
                "reverse_complement_hit_contigs",
                "truth_containment_hits",
                "best_kmer_record",
                "best_kmer_record_transcript_fraction",
                "best_kmer_record_record_fraction",
                "best_kmer_record_shared_kmers",
                "best_kmer_record_exact_block_bases",
                "best_kmer_record_exact_block_transcript_fraction",
                "best_kmer_record_exact_block_record_fraction",
                "best_kmer_record_trim_left_bases",
                "best_kmer_record_trim_right_bases",
                "best_kmer_record_truth_left_gap_bases",
                "best_kmer_record_truth_right_gap_bases",
                "best_kmer_record_orientation",
                "covered_bases",
                "uncovered_bases",
                "left_gap_bases",
                "right_gap_bases",
                "largest_gap_bases",
                "covered_intervals",
                "hits",
            ]
        )
        for name, seq in truth.items():
            metadata = truth_records[name].metadata
            intervals = covered[name]
            hits = transcript_hits[name]
            interval_frac = coverage_fracs[name]
            single_record_frac = single_record_coverage_fracs[name]
            kmer_frac = kmer_coverage_fracs[name]
            (
                best_kmer_record,
                best_kmer_record_transcript_fraction,
                best_kmer_record_record_fraction,
                best_kmer_record_shared_kmers,
            ) = transcript_kmer_support.get(name, ("", 0.0, 0.0, 0))
            exact_block = best_kmer_exact_block(
                assembly.get(best_kmer_record, ""),
                seq,
            )
            containment_hits = truth_containment_hits[name]
            covered_bases, uncovered_bases, left_gap, right_gap, largest_gap = gap_stats(
                intervals, len(seq)
            )
            partial_class = partial_completion_class(interval_frac, full_threshold)
            internal_gap = max(0, uncovered_bases - left_gap - right_gap)
            partial_side = partial_missing_side(left_gap, right_gap, internal_gap, largest_gap)
            writer.writerow(
                [
                    name,
                    truth_gene[name],
                    truth_copy_group[name],
                    metadata.get("expression_weight", ""),
                    metadata.get("expression_fraction", ""),
                    metadata.get("fragment_count", ""),
                    metadata.get("fragment_fraction", ""),
                    len(seq),
                    transcript_status(interval_frac, full_threshold),
                    partial_class,
                    partial_completion_priority(partial_class),
                    partial_completion_action(partial_class, partial_side, internal_gap),
                    partial_side,
                    interval_frac,
                    single_record_frac,
                    kmer_frac,
                    int(interval_frac >= full_threshold),
                    int(kmer_frac >= full_threshold),
                    int(truth_exact_path[name]),
                    int(truth_contained_in_assembly[name]),
                    len(hits),
                    sum(1 for hit in hits if hit.orientation == "-"),
                    format_hits(containment_hits),
                    best_kmer_record,
                    best_kmer_record_transcript_fraction,
                    best_kmer_record_record_fraction,
                    best_kmer_record_shared_kmers,
                    exact_block.block_bases,
                    exact_block.transcript_fraction,
                    exact_block.record_fraction,
                    exact_block.record_trim_left_bases,
                    exact_block.record_trim_right_bases,
                    exact_block.truth_left_gap_bases,
                    exact_block.truth_right_gap_bases,
                    exact_block.orientation,
                    covered_bases,
                    uncovered_bases,
                    left_gap,
                    right_gap,
                    largest_gap,
                    format_intervals(merge_intervals(intervals)),
                    format_hits(hits),
                ]
            )


def write_per_record_tsv(
    path: Path,
    assembly: dict[str, str],
    truth: dict[str, str],
    truth_gene: dict[str, str],
    truth_copy_group: dict[str, str],
    assembly_record_hits: dict[str, list[tuple[str, int, int, str]]],
    assembly_truth_containment: dict[str, list[tuple[str, str]]],
    truth_kmers: set[str],
    truth_kmers_by_tx: dict[str, set[str]],
    record_kmer_profiles: dict[str, RecordKmerProfile],
    k: int,
) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(
            [
                "record",
                "length",
                "status",
                "contained_in_truth",
                "reverse_complement_contained",
                "contains_truth",
                "hit_transcripts",
                "hit_genes",
                "hit_copy_groups",
                "copy_ambiguous",
                "max_truth_fraction",
                "record_kmers",
                "truth_kmer_hits",
                "novel_kmers",
                "truth_kmer_precision",
                "uncontained_truth_kmer_supported",
                "best_truth_kmer_transcript",
                "best_truth_kmer_coverage",
                "best_truth_record_kmer_fraction",
                "kmer_hit_transcripts",
                "kmer_hit_genes",
                "kmer_hit_copy_groups",
                "kmer_multi_gene",
                "kmer_multi_copy_group",
                "kmer_hit_transcript_names",
                "kmer_hit_gene_names",
                "kmer_hit_copy_group_names",
                "contained_truth_transcripts",
                "hits",
            ]
        )
        for record, seq in assembly.items():
            hits = assembly_record_hits.get(record, [])
            contained_truths = assembly_truth_containment.get(record, [])
            hit_transcripts = sorted({name for name, _, _, _ in hits})
            hit_genes = sorted({truth_gene[name] for name in hit_transcripts})
            hit_copy_groups = sorted({truth_copy_group[name] for name in hit_transcripts})
            group_counts: dict[str, int] = {}
            for name in hit_transcripts:
                group = truth_copy_group[name]
                group_counts[group] = group_counts.get(group, 0) + 1
            max_truth_fraction = max(
                (len(seq) / len(truth[name]) for name in hit_transcripts if truth[name]),
                default=0.0,
            )
            record_kmers = kmers(seq, k)
            truth_kmer_hits = len(record_kmers & truth_kmers)
            novel_kmers = len(record_kmers - truth_kmers)
            best_truth_name, best_truth_coverage = best_truth_kmer_hit(
                record_kmers, truth_kmers_by_tx
            )
            kmer_profile = record_kmer_profiles[record]
            contained_in_truth = bool(hits)
            reverse_contained = any(orientation == "-" for _, _, _, orientation in hits)
            contains_truth = bool(contained_truths)
            uncontained_truth_kmer_supported = (
                not contained_in_truth and bool(record_kmers) and novel_kmers == 0
            )
            writer.writerow(
                [
                    record,
                    len(seq),
                    record_status(contained_in_truth, contains_truth),
                    int(contained_in_truth),
                    int(reverse_contained),
                    int(contains_truth),
                    len(hit_transcripts),
                    len(hit_genes),
                    len(hit_copy_groups),
                    int(any(count > 1 for count in group_counts.values())),
                    max_truth_fraction,
                    len(record_kmers),
                    truth_kmer_hits,
                    novel_kmers,
                    ratio(truth_kmer_hits, len(record_kmers)),
                    int(uncontained_truth_kmer_supported),
                    best_truth_name,
                    best_truth_coverage,
                    kmer_profile.best_record_fraction,
                    len(kmer_profile.transcript_hits),
                    len(kmer_profile.gene_hits),
                    len(kmer_profile.copy_group_hits),
                    int(len(kmer_profile.gene_hits) > 1),
                    int(len(kmer_profile.copy_group_hits) > 1),
                    format_record_kmer_hits(kmer_profile.transcript_hits),
                    ",".join(sorted(kmer_profile.gene_hits)),
                    ",".join(sorted(kmer_profile.copy_group_hits)),
                    format_contained_truths(contained_truths),
                    format_record_hits(hits),
                ]
            )


def best_truth_kmer_hit(
    record_kmers: set[str], truth_kmers_by_tx: dict[str, set[str]]
) -> tuple[str, float]:
    best_name = ""
    best_coverage = 0.0
    for name, truth_kmers in truth_kmers_by_tx.items():
        coverage = ratio(len(record_kmers & truth_kmers), len(truth_kmers))
        if coverage > best_coverage:
            best_name = name
            best_coverage = coverage
    return best_name, best_coverage


def record_status(contained_in_truth: bool, contains_truth: bool) -> str:
    if contained_in_truth:
        return "truth_contained"
    if contains_truth:
        return "contains_truth"
    return "uncontained"


def transcript_status(interval_frac: float, full_threshold: float) -> str:
    if interval_frac >= full_threshold:
        return "full"
    if interval_frac > 0.0:
        return "partial"
    return "missing"


def partial_completion_class(interval_frac: float, full_threshold: float) -> str:
    if interval_frac >= full_threshold:
        return "full"
    if interval_frac >= 0.75:
        return "high_partial"
    if interval_frac >= 0.50:
        return "mid_partial"
    if interval_frac > 0.0:
        return "low_partial"
    return "missing"


def partial_completion_priority(partial_class: str) -> int:
    priorities = {
        "high_partial": 1,
        "mid_partial": 2,
        "low_partial": 3,
    }
    return priorities.get(partial_class, 0)


def partial_missing_side(
    left_gap: int, right_gap: int, internal_gap: int, largest_gap: int
) -> str:
    if internal_gap > 0 and (left_gap > 0 or right_gap > 0):
        return "mixed"
    if internal_gap > 0:
        return "internal"
    if left_gap > 0 and right_gap > 0:
        if left_gap == largest_gap and right_gap == largest_gap:
            return "both"
        if left_gap == largest_gap:
            return "left"
        if right_gap == largest_gap:
            return "right"
        return "both"
    if left_gap > 0:
        return "left"
    if right_gap > 0:
        return "right"
    return ""


def partial_completion_action(
    partial_class: str, missing_side: str, internal_gap: int
) -> str:
    if partial_class in {"full", "missing"}:
        return "none"
    if missing_side == "mixed":
        return "extend_mixed_then_stitch"
    if missing_side == "internal" or internal_gap > 0:
        return "stitch_or_bridge_internal"
    if missing_side in {"left", "right", "both"}:
        return f"extend_{missing_side}"
    return "inspect_partial"


def format_intervals(intervals: list[tuple[int, int]]) -> str:
    return ";".join(f"{start}-{end}" for start, end in intervals)


def format_hits(hits: list[AssemblyHit]) -> str:
    return ";".join(
        f"{hit.record}:{hit.start}-{hit.end}:{hit.orientation}"
        for hit in sorted(hits, key=lambda hit: (hit.start, hit.end, hit.record, hit.orientation))
    )


def format_record_hits(hits: list[tuple[str, int, int, str]]) -> str:
    return ";".join(
        f"{name}:{start}-{end}:{orientation}"
        for name, start, end, orientation in sorted(hits)
    )


def format_contained_truths(hits: list[tuple[str, str]]) -> str:
    return ";".join(f"{name}:{orientation}" for name, orientation in sorted(hits))


def format_record_kmer_hits(hits: list[tuple[str, float, int]]) -> str:
    return ";".join(f"{name}:{fraction:.6g}:{shared}" for name, fraction, shared in hits)


def single_record_coverage_fraction(
    hits: list[AssemblyHit], truth_len: int, truth_contained: bool
) -> float:
    if truth_contained:
        return 1.0
    return max((ratio(hit.end - hit.start, truth_len) for hit in hits), default=0.0)


def interval_threshold_metrics(
    coverage_fracs: dict[str, float], transcript_count: int, thresholds: tuple[float, ...]
) -> dict[str, float | int]:
    return coverage_threshold_metrics(
        coverage_fracs, transcript_count, thresholds, "interval_covered"
    )


def coverage_threshold_metrics(
    coverage_fracs: dict[str, float],
    transcript_count: int,
    thresholds: tuple[float, ...],
    prefix: str,
) -> dict[str, float | int]:
    metrics: dict[str, float | int] = {}
    for threshold in thresholds:
        label = f"{int(round(threshold * 100)):02d}"
        count = sum(1 for frac in coverage_fracs.values() if frac >= threshold)
        metrics[f"{prefix}_{label}_transcripts"] = count
        metrics[f"{prefix}_{label}_recall"] = ratio(count, transcript_count)
    return metrics


def ratio(num: int, den: int) -> float:
    return num / den if den else 0.0


if __name__ == "__main__":
    raise SystemExit(main())
