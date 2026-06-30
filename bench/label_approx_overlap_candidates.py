#!/usr/bin/env python3
"""Annotate approximate-overlap candidate diagnostics with truth labels."""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path


DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")
LABEL_FIELDS = [
    "candidate_len",
    "candidate_truth_class",
    "candidate_truth_safe",
    "contained",
    "contained_orientation",
    "contained_transcripts",
    "contained_genes",
    "contained_copy_groups",
    "kmer_count",
    "truth_kmer_precision",
    "best_truth_kmer_record_fraction",
    "best_truth_kmer_transcript_coverage",
    "kmer_hit_transcripts",
    "kmer_hit_genes",
    "kmer_hit_copy_groups",
    "kmer_multi_gene",
    "kmer_multi_copy_group",
]


class FastaRecord:
    def __init__(self, name: str, seq: str, metadata: dict[str, str]):
        self.name = name
        self.seq = seq
        self.metadata = metadata


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True, help="truth transcript FASTA")
    parser.add_argument("--candidates", required=True, help="approx-overlap candidate TSV")
    parser.add_argument("--out", help="write labeled TSV here instead of stdout")
    parser.add_argument("-k", type=int, default=25, help="k-mer size for mixing labels")
    parser.add_argument(
        "--sequence-column",
        default="candidate_sequence",
        help="candidate TSV column containing the hypothetical joined sequence",
    )
    parser.add_argument(
        "--record-kmer-hit-min-fraction",
        type=float,
        default=0.20,
        help="minimum candidate-kmer fraction for transcript/gene k-mer hit labels",
    )
    args = parser.parse_args()
    if args.k <= 0:
        parser.error("-k must be positive")
    if not 0.0 <= args.record_kmer_hit_min_fraction <= 1.0:
        parser.error("--record-kmer-hit-min-fraction must be between 0 and 1")

    truth_records = read_fasta_records(Path(args.truth))
    labeled = label_file(
        Path(args.candidates),
        truth_records,
        args.k,
        args.sequence_column,
        args.record_kmer_hit_min_fraction,
    )

    handle = open(args.out, "w", newline="") if args.out else sys.stdout
    try:
        writer = csv.DictWriter(
            handle,
            fieldnames=labeled.fieldnames,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(labeled.rows)
    finally:
        if args.out:
            handle.close()
    return 0


class LabeledRows:
    def __init__(self, fieldnames: list[str], rows: list[dict[str, str]]):
        self.fieldnames = fieldnames
        self.rows = rows


def label_file(
    candidates: Path,
    truth_records: dict[str, FastaRecord],
    k: int,
    sequence_column: str,
    record_kmer_hit_min_fraction: float,
) -> LabeledRows:
    truth = {name: record.seq for name, record in truth_records.items()}
    truth_gene = {
        name: metadata_first(record, ["gene_id", "gene"]) or name
        for name, record in truth_records.items()
    }
    truth_copy_group = {
        name: metadata_first(record, ["copy_group", "paralog_group", "gene_family"]) or name
        for name, record in truth_records.items()
    }
    truth_kmers_by_tx = {name: kmers(seq, k) for name, seq in truth.items()}
    truth_kmers = set().union(*truth_kmers_by_tx.values()) if truth_kmers_by_tx else set()

    with candidates.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        input_fields = list(reader.fieldnames or [])
        rows = []
        for row in reader:
            labels = label_candidate(
                row.get(sequence_column, ""),
                truth,
                truth_gene,
                truth_copy_group,
                truth_kmers_by_tx,
                truth_kmers,
                k,
                record_kmer_hit_min_fraction,
            )
            out_row = dict(row)
            out_row.update(labels)
            rows.append(out_row)

    fieldnames = input_fields + [field for field in LABEL_FIELDS if field not in input_fields]
    return LabeledRows(fieldnames, rows)


def label_candidate(
    seq: str,
    truth: dict[str, str],
    truth_gene: dict[str, str],
    truth_copy_group: dict[str, str],
    truth_kmers_by_tx: dict[str, set[str]],
    truth_kmers: set[str],
    k: int,
    record_kmer_hit_min_fraction: float,
) -> dict[str, str]:
    seq = normalize_seq(seq)
    if not seq:
        return empty_labels("missing_sequence")

    contained_hits, orientation = find_record_hits_in_truth(seq, truth)
    contained_transcripts = sorted(name for name, _, _ in contained_hits)
    contained_genes = sorted({truth_gene[name] for name in contained_transcripts})
    contained_copy_groups = sorted({truth_copy_group[name] for name in contained_transcripts})

    candidate_kmers = kmers(seq, k)
    truth_hits = transcript_kmer_hits(
        candidate_kmers,
        truth_kmers_by_tx,
        record_kmer_hit_min_fraction,
    )
    kmer_hit_transcripts = sorted(name for name, _, _ in truth_hits)
    kmer_hit_genes = sorted({truth_gene[name] for name in kmer_hit_transcripts})
    kmer_hit_copy_groups = sorted({truth_copy_group[name] for name in kmer_hit_transcripts})
    kmer_multi_gene = len(kmer_hit_genes) > 1
    kmer_multi_copy_group = len(kmer_hit_copy_groups) > 1
    truth_kmer_precision = ratio(len(candidate_kmers & truth_kmers), len(candidate_kmers))
    best_record_fraction = max((hit[1] for hit in truth_hits), default=0.0)
    best_truth_coverage = max((hit[2] for hit in truth_hits), default=0.0)

    if contained_hits:
        truth_class = "contained"
        truth_safe = len(contained_genes) <= 1 and len(contained_copy_groups) <= 1
    elif kmer_multi_gene or kmer_multi_copy_group:
        truth_class = "kmer_mixed"
        truth_safe = False
    elif candidate_kmers and truth_kmer_precision > 0.0:
        truth_class = "kmer_supported_single_group"
        truth_safe = True
    else:
        truth_class = "unsupported"
        truth_safe = False

    return {
        "candidate_len": str(len(seq)),
        "candidate_truth_class": truth_class,
        "candidate_truth_safe": bool_tsv(truth_safe),
        "contained": bool_tsv(bool(contained_hits)),
        "contained_orientation": orientation,
        "contained_transcripts": ",".join(contained_transcripts),
        "contained_genes": ",".join(contained_genes),
        "contained_copy_groups": ",".join(contained_copy_groups),
        "kmer_count": str(len(candidate_kmers)),
        "truth_kmer_precision": format_float(truth_kmer_precision),
        "best_truth_kmer_record_fraction": format_float(best_record_fraction),
        "best_truth_kmer_transcript_coverage": format_float(best_truth_coverage),
        "kmer_hit_transcripts": ",".join(kmer_hit_transcripts),
        "kmer_hit_genes": ",".join(kmer_hit_genes),
        "kmer_hit_copy_groups": ",".join(kmer_hit_copy_groups),
        "kmer_multi_gene": bool_tsv(kmer_multi_gene),
        "kmer_multi_copy_group": bool_tsv(kmer_multi_copy_group),
    }


def empty_labels(truth_class: str) -> dict[str, str]:
    labels = {field: "" for field in LABEL_FIELDS}
    labels["candidate_truth_class"] = truth_class
    labels["candidate_truth_safe"] = "0"
    labels["contained"] = "0"
    labels["kmer_multi_gene"] = "0"
    labels["kmer_multi_copy_group"] = "0"
    return labels


def transcript_kmer_hits(
    candidate_kmers: set[str],
    truth_kmers_by_tx: dict[str, set[str]],
    min_record_fraction: float,
) -> list[tuple[str, float, float]]:
    if not candidate_kmers:
        return []
    hits = []
    for name, truth_kmers in truth_kmers_by_tx.items():
        shared = len(candidate_kmers & truth_kmers)
        record_fraction = ratio(shared, len(candidate_kmers))
        if record_fraction >= min_record_fraction:
            hits.append((name, record_fraction, ratio(shared, len(truth_kmers))))
    return hits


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
                    records[name] = FastaRecord(
                        name, "".join(parts).upper(), parse_metadata(header)
                    )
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


def normalize_seq(seq: str) -> str:
    return seq.strip().upper()


def find_record_hits_in_truth(
    seq: str, truth: dict[str, str]
) -> tuple[list[tuple[str, int, int]], str]:
    hits = find_all_in_truth(seq, truth)
    if hits:
        return hits, "+"
    hits = find_all_in_truth(revcomp(seq), truth)
    if hits:
        return hits, "-"
    return [], ""


def find_all_in_truth(seq: str, truth: dict[str, str]) -> list[tuple[str, int, int]]:
    hits = []
    for name, truth_seq in truth.items():
        start = truth_seq.find(seq)
        if start >= 0:
            hits.append((name, start, start + len(seq)))
    return hits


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
    return seq.translate(DNA_COMPLEMENT)[::-1]


def ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def format_float(value: float) -> str:
    return f"{value:.12g}"


def bool_tsv(value: bool) -> str:
    return "1" if value else "0"


if __name__ == "__main__":
    raise SystemExit(main())
