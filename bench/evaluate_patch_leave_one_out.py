#!/usr/bin/env python3
"""Evaluate read-bridge patch contribution by leave-one-out removal."""

from __future__ import annotations

import argparse
import csv
import re
import subprocess
import sys
import tempfile
from pathlib import Path


GENE_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i\d+")

PRIMARY_METRIC = "coverage_hit_multi_isoform_gene_complete_call_recall"
SECONDARY_METRIC = "coverage_hit_called_truth_transcript_recall"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True, type=Path)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--workdir", type=Path)
    parser.add_argument("--candidate-tsv", type=Path)
    parser.add_argument("--tool", default="mintx")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--coverage-hit-min-transcript-kmer-fraction", type=float, default=0.95)
    parser.add_argument("--evaluator", type=Path, default=Path(__file__).with_name("evaluate_gene_isoform_calls.py"))
    args = parser.parse_args()

    records = read_fasta(args.assembly)
    candidate_rows = read_candidate_rows(args.candidate_tsv) if args.candidate_tsv else {}
    patch_names = [name for name, header, _seq in records if "read_bridge_patch=1" in header]
    if args.workdir:
        args.workdir.mkdir(parents=True, exist_ok=True)
        rows = evaluate_all(args, records, patch_names, args.workdir, candidate_rows)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            rows = evaluate_all(args, records, patch_names, Path(tmp), candidate_rows)
    write_tsv(args.out, rows)
    print(args.out)
    return 0


def evaluate_all(
    args: argparse.Namespace,
    records: list[tuple[str, str, str]],
    patch_names: list[str],
    workdir: Path,
    candidate_rows: dict[tuple[str, str], dict[str, str]],
) -> list[dict[str, str]]:
    baseline_fasta = workdir / "baseline.fa"
    write_fasta(baseline_fasta, records)
    baseline = run_eval(args, baseline_fasta, workdir / "baseline.metrics.tsv")
    rows = []
    gene_patch_counts = patch_counts_by_gene(patch_names)
    gene_patch_seen: dict[str, int] = {}
    for ordinal, patch_name in enumerate(patch_names, start=1):
        patch_seq = record_sequence(records, patch_name)
        patch_gene = output_gene(patch_name)
        gene_patch_seen[patch_gene] = gene_patch_seen.get(patch_gene, 0) + 1
        candidate = candidate_rows.get((patch_gene, patch_seq), {})
        omitted_fasta = workdir / f"omit_{ordinal:03d}.fa"
        write_fasta(
            omitted_fasta,
            [record for record in records if record[0] != patch_name],
        )
        metrics = run_eval(args, omitted_fasta, workdir / f"omit_{ordinal:03d}.metrics.tsv")
        primary_delta = metric(metrics, PRIMARY_METRIC) - metric(baseline, PRIMARY_METRIC)
        secondary_delta = metric(metrics, SECONDARY_METRIC) - metric(baseline, SECONDARY_METRIC)
        rows.append(
            {
                "patch_record": patch_name,
                "output_gene": patch_gene,
                "ordinal": str(ordinal),
                "gene_patch_ordinal": str(gene_patch_seen[patch_gene]),
                "gene_patch_count": str(gene_patch_counts.get(patch_gene, 0)),
                "patch_bases": str(len(patch_seq)),
                "candidate_support": candidate.get("support", ""),
                "candidate_pair_mate_anchor_support": candidate.get("pair_mate_anchor_support", ""),
                "candidate_window_both_flank_support": candidate.get("window_both_flank_support", ""),
                "candidate_window_flank_min_side_support": candidate.get("window_flank_min_side_support", ""),
                "candidate_marginal_novel_kmers": candidate.get("marginal_novel_kmers", ""),
                "candidate_flank_side_support_rescued": candidate.get("flank_side_support_rescued", ""),
                f"baseline_{PRIMARY_METRIC}": fmt(metric(baseline, PRIMARY_METRIC)),
                f"omit_{PRIMARY_METRIC}": fmt(metric(metrics, PRIMARY_METRIC)),
                f"delta_{PRIMARY_METRIC}": fmt(primary_delta),
                f"baseline_{SECONDARY_METRIC}": fmt(metric(baseline, SECONDARY_METRIC)),
                f"omit_{SECONDARY_METRIC}": fmt(metric(metrics, SECONDARY_METRIC)),
                f"delta_{SECONDARY_METRIC}": fmt(secondary_delta),
                "essential_for_primary": str(int(primary_delta < 0)),
                "essential_for_secondary": str(int(secondary_delta < 0)),
            }
        )
    return rows


def run_eval(args: argparse.Namespace, assembly: Path, out: Path) -> dict[str, str]:
    subprocess.run(
        [
            sys.executable,
            str(args.evaluator),
            "--truth",
            str(args.truth),
            "--assembly",
            str(assembly),
            "--tool",
            args.tool,
            "--out",
            str(out),
            "-k",
            str(args.k),
            "--coverage-hit-min-transcript-kmer-fraction",
            str(args.coverage_hit_min_transcript_kmer_fraction),
        ],
        check=True,
    )
    return read_metric_tsv(out)


def read_fasta(path: Path) -> list[tuple[str, str, str]]:
    records = []
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append((header.split()[0], header, "".join(parts)))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header:
        records.append((header.split()[0], header, "".join(parts)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str, str]]) -> None:
    with path.open("w") as handle:
        for _name, header, seq in records:
            handle.write(f">{header}\n")
            for idx in range(0, len(seq), 80):
                handle.write(seq[idx : idx + 80] + "\n")


def read_metric_tsv(path: Path) -> dict[str, str]:
    with path.open(newline="") as handle:
        return {row["metric"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}


def read_candidate_rows(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    with path.open(newline="") as handle:
        return {
            (row["output_gene"], row["sequence"]): row
            for row in csv.DictReader(handle, delimiter="\t")
        }


def record_sequence(records: list[tuple[str, str, str]], name: str) -> str:
    for record_name, _header, seq in records:
        if record_name == name:
            return seq
    raise KeyError(name)


def patch_counts_by_gene(patch_names: list[str]) -> dict[str, int]:
    counts: dict[str, int] = {}
    for name in patch_names:
        gene = output_gene(name)
        counts[gene] = counts.get(gene, 0) + 1
    return counts


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "patch_record",
        "output_gene",
        "ordinal",
        "gene_patch_ordinal",
        "gene_patch_count",
        "patch_bases",
        "candidate_support",
        "candidate_pair_mate_anchor_support",
        "candidate_window_both_flank_support",
        "candidate_window_flank_min_side_support",
        "candidate_marginal_novel_kmers",
        "candidate_flank_side_support_rescued",
        f"baseline_{PRIMARY_METRIC}",
        f"omit_{PRIMARY_METRIC}",
        f"delta_{PRIMARY_METRIC}",
        f"baseline_{SECONDARY_METRIC}",
        f"omit_{SECONDARY_METRIC}",
        f"delta_{SECONDARY_METRIC}",
        "essential_for_primary",
        "essential_for_secondary",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def output_gene(record_name: str) -> str:
    match = GENE_RE.match(record_name)
    return match.group("gene") if match else ""


def metric(metrics: dict[str, str], key: str) -> float:
    return float(metrics.get(key, "0") or "0")


def fmt(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
