#!/usr/bin/env python3
"""Prepare comparator sequence hypotheses for the targeted raw-read audit.

Reference-exact missing k-mers can reflect sample/reference differences. This
offline diagnostic substitutes the actual bi90 comparator sequence, retaining
the reference ID solely to join results. A comparator sequence is a hypothesis,
not truth: exact raw support does not establish phasing or correctness.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

try:
    from bench.evaluate_real_rnaseq_assemblies import parse_paf, read_fasta
except ModuleNotFoundError:
    from evaluate_real_rnaseq_assemblies import parse_paf, read_fasta


def prepare(attribution: Path, paf: Path, assembly: Path) -> tuple[list[dict[str, object]], dict[str, str]]:
    with attribution.open(newline="") as handle:
        targets = [row["transcript"] for row in csv.DictReader(handle, delimiter="\t")]
    if len(targets) != len(set(targets)):
        raise ValueError("duplicate transcript IDs in attribution table")
    known = set(targets)
    best = {}
    for hit in parse_paf(paf):
        if hit["target"] not in known or hit["block"] < 100 or hit["identity"] < 0.95:
            continue
        qcov = (hit["qend"] - hit["qstart"]) / max(1, hit["qlen"])
        tcov = (hit["tend"] - hit["tstart"]) / max(1, hit["tlen"])
        if min(qcov, tcov) < 0.9:
            continue
        # Stable tie breaking makes PAF line order irrelevant.
        rank = (min(qcov, tcov) * hit["identity"], hit["identity"], hit["query"],
                hit["qstart"], hit["qend"], hit["tstart"], hit["tend"], hit["strand"])
        previous = best.get(hit["target"])
        if previous is None or rank > previous[0]:
            best[hit["target"]] = (rank, hit, qcov, tcov)
    missing = known - set(best)
    if missing:
        raise ValueError(f"no passing reciprocal90 comparator hit for: {sorted(missing)[:10]}")
    queries = {entry[1]["query"] for entry in best.values()}
    sequences = {}
    for name, _, sequence in read_fasta(assembly):
        if name in queries:
            if name in sequences:
                raise ValueError(f"duplicate comparator sequence ID: {name}")
            sequences[name] = sequence
    missing = queries - set(sequences)
    if missing:
        raise ValueError(f"PAF queries absent from comparator FASTA: {sorted(missing)[:10]}")
    rows, hypotheses = [], {}
    for transcript in sorted(targets):
        _, hit, qcov, tcov = best[transcript]
        sequence = sequences[hit["query"]]
        if len(sequence) != hit["qlen"]:
            raise ValueError(f"PAF/FASTA length mismatch: {hit['query']}")
        hypotheses[transcript] = sequence
        rows.append({
            "transcript": transcript, "comparator_query": hit["query"],
            "comparator_length": len(sequence), "reference_length": hit["tlen"],
            "identity": hit["identity"], "query_coverage": qcov, "target_coverage": tcov,
            "query_start": hit["qstart"], "query_end": hit["qend"],
            "target_start": hit["tstart"], "target_end": hit["tend"],
            "strand": hit["strand"],
            "sequence_scope": "comparator_hypothesis_not_truth",
            "identifiability": "not_measured",
        })
    return rows, hypotheses


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--attribution", required=True, type=Path)
    parser.add_argument("--comparator-paf", required=True, type=Path)
    parser.add_argument("--comparator-fasta", required=True, type=Path)
    parser.add_argument("--out-fasta", required=True, type=Path)
    parser.add_argument("--out-mapping", required=True, type=Path)
    args = parser.parse_args(argv)
    inputs = {p.resolve() for p in (args.attribution, args.comparator_paf, args.comparator_fasta)}
    outputs = (args.out_fasta.resolve(), args.out_mapping.resolve())
    if len(set(outputs)) != 2 or inputs.intersection(outputs) or any(p.exists() for p in outputs):
        parser.error("output destinations must be distinct new files and must not alias inputs")
    rows, hypotheses = prepare(args.attribution, args.comparator_paf, args.comparator_fasta)
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
    with args.out_fasta.open("x") as handle:
        for name, sequence in hypotheses.items():
            handle.write(f">{name} scope=comparator_hypothesis_not_truth\n{sequence}\n")
    with args.out_mapping.open("x", newline="") as handle:
        fields = ["transcript", "comparator_query", "comparator_length", "reference_length",
                  "identity", "query_coverage", "target_coverage", "query_start", "query_end",
                  "target_start", "target_end", "strand", "sequence_scope", "identifiability"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"prepared {len(rows)} comparator hypotheses")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
