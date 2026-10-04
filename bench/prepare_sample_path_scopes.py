#!/usr/bin/env python3
"""Prepare matched reference/comparator scopes for exact raw-read diagnostics.

Whole comparator contigs can be shorter than their bi90 reference. Auditing only
those two whole sequences confounds sequence differences with discarded ends and
the denominator. This tool places both whole sequences and both PAF-aligned
intervals in one FASTA, so a single native audit scans the same reads for every
scope. The intervals are homologous alignment spans, not a claim of truth or
biological identifiability. Insertions/deletions can make their lengths differ.
"""
from __future__ import annotations

import argparse
import csv
from pathlib import Path

try:
    from bench.prepare_sample_path_audit import prepare
    from bench.evaluate_real_rnaseq_assemblies import read_fasta
except ModuleNotFoundError:
    from prepare_sample_path_audit import prepare
    from evaluate_real_rnaseq_assemblies import read_fasta


SCOPES = ("reference_full", "reference_aligned", "comparator_full", "comparator_aligned")


def prepare_scopes(attribution: Path, paf: Path, assembly: Path, reference: Path):
    mappings, hypotheses = prepare(attribution, paf, assembly)
    names = {row["transcript"] for row in mappings}
    references = {}
    for name, _, sequence in read_fasta(reference):
        if name in names:
            if name in references:
                raise ValueError(f"duplicate reference sequence ID: {name}")
            references[name] = sequence
    missing = names - set(references)
    if missing:
        raise ValueError(f"reference FASTA is missing targets: {sorted(missing)[:10]}")
    rows, sequences = [], {}
    for index, mapping in enumerate(mappings):
        name = mapping["transcript"]
        reference_sequence = references[name]
        comparator_sequence = hypotheses[name]
        if len(reference_sequence) != mapping["reference_length"]:
            raise ValueError(f"PAF/reference FASTA length mismatch: {name}")
        qstart, qend = mapping["query_start"], mapping["query_end"]
        tstart, tend = mapping["target_start"], mapping["target_end"]
        if not (0 <= qstart < qend <= len(comparator_sequence)
                and 0 <= tstart < tend <= len(reference_sequence)):
            raise ValueError(f"invalid alignment coordinates: {name}")
        scoped = {
            "reference_full": reference_sequence,
            "reference_aligned": reference_sequence[tstart:tend],
            "comparator_full": comparator_sequence,
            # Canonical key auditing is reverse-complement invariant. Retain
            # native query coordinates so either strand uses the same bounds.
            "comparator_aligned": comparator_sequence[qstart:qend],
        }
        for scope in SCOPES:
            audit_id = f"samplepath{index:06d}.{scope}"
            sequences[audit_id] = scoped[scope]
            rows.append({"audit_id": audit_id, **mapping, "sequence_scope": scope,
                         "scope_length": len(scoped[scope]),
                         "hypothesis_semantics": "comparator_not_truth;key_coverage_not_phasing"})
    return rows, sequences


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--attribution", required=True, type=Path)
    parser.add_argument("--comparator-paf", required=True, type=Path)
    parser.add_argument("--comparator-fasta", required=True, type=Path)
    parser.add_argument("--reference-fasta", required=True, type=Path)
    parser.add_argument("--out-fasta", required=True, type=Path)
    parser.add_argument("--out-mapping", required=True, type=Path)
    parser.add_argument("--out-attribution", required=True, type=Path)
    args = parser.parse_args(argv)
    inputs = {p.resolve() for p in (args.attribution, args.comparator_paf,
                                    args.comparator_fasta, args.reference_fasta)}
    outputs = tuple(p.resolve() for p in (args.out_fasta, args.out_mapping, args.out_attribution))
    if (len(set(outputs)) != len(outputs) or inputs.intersection(outputs)
            or any(p.exists() for p in outputs)):
        parser.error("output destinations must be distinct new files and must not alias inputs")
    rows, sequences = prepare_scopes(args.attribution, args.comparator_paf,
                                     args.comparator_fasta, args.reference_fasta)
    for path in outputs:
        path.parent.mkdir(parents=True, exist_ok=True)
    with args.out_fasta.open("x") as handle:
        for name, sequence in sequences.items():
            handle.write(f">{name}\n{sequence}\n")
    with args.out_mapping.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with args.out_attribution.open("x", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["transcript", "sequence_scope"])
        writer.writerows((row["audit_id"], row["sequence_scope"]) for row in rows)
    print(f"prepared {len(rows)} scoped hypotheses for {len(rows) // len(SCOPES)} transcripts")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
