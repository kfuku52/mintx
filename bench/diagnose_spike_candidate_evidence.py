#!/usr/bin/env python3
"""Join spike alignments to MinTx v2 path-evidence diagnostics.

This is a diagnostic, not a candidate selector: spike truth is used only after
assembly to identify which evidence features distinguish correct alternatives
from cross-gene paths.
"""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path

try:
    from .evaluate_real_rnaseq_assemblies import parse_paf
    from .evaluate_spike_in import is_cross_gene_chimera, read_truth_table
except ImportError:
    from evaluate_real_rnaseq_assemblies import parse_paf
    from evaluate_spike_in import is_cross_gene_chimera, read_truth_table


def diagnose(paf: Path, truth_table: Path, confidence: Path) -> list[dict[str, str]]:
    truth = read_truth_table(truth_table)
    hits_by_query: dict[str, list[dict[str, int | float | str]]] = defaultdict(list)
    for hit in parse_paf(paf):
        if (
            str(hit["target"]) in truth.structural_ids
            and float(hit["identity"]) >= 0.95
            and int(hit["block"]) >= 50
        ):
            hits_by_query[str(hit["query"])].append(hit)

    with confidence.open(newline="") as handle:
        evidence = {
            row["transcript"]: row for row in csv.DictReader(handle, delimiter="\t")
        }

    rows: list[dict[str, str]] = []
    for query, hits in sorted(hits_by_query.items()):
        row = evidence.get(query)
        if row is None:
            continue
        target_coverages = [
            (int(hit["tend"]) - int(hit["tstart"])) / int(hit["tlen"])
            for hit in hits
        ]
        query_coverages = [
            (int(hit["qend"]) - int(hit["qstart"])) / int(hit["qlen"])
            for hit in hits
        ]
        rows.append(
            {
                "transcript": query,
                "tier": row.get("tier", ""),
                "length": row.get("length", ""),
                "abundance": row.get("abundance", "0"),
                "read_support": row.get("read_support", "0"),
                "pair_support": row.get("pair_support", "0"),
                "ambiguous_transitions": row.get("ambiguous_transitions", "0"),
                "min_ambiguous_transition_support": row.get(
                    "min_ambiguous_transition_support", "0"
                ),
                "non_dominant_transitions": row.get("non_dominant_transitions", "0"),
                "unsupported_ambiguous_transitions": row.get(
                    "unsupported_ambiguous_transitions", "0"
                ),
                "best_target_coverage": f"{max(target_coverages):.8f}",
                "best_query_coverage": f"{max(query_coverages):.8f}",
                "full_truth_hit": str(any(value >= 0.90 for value in target_coverages)),
                "precise": str(any(value >= 0.90 for value in query_coverages)),
                "cross_gene_chimera": str(is_cross_gene_chimera(hits, truth.genes)),
                "targets": ";".join(sorted({str(hit["target"]) for hit in hits})),
            }
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--paf", required=True, type=Path)
    parser.add_argument("--truth-table", required=True, type=Path)
    parser.add_argument("--confidence", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    rows = diagnose(args.paf, args.truth_table, args.confidence)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0]) if rows else ["transcript"]
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
