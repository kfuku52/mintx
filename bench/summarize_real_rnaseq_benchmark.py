#!/usr/bin/env python3
"""Join real-RNA-seq resource, assembly-quality, and BUSCO results."""

from __future__ import annotations

import argparse
import collections
import csv
import json
import math
from pathlib import Path


ORDER = [
    "mintx-v3",
    "rnaspades",
    "rnabloom",
]
DISPLAY = {
    "mintx-v3": "MinTx v3",
    "mintx-v2": "MinTx v2",
    "rnaspades": "rnaSPAdes",
    "rnabloom": "RNA-Bloom",
    "trinity": "Trinity",
    "translig": "TransLiG",
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--tool", action="append", default=[], help="repeat for the complete comparison tool set")
    args = parser.parse_args(argv)
    tools = args.tool or ORDER
    if len(tools) != len(set(tools)) or any(not tool.strip() for tool in tools):
        raise SystemExit("tool list must contain unique nonempty names")
    root = args.root.resolve()
    metrics = root / "metrics"
    resources = index_rows(read_rows(metrics / "assembler_resources.tsv"))
    quality = index_rows(read_rows(metrics / "assembly_quality.tsv"))
    busco = index_rows(read_rows(metrics / "busco.tsv"))
    missing = {
        "resources": [tool for tool in tools if tool not in resources],
        "quality": [tool for tool in tools if tool not in quality],
        "busco": [tool for tool in tools if tool not in busco],
    }
    if any(missing.values()):
        raise SystemExit(f"incomplete benchmark inputs: {missing}")
    quality_signature = validate_quality_signatures([quality[tool] for tool in tools])
    busco_n = {busco[tool]["busco_n"] for tool in tools}
    lineages = {busco[tool]["lineage"] for tool in tools}
    if len(busco_n) != 1 or len(lineages) != 1:
        raise SystemExit(f"BUSCO settings differ: n={busco_n}, lineages={lineages}")
    busco_evidence = {
        tool: validate_busco_evidence(root, tool, busco[tool]) for tool in tools
    }

    rows = []
    for tool in tools:
        r = resources[tool]
        q = quality[tool]
        b = busco[tool]
        row = {
            "tool": tool,
            "display_name": DISPLAY.get(tool, tool),
            "status": "ok" if r["status"] == q["status"] == b["status"] == "ok" else "failed",
            "assembly_seconds": r["seconds"],
            "peak_ram_gib": f"{int(r['peak_rss_bytes']) / 2**30:.6f}",
            "peak_work_gib": f"{int(r['peak_work_bytes']) / 2**30:.6f}",
            "total_sequences": q["total_sequences"],
            "total_bases": q["total_bases"],
            "n50": q["n50"],
            "n90": q["n90"],
            "max_length": q["max_length"],
            "nonredundant_sequences": q["nonredundant_sequences"],
            "redundant_sequence_fraction": q["redundant_sequence_fraction"],
            "longest_per_gene_sequences": q["longest_per_gene_sequences"],
            "longest_per_gene_n50": q["longest_per_gene_n50"],
            "reference_90_recovered": q["reference_90_recovered"],
            "reference_90_recall": q["reference_90_recall"],
            "reference_transcripts": q.get("reference_transcripts", ""),
            "reference_bidirectional_90_recovered": q.get("reference_bidirectional_90_recovered", ""),
            "reference_bidirectional_90_recall": q.get("reference_bidirectional_90_recall", ""),
            "expressed_tpm1_transcripts": q["expressed_tpm1_transcripts"],
            "expressed_90_recovered": q["expressed_90_recovered"],
            "expressed_90_recall": q["expressed_90_recall"],
            "expressed_bidirectional_90_recovered": q.get("expressed_bidirectional_90_recovered", ""),
            "expressed_bidirectional_90_recall": q.get("expressed_bidirectional_90_recall", ""),
            "chimera_candidate_sequences": q["chimera_candidate_sequences"],
            "chimera_candidate_rate": q["chimera_candidate_rate"],
            "strict_chimera_candidate_sequences": q["strict_chimera_candidate_sequences"],
            "strict_chimera_candidate_rate": q["strict_chimera_candidate_rate"],
            "ultra_chimera_candidate_sequences": q["ultra_chimera_candidate_sequences"],
            "ultra_chimera_candidate_rate": q["ultra_chimera_candidate_rate"],
            "remap_proper_pair_rate": q.get("remap_proper_pair_rate", ""),
            "fragment_explanation_rate": q.get("fragment_explanation_rate", q.get("remap_pair_both_rate", "")),
            "splice_junction_precision": q.get("splice_junction_precision", ""),
            "splice_junction_recall": q.get("splice_junction_recall", ""),
            "expressed_splice_junction_recall": q.get("expressed_splice_junction_recall", ""),
            "remap_mate_rate": q["remap_mate_rate"],
            "remap_pair_any_rate": q["remap_pair_any_rate"],
            "remap_pair_both_rate": q["remap_pair_both_rate"],
            "busco_complete_percent": b["complete_percent"],
            "busco_single_percent": b["single_percent"],
            "busco_duplicated_percent": b["duplicated_percent"],
            "busco_fragmented_percent": b["fragmented_percent"],
            "busco_missing_percent": b["missing_percent"],
            "busco_n": b["busco_n"],
            "busco_lineage": b["lineage"],
            "version": r["version"],
            "evaluation_signature": q.get("evaluation_signature", ""),
        }
        validate_row(row)
        rows.append(row)
    write_rows(metrics / "comparison_full.tsv", rows)
    write_rows(metrics / "comparison_assembly.tsv", [assembly_view(row) for row in rows])
    write_rows(metrics / "comparison_biological_quality.tsv", [quality_view(row) for row in rows])
    (metrics / "comparison_validation.json").write_text(
        json.dumps(
            {
                "status": "passed",
                "tools": tools,
                "busco_n": next(iter(busco_n)),
                "busco_lineage": next(iter(lineages)),
                "quality_evaluation_signature": quality_signature,
                "busco_full_table_counts": busco_evidence,
                "checks": [
                    f"{len(tools)} unique completed tools",
                    "fractions within [0,1]",
                    "BUSCO C equals S plus D",
                    "BUSCO S+D+F+M equals 100% within rounding tolerance",
                    "BUSCO full-table unique group counts reproduce reported percentages",
                ],
                "switch_auprc": "not estimable from one biological sample without isoform-switch truth",
                "gene_de_mcc": "not estimable from one biological sample without replicated conditions and DE truth",
            },
            indent=2,
            ensure_ascii=False,
        )
        + "\n"
    )
    print(metrics / "comparison_full.tsv")
    return 0


def assembly_view(row: dict[str, str]) -> dict[str, str]:
    fields = [
        "tool",
        "display_name",
        "assembly_seconds",
        "peak_ram_gib",
        "peak_work_gib",
        "total_sequences",
        "total_bases",
        "n50",
        "n90",
        "max_length",
        "nonredundant_sequences",
        "redundant_sequence_fraction",
        "longest_per_gene_sequences",
        "longest_per_gene_n50",
    ]
    return {field: row[field] for field in fields}


def quality_view(row: dict[str, str]) -> dict[str, str]:
    fields = [
        "tool",
        "display_name",
        "reference_90_recovered",
        "reference_90_recall",
        "reference_transcripts",
        "reference_bidirectional_90_recovered",
        "reference_bidirectional_90_recall",
        "expressed_tpm1_transcripts",
        "expressed_90_recovered",
        "expressed_90_recall",
        "expressed_bidirectional_90_recovered",
        "expressed_bidirectional_90_recall",
        "chimera_candidate_sequences",
        "chimera_candidate_rate",
        "strict_chimera_candidate_sequences",
        "strict_chimera_candidate_rate",
        "ultra_chimera_candidate_sequences",
        "ultra_chimera_candidate_rate",
        "remap_mate_rate",
        "remap_pair_any_rate",
        "remap_pair_both_rate",
        "remap_proper_pair_rate",
        "fragment_explanation_rate",
        "splice_junction_precision",
        "splice_junction_recall",
        "expressed_splice_junction_recall",
        "busco_complete_percent",
        "busco_single_percent",
        "busco_duplicated_percent",
        "busco_fragmented_percent",
        "busco_missing_percent",
        "busco_n",
        "busco_lineage",
    ]
    return {field: row[field] for field in fields}


def validate_row(row: dict[str, str]) -> None:
    if row["status"] != "ok":
        raise SystemExit(f"failed row: {row['tool']}")
    positive = (
        "assembly_seconds",
        "peak_ram_gib",
        "total_sequences",
        "total_bases",
        "n50",
        "busco_n",
    )
    for field in positive:
        if not math.isfinite(float(row[field])) or float(row[field]) <= 0:
            raise SystemExit(f"{row['tool']} has invalid {field}: {row[field]}")
    fractions = (
        "reference_90_recall",
        "expressed_90_recall",
        "chimera_candidate_rate",
        "strict_chimera_candidate_rate",
        "ultra_chimera_candidate_rate",
        "remap_mate_rate",
        "remap_pair_any_rate",
        "remap_pair_both_rate",
        "remap_proper_pair_rate",
        "fragment_explanation_rate",
        "splice_junction_precision",
        "splice_junction_recall",
        "expressed_splice_junction_recall",
        "redundant_sequence_fraction",
    )
    for field in fractions:
        value = float(row[field])
        if not 0 <= value <= 1:
            raise SystemExit(f"{row['tool']} has out-of-range {field}: {value}")
    for prefix, population in (
        ("reference", "reference_transcripts"),
        ("expressed", "expressed_tpm1_transcripts"),
    ):
        count = f"{prefix}_bidirectional_90_recovered"
        recall = f"{prefix}_bidirectional_90_recall"
        # Historical summaries remain readable; the acceptance validator
        # requires these fields when comparing a newly promoted candidate.
        if not any(row.get(field, "") for field in (count, recall)):
            continue
        if not all(row.get(field, "") for field in (count, recall, population)):
            raise SystemExit(f"{row['tool']} has incomplete bidirectional recovery fields")
        denominator = float(row[population])
        recovered = float(row[count])
        rate = float(row[recall])
        if not (math.isfinite(denominator) and math.isfinite(recovered)
                and denominator > 0 and denominator.is_integer()
                and recovered.is_integer() and 0 <= recovered <= denominator
                and 0 <= rate <= 1 and abs(rate - recovered / denominator) <= 1e-8):
            raise SystemExit(f"{row['tool']} has inconsistent {prefix} bidirectional recovery")
    for field in (
        "busco_complete_percent", "busco_single_percent", "busco_duplicated_percent",
        "busco_fragmented_percent", "busco_missing_percent",
    ):
        value = float(row[field])
        if not math.isfinite(value) or not 0 <= value <= 100:
            raise SystemExit(f"{row['tool']} has out-of-range {field}: {value}")
    busco_total = sum(float(row[field]) for field in (
        "busco_single_percent",
        "busco_duplicated_percent",
        "busco_fragmented_percent",
        "busco_missing_percent",
    ))
    if abs(busco_total - 100.0) > 0.2:
        raise SystemExit(f"{row['tool']} BUSCO parts do not sum to 100: {busco_total}")
    complete_parts = float(row["busco_single_percent"]) + float(
        row["busco_duplicated_percent"]
    )
    if abs(float(row["busco_complete_percent"]) - complete_parts) > 0.11:
        raise SystemExit(
            f"{row['tool']} BUSCO C != S + D: "
            f"{row['busco_complete_percent']} != {complete_parts}"
        )


def validate_quality_signatures(rows: list[dict[str, str]]) -> str | None:
    signatures = {row.get("evaluation_signature", "") for row in rows}
    if signatures == {""}:
        return None  # historical quality tables have no input signature
    if len(signatures) != 1 or "" in signatures:
        raise SystemExit("assembly quality evaluations use different or missing input signatures")
    return next(iter(signatures))


def validate_busco_evidence(
    root: Path, tool: str, busco_row: dict[str, str]
) -> dict[str, int]:
    path = root / "metrics" / "busco_evidence" / tool / "full_table.tsv"
    if not path.exists():
        raise SystemExit(f"missing BUSCO full table evidence: {path}")
    statuses: dict[str, str] = {}
    with path.open() as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            statuses[fields[0]] = fields[1]
    counts = collections.Counter(statuses.values())
    n = int(busco_row["busco_n"])
    if len(statuses) != n:
        raise SystemExit(f"{tool} BUSCO evidence has {len(statuses)} groups, expected {n}")
    names = {"S": "Complete", "D": "Duplicated", "F": "Fragmented", "M": "Missing"}
    fields = {
        "S": "single_percent",
        "D": "duplicated_percent",
        "F": "fragmented_percent",
        "M": "missing_percent",
    }
    for label, status in names.items():
        expected = round(100 * counts[status] / n, 1)
        observed = float(busco_row[fields[label]])
        if expected != observed:
            raise SystemExit(
                f"{tool} BUSCO full table disagrees for {label}: {expected} != {observed}"
            )
    return {label: counts[status] for label, status in names.items()}


def index_rows(rows: list[dict[str, str]]) -> dict[str, dict[str, str]]:
    names = [row.get("tool", "") for row in rows]
    if len(names) != len(set(names)) or any(not name.strip() for name in names):
        raise SystemExit("benchmark table has empty or duplicate tool names")
    return {row["tool"]: row for row in rows if row.get("status") == "ok"}


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    fields = list(rows[0]) if rows else []
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
