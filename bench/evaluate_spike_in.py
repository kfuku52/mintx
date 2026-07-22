#!/usr/bin/env python3
"""Evaluate SIRV/Sequins-like spike-ins with sequence and abundance truth."""

from __future__ import annotations

import argparse
import csv
import hashlib
import math
import subprocess
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

try:
    from .evaluate_real_rnaseq_assemblies import parse_paf, read_fasta
except ImportError:
    from evaluate_real_rnaseq_assemblies import parse_paf, read_fasta


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tool", required=True)
    parser.add_argument("--truth", required=True, type=Path)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--concentrations", required=True, type=Path)
    parser.add_argument("--quant", type=Path, help="Salmon quant.sf against the assembly")
    parser.add_argument("--paf", type=Path, help="reuse assembly-to-spike PAF")
    parser.add_argument("--minimap2", default="minimap2")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--dataset", default="")
    args = parser.parse_args(argv)

    paf = args.paf or args.out.with_suffix(".paf")
    if args.paf is None:
        paf.parent.mkdir(parents=True, exist_ok=True)
        with paf.open("w") as output:
            subprocess.run(
                [
                    args.minimap2,
                    "-x",
                    "asm5",
                    "-c",
                    "--secondary=yes",
                    "-N",
                    "20",
                    str(args.truth),
                    str(args.assembly),
                ],
                check=True,
                stdout=output,
            )
    truth_lengths = {name: len(seq) for name, _, seq in read_fasta(args.truth)}
    assembly_lengths = {name: len(seq) for name, _, seq in read_fasta(args.assembly)}
    truth = read_truth_table(args.concentrations)
    metrics, assignments = evaluate_alignments(
        paf,
        truth_lengths,
        assembly_lengths,
        truth.genes,
        structural_ids=truth.structural_ids,
    )
    metrics["abundance_spearman"] = abundance_correlation(
        args.quant,
        truth.concentrations,
        assignments,
        truth.abundance_ids,
    )
    metrics["abundance_truth"] = len(truth.abundance_ids)
    metrics["abundance_detected"] = abundance_detected(
        args.quant, assignments, truth.abundance_ids
    )
    row = {
        "tool": args.tool,
        "dataset": args.dataset or args.truth.stem,
        "truth_sha256": sha256(args.truth),
        "assembly_sha256": sha256(args.assembly),
        "concentrations_sha256": sha256(args.concentrations),
        **metrics,
    }
    write_row(args.out, row)
    return 0


@dataclass(frozen=True)
class SpikeTruth:
    concentrations: dict[str, float]
    genes: dict[str, str]
    structural_ids: set[str]
    abundance_ids: set[str]


def read_truth_table(path: Path) -> SpikeTruth:
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit(f"empty concentration table: {path}")
    id_field = "transcript" if "transcript" in rows[0] else "Name"
    value_field = "concentration" if "concentration" in rows[0] else "Concentration"
    positive = {
        row[id_field]: float(row[value_field])
        for row in rows
        if float(row[value_field]) > 0
    }
    genes = {
        row[id_field]: row.get("gene", row[id_field].split(".")[0]) for row in rows
    }
    structural = {
        row[id_field]
        for row in rows
        if float(row[value_field]) > 0 and flag(row.get("structural", "1"))
    }
    abundance = {
        row[id_field]
        for row in rows
        if float(row[value_field]) > 0 and flag(row.get("abundance", "1"))
    }
    return SpikeTruth(positive, genes, structural, abundance)


def read_concentrations(path: Path) -> tuple[dict[str, float], dict[str, str]]:
    """Backward-compatible concentration reader used by older callers."""
    truth = read_truth_table(path)
    return truth.concentrations, truth.genes


def flag(value: str) -> bool:
    return value.strip().lower() not in {"", "0", "false", "no", "n"}


def evaluate_alignments(
    paf: Path,
    truth_lengths: dict[str, int],
    assembly_lengths: dict[str, int],
    genes: dict[str, str],
    structural_ids: set[str] | None = None,
) -> tuple[dict[str, float | int], dict[str, str]]:
    structural = set(truth_lengths) if structural_ids is None else structural_ids
    recovered: set[str] = set()
    precise: set[str] = set()
    associated: set[str] = set()
    hits_by_query: dict[str, list[dict[str, int | float | str]]] = defaultdict(list)
    best: dict[str, tuple[float, str]] = {}
    for hit in parse_paf(paf):
        if float(hit["identity"]) < 0.95 or int(hit["block"]) < 50:
            continue
        query = str(hit["query"])
        target = str(hit["target"])
        query_cov = (int(hit["qend"]) - int(hit["qstart"])) / int(hit["qlen"])
        target_cov = (int(hit["tend"]) - int(hit["tstart"])) / int(hit["tlen"])
        if target in structural:
            associated.add(query)
        if target in structural and target_cov >= 0.90:
            recovered.add(target)
        if target in structural and query_cov >= 0.90:
            precise.add(query)
        score = min(query_cov, target_cov) * float(hit["identity"])
        if query not in best or score > best[query][0]:
            best[query] = (score, target)
        if query_cov >= 0.20:
            hits_by_query[query].append(hit)
    chimeras = {
        query
        for query, hits in hits_by_query.items()
        if is_cross_gene_chimera(hits, genes)
    }
    truth_count = len(structural)
    assembly_count = len(assembly_lengths)
    return (
        {
            "truth_spikes": truth_count,
            "assembly_records": assembly_count,
            "spike_associated_records": len(associated),
            "spike_recovered": len(recovered),
            "spike_recall": len(recovered) / truth_count if truth_count else 0.0,
            "precise_assembly_records": len(precise),
            "spike_precision": len(precise) / len(associated) if associated else 0.0,
            "chimera_records": len(chimeras),
            "chimera_rate": len(chimeras) / len(associated) if associated else 0.0,
            "chimera_global_rate": len(chimeras) / assembly_count if assembly_count else 0.0,
        },
        {query: target for query, (_, target) in best.items()},
    )


def is_cross_gene_chimera(
    hits: list[dict[str, int | float | str]], genes: dict[str, str]
) -> bool:
    for index, left in enumerate(hits):
        for right in hits[index + 1 :]:
            if genes.get(str(left["target"]), str(left["target"])) == genes.get(
                str(right["target"]), str(right["target"])
            ):
                continue
            overlap = max(
                0,
                min(int(left["qend"]), int(right["qend"]))
                - max(int(left["qstart"]), int(right["qstart"])),
            )
            smaller = min(
                int(left["qend"]) - int(left["qstart"]),
                int(right["qend"]) - int(right["qstart"]),
            )
            if overlap <= 0.25 * smaller:
                return True
    return False


def abundance_correlation(
    quant_path: Path | None,
    concentrations: dict[str, float],
    assignments: dict[str, str],
    abundance_ids: set[str] | None = None,
) -> float:
    if quant_path is None:
        return 0.0
    observed: dict[str, float] = defaultdict(float)
    with quant_path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            target = assignments.get(row["Name"])
            if target is not None:
                observed[target] += float(row.get("TPM", "0") or 0)
    selected = set(concentrations) if abundance_ids is None else abundance_ids
    ids = sorted(selected & concentrations.keys())
    truth = [math.log1p(concentrations[name]) for name in ids]
    estimate = [math.log1p(observed.get(name, 0.0)) for name in ids]
    return spearman(truth, estimate)


def abundance_detected(
    quant_path: Path | None,
    assignments: dict[str, str],
    abundance_ids: set[str],
) -> int:
    if quant_path is None:
        return 0
    detected: set[str] = set()
    with quant_path.open(newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            target = assignments.get(row["Name"])
            if target in abundance_ids and float(row.get("TPM", "0") or 0) > 0:
                detected.add(target)
    return len(detected)


def spearman(left: list[float], right: list[float]) -> float:
    if len(left) < 2:
        return 0.0
    left_rank = ranks(left)
    right_rank = ranks(right)
    left_mean = sum(left_rank) / len(left_rank)
    right_mean = sum(right_rank) / len(right_rank)
    numerator = sum(
        (a - left_mean) * (b - right_mean)
        for a, b in zip(left_rank, right_rank)
    )
    denominator = math.sqrt(
        sum((value - left_mean) ** 2 for value in left_rank)
        * sum((value - right_mean) ** 2 for value in right_rank)
    )
    return numerator / denominator if denominator else 0.0


def ranks(values: list[float]) -> list[float]:
    ordered = sorted(range(len(values)), key=lambda index: values[index])
    result = [0.0] * len(values)
    start = 0
    while start < len(ordered):
        end = start + 1
        while end < len(ordered) and values[ordered[end]] == values[ordered[start]]:
            end += 1
        rank = (start + end - 1) / 2 + 1
        for index in ordered[start:end]:
            result[index] = rank
        start = end
    return result


def write_row(path: Path, row: dict[str, object]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    existing = []
    if path.exists():
        with path.open(newline="") as handle:
            existing = list(csv.DictReader(handle, delimiter="\t"))
    rows = [
        record
        for record in existing
        if not (
            record.get("tool") == row["tool"]
            and record.get("dataset", "") == row.get("dataset", "")
        )
    ]
    rows.append({key: str(value) for key, value in row.items()})
    fields: list[str] = []
    for record in rows:
        for field in record:
            if field not in fields:
                fields.append(field)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def sha256(path: Path) -> str:
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


if __name__ == "__main__":
    raise SystemExit(main())
