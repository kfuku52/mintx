#!/usr/bin/env python3
"""Add strict sensitivity analyses for genome split-alignment chimeras."""

from __future__ import annotations

import argparse
import collections
import csv
import json
from pathlib import Path

from evaluate_real_rnaseq_assemblies import locus_distance, parse_paf


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    args = parser.parse_args()
    root = args.root.resolve()
    path = root / "metrics" / "assembly_quality.tsv"
    rows = read_rows(path)
    for row in rows:
        tool = row["tool"]
        paf = root / "tmp" / "evaluation" / f"{tool}.to-genome.paf"
        total = int(row["total_sequences"])
        hits = grouped_hits(paf)
        strict = count_candidates(
            hits,
            identity=0.98,
            mapq=20,
            min_span=200,
            min_query_fraction=0.30,
            max_overlap_fraction=0.10,
            locus_distance_threshold=1_000_000,
        )
        ultra = count_candidates(
            hits,
            identity=0.99,
            mapq=40,
            min_span=300,
            min_query_fraction=0.35,
            max_overlap_fraction=0.0,
            locus_distance_threshold=5_000_000,
        )
        row["strict_chimera_candidate_sequences"] = str(strict)
        row["strict_chimera_candidate_rate"] = f"{strict / total:.8f}" if total else "0"
        row["ultra_chimera_candidate_sequences"] = str(ultra)
        row["ultra_chimera_candidate_rate"] = f"{ultra / total:.8f}" if total else "0"
    write_rows(path, rows)
    definitions_path = root / "metrics" / "assembly_quality_definitions.json"
    definitions = json.loads(definitions_path.read_text()) if definitions_path.exists() else {}
    definitions["strict_chimera_candidate"] = (
        "Assembly sequence with two >=98%-identity, MAPQ>=20 query segments, each >=max(200 bp, 30% query), "
        "with <=10% segment overlap and mapping to different chromosomes or loci >1 Mb apart."
    )
    definitions["ultra_chimera_candidate"] = (
        "Assembly sequence with two >=99%-identity, MAPQ>=40 query segments, each >=max(300 bp, 35% query), "
        "with no segment overlap and mapping to different chromosomes or loci >5 Mb apart."
    )
    definitions_path.write_text(json.dumps(definitions, indent=2, ensure_ascii=False) + "\n")
    return 0


def grouped_hits(path: Path) -> dict[str, list[dict[str, int | float | str]]]:
    result: dict[str, list[dict[str, int | float | str]]] = collections.defaultdict(list)
    for hit in parse_paf(path):
        result[str(hit["query"])].append(hit)
    return result


def count_candidates(
    grouped: dict[str, list[dict[str, int | float | str]]],
    *,
    identity: float,
    mapq: int,
    min_span: int,
    min_query_fraction: float,
    max_overlap_fraction: float,
    locus_distance_threshold: int,
) -> int:
    candidates = 0
    for query_hits in grouped.values():
        hits = []
        for hit in query_hits:
            query_span = int(hit["qend"]) - int(hit["qstart"])
            if (
                float(hit["identity"]) >= identity
                and int(hit["mapq"]) >= mapq
                and query_span >= max(min_span, min_query_fraction * int(hit["qlen"]))
            ):
                hits.append(hit)
        found = False
        for index, left in enumerate(hits):
            for right in hits[index + 1 :]:
                left_span = int(left["qend"]) - int(left["qstart"])
                right_span = int(right["qend"]) - int(right["qstart"])
                overlap = max(
                    0,
                    min(int(left["qend"]), int(right["qend"]))
                    - max(int(left["qstart"]), int(right["qstart"])),
                )
                if overlap > max_overlap_fraction * min(left_span, right_span):
                    continue
                if (
                    left["target"] != right["target"]
                    or locus_distance(left, right) > locus_distance_threshold
                ):
                    found = True
                    break
            if found:
                break
        candidates += int(found)
    return candidates


def read_rows(path: Path) -> list[dict[str, str]]:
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
