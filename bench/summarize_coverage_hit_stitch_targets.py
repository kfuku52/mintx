#!/usr/bin/env python3
"""Summarize coverage-hit groups that are close to a stricter isoform threshold."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--coverage-hit",
        action="append",
        type=Path,
        required=True,
        help="*.gene_isoform.coverage_hit.tsv; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument(
        "--target-fraction",
        type=float,
        default=0.95,
        help="fraction needed to count as robustly covered",
    )
    parser.add_argument(
        "--near-fraction",
        type=float,
        default=0.90,
        help="minimum top transcript fraction to keep as a stitch/extend target",
    )
    parser.add_argument(
        "-k",
        type=int,
        default=25,
        help="k-mer size used by the coverage-hit diagnostic",
    )
    args = parser.parse_args()
    if not 0.0 <= args.near_fraction <= args.target_fraction <= 1.0:
        parser.error("require 0 <= --near-fraction <= --target-fraction <= 1")

    rows = []
    for path in args.coverage_hit:
        rows.extend(target_rows(path, args.target_fraction, args.near_fraction, args.k))
    write_tsv(args.out, rows)
    print(args.out)
    return 0


def target_rows(
    path: Path,
    target_fraction: float,
    near_fraction: float,
    k: int,
) -> list[dict[str, str]]:
    rows = []
    for row in read_tsv(path):
        top = parse_top_transcript_fractions(row.get("top_transcript_fractions", ""))
        gaps = parse_top_transcript_gaps(row.get("top_transcript_gaps", ""))
        contributing = parse_contributing_records(
            row.get("top_transcript_contributing_records", "")
            or row.get("contributing_records", "")
        )
        near = [(tx, fraction, kmers) for tx, fraction, kmers in top if fraction >= near_fraction]
        below = [(tx, fraction, kmers) for tx, fraction, kmers in near if fraction < target_fraction]
        if not below:
            continue
        supported = parse_list(row.get("supported_transcripts", ""))
        genes = parse_list(row.get("supported_genes", ""))
        record_ids = parse_list(row.get("record_ids", ""))
        main_spans = [
            main_internal_span(str(gaps.get(tx, {}).get("internal_spans", "")))
            for tx, _fraction, _kmers in below
        ]
        rows.append(
            {
                "source": source_name(path),
                "coverage_hit": str(path),
                "output_gene": row.get("output_gene", ""),
                "records": row.get("records", str(len(record_ids))),
                "supported_genes": ",".join(genes),
                "supported_transcripts": ",".join(supported),
                "near_target_transcripts": ",".join(tx for tx, _fraction, _kmers in below),
                "near_target_count": str(len(below)),
                "min_near_fraction": format_float(min(fraction for _tx, fraction, _kmers in below)),
                "max_missing_fraction": format_float(
                    max(target_fraction - fraction for _tx, fraction, _kmers in below)
                ),
                "near_target_left_missing_kmers": ",".join(
                    str(gaps.get(tx, {}).get("left", ""))
                    for tx, _fraction, _kmers in below
                ),
                "near_target_right_missing_kmers": ",".join(
                    str(gaps.get(tx, {}).get("right", ""))
                    for tx, _fraction, _kmers in below
                ),
                "near_target_internal_missing_kmers": ",".join(
                    str(gaps.get(tx, {}).get("internal", ""))
                    for tx, _fraction, _kmers in below
                ),
                "near_target_covered_runs": ",".join(
                    str(gaps.get(tx, {}).get("covered_runs", ""))
                    for tx, _fraction, _kmers in below
                ),
                "near_target_internal_missing_spans": ";".join(
                    f"{tx}:{gaps.get(tx, {}).get('internal_spans', '')}"
                    for tx, _fraction, _kmers in below
                ),
                "near_target_main_internal_spans": ";".join(
                    f"{tx}:{format_span(span)}"
                    for (tx, _fraction, _kmers), span in zip(below, main_spans)
                ),
                "near_target_main_internal_kmers": ",".join(
                    str(span_length(span)) for span in main_spans
                ),
                "near_target_bridge_patch_bases": ",".join(
                    str(span_length(span) + k - 1 if span else 0) for span in main_spans
                ),
                "recommended_action": recommended_action(
                    [gaps.get(tx, {}) for tx, _fraction, _kmers in below]
                ),
                "near_target_contributing_records": ";".join(
                    f"{tx}:{','.join(contributing.get(tx, []))}"
                    for tx, _fraction, _kmers in below
                ),
                "top_transcript_fractions": row.get("top_transcript_fractions", ""),
                "top_transcript_gaps": row.get("top_transcript_gaps", ""),
                "contributing_records": row.get("contributing_records", ""),
                "top_transcript_contributing_records": row.get(
                    "top_transcript_contributing_records", ""
                ),
                "record_ids": ",".join(record_ids),
            }
        )
    return rows


def parse_top_transcript_fractions(value: str) -> list[tuple[str, float, int]]:
    parsed = []
    for item in value.split(";"):
        if not item:
            continue
        parts = item.rsplit(":", 2)
        if len(parts) != 3:
            continue
        transcript, fraction, kmers = parts
        try:
            parsed.append((transcript, float(fraction), int(kmers)))
        except ValueError:
            continue
    return parsed


def parse_top_transcript_gaps(value: str) -> dict[str, dict[str, int | str]]:
    parsed = {}
    for item in value.split(";"):
        if not item:
            continue
        parts = item.split(":")
        if len(parts) < 2:
            continue
        transcript = parts[0]
        values = {}
        for field in parts[1:]:
            if "=" not in field:
                continue
            key, raw = field.split("=", 1)
            try:
                values[key] = int(raw)
            except ValueError:
                values[key] = raw
        parsed[transcript] = values
    return parsed


def parse_contributing_records(value: str) -> dict[str, list[str]]:
    parsed = {}
    for item in value.split(";"):
        if not item or ":" not in item:
            continue
        transcript, records = item.split(":", 1)
        parsed[transcript] = parse_list(records)
    return parsed


def main_internal_span(value: str) -> tuple[int, int] | None:
    spans = parse_spans(value)
    if not spans:
        return None
    return max(spans, key=lambda span: (span_length(span), -span[0]))


def parse_spans(value: str) -> list[tuple[int, int]]:
    spans = []
    for item in value.split(","):
        if not item or "-" not in item:
            continue
        left, right = item.split("-", 1)
        try:
            start = int(left)
            end = int(right)
        except ValueError:
            continue
        if end >= start:
            spans.append((start, end))
    return spans


def span_length(span: tuple[int, int] | None) -> int:
    if span is None:
        return 0
    return span[1] - span[0] + 1


def format_span(span: tuple[int, int] | None) -> str:
    if span is None:
        return ""
    return f"{span[0]}-{span[1]}"


def recommended_action(gap_rows: list[dict[str, int | str]]) -> str:
    if any(int(row.get("internal", 0) or 0) > 0 or int(row.get("covered_runs", 0) or 0) > 1 for row in gap_rows):
        return "internal_bridge_or_patch"
    if any(int(row.get("left", 0) or 0) > 0 or int(row.get("right", 0) or 0) > 0 for row in gap_rows):
        return "terminal_extend"
    return "coverage_polish"


def source_name(path: Path) -> str:
    name = path.name
    suffix = ".gene_isoform.coverage_hit.tsv"
    if name.endswith(suffix):
        return name[: -len(suffix)]
    return path.stem


def parse_list(value: str) -> list[str]:
    return [item for item in value.split(",") if item]


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "source",
        "coverage_hit",
        "output_gene",
        "records",
        "supported_genes",
        "supported_transcripts",
        "near_target_transcripts",
        "near_target_count",
        "min_near_fraction",
        "max_missing_fraction",
        "near_target_left_missing_kmers",
        "near_target_right_missing_kmers",
        "near_target_internal_missing_kmers",
        "near_target_covered_runs",
        "near_target_internal_missing_spans",
        "near_target_main_internal_spans",
        "near_target_main_internal_kmers",
        "near_target_bridge_patch_bases",
        "recommended_action",
        "near_target_contributing_records",
        "top_transcript_fractions",
        "top_transcript_gaps",
        "contributing_records",
        "top_transcript_contributing_records",
        "record_ids",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def format_float(value: float) -> str:
    return f"{value:.12g}"


if __name__ == "__main__":
    raise SystemExit(main())
