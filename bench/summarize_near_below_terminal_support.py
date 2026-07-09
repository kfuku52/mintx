#!/usr/bin/env python3
"""Measure read-terminal extension support for near-below coverage targets."""

from __future__ import annotations

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.probe_partial_terminal_extensions import (  # noqa: E402
    ReadInput,
    orient_sequence,
    read_fastx,
    read_fasta_by_name,
    terminal_support,
)


DETAIL_FIELDS = [
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "side",
    "gap_kmers",
    "candidate_records",
    "best_record",
    "best_read_support",
    "best_exact_read_support",
    "best_support_margin",
    "best_distant_support_margin",
    "best_extension_bases",
    "best_gap_closed_fraction",
    "best_overlap_bases",
    "best_mate_containment_support",
    "best_support_profile",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "target_sides",
    "supported_sides",
    "gap_closed_sides",
    "target_genes",
    "supported_genes",
    "gap_closed_genes",
    "mean_gap_kmers",
    "mean_best_support",
    "mean_best_extension_bases",
    "mean_best_gap_closed_fraction",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--action", default="terminal_extend")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor", type=int, default=35)
    parser.add_argument("--max-overlap", type=int, default=140)
    parser.add_argument("--max-extension-bases", type=int, default=160)
    parser.add_argument("--min-read-support", type=int, default=1)
    parser.add_argument(
        "--max-candidate-records",
        type=int,
        default=3,
        help="try only the longest N contributing records per transcript side; 0 means all",
    )
    parser.add_argument("--near-conflict-mismatches", type=int, default=0)
    parser.add_argument("--mate-containment-min-bases", type=int, default=0)
    parser.add_argument("--max-profile-entries", type=int, default=20)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
    )
    args = parser.parse_args()

    rows: list[dict[str, str]] = []
    for case in read_tsv(args.case_summary):
        rows.extend(scan_case(case, args))
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def scan_case(case: dict[str, str], args: argparse.Namespace) -> list[dict[str, str]]:
    targets = [
        row
        for row in read_tsv(Path(case["near_below_targets"]))
        if not args.action or row.get("recommended_action", "") == args.action
    ]
    if not targets:
        return []
    records = read_fasta_by_name(Path(case["assembly"]))
    read_inputs = paired_read_inputs(Path(case["left"]), Path(case["right"]) if case.get("right") else None)
    dataset = dataset_label(case["case"])
    rows = []
    for target in targets:
        transcripts = parse_csv(target.get("near_target_transcripts", ""))
        left_gaps = parse_ints(target.get("near_target_left_missing_kmers", ""))
        right_gaps = parse_ints(target.get("near_target_right_missing_kmers", ""))
        contributing = parse_contributing_records(target.get("near_target_contributing_records", ""))
        for idx, transcript in enumerate(transcripts):
            for side, gaps in [("left", left_gaps), ("right", right_gaps)]:
                gap = gaps[idx] if idx < len(gaps) else 0
                if gap <= 0:
                    continue
                rows.append(
                    scan_target_side(
                        dataset,
                        case["case"],
                        target.get("output_gene", ""),
                        transcript,
                        side,
                        gap,
                        contributing.get(transcript, []),
                        records,
                        read_inputs,
                        args,
                    )
                )
    return rows


def scan_target_side(
    dataset: str,
    case_name: str,
    output_gene: str,
    transcript: str,
    side: str,
    gap_kmers: int,
    candidate_records: list[str],
    records,
    read_inputs: list[ReadInput],
    args: argparse.Namespace,
) -> dict[str, str]:
    candidate_records = select_candidate_records(candidate_records, records, args.max_candidate_records)
    best_record = ""
    best_support = None
    for record_id in candidate_records:
        record = records.get(record_id)
        if record is None:
            continue
        seq = orient_sequence(record.seq, "+")
        if seq is None:
            continue
        support = terminal_support(
            seq,
            side,
            read_inputs,
            args.min_anchor,
            args.max_overlap,
            args.max_extension_bases,
            args.max_profile_entries,
            args.scan_revcomp_reads,
            args.near_conflict_mismatches,
            args.mate_containment_min_bases,
        )
        if best_support is None or support_rank(support) > support_rank(best_support):
            best_support = support
            best_record = record_id
    if best_support is None:
        best_support = terminal_support(
            "",
            side,
            [],
            args.min_anchor,
            args.max_overlap,
            args.max_extension_bases,
            args.max_profile_entries,
            args.scan_revcomp_reads,
            args.near_conflict_mismatches,
            args.mate_containment_min_bases,
        )
    gap_bases = gap_kmers + args.k - 1
    gap_closed_fraction = min(best_support.extension_bases, gap_bases) / gap_bases if gap_bases else 0
    supported = best_support.read_support >= args.min_read_support
    status = "gap_closed" if supported and gap_closed_fraction >= 1.0 else "supported" if supported else "unsupported"
    return {
        "dataset": dataset,
        "case": case_name,
        "output_gene": output_gene,
        "transcript": transcript,
        "side": side,
        "gap_kmers": str(gap_kmers),
        "candidate_records": ",".join(candidate_records),
        "best_record": best_record,
        "best_read_support": str(best_support.read_support),
        "best_exact_read_support": str(best_support.exact_read_support),
        "best_support_margin": str(best_support.support_margin),
        "best_distant_support_margin": str(best_support.distant_support_margin),
        "best_extension_bases": str(best_support.extension_bases),
        "best_gap_closed_fraction": fmt(gap_closed_fraction),
        "best_overlap_bases": str(best_support.overlap_bases),
        "best_mate_containment_support": str(best_support.mate_containment_support),
        "best_support_profile": best_support.support_profile,
        "status": status,
    }


def support_rank(support) -> tuple[int, int, int, int, int]:
    return (
        support.read_support,
        support.mate_containment_support,
        support.distant_support_margin,
        support.extension_bases,
        support.overlap_bases,
    )


def select_candidate_records(candidate_records: list[str], records, limit: int) -> list[str]:
    ranked = sorted(
        candidate_records,
        key=lambda record_id: (
            len(records[record_id].seq) if record_id in records else -1,
            record_id,
        ),
        reverse=True,
    )
    if limit > 0:
        return ranked[:limit]
    return ranked


def paired_read_inputs(left: Path, right: Path | None) -> list[ReadInput]:
    if right is None:
        return [ReadInput(read) for read in read_fastx(left)]
    left_reads = read_fastx(left)
    right_reads = read_fastx(right)
    paired = [
        ReadInput(left_read, right_read)
        for left_read, right_read in zip(left_reads, right_reads, strict=False)
    ]
    paired.extend(
        ReadInput(right_read, left_read)
        for left_read, right_read in zip(left_reads, right_reads, strict=False)
    )
    return paired


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    groups = [("all", rows)]
    for side in ["left", "right"]:
        groups.append((f"side={side}", [row for row in rows if row["side"] == side]))
    return [summarize_group(name, group) for name, group in groups]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    supported = [row for row in rows if row["status"] in {"supported", "gap_closed"}]
    gap_closed = [row for row in rows if row["status"] == "gap_closed"]
    genes = {gene_key(row) for row in rows}
    supported_genes = {gene_key(row) for row in supported}
    gap_closed_genes = {gene_key(row) for row in gap_closed}
    return {
        "group": name,
        "target_sides": str(len(rows)),
        "supported_sides": str(len(supported)),
        "gap_closed_sides": str(len(gap_closed)),
        "target_genes": str(len(genes)),
        "supported_genes": str(len(supported_genes)),
        "gap_closed_genes": str(len(gap_closed_genes)),
        "mean_gap_kmers": fmt(mean(float(row["gap_kmers"]) for row in rows)),
        "mean_best_support": fmt(mean(float(row["best_read_support"]) for row in rows)),
        "mean_best_extension_bases": fmt(mean(float(row["best_extension_bases"]) for row in rows)),
        "mean_best_gap_closed_fraction": fmt(
            mean(float(row["best_gap_closed_fraction"]) for row in rows)
        ),
    }


def parse_contributing_records(value: str) -> dict[str, list[str]]:
    parsed: dict[str, list[str]] = {}
    for item in value.split(";"):
        if ":" not in item:
            continue
        transcript, records = item.split(":", 1)
        parsed[transcript] = parse_csv(records)
    return parsed


def parse_csv(value: str) -> list[str]:
    return [item for item in value.split(",") if item]


def parse_ints(value: str) -> list[int]:
    parsed = []
    for item in parse_csv(value):
        try:
            parsed.append(int(float(item)))
        except ValueError:
            parsed.append(0)
    return parsed


def dataset_label(case: str) -> str:
    return case.replace("cycle809_conservative_sequence_terminal_pair_validation/", "c809_").replace(
        "/", "_"
    )


def gene_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}"


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def fmt(value: float) -> str:
    return f"{value:.6g}"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
