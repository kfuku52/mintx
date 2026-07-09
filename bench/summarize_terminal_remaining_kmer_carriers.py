#!/usr/bin/env python3
"""Find same-gene carriers of k-mers still missing after terminal candidates."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


DETAIL_FIELDS = [
    "target_id",
    "dataset",
    "case",
    "output_gene",
    "transcript",
    "best_source_type",
    "best_source_id",
    "best_source_fraction",
    "best_source_missing_kmers",
    "same_gene_records",
    "carrier_records",
    "top_carrier_record",
    "top_carrier_missing_kmers",
    "top_carrier_fraction_of_missing",
    "top_carrier_total_target_fraction",
    "best_plus_top_carrier_fraction",
    "best_plus_all_carriers_fraction",
    "best_plus_top_carrier_missing_kmers",
    "best_plus_all_carriers_missing_kmers",
    "best_plus_top_carrier_converts_full",
    "best_plus_all_carriers_converts_full",
    "status",
]

SUMMARY_FIELDS = [
    "group",
    "target_rows",
    "targets_with_carrier",
    "targets_top_carrier_full",
    "targets_all_carriers_full",
    "mean_best_source_fraction",
    "mean_best_plus_top_carrier_fraction",
    "mean_best_plus_all_carriers_fraction",
    "mean_top_carrier_fraction_of_missing",
    "mean_carrier_records",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-summary", required=True, type=Path)
    parser.add_argument("--edge-candidates", required=True, type=Path)
    parser.add_argument("--edge-fasta", required=True, type=Path)
    parser.add_argument("--pair-combinations", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--full-threshold", type=float, default=0.95)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if not 0.0 <= args.full_threshold <= 1.0:
        parser.error("--full-threshold must be between 0 and 1")

    cases = {row["case"]: row for row in read_tsv(args.case_summary)}
    edge_seqs = read_fasta(args.edge_fasta)
    edge_rows = [
        row
        for row in read_tsv(args.edge_candidates)
        if row.get("status") == "materialized"
        and row.get("materialized_id", "") in edge_seqs
    ]
    pair_rows = [row for row in read_tsv(args.pair_combinations) if row.get("status") == "ok"]

    fasta_cache: dict[tuple[str, str], dict[str, str]] = {}
    rows = summarize_targets(edge_rows, pair_rows, edge_seqs, cases, fasta_cache, args)
    write_tsv(args.out, rows, DETAIL_FIELDS)
    write_tsv(args.summary_out, summarize(rows), SUMMARY_FIELDS)
    print(args.out)
    print(args.summary_out)
    return 0


def summarize_targets(
    edge_rows: list[dict[str, str]],
    pair_rows: list[dict[str, str]],
    edge_seqs: dict[str, str],
    cases: dict[str, dict[str, str]],
    fasta_cache: dict[tuple[str, str], dict[str, str]],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    targets = sorted({target_key(row) for row in edge_rows} | {target_key(row) for row in pair_rows})
    edge_by_id = {row["materialized_id"]: row for row in edge_rows}
    by_target_edges: dict[str, list[dict[str, str]]] = {}
    by_target_pairs: dict[str, list[dict[str, str]]] = {}
    for row in edge_rows:
        by_target_edges.setdefault(target_key(row), []).append(row)
    for row in pair_rows:
        by_target_pairs.setdefault(target_key(row), []).append(row)

    out = []
    for key in targets:
        candidates = []
        for edge in by_target_edges.get(key, []):
            candidates.append(
                (
                    "edge",
                    edge["materialized_id"],
                    as_float(edge.get("materialized_fraction", "0")),
                    edge_seqs[edge["materialized_id"]],
                )
            )
        for pair in by_target_pairs.get(key, []):
            seq = pair_union_sequence(pair, edge_by_id, edge_seqs)
            if seq:
                candidates.append(("pair_union", pair["pair_id"], as_float(pair["union_fraction"]), seq))
        if not candidates:
            continue
        candidates.sort(key=lambda item: (item[2], len(item[3]), item[1]), reverse=True)
        kind, source_id, _fraction, seq = candidates[0]
        template = by_target_edges.get(key, [])[0] if by_target_edges.get(key) else by_target_pairs[key][0]
        out.append(score_target(template, kind, source_id, seq, cases, fasta_cache, args))
    return out


def score_target(
    template: dict[str, str],
    source_type: str,
    source_id: str,
    source_seq: str,
    cases: dict[str, dict[str, str]],
    fasta_cache: dict[tuple[str, str], dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    case = cases[template["case"]]
    truth = cached_fasta(fasta_cache, "truth", case["truth"])
    assembly = cached_fasta(fasta_cache, "assembly", case["assembly"])
    transcript_seq = truth.get(template["transcript"], "")
    if not transcript_seq:
        return empty_row(template, source_type, source_id, "missing_truth")

    target_kmers = kmers(transcript_seq, args.k)
    source_kmers = kmers(source_seq, args.k)
    missing = target_kmers - source_kmers
    carriers = []
    prefix = f"{template['output_gene']}_i"
    for record_id, seq in assembly.items():
        if not record_id.startswith(prefix):
            continue
        record_kmers = kmers(seq, args.k)
        recovered = missing & record_kmers
        if recovered:
            total_cov = coverage(target_kmers, source_kmers | record_kmers)
            carriers.append((record_id, len(recovered), len(recovered) / len(missing) if missing else 0.0, total_cov, record_kmers))
    carriers.sort(key=lambda item: (item[1], item[3].fraction, item[0]), reverse=True)

    all_carrier_kmers = set()
    for _record_id, _count, _frac, _cov, record_kmers in carriers:
        all_carrier_kmers |= record_kmers
    source_cov = coverage(target_kmers, source_kmers)
    top_cov = carriers[0][3] if carriers else source_cov
    all_cov = coverage(target_kmers, source_kmers | all_carrier_kmers) if carriers else source_cov
    return {
        "target_id": target_key(template),
        "dataset": template.get("dataset", ""),
        "case": template.get("case", ""),
        "output_gene": template.get("output_gene", ""),
        "transcript": template.get("transcript", ""),
        "best_source_type": source_type,
        "best_source_id": source_id,
        "best_source_fraction": fmt(source_cov.fraction),
        "best_source_missing_kmers": str(source_cov.missing),
        "same_gene_records": str(sum(1 for record_id in assembly if record_id.startswith(prefix))),
        "carrier_records": str(len(carriers)),
        "top_carrier_record": carriers[0][0] if carriers else "",
        "top_carrier_missing_kmers": str(carriers[0][1] if carriers else 0),
        "top_carrier_fraction_of_missing": fmt(carriers[0][2] if carriers else 0.0),
        "top_carrier_total_target_fraction": fmt(top_cov.fraction),
        "best_plus_top_carrier_fraction": fmt(top_cov.fraction),
        "best_plus_all_carriers_fraction": fmt(all_cov.fraction),
        "best_plus_top_carrier_missing_kmers": str(top_cov.missing),
        "best_plus_all_carriers_missing_kmers": str(all_cov.missing),
        "best_plus_top_carrier_converts_full": bool_text(top_cov.fraction >= args.full_threshold),
        "best_plus_all_carriers_converts_full": bool_text(all_cov.fraction >= args.full_threshold),
        "status": "ok",
    }


def pair_union_sequence(
    pair: dict[str, str],
    edge_by_id: dict[str, dict[str, str]],
    edge_seqs: dict[str, str],
) -> str:
    left = edge_seqs.get(pair.get("left_materialized_id", ""))
    right = edge_seqs.get(pair.get("right_materialized_id", ""))
    if not left or not right:
        return ""
    # This diagnostic only uses k-mers; the N spacer prevents artificial
    # cross-boundary A/C/G/T k-mers from being credited.
    return left + ("N" * 100) + right


def empty_row(template: dict[str, str], source_type: str, source_id: str, status: str) -> dict[str, str]:
    out = {field: "" for field in DETAIL_FIELDS}
    out.update(
        {
            "target_id": target_key(template),
            "dataset": template.get("dataset", ""),
            "case": template.get("case", ""),
            "output_gene": template.get("output_gene", ""),
            "transcript": template.get("transcript", ""),
            "best_source_type": source_type,
            "best_source_id": source_id,
            "status": status,
        }
    )
    return out


def summarize(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    ok_rows = [row for row in rows if row["status"] == "ok"]
    return [summarize_group("all", ok_rows)]


def summarize_group(name: str, rows: list[dict[str, str]]) -> dict[str, str]:
    carriers = [row for row in rows if as_int(row["carrier_records"]) > 0]
    top_full = [row for row in rows if row["best_plus_top_carrier_converts_full"] == "1"]
    all_full = [row for row in rows if row["best_plus_all_carriers_converts_full"] == "1"]
    return {
        "group": name,
        "target_rows": str(len(rows)),
        "targets_with_carrier": str(len(carriers)),
        "targets_top_carrier_full": str(len(top_full)),
        "targets_all_carriers_full": str(len(all_full)),
        "mean_best_source_fraction": fmt(mean(as_float(row["best_source_fraction"]) for row in rows)),
        "mean_best_plus_top_carrier_fraction": fmt(mean(as_float(row["best_plus_top_carrier_fraction"]) for row in rows)),
        "mean_best_plus_all_carriers_fraction": fmt(mean(as_float(row["best_plus_all_carriers_fraction"]) for row in rows)),
        "mean_top_carrier_fraction_of_missing": fmt(mean(as_float(row["top_carrier_fraction_of_missing"]) for row in rows)),
        "mean_carrier_records": fmt(mean(as_int(row["carrier_records"]) for row in rows)),
    }


class Coverage:
    def __init__(self, covered: int, total: int) -> None:
        self.covered = covered
        self.total = total

    @property
    def missing(self) -> int:
        return max(0, self.total - self.covered)

    @property
    def fraction(self) -> float:
        return self.covered / self.total if self.total else 0.0


def coverage(target_kmers: set[str], observed_kmers: set[str]) -> Coverage:
    return Coverage(len(target_kmers & observed_kmers), len(target_kmers))


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {seq[idx : idx + k] for idx in range(0, len(seq) - k + 1)}


def target_key(row: dict[str, str]) -> str:
    return f"{row['dataset']}:{row['output_gene']}:{row['transcript']}"


def cached_fasta(cache: dict[tuple[str, str], dict[str, str]], kind: str, path: str) -> dict[str, str]:
    key = (kind, path)
    if key not in cache:
        cache[key] = read_fasta(Path(path))
    return cache[key]


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records[header.split()[0]] = "".join(parts).upper()
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records[header.split()[0]] = "".join(parts).upper()
    return records


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def mean(values) -> float:
    vals = list(values)
    return sum(vals) / len(vals) if vals else 0.0


def as_int(value: str) -> int:
    try:
        return int(float(value or "0"))
    except ValueError:
        return 0


def as_float(value: str) -> float:
    try:
        return float(value or "0")
    except ValueError:
        return 0.0


def fmt(value: float) -> str:
    return f"{value:.6g}"


def bool_text(value: bool) -> str:
    return "1" if value else "0"


if __name__ == "__main__":
    raise SystemExit(main())
