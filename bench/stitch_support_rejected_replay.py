#!/usr/bin/env python3
"""Stitch guarded support-rejected suffix replays into exact-overlap records."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


SUMMARY_FIELDS = [
    "input_records",
    "selected_rows",
    "candidate_rows",
    "eligible_rows",
    "stitched_rows",
    "patched_records",
    "added_bases",
    "min_overlap_bases",
    "max_overlap_bases",
    "max_added_bases",
    "drop_targets",
    "dropped_target_records",
    "rejected_rows",
    "rejected_side",
    "rejected_record_idx",
    "rejected_overlap",
    "rejected_added_bases",
    "rejected_conflict",
]

SELECTED_FIELDS = [
    "candidate_id",
    "source_record_idx",
    "target_record_idx",
    "source_record_path",
    "target_record_name",
    "overlap_bases",
    "added_bases",
    "source_extension_bases",
    "source_mean_cov",
    "component_introduced_novel_kmers",
    "source_header",
    "target_header",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class StitchCandidate:
    row: dict[str, str]
    source_idx: int
    target_idx: int
    overlap: int
    added_bases: int

    @property
    def candidate_id(self) -> str:
        return self.row.get("candidate_id", "")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--selected", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--min-overlap-bases", type=int, default=8)
    parser.add_argument(
        "--max-overlap-bases",
        type=int,
        default=0,
        help="maximum exact suffix-prefix overlap; zero disables this ceiling",
    )
    parser.add_argument(
        "--max-added-bases",
        type=int,
        default=0,
        help="maximum target-only bases added by the stitch; zero disables this ceiling",
    )
    parser.add_argument(
        "--drop-targets",
        action="store_true",
        help="drop target records fully contained by the stitched source record",
    )
    args = parser.parse_args()

    records = read_fasta(args.component_fasta)
    selected_rows = read_tsv(args.selected)
    candidates: list[StitchCandidate] = []
    rejected = Counter()
    for row in selected_rows:
        row_candidates, row_rejected = candidates_from_selected_row(row, records, args)
        rejected.update(row_rejected)
        candidates.extend(row_candidates)

    stitched = select_nonconflicting(candidates, rejected)
    patched = apply_stitches(records, stitched, args.drop_targets)
    write_fasta(args.out, patched)
    if args.selected_out:
        write_selected(args.selected_out, records, stitched)
    write_summary(args.summary_out, records, selected_rows, candidates, stitched, rejected, args)
    return 0


def candidates_from_selected_row(
    row: dict[str, str],
    records: list[FastaRecord],
    args: argparse.Namespace,
) -> tuple[list[StitchCandidate], Counter[str]]:
    rejected = Counter()
    if row.get("side", "") != "suffix":
        rejected["side"] += 1
        return [], rejected
    source_idx = parse_int(row.get("record_idx", "-1"))
    if source_idx < 0 or source_idx >= len(records):
        rejected["record_idx"] += 1
        return [], rejected
    source = records[source_idx].seq
    out: list[StitchCandidate] = []
    best_overlap = 0
    for target_idx, target in enumerate(records):
        if target_idx == source_idx:
            continue
        overlap = suffix_prefix_overlap(source, target.seq, args.max_overlap_bases)
        best_overlap = max(best_overlap, overlap)
        if overlap < args.min_overlap_bases:
            continue
        added_bases = len(target.seq) - overlap
        if added_bases <= 0:
            continue
        if args.max_added_bases > 0 and added_bases > args.max_added_bases:
            rejected["added_bases"] += 1
            continue
        out.append(
            StitchCandidate(
                row=row,
                source_idx=source_idx,
                target_idx=target_idx,
                overlap=overlap,
                added_bases=added_bases,
            )
        )
    if not out and best_overlap < args.min_overlap_bases:
        rejected["overlap"] += 1
    return out, rejected


def suffix_prefix_overlap(source: str, target: str, max_overlap_bases: int) -> int:
    limit = min(len(source), len(target))
    if max_overlap_bases > 0:
        limit = min(limit, max_overlap_bases)
    for overlap in range(limit, 0, -1):
        if source[-overlap:] == target[:overlap]:
            return overlap
    return 0


def select_nonconflicting(
    candidates: list[StitchCandidate],
    rejected: Counter[str],
) -> list[StitchCandidate]:
    candidates = sorted(
        candidates,
        key=lambda item: (
            item.overlap,
            item.added_bases,
            item.candidate_id,
            -item.source_idx,
            -item.target_idx,
        ),
        reverse=True,
    )
    used_sources: set[int] = set()
    used_targets: set[int] = set()
    selected: list[StitchCandidate] = []
    for candidate in candidates:
        if (
            candidate.source_idx in used_sources
            or candidate.source_idx in used_targets
            or candidate.target_idx in used_sources
            or candidate.target_idx in used_targets
        ):
            rejected["conflict"] += 1
            continue
        selected.append(candidate)
        used_sources.add(candidate.source_idx)
        used_targets.add(candidate.target_idx)
    return sorted(selected, key=lambda item: (item.source_idx, item.target_idx))


def apply_stitches(
    records: list[FastaRecord],
    stitched: list[StitchCandidate],
    drop_targets: bool,
) -> list[FastaRecord]:
    by_source = {candidate.source_idx: candidate for candidate in stitched}
    target_indexes = {candidate.target_idx for candidate in stitched}
    out: list[FastaRecord] = []
    for idx, record in enumerate(records):
        if drop_targets and idx in target_indexes:
            continue
        candidate = by_source.get(idx)
        if candidate is None:
            out.append(record)
            continue
        target = records[candidate.target_idx]
        seq = record.seq + target.seq[candidate.overlap :]
        header = update_header(
            record.header,
            len(seq),
            candidate.target_idx,
            candidate.overlap,
            candidate.added_bases,
        )
        out.append(FastaRecord(header, seq))
    return out


def update_header(
    header: str,
    seq_len: int,
    target_idx: int,
    overlap: int,
    added_bases: int,
) -> str:
    if re.search(r"\blen=\d+", header):
        header = re.sub(r"\blen=\d+", f"len={seq_len}", header, count=1)
    else:
        header = f"{header} len={seq_len}"
    return (
        f"{header}|support_rejected_stitch_target={target_idx}"
        f"|support_rejected_stitch_overlap={overlap}"
        f"|support_rejected_stitch_added={added_bases}"
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append(FastaRecord(header, "".join(parts).upper()))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        records.append(FastaRecord(header, "".join(parts).upper()))
    return records


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


def write_selected(
    path: Path,
    records: list[FastaRecord],
    stitched: list[StitchCandidate],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SELECTED_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for candidate in stitched:
            source = records[candidate.source_idx]
            target = records[candidate.target_idx]
            row = candidate.row
            writer.writerow(
                {
                    "candidate_id": candidate.candidate_id,
                    "source_record_idx": candidate.source_idx,
                    "target_record_idx": candidate.target_idx,
                    "source_record_path": row.get("record_path", ""),
                    "target_record_name": target.name,
                    "overlap_bases": candidate.overlap,
                    "added_bases": candidate.added_bases,
                    "source_extension_bases": row.get("added_bases", ""),
                    "source_mean_cov": row.get("source_mean_cov", ""),
                    "component_introduced_novel_kmers": row.get(
                        "component_introduced_novel_kmers", ""
                    ),
                    "source_header": source.header,
                    "target_header": target.header,
                }
            )


def write_summary(
    path: Path,
    records: list[FastaRecord],
    selected_rows: list[dict[str, str]],
    candidates: list[StitchCandidate],
    stitched: list[StitchCandidate],
    rejected: Counter[str],
    args: argparse.Namespace,
) -> None:
    row = {
        "input_records": str(len(records)),
        "selected_rows": str(len(selected_rows)),
        "candidate_rows": str(len(candidates)),
        "eligible_rows": str(len(candidates)),
        "stitched_rows": str(len(stitched)),
        "patched_records": str(len({candidate.source_idx for candidate in stitched})),
        "added_bases": str(sum(candidate.added_bases for candidate in stitched)),
        "min_overlap_bases": str(args.min_overlap_bases),
        "max_overlap_bases": str(args.max_overlap_bases),
        "max_added_bases": str(args.max_added_bases),
        "drop_targets": "true" if args.drop_targets else "false",
        "dropped_target_records": (
            str(len({candidate.target_idx for candidate in stitched}))
            if args.drop_targets
            else "0"
        ),
        "rejected_rows": str(sum(rejected.values())),
    }
    for field in SUMMARY_FIELDS:
        if field.startswith("rejected_") and field != "rejected_rows":
            row[field] = str(rejected.get(field.removeprefix("rejected_"), 0))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SUMMARY_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(row)


def parse_int(text: str) -> int:
    text = str(text).strip()
    if not text:
        return 0
    return int(float(text))


if __name__ == "__main__":
    raise SystemExit(main())
