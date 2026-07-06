#!/usr/bin/env python3
"""Probe read-supported terminal extensions for partial transcript targets."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


CANDIDATE_FIELDS = [
    "candidate_id",
    "label",
    "gene_id",
    "transcript",
    "guard_roles",
    "target_status",
    "status",
    "terminal_action",
    "terminal_side",
    "gap_bases",
    "terminal_record",
    "terminal_materialized_chain_depth",
    "record_orientation",
    "anchor_bases",
    "overlap_bases",
    "extension_bases",
    "gap_after_extension_bases",
    "gap_closed_fraction",
    "extension_sequence",
    "read_support",
    "exact_read_support",
    "conflicting_read_count",
    "near_conflicting_read_count",
    "distant_conflicting_read_count",
    "support_margin",
    "distant_support_margin",
    "mate_containment_support",
    "supported_overlap_count",
    "min_supported_overlap",
    "max_supported_overlap",
    "support_profile",
    "record_len",
    "extended_len",
    "extended_record_name",
    "terminal_priority_score",
    "source_target_row",
]

SUMMARY_FIELDS = [
    "label",
    "target_rows",
    "eligible_rows",
    "missing_record_rows",
    "unsupported_orientation_rows",
    "candidate_rows",
    "read_supported_rows",
    "selected_rows",
    "selected_safe_rows",
    "selected_regression_review_rows",
    "selected_calibration_rows",
    "full_status_candidate_rows",
    "full_status_positive_margin_rows",
    "full_status_nonpositive_margin_rows",
    "full_status_conflict_rows",
    "full_status_positive_margin_min_anchor_overlap_rows",
    "full_status_positive_margin_non_min_anchor_overlap_rows",
    "positive_support_margin_rows",
    "positive_distant_support_margin_rows",
    "positive_margin_rows",
    "gap_closed_rows",
    "positive_margin_gap_closed_rows",
    "min_anchor_overlap_rows",
    "positive_margin_min_anchor_overlap_rows",
    "positive_margin_non_min_anchor_overlap_rows",
    "recursive_candidate_rows",
    "recursive_positive_margin_rows",
    "recursive_gap_closed_rows",
    "recursive_positive_margin_gap_closed_rows",
    "recursive_positive_margin_min_anchor_overlap_rows",
    "recursive_positive_margin_non_min_anchor_overlap_rows",
    "right_candidate_rows",
    "left_candidate_rows",
    "right_positive_margin_non_min_anchor_overlap_rows",
    "left_positive_margin_non_min_anchor_overlap_rows",
    "top_gene",
    "top_transcript",
    "top_terminal_side",
    "top_terminal_record",
    "top_extension_bases",
    "top_gap_after_extension_bases",
    "top_gap_closed_fraction",
    "top_read_support",
    "top_support_margin",
    "top_overlap_bases",
    "max_gap_bases",
    "min_anchor",
    "max_overlap",
    "max_extension_bases",
    "min_read_support",
    "component_fasta",
    "left_reads",
    "right_reads",
    "out",
    "fasta_out",
]


DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class ExtensionSupport:
    read_support: int
    exact_read_support: int
    conflicting_read_count: int
    near_conflicting_read_count: int
    distant_conflicting_read_count: int
    mate_containment_support: int
    overlap_bases: int
    extension_sequence: str
    supported_overlap_count: int
    min_supported_overlap: int
    max_supported_overlap: int
    support_profile: str

    @property
    def extension_bases(self) -> int:
        return len(self.extension_sequence)

    @property
    def support_margin(self) -> int:
        return self.read_support - self.conflicting_read_count

    @property
    def distant_support_margin(self) -> int:
        return self.read_support - self.distant_conflicting_read_count


@dataclass(frozen=True)
class ReadInput:
    read: str
    mate: str = ""


@dataclass(frozen=True)
class ExtensionObservation:
    extension: str
    overlap: int
    mate: str = ""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--terminal-targets", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--label", help="only probe target rows with this label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument("--left", type=Path, help="left/single-end FASTQ/FASTA reads")
    parser.add_argument("--right", type=Path, help="right paired FASTQ/FASTA reads")
    parser.add_argument("--min-anchor", type=int, default=35)
    parser.add_argument("--max-overlap", type=int, default=100)
    parser.add_argument("--max-extension-bases", type=int, default=120)
    parser.add_argument("--min-read-support", type=int, default=1)
    parser.add_argument(
        "--near-conflict-mismatches",
        type=int,
        default=0,
        help=(
            "count same-length conflicting extensions within this Hamming distance "
            "as near conflicts instead of distant conflicts"
        ),
    )
    parser.add_argument(
        "--mate-containment-min-bases",
        type=int,
        default=0,
        help=(
            "when paired reads are provided, prefer extensions whose supporting read's mate "
            "shares at least this many exact bases with the candidate extended sequence"
        ),
    )
    parser.add_argument("--max-profile-entries", type=int, default=20)
    parser.add_argument(
        "--scan-revcomp-reads",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="scan each read in observed and reverse-complement orientation",
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--fasta-out", type=Path)
    args = parser.parse_args()

    if args.min_anchor <= 0:
        parser.error("--min-anchor must be positive")
    if args.max_overlap < args.min_anchor:
        parser.error("--max-overlap must be at least --min-anchor")
    if args.max_extension_bases <= 0:
        parser.error("--max-extension-bases must be positive")
    if args.min_read_support <= 0:
        parser.error("--min-read-support must be positive")
    if args.near_conflict_mismatches < 0:
        parser.error("--near-conflict-mismatches must be non-negative")
    if args.mate_containment_min_bases < 0:
        parser.error("--mate-containment-min-bases must be non-negative")

    records = read_fasta_by_name(args.component_fasta)
    targets = [
        row
        for row in read_tsv(args.terminal_targets)
        if (not args.label or row.get("label", "") == args.label)
        and (args.side == "both" or row.get("terminal_side", "") == args.side)
    ]
    read_inputs = read_inputs_from_args(args)

    rows: list[dict[str, str]] = []
    extended_records: dict[str, FastaRecord] = {}
    counters = Counter()
    for row_index, row in enumerate(targets, start=1):
        out_row, extended = probe_target_row(row, row_index, records, read_inputs, args)
        counters[out_row["status"]] += 1
        rows.append(out_row)
        if extended is not None:
            extended_records[out_row["source_target_row"]] = extended

    rows.sort(key=candidate_sort_key)
    for rank, row in enumerate(rows, start=1):
        if row.get("status") == "candidate":
            row["candidate_id"] = f"partial_terminal_extension_{rank}"
            if row.get("extended_record_name"):
                row["extended_record_name"] = row["candidate_id"]

    write_tsv(args.out, rows, CANDIDATE_FIELDS)
    if args.fasta_out:
        write_fasta(args.fasta_out, refresh_extended_record_names(extended_records, rows))
    write_tsv(args.summary_out, [summary_row(targets, rows, counters, args)], SUMMARY_FIELDS)
    return 0


def read_inputs_from_args(args: argparse.Namespace) -> list[ReadInput]:
    if args.left and args.right:
        left_reads = read_fastx(args.left)
        right_reads = read_fastx(args.right)
        paired = [
            ReadInput(left, right)
            for left, right in zip(left_reads, right_reads, strict=False)
        ]
        paired.extend(
            ReadInput(right, left)
            for left, right in zip(left_reads, right_reads, strict=False)
        )
        return paired
    reads: list[str] = []
    if args.left:
        reads.extend(read_fastx(args.left))
    if args.right:
        reads.extend(read_fastx(args.right))
    return [ReadInput(read) for read in reads]


def probe_target_row(
    row: dict[str, str],
    row_index: int,
    records: dict[str, FastaRecord],
    read_inputs: list[ReadInput],
    args: argparse.Namespace,
) -> tuple[dict[str, str], FastaRecord | None]:
    record = records.get(row.get("terminal_record", ""))
    if record is None:
        return (
            candidate_row(
                row,
                row_index,
                "missing_record",
                empty_support(),
                record,
                records,
                args,
            ),
            None,
        )
    oriented_seq = orient_sequence(record.seq, row.get("record_orientation", "+"))
    if oriented_seq is None:
        return candidate_row(
            row,
            row_index,
            "unsupported_orientation",
            empty_support(),
            record,
            records,
            args,
        ), None

    support = terminal_support(
        oriented_seq,
        row.get("terminal_side", ""),
        read_inputs,
        args.min_anchor,
        args.max_overlap,
        args.max_extension_bases,
        args.max_profile_entries,
        args.scan_revcomp_reads,
        args.near_conflict_mismatches,
        args.mate_containment_min_bases,
    )
    status = (
        "candidate"
        if support.read_support >= args.min_read_support
        else "unsupported"
    )
    out = candidate_row(row, row_index, status, support, record, records, args)
    if status != "candidate":
        return out, None
    extended_seq = (
        support.extension_sequence + oriented_seq
        if row.get("terminal_side", "") == "left"
        else oriented_seq + support.extension_sequence
    )
    return out, FastaRecord(extended_header(out, row, record), extended_seq)


def terminal_support(
    seq: str,
    side: str,
    read_inputs: list[ReadInput],
    min_anchor: int,
    max_overlap: int,
    max_extension_bases: int,
    max_profile_entries: int,
    scan_revcomp: bool,
    near_conflict_mismatches: int,
    mate_containment_min_bases: int,
) -> ExtensionSupport:
    observed: list[ExtensionObservation] = []
    for read_input in read_inputs:
        best = best_read_extension(
            seq,
            side,
            read_input.read,
            min_anchor,
            max_overlap,
            max_extension_bases,
            scan_revcomp,
        )
        if best:
            observed.append(
                ExtensionObservation(
                    extension=best[0],
                    overlap=best[1],
                    mate=read_input.mate,
                )
            )
    if not observed:
        return empty_support()

    exact_counts: Counter[str] = Counter(obs.extension for obs in observed)
    overlap_by_extension: dict[str, int] = {}
    for obs in observed:
        overlap_by_extension[obs.extension] = max(
            overlap_by_extension.get(obs.extension, 0), obs.overlap
        )

    best_extension = ""
    best_rank: tuple[int, int, int, int, int, str] | None = None
    best_support = 0
    best_conflicts = 0
    best_near_conflicts = 0
    best_distant_conflicts = 0
    best_mate_containment_support = 0
    for extension in sorted(exact_counts):
        support = sum(
            compatible_extension(extension, obs.extension, side=side)
            for obs in observed
        )
        near_conflicts = sum(
            (not compatible_extension(extension, obs.extension, side=side))
            and near_extension_conflict(
                extension,
                obs.extension,
                near_conflict_mismatches,
            )
            for obs in observed
        )
        conflicts = len(observed) - support
        distant_conflicts = conflicts - near_conflicts
        mate_containment_support = extension_mate_containment_support(
            seq,
            side,
            extension,
            observed,
            mate_containment_min_bases,
            scan_revcomp,
        )
        rank = (
            support,
            mate_containment_support,
            -distant_conflicts,
            len(extension),
            overlap_by_extension.get(extension, 0),
            extension,
        )
        if best_rank is None or rank > best_rank:
            best_rank = rank
            best_extension = extension
            best_support = support
            best_conflicts = conflicts
            best_near_conflicts = near_conflicts
            best_distant_conflicts = distant_conflicts
            best_mate_containment_support = mate_containment_support

    overlaps = [obs.overlap for obs in observed]
    profile_items = []
    for extension, exact_support in exact_counts.items():
        compatible_support = sum(
            compatible_extension(extension, obs.extension, side=side)
            for obs in observed
        )
        profile_items.append(
            (
                compatible_support,
                exact_support,
                overlap_by_extension.get(extension, 0),
                extension,
            )
        )
    profile_items.sort(key=lambda item: (-item[0], -len(item[3]), -item[2], item[3]))
    return ExtensionSupport(
        read_support=best_support,
        exact_read_support=exact_counts[best_extension],
        conflicting_read_count=best_conflicts,
        near_conflicting_read_count=best_near_conflicts,
        distant_conflicting_read_count=best_distant_conflicts,
        mate_containment_support=best_mate_containment_support,
        overlap_bases=overlap_by_extension.get(best_extension, 0),
        extension_sequence=best_extension,
        supported_overlap_count=len(set(overlaps)),
        min_supported_overlap=min(overlaps),
        max_supported_overlap=max(overlaps),
        support_profile=";".join(
            f"{overlap}:{exact}:{compatible}:{extension}"
            for compatible, exact, overlap, extension in profile_items[:max_profile_entries]
        ),
    )


def best_read_extension(
    seq: str,
    side: str,
    read: str,
    min_anchor: int,
    max_overlap: int,
    max_extension_bases: int,
    scan_revcomp: bool,
) -> tuple[str, int] | None:
    best: tuple[str, int] | None = None
    for oriented in oriented_reads(read, scan_revcomp):
        match = best_oriented_read_extension(
            seq,
            side,
            oriented,
            min_anchor,
            max_overlap,
            max_extension_bases,
        )
        if match is None:
            continue
        if best is None or (match[1], len(match[0]), match[0]) > (
            best[1],
            len(best[0]),
            best[0],
        ):
            best = match
    return best


def best_oriented_read_extension(
    seq: str,
    side: str,
    read: str,
    min_anchor: int,
    max_overlap: int,
    max_extension_bases: int,
) -> tuple[str, int] | None:
    max_candidate_overlap = min(max_overlap, len(seq), len(read) - 1)
    for overlap in range(max_candidate_overlap, min_anchor - 1, -1):
        if side == "right" and read.startswith(seq[-overlap:]):
            extension = read[overlap:]
        elif side == "left" and read.endswith(seq[:overlap]):
            extension = read[:-overlap]
        else:
            continue
        if 0 < len(extension) <= max_extension_bases:
            return extension, overlap
    return None


def compatible_extension(left: str, right: str, *, side: str) -> bool:
    if side == "left":
        return left.endswith(right) or right.endswith(left)
    return left.startswith(right) or right.startswith(left)


def near_extension_conflict(left: str, right: str, max_mismatches: int) -> bool:
    if max_mismatches <= 0 or len(left) != len(right):
        return False
    return sum(a != b for a, b in zip(left, right)) <= max_mismatches


def extension_mate_containment_support(
    seq: str,
    side: str,
    extension: str,
    observations: list[ExtensionObservation],
    min_bases: int,
    scan_revcomp: bool,
) -> int:
    if min_bases <= 0:
        return 0
    candidate_seq = extension + seq if side == "left" else seq + extension
    return sum(
        compatible_extension(extension, obs.extension, side=side)
        and mate_has_exact_match(obs.mate, candidate_seq, min_bases, scan_revcomp)
        for obs in observations
    )


def mate_has_exact_match(
    mate: str,
    candidate_seq: str,
    min_bases: int,
    scan_revcomp: bool,
) -> bool:
    if not mate:
        return False
    for oriented in oriented_reads(mate, scan_revcomp):
        max_len = min(len(oriented), len(candidate_seq))
        for length in range(max_len, min_bases - 1, -1):
            for start in range(0, len(oriented) - length + 1):
                if oriented[start : start + length] in candidate_seq:
                    return True
    return False


def oriented_reads(seq: str, scan_revcomp: bool) -> list[str]:
    seq = seq.upper()
    if not scan_revcomp:
        return [seq]
    rc = reverse_complement(seq)
    return [seq] if rc == seq else [seq, rc]


def candidate_row(
    row: dict[str, str],
    row_index: int,
    status: str,
    support: ExtensionSupport,
    record: FastaRecord | None,
    records: dict[str, FastaRecord],
    args: argparse.Namespace,
) -> dict[str, str]:
    record_len = len(record.seq) if record else 0
    extended_len = record_len + support.extension_bases if status == "candidate" else 0
    gap_bases = parse_int(row.get("gap_bases", "0"))
    gap_after_extension = max(gap_bases - support.extension_bases, 0)
    return {
        "candidate_id": f"target_row_{row_index}",
        "label": row.get("label", args.label or ""),
        "gene_id": row.get("gene_id", ""),
        "transcript": row.get("transcript", ""),
        "guard_roles": row.get("guard_roles", ""),
        "target_status": row.get("status", ""),
        "status": status,
        "terminal_action": row.get("terminal_action", ""),
        "terminal_side": row.get("terminal_side", ""),
        "gap_bases": row.get("gap_bases", ""),
        "terminal_record": row.get("terminal_record", ""),
        "terminal_materialized_chain_depth": str(
            terminal_materialized_chain_depth(record, records)
        ),
        "record_orientation": row.get("record_orientation", ""),
        "anchor_bases": str(support.overlap_bases),
        "overlap_bases": str(support.overlap_bases),
        "extension_bases": str(support.extension_bases),
        "gap_after_extension_bases": str(
            gap_after_extension if status == "candidate" else 0
        ),
        "gap_closed_fraction": gap_closed_fraction(
            gap_bases, support.extension_bases, status
        ),
        "extension_sequence": support.extension_sequence,
        "read_support": str(support.read_support),
        "exact_read_support": str(support.exact_read_support),
        "conflicting_read_count": str(support.conflicting_read_count),
        "near_conflicting_read_count": str(support.near_conflicting_read_count),
        "distant_conflicting_read_count": str(support.distant_conflicting_read_count),
        "support_margin": str(support.support_margin),
        "distant_support_margin": str(support.distant_support_margin),
        "mate_containment_support": str(support.mate_containment_support),
        "supported_overlap_count": str(support.supported_overlap_count),
        "min_supported_overlap": str(support.min_supported_overlap),
        "max_supported_overlap": str(support.max_supported_overlap),
        "support_profile": support.support_profile,
        "record_len": str(record_len),
        "extended_len": str(extended_len),
        "extended_record_name": "candidate" if status == "candidate" else "",
        "terminal_priority_score": priority_score(row, status, support),
        "source_target_row": str(row_index),
    }


def priority_score(
    row: dict[str, str],
    status: str,
    support: ExtensionSupport,
) -> str:
    status_bonus = 1000.0 if status == "candidate" else 0.0
    role_bonus = 100.0 if "safe" in row.get("guard_roles", "").split(";") else 0.0
    coverage = parse_float(row.get("interval_coverage", "0"))
    kmer = parse_float(row.get("kmer_coverage", "0"))
    gap = parse_int(row.get("gap_bases", "0"))
    score = (
        status_bonus
        + role_bonus
        + support.support_margin * 30.0
        + support.read_support * 20.0
        + support.exact_read_support * 5.0
        + support.overlap_bases
        + support.extension_bases / 10.0
        + coverage * 100.0
        + kmer * 25.0
        - gap / 100.0
    )
    return f"{score:.6f}"


def gap_closed_fraction(gap_bases: int, extension_bases: int, status: str) -> str:
    if status != "candidate" or gap_bases <= 0:
        return "0"
    return f"{min(extension_bases, gap_bases) / gap_bases:.12g}"


def candidate_sort_key(row: dict[str, str]) -> tuple[float, int, int, str, str, str]:
    return (
        -parse_float(row.get("terminal_priority_score", "0")),
        parse_int(row.get("gap_bases", "0")),
        -parse_int(row.get("extension_bases", "0")),
        row.get("gene_id", ""),
        row.get("transcript", ""),
        row.get("terminal_side", ""),
    )


def summary_row(
    targets: list[dict[str, str]],
    candidates: list[dict[str, str]],
    counters: Counter[str],
    args: argparse.Namespace,
) -> dict[str, str]:
    selected = [row for row in candidates if row.get("status") == "candidate"]
    top = selected[0] if selected else {}
    return {
        "label": args.label or unique_join(row.get("label", "") for row in targets),
        "target_rows": str(len(targets)),
        "eligible_rows": str(
            len(targets)
            - counters.get("missing_record", 0)
            - counters.get("unsupported_orientation", 0)
        ),
        "missing_record_rows": str(counters.get("missing_record", 0)),
        "unsupported_orientation_rows": str(counters.get("unsupported_orientation", 0)),
        "candidate_rows": str(counters.get("candidate", 0)),
        "read_supported_rows": str(counters.get("candidate", 0)),
        "selected_rows": str(len(selected)),
        "selected_safe_rows": str(count_role(selected, "safe")),
        "selected_regression_review_rows": str(count_role(selected, "regression_review")),
        "selected_calibration_rows": str(count_role(selected, "calibration")),
        "full_status_candidate_rows": str(count_target_status(selected, "full")),
        "full_status_positive_margin_rows": str(
            sum(
                row.get("target_status") == "full" and positive_margin(row)
                for row in selected
            )
        ),
        "full_status_nonpositive_margin_rows": str(
            sum(
                row.get("target_status") == "full"
                and (
                    parse_int(row.get("support_margin", "0")) <= 0
                    or parse_int(row.get("distant_support_margin", "0")) <= 0
                )
                for row in selected
            )
        ),
        "full_status_conflict_rows": str(
            sum(
                row.get("target_status") == "full"
                and (
                    parse_int(row.get("conflicting_read_count", "0")) > 0
                    or parse_int(row.get("distant_conflicting_read_count", "0")) > 0
                )
                for row in selected
            )
        ),
        "full_status_positive_margin_min_anchor_overlap_rows": str(
            sum(
                row.get("target_status") == "full"
                and positive_margin(row)
                and min_anchor_overlap(row, args.min_anchor)
                for row in selected
            )
        ),
        "full_status_positive_margin_non_min_anchor_overlap_rows": str(
            sum(
                row.get("target_status") == "full"
                and positive_margin(row)
                and non_min_anchor_overlap(row, args.min_anchor)
                for row in selected
            )
        ),
        "positive_support_margin_rows": str(
            sum(parse_int(row.get("support_margin", "0")) > 0 for row in selected)
        ),
        "positive_distant_support_margin_rows": str(
            sum(
                parse_int(row.get("distant_support_margin", "0")) > 0
                for row in selected
            )
        ),
        "positive_margin_rows": str(sum(positive_margin(row) for row in selected)),
        "gap_closed_rows": str(sum(gap_closed(row) for row in selected)),
        "positive_margin_gap_closed_rows": str(
            sum(positive_margin(row) and gap_closed(row) for row in selected)
        ),
        "min_anchor_overlap_rows": str(
            sum(min_anchor_overlap(row, args.min_anchor) for row in selected)
        ),
        "positive_margin_min_anchor_overlap_rows": str(
            sum(
                positive_margin(row) and min_anchor_overlap(row, args.min_anchor)
                for row in selected
            )
        ),
        "positive_margin_non_min_anchor_overlap_rows": str(
            sum(
                positive_margin(row) and non_min_anchor_overlap(row, args.min_anchor)
                for row in selected
            )
        ),
        "recursive_candidate_rows": str(
            sum(
                parse_int(row.get("terminal_materialized_chain_depth", "0")) > 0
                for row in selected
            )
        ),
        "recursive_positive_margin_rows": str(
            sum(
                positive_margin(row)
                and parse_int(row.get("terminal_materialized_chain_depth", "0")) > 0
                for row in selected
            )
        ),
        "recursive_gap_closed_rows": str(
            sum(
                gap_closed(row)
                and parse_int(row.get("terminal_materialized_chain_depth", "0")) > 0
                for row in selected
            )
        ),
        "recursive_positive_margin_gap_closed_rows": str(
            sum(
                positive_margin(row)
                and gap_closed(row)
                and parse_int(row.get("terminal_materialized_chain_depth", "0")) > 0
                for row in selected
            )
        ),
        "recursive_positive_margin_min_anchor_overlap_rows": str(
            sum(
                positive_margin(row)
                and min_anchor_overlap(row, args.min_anchor)
                and parse_int(row.get("terminal_materialized_chain_depth", "0")) > 0
                for row in selected
            )
        ),
        "recursive_positive_margin_non_min_anchor_overlap_rows": str(
            sum(
                positive_margin(row)
                and non_min_anchor_overlap(row, args.min_anchor)
                and parse_int(row.get("terminal_materialized_chain_depth", "0")) > 0
                for row in selected
            )
        ),
        "right_candidate_rows": str(
            sum(row.get("terminal_side") == "right" for row in selected)
        ),
        "left_candidate_rows": str(
            sum(row.get("terminal_side") == "left" for row in selected)
        ),
        "right_positive_margin_non_min_anchor_overlap_rows": str(
            sum(
                row.get("terminal_side") == "right"
                and positive_margin(row)
                and non_min_anchor_overlap(row, args.min_anchor)
                for row in selected
            )
        ),
        "left_positive_margin_non_min_anchor_overlap_rows": str(
            sum(
                row.get("terminal_side") == "left"
                and positive_margin(row)
                and non_min_anchor_overlap(row, args.min_anchor)
                for row in selected
            )
        ),
        "top_gene": top.get("gene_id", ""),
        "top_transcript": top.get("transcript", ""),
        "top_terminal_side": top.get("terminal_side", ""),
        "top_terminal_record": top.get("terminal_record", ""),
        "top_extension_bases": top.get("extension_bases", "0" if candidates else ""),
        "top_gap_after_extension_bases": top.get(
            "gap_after_extension_bases", "0" if candidates else ""
        ),
        "top_gap_closed_fraction": top.get(
            "gap_closed_fraction", "0" if candidates else ""
        ),
        "top_read_support": top.get("read_support", "0" if candidates else ""),
        "top_support_margin": top.get("support_margin", "0" if candidates else ""),
        "top_overlap_bases": top.get("overlap_bases", "0" if candidates else ""),
        "max_gap_bases": str(
            max((parse_int(row.get("gap_bases", "0")) for row in candidates), default=0)
        ),
        "min_anchor": str(args.min_anchor),
        "max_overlap": str(args.max_overlap),
        "max_extension_bases": str(args.max_extension_bases),
        "min_read_support": str(args.min_read_support),
        "component_fasta": str(args.component_fasta),
        "left_reads": str(args.left or ""),
        "right_reads": str(args.right or ""),
        "out": str(args.out),
        "fasta_out": str(args.fasta_out or ""),
    }


def refresh_extended_record_names(
    extended_records: dict[str, FastaRecord],
    candidates: list[dict[str, str]],
) -> list[FastaRecord]:
    out: list[FastaRecord] = []
    for row in candidates:
        if row.get("status") != "candidate":
            continue
        record = extended_records.get(row.get("source_target_row", ""))
        if record is None:
            continue
        name = row.get("candidate_id", "")
        header = re.sub(r"^\S+", name, record.header, count=1)
        out.append(FastaRecord(header, record.seq))
    return out


def extended_header(
    row_out: dict[str, str],
    row: dict[str, str],
    record: FastaRecord,
) -> str:
    return (
        f"{row_out['extended_record_name']} len={row_out['extended_len']}"
        f" label={row_out['label']}"
        f" gene_id={row_out['gene_id']}"
        f" transcript={row_out['transcript']}"
        f" terminal_record={record.name}"
        f" terminal_side={row_out['terminal_side']}"
        f" gap_bases={row.get('gap_bases', '')}"
        f" overlap_bases={row_out['overlap_bases']}"
        f" extension_bases={row_out['extension_bases']}"
        f" read_support={row_out['read_support']}"
    )


def empty_support() -> ExtensionSupport:
    return ExtensionSupport(
        read_support=0,
        exact_read_support=0,
        conflicting_read_count=0,
        near_conflicting_read_count=0,
        distant_conflicting_read_count=0,
        mate_containment_support=0,
        overlap_bases=0,
        extension_sequence="",
        supported_overlap_count=0,
        min_supported_overlap=0,
        max_supported_overlap=0,
        support_profile="",
    )


def count_role(rows: list[dict[str, str]], role: str) -> int:
    return sum(role in row.get("guard_roles", "").split(";") for row in rows)


def count_target_status(rows: list[dict[str, str]], status: str) -> int:
    return sum(row.get("target_status") == status for row in rows)


def positive_margin(row: dict[str, str]) -> bool:
    return (
        parse_int(row.get("support_margin", "0")) > 0
        and parse_int(row.get("distant_support_margin", "0")) > 0
    )


def gap_closed(row: dict[str, str]) -> bool:
    return (
        parse_int(row.get("gap_bases", "0")) > 0
        and parse_int(row.get("extension_bases", "0")) > 0
        and parse_int(row.get("gap_after_extension_bases", "0")) == 0
    )


def min_anchor_overlap(row: dict[str, str], min_anchor: int) -> bool:
    overlap = parse_int(row.get("overlap_bases", "0"))
    return overlap > 0 and overlap <= min_anchor


def non_min_anchor_overlap(row: dict[str, str], min_anchor: int) -> bool:
    return parse_int(row.get("overlap_bases", "0")) > min_anchor


def terminal_materialized_chain_depth(
    record: FastaRecord | None,
    records: dict[str, FastaRecord],
) -> int:
    if record is None:
        return 0
    depth = 0
    current = record
    seen = {record.name}
    while header_flag(current.header, "materialized_partial_terminal_extension"):
        depth += 1
        source_name = header_value(current.header, "terminal_record")
        if not source_name or source_name in seen:
            break
        source = records.get(source_name)
        if source is None:
            break
        seen.add(source_name)
        current = source
    return depth


def header_flag(header: str, key: str) -> bool:
    return header_value(header, key) == "true"


def header_value(header: str, key: str) -> str:
    prefix = f"{key}="
    for part in header.split()[1:]:
        if part.startswith(prefix):
            return part[len(prefix) :]
    return ""


def unique_join(values) -> str:
    return ";".join(sorted({value for value in values if value}))


def read_fasta_by_name(path: Path) -> dict[str, FastaRecord]:
    return {record.name: record for record in read_fasta(path)}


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


def read_fastx(path: Path) -> list[str]:
    with open_text_maybe_gzip(path) as handle:
        first = handle.readline()
        if not first:
            return []
        handle.seek(0)
        if first.startswith("@"):
            return read_fastq_sequences(handle)
        return read_fasta_sequences(handle)


def open_text_maybe_gzip(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def read_fastq_sequences(handle) -> list[str]:
    reads: list[str] = []
    while True:
        name = handle.readline()
        if not name:
            return reads
        seq = handle.readline().strip().upper()
        plus = handle.readline()
        qual = handle.readline()
        if not seq or not plus or not qual:
            raise ValueError("truncated FASTQ record")
        reads.append(seq)


def read_fasta_sequences(handle) -> list[str]:
    records: list[str] = []
    parts: list[str] = []
    for raw in handle:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if parts:
                records.append("".join(parts).upper())
                parts.clear()
        else:
            parts.append(line)
    if parts:
        records.append("".join(parts).upper())
    return records


def reverse_complement(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1].upper()


def orient_sequence(seq: str, orientation: str) -> str | None:
    orientation = orientation or "+"
    if orientation == "+":
        return seq.upper()
    if orientation == "-":
        return reverse_complement(seq.upper())
    return None


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fields,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in fields})


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


def parse_float(raw: str) -> float:
    try:
        return float(raw)
    except ValueError:
        return 0.0


if __name__ == "__main__":
    raise SystemExit(main())
