#!/usr/bin/env python3
"""Replay guarded support-rejected read-terminal candidates onto a FASTA."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from extend_terminal_reads import (
    ExtendConfig,
    build_terminal_indexes,
    count_raw_kmers,
    extend_records,
    read_sequences,
    reverse_complement,
)


DEFAULT_NOVELTY_STATUSES = {"local_pass", "source_local_pass", "global_pass"}
OPEN_TERMINAL_NOVELTY_STATUSES = DEFAULT_NOVELTY_STATUSES | {"not_required"}
CANDIDATE_FILTER_KEY_FIELDS = [
    "record_path",
    "component_id",
    "side",
    "status",
    "compatible_support",
    "trimmed_extension_bases",
    "extension_bases",
]
SUMMARY_FIELDS = [
    "surface_profile",
    "input_records",
    "candidate_rows",
    "eligible_rows",
    "selected_rows",
    "applied_rows",
    "patched_records",
    "prefix_patches",
    "suffix_patches",
    "prefix_added_bases",
    "suffix_added_bases",
    "added_bases",
    "resolve_record_idx_by_path",
    "copy_source_extension_rows",
    "copy_contained_source_rows",
    "min_trimmed_extension_bases",
    "max_trimmed_extension_bases",
    "min_source_bridge_support_sum",
    "min_source_mean_cov",
    "max_component_introduced_novel_kmers",
    "min_candidate_contains_same_component_records",
    "min_candidate_contained_by_same_component_records",
    "min_candidate_max_same_component_shared_fraction",
    "min_candidate_terminal_same_component_shared_fraction",
    "allow_primary_shorter_sequence_added_bases",
    "allow_shorter_sequence_added_bases",
    "same_component_rescue_min_candidate_max_same_component_shared_fraction",
    "same_component_rescue_min_candidate_terminal_same_component_shared_fraction",
    "same_component_rescue_min_source_mean_cov",
    "same_component_rescue_max_component_introduced_novel_kmers",
    "same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum",
    "same_component_rescue_max_trimmed_extension_bases",
    "same_component_rescue_required_candidate_max_same_component_shared_path_relations",
    "same_component_rescue_required_candidate_terminal_same_component_shared_path_relations",
    "pre_side_filter_selected_rows",
    "selection_min_sides_per_record",
    "selection_side_filtered_rows",
    "selection_side_filtered_records",
    "boundary_container_records_sum",
    "eligible_same_component_rescue_rows",
    "selected_same_component_rescue_rows",
    "selected_shorter_sequence_added_bases_rows",
    "selected_trimmed_minus_added_bases_sum",
    "selected_candidate_contains_same_component_records_sum",
    "selected_candidate_contained_by_same_component_records_sum",
    "selected_candidate_max_same_component_shared_rows",
    "selected_candidate_terminal_same_component_shared_rows",
    "selected_candidate_max_same_component_shared_fraction_max",
    "selected_candidate_terminal_same_component_shared_fraction_max",
    "selected_path_anchor_append_rows",
    "selected_path_anchor_append_bases",
    "selected_source_extension_copy_rows",
    "selected_source_extension_copy_bases",
    "selected_source_extension_copy_added_bases",
    "selected_contained_source_copy_rows",
    "selected_contained_source_copy_bases",
    "selected_contained_source_copy_terminal_read_extend_rows",
    "selected_contained_source_copy_terminal_read_extend_bases",
    "selected_contained_source_copy_terminal_read_extend_prefix_bases",
    "selected_contained_source_copy_terminal_read_extend_suffix_bases",
    "selected_contained_source_copy_terminal_read_extend_k",
    "selected_contained_source_copy_terminal_read_extend_min_anchor",
    "selected_contained_source_copy_terminal_read_extend_max_overlap",
    "selected_contained_source_copy_terminal_read_extend_min_support",
    "selected_contained_source_copy_terminal_read_extend_min_raw_kmer_count",
    "selected_contained_source_copy_terminal_read_extend_max_add_per_side",
    "selected_contained_source_copy_terminal_read_extend_direction",
    "selected_contained_source_copy_terminal_read_extend_include_revcomp",
    "selected_contained_source_copy_terminal_read_extend_read_records",
    "selected_path_resolved_rows",
    "selected_path_resolved_changed_rows",
    "selected_path_unresolved_rows",
    "selected_path_ambiguous_rows",
    "rejected_rows",
    "rejected_status",
    "rejected_boundary_source",
    "rejected_boundary_records",
    "rejected_boundary_exact",
    "rejected_boundary_same_component",
    "rejected_novelty_status",
    "rejected_side",
    "rejected_extension_bases",
    "rejected_support",
    "rejected_source_bridge_support",
    "rejected_source_mean_cov",
    "rejected_component_novel_kmers",
    "rejected_candidate_contains_same_component",
    "rejected_candidate_contained_by_same_component",
    "rejected_candidate_max_same_component_shared",
    "rejected_candidate_terminal_same_component_shared",
    "rejected_candidate_max_same_component_shared_path_relation",
    "rejected_candidate_terminal_same_component_shared_path_relation",
    "rejected_record_idx",
    "rejected_sequence_relation",
    "rejected_sequence_added_bases",
    "rejected_candidate_id",
    "rejected_candidate_filter",
]

REJECTED_FIELDS = [
    "reject_reason",
    "candidate_id",
    "record_idx",
    "original_record_idx",
    "source_resolution",
    "record_path",
    "component_id",
    "side",
    "status",
    "novelty_status",
    "compatible_support",
    "trimmed_extension_bases",
    "extension_bases",
    "candidate_sequence_bases",
    "candidate_sequence_relation",
    "candidate_sequence_added_bases",
    "candidate_max_same_component_shared_fraction",
    "candidate_terminal_same_component_shared_fraction",
    "candidate_max_same_component_shared_path_relation",
    "candidate_terminal_same_component_shared_path_relation",
    "source_mean_cov",
    "source_bridge_support_sum",
    "component_introduced_novel_kmers",
    "truth_status",
    "truth_class",
    "truth_best_truth_kmer_transcript",
    "truth_best_truth_kmer_coverage",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str


@dataclass(frozen=True)
class ReplayCandidate:
    row: dict[str, str]
    record_idx: int
    side: str
    added: str
    selection_class: str = "primary"
    sequence_mode: str = "extend_source"
    candidate_sequence_relation: str = ""
    original_record_idx: int = -1
    source_resolution: str = "record_idx"

    @property
    def added_bases(self) -> int:
        return len(self.added)

    @property
    def boundary_records(self) -> int:
        return parse_int(self.row.get("boundary_container_records", "0"))

    @property
    def candidate_id(self) -> str:
        return self.row.get("candidate_id", "")

    @property
    def trimmed_extension_bases(self) -> int:
        return parse_int(self.row.get("trimmed_extension_bases", "0"))

    @property
    def trimmed_minus_added_bases(self) -> int:
        return max(0, self.trimmed_extension_bases - self.added_bases)


@dataclass(frozen=True)
class RecordPathIndex:
    exact: dict[str, int]
    exact_ambiguous: set[str]
    normalized: dict[str, int]
    normalized_ambiguous: set[str]


@dataclass(frozen=True)
class SourceResolution:
    record_idx: int
    original_record_idx: int
    source_resolution: str


@dataclass(frozen=True)
class TerminalReadExtendContext:
    prefix_index: dict[str, list[str]]
    suffix_index: dict[str, list[str]]
    raw_kmer_counts: Counter[str]
    read_records: int
    k: int
    min_anchor: int
    max_overlap: int
    min_support: int
    min_raw_kmer_count: int
    max_add_per_side: int
    direction: str
    include_revcomp: bool


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Apply only guarded support_rejected read-terminal candidate rows to "
            "a component FASTA. The script is a calibration replay; it does not "
            "relax MinTx's native apply-time support threshold."
        )
    )
    parser.add_argument("records_tsv", help="annotated read-terminal records TSV")
    parser.add_argument("--component-fasta", required=True, help="input FASTA")
    parser.add_argument("--out", required=True, help="patched FASTA output")
    parser.add_argument("--summary-out", required=True, help="summary TSV output")
    parser.add_argument(
        "--selected-out",
        help="optional TSV of selected replay rows plus added bases",
    )
    parser.add_argument(
        "--rejected-out",
        help="optional TSV of rejected replay rows plus rejection reasons",
    )
    parser.add_argument(
        "--applied-out",
        help=(
            "optional applied-like TSV with one final patched row per record; "
            "intended as a mate-union/bridge-stitch handoff"
        ),
    )
    parser.add_argument(
        "--status",
        action="append",
        default=[],
        help="eligible candidate status; defaults to support_rejected",
    )
    parser.add_argument(
        "--surface-profile",
        default="default",
        help=(
            "truth-free replay profile. Use open_terminal to audit the Cycle 100 "
            "read-terminal surface: support_rejected rows with not_required "
            "novelty and no boundary-container requirement, or "
            "open_terminal_max5 for the Cycle 101 safe short-tail band, or "
            "open_terminal_bridge12_max30 for the Cycle 104 strong-bridge "
            "primary-shorter tail band. "
            "Defaults to the older guarded boundary-container replay profile."
        ),
    )
    parser.add_argument(
        "--novelty-status",
        action="append",
        default=[],
        help=(
            "eligible novelty_status; may be repeated or comma-separated. "
            "Defaults to local_pass,source_local_pass,global_pass"
        ),
    )
    parser.add_argument(
        "--side",
        action="append",
        default=[],
        help="eligible side; may be repeated or comma-separated. Defaults to both",
    )
    parser.add_argument(
        "--candidate-id",
        action="append",
        default=[],
        help=(
            "eligible candidate_id; may be repeated or comma-separated. "
            "Defaults to all candidate IDs"
        ),
    )
    parser.add_argument(
        "--candidate-filter-tsv",
        help=(
            "optional TSV of replay candidates used as a stable allow-list. "
            "Rows are matched by record_path, component_id, side, status, "
            "compatible_support, trimmed_extension_bases, and extension_bases "
            "when those columns are present and non-empty"
        ),
    )
    parser.add_argument(
        "--min-trimmed-extension-bases",
        type=int,
        default=1,
        help="minimum trimmed_extension_bases required for replay",
    )
    parser.add_argument(
        "--max-trimmed-extension-bases",
        type=int,
        default=0,
        help=(
            "maximum trimmed_extension_bases allowed for replay; zero disables "
            "this ceiling"
        ),
    )
    parser.add_argument(
        "--min-boundary-container-records",
        type=int,
        default=1,
        help="minimum exact boundary-container records required",
    )
    parser.add_argument(
        "--min-compatible-support",
        type=int,
        default=1,
        help="minimum compatible_support required",
    )
    parser.add_argument(
        "--max-compatible-support",
        type=int,
        default=1,
        help="maximum compatible_support allowed; zero disables this ceiling",
    )
    parser.add_argument(
        "--min-source-bridge-support-sum",
        type=int,
        default=0,
        help=(
            "minimum source_bridge_support_sum required for a replay row; "
            "zero keeps rows without source bridge evidence"
        ),
    )
    parser.add_argument(
        "--min-source-mean-cov",
        type=float,
        default=0.0,
        help=(
            "minimum source_mean_cov required for a replay row; zero keeps "
            "rows without source coverage evidence"
        ),
    )
    parser.add_argument(
        "--max-component-introduced-novel-kmers",
        type=int,
        default=0,
        help=(
            "maximum component_introduced_novel_kmers allowed for a replay "
            "row; zero disables this ceiling"
        ),
    )
    parser.add_argument(
        "--min-candidate-contains-same-component-records",
        type=int,
        default=0,
        help=(
            "minimum candidate_contains_same_component_records required; "
            "zero disables this source-context guard"
        ),
    )
    parser.add_argument(
        "--min-candidate-contained-by-same-component-records",
        type=int,
        default=0,
        help=(
            "minimum candidate_contained_by_same_component_records required; "
            "zero disables this source-context guard"
        ),
    )
    parser.add_argument(
        "--min-candidate-max-same-component-shared-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum candidate_max_same_component_shared_fraction required; "
            "zero disables this source-context guard"
        ),
    )
    parser.add_argument(
        "--min-candidate-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum candidate_terminal_same_component_shared_fraction required; "
            "zero disables this source-context guard"
        ),
    )
    parser.add_argument(
        "--allow-primary-shorter-sequence-added-bases",
        action="store_true",
        help=(
            "allow primary rows to add fewer bases than trimmed_extension_bases "
            "when candidate_sequence is a concrete prefix/suffix extension; "
            "intended for bridge-gated open-terminal calibration"
        ),
    )
    parser.add_argument(
        "--allow-shorter-sequence-added-bases",
        action="store_true",
        help=(
            "allow same-component rescue rows to add fewer bases than "
            "trimmed_extension_bases when candidate_sequence still has a concrete "
            "prefix/suffix relation; primary rows keep exact-length matching"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-min-candidate-max-same-component-shared-fraction",
        type=float,
        default=0.0,
        help=(
            "enable a secondary rescue gate for candidates with at least this "
            "candidate_max_same_component_shared_fraction; zero disables rescue"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
        type=float,
        default=0.0,
        help=(
            "minimum candidate_terminal_same_component_shared_fraction for the "
            "secondary same-component rescue gate"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-min-source-mean-cov",
        type=float,
        default=0.0,
        help="minimum source_mean_cov for secondary same-component rescue rows",
    )
    parser.add_argument(
        "--same-component-rescue-max-component-introduced-novel-kmers",
        type=int,
        default=0,
        help=(
            "maximum component_introduced_novel_kmers for secondary same-component "
            "rescue rows; zero disables this ceiling"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum",
        type=int,
        default=0,
        help=(
            "allow secondary same-component rescue rows above the component-novel "
            "ceiling only when source_bridge_support_sum is at least this value; "
            "zero disables this bypass"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-max-trimmed-extension-bases",
        type=int,
        default=0,
        help=(
            "maximum trimmed_extension_bases for secondary same-component rescue "
            "rows; zero disables this ceiling"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-require-candidate-max-same-component-shared-path-relation",
        action="append",
        default=[],
        help=(
            "allowed candidate_max_same_component_shared_path_relation values "
            "for secondary same-component rescue rows; may be repeated or "
            "comma-separated"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
        action="append",
        default=[],
        help=(
            "allowed candidate_terminal_same_component_shared_path_relation "
            "values for secondary same-component rescue rows; may be repeated "
            "or comma-separated"
        ),
    )
    parser.add_argument(
        "--same-component-rescue-append-no-source-subsequence",
        action="store_true",
        help=(
            "allow secondary same-component rescue rows whose candidate_sequence "
            "does not contain the source sequence to be emitted as extra path-anchor "
            "records instead of modifying the source record"
        ),
    )
    parser.add_argument(
        "--resolve-record-idx-by-path",
        action="store_true",
        help=(
            "resolve each replay source from record_path against the FASTA path= "
            "header before falling back to record_idx; useful after stitch/reorder "
            "post-processing has made candidate record_idx stale"
        ),
    )
    parser.add_argument(
        "--copy-source-extension-rows",
        action="store_true",
        help=(
            "emit selected prefix/suffix source-extension rows as additional "
            "candidate records instead of modifying their source record; this "
            "preserves shared isoform fragments while testing the extended copy"
        ),
    )
    parser.add_argument(
        "--copy-contained-source-rows",
        action="store_true",
        help=(
            "when a support-rejected candidate is contained by its resolved source "
            "path, emit that source path as an additional record instead of "
            "rejecting the row for lacking a direct prefix/suffix addition"
        ),
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend",
        action="store_true",
        help=(
            "after emitting contained source copies, extend those copies with "
            "exact terminal read-overlap evidence"
        ),
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-left",
        action="append",
        default=[],
        help="left/single-end FASTQ/FASTA input for contained-source copy extension",
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-right",
        action="append",
        default=[],
        help="right FASTQ/FASTA input for contained-source copy extension",
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-revcomp-left",
        action="store_true",
        help="reverse-complement left reads before contained-source copy extension",
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-revcomp-right",
        action="store_true",
        help="reverse-complement right reads before contained-source copy extension",
    )
    parser.add_argument("--copy-contained-source-terminal-read-extend-k", type=int, default=25)
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-min-anchor",
        type=int,
        default=35,
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-max-overlap",
        type=int,
        default=140,
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-min-support",
        type=int,
        default=1,
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-min-raw-kmer-count",
        type=int,
        default=2,
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-max-add-per-side",
        type=int,
        default=120,
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-direction",
        choices=["source-side", "both"],
        default="source-side",
        help=(
            "extend only the candidate side, or both termini of the copied "
            "contained source"
        ),
    )
    parser.add_argument(
        "--copy-contained-source-terminal-read-extend-include-revcomp",
        action="store_true",
        help=(
            "add reverse-complemented copies of terminal extension reads to the "
            "read-overlap index"
        ),
    )
    parser.add_argument(
        "--allow-non-boundary-source",
        action="store_true",
        help="do not require boundary_container_source=true",
    )
    parser.add_argument(
        "--allow-non-exact-boundary",
        action="store_true",
        help="do not require every joined boundary container to be exact",
    )
    parser.add_argument(
        "--allow-cross-component-boundary",
        action="store_true",
        help="do not require every joined boundary container to be same-component",
    )
    parser.add_argument(
        "--min-selected-sides-per-record",
        type=int,
        default=1,
        help=(
            "after picking the best candidate per record side, keep only records "
            "with at least this many selected sides; use 2 to require paired "
            "prefix/suffix replay evidence"
        ),
    )
    args = parser.parse_args()
    apply_surface_profile(args)
    terminal_read_extend = build_terminal_read_extend_context(args)

    records = read_fasta(Path(args.component_fasta))
    record_path_index = build_record_path_index(records)
    candidate_rows = read_tsv(Path(args.records_tsv))
    statuses = parse_csv_options(args.status) or {"support_rejected"}
    novelty_statuses = parse_csv_options(args.novelty_status) or DEFAULT_NOVELTY_STATUSES
    sides = parse_csv_options(args.side) or {"prefix", "suffix"}
    candidate_ids = parse_csv_options(args.candidate_id)
    candidate_filter = (
        read_candidate_filter(Path(args.candidate_filter_tsv))
        if args.candidate_filter_tsv
        else None
    )

    eligible: list[ReplayCandidate] = []
    rejected = Counter()
    rejected_rows: list[tuple[dict[str, str], str]] = []
    for row in candidate_rows:
        if candidate_ids and row.get("candidate_id", "") not in candidate_ids:
            rejected["candidate_id"] += 1
            rejected_rows.append((row, "candidate_id"))
            continue
        if candidate_filter is not None and not candidate_filter_matches(row, candidate_filter):
            rejected["candidate_filter"] += 1
            rejected_rows.append((row, "candidate_filter"))
            continue
        candidate, reason = candidate_from_row(
            row,
            records,
            record_path_index,
            args,
            statuses,
            novelty_statuses,
            sides,
        )
        if candidate is None:
            rejected[reason] += 1
            rejected_rows.append((row, reason))
        else:
            eligible.append(candidate)

    selected_before_side_filter = select_candidates(eligible)
    selected = filter_selected_by_record_sides(
        selected_before_side_filter,
        args.min_selected_sides_per_record,
    )
    patched_records = apply_candidates(records, selected, terminal_read_extend)
    write_fasta(Path(args.out), patched_records)
    if args.selected_out:
        write_selected(
            Path(args.selected_out),
            selected,
            records,
            terminal_read_extend,
        )
    if args.rejected_out:
        write_rejected(
            Path(args.rejected_out),
            rejected_rows,
            records,
            record_path_index,
            args.resolve_record_idx_by_path,
        )
    if args.applied_out:
        write_applied(Path(args.applied_out), records, selected)
    write_summary(
        Path(args.summary_out),
        records,
        candidate_rows,
        eligible,
        selected_before_side_filter,
        selected,
        rejected,
        args.min_trimmed_extension_bases,
        args.max_trimmed_extension_bases,
        args.min_source_bridge_support_sum,
        args.min_source_mean_cov,
        args.max_component_introduced_novel_kmers,
        args.min_candidate_contains_same_component_records,
        args.min_candidate_contained_by_same_component_records,
        args.min_candidate_max_same_component_shared_fraction,
        args.min_candidate_terminal_same_component_shared_fraction,
        args.allow_primary_shorter_sequence_added_bases,
        args.allow_shorter_sequence_added_bases,
        args.same_component_rescue_min_candidate_max_same_component_shared_fraction,
        args.same_component_rescue_min_candidate_terminal_same_component_shared_fraction,
        args.same_component_rescue_min_source_mean_cov,
        args.same_component_rescue_max_component_introduced_novel_kmers,
        args.same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum,
        args.same_component_rescue_max_trimmed_extension_bases,
        args.same_component_rescue_require_candidate_max_same_component_shared_path_relation,
        args.same_component_rescue_require_candidate_terminal_same_component_shared_path_relation,
        args.resolve_record_idx_by_path,
        args.copy_source_extension_rows,
        args.copy_contained_source_rows,
        terminal_read_extend,
        args.min_selected_sides_per_record,
        args.surface_profile,
    )
    return 0


def parse_csv_options(values: list[str]) -> set[str]:
    return {
        item.strip()
        for value in values
        for item in value.split(",")
        if item.strip()
    }


def read_candidate_filter(path: Path) -> set[tuple[tuple[str, str], ...]]:
    return {
        key
        for key in (candidate_filter_key(row) for row in read_tsv(path))
        if key
    }


def candidate_filter_matches(
    row: dict[str, str],
    filters: set[tuple[tuple[str, str], ...]],
) -> bool:
    row_key = dict(candidate_filter_key(row))
    for candidate_filter in filters:
        if all(row_key.get(field, "") == value for field, value in candidate_filter):
            return True
    return False


def candidate_filter_key(row: dict[str, str]) -> tuple[tuple[str, str], ...]:
    return tuple(
        (field, normalize_filter_value(field, row.get(field, "")))
        for field in CANDIDATE_FILTER_KEY_FIELDS
        if row.get(field, "") != ""
    )


def normalize_filter_value(field: str, value: str) -> str:
    value = str(value).strip()
    if field in {
        "compatible_support",
        "trimmed_extension_bases",
        "extension_bases",
    }:
        return str(parse_int(value))
    return value


def format_csv_options(values: list[str]) -> str:
    return ",".join(sorted(parse_csv_options(values)))


def apply_surface_profile(args: argparse.Namespace) -> None:
    profile = args.surface_profile.strip().replace("-", "_")
    args.surface_profile = profile
    if profile == "default":
        return
    if profile not in {
        "open_terminal",
        "open_terminal_max5",
        "open_terminal_bridge12_max30",
    }:
        raise SystemExit(f"unknown --surface-profile: {args.surface_profile}")
    if not args.status:
        args.status = ["support_rejected"]
    if not args.novelty_status:
        args.novelty_status = sorted(OPEN_TERMINAL_NOVELTY_STATUSES)
    if profile == "open_terminal_max5":
        args.max_trimmed_extension_bases = 5
    if profile == "open_terminal_bridge12_max30":
        args.max_trimmed_extension_bases = 30
        args.min_source_bridge_support_sum = max(args.min_source_bridge_support_sum, 12)
        args.allow_primary_shorter_sequence_added_bases = True
    args.min_boundary_container_records = 0
    args.allow_non_boundary_source = True
    args.allow_non_exact_boundary = True
    args.allow_cross_component_boundary = True


def build_terminal_read_extend_context(
    args: argparse.Namespace,
) -> TerminalReadExtendContext | None:
    if not args.copy_contained_source_terminal_read_extend:
        return None
    left_paths = [Path(path) for path in args.copy_contained_source_terminal_read_extend_left]
    right_paths = [Path(path) for path in args.copy_contained_source_terminal_read_extend_right]
    if not left_paths and not right_paths:
        raise SystemExit(
            "--copy-contained-source-terminal-read-extend requires at least one "
            "--copy-contained-source-terminal-read-extend-left/right input"
        )
    k = args.copy_contained_source_terminal_read_extend_k
    min_anchor = args.copy_contained_source_terminal_read_extend_min_anchor
    max_overlap = args.copy_contained_source_terminal_read_extend_max_overlap
    min_support = args.copy_contained_source_terminal_read_extend_min_support
    min_raw_kmer_count = (
        args.copy_contained_source_terminal_read_extend_min_raw_kmer_count
    )
    max_add_per_side = args.copy_contained_source_terminal_read_extend_max_add_per_side
    if k <= 0:
        raise SystemExit("--copy-contained-source-terminal-read-extend-k must be positive")
    if min_anchor < k:
        raise SystemExit(
            "--copy-contained-source-terminal-read-extend-min-anchor must be at least k"
        )
    if max_overlap < min_anchor:
        raise SystemExit(
            "--copy-contained-source-terminal-read-extend-max-overlap must be at least min-anchor"
        )
    if min_support <= 0:
        raise SystemExit(
            "--copy-contained-source-terminal-read-extend-min-support must be positive"
        )
    if min_raw_kmer_count <= 0:
        raise SystemExit(
            "--copy-contained-source-terminal-read-extend-min-raw-kmer-count must be positive"
        )
    if max_add_per_side <= 0:
        raise SystemExit(
            "--copy-contained-source-terminal-read-extend-max-add-per-side must be positive"
        )
    reads: list[str] = []
    for path in left_paths:
        reads.extend(
            read_sequences(
                path,
                revcomp=args.copy_contained_source_terminal_read_extend_revcomp_left,
            )
        )
    for path in right_paths:
        reads.extend(
            read_sequences(
                path,
                revcomp=args.copy_contained_source_terminal_read_extend_revcomp_right,
            )
        )
    reads = [seq for seq in reads if "N" not in seq]
    if args.copy_contained_source_terminal_read_extend_include_revcomp:
        reads = reads + [reverse_complement(seq) for seq in reads]
    prefix_index, suffix_index = build_terminal_indexes(
        reads,
        min_anchor,
        max_overlap,
        use_prefix=True,
        use_suffix=True,
    )
    return TerminalReadExtendContext(
        prefix_index=prefix_index,
        suffix_index=suffix_index,
        raw_kmer_counts=count_raw_kmers(reads, k),
        read_records=len(reads),
        k=k,
        min_anchor=min_anchor,
        max_overlap=max_overlap,
        min_support=min_support,
        min_raw_kmer_count=min_raw_kmer_count,
        max_add_per_side=max_add_per_side,
        direction=args.copy_contained_source_terminal_read_extend_direction,
        include_revcomp=args.copy_contained_source_terminal_read_extend_include_revcomp,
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


def build_record_path_index(records: list[FastaRecord]) -> RecordPathIndex:
    exact_positions: dict[str, list[int]] = defaultdict(list)
    normalized_positions: dict[str, list[int]] = defaultdict(list)
    for idx, record in enumerate(records):
        record_path = record_path_from_header(record.header)
        if not record_path:
            continue
        exact_positions[record_path].append(idx)
        normalized = normalize_record_path(record_path)
        if normalized:
            normalized_positions[normalized].append(idx)
    return RecordPathIndex(
        exact={
            record_path: positions[0]
            for record_path, positions in exact_positions.items()
            if len(positions) == 1
        },
        exact_ambiguous={
            record_path
            for record_path, positions in exact_positions.items()
            if len(positions) > 1
        },
        normalized={
            record_path: positions[0]
            for record_path, positions in normalized_positions.items()
            if len(positions) == 1
        },
        normalized_ambiguous={
            record_path
            for record_path, positions in normalized_positions.items()
            if len(positions) > 1
        },
    )


def record_path_from_header(header: str) -> str:
    match = re.search(r"(?:^|\s)path=([^\s]+)", header)
    return match.group(1) if match else ""


def normalize_record_path(record_path: str) -> str:
    return record_path.strip().split("|", 1)[0]


def resolve_source_record(
    row: dict[str, str],
    record_path_index: RecordPathIndex,
    resolve_by_path: bool,
) -> SourceResolution:
    original_record_idx = parse_int(row.get("record_idx", "-1"))
    if resolve_by_path:
        row_path = row.get("record_path", "").strip()
        if row_path:
            if row_path in record_path_index.exact_ambiguous:
                return SourceResolution(
                    original_record_idx,
                    original_record_idx,
                    "path_ambiguous",
                )
            if row_path in record_path_index.exact:
                return SourceResolution(
                    record_path_index.exact[row_path],
                    original_record_idx,
                    "path_exact",
                )
            normalized = normalize_record_path(row_path)
            if normalized in record_path_index.normalized_ambiguous:
                return SourceResolution(
                    original_record_idx,
                    original_record_idx,
                    "path_ambiguous",
                )
            if normalized in record_path_index.normalized:
                return SourceResolution(
                    record_path_index.normalized[normalized],
                    original_record_idx,
                    "path_normalized",
                )
            return SourceResolution(
                original_record_idx,
                original_record_idx,
                "path_unresolved",
            )
    return SourceResolution(original_record_idx, original_record_idx, "record_idx")


def candidate_from_row(
    row: dict[str, str],
    records: list[FastaRecord],
    record_path_index: RecordPathIndex,
    args: argparse.Namespace,
    statuses: set[str],
    novelty_statuses: set[str],
    sides: set[str],
) -> tuple[ReplayCandidate | None, str]:
    if row.get("status", "") not in statuses:
        return None, "status"
    if not args.allow_non_boundary_source and not parse_bool(
        row.get("boundary_container_source", "")
    ):
        return None, "boundary_source"
    boundary_records = parse_int(row.get("boundary_container_records", "0"))
    if boundary_records < args.min_boundary_container_records:
        return None, "boundary_records"
    if not args.allow_non_exact_boundary and parse_int(
        row.get("boundary_container_exact_records", "0")
    ) < boundary_records:
        return None, "boundary_exact"
    if not args.allow_cross_component_boundary and parse_int(
        row.get("boundary_container_same_component_records", "0")
    ) < boundary_records:
        return None, "boundary_same_component"
    if row.get("novelty_status", "") not in novelty_statuses:
        return None, "novelty_status"
    side = row.get("side", "")
    if side not in sides:
        return None, "side"
    trimmed_extension_bases = parse_int(row.get("trimmed_extension_bases", "0"))
    if trimmed_extension_bases < args.min_trimmed_extension_bases:
        return None, "extension_bases"
    support = parse_int(row.get("compatible_support", "0"))
    if support < args.min_compatible_support:
        return None, "support"
    if args.max_compatible_support > 0 and support > args.max_compatible_support:
        return None, "support"
    if (
        parse_int(row.get("source_bridge_support_sum", "0"))
        < args.min_source_bridge_support_sum
    ):
        return None, "source_bridge_support"
    primary_reason = primary_filter_reason(row, args)
    selection_class = "primary"
    if primary_reason:
        rescue_reason = same_component_rescue_filter_reason(row, args)
        if rescue_reason:
            if (
                args.same_component_rescue_min_candidate_max_same_component_shared_fraction
                > 0.0
            ):
                return None, rescue_reason
            return None, primary_reason
        selection_class = "same_component_rescue"
    source_resolution = resolve_source_record(
        row,
        record_path_index,
        args.resolve_record_idx_by_path,
    )
    record_idx = source_resolution.record_idx
    if record_idx < 0 or record_idx >= len(records):
        return None, "record_idx"
    candidate_sequence = row.get("candidate_sequence", "").upper()
    source = records[record_idx].seq.upper()
    if side == "prefix" and candidate_sequence.endswith(source):
        added = candidate_sequence[: -len(source)] if source else candidate_sequence
        relation = "prefix_added"
    elif side == "suffix" and candidate_sequence.startswith(source):
        added = candidate_sequence[len(source) :]
        relation = "suffix_added"
    else:
        relation, _relation_added_bases = candidate_sequence_relation(
            row,
            records,
            record_idx,
        )
        if (
            args.copy_contained_source_rows
            and relation == "candidate_contained_by_source"
            and source
        ):
            return (
                ReplayCandidate(
                    row=row,
                    record_idx=record_idx,
                    side=side,
                    added=source,
                    selection_class="contained_source_copy",
                    sequence_mode="copy_contained_source",
                    candidate_sequence_relation=relation,
                    original_record_idx=source_resolution.original_record_idx,
                    source_resolution=source_resolution.source_resolution,
                ),
                "",
            )
        if (
            selection_class == "same_component_rescue"
            and args.same_component_rescue_append_no_source_subsequence
            and relation == "no_source_subsequence"
            and candidate_sequence
        ):
            return (
                ReplayCandidate(
                    row=row,
                    record_idx=record_idx,
                    side=side,
                    added=candidate_sequence,
                    selection_class="same_component_path_anchor_append",
                    sequence_mode="append_candidate",
                    candidate_sequence_relation=relation,
                    original_record_idx=source_resolution.original_record_idx,
                    source_resolution=source_resolution.source_resolution,
                ),
                "",
            )
        return None, "sequence_relation"
    if len(added) <= 0:
        return None, "sequence_added_bases"
    allow_shorter_added = args.allow_primary_shorter_sequence_added_bases or (
        args.allow_shorter_sequence_added_bases
        and selection_class == "same_component_rescue"
    )
    if allow_shorter_added:
        if len(added) > trimmed_extension_bases:
            return None, "sequence_added_bases"
    elif len(added) != trimmed_extension_bases:
        return None, "sequence_added_bases"
    sequence_mode = "copy_source_extension" if args.copy_source_extension_rows else "extend_source"
    return (
        ReplayCandidate(
            row=row,
            record_idx=record_idx,
            side=side,
            added=added,
            selection_class=selection_class,
            sequence_mode=sequence_mode,
            candidate_sequence_relation=relation,
            original_record_idx=source_resolution.original_record_idx,
            source_resolution=source_resolution.source_resolution,
        ),
        "",
    )


def primary_filter_reason(row: dict[str, str], args: argparse.Namespace) -> str:
    trimmed_extension_bases = parse_int(row.get("trimmed_extension_bases", "0"))
    if (
        args.max_trimmed_extension_bases > 0
        and trimmed_extension_bases > args.max_trimmed_extension_bases
    ):
        return "extension_bases"
    if parse_float(row.get("source_mean_cov", "0")) < args.min_source_mean_cov:
        return "source_mean_cov"
    if (
        args.max_component_introduced_novel_kmers > 0
        and parse_int(row.get("component_introduced_novel_kmers", "0"))
        > args.max_component_introduced_novel_kmers
    ):
        return "component_novel_kmers"
    if (
        parse_int(row.get("candidate_contains_same_component_records", "0"))
        < args.min_candidate_contains_same_component_records
    ):
        return "candidate_contains_same_component"
    if (
        parse_int(row.get("candidate_contained_by_same_component_records", "0"))
        < args.min_candidate_contained_by_same_component_records
    ):
        return "candidate_contained_by_same_component"
    if (
        parse_float(row.get("candidate_max_same_component_shared_fraction", "0"))
        < args.min_candidate_max_same_component_shared_fraction
    ):
        return "candidate_max_same_component_shared"
    if (
        parse_float(row.get("candidate_terminal_same_component_shared_fraction", "0"))
        < args.min_candidate_terminal_same_component_shared_fraction
    ):
        return "candidate_terminal_same_component_shared"
    return ""


def same_component_rescue_filter_reason(
    row: dict[str, str], args: argparse.Namespace
) -> str:
    min_max_shared = (
        args.same_component_rescue_min_candidate_max_same_component_shared_fraction
    )
    if min_max_shared <= 0.0:
        return "candidate_max_same_component_shared"
    if (
        parse_float(row.get("candidate_max_same_component_shared_fraction", "0"))
        < min_max_shared
    ):
        return "candidate_max_same_component_shared"
    if (
        parse_float(row.get("candidate_terminal_same_component_shared_fraction", "0"))
        < args.same_component_rescue_min_candidate_terminal_same_component_shared_fraction
    ):
        return "candidate_terminal_same_component_shared"
    max_path_relations = parse_csv_options(
        args.same_component_rescue_require_candidate_max_same_component_shared_path_relation
    )
    if max_path_relations and (
        row.get("candidate_max_same_component_shared_path_relation", "")
        not in max_path_relations
    ):
        return "candidate_max_same_component_shared_path_relation"
    terminal_path_relations = parse_csv_options(
        args.same_component_rescue_require_candidate_terminal_same_component_shared_path_relation
    )
    if terminal_path_relations and (
        row.get("candidate_terminal_same_component_shared_path_relation", "")
        not in terminal_path_relations
    ):
        return "candidate_terminal_same_component_shared_path_relation"
    if (
        parse_float(row.get("source_mean_cov", "0"))
        < args.same_component_rescue_min_source_mean_cov
    ):
        return "source_mean_cov"
    if (
        args.same_component_rescue_max_component_introduced_novel_kmers > 0
        and parse_int(row.get("component_introduced_novel_kmers", "0"))
        > args.same_component_rescue_max_component_introduced_novel_kmers
        and not same_component_rescue_novel_kmer_bypass(row, args)
    ):
        return "component_novel_kmers"
    trimmed_extension_bases = parse_int(row.get("trimmed_extension_bases", "0"))
    if (
        args.same_component_rescue_max_trimmed_extension_bases > 0
        and trimmed_extension_bases
        > args.same_component_rescue_max_trimmed_extension_bases
    ):
        return "extension_bases"
    return ""


def same_component_rescue_novel_kmer_bypass(
    row: dict[str, str], args: argparse.Namespace
) -> bool:
    threshold = (
        args.same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum
    )
    return (
        threshold > 0
        and parse_int(row.get("source_bridge_support_sum", "0")) >= threshold
    )


def select_candidates(candidates: list[ReplayCandidate]) -> list[ReplayCandidate]:
    best: dict[tuple[int, str], ReplayCandidate] = {}
    for candidate in candidates:
        key = (
            candidate.record_idx,
            f"{candidate.side}:{candidate.sequence_mode}"
            if candidate.sequence_mode == "append_candidate"
            else candidate.side,
        )
        current = best.get(key)
        if current is None or candidate_rank(candidate) > candidate_rank(current):
            best[key] = candidate
    return sorted(best.values(), key=lambda item: (item.record_idx, item.side))


def filter_selected_by_record_sides(
    selected: list[ReplayCandidate],
    min_sides_per_record: int,
) -> list[ReplayCandidate]:
    if min_sides_per_record <= 1:
        return selected
    sides_by_record: dict[int, set[str]] = {}
    for candidate in selected:
        sides_by_record.setdefault(candidate.record_idx, set()).add(candidate.side)
    return [
        candidate
        for candidate in selected
        if len(sides_by_record.get(candidate.record_idx, set())) >= min_sides_per_record
    ]


def candidate_rank(candidate: ReplayCandidate) -> tuple[int, int, int, int, int, str]:
    row = candidate.row
    novelty_priority = {
        "source_local_pass": 3,
        "local_pass": 2,
        "global_pass": 1,
        "not_required": 1,
    }.get(row.get("novelty_status", ""), 0)
    return (
        0 if candidate.sequence_mode == "append_candidate" else 1,
        candidate.boundary_records,
        novelty_priority,
        candidate.added_bases,
        parse_int(row.get("overlap", "0")),
        candidate.candidate_id,
    )


def apply_candidates(
    records: list[FastaRecord],
    selected: list[ReplayCandidate],
    terminal_read_extend: TerminalReadExtendContext | None = None,
) -> list[FastaRecord]:
    by_record: dict[int, dict[str, ReplayCandidate]] = {}
    for candidate in selected:
        if candidate.sequence_mode != "extend_source":
            continue
        by_record.setdefault(candidate.record_idx, {})[candidate.side] = candidate

    out: list[FastaRecord] = []
    for idx, record in enumerate(records):
        sides = by_record.get(idx, {})
        prefix = sides.get("prefix")
        suffix = sides.get("suffix")
        seq = (
            (prefix.added if prefix else "")
            + record.seq
            + (suffix.added if suffix else "")
        )
        header = update_header(record.header, len(seq), prefix, suffix)
        out.append(FastaRecord(header, seq))
    for candidate in selected:
        if candidate.sequence_mode != "append_candidate":
            continue
        header = (
            f"path_anchor_append_{candidate.candidate_id} "
            f"len={candidate.added_bases} "
            f"source_record_idx={candidate.record_idx} "
            f"source_original_record_idx={candidate.original_record_idx} "
            f"source_resolution={candidate.source_resolution} "
            f"source_record_path={candidate.row.get('record_path', '')}"
        )
        out.append(FastaRecord(header, candidate.added))
    for candidate in selected:
        if candidate.sequence_mode not in {
            "copy_source_extension",
            "copy_contained_source",
        }:
            continue
        seq = source_extension_copy_sequence(candidate, records, terminal_read_extend)
        prefix = (
            "contained_source_copy"
            if candidate.sequence_mode == "copy_contained_source"
            else "source_extension_copy"
        )
        header = (
            f"{prefix}_{candidate.candidate_id} "
            f"len={len(seq)} "
            f"source_record_idx={candidate.record_idx} "
            f"source_original_record_idx={candidate.original_record_idx} "
            f"source_resolution={candidate.source_resolution} "
            f"source_record_path={candidate.row.get('record_path', '')} "
            f"relation={candidate.candidate_sequence_relation}"
        )
        out.append(FastaRecord(header, seq))
    return out


def source_extension_copy_sequence(
    candidate: ReplayCandidate,
    records: list[FastaRecord],
    terminal_read_extend: TerminalReadExtendContext | None = None,
) -> str:
    if candidate.sequence_mode == "copy_contained_source":
        source = records[candidate.record_idx].seq.upper()
        return terminal_read_extended_copy(
            source,
            candidate.side,
            terminal_read_extend,
        )[0]
    candidate_sequence = candidate.row.get("candidate_sequence", "").upper()
    if candidate_sequence:
        return candidate_sequence
    source = records[candidate.record_idx].seq.upper()
    if candidate.side == "prefix":
        return candidate.added + source
    return source + candidate.added


def terminal_read_extended_copy(
    sequence: str,
    side: str,
    terminal_read_extend: TerminalReadExtendContext | None,
) -> tuple[str, int, int]:
    if terminal_read_extend is None:
        return sequence, 0, 0
    if terminal_read_extend.direction == "both":
        direction = "both"
    else:
        direction = "suffix" if side == "suffix" else "prefix" if side == "prefix" else "both"
    extended, _stats = extend_records(
        [("copy", sequence)],
        terminal_read_extend.prefix_index,
        terminal_read_extend.suffix_index,
        terminal_read_extend.raw_kmer_counts,
        ExtendConfig(
            k=terminal_read_extend.k,
            min_anchor=terminal_read_extend.min_anchor,
            max_overlap=terminal_read_extend.max_overlap,
            min_support=terminal_read_extend.min_support,
            suffix_min_support=terminal_read_extend.min_support,
            min_raw_kmer_count=terminal_read_extend.min_raw_kmer_count,
            min_novel_kmer_fraction=0.0,
            max_iters=terminal_read_extend.max_add_per_side,
            max_add_per_side=terminal_read_extend.max_add_per_side,
            suffix_max_add_per_side=terminal_read_extend.max_add_per_side,
            direction=direction,
        ),
    )
    stats_prefix = parse_int(_stats.get("read_terminal_extend_prefix_added_bases", "0"))
    stats_suffix = parse_int(_stats.get("read_terminal_extend_suffix_added_bases", "0"))
    return extended[0][1], stats_prefix, stats_suffix


def patched_sequence(record: FastaRecord, sides: dict[str, ReplayCandidate]) -> str:
    prefix = sides.get("prefix")
    suffix = sides.get("suffix")
    return (
        (prefix.added if prefix else "")
        + record.seq
        + (suffix.added if suffix else "")
    )


def update_header(
    header: str,
    seq_len: int,
    prefix: ReplayCandidate | None,
    suffix: ReplayCandidate | None,
) -> str:
    if re.search(r"\blen=\d+", header):
        header = re.sub(r"\blen=\d+", f"len={seq_len}", header, count=1)
    else:
        header = f"{header} len={seq_len}"
    fields = []
    if prefix is not None:
        fields.append(f"support_rejected_replay_prefix={prefix.added_bases}")
        fields.append(f"support_rejected_replay_prefix_candidate={prefix.candidate_id}")
    if suffix is not None:
        fields.append(f"support_rejected_replay_suffix={suffix.added_bases}")
        fields.append(f"support_rejected_replay_suffix_candidate={suffix.candidate_id}")
    if fields:
        header = f"{header}|" + "|".join(fields)
    return header


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for idx in range(0, len(record.seq), 80):
                handle.write(record.seq[idx : idx + 80] + "\n")


def write_selected(
    path: Path,
    selected: list[ReplayCandidate],
    records: list[FastaRecord],
    terminal_read_extend: TerminalReadExtendContext | None = None,
) -> None:
    fields = [
        "candidate_id",
        "record_idx",
        "original_record_idx",
        "source_resolution",
        "record_path",
        "component_id",
        "side",
        "overlap",
        "compatible_support",
        "selection_class",
        "sequence_mode",
        "candidate_sequence_relation",
        "added_bases",
        "copy_sequence_bases",
        "copy_terminal_read_extend_bases",
        "copy_terminal_read_extend_prefix_bases",
        "copy_terminal_read_extend_suffix_bases",
        "trimmed_minus_added_bases",
        "trimmed_extension_bases",
        "boundary_container_records",
        "novelty_status",
        "status",
        "introduced_novel_kmer_fraction",
        "candidate_terminal_same_component_shared_fraction",
        "candidate_max_same_component_shared_fraction",
        "candidate_contains_same_component_records",
        "candidate_contained_by_same_component_records",
        "introduced_novel_kmers",
        "component_introduced_novel_kmers",
        "source_bridge_support_sum",
        "source_min_bridge_support",
        "source_mean_cov",
        "extension_sequence",
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for candidate in selected:
            row = candidate.row
            copy_sequence_bases = ""
            copy_terminal_read_extend_bases = ""
            copy_terminal_read_extend_prefix_bases = ""
            copy_terminal_read_extend_suffix_bases = ""
            if candidate.sequence_mode in {
                "copy_source_extension",
                "copy_contained_source",
            }:
                copy_sequence = source_extension_copy_sequence(
                    candidate,
                    records,
                    terminal_read_extend,
                )
                copy_sequence_bases = str(len(copy_sequence))
                if candidate.sequence_mode == "copy_contained_source":
                    _copy_sequence, prefix_bases, suffix_bases = (
                        terminal_read_extended_copy(
                            records[candidate.record_idx].seq.upper(),
                            candidate.side,
                            terminal_read_extend,
                        )
                    )
                    copy_terminal_read_extend_bases = str(
                        max(0, len(copy_sequence) - len(records[candidate.record_idx].seq))
                    )
                    copy_terminal_read_extend_prefix_bases = str(prefix_bases)
                    copy_terminal_read_extend_suffix_bases = str(suffix_bases)
            writer.writerow(
                {
                    "candidate_id": candidate.candidate_id,
                    "record_idx": candidate.record_idx,
                    "original_record_idx": candidate.original_record_idx,
                    "source_resolution": candidate.source_resolution,
                    "record_path": row.get("record_path", ""),
                    "component_id": row.get("component_id", ""),
                    "side": candidate.side,
                    "overlap": row.get("overlap", ""),
                    "compatible_support": row.get("compatible_support", ""),
                    "selection_class": candidate.selection_class,
                    "sequence_mode": candidate.sequence_mode,
                    "candidate_sequence_relation": (
                        candidate.candidate_sequence_relation
                    ),
                    "added_bases": candidate.added_bases,
                    "copy_sequence_bases": copy_sequence_bases,
                    "copy_terminal_read_extend_bases": copy_terminal_read_extend_bases,
                    "copy_terminal_read_extend_prefix_bases": (
                        copy_terminal_read_extend_prefix_bases
                    ),
                    "copy_terminal_read_extend_suffix_bases": (
                        copy_terminal_read_extend_suffix_bases
                    ),
                    "trimmed_minus_added_bases": candidate.trimmed_minus_added_bases,
                    "trimmed_extension_bases": row.get("trimmed_extension_bases", ""),
                    "boundary_container_records": candidate.boundary_records,
                    "novelty_status": row.get("novelty_status", ""),
                    "status": row.get("status", ""),
                    "introduced_novel_kmer_fraction": row.get(
                        "introduced_novel_kmer_fraction", ""
                    ),
                    "candidate_terminal_same_component_shared_fraction": row.get(
                        "candidate_terminal_same_component_shared_fraction", ""
                    ),
                    "candidate_max_same_component_shared_fraction": row.get(
                        "candidate_max_same_component_shared_fraction", ""
                    ),
                    "candidate_contains_same_component_records": row.get(
                        "candidate_contains_same_component_records", ""
                    ),
                    "candidate_contained_by_same_component_records": row.get(
                        "candidate_contained_by_same_component_records", ""
                    ),
                    "introduced_novel_kmers": row.get("introduced_novel_kmers", ""),
                    "component_introduced_novel_kmers": row.get(
                        "component_introduced_novel_kmers", ""
                    ),
                    "source_bridge_support_sum": row.get("source_bridge_support_sum", ""),
                    "source_min_bridge_support": row.get("source_min_bridge_support", ""),
                    "source_mean_cov": row.get("source_mean_cov", ""),
                    "extension_sequence": row.get("extension_sequence", ""),
                }
            )


def write_rejected(
    path: Path,
    rejected_rows: list[tuple[dict[str, str], str]],
    records: list[FastaRecord],
    record_path_index: RecordPathIndex,
    resolve_by_path: bool,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=REJECTED_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        for row, reason in rejected_rows:
            source_resolution = resolve_source_record(
                row,
                record_path_index,
                resolve_by_path,
            )
            relation, added_bases = candidate_sequence_relation(
                row,
                records,
                source_resolution.record_idx,
            )
            candidate_sequence = row.get("candidate_sequence", "")
            writer.writerow(
                {
                    "reject_reason": reason,
                    "candidate_id": row.get("candidate_id", ""),
                    "record_idx": source_resolution.record_idx,
                    "original_record_idx": source_resolution.original_record_idx,
                    "source_resolution": source_resolution.source_resolution,
                    "record_path": row.get("record_path", ""),
                    "component_id": row.get("component_id", ""),
                    "side": row.get("side", ""),
                    "status": row.get("status", ""),
                    "novelty_status": row.get("novelty_status", ""),
                    "compatible_support": row.get("compatible_support", ""),
                    "trimmed_extension_bases": row.get(
                        "trimmed_extension_bases", ""
                    ),
                    "extension_bases": row.get("extension_bases", ""),
                    "candidate_sequence_bases": str(len(candidate_sequence)),
                    "candidate_sequence_relation": relation,
                    "candidate_sequence_added_bases": added_bases,
                    "candidate_max_same_component_shared_fraction": row.get(
                        "candidate_max_same_component_shared_fraction", ""
                    ),
                    "candidate_terminal_same_component_shared_fraction": row.get(
                        "candidate_terminal_same_component_shared_fraction", ""
                    ),
                    "candidate_max_same_component_shared_path_relation": row.get(
                        "candidate_max_same_component_shared_path_relation", ""
                    ),
                    "candidate_terminal_same_component_shared_path_relation": row.get(
                        "candidate_terminal_same_component_shared_path_relation", ""
                    ),
                    "source_mean_cov": row.get("source_mean_cov", ""),
                    "source_bridge_support_sum": row.get(
                        "source_bridge_support_sum", ""
                    ),
                    "component_introduced_novel_kmers": row.get(
                        "component_introduced_novel_kmers", ""
                    ),
                    "truth_status": row.get("truth_status", ""),
                    "truth_class": row.get("truth_class", ""),
                    "truth_best_truth_kmer_transcript": row.get(
                        "truth_best_truth_kmer_transcript", ""
                    ),
                    "truth_best_truth_kmer_coverage": row.get(
                        "truth_best_truth_kmer_coverage", ""
                    ),
                }
            )


def candidate_sequence_relation(
    row: dict[str, str],
    records: list[FastaRecord],
    record_idx_override: int | None = None,
) -> tuple[str, str]:
    record_idx = (
        record_idx_override
        if record_idx_override is not None
        else parse_int(row.get("record_idx", "-1"))
    )
    if record_idx < 0 or record_idx >= len(records):
        return "record_idx_invalid", ""
    source = records[record_idx].seq
    candidate_sequence = row.get("candidate_sequence", "").upper()
    side = row.get("side", "")
    if side == "prefix" and candidate_sequence.endswith(source):
        return "prefix_added", str(len(candidate_sequence) - len(source))
    if side == "suffix" and candidate_sequence.startswith(source):
        return "suffix_added", str(len(candidate_sequence) - len(source))
    if candidate_sequence.startswith(source):
        return "starts_with_source", str(len(candidate_sequence) - len(source))
    if candidate_sequence.endswith(source):
        return "ends_with_source", str(len(candidate_sequence) - len(source))
    if source and source in candidate_sequence:
        return "contains_source_internal", ""
    if candidate_sequence and candidate_sequence in source:
        return "candidate_contained_by_source", ""
    return "no_source_subsequence", ""


APPLIED_FIELDS = [
    "record_idx",
    "record_path",
    "component_id",
    "step",
    "side",
    "overlap",
    "compatible_support",
    "conflicts",
    "source_bases",
    "extension_bases",
    "raw_trimmed_bases",
    "raw_status",
    "novel_kmer_fraction",
    "introduced_kmers",
    "introduced_novel_kmers",
    "introduced_novel_kmer_fraction",
    "novelty_status",
    "applied_prefix_bases_before",
    "applied_suffix_bases_before",
    "source_unitigs",
    "source_parts",
    "source_component_anchor_parts",
    "source_junction_parts",
    "source_bridge_edges",
    "source_graph_fill_edges",
    "source_graph_fill_fraction",
    "source_min_bridge_support",
    "source_bridge_support_sum",
    "source_mean_cov",
    "component_novel_kmer_fraction",
    "component_introduced_kmers",
    "component_introduced_novel_kmers",
    "component_introduced_novel_kmer_fraction",
    "same_component_records",
    "sequence_after_contains_same_component_records",
    "sequence_after_contains_same_component_bases",
    "sequence_after_contains_same_component_best_record_idx",
    "sequence_after_contains_same_component_best_record_path",
    "sequence_after_contains_same_component_best_record_bases",
    "sequence_after_contained_by_same_component_records",
    "sequence_after_contained_by_same_component_bases",
    "sequence_after_contained_by_same_component_best_record_idx",
    "sequence_after_contained_by_same_component_best_record_path",
    "sequence_after_contained_by_same_component_best_record_bases",
    "sequence_after_max_same_component_shared_record_idx",
    "sequence_after_max_same_component_shared_record_path",
    "sequence_after_max_same_component_shared_bases",
    "sequence_after_max_same_component_shared_fraction",
    "sequence_after_terminal_same_component_shared_record_idx",
    "sequence_after_terminal_same_component_shared_record_path",
    "sequence_after_terminal_same_component_shared_bases",
    "sequence_after_terminal_same_component_shared_fraction",
    "extension_same_component_shared_record_idx",
    "extension_same_component_shared_record_path",
    "extension_same_component_shared_bases",
    "extension_same_component_shared_fraction",
    "extension_sequence",
    "sequence_after",
]


def write_applied(
    path: Path,
    records: list[FastaRecord],
    selected: list[ReplayCandidate],
) -> None:
    by_record: dict[int, dict[str, ReplayCandidate]] = {}
    for candidate in selected:
        if candidate.sequence_mode != "extend_source":
            continue
        by_record.setdefault(candidate.record_idx, {})[candidate.side] = candidate

    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=APPLIED_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for record_idx in sorted(by_record):
            sides = by_record[record_idx]
            candidates = [sides[side] for side in sorted(sides)]
            source = records[record_idx]
            row = applied_row(record_idx, source, sides, candidates)
            writer.writerow({field: row.get(field, "") for field in APPLIED_FIELDS})


def applied_row(
    record_idx: int,
    source: FastaRecord,
    sides: dict[str, ReplayCandidate],
    candidates: list[ReplayCandidate],
) -> dict[str, str]:
    representative = max(candidates, key=candidate_rank)
    row = representative.row
    sequence = patched_sequence(source, sides)
    prefix_added = sides.get("prefix").added_bases if sides.get("prefix") else 0
    suffix_added = sides.get("suffix").added_bases if sides.get("suffix") else 0
    side = ",".join(sorted(sides))
    return {
        "record_idx": str(record_idx),
        "record_path": row.get("record_path", ""),
        "component_id": row.get("component_id", ""),
        "step": "1",
        "side": side,
        "overlap": aggregate_numeric(candidates, "overlap", "min"),
        "compatible_support": aggregate_numeric(candidates, "compatible_support", "min"),
        "conflicts": aggregate_numeric(candidates, "conflicts", "max"),
        "source_bases": str(len(source.seq)),
        "extension_bases": str(prefix_added + suffix_added),
        "raw_trimmed_bases": aggregate_numeric(candidates, "raw_trimmed_bases", "sum"),
        "raw_status": aggregate_join(candidates, "raw_status"),
        "novel_kmer_fraction": aggregate_numeric(candidates, "novel_kmer_fraction", "max"),
        "introduced_kmers": aggregate_numeric(candidates, "introduced_kmers", "sum"),
        "introduced_novel_kmers": aggregate_numeric(
            candidates, "introduced_novel_kmers", "sum"
        ),
        "introduced_novel_kmer_fraction": aggregate_numeric(
            candidates, "introduced_novel_kmer_fraction", "min"
        ),
        "novelty_status": aggregate_join(candidates, "novelty_status"),
        "applied_prefix_bases_before": "0",
        "applied_suffix_bases_before": "0",
        "source_unitigs": row.get("source_unitigs", ""),
        "source_parts": row.get("source_parts", ""),
        "source_component_anchor_parts": row.get("source_component_anchor_parts", ""),
        "source_junction_parts": row.get("source_junction_parts", ""),
        "source_bridge_edges": row.get("source_bridge_edges", ""),
        "source_graph_fill_edges": row.get("source_graph_fill_edges", ""),
        "source_graph_fill_fraction": row.get("source_graph_fill_fraction", ""),
        "source_min_bridge_support": row.get("source_min_bridge_support", ""),
        "source_bridge_support_sum": row.get("source_bridge_support_sum", ""),
        "source_mean_cov": row.get("source_mean_cov", ""),
        "component_novel_kmer_fraction": aggregate_numeric(
            candidates, "component_novel_kmer_fraction", "max"
        ),
        "component_introduced_kmers": aggregate_numeric(
            candidates, "component_introduced_kmers", "sum"
        ),
        "component_introduced_novel_kmers": aggregate_numeric(
            candidates, "component_introduced_novel_kmers", "sum"
        ),
        "component_introduced_novel_kmer_fraction": aggregate_numeric(
            candidates, "component_introduced_novel_kmer_fraction", "min"
        ),
        "same_component_records": row.get("same_component_records", ""),
        "sequence_after_contains_same_component_records": aggregate_numeric(
            candidates, "candidate_contains_same_component_records", "max"
        ),
        "sequence_after_contains_same_component_bases": aggregate_numeric(
            candidates, "candidate_contains_same_component_bases", "max"
        ),
        "sequence_after_contains_same_component_best_record_idx": best_by_numeric(
            candidates,
            "candidate_contains_same_component_best_record_idx",
            "candidate_contains_same_component_best_record_bases",
        ),
        "sequence_after_contains_same_component_best_record_path": best_by_numeric(
            candidates,
            "candidate_contains_same_component_best_record_path",
            "candidate_contains_same_component_best_record_bases",
        ),
        "sequence_after_contains_same_component_best_record_bases": aggregate_numeric(
            candidates, "candidate_contains_same_component_best_record_bases", "max"
        ),
        "sequence_after_contained_by_same_component_records": aggregate_numeric(
            candidates, "candidate_contained_by_same_component_records", "max"
        ),
        "sequence_after_contained_by_same_component_bases": aggregate_numeric(
            candidates, "candidate_contained_by_same_component_bases", "max"
        ),
        "sequence_after_contained_by_same_component_best_record_idx": best_by_numeric(
            candidates,
            "candidate_contained_by_same_component_best_record_idx",
            "candidate_contained_by_same_component_best_record_bases",
        ),
        "sequence_after_contained_by_same_component_best_record_path": best_by_numeric(
            candidates,
            "candidate_contained_by_same_component_best_record_path",
            "candidate_contained_by_same_component_best_record_bases",
        ),
        "sequence_after_contained_by_same_component_best_record_bases": aggregate_numeric(
            candidates, "candidate_contained_by_same_component_best_record_bases", "max"
        ),
        "sequence_after_max_same_component_shared_record_idx": best_by_numeric(
            candidates,
            "candidate_max_same_component_shared_record_idx",
            "candidate_max_same_component_shared_bases",
        ),
        "sequence_after_max_same_component_shared_record_path": best_by_numeric(
            candidates,
            "candidate_max_same_component_shared_record_path",
            "candidate_max_same_component_shared_bases",
        ),
        "sequence_after_max_same_component_shared_bases": aggregate_numeric(
            candidates, "candidate_max_same_component_shared_bases", "max"
        ),
        "sequence_after_max_same_component_shared_fraction": aggregate_numeric(
            candidates, "candidate_max_same_component_shared_fraction", "max"
        ),
        "sequence_after_terminal_same_component_shared_record_idx": best_by_numeric(
            candidates,
            "candidate_terminal_same_component_shared_record_idx",
            "candidate_terminal_same_component_shared_bases",
        ),
        "sequence_after_terminal_same_component_shared_record_path": best_by_numeric(
            candidates,
            "candidate_terminal_same_component_shared_record_path",
            "candidate_terminal_same_component_shared_bases",
        ),
        "sequence_after_terminal_same_component_shared_bases": aggregate_numeric(
            candidates, "candidate_terminal_same_component_shared_bases", "max"
        ),
        "sequence_after_terminal_same_component_shared_fraction": aggregate_numeric(
            candidates, "candidate_terminal_same_component_shared_fraction", "max"
        ),
        "extension_same_component_shared_record_idx": best_by_numeric(
            candidates,
            "extension_same_component_shared_record_idx",
            "extension_same_component_shared_bases",
        ),
        "extension_same_component_shared_record_path": best_by_numeric(
            candidates,
            "extension_same_component_shared_record_path",
            "extension_same_component_shared_bases",
        ),
        "extension_same_component_shared_bases": aggregate_numeric(
            candidates, "extension_same_component_shared_bases", "max"
        ),
        "extension_same_component_shared_fraction": aggregate_numeric(
            candidates, "extension_same_component_shared_fraction", "max"
        ),
        "extension_sequence": replay_extension_sequence(sides),
        "sequence_after": sequence,
    }


def replay_extension_sequence(sides: dict[str, ReplayCandidate]) -> str:
    pieces = []
    if "prefix" in sides:
        pieces.append(f"prefix:{sides['prefix'].added}")
    if "suffix" in sides:
        pieces.append(f"suffix:{sides['suffix'].added}")
    return ";".join(pieces)


def aggregate_join(candidates: list[ReplayCandidate], field: str) -> str:
    seen = []
    for candidate in candidates:
        value = candidate.row.get(field, "")
        if value and value not in seen:
            seen.append(value)
    return ",".join(seen)


def aggregate_numeric(
    candidates: list[ReplayCandidate],
    field: str,
    mode: str,
) -> str:
    values = [
        parse_float(candidate.row.get(field, ""))
        for candidate in candidates
        if is_number(candidate.row.get(field, ""))
    ]
    if not values:
        return ""
    if mode == "min":
        value = min(values)
    elif mode == "max":
        value = max(values)
    elif mode == "sum":
        value = sum(values)
    else:
        raise ValueError(f"unknown aggregate mode: {mode}")
    return format_number(value)


def best_by_numeric(
    candidates: list[ReplayCandidate],
    value_field: str,
    score_field: str,
) -> str:
    best_value = ""
    best_score = float("-inf")
    for candidate in candidates:
        value = candidate.row.get(value_field, "")
        if not value:
            continue
        score = parse_float(candidate.row.get(score_field, ""))
        if score > best_score:
            best_score = score
            best_value = value
    return best_value


def write_summary(
    path: Path,
    records: list[FastaRecord],
    candidate_rows: list[dict[str, str]],
    eligible: list[ReplayCandidate],
    selected_before_side_filter: list[ReplayCandidate],
    selected: list[ReplayCandidate],
    rejected: Counter[str],
    min_trimmed_extension_bases: int,
    max_trimmed_extension_bases: int,
    min_source_bridge_support_sum: int,
    min_source_mean_cov: float,
    max_component_introduced_novel_kmers: int,
    min_candidate_contains_same_component_records: int,
    min_candidate_contained_by_same_component_records: int,
    min_candidate_max_same_component_shared_fraction: float,
    min_candidate_terminal_same_component_shared_fraction: float,
    allow_primary_shorter_sequence_added_bases: bool,
    allow_shorter_sequence_added_bases: bool,
    same_component_rescue_min_candidate_max_same_component_shared_fraction: float,
    same_component_rescue_min_candidate_terminal_same_component_shared_fraction: float,
    same_component_rescue_min_source_mean_cov: float,
    same_component_rescue_max_component_introduced_novel_kmers: int,
    same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum: int,
    same_component_rescue_max_trimmed_extension_bases: int,
    same_component_rescue_require_candidate_max_same_component_shared_path_relation: list[str],
    same_component_rescue_require_candidate_terminal_same_component_shared_path_relation: list[str],
    resolve_record_idx_by_path: bool,
    copy_source_extension_rows: bool,
    copy_contained_source_rows: bool,
    terminal_read_extend: TerminalReadExtendContext | None,
    min_sides_per_record: int,
    surface_profile: str,
) -> None:
    source_patches = [
        candidate for candidate in selected if candidate.sequence_mode == "extend_source"
    ]
    path_anchor_appends = [
        candidate for candidate in selected if candidate.sequence_mode == "append_candidate"
    ]
    source_extension_copies = [
        candidate
        for candidate in selected
        if candidate.sequence_mode == "copy_source_extension"
    ]
    contained_source_copies = [
        candidate
        for candidate in selected
        if candidate.sequence_mode == "copy_contained_source"
    ]
    contained_source_terminal_extensions = [
        max(
            0,
            len(source_extension_copy_sequence(candidate, records, terminal_read_extend))
            - len(records[candidate.record_idx].seq),
        )
        for candidate in contained_source_copies
    ]
    contained_source_terminal_prefix_bases = []
    contained_source_terminal_suffix_bases = []
    for candidate in contained_source_copies:
        _seq, prefix_bases, suffix_bases = terminal_read_extended_copy(
            records[candidate.record_idx].seq.upper(),
            candidate.side,
            terminal_read_extend,
        )
        contained_source_terminal_prefix_bases.append(prefix_bases)
        contained_source_terminal_suffix_bases.append(suffix_bases)
    prefix_patches = [candidate for candidate in source_patches if candidate.side == "prefix"]
    suffix_patches = [candidate for candidate in source_patches if candidate.side == "suffix"]
    side_filtered_records = {
        candidate.record_idx
        for candidate in selected_before_side_filter
    } - {candidate.record_idx for candidate in selected}
    row = {
        "surface_profile": surface_profile,
        "input_records": str(len(records)),
        "candidate_rows": str(len(candidate_rows)),
        "eligible_rows": str(len(eligible)),
        "selected_rows": str(len(selected)),
        "applied_rows": str(len({candidate.record_idx for candidate in source_patches})),
        "patched_records": str(len({candidate.record_idx for candidate in source_patches})),
        "prefix_patches": str(len(prefix_patches)),
        "suffix_patches": str(len(suffix_patches)),
        "prefix_added_bases": str(sum(candidate.added_bases for candidate in prefix_patches)),
        "suffix_added_bases": str(sum(candidate.added_bases for candidate in suffix_patches)),
        "added_bases": str(sum(candidate.added_bases for candidate in selected)),
        "resolve_record_idx_by_path": (
            "true" if resolve_record_idx_by_path else "false"
        ),
        "copy_source_extension_rows": (
            "true" if copy_source_extension_rows else "false"
        ),
        "copy_contained_source_rows": (
            "true" if copy_contained_source_rows else "false"
        ),
        "min_trimmed_extension_bases": str(min_trimmed_extension_bases),
        "max_trimmed_extension_bases": str(max_trimmed_extension_bases),
        "min_source_bridge_support_sum": str(min_source_bridge_support_sum),
        "min_source_mean_cov": format_number(min_source_mean_cov),
        "max_component_introduced_novel_kmers": str(
            max_component_introduced_novel_kmers
        ),
        "min_candidate_contains_same_component_records": str(
            min_candidate_contains_same_component_records
        ),
        "min_candidate_contained_by_same_component_records": str(
            min_candidate_contained_by_same_component_records
        ),
        "min_candidate_max_same_component_shared_fraction": format_number(
            min_candidate_max_same_component_shared_fraction
        ),
        "min_candidate_terminal_same_component_shared_fraction": format_number(
            min_candidate_terminal_same_component_shared_fraction
        ),
        "allow_primary_shorter_sequence_added_bases": (
            "true" if allow_primary_shorter_sequence_added_bases else "false"
        ),
        "allow_shorter_sequence_added_bases": (
            "true" if allow_shorter_sequence_added_bases else "false"
        ),
        "same_component_rescue_min_candidate_max_same_component_shared_fraction": format_number(
            same_component_rescue_min_candidate_max_same_component_shared_fraction
        ),
        "same_component_rescue_min_candidate_terminal_same_component_shared_fraction": format_number(
            same_component_rescue_min_candidate_terminal_same_component_shared_fraction
        ),
        "same_component_rescue_min_source_mean_cov": format_number(
            same_component_rescue_min_source_mean_cov
        ),
        "same_component_rescue_max_component_introduced_novel_kmers": str(
            same_component_rescue_max_component_introduced_novel_kmers
        ),
        "same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum": str(
            same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum
        ),
        "same_component_rescue_max_trimmed_extension_bases": str(
            same_component_rescue_max_trimmed_extension_bases
        ),
        "same_component_rescue_required_candidate_max_same_component_shared_path_relations": format_csv_options(
            same_component_rescue_require_candidate_max_same_component_shared_path_relation
        ),
        "same_component_rescue_required_candidate_terminal_same_component_shared_path_relations": format_csv_options(
            same_component_rescue_require_candidate_terminal_same_component_shared_path_relation
        ),
        "pre_side_filter_selected_rows": str(len(selected_before_side_filter)),
        "selection_min_sides_per_record": str(min_sides_per_record),
        "selection_side_filtered_rows": str(
            len(selected_before_side_filter) - len(selected)
        ),
        "selection_side_filtered_records": str(len(side_filtered_records)),
        "boundary_container_records_sum": str(
            sum(candidate.boundary_records for candidate in selected)
        ),
        "eligible_same_component_rescue_rows": str(
            sum(
                1
                for candidate in eligible
                if candidate.selection_class == "same_component_rescue"
            )
        ),
        "selected_same_component_rescue_rows": str(
            sum(
                1
                for candidate in selected
                if candidate.selection_class == "same_component_rescue"
            )
        ),
        "selected_shorter_sequence_added_bases_rows": str(
            sum(1 for candidate in selected if candidate.trimmed_minus_added_bases > 0)
        ),
        "selected_trimmed_minus_added_bases_sum": str(
            sum(candidate.trimmed_minus_added_bases for candidate in selected)
        ),
        "selected_candidate_contains_same_component_records_sum": str(
            sum(
                parse_int(
                    candidate.row.get("candidate_contains_same_component_records", "0")
                )
                for candidate in selected
            )
        ),
        "selected_candidate_contained_by_same_component_records_sum": str(
            sum(
                parse_int(
                    candidate.row.get(
                        "candidate_contained_by_same_component_records", "0"
                    )
                )
                for candidate in selected
            )
        ),
        "selected_candidate_max_same_component_shared_rows": str(
            sum(
                1
                for candidate in selected
                if parse_float(
                    candidate.row.get(
                        "candidate_max_same_component_shared_fraction", "0"
                    )
                )
                > 0
            )
        ),
        "selected_candidate_terminal_same_component_shared_rows": str(
            sum(
                1
                for candidate in selected
                if parse_float(
                    candidate.row.get(
                        "candidate_terminal_same_component_shared_fraction", "0"
                    )
                )
                > 0
            )
        ),
        "selected_candidate_max_same_component_shared_fraction_max": format_number(
            max(
                (
                    parse_float(
                        candidate.row.get(
                            "candidate_max_same_component_shared_fraction", "0"
                        )
                    )
                    for candidate in selected
                ),
                default=0.0,
            )
        ),
        "selected_candidate_terminal_same_component_shared_fraction_max": format_number(
            max(
                (
                    parse_float(
                        candidate.row.get(
                            "candidate_terminal_same_component_shared_fraction", "0"
                        )
                    )
                    for candidate in selected
                ),
                default=0.0,
            )
        ),
        "selected_path_anchor_append_rows": str(len(path_anchor_appends)),
        "selected_path_anchor_append_bases": str(
            sum(candidate.added_bases for candidate in path_anchor_appends)
        ),
        "selected_source_extension_copy_rows": str(len(source_extension_copies)),
        "selected_source_extension_copy_bases": str(
            sum(
                len(source_extension_copy_sequence(candidate, records))
                for candidate in source_extension_copies
            )
        ),
        "selected_source_extension_copy_added_bases": str(
            sum(candidate.added_bases for candidate in source_extension_copies)
        ),
        "selected_contained_source_copy_rows": str(len(contained_source_copies)),
        "selected_contained_source_copy_bases": str(
            sum(
                len(source_extension_copy_sequence(candidate, records, terminal_read_extend))
                for candidate in contained_source_copies
            )
        ),
        "selected_contained_source_copy_terminal_read_extend_rows": str(
            sum(1 for bases in contained_source_terminal_extensions if bases > 0)
        ),
        "selected_contained_source_copy_terminal_read_extend_bases": str(
            sum(contained_source_terminal_extensions)
        ),
        "selected_contained_source_copy_terminal_read_extend_prefix_bases": str(
            sum(contained_source_terminal_prefix_bases)
        ),
        "selected_contained_source_copy_terminal_read_extend_suffix_bases": str(
            sum(contained_source_terminal_suffix_bases)
        ),
        "selected_contained_source_copy_terminal_read_extend_k": (
            str(terminal_read_extend.k) if terminal_read_extend is not None else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_min_anchor": (
            str(terminal_read_extend.min_anchor)
            if terminal_read_extend is not None
            else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_max_overlap": (
            str(terminal_read_extend.max_overlap)
            if terminal_read_extend is not None
            else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_min_support": (
            str(terminal_read_extend.min_support)
            if terminal_read_extend is not None
            else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_min_raw_kmer_count": (
            str(terminal_read_extend.min_raw_kmer_count)
            if terminal_read_extend is not None
            else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_max_add_per_side": (
            str(terminal_read_extend.max_add_per_side)
            if terminal_read_extend is not None
            else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_direction": (
            terminal_read_extend.direction if terminal_read_extend is not None else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_include_revcomp": (
            "true"
            if terminal_read_extend is not None and terminal_read_extend.include_revcomp
            else "false"
            if terminal_read_extend is not None
            else ""
        ),
        "selected_contained_source_copy_terminal_read_extend_read_records": (
            str(terminal_read_extend.read_records)
            if terminal_read_extend is not None
            else ""
        ),
        "selected_path_resolved_rows": str(
            sum(
                1
                for candidate in selected
                if candidate.source_resolution in {"path_exact", "path_normalized"}
            )
        ),
        "selected_path_resolved_changed_rows": str(
            sum(
                1
                for candidate in selected
                if candidate.source_resolution in {"path_exact", "path_normalized"}
                and candidate.record_idx != candidate.original_record_idx
            )
        ),
        "selected_path_unresolved_rows": str(
            sum(
                1
                for candidate in selected
                if candidate.source_resolution == "path_unresolved"
            )
        ),
        "selected_path_ambiguous_rows": str(
            sum(
                1
                for candidate in selected
                if candidate.source_resolution == "path_ambiguous"
            )
        ),
        "rejected_rows": str(sum(rejected.values())),
    }
    for reason in SUMMARY_FIELDS:
        if reason.startswith("rejected_") and reason != "rejected_rows":
            row[reason] = str(rejected.get(reason.removeprefix("rejected_"), 0))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=SUMMARY_FIELDS,
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerow(row)


def parse_bool(text: str) -> bool:
    return text.strip().lower() in {"1", "true", "yes", "y"}


def parse_int(text: str) -> int:
    text = str(text).strip()
    if not text:
        return 0
    return int(float(text))


def parse_float(text: str) -> float:
    text = str(text).strip()
    if not text:
        return 0.0
    return float(text)


def is_number(text: str) -> bool:
    try:
        float(str(text).strip())
    except ValueError:
        return False
    return bool(str(text).strip())


def format_number(value: float) -> str:
    if value.is_integer():
        return str(int(value))
    return f"{value:.6f}"


if __name__ == "__main__":
    raise SystemExit(main())
