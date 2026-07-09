#!/usr/bin/env python3
"""Materialize truth-free isoform pack candidates from within-gene pair graphs."""

from __future__ import annotations

import argparse
import csv
import itertools
import re
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from bench.probe_partial_terminal_extensions import read_fastx  # noqa: E402


ID_RE = re.compile(r"^(?P<gene>MinTx_c\d+_g\d+)_i(?P<isoform>\d+)(?:\b|$)")
DNA_COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

DETAIL_FIELDS = [
    "pack_id",
    "output_gene",
    "pack_record_count",
    "pack_records",
    "effective_pack_record_count",
    "effective_pack_records",
    "dropped_shared_records",
    "selected_pack_max_prior_kmer_jaccard",
    "record_pairs",
    "linked_record_pairs",
    "linked_record_pair_fraction",
    "total_pair_link_reads",
    "external_pair_link_reads",
    "internal_pair_link_fraction",
    "min_pair_link_reads",
    "max_pair_link_reads",
    "mean_pair_link_reads",
    "mean_record_anchor_reads",
    "min_record_anchor_reads",
    "group_unique_kmers_sum",
    "group_unique_kmers_min",
    "core_record_count",
    "core_records",
    "variable_record_count",
    "variable_records",
    "contained_record_pairs",
    "terminal_overlap_edges",
    "max_terminal_overlap_bases",
    "max_overlap_path_records",
    "overlap_path_fraction",
    "stitch_member_count",
    "selection_score",
    "score",
    "status",
]

SUMMARY_FIELDS = [
    "input_records",
    "output_records",
    "groups",
    "candidate_packs",
    "selected_packs",
    "groups_with_selected_packs",
    "duplicate_sequence_packs",
    "mean_selected_pack_records",
    "mean_selected_total_pair_link_reads",
    "mean_selected_min_pair_link_reads",
    "max_selected_union_records",
    "max_selected_max_size_packs",
    "max_selected_pack_kmer_jaccard",
    "selected_pack_kmer_jaccard_filtered",
    "stitch_selected_packs",
    "min_selected_pack_stitch_links",
    "min_selected_pack_stitch_overlap_edges",
    "stitched_pack_records",
    "stitched_pack_members",
    "selected_pack_stitch_overlap_filtered",
    "unique_kmer_sum_penalty",
    "min_pack_overlap_bases",
    "overlap_path_score_bonus",
    "containment_score_bonus",
    "external_link_penalty",
    "internal_link_fraction_bonus",
    "core_records_per_group",
    "core_record_score_bonus",
    "target_variable_records",
    "variable_target_penalty",
    "candidate_core_records_per_group",
    "candidate_core_min_fraction",
    "drop_selected_shared_records",
    "min_effective_pack_records",
    "selected_shared_records_dropped",
    "suppress_packed_source_records",
    "suppressed_source_records",
    "spacer_bases",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--detail-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor-kmers", type=int, default=3)
    parser.add_argument("--min-pack-records", type=int, default=3)
    parser.add_argument("--max-pack-records", type=int, default=4)
    parser.add_argument("--max-packs-per-group", type=int, default=3)
    parser.add_argument("--min-linked-pair-fraction", type=float, default=0.50)
    parser.add_argument("--min-total-pair-link-reads", type=int, default=1)
    parser.add_argument("--max-selected-jaccard", type=float, default=0.80)
    parser.add_argument(
        "--max-selected-union-records",
        type=int,
        default=0,
        help="maximum distinct records used by selected packs in one output gene; 0 disables",
    )
    parser.add_argument(
        "--max-selected-max-size-packs",
        type=int,
        default=0,
        help="maximum selected packs at --max-pack-records per output gene; 0 disables",
    )
    parser.add_argument(
        "--max-selected-pack-kmer-jaccard",
        type=float,
        default=1.0,
        help="maximum k-mer Jaccard allowed against earlier selected effective packs; 1 disables",
    )
    parser.add_argument(
        "--unique-kmer-sum-penalty",
        type=float,
        default=0.0,
        help="subtract this factor times candidate group-unique k-mer sum from selection score",
    )
    parser.add_argument(
        "--min-pack-overlap-bases",
        type=int,
        default=25,
        help="minimum exact suffix-prefix overlap used for candidate path-shape diagnostics",
    )
    parser.add_argument(
        "--overlap-path-score-bonus",
        type=float,
        default=0.0,
        help="add this factor times the longest exact-overlap path record count to selection score",
    )
    parser.add_argument(
        "--containment-score-bonus",
        type=float,
        default=0.0,
        help="add this factor times the contained record-pair count to selection score",
    )
    parser.add_argument(
        "--external-link-penalty",
        type=float,
        default=0.0,
        help="subtract this factor times read-pair links from candidate records to outside same-gene records",
    )
    parser.add_argument(
        "--internal-link-fraction-bonus",
        type=float,
        default=0.0,
        help="add this factor times internal/(internal+external) read-pair link fraction to selection score",
    )
    parser.add_argument(
        "--core-records-per-group",
        type=int,
        default=0,
        help="number of high-anchor/high-degree records treated as shared-core candidates; 0 disables core scoring",
    )
    parser.add_argument(
        "--core-record-score-bonus",
        type=float,
        default=0.0,
        help="add this factor times the candidate's shared-core record count to selection score",
    )
    parser.add_argument(
        "--target-variable-records",
        type=int,
        default=0,
        help="preferred number of non-core records per pack; 0 disables variable-count scoring",
    )
    parser.add_argument(
        "--variable-target-penalty",
        type=float,
        default=0.0,
        help="subtract this factor times distance from --target-variable-records",
    )
    parser.add_argument(
        "--candidate-core-records-per-group",
        type=int,
        default=0,
        help="infer this many shared-core records from high-quality candidate pack co-occurrence; 0 disables",
    )
    parser.add_argument(
        "--candidate-core-min-fraction",
        type=float,
        default=0.50,
        help="minimum candidate occurrence fraction for --candidate-core-records-per-group",
    )
    parser.add_argument(
        "--drop-selected-shared-records",
        action="store_true",
        help="materialize selected packs after dropping records already assigned to earlier selected packs in the same group",
    )
    parser.add_argument(
        "--min-effective-pack-records",
        type=int,
        default=1,
        help="minimum records retained in a selected pack after --drop-selected-shared-records",
    )
    parser.add_argument(
        "--suppress-packed-source-records",
        action="store_true",
        help="omit original assembly records that are used by selected materialized packs",
    )
    parser.add_argument(
        "--stitch-selected-packs",
        action="store_true",
        help="emit one linked selected-pack stitch per connected selected-pack component",
    )
    parser.add_argument(
        "--min-selected-pack-stitch-links",
        type=int,
        default=1,
        help="minimum read-pair links required between selected packs for --stitch-selected-packs",
    )
    parser.add_argument(
        "--min-selected-pack-stitch-overlap-edges",
        type=int,
        default=0,
        help="minimum exact terminal-overlap edges required in an emitted selected-pack stitch; 0 disables",
    )
    parser.add_argument("--spacer-bases", type=int, default=100)
    parser.add_argument("--scan-revcomp-reads", action=argparse.BooleanOptionalAction, default=True)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if args.min_anchor_kmers <= 0:
        parser.error("--min-anchor-kmers must be positive")
    if args.min_pack_records < 2:
        parser.error("--min-pack-records must be >= 2")
    if args.max_pack_records < args.min_pack_records:
        parser.error("--max-pack-records must be >= --min-pack-records")
    if args.max_packs_per_group <= 0:
        parser.error("--max-packs-per-group must be positive")
    if not 0.0 <= args.min_linked_pair_fraction <= 1.0:
        parser.error("--min-linked-pair-fraction must be in 0..1")
    if args.min_total_pair_link_reads < 0:
        parser.error("--min-total-pair-link-reads must be non-negative")
    if not 0.0 <= args.max_selected_jaccard <= 1.0:
        parser.error("--max-selected-jaccard must be in 0..1")
    if args.max_selected_union_records < 0:
        parser.error("--max-selected-union-records must be non-negative")
    if args.max_selected_max_size_packs < 0:
        parser.error("--max-selected-max-size-packs must be non-negative")
    if not 0.0 <= args.max_selected_pack_kmer_jaccard <= 1.0:
        parser.error("--max-selected-pack-kmer-jaccard must be in 0..1")
    if args.unique_kmer_sum_penalty < 0.0:
        parser.error("--unique-kmer-sum-penalty must be non-negative")
    if args.min_pack_overlap_bases <= 0:
        parser.error("--min-pack-overlap-bases must be positive")
    if args.overlap_path_score_bonus < 0.0:
        parser.error("--overlap-path-score-bonus must be non-negative")
    if args.containment_score_bonus < 0.0:
        parser.error("--containment-score-bonus must be non-negative")
    if args.external_link_penalty < 0.0:
        parser.error("--external-link-penalty must be non-negative")
    if args.internal_link_fraction_bonus < 0.0:
        parser.error("--internal-link-fraction-bonus must be non-negative")
    if args.core_records_per_group < 0:
        parser.error("--core-records-per-group must be non-negative")
    if args.core_record_score_bonus < 0.0:
        parser.error("--core-record-score-bonus must be non-negative")
    if args.target_variable_records < 0:
        parser.error("--target-variable-records must be non-negative")
    if args.variable_target_penalty < 0.0:
        parser.error("--variable-target-penalty must be non-negative")
    if args.candidate_core_records_per_group < 0:
        parser.error("--candidate-core-records-per-group must be non-negative")
    if not 0.0 <= args.candidate_core_min_fraction <= 1.0:
        parser.error("--candidate-core-min-fraction must be in 0..1")
    if args.min_effective_pack_records <= 0:
        parser.error("--min-effective-pack-records must be positive")
    if args.min_selected_pack_stitch_links <= 0:
        parser.error("--min-selected-pack-stitch-links must be positive")
    if args.min_selected_pack_stitch_overlap_edges < 0:
        parser.error("--min-selected-pack-stitch-overlap-edges must be non-negative")
    if args.spacer_bases <= 0:
        parser.error("--spacer-bases must be positive")

    records = read_fasta(args.assembly)
    reads = read_pairs(args.left, args.right, args.scan_revcomp_reads)
    packed, details, summary, suppressed_records = materialize_pair_graph_packs(records, reads, args)
    source_records = [
        record
        for name, record in records.items()
        if name not in suppressed_records
    ]
    write_fasta(args.out, source_records + packed)
    write_tsv(args.detail_out, details, DETAIL_FIELDS)
    write_tsv(args.summary_out, [summary], SUMMARY_FIELDS)
    print(args.out)
    print(args.detail_out)
    print(args.summary_out)
    return 0


def materialize_pair_graph_packs(
    records: dict[str, dict[str, str]],
    reads: list[tuple[str, str]],
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], list[dict[str, str]], dict[str, str], set[str]]:
    next_isoform = next_isoform_indices(records)
    seen_sequences = {record["seq"] for record in records.values()}
    spacer = "N" * args.spacer_bases
    packed: list[dict[str, str]] = []
    details: list[dict[str, str]] = []
    groups = group_records(records)
    duplicate_packs = 0
    candidate_count = 0
    total_dropped_shared_records = 0
    total_pack_kmer_jaccard_filtered = 0
    total_stitched_pack_records = 0
    total_stitched_pack_members = 0
    total_stitch_overlap_filtered = 0
    suppressed_records: set[str] = set()

    for output_gene, record_ids in sorted(groups.items()):
        pair_support, anchor_reads = score_record_pairs(
            record_ids,
            records,
            reads,
            args.k,
            args.min_anchor_kmers,
        )
        unique_kmers = group_unique_kmer_counts(record_ids, records, args.k)
        core_records = select_core_records(
            record_ids,
            pair_support,
            anchor_reads,
            args.core_records_per_group,
        )
        candidates = []
        for size in range(args.min_pack_records, min(args.max_pack_records, len(record_ids)) + 1):
            for combo in itertools.combinations(sorted(record_ids), size):
                row = score_candidate(
                    output_gene,
                    list(combo),
                    record_ids,
                    pair_support,
                    anchor_reads,
                    unique_kmers,
                    core_records,
                    records,
                    args.min_pack_overlap_bases,
                    args.unique_kmer_sum_penalty,
                    args.overlap_path_score_bonus,
                    args.containment_score_bonus,
                    args.external_link_penalty,
                    args.internal_link_fraction_bonus,
                    args.core_record_score_bonus,
                    args.target_variable_records,
                    args.variable_target_penalty,
                )
                if row["status"] != "ok":
                    continue
                if as_float(row["linked_record_pair_fraction"]) < args.min_linked_pair_fraction:
                    row["status"] = "linked_fraction_filtered"
                elif as_int(row["total_pair_link_reads"]) < args.min_total_pair_link_reads:
                    row["status"] = "pair_support_filtered"
                else:
                    candidates.append(row)
                details.append(row)
                candidate_count += 1

        if args.candidate_core_records_per_group:
            candidate_core_records = select_candidate_consensus_core_records(
                candidates,
                args.candidate_core_records_per_group,
                args.candidate_core_min_fraction,
            )
            for row in candidates:
                apply_core_features_to_candidate(row, candidate_core_records, args)

        selected: list[dict[str, str]] = []
        for row in sorted(candidates, key=lambda row: candidate_sort_key(row, args)):
            row_set = set(row["pack_records"].split(","))
            if any(
                jaccard(row_set, set(prev["pack_records"].split(","))) > args.max_selected_jaccard
                for prev in selected
            ):
                row = dict(row)
                row["status"] = "selection_jaccard_filtered"
                details.append(row)
                continue
            selected_union = set().union(
                *(set(prev["pack_records"].split(",")) for prev in selected),
                row_set,
            )
            if (
                args.max_selected_union_records
                and len(selected_union) > args.max_selected_union_records
            ):
                row = dict(row)
                row["status"] = "selection_union_filtered"
                details.append(row)
                continue
            if (
                args.max_selected_max_size_packs
                and as_int(row["pack_record_count"]) >= args.max_pack_records
                and sum(
                    1
                    for prev in selected
                    if as_int(prev["pack_record_count"]) >= args.max_pack_records
                )
                >= args.max_selected_max_size_packs
            ):
                row = dict(row)
                row["status"] = "selection_max_size_filtered"
                details.append(row)
                continue
            selected.append(row)
            if len(selected) >= args.max_packs_per_group:
                break

        dropped_shared_records = assign_effective_selected_pack_records(selected, args)
        total_dropped_shared_records += dropped_shared_records
        total_pack_kmer_jaccard_filtered += filter_selected_by_pack_kmer_jaccard(
            selected,
            records,
            args,
        )
        for row in selected:
            if as_int(row["effective_pack_record_count"]) < args.min_effective_pack_records:
                row["status"] = "effective_records_filtered"

        rows_to_materialize = [row for row in selected if row["status"] == "ok"]
        if args.stitch_selected_packs:
            stitch_rows, stitched_members = stitch_selected_pack_rows(
                output_gene,
                rows_to_materialize,
                pair_support,
                records,
                args,
            )
            if stitch_rows:
                details.extend(stitch_rows)
                stitched_ok = [row for row in stitch_rows if row["status"] == "ok"]
                total_stitched_pack_records += len(stitched_ok)
                total_stitched_pack_members += stitched_members
                total_stitch_overlap_filtered += sum(
                    1
                    for row in stitch_rows
                    if row["status"] == "stitch_overlap_filtered"
                )
                rows_to_materialize = stitch_rows + [
                    row for row in rows_to_materialize if row["status"] == "ok"
                ]

        for row in rows_to_materialize:
            if row["status"] != "ok":
                continue
            record_ids_ = row["effective_pack_records"].split(",")
            seq = spacer.join(records[record_id]["seq"] for record_id in record_ids_)
            if seq in seen_sequences:
                duplicate_packs += 1
                row["status"] = "duplicate_sequence"
                continue
            seen_sequences.add(seq)
            isoform = next_isoform[output_gene]
            next_isoform[output_gene] += 1
            pack_id = f"{output_gene}_i{isoform}"
            row["pack_id"] = pack_id
            row["status"] = "selected"
            if args.suppress_packed_source_records:
                suppressed_records.update(record_ids_)
            stitched_flag = "1" if row.get("stitch_member_count", "0") != "0" else "0"
            packed.append(
                {
                    "name": pack_id,
                    "header": (
                        f"{pack_id} pair_graph_isoform_pack=1 "
                        f"pair_graph_stitched_pack={stitched_flag} "
                        f"pack_records={len(record_ids_)} "
                        f"pack_parts={','.join(record_ids_)} "
                        f"original_pack_parts={row['pack_records']} "
                        f"stitch_member_count={row.get('stitch_member_count', '0')} "
                        f"stitch_overlap_edges={row['terminal_overlap_edges']} "
                        f"stitch_overlap_path_records={row['max_overlap_path_records']} "
                        f"pack_pair_score={row['score']} "
                        f"pack_total_pair_link_reads={row['total_pair_link_reads']}"
                    ),
                    "seq": seq,
                    "gene": output_gene,
                    "isoform": str(isoform),
                }
            )

    selected_rows = [row for row in details if row["status"] == "selected"]
    summary = {
        "input_records": str(len(records)),
        "output_records": str(len(records) - len(suppressed_records) + len(packed)),
        "groups": str(len(groups)),
        "candidate_packs": str(candidate_count),
        "selected_packs": str(len(selected_rows)),
        "groups_with_selected_packs": str(len({row["output_gene"] for row in selected_rows})),
        "duplicate_sequence_packs": str(duplicate_packs),
        "mean_selected_pack_records": fmt(mean(as_int(row["pack_record_count"]) for row in selected_rows)),
        "mean_selected_total_pair_link_reads": fmt(mean(as_int(row["total_pair_link_reads"]) for row in selected_rows)),
        "mean_selected_min_pair_link_reads": fmt(mean(as_int(row["min_pair_link_reads"]) for row in selected_rows)),
        "max_selected_union_records": str(args.max_selected_union_records),
        "max_selected_max_size_packs": str(args.max_selected_max_size_packs),
        "max_selected_pack_kmer_jaccard": fmt(args.max_selected_pack_kmer_jaccard),
        "selected_pack_kmer_jaccard_filtered": str(total_pack_kmer_jaccard_filtered),
        "stitch_selected_packs": str(bool(args.stitch_selected_packs)),
        "min_selected_pack_stitch_links": str(args.min_selected_pack_stitch_links),
        "min_selected_pack_stitch_overlap_edges": str(args.min_selected_pack_stitch_overlap_edges),
        "stitched_pack_records": str(total_stitched_pack_records),
        "stitched_pack_members": str(total_stitched_pack_members),
        "selected_pack_stitch_overlap_filtered": str(total_stitch_overlap_filtered),
        "unique_kmer_sum_penalty": fmt(args.unique_kmer_sum_penalty),
        "min_pack_overlap_bases": str(args.min_pack_overlap_bases),
        "overlap_path_score_bonus": fmt(args.overlap_path_score_bonus),
        "containment_score_bonus": fmt(args.containment_score_bonus),
        "external_link_penalty": fmt(args.external_link_penalty),
        "internal_link_fraction_bonus": fmt(args.internal_link_fraction_bonus),
        "core_records_per_group": str(args.core_records_per_group),
        "core_record_score_bonus": fmt(args.core_record_score_bonus),
        "target_variable_records": str(args.target_variable_records),
        "variable_target_penalty": fmt(args.variable_target_penalty),
        "candidate_core_records_per_group": str(args.candidate_core_records_per_group),
        "candidate_core_min_fraction": fmt(args.candidate_core_min_fraction),
        "drop_selected_shared_records": str(bool(args.drop_selected_shared_records)),
        "min_effective_pack_records": str(args.min_effective_pack_records),
        "selected_shared_records_dropped": str(total_dropped_shared_records),
        "suppress_packed_source_records": str(bool(args.suppress_packed_source_records)),
        "suppressed_source_records": str(len(suppressed_records)),
        "spacer_bases": str(args.spacer_bases),
    }
    return packed, details, summary, suppressed_records


def score_record_pairs(
    record_ids: list[str],
    records: dict[str, dict[str, str]],
    reads: list[tuple[str, str]],
    k: int,
    min_anchor_kmers: int,
) -> tuple[dict[tuple[str, str], int], dict[str, int]]:
    record_kmers = {record_id: kmers(records[record_id]["seq"], k) for record_id in record_ids}
    pair_support: dict[tuple[str, str], int] = defaultdict(int)
    anchor_reads: dict[str, int] = defaultdict(int)
    for left, right in reads:
        left_hits = anchored_records(left, record_kmers, k, min_anchor_kmers)
        right_hits = anchored_records(right, record_kmers, k, min_anchor_kmers)
        for record_id in left_hits | right_hits:
            anchor_reads[record_id] += 1
        seen_pairs = set()
        for left_record in left_hits:
            for right_record in right_hits:
                if left_record == right_record:
                    continue
                pair = tuple(sorted((left_record, right_record)))
                if pair in seen_pairs:
                    continue
                seen_pairs.add(pair)
                pair_support[pair] += 1
    return pair_support, anchor_reads


def score_candidate(
    output_gene: str,
    record_ids: list[str],
    group_record_ids: list[str],
    pair_support: dict[tuple[str, str], int],
    anchor_reads: dict[str, int],
    unique_kmers: dict[str, int],
    core_records: set[str],
    records: dict[str, dict[str, str]],
    min_pack_overlap_bases: int,
    unique_kmer_sum_penalty: float,
    overlap_path_score_bonus: float,
    containment_score_bonus: float,
    external_link_penalty: float,
    internal_link_fraction_bonus: float,
    core_record_score_bonus: float,
    target_variable_records: int,
    variable_target_penalty: float,
) -> dict[str, str]:
    pairs = list(itertools.combinations(sorted(record_ids), 2))
    linked_counts = [pair_support.get(pair, 0) for pair in pairs if pair_support.get(pair, 0) > 0]
    linked_pairs = len(linked_counts)
    total_links = sum(linked_counts)
    external_links = candidate_external_pair_links(record_ids, group_record_ids, pair_support)
    internal_link_fraction = (
        total_links / (total_links + external_links)
        if total_links or external_links
        else 0.0
    )
    min_link = min(linked_counts, default=0)
    max_link = max(linked_counts, default=0)
    anchor_counts = [anchor_reads.get(record_id, 0) for record_id in record_ids]
    unique_counts = [unique_kmers.get(record_id, 0) for record_id in record_ids]
    core_record_ids = sorted(record_id for record_id in record_ids if record_id in core_records)
    variable_record_ids = sorted(record_id for record_id in record_ids if record_id not in core_records)
    variable_distance = (
        abs(len(variable_record_ids) - target_variable_records)
        if target_variable_records > 0
        else 0
    )
    connected = graph_connected(record_ids, [pair for pair in pairs if pair_support.get(pair, 0) > 0])
    linked_fraction = linked_pairs / len(pairs) if pairs else 1.0
    score = total_links + (1000 if connected else 0) + (100 * min_link) + (10 * linked_pairs)
    unique_sum = sum(unique_counts)
    shape = sequence_shape_features(record_ids, records, min_pack_overlap_bases)
    selection_score = (
        score
        - (unique_kmer_sum_penalty * unique_sum)
        + (overlap_path_score_bonus * shape["max_overlap_path_records"])
        + (containment_score_bonus * shape["contained_record_pairs"])
        - (external_link_penalty * external_links)
        + (internal_link_fraction_bonus * internal_link_fraction)
        + (core_record_score_bonus * len(core_record_ids))
        - (variable_target_penalty * variable_distance)
    )
    return {
        "pack_id": "",
        "output_gene": output_gene,
        "pack_record_count": str(len(record_ids)),
        "pack_records": ",".join(record_ids),
        "effective_pack_record_count": str(len(record_ids)),
        "effective_pack_records": ",".join(record_ids),
        "dropped_shared_records": "",
        "selected_pack_max_prior_kmer_jaccard": "0",
        "record_pairs": str(len(pairs)),
        "linked_record_pairs": str(linked_pairs),
        "linked_record_pair_fraction": fmt(linked_fraction),
        "total_pair_link_reads": str(total_links),
        "external_pair_link_reads": str(external_links),
        "internal_pair_link_fraction": fmt(internal_link_fraction),
        "min_pair_link_reads": str(min_link),
        "max_pair_link_reads": str(max_link),
        "mean_pair_link_reads": fmt(mean(linked_counts)),
        "mean_record_anchor_reads": fmt(mean(anchor_counts)),
        "min_record_anchor_reads": str(min(anchor_counts, default=0)),
        "group_unique_kmers_sum": str(unique_sum),
        "group_unique_kmers_min": str(min(unique_counts, default=0)),
        "core_record_count": str(len(core_record_ids)),
        "core_records": ",".join(core_record_ids),
        "variable_record_count": str(len(variable_record_ids)),
        "variable_records": ",".join(variable_record_ids),
        "contained_record_pairs": str(shape["contained_record_pairs"]),
        "terminal_overlap_edges": str(shape["terminal_overlap_edges"]),
        "max_terminal_overlap_bases": str(shape["max_terminal_overlap_bases"]),
        "max_overlap_path_records": str(shape["max_overlap_path_records"]),
        "overlap_path_fraction": fmt(shape["overlap_path_fraction"]),
        "stitch_member_count": "0",
        "selection_score": fmt(selection_score),
        "score": fmt(score),
        "status": "ok" if connected else "disconnected",
    }


def candidate_sort_key(row: dict[str, str], args: argparse.Namespace) -> tuple[float, int, int, int, float, str]:
    if (
        args.unique_kmer_sum_penalty > 0.0
        or args.overlap_path_score_bonus > 0.0
        or args.containment_score_bonus > 0.0
        or args.external_link_penalty > 0.0
        or args.internal_link_fraction_bonus > 0.0
        or args.core_record_score_bonus > 0.0
        or args.variable_target_penalty > 0.0
        or args.candidate_core_records_per_group > 0
    ):
        return (
            -as_float(row["selection_score"]),
            -as_int(row["min_pair_link_reads"]),
            -as_int(row["total_pair_link_reads"]),
            -as_int(row["pack_record_count"]),
            -as_float(row["linked_record_pair_fraction"]),
            row["pack_records"],
        )
    return (
        0.0,
        -as_int(row["pack_record_count"]),
        -as_int(row["min_pair_link_reads"]),
        -as_int(row["total_pair_link_reads"]),
        -as_float(row["linked_record_pair_fraction"]),
        row["pack_records"],
    )


def group_unique_kmer_counts(
    record_ids: list[str],
    records: dict[str, dict[str, str]],
    k: int,
) -> dict[str, int]:
    record_kmers = {record_id: kmers(records[record_id]["seq"], k) for record_id in record_ids}
    out: dict[str, int] = {}
    for record_id, kmers_ in record_kmers.items():
        other_kmers = set().union(
            *(other for other_id, other in record_kmers.items() if other_id != record_id)
        )
        out[record_id] = len(kmers_ - other_kmers)
    return out


def select_core_records(
    record_ids: list[str],
    pair_support: dict[tuple[str, str], int],
    anchor_reads: dict[str, int],
    count: int,
) -> set[str]:
    if count <= 0:
        return set()
    degree = {record_id: 0 for record_id in record_ids}
    for (left, right), support in pair_support.items():
        if left in degree:
            degree[left] += support
        if right in degree:
            degree[right] += support
    ranked = sorted(
        record_ids,
        key=lambda record_id: (
            -anchor_reads.get(record_id, 0),
            -degree.get(record_id, 0),
            record_id,
        ),
    )
    return set(ranked[: min(count, len(ranked))])


def select_candidate_consensus_core_records(
    candidates: list[dict[str, str]],
    count: int,
    min_fraction: float,
) -> set[str]:
    if count <= 0 or not candidates:
        return set()
    occurrence: dict[str, int] = defaultdict(int)
    total_score: dict[str, float] = defaultdict(float)
    for row in candidates:
        records = row["pack_records"].split(",") if row["pack_records"] else []
        score = as_float(row["score"])
        for record_id in records:
            occurrence[record_id] += 1
            total_score[record_id] += score
    min_count = max(1, int(len(candidates) * min_fraction + 0.999999))
    ranked = sorted(
        (
            record_id
            for record_id, seen in occurrence.items()
            if seen >= min_count
        ),
        key=lambda record_id: (
            -occurrence[record_id],
            -total_score[record_id],
            record_id,
        ),
    )
    return set(ranked[: min(count, len(ranked))])


def apply_core_features_to_candidate(
    row: dict[str, str],
    core_records: set[str],
    args: argparse.Namespace,
) -> None:
    record_ids = row["pack_records"].split(",") if row["pack_records"] else []
    core_record_ids = sorted(record_id for record_id in record_ids if record_id in core_records)
    variable_record_ids = sorted(record_id for record_id in record_ids if record_id not in core_records)
    previous_core_count = as_int(row.get("core_record_count", "0"))
    previous_variable_count = as_int(row.get("variable_record_count", str(len(record_ids))))
    previous_variable_distance = (
        abs(previous_variable_count - args.target_variable_records)
        if args.target_variable_records > 0
        else 0
    )
    variable_distance = (
        abs(len(variable_record_ids) - args.target_variable_records)
        if args.target_variable_records > 0
        else 0
    )
    selection_score = as_float(row["selection_score"])
    selection_score -= args.core_record_score_bonus * previous_core_count
    selection_score += args.variable_target_penalty * previous_variable_distance
    selection_score += args.core_record_score_bonus * len(core_record_ids)
    selection_score -= args.variable_target_penalty * variable_distance
    row["core_record_count"] = str(len(core_record_ids))
    row["core_records"] = ",".join(core_record_ids)
    row["variable_record_count"] = str(len(variable_record_ids))
    row["variable_records"] = ",".join(variable_record_ids)
    row["selection_score"] = fmt(selection_score)


def assign_effective_selected_pack_records(
    selected: list[dict[str, str]],
    args: argparse.Namespace,
) -> int:
    seen: set[str] = set()
    dropped = 0
    for row in selected:
        records = row["pack_records"].split(",") if row["pack_records"] else []
        if args.drop_selected_shared_records:
            effective = [record_id for record_id in records if record_id not in seen]
            if not effective and records:
                effective = [records[0]]
            dropped_records = [record_id for record_id in records if record_id not in effective]
        else:
            effective = records
            dropped_records = []
        seen.update(effective)
        dropped += len(dropped_records)
        row["effective_pack_record_count"] = str(len(effective))
        row["effective_pack_records"] = ",".join(effective)
        row["dropped_shared_records"] = ",".join(dropped_records)
    return dropped


def filter_selected_by_pack_kmer_jaccard(
    selected: list[dict[str, str]],
    records: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> int:
    previous_pack_kmers: list[set[str]] = []
    filtered = 0
    for row in selected:
        if row["status"] != "ok":
            continue
        record_ids = (
            row["effective_pack_records"].split(",")
            if row["effective_pack_records"]
            else []
        )
        pack_kmers = set().union(
            *(kmers(records[record_id]["seq"], args.k) for record_id in record_ids)
        )
        max_prior_jaccard = max(
            (jaccard(pack_kmers, prior_kmers) for prior_kmers in previous_pack_kmers),
            default=0.0,
        )
        row["selected_pack_max_prior_kmer_jaccard"] = fmt(max_prior_jaccard)
        if max_prior_jaccard > args.max_selected_pack_kmer_jaccard:
            row["status"] = "selection_pack_kmer_jaccard_filtered"
            filtered += 1
            continue
        previous_pack_kmers.append(pack_kmers)
    return filtered


def stitch_selected_pack_rows(
    output_gene: str,
    selected: list[dict[str, str]],
    pair_support: dict[tuple[str, str], int],
    records: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> tuple[list[dict[str, str]], int]:
    if len(selected) < 2:
        return [], 0
    adjacency: dict[int, set[int]] = {idx: set() for idx in range(len(selected))}
    edge_links: dict[tuple[int, int], int] = {}
    for left_idx, right_idx in itertools.combinations(range(len(selected)), 2):
        links = selected_pack_pair_links(selected[left_idx], selected[right_idx], pair_support)
        if links >= args.min_selected_pack_stitch_links:
            adjacency[left_idx].add(right_idx)
            adjacency[right_idx].add(left_idx)
            edge_links[(left_idx, right_idx)] = links

    stitch_rows: list[dict[str, str]] = []
    stitched_members = 0
    seen: set[int] = set()
    for idx in range(len(selected)):
        if idx in seen:
            continue
        stack = [idx]
        component: list[int] = []
        seen.add(idx)
        while stack:
            cur = stack.pop()
            component.append(cur)
            for nxt in sorted(adjacency[cur]):
                if nxt not in seen:
                    seen.add(nxt)
                    stack.append(nxt)
        if len(component) < 2:
            continue
        component = sorted(component)
        member_rows = [selected[member_idx] for member_idx in component]
        record_ids = ordered_unique_record_ids(member_rows)
        if len(record_ids) < args.min_effective_pack_records:
            continue
        stitch_links = sum(
            edge_links.get(tuple(sorted((left_idx, right_idx))), 0)
            for left_idx, right_idx in itertools.combinations(component, 2)
        )
        stitch_row = make_stitched_pack_row(
            output_gene,
            member_rows,
            record_ids,
            stitch_links,
            records,
            args,
        )
        if (
            as_int(stitch_row["terminal_overlap_edges"])
            < args.min_selected_pack_stitch_overlap_edges
        ):
            stitch_row["status"] = "stitch_overlap_filtered"
            stitch_rows.append(stitch_row)
            continue
        stitch_rows.append(stitch_row)
        stitched_members += len(member_rows)
        for row in member_rows:
            row["status"] = "stitched_member"
    return stitch_rows, stitched_members


def selected_pack_pair_links(
    left: dict[str, str],
    right: dict[str, str],
    pair_support: dict[tuple[str, str], int],
) -> int:
    left_records = (
        left["effective_pack_records"].split(",")
        if left["effective_pack_records"]
        else []
    )
    right_records = (
        right["effective_pack_records"].split(",")
        if right["effective_pack_records"]
        else []
    )
    links = 0
    for left_record in left_records:
        for right_record in right_records:
            if left_record == right_record:
                continue
            links += pair_support.get(tuple(sorted((left_record, right_record))), 0)
    return links


def ordered_unique_record_ids(rows: list[dict[str, str]]) -> list[str]:
    out: list[str] = []
    seen: set[str] = set()
    for row in rows:
        for record_id in row["effective_pack_records"].split(","):
            if record_id and record_id not in seen:
                seen.add(record_id)
                out.append(record_id)
    return out


def make_stitched_pack_row(
    output_gene: str,
    member_rows: list[dict[str, str]],
    record_ids: list[str],
    stitch_links: int,
    records: dict[str, dict[str, str]],
    args: argparse.Namespace,
) -> dict[str, str]:
    linked_pairs = max(0, len(member_rows) - 1)
    member_pack_records = ";".join(row["pack_records"] for row in member_rows)
    shape = sequence_shape_features(record_ids, records, args.min_pack_overlap_bases)
    return {
        "pack_id": "",
        "output_gene": output_gene,
        "pack_record_count": str(len(record_ids)),
        "pack_records": ",".join(record_ids),
        "effective_pack_record_count": str(len(record_ids)),
        "effective_pack_records": ",".join(record_ids),
        "dropped_shared_records": member_pack_records,
        "selected_pack_max_prior_kmer_jaccard": fmt(
            max(
                as_float(row.get("selected_pack_max_prior_kmer_jaccard", "0"))
                for row in member_rows
            )
        ),
        "record_pairs": str(linked_pairs),
        "linked_record_pairs": str(linked_pairs),
        "linked_record_pair_fraction": "1",
        "total_pair_link_reads": str(stitch_links),
        "external_pair_link_reads": "0",
        "internal_pair_link_fraction": "1",
        "min_pair_link_reads": str(stitch_links),
        "max_pair_link_reads": str(stitch_links),
        "mean_pair_link_reads": fmt(stitch_links),
        "mean_record_anchor_reads": fmt(
            mean(as_float(row["mean_record_anchor_reads"]) for row in member_rows)
        ),
        "min_record_anchor_reads": str(
            min(as_int(row["min_record_anchor_reads"]) for row in member_rows)
        ),
        "group_unique_kmers_sum": str(
            sum(as_int(row["group_unique_kmers_sum"]) for row in member_rows)
        ),
        "group_unique_kmers_min": str(
            min(as_int(row["group_unique_kmers_min"]) for row in member_rows)
        ),
        "core_record_count": "0",
        "core_records": "",
        "variable_record_count": str(len(record_ids)),
        "variable_records": ",".join(record_ids),
        "contained_record_pairs": str(shape["contained_record_pairs"]),
        "terminal_overlap_edges": str(shape["terminal_overlap_edges"]),
        "max_terminal_overlap_bases": str(shape["max_terminal_overlap_bases"]),
        "max_overlap_path_records": str(shape["max_overlap_path_records"]),
        "overlap_path_fraction": fmt(shape["overlap_path_fraction"]),
        "selection_score": fmt(
            sum(as_float(row["selection_score"]) for row in member_rows) + stitch_links
        ),
        "score": fmt(sum(as_float(row["score"]) for row in member_rows) + stitch_links),
        "stitch_member_count": str(len(member_rows)),
        "status": "ok",
    }


def candidate_external_pair_links(
    record_ids: list[str],
    group_record_ids: list[str],
    pair_support: dict[tuple[str, str], int],
) -> int:
    candidate = set(record_ids)
    external = [record_id for record_id in group_record_ids if record_id not in candidate]
    total = 0
    for candidate_record in candidate:
        for external_record in external:
            total += pair_support.get(tuple(sorted((candidate_record, external_record))), 0)
    return total


def sequence_shape_features(
    record_ids: list[str],
    records: dict[str, dict[str, str]],
    min_overlap_bases: int,
) -> dict[str, float | int]:
    adjacency: dict[str, set[str]] = {record_id: set() for record_id in record_ids}
    contained_pairs = 0
    overlap_edges = 0
    max_overlap = 0
    for left_id, right_id in itertools.combinations(record_ids, 2):
        left = records[left_id]["seq"]
        right = records[right_id]["seq"]
        if left in right or right in left:
            contained_pairs += 1
        forward_overlap = suffix_prefix_overlap(left, right, min_overlap_bases)
        reverse_overlap = suffix_prefix_overlap(right, left, min_overlap_bases)
        if forward_overlap:
            adjacency[left_id].add(right_id)
            overlap_edges += 1
            max_overlap = max(max_overlap, forward_overlap)
        if reverse_overlap:
            adjacency[right_id].add(left_id)
            overlap_edges += 1
            max_overlap = max(max_overlap, reverse_overlap)

    longest_path = longest_simple_path_records(record_ids, adjacency)
    return {
        "contained_record_pairs": contained_pairs,
        "terminal_overlap_edges": overlap_edges,
        "max_terminal_overlap_bases": max_overlap,
        "max_overlap_path_records": longest_path,
        "overlap_path_fraction": longest_path / len(record_ids) if record_ids else 0.0,
    }


def suffix_prefix_overlap(left: str, right: str, min_overlap_bases: int) -> int:
    limit = min(len(left), len(right))
    for overlap in range(limit, min_overlap_bases - 1, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def longest_simple_path_records(record_ids: list[str], adjacency: dict[str, set[str]]) -> int:
    if not record_ids:
        return 0
    best = 1

    def visit(record_id: str, seen: set[str]) -> None:
        nonlocal best
        best = max(best, len(seen))
        for next_id in adjacency.get(record_id, set()):
            if next_id not in seen:
                visit(next_id, seen | {next_id})

    for record_id in record_ids:
        visit(record_id, {record_id})
    return best


def graph_connected(record_ids: list[str], linked_pairs: list[tuple[str, str]]) -> bool:
    if not record_ids:
        return False
    parent = {record_id: record_id for record_id in record_ids}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra = find(a)
        rb = find(b)
        if ra != rb:
            parent[rb] = ra

    for left, right in linked_pairs:
        union(left, right)
    return len({find(record_id) for record_id in record_ids}) == 1


def anchored_records(
    read: str,
    record_kmers: dict[str, set[str]],
    k: int,
    min_anchor_kmers: int,
) -> set[str]:
    read_kmers = kmers(read, k)
    return {
        record_id
        for record_id, target_kmers in record_kmers.items()
        if len(read_kmers & target_kmers) >= min_anchor_kmers
    }


def group_records(records: dict[str, dict[str, str]]) -> dict[str, list[str]]:
    groups: dict[str, list[str]] = defaultdict(list)
    for record_id, record in records.items():
        groups[record["gene"]].append(record_id)
    return dict(groups)


def next_isoform_indices(records: dict[str, dict[str, str]]) -> dict[str, int]:
    next_index: dict[str, int] = {}
    for record in records.values():
        gene = record["gene"]
        isoform = int(record["isoform"]) if record["isoform"].isdigit() else 0
        next_index[gene] = max(next_index.get(gene, 1), isoform + 1)
    return next_index


def jaccard(left: set[str], right: set[str]) -> float:
    return len(left & right) / len(left | right) if left or right else 0.0


def read_pairs(left: Path, right: Path | None, scan_revcomp: bool) -> list[tuple[str, str]]:
    if right:
        pairs = [
            (left_read.upper(), right_read.upper())
            for left_read, right_read in zip(read_fastx(left), read_fastx(right), strict=False)
        ]
    else:
        pairs = [(read.upper(), "") for read in read_fastx(left)]
    if scan_revcomp:
        pairs = pairs + [(revcomp(left_read), revcomp(right_read)) for left_read, right_read in pairs]
    return pairs


def read_fasta(path: Path) -> dict[str, dict[str, str]]:
    records: dict[str, dict[str, str]] = {}
    header: str | None = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    add_record(records, header, parts)
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header is not None:
        add_record(records, header, parts)
    return records


def add_record(records: dict[str, dict[str, str]], header: str, parts: list[str]) -> None:
    name = header.split()[0]
    match = ID_RE.match(name)
    records[name] = {
        "name": name,
        "header": header,
        "seq": "".join(parts).upper(),
        "gene": match.group("gene") if match else name,
        "isoform": match.group("isoform") if match else "",
    }


def write_fasta(path: Path, records: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record['header']}\n")
            seq = record["seq"]
            for offset in range(0, len(seq), 80):
                handle.write(seq[offset : offset + 80] + "\n")


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def kmers(seq: str, k: int) -> set[str]:
    seq = seq.upper()
    if len(seq) < k:
        return set()
    return {
        seq[idx : idx + k]
        for idx in range(0, len(seq) - k + 1)
        if set(seq[idx : idx + k]) <= {"A", "C", "G", "T"}
    }


def revcomp(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1]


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


if __name__ == "__main__":
    raise SystemExit(main())
