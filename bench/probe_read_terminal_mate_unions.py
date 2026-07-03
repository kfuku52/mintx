#!/usr/bin/env python3
"""Probe exact superstring unions between read-terminal rows and mate records."""

from __future__ import annotations

import argparse
import csv
import statistics
from collections import Counter, defaultdict
from pathlib import Path


MATE_SPECS = {
    "source_max_shared": (
        "source_max_same_component_shared_record_idx",
        "source_max_same_component_shared_record_path",
        "source_max_same_component_shared_bases",
        "source_max_same_component_shared_fraction",
    ),
    "sequence_after_max_shared": (
        "sequence_after_max_same_component_shared_record_idx",
        "sequence_after_max_same_component_shared_record_path",
        "sequence_after_max_same_component_shared_bases",
        "sequence_after_max_same_component_shared_fraction",
    ),
    "sequence_after_terminal_shared": (
        "sequence_after_terminal_same_component_shared_record_idx",
        "sequence_after_terminal_same_component_shared_record_path",
        "sequence_after_terminal_same_component_shared_bases",
        "sequence_after_terminal_same_component_shared_fraction",
    ),
    "extension_shared": (
        "extension_same_component_shared_record_idx",
        "extension_same_component_shared_record_path",
        "extension_same_component_shared_bases",
        "extension_same_component_shared_fraction",
    ),
}

DEFAULT_MATE_KINDS = list(MATE_SPECS)

COMPONENT_MATE_SCAN_KINDS = [
    "none",
    "terminal_path",
    "one_ended_terminal",
    "any_shared",
    "all",
]

CANDIDATE_FIELDS = [
    "candidate_id",
    "label",
    "source",
    "component_fasta",
    "mate_kind",
    "alignment_mode",
    "candidate_status",
    "union_mode",
    "applied_id",
    "record_idx",
    "record_path",
    "component_id",
    "step",
    "side",
    "mate_record_idx",
    "mate_record_id",
    "mate_record_path",
    "path_relation",
    "path_shared_units",
    "path_source_unique_units",
    "path_mate_unique_units",
    "path_one_ended_branch_risk",
    "path_one_ended_divergence_units",
    "source_bases",
    "mate_bases",
    "mate_shared_bases",
    "mate_shared_fraction",
    "offset_bases",
    "source_anchor_start",
    "mate_anchor_start",
    "anchor_bases",
    "overlap_bases",
    "added_bases",
    "candidate_bases",
    "candidate_contains_component_records",
    "candidate_contains_component_bases",
    "candidate_contains_component_record_ids",
    "candidate_contains_extra_component_records",
    "candidate_contains_extra_component_bases",
    "candidate_contains_extra_component_record_ids",
    "candidate_bridge_evidence_bases",
    "candidate_contains_component_anchor_score",
    "candidate_contains_extra_anchor_score",
    "candidate_sequence",
]

SUMMARY_FIELDS = [
    "label",
    "source",
    "component_fasta",
    "mate_kind",
    "alignment_mode",
    "candidate_status",
    "rows",
    "fasta_records",
    "path_relation_majority",
    "path_relation_counts",
    "path_mate_extends_source_rows",
    "path_source_extends_mate_rows",
    "path_one_ended_terminal_rows",
    "path_shared_prefix_rows",
    "path_shared_suffix_rows",
    "path_one_ended_branch_risk_rows",
    "path_one_ended_divergence_units_median",
    "path_one_ended_divergence_units_max",
    "path_internal_variant_rows",
    "path_terminal_overlap_rows",
    "overlap_bases_min",
    "overlap_bases_median",
    "overlap_bases_max",
    "anchor_bases_median",
    "added_bases_median",
    "candidate_bases_median",
    "candidate_contains_component_records_median",
    "candidate_contains_component_records_max",
    "candidate_contains_extra_component_records_median",
    "candidate_contains_extra_component_records_max",
    "candidate_bridge_evidence_bases_median",
    "candidate_bridge_evidence_bases_max",
    "candidate_contains_component_anchor_score_median",
    "candidate_contains_component_anchor_score_max",
    "candidate_contains_extra_anchor_score_median",
    "candidate_contains_extra_anchor_score_max",
]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=(
            "Construct exact superstring candidates between final "
            "read-terminal applied sequence_after rows and their concrete "
            "same-component mate records."
        )
    )
    parser.add_argument(
        "applied_tsvs",
        nargs="+",
        help="applied TSV path, or LABEL=PATH to control output labels",
    )
    parser.add_argument(
        "--component-fasta",
        action="append",
        required=True,
        help=(
            "component FASTA containing MinTx_cp records; may be repeated and may "
            "use LABEL=PATH for label-specific inputs"
        ),
    )
    parser.add_argument("--out", required=True, help="candidate TSV output")
    parser.add_argument("--fasta-out", help="optional FASTA for union candidates")
    parser.add_argument("--summary-out", help="optional candidate-status summary TSV")
    parser.add_argument("--min-overlap", type=int, default=25)
    parser.add_argument(
        "--alignment-mode",
        choices=["terminal", "offset", "anchor"],
        default="terminal",
        help=(
            "terminal requires suffix/prefix overlap; offset allows any exact "
            "ungapped source/mate offset whose overlap is fully compatible; "
            "anchor splices source and mate around their best exact shared anchor"
        ),
    )
    parser.add_argument(
        "--mate-kind",
        action="append",
        choices=sorted(MATE_SPECS) + ["all"],
        default=[],
        help=(
            "mate relation to probe; may be repeated. Defaults to all non-exact "
            "same-component sharing relations."
        ),
    )
    parser.add_argument(
        "--fasta-include-contained",
        action="store_true",
        help="also write source/mate containment rows to FASTA",
    )
    parser.add_argument(
        "--component-mate-scan",
        choices=COMPONENT_MATE_SCAN_KINDS,
        default="none",
        help=(
            "optionally scan component FASTA records as additional mate "
            "candidates. one_ended_terminal keeps terminal path relations plus "
            "shared_prefix/shared_suffix records, which can expose partial "
            "extension worklists missed by the precomputed mate columns."
        ),
    )
    parser.add_argument(
        "--require-path-relation",
        choices=[
            "any",
            "mate_extends_source",
            "source_extends_mate",
            "terminal_extension",
            "terminal_overlap",
            "terminal_extension_or_overlap",
            "non_internal_variant",
        ],
        default="any",
        help=(
            "truth-free source/mate path relation required before sequence union "
            "probing; filtered rows are retained with candidate_status="
            "path_relation_filtered"
        ),
    )
    args = parser.parse_args()

    if args.min_overlap < 0:
        parser.error("--min-overlap must be non-negative")

    selected_kinds = selected_mate_kinds(args.mate_kind)
    component_fastas = read_component_fasta_specs(args.component_fasta)

    grouped: list[tuple[str, Path, Path, list[dict[str, str]]]] = []
    all_rows: list[dict[str, str]] = []
    for spec in args.applied_tsvs:
        label, path = parse_input_spec(spec)
        component_path, component_records, component_record_paths = component_records_for_label(
            label, component_fastas
        )
        rows = read_applied_tsv(path, label)
        annotate_record_groups(rows)
        candidates = probe_rows(
            rows,
            path,
            component_path,
            component_records,
            component_record_paths,
            selected_kinds,
            args.min_overlap,
            args.alignment_mode,
            args.require_path_relation,
            args.component_mate_scan,
        )
        grouped.append((label, path, component_path, candidates))
        all_rows.extend(candidates)

    write_candidates(Path(args.out), all_rows)
    if args.fasta_out:
        write_candidate_fasta(
            Path(args.fasta_out),
            all_rows,
            include_contained=args.fasta_include_contained,
        )
    if args.summary_out:
        write_summary(Path(args.summary_out), grouped, args.fasta_include_contained)
    return 0


def selected_mate_kinds(raw_kinds: list[str]) -> list[str]:
    if not raw_kinds or "all" in raw_kinds:
        return DEFAULT_MATE_KINDS
    selected = []
    for kind in raw_kinds:
        if kind not in selected:
            selected.append(kind)
    return selected


def parse_input_spec(spec: str) -> tuple[str, Path]:
    if "=" in spec:
        label, raw_path = spec.split("=", 1)
        if label and raw_path:
            return label, Path(raw_path)
    path = Path(spec)
    return path.stem, path


def read_component_fasta_specs(
    specs: list[str],
) -> tuple[
    dict[str, tuple[Path, dict[str, str], dict[str, str]]],
    tuple[Path, dict[str, str], dict[str, str]] | None,
]:
    labeled: dict[str, tuple[Path, dict[str, str], dict[str, str]]] = {}
    fallback: tuple[Path, dict[str, str], dict[str, str]] | None = None
    for spec in specs:
        label, path = parse_input_spec(spec)
        records, record_paths = read_fasta(path)
        if "=" in spec:
            labeled[label] = (path, records, record_paths)
        else:
            fallback = (path, records, record_paths)
    return labeled, fallback


def component_records_for_label(
    label: str,
    component_fastas: tuple[
        dict[str, tuple[Path, dict[str, str], dict[str, str]]],
        tuple[Path, dict[str, str], dict[str, str]] | None,
    ],
) -> tuple[Path, dict[str, str], dict[str, str]]:
    labeled, fallback = component_fastas
    if label in labeled:
        return labeled[label]
    if fallback is not None:
        return fallback
    raise ValueError(f"missing --component-fasta for label {label!r}")


def read_applied_tsv(path: Path, label: str) -> list[dict[str, str]]:
    rows = []
    with path.open(newline="") as handle:
        for idx, row in enumerate(csv.DictReader(handle, delimiter="\t"), start=1):
            row = dict(row)
            row["label"] = label
            row["source"] = str(path)
            row["applied_id"] = f"{safe_id(label)}_rta{idx}"
            row["applied_is_final_step"] = "0"
            rows.append(row)
    return rows


def annotate_record_groups(rows: list[dict[str, str]]) -> None:
    groups: dict[tuple[str, str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        groups[
            (
                row.get("label", ""),
                row.get("source", ""),
                row.get("record_idx", ""),
                row.get("component_id", ""),
            )
        ].append(row)
    for group_rows in groups.values():
        max_step = max(parse_int(row.get("step", "0")) for row in group_rows)
        for row in group_rows:
            row["applied_is_final_step"] = (
                "1" if parse_int(row.get("step", "0")) == max_step else "0"
            )


def probe_rows(
    rows: list[dict[str, str]],
    source: Path,
    component_path: Path,
    component_records: dict[str, str],
    component_record_paths: dict[str, str],
    mate_kinds: list[str],
    min_overlap: int,
    alignment_mode: str,
    required_path_relation: str,
    component_mate_scan: str,
) -> list[dict[str, str]]:
    candidates = []
    seen_ids: Counter[str] = Counter()
    final_rows = [row for row in rows if row.get("applied_is_final_step") == "1"]
    for row in final_rows:
        source_seq = normalize_seq(row.get("sequence_after", ""))
        for mate_kind in mate_kinds:
            idx_field, path_field, bases_field, fraction_field = MATE_SPECS[mate_kind]
            mate_idx = row.get(idx_field, "")
            mate_path = row.get(path_field, "")
            path_relation = mate_path_relation(row.get("record_path", ""), mate_path)
            if not mate_idx and not mate_path:
                candidates.append(
                    candidate_row(
                        row,
                        source,
                        component_path,
                        mate_kind,
                        alignment_mode,
                        "missing_mate",
                        "",
                        0,
                        mate_idx,
                        mate_path,
                        "",
                        source_seq,
                        "",
                        row.get(bases_field, ""),
                        row.get(fraction_field, ""),
                        "",
                        "",
                        "",
                        0,
                        0,
                        "",
                        path_relation,
                        component_records,
                        seen_ids,
                    )
                )
                continue
            mate_id = component_record_id(mate_idx)
            mate_seq = normalize_seq(component_records.get(mate_id, ""))
            if not mate_seq:
                candidates.append(
                    candidate_row(
                        row,
                        source,
                        component_path,
                        mate_kind,
                        alignment_mode,
                        "mate_record_missing",
                        "",
                        0,
                        mate_idx,
                        mate_path,
                        mate_id,
                        source_seq,
                        "",
                        row.get(bases_field, ""),
                        row.get(fraction_field, ""),
                        "",
                        "",
                        "",
                        0,
                        0,
                        "",
                        path_relation,
                        component_records,
                        seen_ids,
                    )
                )
                continue
            if not path_relation_allowed(path_relation.relation, required_path_relation):
                candidates.append(
                    candidate_row(
                        row,
                        source,
                        component_path,
                        mate_kind,
                        alignment_mode,
                        "path_relation_filtered",
                        "",
                        0,
                        mate_idx,
                        mate_path,
                        mate_id,
                        source_seq,
                        mate_seq,
                        row.get(bases_field, ""),
                        row.get(fraction_field, ""),
                        "",
                        "",
                        "",
                        0,
                        0,
                        "",
                        path_relation,
                        component_records,
                        seen_ids,
                    )
                )
                continue
            unions = exact_superstrings(
                source_seq,
                mate_seq,
                min_overlap,
                alignment_mode,
            )
            if not unions:
                best_overlap = best_exact_overlap(
                    source_seq,
                    mate_seq,
                    alignment_mode,
                )
                candidates.append(
                    candidate_row(
                        row,
                        source,
                        component_path,
                        mate_kind,
                        alignment_mode,
                        f"no_{alignment_mode}_overlap",
                        "",
                        0,
                        mate_idx,
                        mate_path,
                        mate_id,
                        source_seq,
                        mate_seq,
                        row.get(bases_field, ""),
                        row.get(fraction_field, ""),
                        "",
                        "",
                        "",
                        best_overlap,
                        0,
                        "",
                        path_relation,
                        component_records,
                        seen_ids,
                    )
                )
                continue
            for union in unions:
                candidates.append(
                    candidate_row(
                        row,
                        source,
                        component_path,
                        mate_kind,
                        alignment_mode,
                        union.status,
                        union.mode,
                        union.offset,
                        mate_idx,
                        mate_path,
                        mate_id,
                        source_seq,
                        mate_seq,
                        row.get(bases_field, ""),
                        row.get(fraction_field, ""),
                        union.source_anchor_start,
                        union.mate_anchor_start,
                        union.anchor_bases,
                        union.overlap,
                        len(union.sequence) - len(source_seq),
                        union.sequence,
                        path_relation,
                        component_records,
                        seen_ids,
                    )
                )
        if component_mate_scan != "none":
            source_id = component_record_id(row.get("record_idx", ""))
            for mate_id, mate_seq in component_records.items():
                if mate_id == source_id:
                    continue
                mate_path = component_record_paths.get(mate_id, "")
                path_relation = mate_path_relation(row.get("record_path", ""), mate_path)
                if not component_mate_scan_relation_allowed(
                    path_relation,
                    component_mate_scan,
                ):
                    continue
                unions = exact_superstrings(
                    source_seq,
                    mate_seq,
                    min_overlap,
                    alignment_mode,
                )
                if not unions:
                    best_overlap = best_exact_overlap(
                        source_seq,
                        mate_seq,
                        alignment_mode,
                    )
                    candidates.append(
                        candidate_row(
                            row,
                            source,
                            component_path,
                            f"component_{component_mate_scan}_scan",
                            alignment_mode,
                            f"no_{alignment_mode}_overlap",
                            "",
                            0,
                            component_record_idx(mate_id),
                            mate_path,
                            mate_id,
                            source_seq,
                            mate_seq,
                            "",
                            "",
                            "",
                            "",
                            "",
                            best_overlap,
                            0,
                            "",
                            path_relation,
                            component_records,
                            seen_ids,
                        )
                    )
                    continue
                for union in unions:
                    candidates.append(
                        candidate_row(
                            row,
                            source,
                            component_path,
                            f"component_{component_mate_scan}_scan",
                            alignment_mode,
                            union.status,
                            union.mode,
                            union.offset,
                            component_record_idx(mate_id),
                            mate_path,
                            mate_id,
                            source_seq,
                            mate_seq,
                            "",
                            "",
                            union.source_anchor_start,
                            union.mate_anchor_start,
                            union.anchor_bases,
                            union.overlap,
                            len(union.sequence) - len(source_seq),
                            union.sequence,
                            path_relation,
                            component_records,
                            seen_ids,
                        )
                    )
    return candidates


class Union:
    def __init__(
        self,
        status: str,
        mode: str,
        offset: int,
        overlap: int,
        sequence: str,
        source_anchor_start: str = "",
        mate_anchor_start: str = "",
        anchor_bases: str = "",
    ):
        self.status = status
        self.mode = mode
        self.offset = offset
        self.overlap = overlap
        self.sequence = sequence
        self.source_anchor_start = source_anchor_start
        self.mate_anchor_start = mate_anchor_start
        self.anchor_bases = anchor_bases


def exact_superstrings(
    source_seq: str, mate_seq: str, min_overlap: int, alignment_mode: str
) -> list[Union]:
    if not source_seq or not mate_seq:
        return []
    if mate_seq in source_seq:
        offset = source_seq.find(mate_seq)
        return [
            Union(
                "source_contains_mate",
                "source_contains_mate",
                offset,
                len(mate_seq),
                source_seq,
            )
        ]
    if source_seq in mate_seq:
        return [
            Union(
                "mate_contains_source",
                "mate_contains_source",
                -mate_seq.find(source_seq),
                len(source_seq),
                mate_seq,
            )
        ]
    if alignment_mode == "offset":
        union = best_exact_offset_superstring(source_seq, mate_seq, min_overlap)
        return [union] if union is not None else []
    if alignment_mode == "anchor":
        return exact_anchor_splices(source_seq, mate_seq, min_overlap)

    unions = []
    source_mate_overlap = suffix_prefix_overlap(source_seq, mate_seq)
    if source_mate_overlap >= min_overlap:
        unions.append(
            Union(
                "union_candidate",
                "source_then_mate",
                len(source_seq) - source_mate_overlap,
                source_mate_overlap,
                source_seq + mate_seq[source_mate_overlap:],
            )
        )
    mate_source_overlap = suffix_prefix_overlap(mate_seq, source_seq)
    if mate_source_overlap >= min_overlap:
        union_seq = mate_seq + source_seq[mate_source_overlap:]
        if all(union.sequence != union_seq for union in unions):
            unions.append(
                Union(
                    "union_candidate",
                    "mate_then_source",
                    -len(mate_seq) + mate_source_overlap,
                    mate_source_overlap,
                    union_seq,
                )
            )
    return unions


class Anchor:
    def __init__(self, source_start: int, mate_start: int, length: int):
        self.source_start = source_start
        self.mate_start = mate_start
        self.length = length


def exact_anchor_splices(
    source_seq: str, mate_seq: str, min_anchor: int
) -> list[Union]:
    anchor = best_exact_anchor(source_seq, mate_seq, min_anchor)
    if anchor is None:
        return []
    anchor_seq = source_seq[anchor.source_start : anchor.source_start + anchor.length]
    raw_candidates = [
        (
            "source_left_mate_right",
            source_seq[: anchor.source_start]
            + anchor_seq
            + mate_seq[anchor.mate_start + anchor.length :],
        ),
        (
            "mate_left_source_right",
            mate_seq[: anchor.mate_start]
            + anchor_seq
            + source_seq[anchor.source_start + anchor.length :],
        ),
    ]
    unions = []
    seen_sequences = set()
    for mode, sequence in raw_candidates:
        if sequence in seen_sequences:
            continue
        seen_sequences.add(sequence)
        status = (
            "anchor_union_candidate"
            if len(sequence) > len(source_seq)
            else "anchor_nonextension"
        )
        unions.append(
            Union(
                status,
                mode,
                anchor.source_start - anchor.mate_start,
                anchor.length,
                sequence,
                str(anchor.source_start),
                str(anchor.mate_start),
                str(anchor.length),
            )
        )
    return unions


def best_exact_anchor(
    source_seq: str, mate_seq: str, min_anchor: int
) -> Anchor | None:
    if min_anchor <= 0:
        min_anchor = 1
    if len(source_seq) < min_anchor or len(mate_seq) < min_anchor:
        return None
    source_index: dict[str, list[int]] = defaultdict(list)
    for source_start in range(0, len(source_seq) - min_anchor + 1):
        source_index[source_seq[source_start : source_start + min_anchor]].append(
            source_start
        )
    best: Anchor | None = None
    for mate_start in range(0, len(mate_seq) - min_anchor + 1):
        seed = mate_seq[mate_start : mate_start + min_anchor]
        for source_start in source_index.get(seed, []):
            anchor = extended_anchor(source_seq, mate_seq, source_start, mate_start)
            if best is None or anchor_rank(anchor) > anchor_rank(best):
                best = anchor
    return best


def extended_anchor(
    source_seq: str, mate_seq: str, source_seed_start: int, mate_seed_start: int
) -> Anchor:
    left = 0
    while (
        source_seed_start - left - 1 >= 0
        and mate_seed_start - left - 1 >= 0
        and source_seq[source_seed_start - left - 1]
        == mate_seq[mate_seed_start - left - 1]
    ):
        left += 1
    right = 0
    while (
        source_seed_start + right < len(source_seq)
        and mate_seed_start + right < len(mate_seq)
        and source_seq[source_seed_start + right] == mate_seq[mate_seed_start + right]
    ):
        right += 1
    return Anchor(
        source_seed_start - left,
        mate_seed_start - left,
        left + right,
    )


def anchor_rank(anchor: Anchor) -> tuple[int, int, int]:
    return (anchor.length, -abs(anchor.source_start - anchor.mate_start), -anchor.source_start)


def best_exact_offset_superstring(
    source_seq: str, mate_seq: str, min_overlap: int
) -> Union | None:
    best: Union | None = None
    min_offset = -len(mate_seq) + min_overlap
    max_offset = len(source_seq) - min_overlap
    for offset in range(min_offset, max_offset + 1):
        overlap = compatible_offset_overlap(source_seq, mate_seq, offset)
        if overlap < min_overlap:
            continue
        sequence = offset_union_sequence(source_seq, mate_seq, offset)
        mode = "offset_mate_starts_at_source"
        candidate = Union(
            "union_candidate",
            mode,
            offset,
            overlap,
            sequence,
        )
        if best is None or union_rank(candidate) > union_rank(best):
            best = candidate
    return best


def union_rank(union: Union) -> tuple[int, int, int]:
    return (union.overlap, -len(union.sequence), -abs(union.offset))


def compatible_offset_overlap(source_seq: str, mate_seq: str, offset: int) -> int:
    source_start = max(0, offset)
    source_end = min(len(source_seq), offset + len(mate_seq))
    overlap = source_end - source_start
    if overlap <= 0:
        return 0
    mate_start = source_start - offset
    mate_end = mate_start + overlap
    if source_seq[source_start:source_end] != mate_seq[mate_start:mate_end]:
        return 0
    return overlap


def offset_union_sequence(source_seq: str, mate_seq: str, offset: int) -> str:
    start = min(0, offset)
    end = max(len(source_seq), offset + len(mate_seq))
    parts = []
    for pos in range(start, end):
        if 0 <= pos < len(source_seq):
            parts.append(source_seq[pos])
        else:
            parts.append(mate_seq[pos - offset])
    return "".join(parts)


def best_exact_overlap(source_seq: str, mate_seq: str, alignment_mode: str) -> int:
    if alignment_mode == "terminal":
        return max(
            suffix_prefix_overlap(source_seq, mate_seq),
            suffix_prefix_overlap(mate_seq, source_seq),
        )
    min_offset = -len(mate_seq) + 1
    max_offset = len(source_seq) - 1
    return max(
        (
            compatible_offset_overlap(source_seq, mate_seq, offset)
            for offset in range(min_offset, max_offset + 1)
        ),
        default=0,
    )


def suffix_prefix_overlap(left: str, right: str) -> int:
    max_len = min(len(left), len(right))
    for size in range(max_len, 0, -1):
        if left[-size:] == right[:size]:
            return size
    return 0


class PathRelation:
    def __init__(
        self,
        relation: str,
        shared_units: float,
        source_unique_units: float,
        mate_unique_units: float,
    ):
        self.relation = relation
        self.shared_units = shared_units
        self.source_unique_units = source_unique_units
        self.mate_unique_units = mate_unique_units


def mate_path_relation(source_path: str, mate_path: str) -> PathRelation:
    source_units = parse_path_units(source_path)
    mate_units = parse_path_units(mate_path)
    shared_units = len(set(source_units) & set(mate_units))
    source_unique_units = len(set(source_units) - set(mate_units))
    mate_unique_units = len(set(mate_units) - set(source_units))
    relation = classify_path_relation(source_units, mate_units, shared_units)
    return PathRelation(
        relation,
        float(shared_units),
        float(source_unique_units),
        float(mate_unique_units),
    )


def parse_path_units(path: str) -> list[str]:
    return [unit.strip() for unit in path.split(",") if unit.strip()]


def classify_path_relation(
    source_units: list[str], mate_units: list[str], shared_units: int
) -> str:
    if not source_units or not mate_units:
        return "missing_path"
    if source_units == mate_units:
        return "identical"

    source_in_mate = contiguous_subsequence_start(source_units, mate_units)
    if source_in_mate is not None:
        return containing_path_relation(
            "mate_extends_source",
            source_in_mate,
            len(mate_units) - source_in_mate - len(source_units),
        )

    mate_in_source = contiguous_subsequence_start(mate_units, source_units)
    if mate_in_source is not None:
        return containing_path_relation(
            "source_extends_mate",
            mate_in_source,
            len(source_units) - mate_in_source - len(mate_units),
        )

    if (
        len(source_units) >= 2
        and len(mate_units) >= 2
        and source_units[0] == mate_units[0]
        and source_units[-1] == mate_units[-1]
    ):
        return "internal_variant_same_ends"

    source_mate_overlap = suffix_prefix_unit_overlap(source_units, mate_units)
    mate_source_overlap = suffix_prefix_unit_overlap(mate_units, source_units)
    if source_mate_overlap > 0 or mate_source_overlap > 0:
        if source_mate_overlap >= mate_source_overlap:
            return "source_then_mate_path_overlap"
        return "mate_then_source_path_overlap"

    if common_prefix_len(source_units, mate_units) > 0:
        return "shared_prefix"
    if common_suffix_len(source_units, mate_units) > 0:
        return "shared_suffix"
    if shared_units > 0:
        return "internal_shared"
    return "disjoint"


def containing_path_relation(prefix: str, left_extra: int, right_extra: int) -> str:
    if left_extra > 0 and right_extra > 0:
        return f"{prefix}_both"
    if left_extra > 0:
        return f"{prefix}_left"
    if right_extra > 0:
        return f"{prefix}_right"
    return "identical"


def contiguous_subsequence_start(needle: list[str], haystack: list[str]) -> int | None:
    if len(needle) > len(haystack):
        return None
    for start in range(0, len(haystack) - len(needle) + 1):
        if haystack[start : start + len(needle)] == needle:
            return start
    return None


def suffix_prefix_unit_overlap(left: list[str], right: list[str]) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, 0, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def common_prefix_len(left: list[str], right: list[str]) -> int:
    count = 0
    for left_unit, right_unit in zip(left, right):
        if left_unit != right_unit:
            break
        count += 1
    return count


def common_suffix_len(left: list[str], right: list[str]) -> int:
    count = 0
    for left_unit, right_unit in zip(reversed(left), reversed(right)):
        if left_unit != right_unit:
            break
        count += 1
    return count


def path_relation_allowed(relation: str, required: str) -> bool:
    if required == "any":
        return True
    if required == "mate_extends_source":
        return relation.startswith("mate_extends_source")
    if required == "source_extends_mate":
        return relation.startswith("source_extends_mate")
    if required == "terminal_extension":
        return relation.startswith("mate_extends_source") or relation.startswith(
            "source_extends_mate"
        )
    if required == "terminal_overlap":
        return relation in {
            "source_then_mate_path_overlap",
            "mate_then_source_path_overlap",
        }
    if required == "terminal_extension_or_overlap":
        return path_relation_allowed(
            relation, "terminal_extension"
        ) or path_relation_allowed(relation, "terminal_overlap")
    if required == "non_internal_variant":
        return relation != "internal_variant_same_ends"
    raise ValueError(f"unknown required path relation: {required}")


def component_mate_scan_relation_allowed(
    path_relation: PathRelation,
    scan_kind: str,
) -> bool:
    relation = path_relation.relation
    if scan_kind == "none":
        return False
    if scan_kind == "terminal_path":
        return path_relation_allowed(relation, "terminal_extension_or_overlap")
    if scan_kind == "one_ended_terminal":
        return path_relation_allowed(
            relation,
            "terminal_extension_or_overlap",
        ) or relation in {"shared_prefix", "shared_suffix"}
    if scan_kind == "any_shared":
        return path_relation.shared_units > 0
    if scan_kind == "all":
        return relation not in {"missing_path", "identical"}
    raise ValueError(f"unknown component mate scan kind: {scan_kind}")


def one_ended_branch_risk(path_relation: PathRelation) -> bool:
    return (
        path_relation.relation in {"shared_prefix", "shared_suffix"}
        and path_relation.source_unique_units > 0
        and path_relation.mate_unique_units > 0
    )


def one_ended_divergence_units(path_relation: PathRelation) -> float:
    if path_relation.relation not in {"shared_prefix", "shared_suffix"}:
        return 0.0
    return path_relation.source_unique_units + path_relation.mate_unique_units


def candidate_row(
    row: dict[str, str],
    source: Path,
    component_path: Path,
    mate_kind: str,
    alignment_mode: str,
    status: str,
    mode: str,
    offset_bases: int,
    mate_idx: str,
    mate_path: str,
    mate_id: str,
    source_seq: str,
    mate_seq: str,
    mate_shared_bases: str,
    mate_shared_fraction: str,
    source_anchor_start: str,
    mate_anchor_start: str,
    anchor_bases: str,
    overlap_bases: int,
    added_bases: int,
    candidate_sequence: str,
    path_relation: "PathRelation",
    component_records: dict[str, str],
    seen_ids: Counter[str],
) -> dict[str, str]:
    base_id = "_".join(
        safe_id(part)
        for part in [
            row.get("applied_id", ""),
            mate_kind,
            mate_id or "missing",
            mode or status,
        ]
        if part
    )
    seen_ids[base_id] += 1
    candidate_id = base_id if seen_ids[base_id] == 1 else f"{base_id}_{seen_ids[base_id]}"
    source_id = component_record_id(row.get("record_idx", ""))
    containment = candidate_containment_fields(
        candidate_sequence,
        component_records,
        {source_id, mate_id},
    )
    bridge_evidence_bases = candidate_bridge_evidence_bases(
        anchor_bases,
        overlap_bases,
        candidate_sequence,
    )
    containment_scores = candidate_containment_anchor_scores(
        containment,
        bridge_evidence_bases,
    )
    return {
        "candidate_id": candidate_id,
        "label": row.get("label", ""),
        "source": str(source),
        "component_fasta": str(component_path),
        "mate_kind": mate_kind,
        "alignment_mode": alignment_mode,
        "candidate_status": status,
        "union_mode": mode,
        "applied_id": row.get("applied_id", ""),
        "record_idx": row.get("record_idx", ""),
        "record_path": row.get("record_path", ""),
        "component_id": row.get("component_id", ""),
        "step": row.get("step", ""),
        "side": row.get("side", ""),
        "mate_record_idx": mate_idx,
        "mate_record_id": mate_id,
        "mate_record_path": mate_path,
        "path_relation": path_relation.relation,
        "path_shared_units": format_optional_float(path_relation.shared_units),
        "path_source_unique_units": format_optional_float(
            path_relation.source_unique_units
        ),
        "path_mate_unique_units": format_optional_float(path_relation.mate_unique_units),
        "path_one_ended_branch_risk": str(
            int(one_ended_branch_risk(path_relation))
        ),
        "path_one_ended_divergence_units": format_optional_float(
            one_ended_divergence_units(path_relation)
        ),
        "source_bases": str(len(source_seq)),
        "mate_bases": str(len(mate_seq)),
        "mate_shared_bases": mate_shared_bases,
        "mate_shared_fraction": mate_shared_fraction,
        "offset_bases": str(offset_bases),
        "source_anchor_start": source_anchor_start,
        "mate_anchor_start": mate_anchor_start,
        "anchor_bases": anchor_bases,
        "overlap_bases": str(overlap_bases),
        "added_bases": str(added_bases),
        "candidate_bases": str(len(candidate_sequence)) if candidate_sequence else "",
        **containment,
        "candidate_bridge_evidence_bases": str(bridge_evidence_bases),
        **containment_scores,
        "candidate_sequence": candidate_sequence,
    }


def candidate_bridge_evidence_bases(
    anchor_bases: str,
    overlap_bases: int,
    candidate_sequence: str,
) -> int:
    if not candidate_sequence:
        return 0
    return max(parse_int(anchor_bases), overlap_bases)


def candidate_containment_anchor_scores(
    containment: dict[str, str],
    bridge_evidence_bases: int,
) -> dict[str, str]:
    return {
        "candidate_contains_component_anchor_score": str(
            parse_int(containment["candidate_contains_component_records"])
            * bridge_evidence_bases
        ),
        "candidate_contains_extra_anchor_score": str(
            parse_int(containment["candidate_contains_extra_component_records"])
            * bridge_evidence_bases
        ),
    }


def candidate_containment_fields(
    candidate_sequence: str,
    component_records: dict[str, str],
    excluded_record_ids: set[str],
) -> dict[str, str]:
    if not candidate_sequence:
        return {
            "candidate_contains_component_records": "0",
            "candidate_contains_component_bases": "0",
            "candidate_contains_component_record_ids": "",
            "candidate_contains_extra_component_records": "0",
            "candidate_contains_extra_component_bases": "0",
            "candidate_contains_extra_component_record_ids": "",
        }
    contained = [
        (record_id, sequence)
        for record_id, sequence in sorted(component_records.items())
        if sequence and sequence in candidate_sequence
    ]
    extra = [
        (record_id, sequence)
        for record_id, sequence in contained
        if record_id not in excluded_record_ids
    ]
    return {
        "candidate_contains_component_records": str(len(contained)),
        "candidate_contains_component_bases": str(sum(len(sequence) for _, sequence in contained)),
        "candidate_contains_component_record_ids": ",".join(record_id for record_id, _ in contained),
        "candidate_contains_extra_component_records": str(len(extra)),
        "candidate_contains_extra_component_bases": str(sum(len(sequence) for _, sequence in extra)),
        "candidate_contains_extra_component_record_ids": ",".join(record_id for record_id, _ in extra),
    }


def component_record_idx(record_id: str) -> str:
    if record_id.startswith("MinTx_cp"):
        return record_id[len("MinTx_cp") :]
    return ""


def write_candidates(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=CANDIDATE_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow({field: row.get(field, "") for field in CANDIDATE_FIELDS})


def write_candidate_fasta(
    path: Path, rows: list[dict[str, str]], include_contained: bool
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for row in rows:
            sequence = row.get("candidate_sequence", "")
            if not sequence:
                continue
            if not include_contained and not fasta_candidate(row):
                continue
            header = [
                row["candidate_id"],
                f"label={row['label']}",
                f"mate_kind={row['mate_kind']}",
                f"alignment_mode={row['alignment_mode']}",
                f"candidate_status={row['candidate_status']}",
                f"union_mode={row['union_mode']}",
                f"applied_id={row['applied_id']}",
                f"record_idx={row['record_idx']}",
                f"component_id={row['component_id']}",
                f"mate_record_id={row['mate_record_id']}",
                f"path_relation={row['path_relation']}",
                f"offset_bases={row['offset_bases']}",
                f"source_anchor_start={row['source_anchor_start']}",
                f"mate_anchor_start={row['mate_anchor_start']}",
                f"anchor_bases={row['anchor_bases']}",
                f"overlap_bases={row['overlap_bases']}",
                f"added_bases={row['added_bases']}",
            ]
            handle.write(">" + " ".join(header) + "\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def fasta_candidate(row: dict[str, str]) -> bool:
    return row.get("candidate_status") in {
        "union_candidate",
        "anchor_union_candidate",
    }


def write_summary(
    path: Path,
    grouped: list[tuple[str, Path, Path, list[dict[str, str]]]],
    include_contained: bool,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SUMMARY_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for label, source, component_path, rows in grouped:
            for (alignment_mode, mate_kind, status), status_rows in status_groups(rows):
                writer.writerow(
                    summarize_status_rows(
                        label,
                        source,
                        component_path,
                        alignment_mode,
                        mate_kind,
                        status,
                        status_rows,
                        include_contained,
                    )
                )


def status_groups(
    rows: list[dict[str, str]]
) -> list[tuple[tuple[str, str, str], list[dict[str, str]]]]:
    groups: dict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        groups[
            (
                row.get("alignment_mode", ""),
                row.get("mate_kind", ""),
                row.get("candidate_status", ""),
            )
        ].append(row)
    return sorted(groups.items())


def summarize_status_rows(
    label: str,
    source: Path,
    component_path: Path,
    alignment_mode: str,
    mate_kind: str,
    status: str,
    rows: list[dict[str, str]],
    include_contained: bool,
) -> dict[str, str]:
    fasta_rows = [
        row
        for row in rows
        if row.get("candidate_sequence")
        and (
            include_contained
            or fasta_candidate(row)
        )
    ]
    path_relation_counts = Counter(row.get("path_relation", "") for row in rows)
    return {
        "label": label,
        "source": str(source),
        "component_fasta": str(component_path),
        "alignment_mode": alignment_mode,
        "mate_kind": mate_kind,
        "candidate_status": status,
        "rows": str(len(rows)),
        "fasta_records": str(len(fasta_rows)),
        "path_relation_majority": majority_count_key(path_relation_counts),
        "path_relation_counts": format_counter(path_relation_counts),
        "path_mate_extends_source_rows": str(
            sum(
                row.get("path_relation", "").startswith("mate_extends_source")
                for row in rows
            )
        ),
        "path_source_extends_mate_rows": str(
            sum(
                row.get("path_relation", "").startswith("source_extends_mate")
                for row in rows
            )
        ),
        "path_one_ended_terminal_rows": str(
            sum(
                row.get("path_relation", "") in {"shared_prefix", "shared_suffix"}
                for row in rows
            )
        ),
        "path_shared_prefix_rows": str(path_relation_counts.get("shared_prefix", 0)),
        "path_shared_suffix_rows": str(path_relation_counts.get("shared_suffix", 0)),
        "path_one_ended_branch_risk_rows": str(
            sum(parse_int(row.get("path_one_ended_branch_risk", "0")) for row in rows)
        ),
        "path_one_ended_divergence_units_median": format_optional_float(
            median_float(rows, "path_one_ended_divergence_units")
        ),
        "path_one_ended_divergence_units_max": format_optional_float(
            max_float(rows, "path_one_ended_divergence_units")
        ),
        "path_internal_variant_rows": str(
            path_relation_counts.get("internal_variant_same_ends", 0)
        ),
        "path_terminal_overlap_rows": str(
            path_relation_counts.get("source_then_mate_path_overlap", 0)
            + path_relation_counts.get("mate_then_source_path_overlap", 0)
        ),
        "overlap_bases_min": format_optional_float(min_float(rows, "overlap_bases")),
        "overlap_bases_median": format_optional_float(
            median_float(rows, "overlap_bases")
        ),
        "overlap_bases_max": format_optional_float(max_float(rows, "overlap_bases")),
        "anchor_bases_median": format_optional_float(median_float(rows, "anchor_bases")),
        "added_bases_median": format_optional_float(median_float(rows, "added_bases")),
        "candidate_bases_median": format_optional_float(
            median_float(fasta_rows, "candidate_bases")
        ),
        "candidate_contains_component_records_median": format_optional_float(
            median_float(fasta_rows, "candidate_contains_component_records")
        ),
        "candidate_contains_component_records_max": format_optional_float(
            max_float(fasta_rows, "candidate_contains_component_records")
        ),
        "candidate_contains_extra_component_records_median": format_optional_float(
            median_float(fasta_rows, "candidate_contains_extra_component_records")
        ),
        "candidate_contains_extra_component_records_max": format_optional_float(
            max_float(fasta_rows, "candidate_contains_extra_component_records")
        ),
        "candidate_bridge_evidence_bases_median": format_optional_float(
            median_float(fasta_rows, "candidate_bridge_evidence_bases")
        ),
        "candidate_bridge_evidence_bases_max": format_optional_float(
            max_float(fasta_rows, "candidate_bridge_evidence_bases")
        ),
        "candidate_contains_component_anchor_score_median": format_optional_float(
            median_float(fasta_rows, "candidate_contains_component_anchor_score")
        ),
        "candidate_contains_component_anchor_score_max": format_optional_float(
            max_float(fasta_rows, "candidate_contains_component_anchor_score")
        ),
        "candidate_contains_extra_anchor_score_median": format_optional_float(
            median_float(fasta_rows, "candidate_contains_extra_anchor_score")
        ),
        "candidate_contains_extra_anchor_score_max": format_optional_float(
            max_float(fasta_rows, "candidate_contains_extra_anchor_score")
        ),
    }


def read_fasta(path: Path) -> tuple[dict[str, str], dict[str, str]]:
    records: dict[str, list[str]] = {}
    paths: dict[str, str] = {}
    current: str | None = None
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:]
                current = header.split()[0]
                records[current] = []
                paths[current] = fasta_header_path(header)
            elif current is not None:
                records[current].append(normalize_seq(line))
    return {name: "".join(parts) for name, parts in records.items()}, paths


def fasta_header_path(header: str) -> str:
    for token in header.split():
        if token.startswith("path="):
            return token.split("=", 1)[1]
    return ""


def normalize_seq(seq: str) -> str:
    return "".join(base for base in seq.upper() if base in "ACGTN")


def component_record_id(record_idx: str) -> str:
    if record_idx == "":
        return ""
    return f"MinTx_cp{parse_int(record_idx) + 1}"


def parse_int(text: str) -> int:
    if text == "":
        return 0
    return int(float(text))


def float_values(rows: list[dict[str, str]], field: str) -> list[float]:
    values = []
    for row in rows:
        text = row.get(field, "")
        if text == "":
            continue
        values.append(float(text))
    return values


def min_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return min(values) if values else None


def median_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return statistics.median(values) if values else None


def max_float(rows: list[dict[str, str]], field: str) -> float | None:
    values = float_values(rows, field)
    return max(values) if values else None


def format_counter(counter: Counter[str]) -> str:
    return ";".join(f"{key}:{counter[key]}" for key in sorted(counter) if key)


def majority_count_key(counter: Counter[str]) -> str:
    if not counter:
        return ""
    return sorted(counter.items(), key=lambda item: (-item[1], item[0]))[0][0]


def format_optional_float(value: float | None) -> str:
    if value is None:
        return ""
    return f"{value:.6f}"


def safe_id(value: str) -> str:
    safe = []
    for char in value:
        safe.append(char if char.isalnum() or char in "_.-" else "_")
    return "".join(safe).strip("_") or "readterm_union"


if __name__ == "__main__":
    raise SystemExit(main())
