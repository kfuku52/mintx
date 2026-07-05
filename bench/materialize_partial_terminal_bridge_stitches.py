#!/usr/bin/env python3
"""Materialize exact suffix-prefix stitches from bridge records to terminal records."""

from __future__ import annotations

import argparse
import csv
from collections import Counter
from dataclasses import dataclass
from pathlib import Path

from probe_partial_terminal_walk_extensions import (
    FastaRecord,
    read_fasta,
    write_tsv,
)


STITCH_FIELDS = [
    "stitch_id",
    "status",
    "label",
    "gene_id",
    "transcripts",
    "guard_roles",
    "source_bridge",
    "source_component_record",
    "source_orientation",
    "stitch_order",
    "source_bases",
    "target_terminal",
    "target_component_record",
    "target_bases",
    "target_pair_window_count",
    "target_pair_support",
    "target_exact_boundary_pair_support",
    "target_boundary_kmers",
    "overlap_bases",
    "stitched_bases",
    "stitch_sequence",
    "terminal_contained_in_stitch",
    "materialization_ready",
    "selected",
    "materialized_record",
    "selection_reason",
]

SUMMARY_FIELDS = [
    "label",
    "input_bridge_rows",
    "terminal_rows",
    "bridge_segments",
    "terminal_segments",
    "candidate_pairs",
    "ready_stitch_rows",
    "selected_stitch_rows",
    "no_overlap_rows",
    "dropped_component_records",
    "replay_records",
    "replay_bases",
    "min_overlap",
    "max_overlap",
    "allow_pair_supported_terminal_rows",
    "min_terminal_exact_boundary_pair_support",
    "allow_cross_label_terminal_rows",
    "allow_reverse_complement_bridge_stitches",
    "allow_terminal_first_stitches",
    "allow_chain_status_bridges",
    "chain_status_bridge_rows",
    "drop_source_bridges",
    "drop_terminal_records",
    "terminal_drop_policy",
    "terminal_contained_stitch_rows",
    "terminal_dropped_records",
    "selected_bridges",
    "bridge_fasta",
    "terminal_pair_windows",
    "component_fasta",
    "out",
    "selected_out",
    "fasta_out",
    "drop_list_out",
    "replay_out",
]


@dataclass(frozen=True)
class BridgeSegment:
    bridge_id: str
    component_record: str
    seq: str
    label: str
    gene_id: str
    transcripts: str
    guard_roles: str


@dataclass(frozen=True)
class TerminalSegment:
    terminal_id: str
    component_record: str
    seq: str
    label: str
    gene_id: str
    transcripts: str
    guard_roles: str
    pair_window_count: int
    pair_support: int
    exact_boundary_pair_support: int
    boundary_kmers: str


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--selected-bridges", required=True, type=Path)
    parser.add_argument("--bridge-fasta", required=True, type=Path)
    parser.add_argument("--terminal-pair-windows", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--label")
    parser.add_argument("--side", choices=["left", "right", "both"], default="both")
    parser.add_argument("--min-overlap", type=int, default=6)
    parser.add_argument("--max-overlap", type=int, default=340)
    parser.add_argument(
        "--allow-pair-supported-terminal-rows",
        action="store_true",
        help=(
            "allow terminal rows with exact-boundary pair support even when "
            "guard_roles does not include safe"
        ),
    )
    parser.add_argument(
        "--min-terminal-exact-boundary-pair-support",
        type=int,
        default=1,
        help=(
            "minimum exact_boundary_pair_support required by "
            "--allow-pair-supported-terminal-rows"
        ),
    )
    parser.add_argument(
        "--allow-cross-label-terminal-rows",
        action="store_true",
        help=(
            "allow selected bridges and terminal rows with different labels to "
            "pair when their gene_id matches"
        ),
    )
    parser.add_argument(
        "--allow-reverse-complement-bridge-stitches",
        action="store_true",
        help="also try the reverse-complement bridge sequence when probing stitches",
    )
    parser.add_argument(
        "--allow-terminal-first-stitches",
        action="store_true",
        help="also try terminal->bridge order instead of only bridge->terminal",
    )
    parser.add_argument(
        "--allow-chain-status-bridges",
        action="store_true",
        help=(
            "also accept mate-chain rows from materialize_partial_terminal_mate_chains.py; "
            "their output_id is used as the bridge record id when materialized_record is absent"
        ),
    )
    parser.add_argument("--drop-source-bridges", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--drop-terminal-records", action="store_true")
    parser.add_argument(
        "--terminal-drop-policy",
        choices=["retain", "always", "contained"],
        default="retain",
        help=(
            "terminal replay handling: retain terminal records, always drop selected "
            "target terminals, or drop only when the selected stitch contains the "
            "entire terminal sequence"
        ),
    )
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument("--fasta-out", type=Path)
    parser.add_argument("--drop-list-out", type=Path)
    parser.add_argument("--replay-out", type=Path)
    args = parser.parse_args()

    if args.min_overlap <= 0:
        parser.error("--min-overlap must be positive")
    if args.max_overlap < args.min_overlap:
        parser.error("--max-overlap must be at least --min-overlap")
    if args.min_terminal_exact_boundary_pair_support < 0:
        parser.error("--min-terminal-exact-boundary-pair-support must be non-negative")

    component_records = read_fasta(args.component_fasta)
    bridge_rows = filtered_bridge_rows(read_tsv(args.selected_bridges), args)
    terminal_rows = filtered_terminal_rows(read_tsv(args.terminal_pair_windows), args)
    bridge_records = {record.name: record for record in read_fasta(args.bridge_fasta)}
    bridges = build_bridge_segments(bridge_rows, bridge_records, component_records)
    terminals = build_terminal_segments(terminal_rows, component_records)
    rows = probe_stitches(bridges, terminals, args)
    rows.sort(key=row_sort_key)
    for index, row in enumerate(rows, start=1):
        row["stitch_id"] = f"partial_terminal_bridge_stitch_candidate_{index}"

    used_materialized_names = {record.name for record in component_records}
    used_materialized_names.update(bridge_records)
    selected = select_rows(rows, used_materialized_names)
    materialized = materialized_records(selected)
    terminal_drop_policy = "always" if args.drop_terminal_records else args.terminal_drop_policy
    drops = dropped_component_records(selected, args.drop_source_bridges, terminal_drop_policy)
    replay_records = replay_output_records(component_records, drops, materialized)

    write_tsv(args.out, rows, STITCH_FIELDS)
    if args.selected_out:
        write_tsv(args.selected_out, selected, STITCH_FIELDS)
    if args.fasta_out:
        write_fasta_records(args.fasta_out, materialized)
    if args.drop_list_out:
        write_drop_list(args.drop_list_out, drops)
    if args.replay_out:
        write_fasta_records(args.replay_out, replay_records)
    write_tsv(
        args.summary_out,
        [
            summary_row(
                bridge_rows,
                terminal_rows,
                bridges,
                terminals,
                rows,
                selected,
                drops,
                replay_records if args.replay_out else [],
                terminal_drop_policy,
                args,
            )
        ],
        SUMMARY_FIELDS,
    )
    return 0


def filtered_bridge_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    out = []
    for row in rows:
        if not bridge_row_is_ready(row, args):
            continue
        if row.get("selected", "true") != "true":
            continue
        if args.label and row.get("label", "") != args.label:
            continue
        out.append(row)
    return out


def bridge_row_is_ready(row: dict[str, str], args: argparse.Namespace) -> bool:
    if row.get("materialization_ready") == "true":
        return True
    return bool(
        args.allow_chain_status_bridges
        and bridge_record_id(row)
        and row.get("status", "") in {"chained", "unchained"}
    )


def filtered_terminal_rows(rows: list[dict[str, str]], args: argparse.Namespace) -> list[dict[str, str]]:
    out = []
    for row in rows:
        if row.get("status") != "terminal_pair_window_candidate":
            continue
        if args.label and row.get("label", "") != args.label:
            continue
        if args.side != "both" and row.get("terminal_side", "") != args.side:
            continue
        if row.get("record_orientation", "+") != "+":
            continue
        if not terminal_row_is_allowed(row, args):
            continue
        out.append(row)
    return out


def terminal_row_is_allowed(row: dict[str, str], args: argparse.Namespace) -> bool:
    if has_role(row.get("guard_roles", ""), "safe"):
        return True
    if not args.allow_pair_supported_terminal_rows:
        return False
    return (
        parse_int(row.get("exact_boundary_pair_support", "0"))
        >= args.min_terminal_exact_boundary_pair_support
    )


def build_bridge_segments(
    rows: list[dict[str, str]],
    bridge_records: dict[str, FastaRecord],
    component_records: list[FastaRecord],
) -> list[BridgeSegment]:
    segments: list[BridgeSegment] = []
    for row in rows:
        bridge_id = bridge_record_id(row)
        bridge = bridge_records.get(bridge_id)
        component = find_component_record(component_records, bridge_id)
        if bridge is None and component is None:
            continue
        seq = (component or bridge).seq
        segments.append(
            BridgeSegment(
                bridge_id=bridge_id,
                component_record=component.name if component else bridge_id,
                seq=seq,
                label=row.get("label", ""),
                gene_id=row.get("gene_id", ""),
                transcripts=row.get("transcripts", ""),
                guard_roles=row.get("guard_roles", ""),
            )
        )
    return segments


def bridge_record_id(row: dict[str, str]) -> str:
    for field in ("materialized_record", "output_id", "bridge_id"):
        value = row.get(field, "")
        if value:
            return value
    return ""


def build_terminal_segments(
    rows: list[dict[str, str]],
    component_records: list[FastaRecord],
) -> list[TerminalSegment]:
    grouped: dict[tuple[str, str, str], list[dict[str, str]]] = {}
    for row in rows:
        key = (row.get("label", ""), row.get("gene_id", ""), row.get("terminal_record", ""))
        grouped.setdefault(key, []).append(row)

    segments: list[TerminalSegment] = []
    for (label, gene_id, terminal_id), group in grouped.items():
        component = find_component_record(component_records, terminal_id)
        if component is None:
            continue
        segments.append(
            TerminalSegment(
                terminal_id=terminal_id,
                component_record=component.name,
                seq=component.seq,
                label=label,
                gene_id=gene_id,
                transcripts=join_ordered(row.get("transcript", "") for row in group),
                guard_roles=join_ordered(
                    role
                    for row in group
                    for role in row.get("guard_roles", "").split(";")
                    if role
                ),
                pair_window_count=len(group),
                pair_support=max(parse_int(row.get("pair_support", "0")) for row in group),
                exact_boundary_pair_support=max(
                    parse_int(row.get("exact_boundary_pair_support", "0"))
                    for row in group
                ),
                boundary_kmers=join_ordered(row.get("boundary_kmer", "") for row in group),
            )
        )
    return segments


def probe_stitches(
    bridges: list[BridgeSegment],
    terminals: list[TerminalSegment],
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for bridge in bridges:
        for terminal in terminals:
            if bridge.gene_id != terminal.gene_id:
                continue
            if (
                bridge.label != terminal.label
                and not args.allow_cross_label_terminal_rows
            ):
                continue
            rows.extend(probe_stitches_for_pair(bridge, terminal, args))
    return rows


def probe_stitches_for_pair(
    bridge: BridgeSegment,
    terminal: TerminalSegment,
    args: argparse.Namespace,
) -> list[dict[str, str]]:
    bridge_sequences = [("+", bridge.seq)]
    if args.allow_reverse_complement_bridge_stitches:
        bridge_sequences.append(("-", reverse_complement(bridge.seq)))

    rows: list[dict[str, str]] = []
    for orientation, bridge_sequence in bridge_sequences:
        rows.append(
            probe_stitch(
                bridge,
                terminal,
                orientation,
                "bridge_to_terminal",
                bridge_sequence,
                terminal.seq,
                args,
            )
        )
        if args.allow_terminal_first_stitches:
            rows.append(
                probe_stitch(
                    bridge,
                    terminal,
                    orientation,
                    "terminal_to_bridge",
                    terminal.seq,
                    bridge_sequence,
                    args,
                )
            )
    return rows


def probe_stitch(
    bridge: BridgeSegment,
    terminal: TerminalSegment,
    source_orientation: str,
    stitch_order: str,
    first_sequence: str,
    second_sequence: str,
    args: argparse.Namespace,
) -> dict[str, str]:
    overlap = suffix_prefix_overlap(first_sequence, second_sequence, args.min_overlap)
    ready = args.min_overlap <= overlap <= args.max_overlap
    sequence = first_sequence + second_sequence[overlap:] if ready else ""
    terminal_contained = ready and terminal.seq in sequence
    status = "micro_overlap_stitch" if ready else "no_micro_overlap"
    return {
        "stitch_id": "",
        "status": status,
        "label": bridge.label,
        "gene_id": bridge.gene_id,
        "transcripts": join_ordered([bridge.transcripts, terminal.transcripts]),
        "guard_roles": join_ordered([bridge.guard_roles, terminal.guard_roles]),
        "source_bridge": bridge.bridge_id,
        "source_component_record": bridge.component_record,
        "source_orientation": source_orientation,
        "stitch_order": stitch_order,
        "source_bases": str(len(bridge.seq)),
        "target_terminal": terminal.terminal_id,
        "target_component_record": terminal.component_record,
        "target_bases": str(len(terminal.seq)),
        "target_pair_window_count": str(terminal.pair_window_count),
        "target_pair_support": str(terminal.pair_support),
        "target_exact_boundary_pair_support": str(
            terminal.exact_boundary_pair_support
        ),
        "target_boundary_kmers": terminal.boundary_kmers,
        "overlap_bases": str(overlap),
        "stitched_bases": str(len(sequence)),
        "stitch_sequence": sequence,
        "terminal_contained_in_stitch": "true" if terminal_contained else "false",
        "materialization_ready": "true" if ready else "false",
        "selected": "false",
        "materialized_record": "",
        "selection_reason": selection_reason(args, overlap) if ready else "",
    }


def select_rows(
    rows: list[dict[str, str]],
    used_materialized_names: set[str],
) -> list[dict[str, str]]:
    selected: list[dict[str, str]] = []
    used_sources: set[str] = set()
    next_index = 1
    for row in sorted(
        [row for row in rows if row.get("materialization_ready") == "true"],
        key=selection_sort_key,
    ):
        source = row.get("source_component_record", "")
        if source in used_sources:
            continue
        row["selected"] = "true"
        name, next_index = next_materialized_name(used_materialized_names, next_index)
        row["materialized_record"] = name
        selected.append(row)
        used_sources.add(source)
        used_materialized_names.add(name)
    return selected


def materialized_records(rows: list[dict[str, str]]) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    for row in rows:
        header = (
            f"{row['materialized_record']} len={row['stitched_bases']}"
            f" materialized_partial_terminal_bridge_stitch=true"
            f" label={row['label']}"
            f" gene_id={row['gene_id']}"
            f" source_bridge={row['source_component_record']}"
            f" source_orientation={row['source_orientation']}"
            f" stitch_order={row['stitch_order']}"
            f" target_terminal={row['target_component_record']}"
            f" target_exact_boundary_pair_support="
            f"{row['target_exact_boundary_pair_support']}"
            f" overlap_bases={row['overlap_bases']}"
        )
        records.append(FastaRecord(header, row["stitch_sequence"]))
    return records


def dropped_component_records(
    rows: list[dict[str, str]],
    drop_source_bridges: bool,
    terminal_drop_policy: str,
) -> set[str]:
    drops: set[str] = set()
    for row in rows:
        if drop_source_bridges:
            drops.add(row.get("source_component_record", ""))
        if should_drop_terminal(row, terminal_drop_policy):
            drops.add(row.get("target_component_record", ""))
    return {record for record in drops if record}


def should_drop_terminal(row: dict[str, str], terminal_drop_policy: str) -> bool:
    if terminal_drop_policy == "always":
        return True
    if terminal_drop_policy == "contained":
        return row.get("terminal_contained_in_stitch") == "true"
    return False


def replay_output_records(
    component_records: list[FastaRecord],
    drops: set[str],
    materialized: list[FastaRecord],
) -> list[FastaRecord]:
    return [record for record in component_records if record.name not in drops] + materialized


def summary_row(
    bridge_rows: list[dict[str, str]],
    terminal_rows: list[dict[str, str]],
    bridges: list[BridgeSegment],
    terminals: list[TerminalSegment],
    rows: list[dict[str, str]],
    selected: list[dict[str, str]],
    drops: set[str],
    replay_records: list[FastaRecord],
    terminal_drop_policy: str,
    args: argparse.Namespace,
) -> dict[str, str]:
    counts = Counter(row.get("status", "") for row in rows)
    return {
        "label": args.label or join_ordered(row.get("label", "") for row in bridge_rows),
        "input_bridge_rows": str(len(bridge_rows)),
        "terminal_rows": str(len(terminal_rows)),
        "bridge_segments": str(len(bridges)),
        "terminal_segments": str(len(terminals)),
        "candidate_pairs": str(len(rows)),
        "ready_stitch_rows": str(sum(row.get("materialization_ready") == "true" for row in rows)),
        "selected_stitch_rows": str(len(selected)),
        "no_overlap_rows": str(counts.get("no_micro_overlap", 0)),
        "dropped_component_records": str(len(drops)),
        "replay_records": str(len(replay_records) if replay_records else ""),
        "replay_bases": str(sum(len(record.seq) for record in replay_records)) if replay_records else "",
        "min_overlap": str(args.min_overlap),
        "max_overlap": str(args.max_overlap),
        "allow_pair_supported_terminal_rows": (
            "true" if args.allow_pair_supported_terminal_rows else "false"
        ),
        "min_terminal_exact_boundary_pair_support": str(
            args.min_terminal_exact_boundary_pair_support
        ),
        "allow_cross_label_terminal_rows": (
            "true" if args.allow_cross_label_terminal_rows else "false"
        ),
        "allow_reverse_complement_bridge_stitches": (
            "true" if args.allow_reverse_complement_bridge_stitches else "false"
        ),
        "allow_terminal_first_stitches": (
            "true" if args.allow_terminal_first_stitches else "false"
        ),
        "allow_chain_status_bridges": (
            "true" if args.allow_chain_status_bridges else "false"
        ),
        "chain_status_bridge_rows": str(
            sum(row.get("status", "") in {"chained", "unchained"} for row in bridge_rows)
        ),
        "drop_source_bridges": "true" if args.drop_source_bridges else "false",
        "drop_terminal_records": "true" if terminal_drop_policy == "always" else "false",
        "terminal_drop_policy": terminal_drop_policy,
        "terminal_contained_stitch_rows": str(
            sum(row.get("terminal_contained_in_stitch") == "true" for row in selected)
        ),
        "terminal_dropped_records": str(
            sum(should_drop_terminal(row, terminal_drop_policy) for row in selected)
        ),
        "selected_bridges": str(args.selected_bridges),
        "bridge_fasta": str(args.bridge_fasta),
        "terminal_pair_windows": str(args.terminal_pair_windows),
        "component_fasta": str(args.component_fasta),
        "out": str(args.out),
        "selected_out": str(args.selected_out or ""),
        "fasta_out": str(args.fasta_out or ""),
        "drop_list_out": str(args.drop_list_out or ""),
        "replay_out": str(args.replay_out or ""),
    }


def row_sort_key(row: dict[str, str]) -> tuple[int, int, int, str, str]:
    return (
        0 if row.get("materialization_ready") == "true" else 1,
        -parse_int(row.get("overlap_bases", "0")),
        -parse_int(row.get("stitched_bases", "0")),
        row.get("source_bridge", ""),
        row.get("target_terminal", ""),
    )


def selection_sort_key(row: dict[str, str]) -> tuple[int, int, str, str]:
    return (
        -parse_int(row.get("overlap_bases", "0")),
        -parse_int(row.get("stitched_bases", "0")),
        row.get("source_bridge", ""),
        row.get("target_terminal", ""),
    )


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return sequence.translate(table)[::-1].upper()


def suffix_prefix_overlap(left: str, right: str, min_overlap: int) -> int:
    max_overlap = min(len(left), len(right))
    for overlap in range(max_overlap, min_overlap - 1, -1):
        if left[-overlap:] == right[:overlap]:
            return overlap
    return 0


def selection_reason(args: argparse.Namespace, overlap: int) -> str:
    return (
        f"exact_suffix_prefix_overlap={overlap};"
        f"min_overlap>={args.min_overlap};max_overlap<={args.max_overlap};"
        "terminal_retained_by_default"
    )


def next_materialized_name(used_names: set[str], start_index: int) -> tuple[str, int]:
    index = start_index
    while True:
        name = f"partial_terminal_bridge_stitch_{index}"
        index += 1
        if name not in used_names:
            return name, index


def find_component_record(records: list[FastaRecord], wanted: str) -> FastaRecord | None:
    by_name = {record.name: record for record in records}
    if wanted in by_name:
        return by_name[wanted]
    suffix = "|" + wanted
    matches = [record for record in records if record.name.endswith(suffix)]
    if len(matches) == 1:
        return matches[0]
    matches = [record for record in records if record.name.endswith(wanted)]
    if len(matches) == 1:
        return matches[0]
    return None


def has_role(text: str, role: str) -> bool:
    return role in text.split(";")


def join_ordered(values) -> str:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        for part in str(value).split(";"):
            if part and part not in seen:
                seen.add(part)
                out.append(part)
    return ";".join(out)


def parse_int(raw: str) -> int:
    try:
        return int(float(raw))
    except ValueError:
        return 0


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def write_drop_list(path: Path, drops: set[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in sorted(drops):
            handle.write(record + "\n")


def write_fasta_records(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for offset in range(0, len(record.seq), 80):
                handle.write(record.seq[offset : offset + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
