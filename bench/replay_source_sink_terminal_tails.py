#!/usr/bin/env python3
"""Replay read-supported source-sink terminal tails onto component FASTA records."""

from __future__ import annotations

import argparse
import csv
import re
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


DEFAULT_HANDOFF_CLASSES = {"short_tail_read_pair"}
DEFAULT_STATUSES = {"selected_similar"}

SUMMARY_FIELDS = [
    "input_records",
    "handoff_rows",
    "support_rows",
    "joined_rows",
    "eligible_rows",
    "selected_rows",
    "applied_rows",
    "patched_records",
    "prefix_patches",
    "suffix_patches",
    "prefix_added_bases",
    "suffix_added_bases",
    "added_bases",
    "selected_bridge_reads_sum",
    "selected_bridge_reads_max",
    "selected_pair_rescued_rows",
    "selected_short_tail_rows",
    "rejected_rows",
    "rejected_missing_support",
    "rejected_bridge_support",
    "rejected_handoff_class",
    "rejected_status",
    "rejected_anchor",
    "rejected_tail_bases",
    "rejected_component",
    "rejected_side",
    "rejected_sequence_relation",
]

SELECTED_FIELDS = [
    "candidate_idx",
    "status",
    "record_idx",
    "record_name",
    "component_id",
    "path",
    "side",
    "added_bases",
    "tail_bases",
    "best_bridge_read_matches",
    "best_anchor",
    "handoff_class",
    "tail_sequence",
    "candidate_sequence",
    "sequence_after",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


@dataclass(frozen=True)
class ReplayCandidate:
    handoff: dict[str, str]
    support: dict[str, str]
    record_idx: int
    side: str
    added: str

    @property
    def candidate_idx(self) -> str:
        return self.handoff.get("candidate_idx", "")

    @property
    def added_bases(self) -> int:
        return len(self.added)

    @property
    def bridge_reads(self) -> int:
        return parse_int(self.support.get("best_bridge_read_matches", "0"))

    @property
    def best_anchor(self) -> int:
        return parse_int(self.support.get("best_anchor", "0"))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--handoff", required=True, type=Path)
    parser.add_argument("--read-support", required=True, type=Path)
    parser.add_argument("--component-fasta", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--selected-out", type=Path)
    parser.add_argument(
        "--status",
        action="append",
        default=[],
        help=(
            "eligible candidate status; defaults to selected_similar. "
            "May be repeated or comma-separated"
        ),
    )
    parser.add_argument(
        "--handoff-class",
        action="append",
        default=[],
        help=(
            "eligible handoff class; defaults to short_tail_read_pair. "
            "May be repeated or comma-separated"
        ),
    )
    parser.add_argument("--min-bridge-reads", type=int, default=1)
    parser.add_argument("--min-anchor", type=int, default=20)
    parser.add_argument("--min-tail-bases", type=int, default=1)
    parser.add_argument(
        "--max-tail-bases",
        type=int,
        default=0,
        help="maximum replayed tail length; zero disables the ceiling",
    )
    args = parser.parse_args()

    records = read_fasta(args.component_fasta)
    handoff_rows = read_tsv(args.handoff)
    support_rows = read_tsv(args.read_support)
    support_by_candidate = {
        row.get("candidate_idx", ""): row
        for row in support_rows
        if row.get("candidate_idx", "")
    }
    statuses = parse_csv_options(args.status) or DEFAULT_STATUSES
    handoff_classes = parse_csv_options(args.handoff_class) or DEFAULT_HANDOFF_CLASSES

    candidates: list[ReplayCandidate] = []
    rejected = Counter()
    for row in handoff_rows:
        support = support_by_candidate.get(row.get("candidate_idx", ""))
        if support is None:
            rejected["missing_support"] += 1
            continue
        candidate, reason = candidate_from_rows(
            row,
            support,
            records,
            statuses,
            handoff_classes,
            args,
        )
        if candidate is None:
            rejected[reason] += 1
        else:
            candidates.append(candidate)

    selected = select_candidates(candidates)
    patched = apply_candidates(records, selected)
    write_fasta(args.out, patched)
    if args.selected_out:
        write_selected(args.selected_out, records, selected)
    write_summary(
        args.summary_out,
        records,
        handoff_rows,
        support_rows,
        candidates,
        selected,
        rejected,
    )
    return 0


def parse_csv_options(values: list[str]) -> set[str]:
    return {
        item.strip()
        for value in values
        for item in value.split(",")
        if item.strip()
    }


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


def candidate_from_rows(
    handoff: dict[str, str],
    support: dict[str, str],
    records: list[FastaRecord],
    statuses: set[str],
    handoff_classes: set[str],
    args: argparse.Namespace,
) -> tuple[ReplayCandidate | None, str]:
    if handoff.get("status", "") not in statuses:
        return None, "status"
    if handoff.get("handoff_class", "") not in handoff_classes:
        return None, "handoff_class"
    if not parse_bool(support.get("bridge_read_supported", "")):
        return None, "bridge_support"
    if parse_int(support.get("best_bridge_read_matches", "0")) < args.min_bridge_reads:
        return None, "bridge_support"
    if parse_int(support.get("best_anchor", "0")) < args.min_anchor:
        return None, "anchor"
    tail = handoff.get("tail_sequence", "").upper()
    tail_bases = len(tail)
    if tail_bases < args.min_tail_bases:
        return None, "tail_bases"
    if args.max_tail_bases > 0 and tail_bases > args.max_tail_bases:
        return None, "tail_bases"
    side = handoff.get("tail_side", "")
    if side not in {"prefix", "suffix"}:
        return None, "side"
    record_idx = component_record_index(handoff, records)
    if record_idx is None:
        return None, "component"
    source = records[record_idx].seq
    candidate_sequence = handoff.get("candidate_sequence", "").upper()
    if side == "suffix" and candidate_sequence.startswith(source):
        added = candidate_sequence[len(source) :]
    elif side == "prefix" and candidate_sequence.endswith(source):
        added = candidate_sequence[: -len(source)] if source else candidate_sequence
    else:
        return None, "sequence_relation"
    if added != tail:
        return None, "sequence_relation"
    return (
        ReplayCandidate(
            handoff=handoff,
            support=support,
            record_idx=record_idx,
            side=side,
            added=added,
        ),
        "",
    )


def component_record_index(
    handoff: dict[str, str],
    records: list[FastaRecord],
) -> int | None:
    name = handoff.get("best_component_name", "")
    if name:
        for idx, record in enumerate(records):
            if record.name == name:
                return idx
    idx = parse_int(handoff.get("best_component_record_idx", "-1"))
    if 0 <= idx < len(records):
        return idx
    return None


def select_candidates(candidates: list[ReplayCandidate]) -> list[ReplayCandidate]:
    best: dict[tuple[int, str], ReplayCandidate] = {}
    for candidate in candidates:
        key = (candidate.record_idx, candidate.side)
        current = best.get(key)
        if current is None or candidate_rank(candidate) > candidate_rank(current):
            best[key] = candidate
    return sorted(best.values(), key=lambda item: (item.record_idx, item.side))


def candidate_rank(candidate: ReplayCandidate) -> tuple[int, int, int, str]:
    return (
        candidate.bridge_reads,
        candidate.added_bases,
        candidate.best_anchor,
        candidate.candidate_idx,
    )


def apply_candidates(
    records: list[FastaRecord],
    selected: list[ReplayCandidate],
) -> list[FastaRecord]:
    by_record: dict[int, dict[str, ReplayCandidate]] = {}
    for candidate in selected:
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
        out.append(FastaRecord(update_header(record.header, len(seq), prefix, suffix), seq))
    return out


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
        fields.append(f"source_sink_tail_replay_prefix={prefix.added_bases}")
        fields.append(f"source_sink_tail_replay_prefix_candidate={prefix.candidate_idx}")
    if suffix is not None:
        fields.append(f"source_sink_tail_replay_suffix={suffix.added_bases}")
        fields.append(f"source_sink_tail_replay_suffix_candidate={suffix.candidate_idx}")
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
    records: list[FastaRecord],
    selected: list[ReplayCandidate],
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle, fieldnames=SELECTED_FIELDS, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for candidate in selected:
            source = records[candidate.record_idx]
            row = {
                "candidate_idx": candidate.candidate_idx,
                "status": candidate.handoff.get("status", ""),
                "record_idx": str(candidate.record_idx),
                "record_name": source.name,
                "component_id": candidate.handoff.get("component_id", ""),
                "path": candidate.handoff.get("path", ""),
                "side": candidate.side,
                "added_bases": str(candidate.added_bases),
                "tail_bases": candidate.handoff.get("tail_bases", ""),
                "best_bridge_read_matches": candidate.support.get(
                    "best_bridge_read_matches", ""
                ),
                "best_anchor": candidate.support.get("best_anchor", ""),
                "handoff_class": candidate.handoff.get("handoff_class", ""),
                "tail_sequence": candidate.handoff.get("tail_sequence", ""),
                "candidate_sequence": candidate.handoff.get("candidate_sequence", ""),
                "sequence_after": patched_sequence(source, candidate),
            }
            writer.writerow(row)


def patched_sequence(source: FastaRecord, candidate: ReplayCandidate) -> str:
    if candidate.side == "prefix":
        return candidate.added + source.seq
    return source.seq + candidate.added


def write_summary(
    path: Path,
    records: list[FastaRecord],
    handoff_rows: list[dict[str, str]],
    support_rows: list[dict[str, str]],
    eligible: list[ReplayCandidate],
    selected: list[ReplayCandidate],
    rejected: Counter[str],
) -> None:
    prefix_patches = [candidate for candidate in selected if candidate.side == "prefix"]
    suffix_patches = [candidate for candidate in selected if candidate.side == "suffix"]
    row = {
        "input_records": str(len(records)),
        "handoff_rows": str(len(handoff_rows)),
        "support_rows": str(len(support_rows)),
        "joined_rows": str(len(handoff_rows) - rejected.get("missing_support", 0)),
        "eligible_rows": str(len(eligible)),
        "selected_rows": str(len(selected)),
        "applied_rows": str(len({candidate.record_idx for candidate in selected})),
        "patched_records": str(len({candidate.record_idx for candidate in selected})),
        "prefix_patches": str(len(prefix_patches)),
        "suffix_patches": str(len(suffix_patches)),
        "prefix_added_bases": str(sum(candidate.added_bases for candidate in prefix_patches)),
        "suffix_added_bases": str(sum(candidate.added_bases for candidate in suffix_patches)),
        "added_bases": str(sum(candidate.added_bases for candidate in selected)),
        "selected_bridge_reads_sum": str(sum(candidate.bridge_reads for candidate in selected)),
        "selected_bridge_reads_max": str(
            max((candidate.bridge_reads for candidate in selected), default=0)
        ),
        "selected_pair_rescued_rows": str(
            sum(candidate.handoff.get("status", "") == "pair_rescued" for candidate in selected)
        ),
        "selected_short_tail_rows": str(
            sum(
                candidate.handoff.get("handoff_class", "") == "short_tail_read_pair"
                for candidate in selected
            )
        ),
        "rejected_rows": str(sum(rejected.values())),
    }
    for field in SUMMARY_FIELDS:
        if field.startswith("rejected_") and field != "rejected_rows":
            row[field] = str(rejected.get(field.removeprefix("rejected_"), 0))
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
    return str(text).strip().lower() in {"1", "true", "yes", "y"}


def parse_int(text: str) -> int:
    text = str(text).strip()
    if not text:
        return 0
    try:
        return int(float(text))
    except ValueError:
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
