#!/usr/bin/env python3
"""Append residual terminal read-overhang replay candidates to an assembly."""

from __future__ import annotations

import argparse
import csv
import gzip
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


APPLIED_FIELDS = [
    "candidate_id",
    "label",
    "transcripts",
    "source_record",
    "terminal_side",
    "anchor_bases",
    "selected_added_bases",
    "selected_overhang_support",
    "selected_overhang_sequence",
    "selected_read_names",
    "distinct_overhangs",
    "competing_overhang_support_max",
    "support_margin",
    "selected_unique_overhang",
    "selected_nested_overhang_family",
    "selected_mate_source_kmer_hits",
    "risk_class",
    "status",
    "replay_record",
]

OVERHANG_AUDIT_FIELDS = [
    "candidate_id",
    "label",
    "transcripts",
    "source_record",
    "terminal_side",
    "overhang_rank",
    "overhang_sequence",
    "added_bases",
    "support",
    "read_names",
    "mate_source_kmer_hits",
    "selected_overhang",
]

SUMMARY_FIELDS = [
    "plan_rows",
    "eligible_rows",
    "applied_rows",
    "appended_records",
    "appended_bases",
    "min_anchor_bases",
    "min_added_bases",
    "min_support",
    "max_added_bases",
    "mate_source_k",
    "require_mate_source_kmer_support",
    "require_unique_overhang",
    "allow_nested_overhang_family",
    "min_nested_overhang_family_support",
    "nested_overhang_family_max_mismatches",
    "nested_overhang_family_top_support_only",
    "min_support_margin",
    "read_records",
    "unique_overhang_rows",
    "nested_overhang_family_rows",
    "mate_source_supported_rows",
    "risk_class_counts",
]


@dataclass(frozen=True)
class FastaRecord:
    header: str
    seq: str

    @property
    def name(self) -> str:
        return self.header.split()[0] if self.header.split() else self.header


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True, type=Path)
    parser.add_argument("--assembly", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--applied-out", required=True, type=Path)
    parser.add_argument("--summary-out", required=True, type=Path)
    parser.add_argument("--overhang-audit-out", type=Path)
    parser.add_argument("--replay-record-prefix", default="residual_read_overhang")
    parser.add_argument("--min-anchor-bases", type=int, default=10)
    parser.add_argument("--min-added-bases", type=int, default=20)
    parser.add_argument("--min-support", type=int, default=1)
    parser.add_argument("--max-added-bases", type=int, default=120)
    parser.add_argument("--mate-source-k", type=int, default=21)
    parser.add_argument(
        "--require-mate-source-kmer-support",
        action="store_true",
        help="only apply overhangs whose paired mate shares a k-mer with the source",
    )
    parser.add_argument(
        "--require-unique-overhang",
        action="store_true",
        help="only apply candidates when exactly one overhang sequence is observed",
    )
    parser.add_argument(
        "--allow-nested-overhang-family",
        action="store_true",
        help=(
            "treat nonunique overhangs as unique when every competing overhang is "
            "a suffix of the selected longest overhang"
        ),
    )
    parser.add_argument(
        "--min-nested-overhang-family-support",
        type=int,
        default=1,
        help="minimum selected support required for nested-overhang-family relaxation",
    )
    parser.add_argument(
        "--nested-overhang-family-max-mismatches",
        type=int,
        default=0,
        help="maximum suffix-aligned mismatches allowed within a nested family",
    )
    parser.add_argument(
        "--nested-overhang-family-top-support-only",
        action="store_true",
        help="only require overhangs tied with the selected support to match the family",
    )
    parser.add_argument(
        "--min-support-margin",
        type=int,
        default=1,
        help="minimum selected overhang support minus best competing support",
    )
    args = parser.parse_args()

    records = read_fasta(args.assembly)
    reads = read_reads(args.left) + read_reads(args.right)
    mate_by_read_id = mate_lookup(reads)
    record_by_name = {record.name: record for record in records}
    applied = []
    overhang_audit = []
    appended: list[FastaRecord] = []

    for row in read_tsv(args.plan):
        result, audit_rows = materialize_row(
            row,
            record_by_name,
            reads,
            args.min_anchor_bases,
            args.min_added_bases,
            args.min_support,
            args.max_added_bases,
            args.mate_source_k,
            args.require_mate_source_kmer_support,
            args.require_unique_overhang,
            args.allow_nested_overhang_family,
            args.min_nested_overhang_family_support,
            args.nested_overhang_family_max_mismatches,
            args.nested_overhang_family_top_support_only,
            args.min_support_margin,
            mate_by_read_id,
            len(appended) + 1,
            args.replay_record_prefix,
        )
        applied.append(result)
        overhang_audit.extend(audit_rows)
        if result["status"] == "applied":
            source = record_by_name[result["source_record"]]
            added = result["selected_overhang_sequence"]
            side = result["terminal_side"]
            seq = added + source.seq if side == "left" else source.seq + added
            header = (
                f"{result['replay_record']} source={source.name} side={side} "
                f"anchor={result['anchor_bases']} support={result['selected_overhang_support']} "
                f"added={result['selected_added_bases']}"
            )
            appended.append(FastaRecord(header, seq))

    write_fasta(args.out, records + appended)
    write_tsv(args.applied_out, applied, APPLIED_FIELDS)
    if args.overhang_audit_out:
        write_tsv(args.overhang_audit_out, overhang_audit, OVERHANG_AUDIT_FIELDS)
    eligible_rows = sum(
        1 for row in applied if row["status"] != "missing_source_record"
    )
    applied_rows = sum(1 for row in applied if row["status"] == "applied")
    unique_overhang_rows = sum(
        1 for row in applied if row["selected_unique_overhang"] == "true"
    )
    nested_overhang_family_rows = sum(
        1 for row in applied if row["selected_nested_overhang_family"] == "true"
    )
    mate_source_supported_rows = sum(
        1 for row in applied if int(row["selected_mate_source_kmer_hits"] or "0") > 0
    )
    write_tsv(
        args.summary_out,
        [
            {
                "plan_rows": str(len(applied)),
                "eligible_rows": str(eligible_rows),
                "applied_rows": str(applied_rows),
                "appended_records": str(len(appended)),
                "appended_bases": str(sum(len(record.seq) for record in appended)),
                "min_anchor_bases": str(args.min_anchor_bases),
                "min_added_bases": str(args.min_added_bases),
                "min_support": str(args.min_support),
                "max_added_bases": str(args.max_added_bases),
                "mate_source_k": str(args.mate_source_k),
                "require_mate_source_kmer_support": str(
                    args.require_mate_source_kmer_support
                ).lower(),
                "require_unique_overhang": str(args.require_unique_overhang).lower(),
                "allow_nested_overhang_family": str(
                    args.allow_nested_overhang_family
                ).lower(),
                "min_nested_overhang_family_support": str(
                    args.min_nested_overhang_family_support
                ),
                "nested_overhang_family_max_mismatches": str(
                    args.nested_overhang_family_max_mismatches
                ),
                "nested_overhang_family_top_support_only": str(
                    args.nested_overhang_family_top_support_only
                ).lower(),
                "min_support_margin": str(args.min_support_margin),
                "read_records": str(len(reads)),
                "unique_overhang_rows": str(unique_overhang_rows),
                "nested_overhang_family_rows": str(nested_overhang_family_rows),
                "mate_source_supported_rows": str(mate_source_supported_rows),
                "risk_class_counts": counter_text(
                    Counter(row["risk_class"] for row in applied)
                ),
            }
        ],
        SUMMARY_FIELDS,
    )
    return 0


def materialize_row(
    row: dict[str, str],
    record_by_name: dict[str, FastaRecord],
    reads: list[tuple[str, str]],
    min_anchor: int,
    min_added: int,
    min_support: int,
    max_added: int,
    mate_source_k: int,
    require_mate_source_kmer_support: bool,
    require_unique_overhang: bool,
    allow_nested_overhang_family: bool,
    min_nested_overhang_family_support: int,
    nested_overhang_family_max_mismatches: int,
    nested_overhang_family_top_support_only: bool,
    min_support_margin: int,
    mate_by_read_id: dict[str, str],
    replay_index: int,
    replay_record_prefix: str,
) -> tuple[dict[str, str], list[dict[str, str]]]:
    source_name = row.get("source_record", "")
    source = record_by_name.get(source_name)
    side = row.get("terminal_side", "")
    if source is None:
        return (
            applied_row(row, min_anchor, "", [], {}, 0, "missing_source_record", ""),
            [],
        )
    if side not in {"left", "right"}:
        return applied_row(row, min_anchor, "", [], {}, 0, "unsupported_side", ""), []
    anchor = source.seq[:min_anchor] if side == "left" else source.seq[-min_anchor:]
    if len(anchor) < min_anchor:
        return applied_row(row, min_anchor, "", [], {}, 0, "short_source_record", ""), []

    overhang_reads: dict[str, list[str]] = {}
    for read_name, read_seq in oriented_reads(reads):
        overhang = terminal_overhang(read_seq, anchor, side, max_added)
        if len(overhang) >= min_added:
            overhang_reads.setdefault(overhang, []).append(read_name)
    if not overhang_reads:
        return applied_row(row, min_anchor, "", [], {}, 0, "no_overhang", ""), []

    selected, names = select_overhang(
        overhang_reads,
        mate_by_read_id,
        source.seq,
        mate_source_k,
    )
    audit_rows = overhang_audit_rows(
        row,
        overhang_reads,
        selected,
        mate_by_read_id,
        source.seq,
        mate_source_k,
    )
    mate_hits = selected_mate_source_kmer_hits(
        names,
        mate_by_read_id,
        source.seq,
        mate_source_k,
    )
    nested_overhang_family = is_nested_overhang_family(
        selected,
        overhang_reads,
        side,
        max_mismatches=nested_overhang_family_max_mismatches,
        top_support_only=nested_overhang_family_top_support_only,
    )
    if len(names) < min_support:
        return (
            applied_row(
                row,
                min_anchor,
                selected,
                names,
                overhang_reads,
                mate_hits,
                "low_support",
                "",
                nested_overhang_family=nested_overhang_family,
            ),
            audit_rows,
        )
    support_margin = selected_support_margin(selected, names, overhang_reads)
    allow_family_relaxation = (
        allow_nested_overhang_family
        and nested_overhang_family
        and len(names) >= min_nested_overhang_family_support
    )
    if support_margin < min_support_margin and not allow_family_relaxation:
        return (
            applied_row(
                row,
                min_anchor,
                selected,
                names,
                overhang_reads,
                mate_hits,
                "low_support_margin",
                "",
                nested_overhang_family=nested_overhang_family,
            ),
            audit_rows,
        )
    if (
        require_unique_overhang
        and len(overhang_reads) != 1
        and not allow_family_relaxation
    ):
        return (
            applied_row(
                row,
                min_anchor,
                selected,
                names,
                overhang_reads,
                mate_hits,
                "nonunique_overhang",
                "",
                nested_overhang_family=nested_overhang_family,
            ),
            audit_rows,
        )
    if require_mate_source_kmer_support and mate_hits == 0:
        return (
            applied_row(
                row,
                min_anchor,
                selected,
                names,
                overhang_reads,
                mate_hits,
                "no_mate_source_kmer_support",
                "",
                nested_overhang_family=nested_overhang_family,
            ),
            audit_rows,
        )
    replay_record = f"{replay_record_prefix}_{replay_index}"
    return (
        applied_row(
            row,
            min_anchor,
            selected,
            names,
            overhang_reads,
            mate_hits,
            "applied",
            replay_record,
            nested_overhang_family=nested_overhang_family,
        ),
        audit_rows,
    )


def overhang_audit_rows(
    row: dict[str, str],
    overhang_reads: dict[str, list[str]],
    selected: str,
    mate_by_read_id: dict[str, str],
    source_seq: str,
    mate_source_k: int,
) -> list[dict[str, str]]:
    rows = []
    sorted_overhangs = sorted(
        overhang_reads.items(),
        key=lambda item: (item[0] != selected, -len(item[1]), -len(item[0]), item[0]),
    )
    for rank, (overhang, names) in enumerate(sorted_overhangs, start=1):
        rows.append(
            {
                "candidate_id": row.get("candidate_id", ""),
                "label": row.get("label", ""),
                "transcripts": row.get("transcripts", ""),
                "source_record": row.get("source_record", ""),
                "terminal_side": row.get("terminal_side", ""),
                "overhang_rank": str(rank),
                "overhang_sequence": overhang,
                "added_bases": str(len(overhang)),
                "support": str(len(names)),
                "read_names": ";".join(names),
                "mate_source_kmer_hits": str(
                    selected_mate_source_kmer_hits(
                        names,
                        mate_by_read_id,
                        source_seq,
                        mate_source_k,
                    )
                ),
                "selected_overhang": str(overhang == selected).lower(),
            }
        )
    return rows


def select_overhang(
    overhang_reads: dict[str, list[str]],
    mate_by_read_id: dict[str, str],
    source_seq: str,
    mate_source_k: int,
) -> tuple[str, list[str]]:
    return max(
        overhang_reads.items(),
        key=lambda item: (
            len(item[1]),
            len(item[0]),
            selected_mate_source_kmer_hits(
                item[1],
                mate_by_read_id,
                source_seq,
                mate_source_k,
            ),
            item[0],
        ),
    )


def is_nested_overhang_family(
    selected: str,
    overhang_reads: dict[str, list[str]],
    side: str,
    max_mismatches: int = 0,
    top_support_only: bool = False,
) -> bool:
    if not selected or len(overhang_reads) <= 1:
        return False
    selected_support = len(overhang_reads.get(selected, []))
    return all(
        overhang == selected
        or nested_overhang_mismatches(selected, overhang, side) <= max_mismatches
        for overhang, names in overhang_reads.items()
        if not top_support_only or len(names) >= selected_support
    )


def nested_overhang_mismatches(selected: str, overhang: str, side: str) -> int:
    if side == "right":
        return prefix_aligned_mismatches(selected, overhang)
    return suffix_aligned_mismatches(selected, overhang)


def prefix_aligned_mismatches(selected: str, overhang: str) -> int:
    if len(overhang) > len(selected):
        return max(len(selected), len(overhang))
    selected_prefix = selected[: len(overhang)]
    return sum(left != right for left, right in zip(selected_prefix, overhang))


def suffix_aligned_mismatches(selected: str, overhang: str) -> int:
    if len(overhang) > len(selected):
        return max(len(selected), len(overhang))
    selected_suffix = selected[-len(overhang) :]
    return sum(left != right for left, right in zip(selected_suffix, overhang))


def terminal_overhang(read_seq: str, anchor: str, side: str, max_added: int) -> str:
    if side == "left":
        pos = read_seq.find(anchor)
        if pos <= 0:
            return ""
        return read_seq[max(0, pos - max_added) : pos]
    pos = read_seq.rfind(anchor)
    if pos < 0:
        return ""
    start = pos + len(anchor)
    if start >= len(read_seq):
        return ""
    return read_seq[start : start + max_added]


def selected_mate_source_kmer_hits(
    read_names: list[str],
    mate_by_read_id: dict[str, str],
    source_seq: str,
    k: int,
) -> int:
    if k <= 0 or len(source_seq) < k:
        return 0
    source_kmers = {source_seq[i : i + k] for i in range(len(source_seq) - k + 1)}
    hits = 0
    for read_name in read_names:
        mate = mate_by_read_id.get(read_name.removesuffix("/rc"), "")
        if mate and read_has_kmer(mate, source_kmers, k):
            hits += 1
    return hits


def selected_support_margin(
    selected: str,
    selected_names: list[str],
    overhang_reads: dict[str, list[str]],
) -> int:
    competing_support = max(
        (
            len(names)
            for overhang, names in overhang_reads.items()
            if overhang != selected
        ),
        default=0,
    )
    return len(selected_names) - competing_support


def read_has_kmer(read_seq: str, kmers: set[str], k: int) -> bool:
    seqs = [read_seq, reverse_complement(read_seq)]
    return any(
        seq[i : i + k] in kmers
        for seq in seqs
        for i in range(max(0, len(seq) - k + 1))
    )


def mate_lookup(reads: list[tuple[str, str]]) -> dict[str, str]:
    by_pair: dict[str, dict[str, str]] = {}
    for name, seq in reads:
        pair_id = read_pair_id(name)
        mate_side = read_mate_side(name)
        by_pair.setdefault(pair_id, {})[mate_side] = seq
    out = {}
    for pair_id, sides in by_pair.items():
        if "1" in sides and "2" in sides:
            out[f"{pair_id}/1"] = sides["2"]
            out[f"{pair_id}/2"] = sides["1"]
    return out


def read_pair_id(name: str) -> str:
    clean = name.removesuffix("/rc")
    if clean.endswith("/1") or clean.endswith("/2"):
        return clean[:-2]
    return clean


def read_mate_side(name: str) -> str:
    clean = name.removesuffix("/rc")
    if clean.endswith("/2"):
        return "2"
    return "1"


def applied_row(
    row: dict[str, str],
    anchor_bases: int,
    selected: str,
    read_names: list[str],
    overhang_reads: dict[str, list[str]],
    mate_source_kmer_hits: int,
    status: str,
    replay_record: str,
    nested_overhang_family: bool = False,
) -> dict[str, str]:
    support_margin = selected_support_margin(selected, read_names, overhang_reads)
    competing_support = len(read_names) - support_margin
    unique_overhang = bool(selected) and len(overhang_reads) == 1
    return {
        "candidate_id": row.get("candidate_id", ""),
        "label": row.get("label", ""),
        "transcripts": row.get("transcripts", ""),
        "source_record": row.get("source_record", ""),
        "terminal_side": row.get("terminal_side", ""),
        "anchor_bases": str(anchor_bases),
        "selected_added_bases": str(len(selected)),
        "selected_overhang_support": str(len(read_names)),
        "selected_overhang_sequence": selected,
        "selected_read_names": ";".join(read_names),
        "distinct_overhangs": str(len(overhang_reads)),
        "competing_overhang_support_max": str(competing_support),
        "support_margin": str(support_margin),
        "selected_unique_overhang": str(unique_overhang).lower(),
        "selected_nested_overhang_family": str(nested_overhang_family).lower(),
        "selected_mate_source_kmer_hits": str(mate_source_kmer_hits),
        "risk_class": overhang_risk_class(
            len(read_names),
            unique_overhang,
            mate_source_kmer_hits,
        ),
        "status": status,
        "replay_record": replay_record,
    }


def counter_text(counter: Counter[str]) -> str:
    return ";".join(f"{key}:{counter[key]}" for key in sorted(counter))


def overhang_risk_class(
    support: int,
    unique_overhang: bool,
    mate_source_kmer_hits: int,
) -> str:
    if support <= 0:
        return "no_candidate"
    if support == 1 and unique_overhang and mate_source_kmer_hits > 0:
        return "single_read_unique_overhang_with_mate_source_support"
    if support == 1 and unique_overhang:
        return "single_read_unique_overhang_no_mate_source_support"
    if support == 1:
        return "single_read_competing_overhang"
    if unique_overhang and mate_source_kmer_hits > 0:
        return "multi_read_unique_overhang_with_mate_source_support"
    if unique_overhang:
        return "multi_read_unique_overhang_no_mate_source_support"
    return "multi_read_competing_overhang"


def oriented_reads(reads: list[tuple[str, str]]) -> list[tuple[str, str]]:
    out = []
    for name, seq in reads:
        out.append((name, seq))
        out.append((name + "/rc", reverse_complement(seq)))
    return out


def reverse_complement(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1].upper()


def read_reads(path: Path) -> list[tuple[str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    reads = []
    with opener(path, "rt") as handle:
        first = handle.readline().strip()
        if not first:
            return reads
        handle.seek(0)
        if first.startswith("@"):
            while True:
                name = handle.readline().strip()
                if not name:
                    break
                seq = handle.readline().strip().upper()
                handle.readline()
                handle.readline()
                reads.append((name[1:].split()[0], seq))
        else:
            name = ""
            seq_parts = []
            for line in handle:
                line = line.strip()
                if line.startswith(">"):
                    if name:
                        reads.append((name, "".join(seq_parts).upper()))
                    name = line[1:].split()[0]
                    seq_parts = []
                else:
                    seq_parts.append(line)
            if name:
                reads.append((name, "".join(seq_parts).upper()))
    return reads


def read_fasta(path: Path) -> list[FastaRecord]:
    records = []
    header = ""
    seq_parts: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    records.append(FastaRecord(header, "".join(seq_parts).upper()))
                header = line[1:]
                seq_parts = []
            else:
                seq_parts.append(line)
    if header:
        records.append(FastaRecord(header, "".join(seq_parts).upper()))
    return records


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    with path.open("w") as handle:
        for record in records:
            handle.write(f">{record.header}\n")
            for i in range(0, len(record.seq), 80):
                handle.write(record.seq[i : i + 80] + "\n")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
