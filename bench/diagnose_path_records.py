#!/usr/bin/env python3
"""Summarize per-record evidence for MinTx path FASTA diagnostics."""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path


DNA_COMPLEMENT = bytes.maketrans(b"ACGTacgt", b"TGCAtgca")
VALID_BASES = set(b"ACGT")
HEADER_FIELD_RE = re.compile(r"(?:^|\s)([A-Za-z_][A-Za-z0-9_]*)=([^\s]+)")
PATH_UNITIG_SPLIT_RE = re.compile(r"[,|;]")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Write per-record MinTx path FASTA evidence metrics: header fields, "
            "capped input-read k-mer support, and optional Bowtie2 alignment counts."
        )
    )
    parser.add_argument("--assembly", required=True, help="path FASTA to diagnose")
    parser.add_argument("--left", required=True, help="left FASTQ, optionally gzipped")
    parser.add_argument("--right", help="right FASTQ, optionally gzipped")
    parser.add_argument("--out", required=True, help="output TSV")
    parser.add_argument("-k", "--kmer", type=int, default=31)
    parser.add_argument("--read-kmer-weight-cap", type=int, default=20)
    parser.add_argument(
        "--pair-links",
        help=(
            "optional MinTx pair-link TSV; when provided, add per-record internal "
            "and external pair-link support metrics by matching unitigs in FASTA headers"
        ),
    )
    parser.add_argument(
        "--remap",
        action="store_true",
        help="run Bowtie2 and add primary/proper alignment counts per record",
    )
    parser.add_argument(
        "--bowtie2-index-prefix",
        help="existing Bowtie2 index prefix; when omitted with --remap, a temporary prefix is built next to --out",
    )
    parser.add_argument("--threads", type=int, default=4)
    return parser.parse_args()


def open_maybe_gzip(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rb")
    return path.open("rb")


def fastq_sequences(path: Path):
    with open_maybe_gzip(path) as handle:
        while True:
            name = handle.readline()
            if not name:
                break
            seq = handle.readline().strip()
            handle.readline()
            handle.readline()
            yield seq


def canonical_kmers(seq: bytes, k: int):
    seq = seq.upper()
    if len(seq) < k:
        return
    for start in range(0, len(seq) - k + 1):
        window = seq[start : start + k]
        if any(base not in VALID_BASES for base in window):
            continue
        reverse = window.translate(DNA_COMPLEMENT)[::-1]
        yield window if window <= reverse else reverse


def capped_read_kmer_counts(paths: list[Path], k: int, cap: int) -> Counter[bytes]:
    counts: Counter[bytes] = Counter()
    for path in paths:
        for seq in fastq_sequences(path):
            for kmer in canonical_kmers(seq, k):
                if counts[kmer] < cap:
                    counts[kmer] += 1
    return counts


def parse_fasta(path: Path) -> list[dict[str, object]]:
    records: list[dict[str, object]] = []
    header: str | None = None
    chunks: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append(record_from_header_and_sequence(header, "".join(chunks)))
                header = line[1:]
                chunks = []
            else:
                chunks.append(line.strip())
    if header is not None:
        records.append(record_from_header_and_sequence(header, "".join(chunks)))
    return records


def record_from_header_and_sequence(header: str, seq: str) -> dict[str, object]:
    name = header.split(maxsplit=1)[0]
    fields: dict[str, object] = {
        "name": name,
        "header": header,
        "sequence": seq,
        "seq_len": len(seq),
        "_unitig_ids": path_unitig_ids_from_header(header),
    }
    for key, value in HEADER_FIELD_RE.findall(header):
        if key == "path":
            continue
        fields[key] = parse_header_value(value)
    return fields


def path_unitig_ids_from_header(header: str) -> list[str]:
    for token in header.split():
        if not token.startswith("path="):
            continue
        path_value = token.split("=", 1)[1]
        unitigs = []
        for unitig in PATH_UNITIG_SPLIT_RE.split(path_value):
            if unitig:
                unitigs.append(unitig)
        return unitigs
    return []


def parse_header_value(value: str) -> object:
    try:
        if "." in value:
            return float(value)
        return int(value)
    except ValueError:
        return value


def add_read_kmer_metrics(
    records: list[dict[str, object]],
    read_kmers: Counter[bytes],
    k: int,
) -> None:
    for record in records:
        seq = str(record["sequence"]).encode()
        total_windows = max(0, len(seq) - k + 1)
        hit_windows = 0
        value = 0
        for kmer in canonical_kmers(seq, k):
            weight = read_kmers.get(kmer, 0)
            if weight:
                hit_windows += 1
                value += weight
        denominator = max(1, total_windows)
        record["read_kmer_windows"] = total_windows
        record["read_kmer_hit_windows"] = hit_windows
        record["read_kmer_hit_fraction"] = hit_windows / denominator
        record["read_kmer_value"] = value
        record["read_kmer_value_per_window"] = value / denominator
        record["read_kmer_value_per_base"] = value / max(1, len(seq))


def add_pair_link_metrics(records: list[dict[str, object]], pair_links: Path) -> None:
    unitig_to_records: dict[str, set[int]] = {}
    for record_idx, record in enumerate(records):
        for unitig in record.get("_unitig_ids", []):
            unitig_to_records.setdefault(str(unitig), set()).add(record_idx)

    internal_edges = [0] * len(records)
    internal_support = [0] * len(records)
    external_edges = [0] * len(records)
    external_support = [0] * len(records)
    external_best_support = [0] * len(records)
    external_graph_compatible_best_support = [0] * len(records)
    partner_sets = [set() for _ in records]

    with pair_links.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "from_unitig",
            "to_unitig",
            "pair_support",
            "direct_read_support",
            "graph_compatible",
        }
        missing = required.difference(reader.fieldnames or [])
        if missing:
            raise SystemExit(
                f"{pair_links} is missing required pair-link columns: {', '.join(sorted(missing))}"
            )
        for row in reader:
            from_records = unitig_to_records.get(row["from_unitig"], set())
            to_records = unitig_to_records.get(row["to_unitig"], set())
            if not from_records or not to_records:
                continue
            support = int(row["pair_support"])
            graph_compatible = row["graph_compatible"].lower() == "true"
            for record_idx in from_records.intersection(to_records):
                internal_edges[record_idx] += 1
                internal_support[record_idx] += support
            for left_idx in from_records:
                for right_idx in to_records:
                    if left_idx == right_idx:
                        continue
                    external_edges[left_idx] += 1
                    external_edges[right_idx] += 1
                    external_support[left_idx] += support
                    external_support[right_idx] += support
                    external_best_support[left_idx] = max(
                        external_best_support[left_idx], support
                    )
                    external_best_support[right_idx] = max(
                        external_best_support[right_idx], support
                    )
                    if graph_compatible:
                        external_graph_compatible_best_support[left_idx] = max(
                            external_graph_compatible_best_support[left_idx], support
                        )
                        external_graph_compatible_best_support[right_idx] = max(
                            external_graph_compatible_best_support[right_idx], support
                        )
                    partner_sets[left_idx].add(right_idx)
                    partner_sets[right_idx].add(left_idx)

    for record_idx, record in enumerate(records):
        record["pair_link_internal_edges"] = internal_edges[record_idx]
        record["pair_link_internal_support_sum"] = internal_support[record_idx]
        record["pair_link_external_edges"] = external_edges[record_idx]
        record["pair_link_external_support_sum"] = external_support[record_idx]
        record["pair_link_external_best_support"] = external_best_support[record_idx]
        record["pair_link_external_partners"] = len(partner_sets[record_idx])
        record["pair_link_external_graph_compatible_best_support"] = (
            external_graph_compatible_best_support[record_idx]
        )


def add_bowtie2_counts(
    records: list[dict[str, object]],
    assembly: Path,
    left: Path,
    right: Path | None,
    index_prefix: str | None,
    out: Path,
    threads: int,
) -> None:
    bowtie2 = shutil.which("bowtie2")
    bowtie2_build = shutil.which("bowtie2-build")
    if not bowtie2:
        raise SystemExit("bowtie2 not found on PATH")
    if not index_prefix:
        if not bowtie2_build:
            raise SystemExit("bowtie2-build not found on PATH")
        index_prefix = str(out.with_suffix(".bt2"))
        subprocess.run(
            [bowtie2_build, str(assembly), index_prefix],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )

    cmd = [bowtie2, "-x", index_prefix, "-p", str(threads), "--no-unal", "-S", "-"]
    if right:
        cmd.extend(["-1", str(left), "-2", str(right)])
    else:
        cmd.extend(["-U", str(left)])
    process = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )
    primary_counts: Counter[str] = Counter()
    proper_counts: Counter[str] = Counter()
    assert process.stdout is not None
    for line in process.stdout:
        if not line or line.startswith("@"):
            continue
        columns = line.split("\t")
        if len(columns) < 5:
            continue
        flag = int(columns[1])
        target = columns[2]
        if target == "*" or flag & 0x100 or flag & 0x800:
            continue
        primary_counts[target] += 1
        if flag & 0x2:
            proper_counts[target] += 1
    stderr = process.stderr.read() if process.stderr else ""
    returncode = process.wait()
    if returncode != 0:
        sys.stderr.write(stderr)
        raise SystemExit(returncode)
    for record in records:
        name = str(record["name"])
        primary = primary_counts[name]
        proper = proper_counts[name]
        record["primary_alignments"] = primary
        record["proper_alignments"] = proper
        record["primary_alignments_per_kb"] = primary / (int(record["seq_len"]) / 1000)


def write_tsv(records: list[dict[str, object]], out: Path) -> None:
    preferred = [
        "name",
        "seq_len",
        "len",
        "source_records",
        "unitigs",
        "bridge_edges",
        "graph_fill_edges",
        "min_bridge_support",
        "bridge_support_sum",
        "mean_cov",
        "read_kmer_windows",
        "read_kmer_hit_windows",
        "read_kmer_hit_fraction",
        "read_kmer_value",
        "read_kmer_value_per_window",
        "read_kmer_value_per_base",
        "pair_link_internal_edges",
        "pair_link_internal_support_sum",
        "pair_link_external_edges",
        "pair_link_external_support_sum",
        "pair_link_external_best_support",
        "pair_link_external_partners",
        "pair_link_external_graph_compatible_best_support",
        "primary_alignments",
        "proper_alignments",
        "primary_alignments_per_kb",
        "header",
    ]
    all_keys = sorted(
        {
            key
            for record in records
            for key in record.keys()
            if key != "sequence" and not key.startswith("_")
        }
    )
    fieldnames = [key for key in preferred if key in all_keys]
    fieldnames.extend(key for key in all_keys if key not in fieldnames and key != "sequence")
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        for record in records:
            writer.writerow({key: record.get(key, "") for key in fieldnames})


def main() -> None:
    args = parse_args()
    if args.kmer <= 0 or args.kmer > 31:
        raise SystemExit("--kmer must be in 1..31")
    if args.read_kmer_weight_cap <= 0:
        raise SystemExit("--read-kmer-weight-cap must be positive")
    left = Path(args.left)
    right = Path(args.right) if args.right else None
    read_paths = [left] + ([right] if right else [])
    records = parse_fasta(Path(args.assembly))
    read_kmers = capped_read_kmer_counts(read_paths, args.kmer, args.read_kmer_weight_cap)
    add_read_kmer_metrics(records, read_kmers, args.kmer)
    if args.pair_links:
        add_pair_link_metrics(records, Path(args.pair_links))
    if args.remap:
        add_bowtie2_counts(
            records,
            Path(args.assembly),
            left,
            right,
            args.bowtie2_index_prefix,
            Path(args.out),
            args.threads,
        )
    write_tsv(records, Path(args.out))


if __name__ == "__main__":
    main()
