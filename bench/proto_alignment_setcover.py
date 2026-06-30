#!/usr/bin/env python3
"""Greedy read-alignment set-cover diagnostic for assembly FASTA records.

This is an oracle-style post-hoc probe: it uses Bowtie2 alignments back to an
already emitted FASTA to ask whether a smaller subset of records could preserve
read recruitment. It is intended for benchmarking and design diagnostics, not
as an assembly algorithm.
"""

from __future__ import annotations

import argparse
import heapq
import re
import shutil
import subprocess
import sys
from pathlib import Path


ALIGNMENT_RATE_RE = re.compile(r"([0-9.]+)% overall alignment rate")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly", required=True, help="input FASTA")
    parser.add_argument("--left", required=True, help="left reads")
    parser.add_argument("--right", help="right reads")
    parser.add_argument("--outdir", required=True, help="output directory")
    parser.add_argument(
        "--budgets",
        required=True,
        help="comma-separated output-base budgets, for example 438900,450000",
    )
    parser.add_argument(
        "--penalties",
        default="0",
        help="comma-separated per-record penalties added to length in the greedy score",
    )
    parser.add_argument(
        "--alignments-per-read",
        type=int,
        default=5,
        help="Bowtie2 -k value for the oracle cover index",
    )
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--remap",
        action="store_true",
        help="run Bowtie2 remap on each selected subset and add remap metrics",
    )
    return parser.parse_args()


def parse_int_list(value: str, name: str) -> list[int]:
    values = []
    for raw in value.split(","):
        raw = raw.strip()
        if not raw:
            continue
        try:
            parsed = int(raw)
        except ValueError as exc:
            raise SystemExit(f"--{name} contains a non-integer value: {raw}") from exc
        if parsed < 0:
            raise SystemExit(f"--{name} values must be non-negative")
        values.append(parsed)
    if not values:
        raise SystemExit(f"--{name} must contain at least one value")
    return values


def parse_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header = line[1:]
                chunks = []
            else:
                chunks.append(line.strip())
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def run(cmd: list[str], stdout=None, stderr=None) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, stdout=stdout, stderr=stderr, text=True, check=True)


def build_alignment_cover(
    assembly: Path,
    left: Path,
    right: Path | None,
    outdir: Path,
    threads: int,
    alignments_per_read: int,
    records: list[tuple[str, str]],
) -> list[set[str]]:
    bowtie2 = shutil.which("bowtie2")
    bowtie2_build = shutil.which("bowtie2-build")
    if not bowtie2 or not bowtie2_build:
        raise SystemExit("bowtie2 and bowtie2-build must be on PATH")

    index_prefix = outdir / "all.bt2idx"
    run(
        [bowtie2_build, str(assembly), str(index_prefix)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    sam = outdir / f"all.k{alignments_per_read}.sam"
    log = outdir / f"all.k{alignments_per_read}.log"
    cmd = [
        bowtie2,
        "-x",
        str(index_prefix),
        "-p",
        str(threads),
        "-k",
        str(alignments_per_read),
        "--no-unal",
        "-S",
        str(sam),
    ]
    if right:
        cmd.extend(["-1", str(left), "-2", str(right)])
    else:
        cmd.extend(["-U", str(left)])
    with log.open("w") as log_handle:
        run(cmd, stderr=log_handle)

    name_to_idx = {header.split()[0]: idx for idx, (header, _) in enumerate(records)}
    covered_by = [set() for _ in records]
    with sam.open() as handle:
        for line in handle:
            if not line or line.startswith("@"):
                continue
            columns = line.rstrip("\n").split("\t")
            if len(columns) < 3:
                continue
            flag = int(columns[1])
            if flag & 0x4:
                continue
            record_idx = name_to_idx.get(columns[2])
            if record_idx is None:
                continue
            mate = "1" if flag & 0x40 else ("2" if flag & 0x80 else "0")
            covered_by[record_idx].add(f"{columns[0]}/{mate}")
    return covered_by


def greedy_select(
    records: list[tuple[str, str]],
    covered_by: list[set[str]],
    budget: int,
    penalty: int,
) -> tuple[list[int], set[str], int, int]:
    covered: set[str] = set()
    active = [True] * len(records)
    heap: list[tuple[int, int, int]] = []
    for idx, (_, seq) in enumerate(records):
        value = len(covered_by[idx])
        if value == 0:
            continue
        score = cover_score(value, len(seq), penalty)
        heapq.heappush(heap, (-score, -value, idx))

    selected: list[int] = []
    selected_bases = 0
    budget_filtered = 0
    zero_marginal = 0
    while heap:
        _, _, idx = heapq.heappop(heap)
        if not active[idx]:
            continue
        seq_len = len(records[idx][1])
        if budget and selected_bases + seq_len > budget:
            active[idx] = False
            budget_filtered += 1
            continue
        marginal = covered_by[idx] - covered
        value = len(marginal)
        if value == 0:
            active[idx] = False
            zero_marginal += 1
            continue
        score = cover_score(value, seq_len, penalty)
        next_score = -heap[0][0] if heap else 0
        if score < next_score:
            heapq.heappush(heap, (-score, -value, idx))
            continue
        active[idx] = False
        selected.append(idx)
        selected_bases += seq_len
        covered.update(marginal)
    return selected, covered, budget_filtered, zero_marginal


def cover_score(value: int, bases: int, penalty: int) -> int:
    denominator = max(1, bases + penalty)
    return value * 1_000_000 // denominator


def write_subset(path: Path, records: list[tuple[str, str]], selected: list[int]) -> None:
    with path.open("w") as handle:
        for idx in selected:
            header, seq = records[idx]
            handle.write(f">{header}\n")
            for start in range(0, len(seq), 80):
                handle.write(seq[start : start + 80] + "\n")


def remap_subset(
    fasta: Path,
    left: Path,
    right: Path | None,
    threads: int,
) -> tuple[str, str]:
    bowtie2 = shutil.which("bowtie2")
    bowtie2_build = shutil.which("bowtie2-build")
    if not bowtie2 or not bowtie2_build:
        raise SystemExit("bowtie2 and bowtie2-build must be on PATH")
    index_prefix = fasta.with_suffix(".bt2idx")
    run(
        [bowtie2_build, str(fasta), str(index_prefix)],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    cmd = [bowtie2, "-x", str(index_prefix), "-p", str(threads), "--no-unal", "-S", "/dev/null"]
    if right:
        cmd.extend(["-1", str(left), "-2", str(right)])
    else:
        cmd.extend(["-U", str(left)])
    result = subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True)
    if result.returncode != 0:
        sys.stderr.write(result.stderr)
        raise SystemExit(result.returncode)
    match = ALIGNMENT_RATE_RE.search(result.stderr)
    if not match:
        return "", ""
    rate = f"{float(match.group(1)) / 100:.4f}"
    bases = sum(len(line.strip()) for line in fasta.open() if not line.startswith(">"))
    per_mbase = str(float(rate) / (bases / 1_000_000))
    return rate, per_mbase


def main() -> None:
    args = parse_args()
    budgets = parse_int_list(args.budgets, "budgets")
    penalties = parse_int_list(args.penalties, "penalties")
    if args.alignments_per_read <= 0:
        raise SystemExit("--alignments-per-read must be positive")
    if args.threads <= 0:
        raise SystemExit("--threads must be positive")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    assembly = Path(args.assembly)
    left = Path(args.left)
    right = Path(args.right) if args.right else None
    records = parse_fasta(assembly)
    covered_by = build_alignment_cover(
        assembly,
        left,
        right,
        outdir,
        args.threads,
        args.alignments_per_read,
        records,
    )

    summary = outdir / "summary.tsv"
    with summary.open("w") as handle:
        columns = [
            "budget",
            "penalty",
            "records",
            "bases",
            "covered_read_keys",
            "budget_filtered_records",
            "zero_marginal_records",
            "fasta",
            "remap_overall_alignment_rate",
            "remap_per_assembly_mbase",
        ]
        handle.write("\t".join(columns) + "\n")
        for penalty in penalties:
            for budget in budgets:
                selected, covered, budget_filtered, zero_marginal = greedy_select(
                    records, covered_by, budget, penalty
                )
                fasta = outdir / f"budget{budget}_penalty{penalty}.fa"
                write_subset(fasta, records, selected)
                bases = sum(len(records[idx][1]) for idx in selected)
                remap_rate = ""
                remap_per_mbase = ""
                if args.remap:
                    remap_rate, remap_per_mbase = remap_subset(
                        fasta, left, right, args.threads
                    )
                row = [
                    str(budget),
                    str(penalty),
                    str(len(selected)),
                    str(bases),
                    str(len(covered)),
                    str(budget_filtered),
                    str(zero_marginal),
                    str(fasta),
                    remap_rate,
                    remap_per_mbase,
                ]
                handle.write("\t".join(row) + "\n")
    print(summary)


if __name__ == "__main__":
    main()
