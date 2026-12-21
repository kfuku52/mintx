#!/usr/bin/env python3
"""Run MinTx over several min-counts and merge compact component outputs."""

from __future__ import annotations

import argparse
import collections
import concurrent.futures
import csv
import gzip
import re
import subprocess
import time
from pathlib import Path

DNA_COMPLEMENT = str.maketrans("ACGTUN", "TGCAAN")
COUNT_PRESETS = {
    "high-recall": "3,4,5,6",
    "low-resource": "4,5,6",
}


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--outdir", required=True)
    parser.add_argument(
        "--mintx-bin", default="mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--revcomp-left", action="store_true")
    parser.add_argument("--revcomp-right", action="store_true")
    parser.add_argument("-k", type=int, default=31)
    parser.add_argument(
        "--counts-preset",
        choices=["manual", "high-recall", "low-resource"],
        default="manual",
        help="named min-count subset; manual uses --min-counts",
    )
    parser.add_argument("--min-counts", default="3,4,5,6")
    parser.add_argument("--min-len", type=int, default=200)
    parser.add_argument("--merge-min-len", type=int, default=500)
    parser.add_argument(
        "--drop-contained",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="drop merged records contained in longer retained records",
    )
    parser.add_argument(
        "--terminal-trim-weak-kmers",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="trim weak terminal k-mer runs after merging",
    )
    parser.add_argument("--terminal-trim-k", type=int, default=31)
    parser.add_argument("--terminal-trim-scan-kmers", type=int, default=64)
    parser.add_argument("--terminal-trim-min-run", type=int, default=2)
    parser.add_argument("--terminal-trim-count-slack", type=int, default=1)
    parser.add_argument(
        "--component-preset",
        choices=[
            "default",
            "auto-degraded",
            "large-clean",
            "large-recall",
            "large-skew",
            "large-degraded",
            "degraded-recall",
            "degraded-recall-aggressive",
            "degraded-recall-full-chase",
            "degraded-recall-full-chase-noisy",
        ],
        default="large-clean",
        help="component preset for each min-count run; large-clean preserves the requested min-count",
    )
    parser.add_argument("--counter", choices=["memory", "bucket"], default="memory")
    parser.add_argument("--minimizer-len", type=int, default=12)
    parser.add_argument("--buckets", type=int, default=256)
    parser.add_argument("--max-bucket-kmers", type=int, default=1_000_000)
    parser.add_argument("--split-buckets", type=int, default=16)
    parser.add_argument("--max-split-depth", type=int, default=8)
    parser.add_argument("--bucket-overflow", choices=["chunk", "split"], default="chunk")
    parser.add_argument("--merge-fan-in", type=int, default=64)
    parser.add_argument(
        "--jobs",
        type=int,
        default=1,
        help="number of min-count MinTx runs to execute concurrently; 1 preserves lowest peak RAM",
    )
    args = parser.parse_args()
    if args.jobs < 1:
        raise SystemExit("--jobs must be at least 1")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    min_counts = resolve_min_counts(args.counts_preset, args.min_counts)

    run_summaries = run_min_count_jobs(args, outdir, min_counts)
    failed = [row for row in run_summaries if row["returncode"] != "0"]
    if failed:
        write_report(
            outdir / "mintx_multimin.report.tsv",
            args,
            min_counts,
            run_summaries,
            MergeStats(),
            status="failed",
        )
        return int(failed[0]["returncode"])
    component_fastas = [
        (int(row["min_count"]), Path(row["component_fasta"])) for row in run_summaries
    ]

    records, merge_stats = merge_component_fastas(
        component_fastas,
        args.merge_min_len,
        args.drop_contained,
    )
    if args.terminal_trim_weak_kmers:
        records = trim_weak_terminal_records(
            records,
            args.left,
            args.right,
            args.terminal_trim_k,
            args.terminal_trim_scan_kmers,
            args.terminal_trim_min_run,
            args.terminal_trim_count_slack,
            args.merge_min_len,
            merge_stats,
        )
    out_fasta = outdir / "mintx_multimin.fa"
    write_fasta(out_fasta, records)
    write_run_summary(outdir / "mintx_multimin.runs.tsv", run_summaries)
    write_contribution_summary(outdir / "mintx_multimin.contribution.tsv", min_counts, merge_stats)
    write_report(
        outdir / "mintx_multimin.report.tsv",
        args,
        min_counts,
        run_summaries,
        merge_stats,
        status="ok",
    )
    return 0


def parse_min_counts(value: str) -> list[int]:
    counts = [int(item.strip()) for item in value.split(",") if item.strip()]
    if not counts:
        raise SystemExit("--min-counts must contain at least one integer")
    if any(count < 1 for count in counts):
        raise SystemExit("--min-counts entries must be positive")
    return sorted(dict.fromkeys(counts))


def resolve_min_counts(preset: str, value: str) -> list[int]:
    if preset == "manual":
        return parse_min_counts(value)
    if preset not in COUNT_PRESETS:
        raise SystemExit(f"unknown --counts-preset: {preset}")
    return parse_min_counts(COUNT_PRESETS[preset])


def run_min_count_jobs(
    args: argparse.Namespace,
    outdir: Path,
    min_counts: list[int],
) -> list[dict[str, str]]:
    max_workers = min(args.jobs, len(min_counts))
    if max_workers <= 1:
        return [run_min_count_job(args, outdir, min_count) for min_count in min_counts]

    rows_by_count: dict[int, dict[str, str]] = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as executor:
        futures = {
            executor.submit(run_min_count_job, args, outdir, min_count): min_count
            for min_count in min_counts
        }
        for future in concurrent.futures.as_completed(futures):
            min_count = futures[future]
            rows_by_count[min_count] = future.result()
    return [rows_by_count[min_count] for min_count in min_counts]


def run_min_count_job(
    args: argparse.Namespace,
    outdir: Path,
    min_count: int,
) -> dict[str, str]:
    run_dir = outdir / f"m{min_count}"
    run_dir.mkdir(parents=True, exist_ok=True)
    component_fasta = run_dir / "mintx.component_paths.fa"
    report = run_dir / "mintx.report.tsv"
    cmd = mintx_command(args, min_count, run_dir, component_fasta, report)
    start = time.perf_counter()
    proc = subprocess.run(cmd, text=True)
    seconds = time.perf_counter() - start
    return {
        "min_count": str(min_count),
        "returncode": str(proc.returncode),
        "seconds": f"{seconds:.3f}",
        "component_fasta": str(component_fasta),
        "report": str(report),
        "command": " ".join(cmd),
    }


def mintx_command(
    args: argparse.Namespace,
    min_count: int,
    run_dir: Path,
    component_fasta: Path,
    report: Path,
) -> list[str]:
    cmd = [
        args.mintx_bin,
        "assemble",
        "--engine", "legacy",
        "-1",
        args.left,
        *(["-2", args.right, "--check-pair-ids"] if args.right else []),
        "-k",
        str(args.k),
        "-m",
        str(min_count),
        "-l",
        str(args.min_len),
        "--counter",
        args.counter,
        "--minimizer-len",
        str(args.minimizer_len),
        "--buckets",
        str(args.buckets),
        "--max-bucket-kmers",
        str(args.max_bucket_kmers),
        "--split-buckets",
        str(args.split_buckets),
        "--max-split-depth",
        str(args.max_split_depth),
        "--bucket-overflow",
        args.bucket_overflow,
        "--merge-fan-in",
        str(args.merge_fan_in),
        "--work-dir",
        str(run_dir / "mintx-buckets"),
        "-o",
        str(run_dir / "mintx.fa"),
        "--report",
        str(report),
        "--component-paths",
        str(component_fasta),
        "--component-preset",
        args.component_preset,
    ]
    if args.revcomp_left:
        cmd.append("--revcomp-left")
    if args.revcomp_right:
        cmd.append("--revcomp-right")
    return cmd


class MergeStats:
    def __init__(
        self,
        input_records: int = 0,
        min_len_filtered_records: int = 0,
        duplicate_filtered_records: int = 0,
        contained_filtered_records: int = 0,
        terminal_trimmed_records: int = 0,
        terminal_trimmed_bases: int = 0,
        output_records: int = 0,
        output_bases: int = 0,
    ):
        self.input_records = input_records
        self.min_len_filtered_records = min_len_filtered_records
        self.duplicate_filtered_records = duplicate_filtered_records
        self.contained_filtered_records = contained_filtered_records
        self.terminal_trimmed_records = terminal_trimmed_records
        self.terminal_trimmed_bases = terminal_trimmed_bases
        self.output_records = output_records
        self.output_bases = output_bases
        self.input_records_by_count: collections.Counter[int] = collections.Counter()
        self.min_len_filtered_records_by_count: collections.Counter[int] = collections.Counter()
        self.duplicate_filtered_records_by_count: collections.Counter[int] = collections.Counter()
        self.contained_filtered_records_by_count: collections.Counter[int] = collections.Counter()
        self.terminal_trimmed_records_by_count: collections.Counter[int] = collections.Counter()
        self.terminal_trimmed_bases_by_count: collections.Counter[int] = collections.Counter()
        self.output_records_by_count: collections.Counter[int] = collections.Counter()
        self.output_bases_by_count: collections.Counter[int] = collections.Counter()


def merge_component_fastas(
    fastas: list[tuple[int, Path]],
    min_len: int,
    drop_contained: bool,
) -> tuple[list[tuple[str, str]], MergeStats]:
    stats = MergeStats()
    records: list[tuple[str, str]] = []
    seen: set[str] = set()
    for min_count, fasta in fastas:
        for name, seq in read_fasta(fasta):
            stats.input_records += 1
            stats.input_records_by_count[min_count] += 1
            if len(seq) < min_len:
                stats.min_len_filtered_records += 1
                stats.min_len_filtered_records_by_count[min_count] += 1
                continue
            if seq in seen:
                stats.duplicate_filtered_records += 1
                stats.duplicate_filtered_records_by_count[min_count] += 1
                continue
            seen.add(seq)
            records.append((f"m{min_count}|{name}", seq))

    if drop_contained:
        before_records = records
        records = drop_contained_records(records)
        kept_names = {name for name, _ in records}
        for name, _ in before_records:
            if name not in kept_names:
                stats.contained_filtered_records += 1
                stats.contained_filtered_records_by_count[parse_source_min_count(name)] += 1

    refresh_output_stats(records, stats)
    return records, stats


def trim_weak_terminal_records(
    records: list[tuple[str, str]],
    left: str,
    right: str | None,
    k: int,
    scan_kmers: int,
    min_run: int,
    count_slack: int,
    min_len: int,
    stats: MergeStats,
) -> list[tuple[str, str]]:
    target_kmers = collect_record_kmers(records, k)
    if not target_kmers:
        return records
    counts = count_target_read_kmers(left, right, k, target_kmers)
    trimmed: list[tuple[str, str]] = []
    for name, seq in records:
        source_min_count = parse_source_min_count(name)
        cut = weak_terminal_trim_cut(
            seq,
            counts,
            k,
            scan_kmers,
            min_run,
            source_min_count + count_slack if source_min_count else 0,
            min_len,
        )
        if cut is None:
            trimmed.append((name, seq))
            continue
        trim_bases = len(seq) - cut
        source_min_count = parse_source_min_count(name)
        stats.terminal_trimmed_records += 1
        stats.terminal_trimmed_bases += trim_bases
        stats.terminal_trimmed_records_by_count[source_min_count] += 1
        stats.terminal_trimmed_bases_by_count[source_min_count] += trim_bases
        trimmed.append((f"{name}|trimweak{trim_bases}", seq[:cut]))
    refresh_output_stats(trimmed, stats)
    return trimmed


def refresh_output_stats(records: list[tuple[str, str]], stats: MergeStats) -> None:
    stats.output_records = len(records)
    stats.output_bases = sum(len(seq) for _, seq in records)
    stats.output_records_by_count = collections.Counter()
    stats.output_bases_by_count = collections.Counter()
    for name, seq in records:
        min_count = parse_source_min_count(name)
        stats.output_records_by_count[min_count] += 1
        stats.output_bases_by_count[min_count] += len(seq)


def collect_record_kmers(records: list[tuple[str, str]], k: int) -> set[str]:
    target: set[str] = set()
    for _, seq in records:
        for kmer in iter_kmers(seq, k):
            target.add(canonical_dna(kmer))
    return target


def count_target_read_kmers(
    left: str,
    right: str | None,
    k: int,
    target_kmers: set[str],
) -> collections.Counter[str]:
    counts: collections.Counter[str] = collections.Counter()
    lookup: dict[str, str] = {}
    for kmer in target_kmers:
        lookup[kmer] = kmer
        lookup[revcomp(kmer)] = kmer
    for path in [left, right]:
        if not path:
            continue
        for seq in read_fastq_sequences(Path(path)):
            for kmer in iter_kmers(seq, k):
                canonical = lookup.get(kmer)
                if canonical is not None:
                    counts[canonical] += 1
    return counts


def weak_terminal_trim_cut(
    seq: str,
    counts: collections.Counter[str],
    k: int,
    scan_kmers: int,
    min_run: int,
    max_count: int,
    min_len: int,
) -> int | None:
    if k <= 0 or scan_kmers <= 0 or min_run <= 0 or max_count <= 0:
        return None
    kmer_counts = [counts[canonical_dna(kmer)] for kmer in iter_kmers(seq, k)]
    if not kmer_counts:
        return None
    scan_start = max(0, len(kmer_counts) - scan_kmers)
    idx = scan_start
    while idx < len(kmer_counts):
        if kmer_counts[idx] <= max_count:
            end = idx + 1
            while end < len(kmer_counts) and kmer_counts[end] <= max_count:
                end += 1
            if end - idx >= min_run:
                cut = idx + k - 1
                if cut >= min_len and cut < len(seq):
                    return cut
            idx = end
        else:
            idx += 1
    return None


def parse_source_min_count(name: str) -> int:
    match = re.match(r"m(\d+)\|", name)
    return int(match.group(1)) if match else 0


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    name = None
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts).upper()))
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name is not None:
        records.append((name, "".join(parts).upper()))
    return records


def drop_contained_records(records: list[tuple[str, str]]) -> list[tuple[str, str]]:
    order = sorted(range(len(records)), key=lambda idx: len(records[idx][1]), reverse=True)
    kept: list[int] = []
    for idx in order:
        seq = records[idx][1]
        if any(seq in records[kept_idx][1] for kept_idx in kept):
            continue
        kept.append(idx)
    keep_set = set(kept)
    return [record for idx, record in enumerate(records) if idx in keep_set]


def iter_kmers(seq: str, k: int):
    seq = seq.upper()
    if len(seq) < k:
        return
    for idx in range(0, len(seq) - k + 1):
        kmer = seq[idx : idx + k]
        if "N" not in kmer:
            yield kmer


def canonical_dna(seq: str) -> str:
    rc = revcomp(seq)
    return seq if seq <= rc else rc


def revcomp(seq: str) -> str:
    return seq.translate(DNA_COMPLEMENT)[::-1]


def read_fastq_sequences(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        while True:
            name = handle.readline()
            if not name:
                break
            seq = handle.readline().strip().upper()
            handle.readline()
            handle.readline()
            yield seq


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w") as handle:
        for name, seq in records:
            handle.write(f">{name}\n")
            for idx in range(0, len(seq), 80):
                handle.write(seq[idx : idx + 80] + "\n")


def write_run_summary(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=["min_count", "returncode", "seconds", "component_fasta", "report", "command"],
        )
        writer.writeheader()
        writer.writerows(rows)


def write_contribution_summary(
    path: Path,
    min_counts: list[int],
    stats: MergeStats,
) -> None:
    fields = [
        "min_count",
        "input_records",
        "min_len_filtered_records",
        "duplicate_filtered_records",
        "contained_filtered_records",
        "terminal_trimmed_records",
        "terminal_trimmed_bases",
        "output_records",
        "output_bases",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        for min_count in contribution_min_counts(min_counts, stats):
            writer.writerow(
                {
                    "min_count": min_count,
                    "input_records": stats.input_records_by_count[min_count],
                    "min_len_filtered_records": stats.min_len_filtered_records_by_count[
                        min_count
                    ],
                    "duplicate_filtered_records": stats.duplicate_filtered_records_by_count[
                        min_count
                    ],
                    "contained_filtered_records": stats.contained_filtered_records_by_count[
                        min_count
                    ],
                    "terminal_trimmed_records": stats.terminal_trimmed_records_by_count[
                        min_count
                    ],
                    "terminal_trimmed_bases": stats.terminal_trimmed_bases_by_count[min_count],
                    "output_records": stats.output_records_by_count[min_count],
                    "output_bases": stats.output_bases_by_count[min_count],
                }
            )


def contribution_min_counts(min_counts: list[int], stats: MergeStats) -> list[int]:
    keys = set(min_counts)
    for counter in [
        stats.input_records_by_count,
        stats.min_len_filtered_records_by_count,
        stats.duplicate_filtered_records_by_count,
        stats.contained_filtered_records_by_count,
        stats.terminal_trimmed_records_by_count,
        stats.terminal_trimmed_bases_by_count,
        stats.output_records_by_count,
        stats.output_bases_by_count,
    ]:
        keys.update(counter)
    return sorted(keys)


def format_count_metric(counter: collections.Counter[int], min_counts: list[int]) -> str:
    keys = sorted(set(min_counts) | set(counter))
    return ",".join(f"{min_count}:{counter[min_count]}" for min_count in keys)


def write_report(
    path: Path,
    args: argparse.Namespace,
    min_counts: list[int],
    runs: list[dict[str, str]],
    merge: MergeStats,
    status: str,
) -> None:
    total_seconds = sum(float(row["seconds"]) for row in runs)
    rows = {
        "multimin_status": status,
        "multimin_k": str(args.k),
        "multimin_counts_preset": args.counts_preset,
        "multimin_min_counts": ",".join(str(count) for count in min_counts),
        "multimin_min_len": str(args.min_len),
        "multimin_merge_min_len": str(args.merge_min_len),
        "multimin_drop_contained": str(args.drop_contained).lower(),
        "multimin_terminal_trim_weak_kmers": str(args.terminal_trim_weak_kmers).lower(),
        "multimin_terminal_trim_k": str(args.terminal_trim_k),
        "multimin_terminal_trim_scan_kmers": str(args.terminal_trim_scan_kmers),
        "multimin_terminal_trim_min_run": str(args.terminal_trim_min_run),
        "multimin_terminal_trim_count_slack": str(args.terminal_trim_count_slack),
        "multimin_component_preset": args.component_preset,
        "multimin_jobs": str(args.jobs),
        "multimin_runs": str(len(runs)),
        "multimin_internal_seconds_sum": f"{total_seconds:.3f}",
        "multimin_input_records": str(merge.input_records),
        "multimin_input_records_by_count": format_count_metric(
            merge.input_records_by_count, min_counts
        ),
        "multimin_min_len_filtered_records": str(merge.min_len_filtered_records),
        "multimin_min_len_filtered_records_by_count": format_count_metric(
            merge.min_len_filtered_records_by_count, min_counts
        ),
        "multimin_duplicate_filtered_records": str(merge.duplicate_filtered_records),
        "multimin_duplicate_filtered_records_by_count": format_count_metric(
            merge.duplicate_filtered_records_by_count, min_counts
        ),
        "multimin_contained_filtered_records": str(merge.contained_filtered_records),
        "multimin_contained_filtered_records_by_count": format_count_metric(
            merge.contained_filtered_records_by_count, min_counts
        ),
        "multimin_terminal_trimmed_records": str(merge.terminal_trimmed_records),
        "multimin_terminal_trimmed_records_by_count": format_count_metric(
            merge.terminal_trimmed_records_by_count, min_counts
        ),
        "multimin_terminal_trimmed_bases": str(merge.terminal_trimmed_bases),
        "multimin_terminal_trimmed_bases_by_count": format_count_metric(
            merge.terminal_trimmed_bases_by_count, min_counts
        ),
        "multimin_output_records": str(merge.output_records),
        "multimin_output_records_by_count": format_count_metric(
            merge.output_records_by_count, min_counts
        ),
        "multimin_output_bases": str(merge.output_bases),
        "multimin_output_bases_by_count": format_count_metric(
            merge.output_bases_by_count, min_counts
        ),
    }
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerows(rows.items())


if __name__ == "__main__":
    raise SystemExit(main())
