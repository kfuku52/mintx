#!/usr/bin/env python3
"""Run the Swiss-Prot/remap backend matrix through bench/compare.py."""

from __future__ import annotations

import argparse
import csv
import shlex
import shutil
import subprocess
import sys
from pathlib import Path


PROFILES = [
    "mintx_swissprot_sketch_internal",
    "mintx_swissprot_sketch_bowtie2",
    "mintx_swissprot_diamond_internal",
    "mintx_swissprot_diamond_bowtie2",
]

FIELDS = [
    "tool",
    "swissprot_backend",
    "swissprot_uses_diamond",
    "read_remap_backend",
    "read_remap_uses_bowtie2",
    "status",
    "seconds",
    "workflow_seconds_with_remap",
    "remap_fraction_of_workflow",
    "peak_rss_bytes",
    "eval_full_interval_recall",
    "eval_full_interval_or_truth_contained_recall",
    "eval_interval_covered_75_recall",
    "eval_mean_transcript_coverage",
    "eval_full_transcript_kmer_recall",
    "eval_kmer_precision",
    "assembly_records",
    "assembly_total_bases",
    "remap_status",
    "remap_method",
    "skip_reason",
    "command",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--truth")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--mintx-bin", default="./target/release/mintx")
    parser.add_argument("--mintx-revcomp-right", action="store_true")
    parser.add_argument("--mintx-revcomp-left", action="store_true")
    parser.add_argument("--mintx-db-dir")
    parser.add_argument("--mintx-swissprot-fasta")
    parser.add_argument("--mintx-no-auto-download-db", action="store_true")
    parser.add_argument("--mintx-diamond-bin", default="diamond")
    parser.add_argument("--mintx-swissprot-diamond-threads", type=int)
    parser.add_argument("--mintx-swissprot-sketch-max-query-fanout", type=int)
    parser.add_argument("--bowtie2", default="bowtie2")
    parser.add_argument("--bowtie2-build", default="bowtie2-build")
    parser.add_argument(
        "--mintx-component-preset",
        default="degraded-recall-full-chase-noisy",
    )
    parser.add_argument(
        "--extra-compare-arg",
        action="append",
        default=[],
        help="extra argument forwarded to bench/compare.py; may be repeated",
    )
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()

    args.outdir.mkdir(parents=True, exist_ok=True)
    runnable, skipped = partition_profiles(args)
    compare_summary = args.outdir / "summary.compare.tsv"
    command = build_compare_command(args, runnable, compare_summary.parent)

    if args.dry_run:
        write_text(args.outdir / "command.txt", shlex.join(command) + "\n")
        rows = [dry_run_row(profile, command) for profile in runnable]
        rows.extend(skipped)
        write_matrix(args.outdir / "summary.tsv", rows)
        print(args.outdir / "summary.tsv")
        return 0

    compare_rows: list[dict[str, str]] = []
    if runnable:
        proc = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        write_text(args.outdir / "compare.log", proc.stdout + proc.stderr)
        if proc.returncode != 0:
            raise SystemExit(proc.returncode)
        produced = args.outdir / "summary.tsv"
        if produced != compare_summary:
            produced.replace(compare_summary)
        compare_rows = read_tsv(compare_summary)

    rows = [matrix_row(row) for row in compare_rows]
    rows.extend(skipped)
    write_matrix(args.outdir / "summary.tsv", rows)
    print(args.outdir / "summary.tsv")
    return 0


def partition_profiles(args: argparse.Namespace) -> tuple[list[str], list[dict[str, str]]]:
    runnable: list[str] = []
    skipped: list[dict[str, str]] = []
    bowtie2_ok = executable_available(args.bowtie2)
    bowtie2_build_ok = executable_available(args.bowtie2_build)
    for profile in PROFILES:
        if profile.endswith("_bowtie2") and not (bowtie2_ok and bowtie2_build_ok):
            reason = []
            if not bowtie2_ok:
                reason.append(f"missing {args.bowtie2}")
            if not bowtie2_build_ok:
                reason.append(f"missing {args.bowtie2_build}")
            row = matrix_row({"tool": profile, "status": "skipped"})
            row["skip_reason"] = "; ".join(reason)
            skipped.append(row)
        else:
            runnable.append(profile)
    return runnable, skipped


def executable_available(value: str) -> bool:
    path = Path(value)
    if path.parent != Path("."):
        return path.exists() and path.is_file()
    return shutil.which(value) is not None


def build_compare_command(
    args: argparse.Namespace,
    profiles: list[str],
    outdir: Path,
) -> list[str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("compare.py")),
        "--left",
        args.left,
        "--outdir",
        str(outdir),
        "--tools",
        ",".join(profiles),
        "--mintx-bin",
        args.mintx_bin,
        "--threads",
        str(args.threads),
        "--per-transcript-details",
        "--per-record-details",
        "--read-remap",
        "--mintx-component-preset",
        args.mintx_component_preset,
        "--mintx-swissprot-candidate-summary",
        "auto",
        "--bowtie2",
        args.bowtie2,
        "--bowtie2-build",
        args.bowtie2_build,
    ]
    if args.right:
        cmd.extend(["--right", args.right])
    if args.truth:
        cmd.extend(["--truth", args.truth])
    if args.mintx_revcomp_right:
        cmd.append("--mintx-revcomp-right")
    if args.mintx_revcomp_left:
        cmd.append("--mintx-revcomp-left")
    if args.mintx_db_dir:
        cmd.extend(["--mintx-db-dir", args.mintx_db_dir])
    if args.mintx_swissprot_fasta:
        cmd.extend(["--mintx-swissprot-fasta", args.mintx_swissprot_fasta])
    if args.mintx_no_auto_download_db:
        cmd.append("--mintx-no-auto-download-db")
    if args.mintx_diamond_bin:
        cmd.extend(["--mintx-diamond-bin", args.mintx_diamond_bin])
    if args.mintx_swissprot_diamond_threads is not None:
        cmd.extend(
            [
                "--mintx-swissprot-diamond-threads",
                str(args.mintx_swissprot_diamond_threads),
            ]
        )
    if args.mintx_swissprot_sketch_max_query_fanout is not None:
        cmd.extend(
            [
                "--mintx-swissprot-sketch-max-query-fanout",
                str(args.mintx_swissprot_sketch_max_query_fanout),
            ]
        )
    cmd.extend(args.extra_compare_arg)
    return cmd


def dry_run_row(profile: str, command: list[str]) -> dict[str, str]:
    row = matrix_row({"tool": profile, "status": "dry_run"})
    row["command"] = shlex.join(command)
    return row


def matrix_row(row: dict[str, str]) -> dict[str, str]:
    tool = row.get("tool", "")
    swissprot_backend = "diamond" if "_diamond_" in tool else "sketch"
    remap_backend = "bowtie2" if tool.endswith("_bowtie2") else "internal"
    out = {field: "" for field in FIELDS}
    out.update(
        {
            "tool": tool,
            "swissprot_backend": swissprot_backend,
            "swissprot_uses_diamond": "true" if swissprot_backend == "diamond" else "false",
            "read_remap_backend": remap_backend,
            "read_remap_uses_bowtie2": "true" if remap_backend == "bowtie2" else "false",
            "status": row.get("status", ""),
            "remap_method": remap_backend,
        }
    )
    for field in FIELDS:
        if field in out and field in row and row[field] != "":
            out[field] = row[field]
    return out


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_matrix(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


if __name__ == "__main__":
    raise SystemExit(main())
