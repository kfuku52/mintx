#!/usr/bin/env python3
"""Scan MinTx read-extension runs for near-below gene/isoform targets."""

from __future__ import annotations

import argparse
import csv
import re
import shlex
import subprocess
import sys
from pathlib import Path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--report",
        action="append",
        required=True,
        type=Path,
        help="mintx_readext.report.tsv; may be repeated",
    )
    parser.add_argument("--out", required=True, type=Path, help="summary TSV")
    parser.add_argument(
        "--workdir",
        required=True,
        type=Path,
        help="directory for generated eval/coverage/target TSVs",
    )
    parser.add_argument("--target-fraction", type=float, default=0.95)
    parser.add_argument("--near-fraction", type=float, default=0.90)
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--tool", default="mintx")
    args = parser.parse_args()

    rows = []
    for report in args.report:
        case = case_name(report)
        case_dir = args.workdir / safe_name(case)
        case_dir.mkdir(parents=True, exist_ok=True)
        info = inputs_from_report(report)
        eval_out = case_dir / "gene_isoform_eval.tsv"
        per_record_out = case_dir / "gene_isoform.per_record.tsv"
        split_out = case_dir / "gene_isoform.splits.tsv"
        coverage_out = case_dir / "gene_isoform.coverage_hit.tsv"
        targets_out = case_dir / "near_below_targets.tsv"
        run(
            [
                sys.executable,
                str(Path(__file__).with_name("evaluate_gene_isoform_calls.py")),
                "--truth",
                str(info.truth),
                "--assembly",
                str(info.assembly),
                "--tool",
                args.tool,
                "--out",
                str(eval_out),
                "--per-record-out",
                str(per_record_out),
                "--split-diagnostics-out",
                str(split_out),
                "--coverage-hit-diagnostics-out",
                str(coverage_out),
                "-k",
                str(args.k),
                "--coverage-hit-min-transcript-kmer-fraction",
                str(args.target_fraction),
            ]
        )
        run(
            [
                sys.executable,
                str(Path(__file__).with_name("summarize_coverage_hit_stitch_targets.py")),
                "--coverage-hit",
                str(coverage_out),
                "--out",
                str(targets_out),
                "--target-fraction",
                str(args.target_fraction),
                "--near-fraction",
                str(args.near_fraction),
                "-k",
                str(args.k),
            ]
        )
        target_rows = read_tsv(targets_out)
        rows.append(
            {
                "case": case,
                "report": str(report),
                "assembly": str(info.assembly),
                "truth": str(info.truth),
                "left": str(info.left),
                "right": str(info.right) if info.right else "",
                "coverage_hit": str(coverage_out),
                "near_below_targets": str(targets_out),
                "target_rows": str(len(target_rows)),
                "target_genes": str(
                    len({row.get("output_gene", "") for row in target_rows if row.get("output_gene", "")})
                ),
                "target_transcripts": str(
                    sum(int(row.get("near_target_count", "0") or 0) for row in target_rows)
                ),
                "target_gene_ids": ",".join(
                    sorted({row.get("output_gene", "") for row in target_rows if row.get("output_gene", "")})
                ),
            }
        )
    write_tsv(args.out, rows)
    print(args.out)
    return 0


class RunInputs:
    def __init__(
        self,
        assembly: Path,
        left: Path,
        right: Path | None,
        truth: Path,
    ) -> None:
        self.assembly = assembly
        self.left = left
        self.right = right
        self.truth = truth


def inputs_from_report(report: Path) -> RunInputs:
    values = read_key_value_report(report)
    cmd = values.get("readext_mintx_command", "")
    if not cmd:
        raise ValueError(f"{report}: missing readext_mintx_command")
    parts = shlex.split(cmd)
    left = option_value(parts, "-1")
    right = option_value(parts, "-2", required=False)
    assembly = option_value(parts, "--component-paths")
    if left is None or assembly is None:
        raise ValueError(f"{report}: cannot parse -1/--component-paths from command")
    left_path = Path(left)
    truth = infer_truth_path(left_path)
    return RunInputs(
        assembly=Path(assembly),
        left=left_path,
        right=Path(right) if right else None,
        truth=truth,
    )


def read_key_value_report(path: Path) -> dict[str, str]:
    values = {}
    with path.open(newline="") as handle:
        for row in csv.reader(handle, delimiter="\t"):
            if len(row) >= 2:
                values[row[0]] = row[1]
    return values


def option_value(parts: list[str], name: str, required: bool = True) -> str | None:
    try:
        idx = parts.index(name)
    except ValueError:
        if required:
            raise
        return None
    if idx + 1 >= len(parts):
        if required:
            raise ValueError(f"missing value for {name}")
        return None
    return parts[idx + 1]


def infer_truth_path(left: Path) -> Path:
    candidates = [
        left.with_name("sim.transcripts.fa"),
        left.with_name("isoform.transcripts.fa"),
        left.with_name("iso.transcripts.fa"),
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    raise FileNotFoundError(
        f"cannot infer truth FASTA next to {left}; tried "
        + ", ".join(str(candidate) for candidate in candidates)
    )


def case_name(report: Path) -> str:
    parts = report.parts
    try:
        work_idx = parts.index("work")
    except ValueError:
        useful = parts[-3:]
    else:
        useful = parts[work_idx + 1 : -1]
    return "/".join(useful) or report.parent.name


def safe_name(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "__", name).strip("_") or "case"


def run(cmd: list[str]) -> None:
    subprocess.run(cmd, check=True)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "case",
        "report",
        "assembly",
        "truth",
        "left",
        "right",
        "coverage_hit",
        "near_below_targets",
        "target_rows",
        "target_genes",
        "target_transcripts",
        "target_gene_ids",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
