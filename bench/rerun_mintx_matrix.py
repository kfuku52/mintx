#!/usr/bin/env python3
"""Rerun MinTx commands recorded in matrix.tsv with a new run path."""

from __future__ import annotations

import argparse
import csv
import shlex
import subprocess
import sys
import time
from pathlib import Path


FIELDNAMES = [
    "seed",
    "status",
    "returncode",
    "seconds",
    "base_root",
    "new_root",
    "matrix_path",
    "log_path",
    "command",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base-pattern",
        action="append",
        required=True,
        help=(
            "existing run root pattern; may contain {seed}; may be repeated and "
            "the first pattern with matrix-name present is used for each seed"
        ),
    )
    parser.add_argument("--new-pattern", required=True, help="new run root pattern; may contain {seed}")
    parser.add_argument(
        "--seeds",
        default="",
        help="comma-separated seed list; may be combined with repeated --seed",
    )
    parser.add_argument("--seed", action="append", default=[], help="seed to rerun; may be repeated")
    parser.add_argument("--matrix-name", default="matrix.tsv")
    parser.add_argument(
        "--matrix-variant",
        default="bucket",
        help="matrix.tsv row variant whose command should be rerun",
    )
    parser.add_argument(
        "--run-subdir",
        default="bucket",
        help="subdirectory under each run root for logs and report existence checks; use '.' for root",
    )
    parser.add_argument("--report-name", default="mintx.report.tsv")
    parser.add_argument("--log-name", default="rerun.log")
    parser.add_argument("--out", "-o", type=Path, help="write rerun summary TSV here; stdout when omitted")
    parser.add_argument("--dry-run", action="store_true", help="write commands without executing them")
    parser.add_argument(
        "--skip-existing-report",
        action="store_true",
        help="skip a seed when the new run already has run-subdir/report-name",
    )
    parser.add_argument(
        "--allow-missing-replacement",
        action="store_true",
        help="do not fail when the base run path string is absent from the matrix command",
    )
    parser.add_argument(
        "--set-arg",
        action="append",
        default=[],
        metavar="FLAG=VALUE",
        help="set or append a command-line argument before rerunning; may be repeated",
    )
    parser.add_argument(
        "--append-arg",
        action="append",
        default=[],
        metavar="ARG",
        help="append one command-line argument before rerunning; useful for valueless flags; may be repeated",
    )
    parser.add_argument(
        "--boundary-candidate-summary-out",
        type=Path,
        help="optionally summarize rerun boundary-join candidate FASTAs to this TSV",
    )
    parser.add_argument(
        "--boundary-candidate-records-out",
        type=Path,
        help="optional parsed boundary-join candidate records TSV for the summary",
    )
    parser.add_argument(
        "--boundary-candidate-fasta-name",
        default="mintx.component_boundary_join_candidates.fa",
        help="candidate FASTA name under each rerun output directory",
    )
    parser.add_argument(
        "--boundary-candidate-per-record-pattern",
        action="append",
        default=[],
        help=(
            "optional evaluate_sim.py per-record truth pattern; may contain {seed}; "
            "may be repeated and the first existing TSV is used for each seed"
        ),
    )
    parser.add_argument(
        "--boundary-candidate-label-pattern",
        default="seed{seed}",
        help="label pattern used for candidate FASTAs and per-record truth joins",
    )
    parser.add_argument(
        "--boundary-candidate-thresholds",
        help="optional comma-separated abundance thresholds passed to the candidate summarizer",
    )
    parser.add_argument(
        "--boundary-candidate-analysis-out",
        type=Path,
        help="optionally analyze parsed boundary candidate records to this TSV",
    )
    parser.add_argument(
        "--boundary-candidate-analysis-label",
        default="labeled",
        help="input label used when passing parsed records to the candidate analyzer",
    )
    parser.add_argument(
        "--boundary-candidate-gates-out",
        type=Path,
        help="optional numeric gate grid TSV for boundary candidate analysis",
    )
    parser.add_argument(
        "--boundary-candidate-recommend-out",
        type=Path,
        help="optional recommended gate TSV for boundary candidate analysis",
    )
    parser.add_argument(
        "--boundary-candidate-analysis-variant-plan-out",
        type=Path,
        help="optional runner-ready compare-variant plan from boundary candidate analysis",
    )
    parser.add_argument(
        "--boundary-candidate-analysis-base-compare-arg",
        default="",
        help=(
            "bench/compare.py boundary-join replay args forwarded to analyzer "
            "--base-compare-arg when writing a variant plan"
        ),
    )
    parser.add_argument(
        "--boundary-candidate-analysis-compare-variant-prefix",
        default="bjrecord",
        help="compare_variant prefix forwarded to the boundary candidate analyzer",
    )
    parser.add_argument(
        "--boundary-candidate-analysis-require-variant-plan",
        action="store_true",
        help="fail when analyzer variant-plan output has no replay-ready row",
    )
    parser.add_argument(
        "--boundary-candidate-gate",
        action="append",
        default=[],
        help="numeric lower-bound analyzer gate as FIELD=t1,t2,...; may be repeated",
    )
    parser.add_argument(
        "--boundary-candidate-max-gate",
        action="append",
        default=[],
        help="numeric upper-bound analyzer gate as FIELD=t1,t2,...; may be repeated",
    )
    parser.add_argument(
        "--boundary-candidate-compound-gate",
        action="append",
        default=[],
        help="compound analyzer AND gate; may be repeated",
    )
    parser.add_argument(
        "--boundary-candidate-recommend-min-positive-recall",
        type=float,
        help="forwarded analyzer recommendation positive-status recall floor",
    )
    parser.add_argument(
        "--boundary-candidate-recommend-min-truth-supported-recall",
        type=float,
        help="forwarded analyzer recommendation truth-supported recall floor",
    )
    parser.add_argument(
        "--boundary-candidate-recommend-min-truth-contained-recall",
        type=float,
        help="forwarded analyzer recommendation truth-contained recall floor",
    )
    parser.add_argument(
        "--boundary-candidate-recommend-min-records",
        type=int,
        help="forwarded analyzer minimum total records for recommendation",
    )
    parser.add_argument(
        "--boundary-candidate-recommend-min-truth-supported-records",
        type=int,
        help="forwarded analyzer minimum truth-supported records for recommendation",
    )
    parser.add_argument(
        "--boundary-candidate-recommend-min-truth-uncontained-records",
        type=int,
        help="forwarded analyzer minimum truth-uncontained records for recommendation",
    )
    args = parser.parse_args()

    seeds = parse_seed_args(args.seeds, args.seed)
    if not seeds:
        raise SystemExit("at least one seed is required via --seeds or --seed")
    if args.boundary_candidate_records_out and not args.boundary_candidate_summary_out:
        raise SystemExit("--boundary-candidate-records-out requires --boundary-candidate-summary-out")
    validate_boundary_candidate_analysis_args(args)

    rows = rerun_matrix_commands(args, seeds)
    if args.boundary_candidate_summary_out:
        summarize_boundary_candidates(args, rows)
    if args.boundary_candidate_analysis_out:
        analyze_boundary_candidates(args)
    write_tsv(args.out, rows)
    return 1 if any(row["status"] == "failed" for row in rows) else 0


def parse_seed_args(csv_seeds: str, repeated: list[str]) -> list[str]:
    seeds: list[str] = []
    for token in csv_seeds.split(","):
        seed = token.strip()
        if seed:
            seeds.append(seed)
    for seed in repeated:
        clean = seed.strip()
        if clean:
            seeds.append(clean)
    return seeds


def rerun_matrix_commands(args: argparse.Namespace, seeds: list[str]) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    for seed in seeds:
        base_root = select_base_root(args.base_pattern, seed, args.matrix_name)
        new_root = expand_pattern(args.new_pattern, seed)
        matrix_path = base_root / args.matrix_name
        command = matrix_command(matrix_path, args.matrix_variant)
        command = rewrite_command_path(
            command,
            base_root,
            new_root,
            args.allow_missing_replacement,
        )
        command = set_command_args(command, args.set_arg, args.append_arg)
        run_dir = run_output_dir(new_root, args.run_subdir)
        report_path = run_dir / args.report_name
        log_path = run_dir / args.log_name

        if args.skip_existing_report and report_path.is_file():
            rows.append(
                row(
                    seed,
                    "skipped",
                    "",
                    "",
                    base_root,
                    new_root,
                    matrix_path,
                    log_path,
                    command,
                )
            )
            continue
        if args.dry_run:
            rows.append(
                row(
                    seed,
                    "dry_run",
                    "",
                    "",
                    base_root,
                    new_root,
                    matrix_path,
                    log_path,
                    command,
                )
            )
            continue

        run_dir.mkdir(parents=True, exist_ok=True)
        start = time.monotonic()
        with log_path.open("w") as log_handle:
            proc = subprocess.run(
                shlex.split(command),
                stdout=log_handle,
                stderr=subprocess.STDOUT,
                text=True,
            )
        elapsed = time.monotonic() - start
        rows.append(
            row(
                seed,
                "ok" if proc.returncode == 0 else "failed",
                str(proc.returncode),
                format_seconds(elapsed),
                base_root,
                new_root,
                matrix_path,
                log_path,
                command,
            )
        )
    return rows


def expand_pattern(pattern: str, seed: str) -> Path:
    try:
        return Path(pattern.format(seed=seed))
    except KeyError as exc:
        raise SystemExit(f"unknown format key in pattern: {exc}") from exc


def run_output_dir(root: Path, run_subdir: str) -> Path:
    if run_subdir in {"", "."}:
        return root
    return root / run_subdir


def matrix_command(path: Path, variant: str) -> str:
    if not path.is_file():
        raise SystemExit(f"missing matrix: {path}")
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "command" not in (reader.fieldnames or []):
            raise SystemExit(f"matrix has no command column: {path}")
        rows = list(reader)
    if not rows:
        raise SystemExit(f"matrix has no rows: {path}")
    for item in rows:
        if item.get("variant", "") == variant:
            command = item.get("command", "")
            if command:
                return command
            raise SystemExit(f"matrix row has empty command: {path} variant={variant}")
    available = ",".join(row.get("variant", "") for row in rows)
    raise SystemExit(f"matrix variant not found: {path} variant={variant} available={available}")


def rewrite_command_path(
    command: str,
    base_root: Path,
    new_root: Path,
    allow_missing: bool,
) -> str:
    base_text = str(base_root)
    new_text = str(new_root)
    if base_text not in command:
        if allow_missing:
            return command
        raise SystemExit(f"base path {base_text!r} not found in matrix command")
    return command.replace(base_text, new_text)


def set_command_args(command: str, set_args: list[str], append_args: list[str]) -> str:
    if not set_args and not append_args:
        return command
    command_args = shlex.split(command)
    for spec in set_args:
        flag, value = parse_set_arg(spec)
        command_args = set_command_arg(command_args, flag, value)
    command_args.extend(parse_append_args(append_args))
    return shlex.join(command_args)


def parse_append_args(args: list[str]) -> list[str]:
    output: list[str] = []
    for arg in args:
        if not arg:
            raise SystemExit("--append-arg value is empty")
        output.extend(shlex.split(arg))
    return output


def parse_set_arg(spec: str) -> tuple[str, str]:
    if "=" not in spec:
        raise SystemExit(f"--set-arg must be FLAG=VALUE: {spec}")
    flag, value = spec.split("=", 1)
    if not flag:
        raise SystemExit(f"--set-arg flag is empty: {spec}")
    return flag, value


def set_command_arg(command_args: list[str], flag: str, value: str) -> list[str]:
    if not flag.startswith("-"):
        raise SystemExit(f"--set-arg flag must start with '-': {flag}")
    output = []
    replaced = False
    index = 0
    while index < len(command_args):
        if command_args[index] != flag:
            output.append(command_args[index])
            index += 1
            continue
        if not replaced:
            output.extend([flag, value])
            replaced = True
        index += 2 if index + 1 < len(command_args) else 1
    if not replaced:
        output.extend([flag, value])
    return output


def summarize_boundary_candidates(args: argparse.Namespace, rows: list[dict[str, str]]) -> None:
    candidate_specs = []
    per_record_specs = []
    for item in rows:
        if item["status"] not in {"ok", "skipped"}:
            continue
        seed = item["seed"]
        label = format_seed_pattern(args.boundary_candidate_label_pattern, seed)
        run_dir = run_output_dir(Path(item["new_root"]), args.run_subdir)
        candidate_path = run_dir / args.boundary_candidate_fasta_name
        if not candidate_path.is_file():
            raise SystemExit(f"missing boundary candidate FASTA for seed {seed}: {candidate_path}")
        candidate_specs.append(f"{label}={candidate_path}")
        if args.boundary_candidate_per_record_pattern:
            per_record_path = select_existing_pattern_path(
                args.boundary_candidate_per_record_pattern,
                seed,
                f"boundary candidate truth TSV for seed {seed}",
            )
            per_record_specs.append(f"{label}={per_record_path}")
    if not candidate_specs:
        raise SystemExit("no successful or skipped rerun rows to summarize")

    cmd = [
        sys.executable,
        str(Path(__file__).with_name("summarize_boundary_join_candidates.py")),
        *candidate_specs,
        "--out",
        str(args.boundary_candidate_summary_out),
    ]
    if args.boundary_candidate_records_out:
        cmd.extend(["--records-out", str(args.boundary_candidate_records_out)])
    if args.boundary_candidate_thresholds:
        cmd.extend(["--thresholds", args.boundary_candidate_thresholds])
    for spec in per_record_specs:
        cmd.extend(["--per-record", spec])
    subprocess.run(cmd, check=True)


def validate_boundary_candidate_analysis_args(args: argparse.Namespace) -> None:
    analysis_options = [
        args.boundary_candidate_gates_out,
        args.boundary_candidate_recommend_out,
        args.boundary_candidate_analysis_variant_plan_out,
        args.boundary_candidate_analysis_base_compare_arg,
        *args.boundary_candidate_gate,
        *args.boundary_candidate_max_gate,
        *args.boundary_candidate_compound_gate,
        args.boundary_candidate_recommend_min_positive_recall,
        args.boundary_candidate_recommend_min_truth_supported_recall,
        args.boundary_candidate_recommend_min_truth_contained_recall,
        args.boundary_candidate_recommend_min_records,
        args.boundary_candidate_recommend_min_truth_supported_records,
        args.boundary_candidate_recommend_min_truth_uncontained_records,
    ]
    if any(item is not None and item != "" for item in analysis_options):
        if not args.boundary_candidate_analysis_out:
            raise SystemExit(
                "boundary candidate analysis options require --boundary-candidate-analysis-out"
            )
    if args.boundary_candidate_analysis_out and not args.boundary_candidate_records_out:
        raise SystemExit(
            "--boundary-candidate-analysis-out requires --boundary-candidate-records-out"
        )
    if (
        args.boundary_candidate_analysis_base_compare_arg
        and not args.boundary_candidate_analysis_variant_plan_out
    ):
        raise SystemExit(
            "--boundary-candidate-analysis-base-compare-arg requires "
            "--boundary-candidate-analysis-variant-plan-out"
        )
    if (
        args.boundary_candidate_analysis_variant_plan_out
        and not args.boundary_candidate_analysis_base_compare_arg.strip()
    ):
        raise SystemExit(
            "--boundary-candidate-analysis-variant-plan-out requires "
            "--boundary-candidate-analysis-base-compare-arg"
        )
    if (
        args.boundary_candidate_analysis_require_variant_plan
        and not args.boundary_candidate_analysis_variant_plan_out
    ):
        raise SystemExit(
            "--boundary-candidate-analysis-require-variant-plan requires "
            "--boundary-candidate-analysis-variant-plan-out"
        )


def analyze_boundary_candidates(args: argparse.Namespace) -> None:
    if not args.boundary_candidate_records_out.is_file():
        raise SystemExit(
            f"missing boundary candidate records TSV: {args.boundary_candidate_records_out}"
        )
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("analyze_boundary_join_candidate_records.py")),
        f"{args.boundary_candidate_analysis_label}={args.boundary_candidate_records_out}",
        "--out",
        str(args.boundary_candidate_analysis_out),
    ]
    if args.boundary_candidate_gates_out:
        cmd.extend(["--gates-out", str(args.boundary_candidate_gates_out)])
    if args.boundary_candidate_recommend_out:
        cmd.extend(["--recommend-out", str(args.boundary_candidate_recommend_out)])
    if args.boundary_candidate_analysis_variant_plan_out:
        cmd.extend(
            [
                "--variant-plan-out",
                str(args.boundary_candidate_analysis_variant_plan_out),
                "--base-compare-arg",
                args.boundary_candidate_analysis_base_compare_arg,
                "--compare-variant-prefix",
                args.boundary_candidate_analysis_compare_variant_prefix,
            ]
        )
    if args.boundary_candidate_analysis_require_variant_plan:
        cmd.append("--require-variant-plan")
    for gate in args.boundary_candidate_gate:
        cmd.extend(["--gate", gate])
    for gate in args.boundary_candidate_max_gate:
        cmd.extend(["--max-gate", gate])
    for gate in args.boundary_candidate_compound_gate:
        cmd.extend(["--compound-gate", gate])
    append_optional_analysis_arg(
        cmd,
        "--recommend-min-positive-recall",
        args.boundary_candidate_recommend_min_positive_recall,
    )
    append_optional_analysis_arg(
        cmd,
        "--recommend-min-truth-supported-recall",
        args.boundary_candidate_recommend_min_truth_supported_recall,
    )
    append_optional_analysis_arg(
        cmd,
        "--recommend-min-truth-contained-recall",
        args.boundary_candidate_recommend_min_truth_contained_recall,
    )
    append_optional_analysis_arg(
        cmd,
        "--recommend-min-records",
        args.boundary_candidate_recommend_min_records,
    )
    append_optional_analysis_arg(
        cmd,
        "--recommend-min-truth-supported-records",
        args.boundary_candidate_recommend_min_truth_supported_records,
    )
    append_optional_analysis_arg(
        cmd,
        "--recommend-min-truth-uncontained-records",
        args.boundary_candidate_recommend_min_truth_uncontained_records,
    )
    subprocess.run(cmd, check=True)


def append_optional_analysis_arg(cmd: list[str], flag: str, value: float | int | None) -> None:
    if value is not None:
        cmd.extend([flag, str(value)])


def format_seed_pattern(pattern: str, seed: str) -> str:
    try:
        return pattern.format(seed=seed)
    except KeyError as exc:
        raise SystemExit(f"unknown format key in label pattern: {exc}") from exc


def select_base_root(patterns: list[str], seed: str, matrix_name: str) -> Path:
    candidates = [expand_pattern(pattern, seed) for pattern in patterns]
    for root in candidates:
        if (root / matrix_name).is_file():
            return root
    paths = ", ".join(str(root / matrix_name) for root in candidates)
    raise SystemExit(f"missing matrix for seed {seed}; checked: {paths}")


def select_existing_pattern_path(patterns: list[str], seed: str, description: str) -> Path:
    candidates = [expand_pattern(pattern, seed) for pattern in patterns]
    for path in candidates:
        if path.is_file():
            return path
    paths = ", ".join(str(path) for path in candidates)
    raise SystemExit(f"missing {description}; checked: {paths}")


def format_seconds(value: float) -> str:
    return f"{value:.3f}"


def row(
    seed: str,
    status: str,
    returncode: str,
    seconds: str,
    base_root: Path,
    new_root: Path,
    matrix_path: Path,
    log_path: Path,
    command: str,
) -> dict[str, str]:
    return {
        "seed": seed,
        "status": status,
        "returncode": returncode,
        "seconds": seconds,
        "base_root": str(base_root),
        "new_root": str(new_root),
        "matrix_path": str(matrix_path),
        "log_path": str(log_path),
        "command": command,
    }


def write_tsv(path: Path | None, rows: list[dict[str, str]]) -> None:
    if path is None:
        writer = csv.DictWriter(sys.stdout, delimiter="\t", fieldnames=FIELDNAMES, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=FIELDNAMES)
        writer.writeheader()
        writer.writerows(rows)
    print(path)


if __name__ == "__main__":
    raise SystemExit(main())
