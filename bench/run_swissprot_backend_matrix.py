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
PROFILE_SET = set(PROFILES)

FIELDS = [
    "cycle",
    "dataset_label",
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
    "eval_partial_or_full_transcript_recall",
    "eval_interval_covered_75_recall",
    "eval_mean_transcript_coverage",
    "eval_full_transcript_kmer_recall",
    "eval_kmer_precision",
    "eval_uncontained_contigs",
    "eval_path_chimeric_rate",
    "assembly_records",
    "assembly_total_bases",
    "read_terminal_mate_union_rescue_replay_as_assembly_gate_status",
    "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained",
    "read_terminal_mate_union_rescue_replay_as_assembly_delta_uncontained_per_full_plus",
    "read_terminal_mate_union_rescue_replay_as_assembly_delta_path_chimeric_rate",
    "read_terminal_mate_union_rescue_replay_as_assembly_delta_path_chimeric_rate_per_full_plus",
    "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_records",
    "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_total_bases",
    "read_terminal_mate_union_rescue_replay_terminal_kmer_extend_max_add_per_side",
    "remap_status",
    "remap_method",
    "skip_reason",
    "left",
    "right",
    "truth",
    "command",
]

COMPARISON_FIELDS = [
    "cycle",
    "dataset_label",
    "read_remap_backend",
    "status",
    "sketch_tool",
    "diamond_tool",
    "sketch_status",
    "diamond_status",
    "sketch_seconds",
    "diamond_seconds",
    "diamond_to_sketch_seconds_ratio",
    "sketch_peak_rss_mib",
    "diamond_peak_rss_mib",
    "diamond_to_sketch_rss_ratio",
    "sketch_full_contained_recall",
    "diamond_full_contained_recall",
    "diamond_minus_sketch_full_contained_recall",
    "sketch_partial_or_full_recall",
    "diamond_partial_or_full_recall",
    "diamond_minus_sketch_partial_or_full_recall",
    "sketch_mean_transcript_coverage",
    "diamond_mean_transcript_coverage",
    "diamond_minus_sketch_mean_transcript_coverage",
    "skip_reason",
]

REMAP_COMPARISON_FIELDS = [
    "cycle",
    "dataset_label",
    "swissprot_backend",
    "status",
    "internal_tool",
    "bowtie2_tool",
    "internal_status",
    "bowtie2_status",
    "internal_seconds",
    "bowtie2_seconds",
    "bowtie2_to_internal_seconds_ratio",
    "internal_peak_rss_mib",
    "bowtie2_peak_rss_mib",
    "bowtie2_to_internal_rss_ratio",
    "internal_full_contained_recall",
    "bowtie2_full_contained_recall",
    "bowtie2_minus_internal_full_contained_recall",
    "internal_partial_or_full_recall",
    "bowtie2_partial_or_full_recall",
    "bowtie2_minus_internal_partial_or_full_recall",
    "internal_mean_transcript_coverage",
    "bowtie2_mean_transcript_coverage",
    "bowtie2_minus_internal_mean_transcript_coverage",
    "skip_reason",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dataset",
        action="append",
        default=[],
        help=(
            "dataset in LABEL=LEFT,RIGHT,TRUTH form; RIGHT or TRUTH may be empty. "
            "May be repeated. When omitted, --left/--right/--truth are used."
        ),
    )
    parser.add_argument("--left")
    parser.add_argument("--right")
    parser.add_argument("--truth")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument(
        "--cycle",
        default="",
        help="reported cycle label, for example Cycle604 or 604",
    )
    parser.add_argument(
        "--profiles",
        default=",".join(PROFILES),
        help=(
            "comma-separated profiles to run; default is the full Swiss-Prot/remap "
            f"matrix: {','.join(PROFILES)}"
        ),
    )
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument(
        "--mintx-bin", default="./target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument("--mintx-revcomp-right", action="store_true")
    parser.add_argument("--mintx-revcomp-left", action="store_true")
    parser.add_argument("--mintx-db-dir")
    parser.add_argument("--mintx-swissprot-fasta")
    parser.add_argument("--mintx-no-auto-download-db", action="store_true")
    parser.add_argument("--mintx-diamond-bin", default="diamond")
    parser.add_argument("--mintx-swissprot-diamond-threads", type=int)
    parser.add_argument("--mintx-swissprot-sketch-max-query-fanout", type=int)
    parser.add_argument(
        "--mintx-swissprot-candidate-summary",
        default="off",
        help=(
            "forward --mintx-swissprot-candidate-summary to bench/compare.py; "
            "use auto when candidate-level Swiss-Prot calibration is part of the comparison"
        ),
    )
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

    profiles = parse_profiles(args.profiles)
    datasets = dataset_specs(args)
    args.outdir.mkdir(parents=True, exist_ok=True)

    if args.dry_run:
        rows: list[dict[str, str]] = []
        commands: list[str] = []
        for dataset in datasets:
            runnable, skipped = partition_profiles(args, dataset, profiles)
            command = build_compare_command(
                args,
                dataset,
                runnable,
                dataset_outdir(args.outdir, dataset, len(datasets)),
            )
            commands.append(shlex.join(command))
            rows.extend(
                dry_run_row(profile, command, dataset, args.cycle)
                for profile in runnable
            )
            rows.extend(skipped)
        write_text(args.outdir / "command.txt", "\n".join(commands) + "\n")
        write_matrix(args.outdir / "summary.tsv", rows)
        write_comparison(
            args.outdir / "backend_comparison.tsv",
            backend_comparison_rows(rows),
        )
        write_remap_comparison(
            args.outdir / "remap_backend_comparison.tsv",
            remap_backend_comparison_rows(rows),
        )
        print(args.outdir / "summary.tsv")
        return 0

    rows = []
    for dataset in datasets:
        runnable, skipped = partition_profiles(args, dataset, profiles)
        run_outdir = dataset_outdir(args.outdir, dataset, len(datasets))
        compare_summary = run_outdir / "summary.compare.tsv"
        command = build_compare_command(args, dataset, runnable, run_outdir)
        compare_rows: list[dict[str, str]] = []
        if runnable:
            proc = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            write_text(run_outdir / "compare.log", proc.stdout + proc.stderr)
            if proc.returncode != 0:
                raise SystemExit(proc.returncode)
            produced = run_outdir / "summary.tsv"
            if produced != compare_summary:
                produced.replace(compare_summary)
            compare_rows = read_tsv(compare_summary)
        rows.extend(matrix_row(row, dataset, args.cycle) for row in compare_rows)
        rows.extend(skipped)
    write_matrix(args.outdir / "summary.tsv", rows)
    write_comparison(
        args.outdir / "backend_comparison.tsv",
        backend_comparison_rows(rows),
    )
    write_remap_comparison(
        args.outdir / "remap_backend_comparison.tsv",
        remap_backend_comparison_rows(rows),
    )
    print(args.outdir / "summary.tsv")
    return 0


class DatasetSpec:
    def __init__(self, label: str, left: str, right: str = "", truth: str = "") -> None:
        self.label = label
        self.left = left
        self.right = right
        self.truth = truth


def dataset_specs(args: argparse.Namespace) -> list[DatasetSpec]:
    if args.dataset:
        return [parse_dataset_spec(spec) for spec in args.dataset]
    if not args.left:
        raise SystemExit("--left is required when --dataset is not used")
    return [DatasetSpec("dataset", args.left, args.right or "", args.truth or "")]


def parse_dataset_spec(spec: str) -> DatasetSpec:
    if "=" not in spec:
        raise SystemExit(f"dataset must be LABEL=LEFT,RIGHT,TRUTH: {spec}")
    label, paths = spec.split("=", 1)
    if not label:
        raise SystemExit(f"dataset label is empty: {spec}")
    parts = paths.split(",")
    if len(parts) > 3 or not parts[0]:
        raise SystemExit(f"dataset must be LABEL=LEFT,RIGHT,TRUTH: {spec}")
    parts.extend([""] * (3 - len(parts)))
    return DatasetSpec(label, parts[0], parts[1], parts[2])


def dataset_outdir(root: Path, dataset: DatasetSpec, dataset_count: int) -> Path:
    if dataset_count == 1:
        return root
    return root / safe_path_part(dataset.label)


def safe_path_part(value: str) -> str:
    safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in value.strip())
    return safe or "dataset"


def parse_profiles(value: str) -> list[str]:
    profiles = [part.strip() for part in value.split(",") if part.strip()]
    if not profiles:
        raise SystemExit("--profiles must include at least one profile")
    unknown = [profile for profile in profiles if profile not in PROFILE_SET]
    if unknown:
        raise SystemExit(
            "unknown --profiles value(s): "
            + ", ".join(unknown)
            + "; expected one or more of "
            + ", ".join(PROFILES)
        )
    seen: set[str] = set()
    out: list[str] = []
    for profile in profiles:
        if profile in seen:
            continue
        seen.add(profile)
        out.append(profile)
    return out


def partition_profiles(
    args: argparse.Namespace,
    dataset: DatasetSpec,
    profiles: list[str],
) -> tuple[list[str], list[dict[str, str]]]:
    runnable: list[str] = []
    skipped: list[dict[str, str]] = []
    bowtie2_ok = executable_available(args.bowtie2)
    bowtie2_build_ok = executable_available(args.bowtie2_build)
    for profile in profiles:
        if profile.endswith("_bowtie2") and not (bowtie2_ok and bowtie2_build_ok):
            reason = []
            if not bowtie2_ok:
                reason.append(f"missing {args.bowtie2}")
            if not bowtie2_build_ok:
                reason.append(f"missing {args.bowtie2_build}")
            row = matrix_row(
                {"tool": profile, "status": "skipped"},
                dataset,
                args.cycle,
            )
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
    dataset: DatasetSpec,
    profiles: list[str],
    outdir: Path,
) -> list[str]:
    cmd = [
        sys.executable,
        str(Path(__file__).with_name("compare.py")),
        "--left",
        dataset.left,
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
        "--bowtie2",
        args.bowtie2,
        "--bowtie2-build",
        args.bowtie2_build,
    ]
    if args.mintx_swissprot_candidate_summary.lower() != "off":
        cmd.extend(
            [
                "--mintx-swissprot-candidate-summary",
                args.mintx_swissprot_candidate_summary,
            ]
        )
    if dataset.right:
        cmd.extend(["--right", dataset.right])
    if dataset.truth:
        cmd.extend(["--truth", dataset.truth])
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


def dry_run_row(
    profile: str,
    command: list[str],
    dataset: DatasetSpec,
    cycle: str = "",
) -> dict[str, str]:
    row = matrix_row({"tool": profile, "status": "dry_run"}, dataset, cycle)
    row["command"] = shlex.join(command)
    return row


def matrix_row(
    row: dict[str, str],
    dataset: DatasetSpec,
    cycle: str = "",
) -> dict[str, str]:
    tool = row.get("tool", "")
    swissprot_backend = "diamond" if "_diamond_" in tool else "sketch"
    remap_backend = "bowtie2" if tool.endswith("_bowtie2") else "internal"
    out = {field: "" for field in FIELDS}
    out.update(
        {
            "cycle": cycle,
            "dataset_label": dataset.label,
            "tool": tool,
            "swissprot_backend": swissprot_backend,
            "swissprot_uses_diamond": "true" if swissprot_backend == "diamond" else "false",
            "read_remap_backend": remap_backend,
            "read_remap_uses_bowtie2": "true" if remap_backend == "bowtie2" else "false",
            "status": row.get("status", ""),
            "remap_method": remap_backend,
            "left": dataset.left,
            "right": dataset.right,
            "truth": dataset.truth,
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


def backend_comparison_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by_dataset_remap_backend: dict[tuple[str, str], dict[str, dict[str, str]]] = {}
    for row in rows:
        dataset = row.get("dataset_label", "")
        remap = row.get("read_remap_backend", "")
        swissprot_backend = row.get("swissprot_backend", "")
        if swissprot_backend not in {"sketch", "diamond"}:
            continue
        by_dataset_remap_backend.setdefault((dataset, remap), {})[
            swissprot_backend
        ] = row
    out: list[dict[str, str]] = []
    for (dataset, remap), pair in sorted(by_dataset_remap_backend.items()):
        sketch = pair.get("sketch")
        diamond = pair.get("diamond")
        if not sketch or not diamond:
            continue
        out.append(backend_comparison_row(dataset, remap, sketch, diamond))
    return out


def remap_backend_comparison_rows(rows: list[dict[str, str]]) -> list[dict[str, str]]:
    by_dataset_swissprot_backend: dict[tuple[str, str], dict[str, dict[str, str]]] = {}
    for row in rows:
        dataset = row.get("dataset_label", "")
        swissprot = row.get("swissprot_backend", "")
        remap_backend = row.get("read_remap_backend", "")
        if remap_backend not in {"internal", "bowtie2"}:
            continue
        by_dataset_swissprot_backend.setdefault((dataset, swissprot), {})[
            remap_backend
        ] = row
    out: list[dict[str, str]] = []
    for (dataset, swissprot), pair in sorted(by_dataset_swissprot_backend.items()):
        internal = pair.get("internal")
        bowtie2 = pair.get("bowtie2")
        if not internal or not bowtie2:
            continue
        out.append(remap_backend_comparison_row(dataset, swissprot, internal, bowtie2))
    return out


def backend_comparison_row(
    dataset: str,
    remap: str,
    sketch: dict[str, str],
    diamond: dict[str, str],
) -> dict[str, str]:
    row = {field: "" for field in COMPARISON_FIELDS}
    row.update(
        {
            "cycle": sketch.get("cycle") or diamond.get("cycle", ""),
            "dataset_label": dataset,
            "read_remap_backend": remap,
            "sketch_tool": sketch.get("tool", ""),
            "diamond_tool": diamond.get("tool", ""),
            "sketch_status": sketch.get("status", ""),
            "diamond_status": diamond.get("status", ""),
            "sketch_seconds": sketch.get("seconds", ""),
            "diamond_seconds": diamond.get("seconds", ""),
            "sketch_full_contained_recall": sketch.get(
                "eval_full_interval_or_truth_contained_recall", ""
            ),
            "diamond_full_contained_recall": diamond.get(
                "eval_full_interval_or_truth_contained_recall", ""
            ),
            "sketch_partial_or_full_recall": sketch.get(
                "eval_partial_or_full_transcript_recall", ""
            )
            or sketch.get(
                "eval_interval_covered_75_recall", ""
            ),
            "diamond_partial_or_full_recall": diamond.get(
                "eval_partial_or_full_transcript_recall", ""
            )
            or diamond.get(
                "eval_interval_covered_75_recall", ""
            ),
            "sketch_mean_transcript_coverage": sketch.get(
                "eval_mean_transcript_coverage", ""
            ),
            "diamond_mean_transcript_coverage": diamond.get(
                "eval_mean_transcript_coverage", ""
            ),
        }
    )
    row["status"] = comparison_status(sketch, diamond)
    row["skip_reason"] = "; ".join(
        unique_nonempty(
            [sketch.get("skip_reason", ""), diamond.get("skip_reason", "")]
        )
    )
    row["diamond_to_sketch_seconds_ratio"] = ratio_field(
        diamond.get("seconds", ""),
        sketch.get("seconds", ""),
    )
    row["sketch_peak_rss_mib"] = mib_field(sketch.get("peak_rss_bytes", ""))
    row["diamond_peak_rss_mib"] = mib_field(diamond.get("peak_rss_bytes", ""))
    row["diamond_to_sketch_rss_ratio"] = ratio_field(
        diamond.get("peak_rss_bytes", ""),
        sketch.get("peak_rss_bytes", ""),
    )
    row["diamond_minus_sketch_full_contained_recall"] = delta_field(
        diamond.get("eval_full_interval_or_truth_contained_recall", ""),
        sketch.get("eval_full_interval_or_truth_contained_recall", ""),
    )
    row["diamond_minus_sketch_partial_or_full_recall"] = delta_field(
        diamond.get("eval_partial_or_full_transcript_recall", "")
        or diamond.get("eval_interval_covered_75_recall", ""),
        sketch.get("eval_partial_or_full_transcript_recall", "")
        or sketch.get("eval_interval_covered_75_recall", ""),
    )
    row["diamond_minus_sketch_mean_transcript_coverage"] = delta_field(
        diamond.get("eval_mean_transcript_coverage", ""),
        sketch.get("eval_mean_transcript_coverage", ""),
    )
    return row


def remap_backend_comparison_row(
    dataset: str,
    swissprot: str,
    internal: dict[str, str],
    bowtie2: dict[str, str],
) -> dict[str, str]:
    row = {field: "" for field in REMAP_COMPARISON_FIELDS}
    row.update(
        {
            "cycle": internal.get("cycle") or bowtie2.get("cycle", ""),
            "dataset_label": dataset,
            "swissprot_backend": swissprot,
            "internal_tool": internal.get("tool", ""),
            "bowtie2_tool": bowtie2.get("tool", ""),
            "internal_status": internal.get("status", ""),
            "bowtie2_status": bowtie2.get("status", ""),
            "internal_seconds": internal.get("seconds", ""),
            "bowtie2_seconds": bowtie2.get("seconds", ""),
            "internal_full_contained_recall": internal.get(
                "eval_full_interval_or_truth_contained_recall", ""
            ),
            "bowtie2_full_contained_recall": bowtie2.get(
                "eval_full_interval_or_truth_contained_recall", ""
            ),
            "internal_partial_or_full_recall": internal.get(
                "eval_partial_or_full_transcript_recall", ""
            )
            or internal.get(
                "eval_interval_covered_75_recall", ""
            ),
            "bowtie2_partial_or_full_recall": bowtie2.get(
                "eval_partial_or_full_transcript_recall", ""
            )
            or bowtie2.get(
                "eval_interval_covered_75_recall", ""
            ),
            "internal_mean_transcript_coverage": internal.get(
                "eval_mean_transcript_coverage", ""
            ),
            "bowtie2_mean_transcript_coverage": bowtie2.get(
                "eval_mean_transcript_coverage", ""
            ),
        }
    )
    row["status"] = remap_comparison_status(internal, bowtie2)
    row["skip_reason"] = "; ".join(
        unique_nonempty(
            [internal.get("skip_reason", ""), bowtie2.get("skip_reason", "")]
        )
    )
    row["bowtie2_to_internal_seconds_ratio"] = ratio_field(
        bowtie2.get("seconds", ""),
        internal.get("seconds", ""),
    )
    row["internal_peak_rss_mib"] = mib_field(internal.get("peak_rss_bytes", ""))
    row["bowtie2_peak_rss_mib"] = mib_field(bowtie2.get("peak_rss_bytes", ""))
    row["bowtie2_to_internal_rss_ratio"] = ratio_field(
        bowtie2.get("peak_rss_bytes", ""),
        internal.get("peak_rss_bytes", ""),
    )
    row["bowtie2_minus_internal_full_contained_recall"] = delta_field(
        bowtie2.get("eval_full_interval_or_truth_contained_recall", ""),
        internal.get("eval_full_interval_or_truth_contained_recall", ""),
    )
    row["bowtie2_minus_internal_partial_or_full_recall"] = delta_field(
        bowtie2.get("eval_partial_or_full_transcript_recall", "")
        or bowtie2.get("eval_interval_covered_75_recall", ""),
        internal.get("eval_partial_or_full_transcript_recall", "")
        or internal.get("eval_interval_covered_75_recall", ""),
    )
    row["bowtie2_minus_internal_mean_transcript_coverage"] = delta_field(
        bowtie2.get("eval_mean_transcript_coverage", ""),
        internal.get("eval_mean_transcript_coverage", ""),
    )
    return row


def comparison_status(sketch: dict[str, str], diamond: dict[str, str]) -> str:
    statuses = {sketch.get("status", ""), diamond.get("status", "")}
    if statuses == {"ok"}:
        return "ok"
    if "skipped" in statuses:
        return "skipped"
    if statuses == {"dry_run"}:
        return "dry_run"
    return "partial"


def remap_comparison_status(internal: dict[str, str], bowtie2: dict[str, str]) -> str:
    statuses = {internal.get("status", ""), bowtie2.get("status", "")}
    if statuses == {"ok"}:
        return "ok"
    if "skipped" in statuses:
        return "skipped"
    if statuses == {"dry_run"}:
        return "dry_run"
    return "partial"


def ratio_field(numerator: str, denominator: str) -> str:
    num = parse_float(numerator)
    den = parse_float(denominator)
    if num is None or den is None or den == 0.0:
        return ""
    return f"{num / den:.6g}"


def delta_field(left: str, right: str) -> str:
    left_value = parse_float(left)
    right_value = parse_float(right)
    if left_value is None or right_value is None:
        return ""
    return f"{left_value - right_value:.12g}"


def mib_field(bytes_value: str) -> str:
    value = parse_float(bytes_value)
    if value is None:
        return ""
    return f"{value / 1024.0 / 1024.0:.1f}"


def parse_float(value: str) -> float | None:
    if value == "":
        return None
    try:
        return float(value)
    except ValueError:
        return None


def unique_nonempty(values: list[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for value in values:
        if not value or value in seen:
            continue
        seen.add(value)
        out.append(value)
    return out


def write_comparison(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=COMPARISON_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def write_remap_comparison(path: Path, rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=REMAP_COMPARISON_FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


if __name__ == "__main__":
    raise SystemExit(main())
