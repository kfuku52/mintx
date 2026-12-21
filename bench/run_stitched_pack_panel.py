#!/usr/bin/env python3
"""Run selected-pack stitch materialization, evaluation, and safety gates."""

from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
import time
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
MATERIALIZER = ROOT / "bench" / "materialize_pair_graph_isoform_packs.py"
LEADERBOARD = ROOT / "bench" / "build_multi_hit_gene_isoform_leaderboard.py"
STITCHED_RECORDS = ROOT / "bench" / "summarize_stitched_pack_records.py"
STITCHED_PANEL = ROOT / "bench" / "summarize_stitched_pack_safety_panel.py"
PROMOTION = ROOT / "bench" / "summarize_stitched_pack_promotion.py"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--overlap-edges", default="2")
    parser.add_argument("-k", type=int, default=25)
    parser.add_argument("--min-anchor-kmers", type=int, default=3)
    parser.add_argument("--min-pack-records", type=int, default=3)
    parser.add_argument("--max-pack-records", type=int, default=4)
    parser.add_argument("--max-packs-per-group", type=int, default=3)
    parser.add_argument("--min-linked-pair-fraction", type=float, default=0.5)
    parser.add_argument("--min-total-pair-link-reads", type=int, default=1)
    parser.add_argument("--max-selected-jaccard", type=float, default=0.8)
    parser.add_argument("--max-selected-union-records", type=int, default=5)
    parser.add_argument("--min-selected-pack-stitch-links", type=int, default=1)
    parser.add_argument("--spacer-bases", type=int, default=100)
    parser.add_argument(
        "--stitch-preset",
        choices=("continuous-full", "manual", "legacy-pack"),
        default="manual",
    )
    parser.add_argument("--emit-exact-overlap-paths", action="store_true")
    parser.add_argument("--exact-path-min-overlap-bases", type=int, default=0)
    parser.add_argument("--min-exact-path-records", type=int, default=2)
    parser.add_argument("--max-exact-paths-per-group", type=int, default=3)
    parser.add_argument("--emit-read-thread-paths", action="store_true")
    parser.add_argument("--read-thread-anchor-bases", type=int, default=25)
    parser.add_argument("--read-thread-min-support", type=int, default=2)
    parser.add_argument("--read-thread-max-connector-bases", type=int, default=100)
    parser.add_argument("--max-read-thread-paths-per-group", type=int, default=3)
    parser.add_argument("--extend-materialized-path-terminals", action="store_true")
    parser.add_argument("--terminal-extension-max-bases", type=int, default=8)
    parser.add_argument("--terminal-extension-min-support", type=int, default=2)
    parser.add_argument("--residual-select-materialized-paths", action="store_true")
    parser.add_argument("--max-materialized-paths-per-group", type=int, default=3)
    parser.add_argument("--materialized-paths-only", action="store_true")
    parser.add_argument(
        "--materializer-backend",
        choices=("rust", "python"),
        default="rust",
    )
    parser.add_argument(
        "--mintx-bin",
        type=Path,
        default=ROOT / "target" / "release" / "mintx-legacy",
        help="historical binary with the stitch command (revision 5f2f3906)",
    )
    parser.add_argument(
        "--measure-materializer-resources",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="measure stitch time/RSS and combine them with source assembly resources",
    )
    parser.add_argument("--materializer-warmup-runs", type=int, default=0)
    parser.add_argument("--materializer-resource-repeats", type=int, default=1)
    parser.add_argument(
        "--quality-metric",
        default="eval_gene_isoform_coverage_hit_single_record_supported_transcript_fraction",
    )
    parser.add_argument("--coverage-hit-min-transcript-kmer-fraction", type=float, default=0.90)
    parser.add_argument("--stitched-min-record-kmer-fraction", type=float, default=0.05)
    parser.add_argument("--max-multi-truth-gene-records", type=int, default=0)
    parser.add_argument("--max-multi-truth-gene-fraction", type=float, default=0.0)
    parser.add_argument("--min-assigned-fraction", type=float, default=1.0)
    parser.add_argument("--promotion-baseline-label")
    parser.add_argument("--promotion-candidate-label")
    parser.add_argument("--min-single-record-delta", type=float, default=0.0)
    args = parser.parse_args()

    if args.k <= 0:
        parser.error("-k must be positive")
    if args.materializer_warmup_runs < 0:
        parser.error("--materializer-warmup-runs must be non-negative")
    if args.materializer_resource_repeats <= 0:
        parser.error("--materializer-resource-repeats must be positive")
    if args.emit_exact_overlap_paths and args.materializer_backend != "rust":
        parser.error("--emit-exact-overlap-paths currently requires --materializer-backend rust")
    if args.emit_read_thread_paths and args.materializer_backend != "rust":
        parser.error("--emit-read-thread-paths currently requires --materializer-backend rust")
    if args.extend_materialized_path_terminals and args.materializer_backend != "rust":
        parser.error(
            "--extend-materialized-path-terminals currently requires --materializer-backend rust"
        )
    if args.residual_select_materialized_paths and args.materializer_backend != "rust":
        parser.error(
            "--residual-select-materialized-paths currently requires --materializer-backend rust"
        )
    if args.exact_path_min_overlap_bases < 0:
        parser.error("--exact-path-min-overlap-bases must be non-negative")
    if args.min_exact_path_records < 2:
        parser.error("--min-exact-path-records must be at least 2")
    if args.read_thread_anchor_bases <= 0 or args.read_thread_min_support <= 0:
        parser.error("read-thread anchor and support must be positive")
    if args.read_thread_max_connector_bases < 0:
        parser.error("--read-thread-max-connector-bases must be non-negative")
    if args.terminal_extension_max_bases < 0 or args.terminal_extension_min_support <= 0:
        parser.error("terminal extension bounds are invalid")
    overlaps = parse_positive_ints(args.overlap_edges, "--overlap-edges")
    rows = read_tsv(args.manifest)
    if not rows:
        raise SystemExit("manifest has no rows")
    args.outdir.mkdir(parents=True, exist_ok=True)

    eval_manifest = args.outdir / "manifest.evaluated.tsv"
    materialized_rows = []
    for overlap in overlaps:
        for row in rows:
            materialized_rows.append(run_materialize(row, overlap, args))
    write_tsv(eval_manifest, materialized_rows, ["dataset", "tool", "truth", "assembly", "summary"])

    eval_dir = args.outdir / "eval"
    eval_summary = args.outdir / "panel_summary.tsv"
    leaderboard = args.outdir / "panel_leaderboard.tsv"
    subprocess.run(
        [
            sys.executable,
            str(LEADERBOARD),
            "--manifest",
            str(eval_manifest),
            "--outdir",
            str(eval_dir),
            "--summary-out",
            str(eval_summary),
            "--leaderboard-out",
            str(leaderboard),
            "--quality-metric",
            args.quality_metric,
            "-k",
            str(args.k),
            "--coverage-hit-min-transcript-kmer-fraction",
            str(args.coverage_hit_min_transcript_kmer_fraction),
        ],
        check=True,
    )

    eval_rows = read_tsv(eval_summary)
    safety_specs = []
    for row in eval_rows:
        label = safe_name(f"{row['dataset']}_{row['tool']}")
        detail = args.outdir / f"{label}.stitched.tsv"
        summary = args.outdir / f"{label}.stitched.summary.tsv"
        subprocess.run(
            [
                sys.executable,
                str(STITCHED_RECORDS),
                "--assembly",
                row["assembly"],
                "--truth",
                row["truth"],
                "--per-record",
                row["eval_gene_isoform_per_record"],
                "--out",
                str(detail),
                "--summary-out",
                str(summary),
                "-k",
                str(args.k),
                "--min-record-kmer-fraction",
                str(args.stitched_min_record_kmer_fraction),
            ],
            check=True,
        )
        safety_specs.append(f"{label}={summary}")

    safety_detail = args.outdir / "stitched_safety_detail.tsv"
    safety_summary = args.outdir / "stitched_safety_summary.tsv"
    safety_cmd = [
        sys.executable,
        str(STITCHED_PANEL),
        "--out",
        str(safety_detail),
        "--summary-out",
        str(safety_summary),
        "--max-multi-truth-gene-records",
        str(args.max_multi_truth_gene_records),
        "--max-multi-truth-gene-fraction",
        str(args.max_multi_truth_gene_fraction),
        "--min-assigned-fraction",
        str(args.min_assigned_fraction),
    ]
    for spec in safety_specs:
        safety_cmd.extend(["--summary", spec])
    subprocess.run(safety_cmd, check=True)

    if args.promotion_baseline_label or args.promotion_candidate_label:
        if not (args.promotion_baseline_label and args.promotion_candidate_label):
            raise SystemExit("promotion requires both baseline and candidate labels")
        subprocess.run(
            [
                sys.executable,
                str(PROMOTION),
                "--leaderboard",
                str(leaderboard),
                "--baseline-label",
                args.promotion_baseline_label,
                "--candidate-label",
                args.promotion_candidate_label,
                "--safety-summary",
                str(safety_summary),
                "--out",
                str(args.outdir / "promotion.tsv"),
                "--min-single-record-delta",
                str(args.min_single_record_delta),
            ],
            check=True,
        )

    print(leaderboard)
    print(safety_summary)
    return 0


def run_materialize(row: dict[str, str], overlap: int, args: argparse.Namespace) -> dict[str, str]:
    dataset = required(row, "dataset")
    label = row.get("label") or "stitch"
    tool = f"{label}_overlap{overlap}"
    if getattr(args, "emit_exact_overlap_paths", False):
        tool += f"_exactpaths{args.max_exact_paths_per_group}"
    if getattr(args, "emit_read_thread_paths", False):
        tool += f"_threads{args.max_read_thread_paths_per_group}"
    if getattr(args, "extend_materialized_path_terminals", False):
        tool += (
            f"_term{args.terminal_extension_max_bases}"
            f"s{args.terminal_extension_min_support}"
        )
    if getattr(args, "residual_select_materialized_paths", False):
        tool += f"_residual{args.max_materialized_paths_per_group}"
    if getattr(args, "materialized_paths_only", False):
        tool += "_only"
    stem = safe_name(f"{dataset}_{tool}")
    out = args.outdir / f"{stem}.fa"
    detail = args.outdir / f"{stem}.pair_graph.tsv"
    summary = args.outdir / f"{stem}.pair_graph.summary.tsv"
    if args.materializer_backend == "rust":
        cmd = [str(args.mintx_bin), "stitch"]
    else:
        cmd = [sys.executable, str(MATERIALIZER)]
    cmd.extend(
        [
            "--stitch-preset",
            getattr(args, "stitch_preset", "manual"),
            "--assembly",
            required(row, "assembly"),
            "--left",
            required(row, "left"),
            "--right",
            required(row, "right"),
            "--out",
            str(out),
            "--detail-out",
            str(detail),
            "--summary-out",
            str(summary),
            "-k",
            str(args.k),
            "--min-anchor-kmers",
            str(args.min_anchor_kmers),
            "--min-pack-records",
            str(args.min_pack_records),
            "--max-pack-records",
            str(args.max_pack_records),
            "--max-packs-per-group",
            str(args.max_packs_per_group),
            "--min-linked-pair-fraction",
            str(args.min_linked_pair_fraction),
            "--min-total-pair-link-reads",
            str(args.min_total_pair_link_reads),
            "--max-selected-jaccard",
            str(args.max_selected_jaccard),
            "--max-selected-union-records",
            str(args.max_selected_union_records),
            "--stitch-selected-packs",
            "--min-selected-pack-stitch-links",
            str(args.min_selected_pack_stitch_links),
            "--min-selected-pack-stitch-overlap-edges",
            str(overlap),
            "--spacer-bases",
            str(args.spacer_bases),
        ]
    )
    if getattr(args, "emit_exact_overlap_paths", False):
        cmd.extend(
            [
                "--emit-exact-overlap-paths",
                "--exact-path-min-overlap-bases",
                str(args.exact_path_min_overlap_bases),
                "--min-exact-path-records",
                str(args.min_exact_path_records),
                "--max-exact-paths-per-group",
                str(args.max_exact_paths_per_group),
            ]
        )
    if getattr(args, "emit_read_thread_paths", False):
        cmd.extend(
            [
                "--emit-read-thread-paths",
                "--read-thread-anchor-bases",
                str(args.read_thread_anchor_bases),
                "--read-thread-min-support",
                str(args.read_thread_min_support),
                "--read-thread-max-connector-bases",
                str(args.read_thread_max_connector_bases),
                "--max-read-thread-paths-per-group",
                str(args.max_read_thread_paths_per_group),
            ]
        )
    if getattr(args, "extend_materialized_path_terminals", False):
        cmd.extend(
            [
                "--extend-materialized-path-terminals",
                "--terminal-extension-max-bases",
                str(args.terminal_extension_max_bases),
                "--terminal-extension-min-support",
                str(args.terminal_extension_min_support),
            ]
        )
    if getattr(args, "residual_select_materialized_paths", False):
        cmd.extend(
            [
                "--residual-select-materialized-paths",
                "--max-materialized-paths-per-group",
                str(args.max_materialized_paths_per_group),
            ]
        )
    if getattr(args, "materialized_paths_only", False):
        cmd.append("--materialized-paths-only")
    resource_summary = row.get("summary", "")
    if args.measure_materializer_resources:
        for _ in range(args.materializer_warmup_runs):
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)
        results = [
            run_measured_command(f"{stem}.repeat{repeat + 1}", cmd, args.outdir)
            for repeat in range(args.materializer_resource_repeats)
        ]
        for result in results:
            if result.returncode != 0:
                raise subprocess.CalledProcessError(result.returncode, cmd)
        result = aggregate_run_results(results)
        resource_summary = write_pipeline_resource_summary(
            row=row,
            tool=tool,
            assembly=out,
            result=result,
            out=args.outdir / f"{stem}.resource.summary.tsv",
            warmup_runs=args.materializer_warmup_runs,
            measurement_repeats=args.materializer_resource_repeats,
        )
    else:
        subprocess.run(cmd, check=True)
    return {
        "dataset": dataset,
        "tool": tool,
        "truth": required(row, "truth"),
        "assembly": str(out),
        "summary": resource_summary,
    }


@dataclass(frozen=True)
class RunResult:
    seconds: float
    returncode: int
    peak_rss_bytes: int | None
    log: Path


def run_measured_command(name: str, cmd: list[str], outdir: Path) -> RunResult:
    log = outdir / f"{name}.resource.log"
    timed_cmd = time_prefix() + cmd
    start = time.perf_counter()
    with log.open("w") as handle:
        handle.write("$ " + " ".join(timed_cmd) + "\n")
        handle.flush()
        proc = subprocess.run(timed_cmd, stdout=handle, stderr=subprocess.STDOUT, text=True)
    return RunResult(
        seconds=time.perf_counter() - start,
        returncode=proc.returncode,
        peak_rss_bytes=parse_peak_rss_bytes(log),
        log=log,
    )


def aggregate_run_results(results: list[RunResult]) -> RunResult:
    if not results:
        raise ValueError("cannot aggregate empty run results")
    ordered = sorted(results, key=lambda result: result.seconds)
    representative = ordered[len(ordered) // 2]
    peak_values = [
        result.peak_rss_bytes
        for result in results
        if result.peak_rss_bytes is not None
    ]
    return RunResult(
        seconds=representative.seconds,
        returncode=max(result.returncode for result in results),
        peak_rss_bytes=max(peak_values) if peak_values else None,
        log=representative.log,
    )


def time_prefix() -> list[str]:
    time_bin = shutil.which("time") or "/usr/bin/time"
    if sys.platform == "darwin":
        return [time_bin, "-l"]
    return [time_bin, "-v"]


def parse_peak_rss_bytes(log: Path) -> int | None:
    text = log.read_text(errors="replace")
    for line in text.splitlines():
        stripped = line.strip()
        lower = stripped.lower()
        if "maximum resident set size" in lower and ":" in stripped:
            value_kb = stripped.rsplit(":", 1)[-1].strip()
            return int(value_kb) * 1024
        if "maximum resident set size" in lower:
            return int(stripped.split()[0])
    return None


def write_pipeline_resource_summary(
    row: dict[str, str],
    tool: str,
    assembly: Path,
    result: RunResult,
    out: Path,
    warmup_runs: int = 0,
    measurement_repeats: int = 1,
) -> str:
    base = source_summary_row(row.get("summary", ""), required(row, "assembly"))
    base_seconds = parse_float(base.get("seconds", ""))
    base_rss = parse_int(base.get("peak_rss_bytes", ""))
    stage_rss = result.peak_rss_bytes
    pipeline_seconds = result.seconds + (base_seconds or 0.0)
    rss_values = [value for value in (base_rss, stage_rss) if value is not None]
    pipeline_rss = max(rss_values) if rss_values else None

    combined = dict(base)
    combined.update(
        {
            "tool": tool,
            "status": "ok",
            "assembly": str(assembly),
            "seconds": format_float(pipeline_seconds),
            "peak_rss_bytes": "" if pipeline_rss is None else str(pipeline_rss),
            "base_seconds": "" if base_seconds is None else format_float(base_seconds),
            "base_peak_rss_bytes": "" if base_rss is None else str(base_rss),
            "stitch_seconds": format_float(result.seconds),
            "stitch_peak_rss_bytes": "" if stage_rss is None else str(stage_rss),
            "resource_measurement": "sequential_stage_max",
            "resource_log": str(result.log),
            "stitch_resource_warmup_runs": str(warmup_runs),
            "stitch_resource_measurement_repeats": str(measurement_repeats),
        }
    )
    write_tsv(out, [combined], list(combined))
    return str(out)


def source_summary_row(summary: str, assembly: str) -> dict[str, str]:
    if not summary:
        return {}
    rows = read_tsv(Path(summary))
    assembly_path = Path(assembly).resolve()
    for row in rows:
        source = row.get("assembly", "")
        if source and Path(source).resolve() == assembly_path:
            return dict(row)
    if len(rows) == 1:
        return dict(rows[0])
    return {}


def parse_float(value: str) -> float | None:
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def parse_int(value: str) -> int | None:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def format_float(value: float) -> str:
    return f"{value:.12g}"


def parse_positive_ints(value: str, name: str) -> list[int]:
    out = []
    for part in value.split(","):
        part = part.strip()
        if not part:
            continue
        parsed = int(part)
        if parsed <= 0:
            raise SystemExit(f"{name} values must be positive")
        out.append(parsed)
    if not out:
        raise SystemExit(f"{name} must include at least one value")
    return out


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, str]], fields: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def required(row: dict[str, str], key: str) -> str:
    value = row.get(key, "")
    if not value:
        raise SystemExit(f"manifest row missing {key}: {row}")
    return value


def safe_name(value: str) -> str:
    safe = "".join(ch if ch.isalnum() or ch in "._-" else "_" for ch in value)
    return safe.strip("._-") or "row"


if __name__ == "__main__":
    raise SystemExit(main())
