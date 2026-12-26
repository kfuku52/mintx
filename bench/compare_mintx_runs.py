#!/usr/bin/env python3
"""Compare paired MinTx run directories across a shared seed set."""

from __future__ import annotations

import argparse
import hashlib
import math
import stat
import sys
from collections.abc import Iterator
from pathlib import Path

if __package__:
    from .mintx_metrics import (
        ReportDestination,
        _RunPattern,
        _file_path,
        _file_path_string,
        _metric_key,
        _regular_input_opener,
        expand_pattern,
        finite_ratio,
        optional_input_mode as principal_mode,
        preflight_report,
        print_output_path,
        read_metric_tsv as read_report,
        write_lf_tsv,
        write_report_tsv,
    )
else:
    from mintx_metrics import (
        ReportDestination,
        _RunPattern,
        _file_path,
        _file_path_string,
        _metric_key,
        _regular_input_opener,
        expand_pattern,
        finite_ratio,
        optional_input_mode as principal_mode,
        preflight_report,
        print_output_path,
        read_metric_tsv as read_report,
        write_lf_tsv,
        write_report_tsv,
    )


DEFAULT_PRINCIPAL_FILES = [
    "mintx.fa",
    "mintx.component_paths.fa",
    "mintx.paths.fa",
    "mintx.pair_links.tsv",
    "mintx.components.tsv",
    "mintx.junction_contigs.fa",
]

DEFAULT_COUNTER_KEYS = [
    "pair_link_edges",
    "pair_fragments",
    "component_paths",
    "component_path_boundary_join_candidate_pairs",
    "component_path_boundary_join_cross_supported_pairs",
    "component_path_boundary_join_rate_supported_pairs",
    "component_path_boundary_join_raw_candidates",
    "component_path_boundary_join_prefit_candidates",
    "component_path_boundary_join_patch_candidates",
    "component_path_boundary_join_patch_paths",
]

DEFAULT_PHASE_KEYS = [
    "phase_count_kmers_ms",
    "phase_thread_bridges_ms",
    "phase_write_component_paths_ms",
    "component_path_phase_boundary_join_ms",
    "component_path_phase_boundary_join_pair_scan_ms",
    "component_path_phase_boundary_join_pair_gate_ms",
    "component_path_phase_boundary_join_candidate_generation_ms",
    "component_path_phase_summarize_ms",
    "phase_total_ms",
]

FIELDNAMES = [
    "row_type",
    "seed",
    "item",
    "status",
    "base",
    "new",
    "delta",
    "ratio",
    "base_path",
    "new_path",
    "base_sha256",
    "new_sha256",
    "note",
]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--base-pattern", action=_RunPattern, required=True, help="baseline run path pattern; may contain {seed}"
    )
    parser.add_argument(
        "--new-pattern", action=_RunPattern, required=True, help="candidate run path pattern; may contain {seed}"
    )
    parser.add_argument(
        "--seeds",
        action="append",
        default=[],
        help=(
            "comma-separated seed list (repeatable), processed before --seed values. "
            "Each seed is compared once in first-seen order."
        ),
    )
    parser.add_argument("--seed", action="append", default=[], help="seed to compare; may be repeated")
    parser.add_argument(
        "--variant",
        default="bucket",
        help="subdirectory containing mintx outputs; use '.' for direct run directories",
    )
    parser.add_argument(
        "--report-name",
        type=_file_path_string,
        default="mintx.report.tsv",
        help=(
            "report TSV (default: %(default)s). Two-column reports may be headerless or use "
            "metric/value or key/value headers in either order. Wider reports use named "
            "columns or the first two columns. Duplicate metric names in a report are rejected."
        ),
    )
    parser.add_argument("--out", "-o", type=_file_path, help="write comparison TSV here; stdout when omitted")
    parser.add_argument(
        "--principal-file",
        action="append",
        type=_file_path_string,
        default=[],
        help=(
            "file to compare by SHA-256 (defaults to common MinTx outputs). "
            "Paths must be absent or resolve to readable regular files. "
            "Repeated paths count once in first-seen order."
        ),
    )
    parser.add_argument(
        "--counter-key",
        action="append",
        type=_metric_key,
        default=[],
        help=(
            "report metric to match per seed (defaults to common output counters). "
            "Repeated keys count once in first-seen order."
        ),
    )
    parser.add_argument(
        "--phase-key",
        action="append",
        type=_metric_key,
        default=[],
        help=(
            "report phase metric to sum across seeds (defaults to common phase timings). "
            "Repeated keys count once in first-seen order."
        ),
    )
    parser.add_argument(
        "--require-all",
        action="store_true",
        help=(
            "report selected principal files and counters as missing if absent from both runs "
            "(ignored by default). Use --principal-file and --counter-key to replace their respective "
            "default lists. Missing phases and items absent from only one run always count as mismatches."
        ),
    )
    parser.add_argument(
        "--fail-on-mismatch",
        action="store_true",
        help="exit 1 on any mismatch, including items flagged by --require-all (default is to report only)",
    )
    args = parser.parse_args()

    seeds = parse_seed_args(",".join(args.seeds), args.seed)
    if not seeds:
        raise SystemExit("at least one seed is required via --seeds or --seed")

    principal_files = args.principal_file or DEFAULT_PRINCIPAL_FILES
    preflight, conflict = preflight_report(
        args.out, selected_input_paths(args, seeds, principal_files), protect_missing=True
    )
    if conflict:
        parser.exit(2, f"{parser.prog}: error: {conflict}\n")

    counter_keys = args.counter_key or DEFAULT_COUNTER_KEYS
    phase_keys = args.phase_key or DEFAULT_PHASE_KEYS
    rows, has_mismatch = compare_runs(
        args.base_pattern,
        args.new_pattern,
        seeds,
        args.variant,
        args.report_name,
        principal_files,
        counter_keys,
        phase_keys,
        require_all=args.require_all,
    )
    write_tsv(args.out, rows, preflight=preflight)
    if args.fail_on_mismatch and has_mismatch:
        return 1
    return 0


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


def selected_input_paths(args: argparse.Namespace, seeds: list[str], principal_files: list[str]) -> Iterator[Path]:
    principal_files = list(dict.fromkeys(principal_files))
    for seed in dict.fromkeys(seeds):
        for pattern in (args.base_pattern, args.new_pattern):
            root = run_output_dir(expand_pattern(pattern, seed), args.variant)
            yield root / args.report_name
            for filename in principal_files:
                yield root / filename


def mismatch_status(base: str, new: str, *, require_all: bool) -> str | None:
    if not base and not new and not require_all:
        return None
    if not base or not new:
        return "missing"
    return "different" if base != new else None


def compare_runs(
    base_pattern: str,
    new_pattern: str,
    seeds: list[str],
    variant: str,
    report_name: str,
    principal_files: list[str],
    counter_keys: list[str],
    phase_keys: list[str],
    *,
    require_all: bool = False,
) -> tuple[list[dict[str, str]], bool]:
    rows: list[dict[str, str]] = []
    seeds = list(dict.fromkeys(seeds))
    principal_files = list(dict.fromkeys(principal_files))
    counter_keys = list(dict.fromkeys(counter_keys))
    phase_totals = {key: {"base": 0.0, "new": 0.0, "base_seen": 0, "new_seen": 0} for key in phase_keys}
    has_mismatch = False

    for seed in seeds:
        base_root = run_output_dir(expand_pattern(base_pattern, seed), variant)
        new_root = run_output_dir(expand_pattern(new_pattern, seed), variant)
        base_report = read_report(base_root / report_name)
        new_report = read_report(new_root / report_name)
        seed_files_equal = True
        seed_counters_equal = True

        for filename in principal_files:
            base_path = base_root / filename
            new_path = new_root / filename
            base_hash = principal_sha256(base_path)
            new_hash = principal_sha256(new_path)
            mismatch = mismatch_status(base_hash, new_hash, require_all=require_all)
            if mismatch:
                seed_files_equal = False
                rows.append(
                    row(
                        "file_mismatch",
                        seed,
                        filename,
                        mismatch,
                        base="present" if base_hash else "missing",
                        new="present" if new_hash else "missing",
                        base_path=base_path,
                        new_path=new_path,
                        base_sha256=base_hash,
                        new_sha256=new_hash,
                    )
                )

        for key in counter_keys:
            base_value = base_report.get(key, "")
            new_value = new_report.get(key, "")
            mismatch = mismatch_status(base_value, new_value, require_all=require_all)
            if mismatch:
                seed_counters_equal = False
                rows.append(
                    row(
                        "counter_mismatch",
                        seed,
                        key,
                        mismatch,
                        base=base_value,
                        new=new_value,
                    )
                )

        for key, totals in phase_totals.items():
            add_phase_value(totals, "base", base_report.get(key, ""))
            add_phase_value(totals, "new", new_report.get(key, ""))

        status = "ok" if seed_files_equal and seed_counters_equal else "mismatch"
        has_mismatch = has_mismatch or status != "ok"
        rows.append(
            row(
                "seed",
                seed,
                "summary",
                status,
                base=str(base_root),
                new=str(new_root),
                note=(
                    f"files_equal={str(seed_files_equal).lower()};"
                    f"counters_equal={str(seed_counters_equal).lower()}"
                ),
            )
        )

    for key, totals in phase_totals.items():
        base_seen = int(totals["base_seen"])
        new_seen = int(totals["new_seen"])
        base_value = totals["base"] if base_seen else math.nan
        new_value = totals["new"] if new_seen else math.nan
        delta = new_value - base_value
        # A nonfinite total on either side also makes the delta nonfinite.
        complete = base_seen == new_seen == len(seeds) and math.isfinite(delta)
        status = "ok" if complete else "missing"
        if status != "ok":
            has_mismatch = True
        rows.append(
            row(
                "phase_total",
                "",
                key,
                status,
                base=format_number(base_value),
                new=format_number(new_value),
                delta=format_number(delta),
                ratio=format_number(finite_ratio(new_value, base_value)),
                note=f"base_seen={base_seen};new_seen={new_seen};seeds={len(seeds)}",
            )
        )

    return rows, has_mismatch


def run_output_dir(root: Path, variant: str) -> Path:
    if variant in {"", "."}:
        return root
    return root / variant


def principal_sha256(path: Path) -> str:
    try:
        mode = principal_mode(path)
        if mode is None:
            return ""
        if not stat.S_ISREG(mode):
            raise SystemExit(f"{path}: not a regular file")
        return sha256_file(path)
    except OSError as exc:
        raise SystemExit(f"{path}: {exc.strerror or exc}") from None


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb", opener=_regular_input_opener) as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def add_phase_value(total: dict[str, float], label: str, value: str) -> None:
    parsed = parse_float(value)
    if parsed is None:
        return
    total[label] += parsed
    total[f"{label}_seen"] += 1


def parse_float(value: str) -> float | None:
    if value == "":
        return None
    try:
        parsed = float(value)
    except ValueError:
        return None
    if not math.isfinite(parsed):
        return None
    return parsed


def format_number(value: float) -> str:
    if not math.isfinite(value):
        return ""
    if value.is_integer():
        return str(int(value))
    return f"{value:.12g}"


def row(
    row_type: str,
    seed: str,
    item: str,
    status: str,
    *,
    base: str = "",
    new: str = "",
    delta: str = "",
    ratio: str = "",
    base_path: Path | str = "",
    new_path: Path | str = "",
    base_sha256: str = "",
    new_sha256: str = "",
    note: str = "",
) -> dict[str, str]:
    return {
        "row_type": row_type,
        "seed": seed,
        "item": item,
        "status": status,
        "base": base,
        "new": new,
        "delta": delta,
        "ratio": ratio,
        "base_path": str(base_path),
        "new_path": str(new_path),
        "base_sha256": base_sha256,
        "new_sha256": new_sha256,
        "note": note,
    }


def write_tsv(
    path: Path | None, rows: list[dict[str, str]], *, preflight: ReportDestination | None = None
) -> None:
    if path is None:
        write_lf_tsv(sys.stdout, FIELDNAMES, rows)
        return
    write_report_tsv(path, FIELDNAMES, rows, preflight=preflight)
    print_output_path(path)


if __name__ == "__main__":
    raise SystemExit(main())
