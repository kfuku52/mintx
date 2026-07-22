#!/usr/bin/env python3
"""Validate MinTx v2 across synthetic, spike-in, and real RNA-seq evidence.

All three evidence classes are mandatory.  The validator deliberately refuses
to promote v2 from a simulation-only result or from resource usage alone.
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path


@dataclass(frozen=True)
class Gate:
    panel: str
    dataset: str
    metric: str
    baseline: float
    candidate: float
    requirement: str
    passed: bool


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--synthetic",
        action="append",
        nargs=3,
        metavar=("DATASET", "EXTERNAL_METRICS", "V2_METRICS"),
        required=True,
    )
    parser.add_argument(
        "--spike-in",
        action="append",
        type=Path,
        required=True,
        help="TSV with tool and spike-in recall/precision/chimera/abundance metrics",
    )
    parser.add_argument(
        "--real",
        action="append",
        type=Path,
        required=True,
        help="comparison_full.tsv from a real paired RNA-seq panel",
    )
    parser.add_argument(
        "--abundance",
        action="append",
        type=Path,
        default=[],
        help="optional public_abundance_summary.tsv; required for final promotion",
    )
    parser.add_argument(
        "--baseline-tool",
        dest="baseline_tools",
        action="append",
        default=[],
        help=(
            "external assembler to compare against; repeat for multiple tools "
            "(default: rnaspades and rnabloom)"
        ),
    )
    parser.add_argument("--candidate-tool", default="mintx-v2")
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--json-out", type=Path)
    parser.add_argument(
        "--allow-missing-abundance",
        action="store_true",
        help="development-only: do not fail solely because abundance panels are absent",
    )
    args = parser.parse_args(argv)

    gates: list[Gate] = []
    external_tools = args.baseline_tools or ["rnaspades", "rnabloom"]
    for dataset, external_path, v2_path in args.synthetic:
        gates.extend(
            synthetic_gates(dataset, Path(external_path), Path(v2_path))
        )
    for path in args.spike_in:
        for tool in external_tools:
            gates.extend(spike_in_gates(path, tool, args.candidate_tool))
    for path in args.real:
        for tool in external_tools:
            gates.extend(real_gates(path, tool, args.candidate_tool))
    for path in args.abundance:
        for tool in external_tools:
            gates.extend(abundance_gates(path, tool, args.candidate_tool))

    if not args.abundance and not args.allow_missing_abundance:
        gates.append(
            Gate(
                "abundance",
                "all",
                "panel_present",
                1,
                0,
                "at least one real-RNA-seq abundance stability panel",
                False,
            )
        )

    write_gates(args.out, gates)
    summary = summarize(gates)
    json_path = args.json_out or args.out.with_suffix(".json")
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n")
    print(json_path)
    return 0 if summary["status"] == "pass" else 1


def synthetic_gates(dataset: str, baseline_path: Path, candidate_path: Path) -> list[Gate]:
    baseline = read_metric_value_table(baseline_path)
    candidate = read_metric_value_table(candidate_path)
    return [
        lower_gate("synthetic", dataset, metric, baseline, candidate, tolerance)
        for metric, tolerance in (
            ("full_transcript_recall", 0.01),
            ("partial_or_full_transcript_recall", 0.01),
            ("kmer_recall", 0.01),
            ("kmer_precision", 0.005),
        )
    ] + [
        upper_gate(
            "synthetic",
            dataset,
            "path_chimeric_rate",
            baseline,
            candidate,
            absolute_tolerance=0.005,
            relative_tolerance=1.05,
        )
    ]


def spike_in_gates(path: Path, baseline_tool: str, candidate_tool: str) -> list[Gate]:
    rows = index_tools(path)
    baseline = require_tool(rows, baseline_tool, path)
    candidate = require_tool(rows, candidate_tool, path)
    dataset = f"{path.stem}:vs:{baseline_tool}"
    metrics = (
        ("spike_recall", 0.01),
        ("spike_precision", 0.005),
        ("abundance_spearman", 0.02),
    )
    gates = [
        lower_row_gate("spike-in", dataset, metric, baseline, candidate, tolerance)
        for metric, tolerance in metrics
    ]
    gates.append(
        upper_row_gate(
            "spike-in",
            dataset,
            "chimera_rate",
            baseline,
            candidate,
            absolute_tolerance=0.002,
            relative_tolerance=1.05,
        )
    )
    return gates


def real_gates(path: Path, baseline_tool: str, candidate_tool: str) -> list[Gate]:
    rows = index_tools(path)
    baseline = require_tool(rows, baseline_tool, path)
    candidate = require_tool(rows, candidate_tool, path)
    dataset = f"{path.parent.parent.name or path.stem}:vs:{baseline_tool}"
    gates = [
        lower_row_gate("real", dataset, metric, baseline, candidate, tolerance)
        for metric, tolerance in (
            ("reference_90_recall", 0.01),
            ("expressed_90_recall", 0.01),
            ("remap_proper_pair_rate", 0.01),
            ("fragment_explanation_rate", 0.01),
            ("splice_junction_precision", 0.01),
            ("expressed_splice_junction_recall", 0.01),
            ("busco_complete_percent", 1.0),
        )
    ]
    for metric in (
        "chimera_candidate_rate",
        "strict_chimera_candidate_rate",
        "ultra_chimera_candidate_rate",
    ):
        gates.append(
            upper_row_gate(
                "real",
                dataset,
                metric,
                baseline,
                candidate,
                absolute_tolerance=0.001,
                relative_tolerance=1.05,
            )
        )
    gates.extend(
        ratio_row_gate("real", dataset, metric, baseline, candidate, maximum)
        for metric, maximum in (
            ("assembly_seconds", 0.75),
            ("peak_ram_gib", 0.60),
        )
    )
    return gates


def abundance_gates(path: Path, baseline_tool: str, candidate_tool: str) -> list[Gate]:
    rows = index_tools(path)
    baseline = require_tool(rows, baseline_tool, path)
    candidate = require_tool(rows, candidate_tool, path)
    dataset = f"{path.parent.name or path.stem}:vs:{baseline_tool}"
    return [
        lower_row_gate("abundance", dataset, metric, baseline, candidate, tolerance)
        for metric, tolerance in (
            ("abundance_rank_spearman_mean", 0.02),
            ("top_decile_overlap_mean", 0.02),
            ("reference_tpm_covered_fraction_mean", 0.01),
        )
    ]


def lower_gate(
    panel: str,
    dataset: str,
    metric: str,
    baseline: dict[str, float],
    candidate: dict[str, float],
    tolerance: float,
) -> Gate:
    return lower_values(panel, dataset, metric, require_metric(baseline, metric), require_metric(candidate, metric), tolerance)


def lower_row_gate(
    panel: str,
    dataset: str,
    metric: str,
    baseline: dict[str, str],
    candidate: dict[str, str],
    tolerance: float,
) -> Gate:
    return lower_values(panel, dataset, metric, number(baseline, metric), number(candidate, metric), tolerance)


def lower_values(panel: str, dataset: str, metric: str, baseline: float, candidate: float, tolerance: float) -> Gate:
    threshold = baseline - tolerance
    return Gate(panel, dataset, metric, baseline, candidate, f">= baseline - {tolerance:g}", candidate >= threshold)


def upper_gate(
    panel: str,
    dataset: str,
    metric: str,
    baseline: dict[str, float],
    candidate: dict[str, float],
    absolute_tolerance: float,
    relative_tolerance: float,
) -> Gate:
    return upper_values(panel, dataset, metric, require_metric(baseline, metric), require_metric(candidate, metric), absolute_tolerance, relative_tolerance)


def upper_row_gate(
    panel: str,
    dataset: str,
    metric: str,
    baseline: dict[str, str],
    candidate: dict[str, str],
    absolute_tolerance: float,
    relative_tolerance: float,
) -> Gate:
    return upper_values(panel, dataset, metric, number(baseline, metric), number(candidate, metric), absolute_tolerance, relative_tolerance)


def upper_values(panel: str, dataset: str, metric: str, baseline: float, candidate: float, absolute_tolerance: float, relative_tolerance: float) -> Gate:
    threshold = max(baseline + absolute_tolerance, baseline * relative_tolerance)
    return Gate(panel, dataset, metric, baseline, candidate, f"<= max(baseline + {absolute_tolerance:g}, baseline * {relative_tolerance:g})", candidate <= threshold)


def ratio_row_gate(panel: str, dataset: str, metric: str, baseline: dict[str, str], candidate: dict[str, str], maximum: float) -> Gate:
    baseline_value = number(baseline, metric)
    candidate_value = number(candidate, metric)
    return Gate(panel, dataset, metric, baseline_value, candidate_value, f"<= baseline * {maximum:g}", candidate_value <= baseline_value * maximum)


def read_metric_value_table(path: Path) -> dict[str, float]:
    rows = read_rows(path)
    if not rows or "metric" not in rows[0] or "value" not in rows[0]:
        raise SystemExit(f"expected metric/value table: {path}")
    return {row["metric"]: float(row["value"]) for row in rows}


def index_tools(path: Path) -> dict[str, dict[str, str]]:
    rows = read_rows(path)
    if not rows or "tool" not in rows[0]:
        raise SystemExit(f"expected tool-indexed TSV: {path}")
    return {row["tool"]: row for row in rows}


def require_tool(rows: dict[str, dict[str, str]], tool: str, path: Path) -> dict[str, str]:
    if tool not in rows:
        raise SystemExit(f"missing tool {tool!r} in {path}")
    return rows[tool]


def require_metric(values: dict[str, float], metric: str) -> float:
    if metric not in values:
        raise SystemExit(f"missing metric {metric!r}")
    return values[metric]


def number(row: dict[str, str], metric: str) -> float:
    value = row.get(metric, "").strip()
    if not value:
        raise SystemExit(f"missing metric {metric!r} for tool {row.get('tool', '?')}")
    return float(value)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_gates(path: Path, gates: list[Gate]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        fields = ["panel", "dataset", "metric", "baseline", "candidate", "requirement", "passed"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for gate in gates:
            writer.writerow(asdict(gate))


def summarize(gates: list[Gate]) -> dict[str, object]:
    panels = sorted({gate.panel for gate in gates})
    failures = [asdict(gate) for gate in gates if not gate.passed]
    return {
        "status": "pass" if gates and not failures else "fail",
        "panels": panels,
        "gates": len(gates),
        "passed": len(gates) - len(failures),
        "failed": len(failures),
        "failures": failures,
        "policy": {
            "mandatory_evidence": ["synthetic", "spike-in", "real", "abundance"],
            "resource_target": "v2 <= 75% external wall time and <= 60% external peak RAM for every selected external assembler",
            "quality_policy": "recall/precision/remapping/BUSCO may not materially regress; chimera rates have tight upper guards",
        },
    }


if __name__ == "__main__":
    raise SystemExit(main())
