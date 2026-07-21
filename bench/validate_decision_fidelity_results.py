#!/usr/bin/env python3
"""Run structural and independent arithmetic QA on benchmark result tables."""

from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path


TOOLS = {
    "oracle",
    "mintx",
    "mintx_precise",
    "rnaspades",
    "trinity",
    "rnabloom",
    "translig",
}


def parse_tools(value: str) -> set[str]:
    tools = {item.strip() for item in value.split(",") if item.strip()}
    if not tools:
        raise ValueError("expected tool list must not be empty")
    return tools


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--synthetic-runs", action="append", type=Path, required=True)
    parser.add_argument("--public-runs", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--expected-cases", type=int, default=25)
    parser.add_argument("--expected-public-samples", type=int, default=3)
    parser.add_argument("--expected-public-bootstraps", type=int, default=5)
    parser.add_argument(
        "--expected-synthetic-tools", default=",".join(sorted(TOOLS))
    )
    parser.add_argument("--expected-public-tools", default=",".join(sorted(TOOLS)))
    args = parser.parse_args(argv)

    synthetic = [row for path in args.synthetic_runs for row in read_tsv(path)]
    checks = validate_synthetic(
        synthetic, args.expected_cases, parse_tools(args.expected_synthetic_tools)
    )
    if args.public_runs:
        checks.extend(
            validate_public(
                read_tsv(args.public_runs),
                args.expected_public_samples,
                args.expected_public_bootstraps,
                parse_tools(args.expected_public_tools),
            )
        )
    write_tsv(args.out, checks)
    failed = [row for row in checks if row["status"] != "pass"]
    print(f"{args.out}: {len(checks) - len(failed)}/{len(checks)} checks passed")
    return 1 if failed else 0


def validate_synthetic(
    rows: list[dict[str, str]], expected_cases: int, expected_tools: set[str] = TOOLS
) -> list[dict[str, object]]:
    checks: list[dict[str, object]] = []
    identities = [(row.get("case_id", ""), row.get("tool", "")) for row in rows]
    checks.append(
        check(
            "synthetic_unique_case_tool",
            len(identities) == len(set(identities)),
            len(set(identities)),
            len(identities),
        )
    )
    cases = {row.get("case_id", "") for row in rows}
    checks.append(
        check(
            "synthetic_case_count",
            len(cases) == expected_cases,
            len(cases),
            expected_cases,
        )
    )
    observed_tools = {row.get("tool", "") for row in rows}
    checks.append(
        check(
            "synthetic_tool_set",
            observed_tools == expected_tools,
            ",".join(sorted(observed_tools)),
            ",".join(sorted(expected_tools)),
        )
    )
    expected_rows = expected_cases * len(expected_tools)
    checks.append(
        check(
            "synthetic_row_count", len(rows) == expected_rows, len(rows), expected_rows
        )
    )
    failed_rows = [row for row in rows if row.get("status") != "ok"]
    checks.append(
        check("synthetic_all_completed", not failed_rows, len(failed_rows), 0)
    )

    arithmetic_failures = []
    range_failures = []
    resource_failures = []
    for row in rows:
        identity = f"{row.get('case_id')}:{row.get('tool')}"
        tp = number(row.get("gene_de_tp"))
        fp = number(row.get("gene_de_fp"))
        tn = number(row.get("gene_de_tn"))
        fn = number(row.get("gene_de_fn"))
        if all(math.isfinite(value) for value in (tp, fp, tn, fn)):
            expected_mcc = matthews(tp, fp, tn, fn)
            observed_mcc = number(row.get("gene_de_mcc"))
            expected_fpr = fp / (fp + tn) if fp + tn else 0.0
            observed_fpr = number(row.get("gene_de_false_positive_rate"))
            genes = number(row.get("genes"))
            if (
                abs(expected_mcc - observed_mcc) > 1e-9
                or abs(expected_fpr - observed_fpr) > 1e-9
                or abs((tp + fp + tn + fn) - genes) > 1e-9
            ):
                arithmetic_failures.append(identity)
        bounded = [
            ("gene_de_mcc", -1.0, 1.0),
            ("isoform_switch_auprc", 0.0, 1.0),
            ("gene_de_false_positive_rate", 0.0, 1.0),
            ("effect_direction_reversal_rate", 0.0, 1.0),
            ("truth_assigned_quantified_read_fraction", 0.0, 1.0),
        ]
        for field, low, high in bounded:
            value = number(row.get(field))
            if not math.isfinite(value) or value < low - 1e-12 or value > high + 1e-12:
                range_failures.append(f"{identity}:{field}")
        if row.get("tool") != "oracle" and (
            number(row.get("end_to_end_seconds")) <= 0
            or number(row.get("end_to_end_peak_rss_bytes")) <= 0
        ):
            resource_failures.append(identity)
    checks.append(
        check(
            "synthetic_confusion_arithmetic",
            not arithmetic_failures,
            len(arithmetic_failures),
            0,
            sample(arithmetic_failures),
        )
    )
    checks.append(
        check(
            "synthetic_metric_ranges",
            not range_failures,
            len(range_failures),
            0,
            sample(range_failures),
        )
    )
    checks.append(
        check(
            "synthetic_resource_measurements",
            not resource_failures,
            len(resource_failures),
            0,
            sample(resource_failures),
        )
    )
    return checks


def validate_public(
    rows: list[dict[str, str]],
    expected_samples: int,
    expected_bootstraps: int,
    expected_tools: set[str] = TOOLS,
) -> list[dict[str, object]]:
    checks: list[dict[str, object]] = []
    identities = [
        (row.get("sample_id", ""), row.get("tool", ""), row.get("bootstrap", ""))
        for row in rows
    ]
    checks.append(
        check(
            "public_unique_sample_tool_bootstrap",
            len(identities) == len(set(identities)),
            len(set(identities)),
            len(identities),
        )
    )
    samples = {row.get("sample_id", "") for row in rows}
    checks.append(
        check(
            "public_sample_count",
            len(samples) == expected_samples,
            len(samples),
            expected_samples,
        )
    )
    observed_tools = {row.get("tool", "") for row in rows}
    checks.append(
        check(
            "public_tool_set",
            observed_tools == expected_tools,
            ",".join(sorted(observed_tools)),
            ",".join(sorted(expected_tools)),
        )
    )
    expected_rows = expected_samples * expected_bootstraps * len(expected_tools)
    checks.append(
        check("public_row_count", len(rows) == expected_rows, len(rows), expected_rows)
    )
    failed = [row for row in rows if row.get("status") != "ok"]
    checks.append(check("public_all_completed", not failed, len(failed), 0))

    range_failures = []
    oracle_failures = []
    empty_assembly_failures = []
    for row in rows:
        identity = f"{row.get('sample_id')}:{row.get('tool')}:{row.get('bootstrap')}"
        for field in (
            "abundance_rank_spearman",
            "top_decile_overlap",
            "reference_tpm_covered_fraction",
            "truth_assigned_tpm_fraction",
        ):
            value = number(row.get(field))
            low = -1.0 if field == "abundance_rank_spearman" else 0.0
            if not math.isfinite(value) or value < low - 1e-12 or value > 1.0 + 1e-9:
                range_failures.append(f"{identity}:{field}")
        if row.get("tool") == "oracle" and any(
            abs(number(row.get(field)) - 1.0) > 1e-9
            for field in (
                "abundance_rank_spearman",
                "top_decile_overlap",
                "reference_tpm_covered_fraction",
                "truth_assigned_tpm_fraction",
            )
        ):
            oracle_failures.append(identity)
        if row.get("assembly_outcome") == "empty" and any(
            abs(number(row.get(field))) > 1e-12
            for field in (
                "assembly_records",
                "assembly_bases",
                "salmon_percent_mapped",
                "assigned_assembly_records",
                "truth_assigned_tpm_fraction",
                "abundance_rank_spearman",
                "top_decile_overlap",
                "reference_tpm_covered_fraction",
            )
        ):
            empty_assembly_failures.append(identity)
    checks.append(
        check(
            "public_metric_ranges",
            not range_failures,
            len(range_failures),
            0,
            sample(range_failures),
        )
    )
    checks.append(
        check(
            "public_oracle_identity",
            not oracle_failures,
            len(oracle_failures),
            0,
            sample(oracle_failures),
        )
    )
    checks.append(
        check(
            "public_empty_assemblies_scored_zero",
            not empty_assembly_failures,
            len(empty_assembly_failures),
            0,
            sample(empty_assembly_failures),
        )
    )
    return checks


def matthews(tp: float, fp: float, tn: float, fn: float) -> float:
    denominator = math.sqrt((tp + fp) * (tp + fn) * (tn + fp) * (tn + fn))
    return ((tp * tn) - (fp * fn)) / denominator if denominator else 0.0


def check(
    name: str,
    passed: bool,
    observed: object,
    expected: object,
    note: str = "",
) -> dict[str, object]:
    return {
        "check": name,
        "status": "pass" if passed else "fail",
        "observed": observed,
        "expected": expected,
        "note": note,
    }


def sample(values: list[str]) -> str:
    return ",".join(values[:5])


def number(value: object) -> float:
    try:
        return float(str(value))
    except (TypeError, ValueError):
        return math.nan


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
