#!/usr/bin/env python3
"""Tests for rerun_mintx_matrix.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("rerun_mintx_matrix.py")


class RerunMinTxMatrixTest(unittest.TestCase):
    def test_reruns_rewritten_matrix_command_and_writes_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "base-31" / "matrix.tsv", command_for(root / "base-31"))
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "31",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            report = root / "new-31" / "bucket" / "mintx.report.tsv"
            self.assertEqual(report.read_text(), "metric\tvalue\nphase_total_ms\t7\n")
            log = root / "new-31" / "bucket" / "rerun.log"
            self.assertIn("wrote", log.read_text())
            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "ok")
            self.assertEqual(rows[0]["returncode"], "0")
            self.assertIn(str(root / "new-31"), rows[0]["command"])
            self.assertNotIn(str(root / "base-31" / "bucket" / "mintx.report.tsv"), rows[0]["command"])

    def test_dry_run_does_not_execute_command(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "base-37" / "matrix.tsv", command_for(root / "base-37"))
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "37",
                    "--dry-run",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            self.assertFalse((root / "new-37" / "bucket" / "mintx.report.tsv").exists())
            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "dry_run")
            self.assertIn(str(root / "new-37"), rows[0]["command"])

    def test_skip_existing_report(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "base-43" / "matrix.tsv", command_for(root / "base-43"))
            existing = root / "new-43" / "bucket" / "mintx.report.tsv"
            existing.parent.mkdir(parents=True)
            existing.write_text("already\n")
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "43",
                    "--skip-existing-report",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            self.assertEqual(existing.read_text(), "already\n")
            rows = read_tsv(out)
            self.assertEqual(rows[0]["status"], "skipped")

    def test_set_arg_replaces_existing_value_and_appends_missing_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            old_flag = "--component-boundary-join-rescue-min-bridge-support-sum"
            new_flag = "--component-boundary-join-rescue-min-local-fit-abundance-fraction"
            write_matrix(
                root / "base-47" / "matrix.tsv",
                command_for(root / "base-47", [old_flag, "0"]),
            )
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "47",
                    "--dry-run",
                    f"--set-arg={old_flag}=1000",
                    f"--set-arg={new_flag}=0.1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            command = read_tsv(out)[0]["command"]
            args = shlex.split(command)
            old_indices = [idx for idx, arg in enumerate(args) if arg == old_flag]
            self.assertEqual(old_indices, [args.index(old_flag)])
            self.assertEqual(args[old_indices[0] + 1], "1000")
            self.assertEqual(args[args.index(new_flag) + 1], "0.1")

    def test_append_arg_adds_valueless_flag(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            flag = "--component-boundary-join-rescue-allow-graph-fill-free"
            write_matrix(root / "base-59" / "matrix.tsv", command_for(root / "base-59"))
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "59",
                    "--dry-run",
                    f"--append-arg={flag}",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            args = shlex.split(read_tsv(out)[0]["command"])
            self.assertEqual(args.count(flag), 1)
            self.assertEqual(args[-1], flag)

    def test_repeated_base_pattern_uses_first_existing_matrix_per_seed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "group-a-31" / "matrix.tsv", command_for(root / "group-a-31"))
            write_matrix(root / "group-b-37" / "matrix.tsv", command_for(root / "group-b-37"))
            out = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "group-a-{seed}"),
                    "--base-pattern",
                    str(root / "group-b-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "31,37",
                    "--dry-run",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["seed"]: row for row in read_tsv(out)}
            self.assertEqual(rows["31"]["base_root"], str(root / "group-a-31"))
            self.assertEqual(rows["37"]["base_root"], str(root / "group-b-37"))
            self.assertIn(str(root / "new-31"), rows["31"]["command"])
            self.assertIn(str(root / "new-37"), rows["37"]["command"])

    def test_boundary_candidate_summary_uses_label_specific_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(
                root / "base-43" / "matrix.tsv",
                command_for(
                    root / "base-43",
                    candidate_header=(
                        ">MinTx_bj1 len=100 boundary_join_evidence:abundance_fraction=0.2|"
                        "boundary_join_candidate_status=no_containment_rejected\nAAAA\n"
                    ),
                ),
            )
            write_matrix(
                root / "base-47" / "matrix.tsv",
                command_for(
                    root / "base-47",
                    candidate_header=(
                        ">MinTx_bj1 len=100 boundary_join_evidence:abundance_fraction=0.4|"
                        "boundary_join_candidate_status=rescued\nCCCC\n"
                    ),
                ),
            )
            write_per_record_truth(root / "truth-a-43.tsv", "MinTx_bj1", "uncontained")
            write_per_record_truth(root / "truth-b-47.tsv", "MinTx_bj1", "truth_contained")
            out = root / "summary.tsv"
            candidate_summary = root / "candidate_summary.tsv"
            candidate_records = root / "candidate_records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "43,47",
                    "--out",
                    str(out),
                    "--boundary-candidate-summary-out",
                    str(candidate_summary),
                    "--boundary-candidate-records-out",
                    str(candidate_records),
                    "--boundary-candidate-per-record-pattern",
                    str(root / "truth-a-{seed}.tsv"),
                    "--boundary-candidate-per-record-pattern",
                    str(root / "truth-b-{seed}.tsv"),
                    "--boundary-candidate-thresholds",
                    "0",
                ],
                check=True,
            )

            parsed = {(row["label"], row["record"]): row for row in read_tsv(candidate_records)}
            self.assertEqual(parsed[("seed43", "MinTx_bj1")]["truth_status"], "uncontained")
            self.assertEqual(parsed[("seed43", "MinTx_bj1")]["truth_class"], "truth_uncontained")
            self.assertEqual(parsed[("seed47", "MinTx_bj1")]["truth_status"], "truth_contained")
            self.assertEqual(parsed[("seed47", "MinTx_bj1")]["truth_class"], "truth_supported")

    def test_boundary_candidate_analysis_runs_from_generated_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(
                root / "base-43" / "matrix.tsv",
                command_for(
                    root / "base-43",
                    candidate_header=(
                        ">MinTx_bj1 len=100 boundary_join_evidence:abundance_fraction=0.2,"
                        "bridge_support_sum=1000|boundary_join_effect:"
                        "effect_prefix_suffix_overlap_bases=30|"
                        "boundary_join_candidate_status=no_containment_rejected\nAAAA\n"
                    ),
                ),
            )
            write_matrix(
                root / "base-47" / "matrix.tsv",
                command_for(
                    root / "base-47",
                    candidate_header=(
                        ">MinTx_bj1 len=100 boundary_join_evidence:abundance_fraction=0.4,"
                        "bridge_support_sum=1000|boundary_join_effect:"
                        "effect_prefix_suffix_overlap_bases=10|"
                        "boundary_join_candidate_status=rescued\nCCCC\n"
                    ),
                ),
            )
            write_per_record_truth(root / "truth-43.tsv", "MinTx_bj1", "uncontained")
            write_per_record_truth(root / "truth-47.tsv", "MinTx_bj1", "truth_contained")
            out = root / "summary.tsv"
            candidate_summary = root / "candidate_summary.tsv"
            candidate_records = root / "candidate_records.tsv"
            analysis = root / "candidate_analysis.tsv"
            gates = root / "candidate_gates.tsv"
            recommendations = root / "candidate_recommendations.tsv"
            variant_plan = root / "candidate_variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "43,47",
                    "--out",
                    str(out),
                    "--boundary-candidate-summary-out",
                    str(candidate_summary),
                    "--boundary-candidate-records-out",
                    str(candidate_records),
                    "--boundary-candidate-analysis-out",
                    str(analysis),
                    "--boundary-candidate-gates-out",
                    str(gates),
                    "--boundary-candidate-recommend-out",
                    str(recommendations),
                    "--boundary-candidate-analysis-variant-plan-out",
                    str(variant_plan),
                    "--boundary-candidate-analysis-base-compare-arg",
                    (
                        "--mintx-component-boundary-join-max-patches 8 "
                        "--mintx-component-boundary-join-rescue-min-score 25 "
                        "--mintx-component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction 0"
                    ),
                    "--boundary-candidate-analysis-compare-variant-prefix",
                    "bjrerun",
                    "--boundary-candidate-analysis-require-variant-plan",
                    "--boundary-candidate-per-record-pattern",
                    str(root / "truth-{seed}.tsv"),
                    "--boundary-candidate-max-gate",
                    "effect_prefix_suffix_overlap_fraction=0.25",
                    "--boundary-candidate-compound-gate",
                    "bridge_support_sum=1000+effect_prefix_suffix_overlap_fraction<=0.25",
                    "--boundary-candidate-recommend-min-positive-recall",
                    "0",
                    "--boundary-candidate-recommend-min-truth-supported-records",
                    "1",
                    "--boundary-candidate-recommend-min-truth-uncontained-records",
                    "1",
                ],
                check=True,
            )

            self.assertTrue(analysis.is_file())
            gate = single_row(
                read_tsv(recommendations),
                "gate_field",
                "effect_prefix_suffix_overlap_fraction",
            )
            self.assertEqual(gate["threshold"], "<=0.25")
            self.assertEqual(gate["kept_truth_supported_records"], "1")
            self.assertEqual(gate["dropped_truth_uncontained_records"], "1")
            self.assertEqual(gate["recommended"], "true")

            plan_row = single_row(read_tsv(variant_plan), "recommended", "true")
            self.assertEqual(plan_row["replay_status"], "ready")
            self.assertEqual(
                plan_row["compare_variant"],
                "bjrerun_labeled_effect_prefix_suffix_overlap_fraction_le0.25",
            )
            compare_tokens = shlex.split(plan_row["compare_arg"])
            self.assertIn("--mintx-component-boundary-join-max-patches", compare_tokens)
            self.assertIn("--mintx-component-boundary-join-rescue-min-score", compare_tokens)
            effect_flag = (
                "--mintx-component-boundary-join-rescue-max-effect-prefix-suffix-overlap-fraction"
            )
            self.assertEqual(compare_tokens.count(effect_flag), 1)
            self.assertEqual(compare_tokens[compare_tokens.index(effect_flag) + 1], "0.25")

    def test_boundary_candidate_variant_plan_requires_base_compare_arg(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(
                root / "base-43" / "matrix.tsv",
                command_for(
                    root / "base-43",
                    candidate_header=(
                        ">MinTx_bj1 len=100 boundary_join_evidence:abundance_fraction=0.4|"
                        "boundary_join_candidate_status=rescued\nCCCC\n"
                    ),
                ),
            )
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "43",
                    "--boundary-candidate-summary-out",
                    str(root / "candidate_summary.tsv"),
                    "--boundary-candidate-records-out",
                    str(root / "candidate_records.tsv"),
                    "--boundary-candidate-analysis-out",
                    str(root / "candidate_analysis.tsv"),
                    "--boundary-candidate-analysis-variant-plan-out",
                    str(root / "candidate_variant_plan.tsv"),
                ],
                check=False,
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn(
                "--boundary-candidate-analysis-variant-plan-out requires "
                "--boundary-candidate-analysis-base-compare-arg",
                result.stderr,
            )

    def test_boundary_candidate_require_variant_plan_requires_variant_plan_out(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_matrix(root / "base-43" / "matrix.tsv", command_for(root / "base-43"))
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "43",
                    "--boundary-candidate-summary-out",
                    str(root / "candidate_summary.tsv"),
                    "--boundary-candidate-records-out",
                    str(root / "candidate_records.tsv"),
                    "--boundary-candidate-analysis-out",
                    str(root / "candidate_analysis.tsv"),
                    "--boundary-candidate-analysis-require-variant-plan",
                ],
                check=False,
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn(
                "--boundary-candidate-analysis-require-variant-plan requires "
                "--boundary-candidate-analysis-variant-plan-out",
                result.stderr,
            )


def command_for(
    run_root: Path,
    extra_args: list[str] | None = None,
    candidate_header: str | None = None,
) -> str:
    report = run_root / "bucket" / "mintx.report.tsv"
    if candidate_header is not None:
        candidate = run_root / "bucket" / "mintx.component_boundary_join_candidates.fa"
        code = (
            "from pathlib import Path; import sys; "
            "report=Path(sys.argv[-2]); candidate=Path(sys.argv[-1]); "
            "report.parent.mkdir(parents=True, exist_ok=True); "
            "candidate.parent.mkdir(parents=True, exist_ok=True); "
            "report.write_text('metric\\tvalue\\nphase_total_ms\\t7\\n'); "
            f"candidate.write_text({candidate_header!r}); "
            "print('wrote', report, candidate)"
        )
        return shlex.join(
            [sys.executable, "-c", code, *(extra_args or []), str(report), str(candidate)]
        )
    code = (
        "from pathlib import Path; import sys; "
        "p=Path(sys.argv[-1]); p.parent.mkdir(parents=True, exist_ok=True); "
        "p.write_text('metric\\tvalue\\nphase_total_ms\\t7\\n'); print('wrote', p)"
    )
    return shlex.join([sys.executable, "-c", code, *(extra_args or []), str(report)])


def write_matrix(path: Path, command: str) -> None:
    path.parent.mkdir(parents=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["variant", "command"])
        writer.writeheader()
        writer.writerow({"variant": "bucket", "command": command})


def write_per_record_truth(path: Path, record: str, status: str) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            delimiter="\t",
            fieldnames=[
                "record",
                "status",
                "truth_kmer_precision",
                "best_truth_kmer_coverage",
                "best_truth_record_kmer_fraction",
                "novel_kmers",
                "uncontained_truth_kmer_supported",
            ],
        )
        writer.writeheader()
        writer.writerow(
            {
                "record": record,
                "status": status,
                "truth_kmer_precision": "1",
                "best_truth_kmer_coverage": "1",
                "best_truth_record_kmer_fraction": "1",
                "novel_kmers": "0",
                "uncontained_truth_kmer_supported": "0",
            }
        )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def single_row(rows: list[dict[str, str]], field: str, value: str) -> dict[str, str]:
    matches = [row for row in rows if row[field] == value]
    if len(matches) != 1:
        raise AssertionError(f"expected one {field}={value} row, got {len(matches)}")
    return matches[0]


if __name__ == "__main__":
    unittest.main()
