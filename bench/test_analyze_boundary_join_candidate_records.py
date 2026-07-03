#!/usr/bin/env python3
"""Tests for analyze_boundary_join_candidate_records.py."""

from __future__ import annotations

import csv
import shlex
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("analyze_boundary_join_candidate_records.py")


class AnalyzeBoundaryJoinCandidateRecordsTest(unittest.TestCase):
    def test_summarizes_strata_and_gate_retention(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            write_tsv(
                records,
                [
                    record(
                        "bj1",
                        "accepted",
                        "positive",
                        "truth_contained",
                        "truth_supported",
                        "0.5",
                        "60",
                        "3",
                    ),
                    record(
                        "bj2",
                        "no_containment_rejected",
                        "rejected",
                        "truth_contained",
                        "truth_supported",
                        "0.2",
                        "50",
                        "1",
                    ),
                    record(
                        "bj3",
                        "selection_rejected",
                        "rejected",
                        "uncontained",
                        "truth_uncontained",
                        "0.05",
                        "30",
                        "2",
                    ),
                    record(
                        "bj4",
                        "fit_rejected",
                        "rejected",
                        "uncontained",
                        "truth_uncontained",
                        "0",
                        "-1",
                        "0",
                    ),
                ],
            )
            summary = root / "summary.tsv"
            gates = root / "gates.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={records}",
                    f"copy={records}",
                    "--out",
                    str(summary),
                    "--gates-out",
                    str(gates),
                    "--recommend-out",
                    str(recommendations),
                    "--include-combined",
                    "--combined-label",
                    "combined",
                    "--group-column",
                    "status_class",
                    "--group-column",
                    "truth_class",
                    "--numeric-field",
                    "abundance_fraction",
                    "--gate",
                    "abundance_fraction=0.1",
                    "--gate",
                    "score=45",
                    "--compound-gate",
                    "score=45+abundance_fraction=0.1,0.3",
                ],
                check=True,
            )

            summaries = {(row["label"], row["group"]): row for row in read_tsv(summary)}
            rejected_supported = summaries[
                ("smoke", "status_class=rejected|truth_class=truth_supported")
            ]
            self.assertEqual(rejected_supported["records"], "1")
            self.assertEqual(rejected_supported["truth_contained_records"], "1")
            self.assertEqual(rejected_supported["abundance_fraction_min"], "0.2")
            self.assertEqual(rejected_supported["abundance_fraction_max"], "0.2")

            gate_rows = {
                (row["label"], row["gate_field"], row["threshold"]): row
                for row in read_tsv(gates)
            }
            abundance_gate = gate_rows[("smoke", "abundance_fraction", "0.1")]
            self.assertEqual(abundance_gate["kept_records"], "2")
            self.assertEqual(abundance_gate["kept_positive_records"], "1")
            self.assertEqual(abundance_gate["positive_recall"], "1")
            self.assertEqual(abundance_gate["kept_truth_supported_records"], "2")
            self.assertEqual(abundance_gate["truth_supported_recall"], "1")
            self.assertEqual(abundance_gate["dropped_truth_uncontained_records"], "2")
            self.assertEqual(abundance_gate["truth_uncontained_drop_rate"], "1")
            self.assertEqual(abundance_gate["kept_no_containment_rejected_records"], "1")
            self.assertEqual(abundance_gate["no_containment_rejected_drop_rate"], "0")

            score_gate = gate_rows[("smoke", "score", "45")]
            self.assertEqual(score_gate["kept_records"], "2")
            self.assertEqual(score_gate["truth_supported_recall"], "1")
            self.assertEqual(score_gate["truth_uncontained_drop_rate"], "1")

            compound_gate = gate_rows[
                ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.1")
            ]
            self.assertEqual(compound_gate["kept_records"], "2")
            self.assertEqual(compound_gate["truth_supported_recall"], "1")
            self.assertEqual(compound_gate["truth_uncontained_drop_rate"], "1")

            strict_compound_gate = gate_rows[
                ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.3")
            ]
            self.assertEqual(strict_compound_gate["kept_records"], "1")
            self.assertEqual(strict_compound_gate["dropped_truth_supported_records"], "1")
            self.assertEqual(strict_compound_gate["truth_supported_recall"], "0.5")

            combined_gate = next(
                row
                for row in read_tsv(gates)
                if row["label"] == "combined"
                and row["gate_field"] == "abundance_fraction"
                and row["threshold"] == "0.1"
            )
            self.assertEqual(combined_gate["records"], "8")
            self.assertEqual(combined_gate["kept_records"], "4")
            self.assertEqual(combined_gate["truth_supported_recall"], "1")

            recommended_rows = {
                (row["label"], row["gate_field"], row["threshold"]): row
                for row in read_tsv(recommendations)
            }
            self.assertEqual(
                recommended_rows[("smoke", "abundance_fraction", "0.1")]["recommended"],
                "true",
            )
            self.assertEqual(
                recommended_rows[
                    ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.3")
                ]["recommendation_status"],
                "rejected",
            )
            self.assertIn(
                "truth_supported_recall_below_min",
                recommended_rows[
                    ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.3")
                ]["recommendation_reason"],
            )

    def test_counts_materializable_effect_component_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            rows = [
                record(
                    "bj1",
                    "accepted",
                    "positive",
                    "truth_contained",
                    "truth_supported",
                    "0.5",
                    "60",
                    "3",
                ),
                record(
                    "bj2",
                    "selection_rejected",
                    "rejected",
                    "uncontained",
                    "truth_uncontained",
                    "0.05",
                    "30",
                    "0",
                ),
                record(
                    "bj3",
                    "accepted",
                    "positive",
                    "truth_contained",
                    "truth_supported",
                    "0.5",
                    "60",
                    "3",
                ),
            ]
            rows[0].update(
                {
                    "effect_same_component_records": "2",
                    "rescue_eligible": "true",
                    "bridge_support_sum": "10",
                    "pair_frac": "0.5",
                }
            )
            rows[1].update(
                {
                    "effect_same_component_records": "1",
                    "rescue_eligible": "false",
                    "bridge_support_sum": "0",
                    "pair_frac": "0",
                }
            )
            rows[2].update(
                {
                    "effect_same_component_records": "0",
                    "rescue_eligible": "true",
                    "bridge_support_sum": "10",
                    "pair_frac": "0.5",
                }
            )
            write_tsv(records, rows)
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={records}",
                    "--out",
                    str(summary),
                    "--group-column",
                    "label",
                ],
                check=True,
            )

            summary_row = single_row(read_tsv(summary), "group", "label=smoke")
            self.assertEqual(summary_row["records"], "3")
            self.assertEqual(summary_row["positive_records"], "2")
            self.assertEqual(summary_row["effect_component_records"], "2")
            self.assertEqual(summary_row["effect_component_positive_records"], "1")
            self.assertEqual(summary_row["effect_component_rejected_records"], "1")
            self.assertEqual(summary_row["effect_component_truth_supported_records"], "1")
            self.assertEqual(summary_row["effect_component_truth_uncontained_records"], "1")
            self.assertEqual(summary_row["effect_component_bridge_supported_records"], "1")
            self.assertEqual(summary_row["effect_component_pair_supported_records"], "1")
            self.assertEqual(summary_row["effect_component_rescue_eligible_records"], "1")
            self.assertEqual(summary_row["materializable_effect_records"], "1")
            self.assertEqual(summary_row["materializable_effect_positive_records"], "1")
            self.assertEqual(summary_row["materializable_effect_truth_supported_records"], "1")
            self.assertEqual(summary_row["materializable_effect_truth_uncontained_records"], "0")

    def test_truth_record_join_and_max_gate_on_effect_fraction(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            truth = root / "truth.tsv"
            write_tsv(
                records,
                [
                    effect_record("bj1", "no_containment_rejected", "100", "20"),
                    effect_record("bj2", "no_containment_rejected", "100", "40"),
                    effect_record("bj3", "fit_rejected", "100", ""),
                ],
            )
            write_tsv(
                truth,
                [
                    truth_record("bj1", "truth_contained"),
                    truth_record("bj2", "uncontained"),
                    truth_record("bj3", "uncontained"),
                ],
            )
            summary = root / "summary.tsv"
            gates = root / "gates.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={records}",
                    "--truth-record",
                    f"smoke={truth}",
                    "--out",
                    str(summary),
                    "--gates-out",
                    str(gates),
                    "--group-column",
                    "truth_class",
                    "--numeric-field",
                    "effect_prefix_suffix_overlap_fraction",
                    "--max-gate",
                    "effect_prefix_suffix_overlap_fraction=0.25",
                    "--compound-gate",
                    "bridge_support_sum=1000+effect_prefix_suffix_overlap_fraction<=0.25",
                ],
                check=True,
            )

            summaries = {row["group"]: row for row in read_tsv(summary)}
            self.assertEqual(summaries["truth_class=truth_supported"]["records"], "1")
            self.assertEqual(
                summaries["truth_class=truth_supported"][
                    "effect_prefix_suffix_overlap_fraction_median"
                ],
                "0.2",
            )
            self.assertEqual(summaries["truth_class=truth_uncontained"]["records"], "2")

            gate = next(
                row
                for row in read_tsv(gates)
                if row["gate_field"] == "effect_prefix_suffix_overlap_fraction"
                and row["threshold"] == "<=0.25"
            )
            self.assertEqual(gate["gate_field"], "effect_prefix_suffix_overlap_fraction")
            self.assertEqual(gate["threshold"], "<=0.25")
            self.assertEqual(gate["kept_records"], "1")
            self.assertEqual(gate["truth_supported_recall"], "1")
            self.assertEqual(gate["truth_uncontained_drop_rate"], "1")

            compound_gate = next(
                row
                for row in read_tsv(gates)
                if row["gate_field"] == "bridge_support_sum+effect_prefix_suffix_overlap_fraction"
                and row["threshold"]
                == "bridge_support_sum>=1000;effect_prefix_suffix_overlap_fraction<=0.25"
            )
            self.assertEqual(compound_gate["kept_records"], "1")
            self.assertEqual(compound_gate["truth_supported_recall"], "1")
            self.assertEqual(compound_gate["truth_uncontained_drop_rate"], "1")

    def test_default_effect_min_end_gate_recommends_broad_rescue_separator(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            write_tsv(
                records,
                [
                    effect_record(
                        "seed37_false",
                        "no_containment_rejected",
                        "810",
                        "267",
                        prefix_bases="548",
                        suffix_bases="529",
                        truth_status="uncontained",
                    ),
                    effect_record(
                        "seed43_false",
                        "no_containment_rejected",
                        "643",
                        "183",
                        prefix_bases="414",
                        suffix_bases="412",
                        truth_status="uncontained",
                    ),
                    effect_record(
                        "seed47_true_a",
                        "rescued",
                        "771",
                        "1",
                        prefix_bases="609",
                        suffix_bases="163",
                        truth_status="truth_contained",
                    ),
                    effect_record(
                        "seed47_true_b",
                        "rescued",
                        "639",
                        "146",
                        prefix_bases="415",
                        suffix_bases="370",
                        truth_status="truth_contained",
                    ),
                    effect_record(
                        "seed53_true",
                        "no_containment_rejected",
                        "855",
                        "296",
                        prefix_bases="436",
                        suffix_bases="715",
                        truth_status="truth_contained",
                    ),
                    effect_record(
                        "fit_false",
                        "fit_rejected",
                        "730",
                        "",
                        prefix_bases="",
                        suffix_bases="",
                        truth_status="uncontained",
                    ),
                ],
            )
            summary = root / "summary.tsv"
            recommendations = root / "recommendations.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={records}",
                    "--out",
                    str(summary),
                    "--recommend-out",
                    str(recommendations),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--base-compare-arg",
                    (
                        "--mintx-component-boundary-join-max-patches 8 "
                        "--mintx-component-boundary-join-rescue-min-score 25 "
                        "--mintx-component-boundary-join-rescue-max-effect-min-end-fraction 0"
                    ),
                    "--compare-variant-prefix",
                    "bjrec",
                    "--recommend-min-positive-recall",
                    "0",
                    "--recommend-min-truth-supported-records",
                    "1",
                    "--recommend-min-truth-uncontained-records",
                    "1",
                ],
                check=True,
            )

            recommended = next(row for row in read_tsv(recommendations) if row["recommended"] == "true")
            self.assertEqual(recommended["gate_field"], "effect_min_end_fraction")
            self.assertEqual(recommended["threshold"], "<=0.6")
            self.assertEqual(recommended["kept_positive_records"], "2")
            self.assertEqual(recommended["kept_truth_supported_records"], "3")
            self.assertEqual(recommended["dropped_truth_uncontained_records"], "3")

            plan_row = next(row for row in read_tsv(variant_plan) if row["recommended"] == "true")
            self.assertEqual(plan_row["replay_status"], "ready")
            self.assertEqual(
                plan_row["compare_variant"],
                "bjrec_smoke_effect_min_end_fraction_le0.6",
            )
            self.assertEqual(
                plan_row["required_report_sum"],
                "component_path_boundary_join_nonconsolidating_rescued_paths>=1",
            )
            self.assertEqual(
                plan_row["required_eval_sum_delta"],
                "interval_covered_75_recall>=0",
            )
            self.assertEqual(
                plan_row["candidate_delta_gate"],
                "recall_failure_completion_stitch_bridge_transcripts<=-1",
            )
            self.assertEqual(
                plan_row["required_summary_sum_delta"],
                "recall_failure_completion_stitch_bridge_transcripts<=-1",
            )
            compare_tokens = shlex.split(plan_row["compare_arg"])
            self.assertIn("--mintx-component-boundary-join-max-patches", compare_tokens)
            self.assertIn("--mintx-component-boundary-join-rescue-min-score", compare_tokens)
            effect_flag = (
                "--mintx-component-boundary-join-rescue-max-effect-min-end-fraction"
            )
            self.assertEqual(compare_tokens.count(effect_flag), 1)
            self.assertEqual(compare_tokens[compare_tokens.index(effect_flag) + 1], "0.6")
            self.assertIn(
                "--compare-variant bjrec_smoke_effect_min_end_fraction_le0.6",
                plan_row["compare_variant_arg"],
            )

    def test_variant_plan_requires_base_compare_arg(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            write_tsv(
                records,
                [
                    record(
                        "bj1",
                        "accepted",
                        "positive",
                        "truth_contained",
                        "truth_supported",
                        "0.5",
                        "60",
                        "3",
                    )
                ],
            )

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={records}",
                    "--out",
                    str(root / "summary.tsv"),
                    "--variant-plan-out",
                    str(root / "variant_plan.tsv"),
                ],
                check=False,
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("--variant-plan-out requires --base-compare-arg", result.stderr)

    def test_require_variant_plan_fails_without_ready_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            variant_plan = root / "variant_plan.tsv"
            write_tsv(
                records,
                [
                    record(
                        "bj1",
                        "accepted",
                        "positive",
                        "truth_contained",
                        "truth_supported",
                        "0.5",
                        "60",
                        "3",
                    )
                ],
            )

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={records}",
                    "--out",
                    str(root / "summary.tsv"),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--base-compare-arg",
                    "--mintx-component-boundary-join-max-patches 8",
                    "--gate",
                    "min_bridge_support=1",
                    "--recommend-min-truth-supported-records",
                    "1",
                    "--require-variant-plan",
                ],
                check=False,
                text=True,
                capture_output=True,
            )

            self.assertNotEqual(result.returncode, 0)
            self.assertIn("--require-variant-plan found no replay-ready", result.stderr)
            plan_row = single_row(read_tsv(variant_plan), "recommended", "true")
            self.assertEqual(plan_row["replay_status"], "unsupported")
            self.assertIn("unsupported_gate:min_bridge_support>=", plan_row["replay_reason"])
            self.assertEqual(plan_row["required_eval_sum_delta"], "")
            self.assertEqual(plan_row["candidate_delta_gate"], "")


def record(
    name: str,
    status: str,
    status_class: str,
    truth_status: str,
    truth_class: str,
    abundance_fraction: str,
    score: str,
    min_bridge_support: str,
) -> dict[str, str]:
    return {
        "label": "old",
        "source": "old.tsv",
        "record": name,
        "status": status,
        "status_class": status_class,
        "truth_status": truth_status,
        "truth_class": truth_class,
        "truth_kmer_precision": "1",
        "best_truth_kmer_coverage": "1",
        "best_truth_record_kmer_fraction": "1",
        "novel_kmers": "0",
        "uncontained_truth_kmer_supported": "0",
        "abundance_fraction": abundance_fraction,
        "abundance": "1",
        "fit": "0.1",
        "score": score,
        "cross_max": "1",
        "cross_sum": "1",
        "novel": "0",
        "pair_frac": "1",
        "long_frac": "0",
        "len": "100",
        "min_bridge_support": min_bridge_support,
        "bridge_support_sum": "10",
    }


def effect_record(
    name: str,
    status: str,
    length: str,
    overlap_bases: str,
    bridge_support_sum: str = "1000",
    prefix_bases: str = "50",
    suffix_bases: str = "50",
    truth_status: str = "",
) -> dict[str, str]:
    return {
        "label": "old",
        "source": "old.tsv",
        "record": name,
        "status": status,
        "status_class": "positive" if status == "rescued" else "rejected",
        "truth_status": truth_status,
        "truth_class": truth_class_for_status(truth_status),
        "abundance_fraction": "0",
        "score": "0",
        "bridge_support_sum": bridge_support_sum,
        "len": length,
        "effect_prefix_bases": prefix_bases,
        "effect_suffix_bases": suffix_bases,
        "effect_prefix_suffix_span_bases": length,
        "effect_prefix_suffix_overlap_bases": overlap_bases,
    }


def truth_class_for_status(truth_status: str) -> str:
    if truth_status == "truth_contained":
        return "truth_supported"
    if truth_status == "uncontained":
        return "truth_uncontained"
    return "unknown"


def truth_record(name: str, truth_status: str) -> dict[str, str]:
    return {
        "label": "truth",
        "source": "truth.tsv",
        "record": name,
        "status": "unknown",
        "status_class": "unknown",
        "truth_status": truth_status,
        "truth_class": "truth_supported"
        if truth_status == "truth_contained"
        else "truth_uncontained",
        "truth_kmer_precision": "1",
        "best_truth_kmer_coverage": "1",
        "best_truth_record_kmer_fraction": "1",
        "novel_kmers": "0",
        "uncontained_truth_kmer_supported": "0",
        "abundance_fraction": "0",
        "score": "0",
        "len": "0",
        "effect_prefix_bases": "",
        "effect_suffix_bases": "",
        "effect_prefix_suffix_span_bases": "",
        "effect_prefix_suffix_overlap_bases": "",
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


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
