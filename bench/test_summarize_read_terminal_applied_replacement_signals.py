import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name(
    "summarize_read_terminal_applied_replacement_signals.py"
)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class SummarizeReadTerminalAppliedReplacementSignalsTest(unittest.TestCase):
    def test_aggregates_direct_replacement_summaries_and_recommends_signal(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rep1 = root / "run1.replacement.tsv"
            rep2 = root / "run2.replacement.tsv"
            write_replacement_summary(rep1, "run1")
            write_replacement_summary(rep2, "run2")
            aggregate = root / "aggregate.tsv"
            recommendation = root / "recommendation.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--replacement-summary",
                    str(rep1),
                    "--replacement-summary",
                    str(rep2),
                    "--out",
                    str(aggregate),
                    "--recommendation-out",
                    str(recommendation),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--require-recommendation",
                    "--min-runs",
                    "2",
                    "--min-contains-truth",
                    "2",
                    "--max-truth-uncontained-novel",
                    "0",
                ],
                check=True,
            )

            rows = {(row["signal"], row["recommended"]): row for row in read_tsv(aggregate)}
            self.assertEqual(
                rows[("contains_same_component", "true")]["recommendation_rank"],
                "1",
            )
            self.assertEqual(
                rows[("contains_same_component", "true")]["contains_truth"],
                "2",
            )
            self.assertEqual(
                rows[("contains_same_component", "true")]["truth_uncontained_novel"],
                "0",
            )
            self.assertEqual(
                rows[("all_final", "false")]["recommendation_status"],
                "baseline_signal",
            )
            self.assertIn(
                "--mintx-component-read-terminal-applied-summary-replacement-signal "
                "contains_same_component",
                rows[("contains_same_component", "true")]["compare_arg"],
            )

            recommendation_rows = read_tsv(recommendation)
            self.assertEqual(len(recommendation_rows), 1)
            self.assertEqual(recommendation_rows[0]["signal"], "contains_same_component")
            self.assertEqual(recommendation_rows[0]["recommended"], "true")
            self.assertEqual(
                recommendation_rows[0]["compare_variant"],
                "rtreplace_contains_same_component",
            )
            self.assertIn(
                "--compare-variant rtreplace_contains_same_component",
                recommendation_rows[0]["compare_variant_arg"],
            )
            self.assertEqual(
                recommendation_rows[0]["required_report_sum"],
                "read_terminal_applied_summary_replacement_final_step_rows>=1",
            )
            self.assertEqual(
                recommendation_rows[0]["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1",
            )
            self.assertEqual(
                recommendation_rows[0]["required_summary_sum_delta"],
                "recall_failure_completion_extend_transcripts<=-1",
            )

            variant_plan_rows = read_tsv(variant_plan)
            self.assertEqual(len(variant_plan_rows), 1)
            self.assertEqual(
                variant_plan_rows[0]["compare_variant"],
                recommendation_rows[0]["compare_variant"],
            )
            self.assertEqual(
                variant_plan_rows[0]["compare_variant_arg"],
                recommendation_rows[0]["compare_variant_arg"],
            )
            self.assertEqual(
                variant_plan_rows[0]["compare_arg"],
                "--mintx-component-read-terminal-applied-summary-replacement-signal "
                "contains_same_component",
            )
            self.assertIn(
                "--compare-variant rtreplace_contains_same_component",
                variant_plan_rows[0]["compare_variant_arg"],
            )
            self.assertEqual(
                variant_plan_rows[0]["required_report_sum"],
                recommendation_rows[0]["required_report_sum"],
            )
            self.assertEqual(
                variant_plan_rows[0]["required_summary_sum_delta"],
                recommendation_rows[0]["required_summary_sum_delta"],
            )

    def test_reads_replacement_summary_paths_from_compare_summary_groups(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            replacement = root / "mintx.component_read_terminal_applied.replacement_summary.tsv"
            write_replacement_summary(replacement, "sample")
            yeast_replacement = root / "yeast.replacement_summary.tsv"
            write_replacement_summary(yeast_replacement, "yeast")
            summary = root / "summary.tsv"
            summary.write_text(
                "tool\tspecies\tread_terminal_applied_summary_status\t"
                "read_terminal_applied_summary_replacement\n"
                "mintx\tarabidopsis\tok\t"
                "mintx.component_read_terminal_applied.replacement_summary.tsv\n"
                "mintx\tyeast\tok\tyeast.replacement_summary.tsv\n"
            )
            filters = root / "partial_completion_plan_summary.recommendations.tsv"
            filters.write_text(
                "group\trecommended\tnext_recommendation_stage\t"
                "summary_filter_group_paths\t"
                "required_report_sum\trequired_eval_sum_delta\tcandidate_delta_gate\t"
                "required_summary_sum_delta\n"
                "species=arabidopsis\ttrue\tread_terminal_candidate_recommendations\t"
                "partial.tsv;replacement.tsv\t"
                "component_path_read_terminal_extended_paths>=1\t"
                "interval_covered_50_recall>=0\t"
                "recall_failure_completion_hit_partial_transcripts<=0\t"
                "recall_failure_completion_hit_partial_transcripts<=0\n"
            )
            aggregate = root / "aggregate.tsv"
            recommendation = root / "recommendation.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    str(summary),
                    "--out",
                    str(aggregate),
                    "--recommendation-out",
                    str(recommendation),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--summary-filter-groups",
                    str(filters),
                    "--summary-filter-group-next-stage",
                    "read_terminal_candidate_recommendations",
                    "--min-contains-truth",
                    "1",
                    "--require-recommendation",
                ],
                check=True,
            )

            aggregate_rows = read_tsv(aggregate)
            self.assertEqual({row["group"] for row in aggregate_rows}, {"species=arabidopsis"})
            recommendation_row = read_tsv(recommendation)[0]
            self.assertEqual(recommendation_row["group"], "species=arabidopsis")
            self.assertEqual(recommendation_row["signal"], "contains_same_component")
            self.assertEqual(
                recommendation_row["compare_variant"],
                "rtreplace_species_arabidopsis_contains_same_component",
            )
            self.assertEqual(
                recommendation_row["summary_filter_group_paths"],
                "partial.tsv;replacement.tsv",
            )
            self.assertEqual(
                recommendation_row["summary_filter_group_next_stage"],
                "read_terminal_candidate_recommendations",
            )
            self.assertEqual(
                recommendation_row["summary_filter_args"],
                "--variant-delta-summary-filter species=arabidopsis",
            )
            self.assertEqual(
                recommendation_row["required_report_sum"],
                (
                    "component_path_read_terminal_extended_paths>=1;"
                    "read_terminal_applied_summary_replacement_final_step_rows>=1"
                ),
            )
            self.assertEqual(
                recommendation_row["required_eval_sum_delta"],
                "interval_covered_50_recall>=0",
            )
            self.assertEqual(
                recommendation_row["candidate_delta_gate"],
                "recall_failure_completion_extend_transcripts<=-1;"
                "recall_failure_completion_hit_partial_transcripts<=0",
            )
            self.assertEqual(
                recommendation_row["required_summary_sum_delta"],
                "recall_failure_completion_hit_partial_transcripts<=0;"
                "recall_failure_completion_extend_transcripts<=-1",
            )
            variant_plan_row = read_tsv(variant_plan)[0]
            self.assertEqual(
                variant_plan_row["compare_variant"],
                recommendation_row["compare_variant"],
            )
            self.assertEqual(
                variant_plan_row["summary_filter_args"],
                "--variant-delta-summary-filter species=arabidopsis",
            )
            self.assertEqual(
                variant_plan_row["required_report_sum"],
                recommendation_row["required_report_sum"],
            )

    def test_min_input_rows_floor_rejects_one_off_replacement_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            replacement = root / "run1.replacement.tsv"
            write_replacement_summary(replacement, "run1")
            aggregate = root / "aggregate.tsv"
            recommendation = root / "recommendation.tsv"
            variant_plan = root / "variant_plan.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--replacement-summary",
                    str(replacement),
                    "--out",
                    str(aggregate),
                    "--recommendation-out",
                    str(recommendation),
                    "--variant-plan-out",
                    str(variant_plan),
                    "--min-input-rows",
                    "2",
                ],
                check=True,
            )

            rows = {row["signal"]: row for row in read_tsv(aggregate)}
            self.assertEqual(rows["contains_same_component"]["recommendation_status"], "rejected")
            self.assertIn(
                "input_rows_below_min",
                rows["contains_same_component"]["recommendation_reason"],
            )
            recommendation_rows = read_tsv(recommendation)
            self.assertEqual(recommendation_rows[0]["recommended"], "false")
            self.assertEqual(
                recommendation_rows[0]["recommendation_status"],
                "no_recommendation",
            )
            variant_plan_rows = read_tsv(variant_plan)
            self.assertEqual(variant_plan_rows[0]["compare_arg"], "")
            self.assertEqual(variant_plan_rows[0]["required_report_sum"], "")
            self.assertEqual(variant_plan_rows[0]["required_summary_sum_delta"], "")


def write_replacement_summary(path: Path, label: str) -> None:
    path.write_text(
        "label\tsource\tsignal\tfinal_step_rows\ttruth_evaluated\t"
        "truth_supported\ttruth_contained\tcontains_truth\ttruth_uncontained\t"
        "truth_uncontained_truth_kmer_supported\ttruth_uncontained_novel\t"
        "missing_truth_left\tmissing_truth_right\tmissing_truth_both\t"
        "missing_truth_none\tterminal_truth_gap_median\t"
        "sequence_after_contains_same_component_rows\t"
        "sequence_after_contained_by_same_component_rows\tcandidate_delta_gate\n"
        f"{label}\t{label}.tsv\tall_final\t3\t3\t2\t1\t1\t1\t1\t0\t"
        "1\t0\t0\t1\t80\t1\t1\t\n"
        f"{label}\t{label}.tsv\tcontains_same_component\t2\t2\t2\t1\t1\t0\t0\t0\t"
        "0\t0\t0\t1\t20\t2\t0\trecall_failure_completion_extend_transcripts<=-1\n"
        f"{label}\t{label}.tsv\tmax_shared_ge_0_75\t2\t2\t1\t0\t1\t1\t0\t1\t"
        "0\t1\t0\t0\t10\t0\t0\t\n"
    )


if __name__ == "__main__":
    unittest.main()
