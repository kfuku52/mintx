from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from bench import analyze_fragment_span_diagnostics as analyze


HEADER = (
    "pair_index\tcandidate_index\tcomponent\tgene\tcandidate_length\t"
    "ordered_candidate_count\tcurrent_window_candidate_count\t"
    "gene_ordered_candidate_count\tgene_current_window_candidate_count\t"
    "candidate_placement_count\t"
    "orientation\tupstream_start\tdownstream_start\tstart_span\t"
    "outer_fragment_length\tupstream_read_length\tdownstream_read_length\t"
    "within_current_span\n"
)


def row(
    pair: int,
    candidate: int,
    length: int,
    orientation: str,
    span: int,
    outer: int,
    candidate_count: int,
    placement_count: int,
    within_current_span: int = 1,
) -> str:
    current_candidate_count = candidate_count if within_current_span else 0
    return (
        f"{pair}\t{candidate}\tMinTx_c0\tgene_a\t{length}\t{candidate_count}\t"
        f"{current_candidate_count}\t{candidate_count}\t{current_candidate_count}\t"
        f"{placement_count}\t{orientation}\t10\t{10 + span}\t{span}\t{outer}\t"
        f"75\t75\t{within_current_span}\n"
    )


class FragmentSpanDiagnosticTests(unittest.TestCase):
    def test_summary_separates_span_orientation_and_multi_placement_signal(self) -> None:
        text = HEADER
        text += row(1, 0, 1000, "forward", 175, 250, 1, 1)
        text += row(2, 0, 1000, "forward", 175, 250, 2, 1)
        text += row(2, 1, 1000, "forward", 225, 300, 2, 1)
        text += row(3, 0, 1000, "forward", 175, 250, 2, 2)
        text += row(3, 0, 1000, "forward", 185, 260, 2, 2)
        text += row(3, 1, 1000, "reverse", 175, 250, 2, 2)
        text += row(3, 1, 1000, "reverse", 185, 260, 2, 2)
        text += row(4, 0, 1000, "forward", 175, 250, 2, 1)
        text += row(4, 1, 1100, "forward", 175, 250, 2, 1)
        text += row(5, 0, 1000, "forward", 125, 200, 1, 1, 0)

        with tempfile.TemporaryDirectory() as root:
            diagnostic = Path(root) / "spans.tsv"
            diagnostic.write_text(text)
            groups, diagnostic_rows = analyze.read_groups(diagnostic)
            summary, components = analyze.summarize(groups, diagnostic_rows)

        self.assertEqual(summary["diagnostic_rows"], 10)
        self.assertEqual(summary["current_window_diagnostic_rows"], 9)
        self.assertEqual(summary["out_of_window_diagnostic_rows"], 1)
        self.assertEqual(summary["pair_groups"], 5)
        self.assertEqual(summary["ambiguous_pair_groups"], 3)
        self.assertEqual(summary["current_window_ambiguous_pair_groups"], 3)
        self.assertEqual(summary["span_informative_pair_groups"], 1)
        self.assertEqual(summary["orientation_informative_pair_groups"], 1)
        self.assertEqual(summary["joint_informative_pair_groups"], 2)
        self.assertEqual(summary["same_length_span_informative_pair_groups"], 1)
        self.assertEqual(summary["multi_placement_pair_groups"], 1)
        self.assertEqual(summary["calibration_unique_placement_pairs"], 2)
        self.assertEqual(summary["current_window_calibration_unique_placement_pairs"], 1)
        self.assertEqual(summary["fragment_length_median"], 225)
        self.assertEqual(len(components), 1)
        self.assertEqual(components[0]["ambiguous_pair_groups"], 3)

    def test_missing_columns_are_rejected(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            diagnostic = Path(root) / "invalid.tsv"
            diagnostic.write_text("pair_index\tcandidate_index\n1\t2\n")
            with self.assertRaisesRegex(ValueError, "missing diagnostic columns"):
                analyze.read_groups(diagnostic)

    def test_fragment_model_changes_a_membership_tie_using_length_density(self) -> None:
        groups = []
        for index in range(4):
            groups.append(
                analyze.PairGroup(
                    pair_index=index,
                    component="MinTx_c0",
                    gene=f"calibration_{index}",
                    candidates={
                        index: [
                            analyze.Placement(
                                candidate=index,
                                candidate_length=1000,
                                orientation="forward",
                                start_span=175,
                                outer_fragment_length=250,
                                within_current_span=True,
                            )
                        ]
                    },
                )
            )
        groups.append(
            analyze.PairGroup(
                pair_index=100,
                component="MinTx_c0",
                gene="ambiguous",
                candidates={
                    10: [
                        analyze.Placement(
                            candidate=10,
                            candidate_length=1000,
                            orientation="forward",
                            start_span=175,
                            outer_fragment_length=250,
                            within_current_span=True,
                        )
                    ],
                    11: [
                        analyze.Placement(
                            candidate=11,
                            candidate_length=1000,
                            orientation="forward",
                            start_span=275,
                            outer_fragment_length=350,
                            within_current_span=True,
                        )
                    ],
                },
            )
        )
        metrics, rows = analyze.score_fragment_model(groups, 0.0, 0.01, 260)
        ambiguous = {
            row["candidate_index"]: row
            for row in rows
            if row["gene"] == "ambiguous"
        }
        self.assertEqual(metrics["fragment_model_calibration_pairs"], 4)
        self.assertEqual(ambiguous[10]["current_rank"], 1)
        self.assertEqual(ambiguous[11]["current_rank"], 1)
        self.assertEqual(ambiguous[10]["fragment_rank"], 1)
        self.assertGreater(ambiguous[11]["fragment_rank"], 1)
        self.assertGreater(
            ambiguous[10]["fragment_theta"], ambiguous[11]["fragment_theta"]
        )
        self.assertEqual(ambiguous[10]["fragment_direct_rank"], 1)
        self.assertGreater(ambiguous[11]["fragment_direct_rank"], 1)

    def test_truth_annotation_compares_best_supported_ranks(self) -> None:
        rows = [
            {
                "component": "MinTx_c0",
                "gene": "gene_a",
                "candidate_index": 0,
                "fragment_rank": 1,
                "current_rank": 2,
                "fragment_direct_rank": 1,
                "current_raw_rank": 2,
            },
            {
                "component": "MinTx_c0",
                "gene": "gene_a",
                "candidate_index": 1,
                "fragment_rank": 2,
                "current_rank": 1,
                "fragment_direct_rank": 2,
                "current_raw_rank": 1,
            },
        ]
        with tempfile.TemporaryDirectory() as root:
            candidate_fasta = Path(root) / "candidates.fa"
            truth_fasta = Path(root) / "truth.fa"
            candidate_fasta.write_text(
                ">candidate_0 candidate_index=0\nAACCGGTT\n"
                ">candidate_1 candidate_index=1\nAATTAATT\n"
            )
            truth_fasta.write_text(">truth_0\nTTAACCGGTTAA\n")
            metrics, annotated = analyze.annotate_truth_support(
                rows, candidate_fasta, truth_fasta
            )

        self.assertEqual(metrics["truth_supported_candidates"], 1)
        self.assertEqual(
            metrics["fragment_model_truth_best_rank_improved_gene_groups"], 1
        )
        self.assertEqual(metrics["fragment_model_truth_supported_top1_gene_groups"], 1)
        self.assertEqual(metrics["current_model_truth_supported_top1_gene_groups"], 0)
        self.assertEqual(metrics["fragment_direct_truth_supported_top1_gene_groups"], 1)
        self.assertEqual(metrics["current_raw_truth_supported_top1_gene_groups"], 0)
        self.assertEqual(annotated[0]["truth_supported"], 1)
        self.assertEqual(annotated[1]["truth_supported"], 0)


if __name__ == "__main__":
    unittest.main()
