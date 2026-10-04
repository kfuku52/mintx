import csv
import tempfile
import unittest
from pathlib import Path

from bench.summarize_raw_position_gaps import main, pair_support_summaries, weak_intervals, summarize, validate_target


def profile(node_counts, edge_counts, k=3):
    length = len(node_counts) + k - 1
    rows = []
    for position in range(length):
        row = {"profile_schema_version": "1", "transcript": "sample", "sequence_scope": "comparator_full",
               "read_surface": "raw_uncorrected", "target_length": str(length), "k": str(k),
               "solid_count": "3", "position0": str(position), "base_valid": "1"}
        for kind, counts in (("kmer", node_counts), ("transition", edge_counts)):
            if position >= len(counts):
                state, count = "outside_target", "NA"
            elif counts[position] is None:
                state, count = "invalid_bases", "NA"
            else:
                state, count = "valid", str(counts[position])
            row[f"{kind}_state"], row[f"{kind}_occurrence_count"] = state, count
        rows.append(row)
    return rows


def write_profile(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


class RawPositionGapTests(unittest.TestCase):
    def test_cli_pair_support_output_preserves_default_raw_tables(self):
        rows = profile([3, 3, 2, 3, 3], [3, 2, 2, 3])
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            source, raw_intervals, raw_targets = (root / name for name in ("source.tsv", "raw-gaps.tsv", "raw-targets.tsv"))
            write_profile(source, rows)
            main(["--positions", str(source), "--out-intervals", str(raw_intervals), "--out-targets", str(raw_targets)])
            for row in rows:
                row["profile_schema_version"] = "2"
                for kind in ("kmer", "transition"):
                    count = row[f"{kind}_occurrence_count"]
                    row[f"{kind}_distinct_input_pairs"] = "1" if count == "2" else count
            write_profile(source, rows)
            pair_intervals, pair_targets, support = (root / name for name in ("pair-gaps.tsv", "pair-targets.tsv", "pair-support.tsv"))
            main(["--positions", str(source), "--out-intervals", str(pair_intervals), "--out-targets", str(pair_targets),
                  "--out-pair-support", str(support)])
            self.assertEqual(pair_intervals.read_bytes(), raw_intervals.read_bytes())
            self.assertEqual(pair_targets.read_bytes(), raw_targets.read_bytes())
            with support.open(newline="") as handle:
                summaries = list(csv.DictReader(handle, delimiter="\t"))
            total = next(row for row in summaries if row["window_kind"] == "transition"
                         and row["selection"] == "all_raw_count3_weak_runs")
            self.assertEqual(total["raw_count_two_distinct_pair_one_window_positions"], "2")
            self.assertEqual(total["raw_count_two_distinct_pair_two_window_positions"], "0")

    def test_count_two_split_and_paired_flanks_do_not_imply_the_same_support(self):
        rows = profile([3] * 9, [3, 3, 3, 2, 2, 3, 3, 3])
        for row in rows:
            row["profile_schema_version"] = "2"
            for kind in ("kmer", "transition"):
                row[f"{kind}_distinct_input_pairs"] = row[f"{kind}_occurrence_count"]
        rows[3]["transition_distinct_input_pairs"] = "1"
        rows[0]["transition_distinct_input_pairs"] = "1"
        validate_target(rows)
        summary = next(row for row in pair_support_summaries(rows, 6)
                       if row["window_kind"] == "transition"
                       and row["selection"] == "raw_observed_internal_weak_le32_raw_flanks")
        self.assertEqual(summary["weak_runs"], 1)
        self.assertEqual(summary["raw_count_two_distinct_pair_one_window_positions"], 1)
        self.assertEqual(summary["raw_count_two_distinct_pair_two_window_positions"], 1)
        self.assertEqual(summary["runs_with_all_weak_keys_in_at_least_two_input_pairs"], 0)
        self.assertEqual(summary["runs_with_both_distinct_pair_count3_path_flanks"], 0)
        rows[3]["transition_distinct_input_pairs"] = "2"
        rows[0]["transition_distinct_input_pairs"] = "3"
        summary = next(row for row in pair_support_summaries(rows, 6)
                       if row["window_kind"] == "transition"
                       and row["selection"] == "raw_observed_internal_weak_le32_raw_flanks")
        self.assertEqual(summary["runs_with_both_pair_count3_flanks_and_weak_keys_in_at_least_two_pairs"], 1)

    def test_pair_surface_splits_a_run_hidden_by_two_occurrences_in_one_pair(self):
        rows = profile([3, 3, 3, 2, 3, 3, 3], [3, 3, 2, 2, 3, 3])
        legacy_raw = weak_intervals(validate_target(rows), (2,))
        for row in rows:
            row["profile_schema_version"] = "2"
            for kind in ("kmer", "transition"):
                count = row[f"{kind}_occurrence_count"]
                row[f"{kind}_distinct_input_pairs"] = "1" if count == "2" else count
        validate_target(rows)
        self.assertEqual(weak_intervals(rows, (2,)), legacy_raw)
        paired = weak_intervals(rows, (2,), min_path_flank_bases=5, count_surface="distinct_input_pairs")
        gap = next(row for row in paired if row["window_kind"] == "kmer")
        self.assertEqual(gap["count_surface"], "distinct_input_pairs")
        self.assertEqual(gap["weak_window_positions"], 1)
        self.assertEqual(gap["count_one_windows"], 1)
        self.assertEqual(gap["short_internal_observed_weak_with_path_flanks"], 1)

    def test_pair_surface_requires_exported_counts_and_cannot_exceed_occurrences(self):
        rows = profile([3, 3, 3], [3, 3])
        with self.assertRaisesRegex(ValueError, "schema 2"):
            weak_intervals(rows, count_surface="distinct_input_pairs")
        for row in rows:
            row["profile_schema_version"] = "2"
            for kind in ("kmer", "transition"):
                row[f"{kind}_distinct_input_pairs"] = row[f"{kind}_occurrence_count"]
        rows[0]["kmer_distinct_input_pairs"] = "4"
        with self.assertRaisesRegex(ValueError, "distinct input-pair count"):
            validate_target(rows)

    def test_boundary_deficits_and_observed_internal_gap_are_distinct(self):
        rows = profile([0, 3, 3, 1, 2, 3, 3, 3, 0], [0, 4, 1, 2, 4, 4, 4, 0])
        intervals = weak_intervals(validate_target(rows))
        node_c3 = [row for row in intervals if row["window_kind"] == "kmer" and row["count_threshold"] == 3]
        self.assertEqual([row["location"] for row in node_c3], ["left_boundary", "internal", "right_boundary"])
        gap = node_c3[1]
        self.assertEqual((gap["start_position0"], gap["end_position0_exclusive"]), (3, 5))
        self.assertEqual((gap["projected_base_start0"], gap["projected_base_end0_exclusive"]), (3, 7))
        self.assertEqual((gap["left_strong_run_windows"], gap["right_strong_run_windows"]), (2, 3))
        self.assertEqual((gap["count_one_windows"], gap["count_two_windows"]), (1, 1))
        self.assertEqual(gap["short_internal_observed_weak_hypothesis"], 1)
        self.assertEqual(gap["projected_base_span_length"], 4)
        self.assertEqual((gap["left_threshold_path_flank_bases"], gap["right_threshold_path_flank_bases"]), (4, 5))
        self.assertFalse(any(row["location"] == "internal" for row in intervals
                             if row["window_kind"] == "kmer" and row["count_threshold"] == 1))
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "positions.tsv"
            write_profile(path, rows)
            _, targets = summarize(path)
            node = next(row for row in targets if row["window_kind"] == "kmer" and row["count_threshold"] == 3)
            self.assertEqual(node["both_boundary_deficits"], 1)
            self.assertEqual(node["short_internal_observed_weak_hypotheses"], 1)

    def test_flank_length_requires_supported_transitions_as_well_as_nodes(self):
        rows = profile([3, 3, 3, 1, 3, 3, 3], [1, 3, 1, 1, 3, 3])
        intervals = weak_intervals(validate_target(rows), (3,), min_path_flank_bases=5)
        gap = next(row for row in intervals if row["window_kind"] == "kmer")
        self.assertEqual(gap["left_strong_run_windows"], 3)
        self.assertEqual(gap["left_threshold_path_flank_bases"], 4)
        self.assertEqual(gap["right_threshold_path_flank_bases"], 5)
        self.assertEqual(gap["both_threshold_path_flanks"], 0)
        self.assertEqual(gap["short_internal_observed_weak_with_path_flanks"], 0)

    def test_invalid_windows_are_not_count_zero_or_repair_candidates(self):
        rows = profile([3, 3, None, None, None, 3], [3, None, None, None, None])
        rows[4]["base_valid"] = "0"
        intervals = weak_intervals(validate_target(rows), (3,))
        node_gap = next(row for row in intervals if row["window_kind"] == "kmer")
        self.assertEqual(node_gap["invalid_windows"], 3)
        self.assertEqual(node_gap["raw_absent_windows"], 0)
        self.assertEqual(node_gap["minimum_valid_raw_count"], "NA")
        self.assertEqual(node_gap["short_internal_observed_weak_hypothesis"], 0)

    def test_truncated_and_corrected_profiles_are_rejected(self):
        rows = profile([3, 3, 3], [3, 3])
        with self.assertRaisesRegex(ValueError, "incomplete target"):
            validate_target(rows[:-1])
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "positions.tsv"
            rows[0]["read_surface"] = "corrected"
            write_profile(path, rows)
            with self.assertRaisesRegex(ValueError, "raw_uncorrected"):
                summarize(path)


if __name__ == "__main__":
    unittest.main()
