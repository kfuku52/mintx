#!/usr/bin/env python3
"""Tests for summarize_swissprot_stitch_audit.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_swissprot_stitch_audit.py")


class SummarizeSwissProtStitchAuditTest(unittest.TestCase):
    def test_joins_truth_and_proxy_fields_for_shortest_outlier(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            audit = root / "audit.tsv"
            audit.write_text(
                "base_id\tbase_bases\tcandidate_records\tleft_records\tright_records\t"
                "left_record_ids\tright_record_ids\tleft_bases\tright_bases\t"
                "chosen_left_bases\tchosen_right_bases\tright_min_bases\t"
                "right_max_bases\trequested_right_policy\teffective_right_policy\t"
                "right_window_min_bases\tright_window_max_bases\tstitched_record_id\t"
                "stitched_bases\tstitched_added_bases\treplaced_records\t"
                "replaced_record_ids\tright_outlier_records\tright_outlier_record_ids\t"
                "right_outlier_record_bases\n"
                "base_safe\t100\t4\t2\t2\tl1,l2\tr_bad,r_good\t8,4\t9,6\t"
                "8\t6\t6\t9\tshortest-if-window\tshortest\t5\t10\tstitch_base_safe\t"
                "114\t6\t4\tl1,l2,r_bad,r_good\t1\tr_bad\t109\n"
                "base_long\t120\t4\t2\t2\tl3,l4\tr_short,r_long\t7,3\t5,8\t"
                "7\t8\t5\t8\tshortest-if-window\tlongest\t5\t10\tstitch_base_long\t"
                "135\t8\t4\tl3,l4,r_short,r_long\t0\t\t0\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "record_id\ttruth_status\tprotein_guidance_class\t"
                "read_terminal_suffix_trimmed_extension_bases\t"
                "read_terminal_source_mean_cov\n"
                "r_good\ttruth_contained\tno_hit\t6\t12.0\n"
                "r_bad\tuncontained\tno_hit\t9\t12.0\n"
                "r_short\ttruth_contained\tstrong_unique\t5\t9.0\n"
                "r_long\ttruth_contained\tstrong_unique\t8\t9.0\n"
            )
            summary = root / "summary.tsv"
            out_records = root / "records_out.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--audit",
                    str(audit),
                    "--records",
                    str(records),
                    "--out",
                    str(summary),
                    "--records-out",
                    str(out_records),
                    "--recommendation-out",
                    str(recommendations),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["rows"], "2")
            self.assertEqual(summary_row["effective_shortest_groups"], "1")
            self.assertEqual(summary_row["effective_longest_groups"], "1")
            self.assertEqual(summary_row["right_outlier_records"], "1")
            self.assertEqual(summary_row["right_outlier_truth_uncontained_records"], "1")
            self.assertEqual(summary_row["truth_safe_shortest_groups"], "1")
            self.assertEqual(summary_row["truth_unsafe_shortest_groups"], "0")

            by_base = {row["base_id"]: row for row in read_tsv(out_records)}
            self.assertEqual(by_base["base_safe"]["chosen_right_record_ids"], "r_good")
            self.assertEqual(by_base["base_safe"]["longest_right_record_ids"], "r_bad")
            self.assertEqual(
                by_base["base_safe"]["right_outlier_truth_statuses"],
                "uncontained",
            )
            self.assertEqual(by_base["base_safe"]["truth_safe_shortest"], "true")
            self.assertEqual(
                by_base["base_safe"][
                    "chosen_right_read_terminal_suffix_trimmed_extension_bases"
                ],
                "6",
            )
            self.assertEqual(
                by_base["base_long"]["longest_right_truth_statuses"],
                "truth_contained",
            )
            by_side = {row["side"]: row for row in read_tsv(recommendations)}
            self.assertEqual(by_side["right"]["recommended"], "true")
            self.assertEqual(
                by_side["right"]["recommendation_status"],
                "recommended",
            )
            self.assertEqual(by_side["right"]["window_min_bases"], "6")
            self.assertEqual(by_side["right"]["window_max_bases"], "9")
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-right-policy shortest-if-terminal-window",
                by_side["right"]["compare_arg"],
            )
            self.assertEqual(by_side["left"]["recommended"], "false")

    def test_joins_truth_and_proxy_fields_for_left_shortest_outlier(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            audit = root / "audit.tsv"
            audit.write_text(
                "base_id\tbase_bases\tcandidate_records\tleft_records\tright_records\t"
                "left_record_ids\tright_record_ids\tleft_bases\tright_bases\t"
                "left_min_bases\tleft_max_bases\tchosen_left_bases\t"
                "chosen_right_bases\tright_min_bases\tright_max_bases\t"
                "requested_left_policy\teffective_left_policy\t"
                "requested_right_policy\teffective_right_policy\t"
                "left_window_min_bases\tleft_window_max_bases\t"
                "right_window_min_bases\tright_window_max_bases\t"
                "stitched_record_id\tstitched_bases\tstitched_added_bases\t"
                "replaced_records\treplaced_record_ids\tleft_outlier_records\t"
                "left_outlier_record_ids\tleft_outlier_record_bases\t"
                "right_outlier_records\tright_outlier_record_ids\t"
                "right_outlier_record_bases\n"
                "base_left_safe\t100\t3\t2\t1\tl_good,l_bad\tr1\t6,9\t8\t"
                "6\t9\t6\t8\t8\t8\tshortest-if-terminal-window\tshortest\t"
                "longest\tlongest\t5\t10\t0\t0\tstitch_base_left_safe\t"
                "114\t5\t3\tl_good,l_bad,r1\t1\tl_bad\t109\t0\t\t0\n"
                "base_left_long\t120\t3\t2\t1\tl_short,l_long\tr2\t5,8\t7\t"
                "5\t8\t8\t7\t7\t7\tshortest-if-terminal-window\tlongest\t"
                "longest\tlongest\t5\t10\t0\t0\tstitch_base_left_long\t"
                "135\t8\t3\tl_short,l_long,r2\t0\t\t0\t0\t\t0\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "record_id\ttruth_status\tprotein_guidance_class\t"
                "read_terminal_prefix_trimmed_extension_bases\t"
                "read_terminal_source_mean_cov\n"
                "l_good\ttruth_contained\tstrong_unique\t6\t11.0\n"
                "l_bad\tuncontained\tstrong_unique\t9\t11.0\n"
                "l_short\ttruth_contained\tstrong_unique\t5\t9.0\n"
                "l_long\ttruth_contained\tstrong_unique\t8\t9.0\n"
            )
            summary = root / "summary.tsv"
            out_records = root / "records_out.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--audit",
                    str(audit),
                    "--records",
                    str(records),
                    "--out",
                    str(summary),
                    "--records-out",
                    str(out_records),
                    "--recommendation-out",
                    str(recommendations),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["rows"], "2")
            self.assertEqual(summary_row["left_effective_shortest_groups"], "1")
            self.assertEqual(summary_row["left_effective_longest_groups"], "1")
            self.assertEqual(summary_row["left_outlier_records"], "1")
            self.assertEqual(summary_row["left_outlier_truth_uncontained_records"], "1")
            self.assertEqual(summary_row["left_truth_safe_shortest_groups"], "1")
            self.assertEqual(summary_row["left_truth_unsafe_shortest_groups"], "0")

            by_base = {row["base_id"]: row for row in read_tsv(out_records)}
            self.assertEqual(
                by_base["base_left_safe"]["chosen_left_record_ids"],
                "l_good",
            )
            self.assertEqual(
                by_base["base_left_safe"]["longest_left_record_ids"],
                "l_bad",
            )
            self.assertEqual(
                by_base["base_left_safe"]["left_outlier_truth_statuses"],
                "uncontained",
            )
            self.assertEqual(
                by_base["base_left_safe"]["left_truth_safe_shortest"],
                "true",
            )
            self.assertEqual(
                by_base["base_left_safe"][
                    "chosen_left_read_terminal_prefix_trimmed_extension_bases"
                ],
                "6",
            )
            self.assertEqual(
                by_base["base_left_long"]["longest_left_truth_statuses"],
                "truth_contained",
            )
            by_side = {row["side"]: row for row in read_tsv(recommendations)}
            self.assertEqual(by_side["left"]["recommended"], "true")
            self.assertEqual(
                by_side["left"]["recommendation_status"],
                "recommended",
            )
            self.assertEqual(by_side["left"]["window_min_bases"], "6")
            self.assertEqual(by_side["left"]["window_max_bases"], "9")
            self.assertIn(
                "--mintx-swissprot-candidate-replay-stitch-contained-base-flanks-left-policy shortest-if-terminal-window",
                by_side["left"]["compare_arg"],
            )
            self.assertEqual(by_side["right"]["recommended"], "false")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
