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


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
