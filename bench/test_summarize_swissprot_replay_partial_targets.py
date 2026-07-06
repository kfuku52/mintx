#!/usr/bin/env python3
"""Tests for summarize_swissprot_replay_partial_targets.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_swissprot_replay_partial_targets.py")


class SummarizeSwissProtReplayPartialTargetsTest(unittest.TestCase):
    def test_joins_partial_opportunities_to_selected_replay_records(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            opportunity = root / "opportunity.tsv"
            opportunity.write_text(
                "label\ttranscript\tstatus\tcompletion_bucket\t"
                "primary_completion_action\tmissing_side\tinterval_coverage\t"
                "kmer_coverage\tfull_kmer\thigh_coverage_partial\t"
                "near_full_partial\thit_contigs\tleft_gap_bases\t"
                "right_gap_bases\tterminal_gap_bases\tinternal_gap_bases\t"
                "largest_gap_bases\tuncovered_bases\tgene_id\tlength\thits\n"
                "case1\ttxA\tpartial\tterminal_extend\textend_right\tright\t"
                "0.700000\t0.690000\t0\t1\t0\t1\t10\t50\t60\t0\t50\t"
                "60\tgeneA\t100\treplay_1:10-90:+\n"
                "case1\ttxB\tpartial\tterminal_extend_then_stitch\t"
                "extend_mixed_then_stitch\tmixed\t0.520000\t0.500000\t0\t"
                "1\t0\t2\t40\t45\t85\t12\t45\t97\t"
                "geneB\t200\treplay_2:40-100:+;terminal_ext_1:120-180:+\n"
            )
            selected = root / "selected.tsv"
            selected.write_text(
                "output_id\trecord_id\tsequence_bases\ttruth_status\t"
                "read_terminal_source_mean_cov\t"
                "read_terminal_prefix_trimmed_extension_bases\t"
                "read_terminal_suffix_trimmed_extension_bases\t"
                "protein_guidance_class\toutput_record_name\tapplied_id\t"
                "terminal_record\tterminal_materialized_chain_depth\t"
                "extension_bases\tgap_remaining_bases\tread_kmer_safety_status\n"
                "replay_1\tstitch_base1\t81\ttruth_contained\t10.0\t23\t0\tno_hit\n"
                "replay_2\tstitch_base2\t61\ttruth_contained\t8.0\t30\t0\tno_hit\n"
                "\t\t\t\t\t\t\t\tterminal_ext_1\tterminal_ext_1\t"
                "replay_3\t2\t37\t279\tpass\n"
            )
            out = root / "targets.tsv"
            summary = root / "summary.tsv"
            terminal_targets = root / "terminal_targets.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--opportunity",
                    str(opportunity),
                    "--selected",
                    str(selected),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--terminal-targets-out",
                    str(terminal_targets),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(rows[0]["hit_selected_record_ids"], "stitch_base1")
            self.assertEqual(
                rows[1]["hit_selected_record_ids"], "stitch_base2,terminal_ext_1"
            )
            self.assertEqual(rows[1]["hit_sequence_bases"], "61,")
            self.assertEqual(rows[1]["hit_protein_guidance_classes"], "no_hit,")
            self.assertEqual(rows[1]["hit_materialized_terminal_records"], ",replay_3")
            self.assertEqual(rows[1]["hit_materialized_chain_depths"], ",2")
            self.assertEqual(rows[1]["hit_extension_bases"], ",37")
            self.assertEqual(rows[1]["hit_gap_remaining_bases"], ",279")
            self.assertEqual(rows[1]["hit_read_kmer_safety_statuses"], ",pass")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["targets"], "2")
            self.assertEqual(summary_row["terminal_extend_transcripts"], "1")
            self.assertEqual(summary_row["terminal_extend_then_stitch_transcripts"], "1")
            self.assertEqual(summary_row["unique_hit_records"], "3")
            self.assertEqual(summary_row["stitched_hit_records"], "2")
            self.assertEqual(summary_row["materialized_hit_records"], "1")
            self.assertEqual(summary_row["read_kmer_safe_materialized_hit_records"], "1")
            self.assertEqual(summary_row["max_hit_materialized_chain_depth"], "2")
            self.assertEqual(summary_row["total_uncovered_bases"], "157")

            terminal_rows = read_tsv(terminal_targets)
            self.assertEqual(
                [(row["transcript"], row["terminal_side"]) for row in terminal_rows],
                [("txA", "left"), ("txA", "right"), ("txB", "left"), ("txB", "right")],
            )
            tx_a = terminal_rows[1]
            self.assertEqual(tx_a["terminal_record"], "replay_1")
            self.assertEqual(tx_a["record_start"], "10")
            self.assertEqual(tx_a["record_end"], "90")
            self.assertEqual(tx_a["gap_bases"], "50")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
