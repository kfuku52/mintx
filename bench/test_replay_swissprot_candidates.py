#!/usr/bin/env python3
"""Tests for replay_swissprot_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("replay_swissprot_candidates.py")


class ReplaySwissProtCandidatesTest(unittest.TestCase):
    def test_replays_only_records_passing_recommended_gate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            records.write_text(
                "run_label\tsource\tcandidate_label\trecord_id\tquery_len\t"
                "top_query_cover_fraction\tprotein_guidance_class\ttop_accession\t"
                "top_subject\ttop_bitscore\ttop_bitscore_margin\ttruth_status\ttruth_class\n"
                "mintx\tsummary.tsv\tmanual\tq1\t12\t1.000000\tstrong_unique\tP1\t"
                "sp|P1|GOOD\t80.0\t60.0\ttruth_contained\ttruth_supported\n"
                "mintx\tsummary.tsv\tmanual\tq2\t12\t0.250000\tambiguous_top_hit\tP2\t"
                "sp|P2|AMB\t40.0\t2.0\tuncontained\ttruth_uncontained\n"
            )
            recommendation = root / "recommendation.tsv"
            recommendation.write_text(
                "label\tsource\trecommended\treason\tfield\tdirection\tthreshold\t"
                "filter_expression\ttruth_supported_total\ttruth_supported_kept\t"
                "truth_supported_recall\ttruth_uncontained_total\t"
                "truth_uncontained_dropped\ttruth_uncontained_drop_rate\t"
                "truth_uncontained_truth_kmer_supported_dropped\n"
                "mintx\tsummary.tsv\ttrue\tpassed recommendation floors\t"
                "top_query_cover_fraction\t>=\t1.000000\t"
                "top_query_cover_fraction>=1.000000\t1\t1\t1.000000\t1\t1\t1.000000\t0\n"
            )
            candidates = root / "manual.fa"
            candidates.write_text(">q1\nAAACCCGGGTTT\n>q2\nTTTCCCAAAGGG\n")
            base = root / "base.fa"
            base.write_text(">base1\nCCCC\n")
            replay = root / "replay.fa"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--records",
                    str(records),
                    "--recommendation",
                    str(recommendation),
                    "--candidate-fasta",
                    f"manual={candidates}",
                    "--base-assembly",
                    str(base),
                    "--out",
                    str(replay),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            replay_text = replay.read_text()
            self.assertIn(">base1", replay_text)
            self.assertIn("record_id=q1", replay_text)
            self.assertNotIn("record_id=q2", replay_text)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["status"], "ok")
            self.assertEqual(summary_row["selected_records"], "1")
            self.assertEqual(summary_row["output_records"], "2")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["record_id"], "q1")
            self.assertEqual(selected_row["truth_class"], "truth_supported")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
