#!/usr/bin/env python3
"""Tests for summarize_partial_terminal_extension_probe.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_partial_terminal_extension_probe.py")


class SummarizePartialTerminalExtensionProbeTest(unittest.TestCase):
    def test_joins_probe_rows_by_label_local_target_index(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            targets = root / "targets.tsv"
            targets.write_text(
                "label\tgene_id\ttranscript\tterminal_side\tgap_bases\tterminal_record\t"
                "terminal_priority_score\n"
                "seedA\tgene1\ttx1\tright\t10\trec1\t90\n"
                "seedA\tgene2\ttx2\tleft\t20\trec2\t80\n"
                "seedB\tgene3\ttx3\tright\t30\trec3\t70\n"
            )
            seed_a = root / "seed_a.candidates.tsv"
            seed_a.write_text(
                "candidate_id\tstatus\tsource_target_row\textension_bases\t"
                "gap_after_extension_bases\tgap_closed_fraction\tread_support\t"
                "support_margin\tdistant_support_margin\tmate_containment_support\t"
                "extension_sequence\n"
                "cand1\tcandidate\t1\t10\t0\t1\t3\t3\t3\t2\tGGGG\n"
                "cand2\tcandidate\t2\t6\t14\t0.3\t2\t1\t1\t1\tAAAA\n"
            )
            seed_b = root / "seed_b.candidates.tsv"
            seed_b.write_text(
                "candidate_id\tstatus\tsource_target_row\textension_bases\t"
                "gap_after_extension_bases\tgap_closed_fraction\tread_support\t"
                "support_margin\tdistant_support_margin\tmate_containment_support\t"
                "extension_sequence\n"
                "cand3\tcandidate\t1\t18\t12\t0.6\t4\t2\t2\t3\tTTTT\n"
            )
            out = root / "details.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--terminal-targets",
                    str(targets),
                    "--probe-candidates",
                    f"seedA={seed_a}",
                    "--probe-candidates",
                    f"seedB={seed_b}",
                    "--near-closed-fraction",
                    "0.5",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            by_tx = {row["transcript"]: row for row in rows}
            self.assertEqual(by_tx["tx1"]["probe_bucket"], "gap_closed")
            self.assertEqual(by_tx["tx2"]["probe_bucket"], "short_signal")
            self.assertEqual(by_tx["tx3"]["probe_bucket"], "near_closed")
            self.assertEqual(by_tx["tx3"]["label"], "seedB")
            self.assertEqual(by_tx["tx3"]["source_target_row"], "1")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["target_rows"], "3")
            self.assertEqual(summary_row["candidate_rows"], "3")
            self.assertEqual(summary_row["gap_closed_rows"], "1")
            self.assertEqual(summary_row["near_closed_rows"], "1")
            self.assertEqual(summary_row["short_signal_rows"], "1")
            self.assertEqual(summary_row["max_extension_bases"], "18")
            self.assertEqual(summary_row["top_transcript"], "tx3")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


if __name__ == "__main__":
    unittest.main()
