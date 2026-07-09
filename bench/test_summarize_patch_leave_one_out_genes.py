#!/usr/bin/env python3
"""Tests for summarize_patch_leave_one_out_genes.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_patch_leave_one_out_genes.py")


class SummarizePatchLeaveOneOutGenesTest(unittest.TestCase):
    def test_summarizes_gene_patch_essentiality(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            leave_one_out = root / "leave.tsv"
            gene_summary = root / "gene_summary.tsv"
            out = root / "out.tsv"
            leave_one_out.write_text(
                "patch_record\toutput_gene\tcandidate_support\t"
                "candidate_window_flank_min_side_support\t"
                "candidate_window_both_flank_support\t"
                "candidate_flank_side_support_rescued\t"
                "essential_for_primary\tessential_for_secondary\n"
                "p1\tg1\t10\t3\t1\t0\t1\t0\n"
                "p2\tg1\t20\t5\t2\t1\t0\t0\n"
                "p3\tg2\t4\t1\t0\t0\t0\t1\n"
            )
            gene_summary.write_text(
                "output_gene\tinput_records\tinput_max_record_bases\t"
                "input_min_record_bases\tselected_lengths\n"
                "g1\t2\t100\t50\t48:2\n"
                "g2\t1\t80\t80\t47:1\n"
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--leave-one-out",
                    str(leave_one_out),
                    "--gene-summary",
                    str(gene_summary),
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["output_gene"]: row for row in read_tsv(out)}
            self.assertEqual(rows["g1"]["patch_records"], "2")
            self.assertEqual(rows["g1"]["essential_any_patches"], "1")
            self.assertEqual(rows["g1"]["rescued_patches"], "1")
            self.assertEqual(rows["g1"]["input_records"], "2")
            self.assertEqual(rows["g2"]["essential_secondary_patches"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
