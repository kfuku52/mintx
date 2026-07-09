#!/usr/bin/env python3
"""Tests for evaluate_patch_leave_one_out.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import textwrap
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("evaluate_patch_leave_one_out.py")


class EvaluatePatchLeaveOneOutTest(unittest.TestCase):
    def test_reports_patch_omission_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            assembly = root / "assembly.fa"
            candidates = root / "candidates.tsv"
            out = root / "leave_one_out.tsv"
            workdir = root / "work"
            evaluator = root / "fake_eval.py"
            truth.write_text(">tx1 gene=g1\nAAAACCCC\n")
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2 read_bridge_patch=1\nAAAAGGG\n"
                ">MinTx_c1_g1_i3 read_bridge_patch=1\nCCCCGGG\n"
            )
            candidates.write_text(
                "output_gene\tsequence\tsupport\tpair_mate_anchor_support\t"
                "window_both_flank_support\twindow_flank_min_side_support\t"
                "marginal_novel_kmers\tflank_side_support_rescued\n"
                "MinTx_c1_g1\tAAAAGGG\t7\t6\t5\t4\t3\t0\n"
                "MinTx_c1_g1\tCCCCGGG\t2\t1\t0\t1\t2\t1\n"
            )
            evaluator.write_text(
                textwrap.dedent(
                    """\
                    #!/usr/bin/env python3
                    import argparse
                    p = argparse.ArgumentParser()
                    p.add_argument("--assembly")
                    p.add_argument("--out")
                    p.add_argument("--truth")
                    p.add_argument("--tool")
                    p.add_argument("-k")
                    p.add_argument("--coverage-hit-min-transcript-kmer-fraction")
                    args = p.parse_args()
                    text = open(args.assembly).read()
                    score = 1.0
                    if "MinTx_c1_g1_i2" not in text:
                        score = 0.5
                    with open(args.out, "w") as handle:
                        handle.write("metric\\tvalue\\n")
                        handle.write(f"coverage_hit_multi_isoform_gene_complete_call_recall\\t{score}\\n")
                        handle.write(f"coverage_hit_called_truth_transcript_recall\\t{score}\\n")
                    """
                )
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--truth",
                    str(truth),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--workdir",
                    str(workdir),
                    "--candidate-tsv",
                    str(candidates),
                    "--evaluator",
                    str(evaluator),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual([row["patch_record"] for row in rows], ["MinTx_c1_g1_i2", "MinTx_c1_g1_i3"])
            self.assertEqual(rows[0]["essential_for_primary"], "1")
            self.assertEqual(rows[1]["essential_for_primary"], "0")
            self.assertEqual(rows[0]["gene_patch_ordinal"], "1")
            self.assertEqual(rows[1]["gene_patch_ordinal"], "2")
            self.assertEqual(rows[0]["gene_patch_count"], "2")
            self.assertEqual(rows[0]["delta_coverage_hit_multi_isoform_gene_complete_call_recall"], "-0.5")
            self.assertEqual(rows[0]["candidate_support"], "7")
            self.assertEqual(rows[1]["candidate_flank_side_support_rescued"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
