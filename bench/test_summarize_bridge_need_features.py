import subprocess
import tempfile
import unittest
from pathlib import Path


class SummarizeBridgeNeedFeaturesTest(unittest.TestCase):
    def test_summarizes_gap_rules_against_essential_gene_labels(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            coverage = tmp_path / "coverage.tsv"
            labels = tmp_path / "labels.tsv"
            detail = tmp_path / "detail.tsv"
            summary = tmp_path / "summary.tsv"
            coverage.write_text(
                "\t".join(
                    [
                        "output_gene",
                        "records",
                        "supported_transcript_count",
                        "mean_supported_transcript_fraction",
                        "top_transcript_fractions",
                        "top_transcript_gaps",
                    ]
                )
                + "\n"
                + "g1\t2\t1\t0.92\ttx1:0.920000:100\ttx1:left=3:right=5:internal=0:covered_runs=1:internal_spans=\n"
                + "g2\t1\t1\t0.91\ttx2:0.910000:100\ttx2:left=0:right=0:internal=4:covered_runs=2:internal_spans=20-23\n"
                + "g3\t1\t1\t0.99\ttx3:0.990000:100\ttx3:left=0:right=0:internal=0:covered_runs=1:internal_spans=\n"
            )
            labels.write_text(
                "output_gene\tpatch_records\tessential_any_patches\tmin_window_flank_min_side_support\tmax_window_both_flank_support\n"
                + "g1\t1\t1\t8\t2\n"
                + "g2\t1\t0\t4\t1\n"
                + "g3\t1\t1\t9\t3\n"
            )

            subprocess.run(
                [
                    "python3",
                    "bench/summarize_bridge_need_features.py",
                    "--coverage-hit",
                    str(coverage),
                    "--gene-leave-one-out",
                    str(labels),
                    "--out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            detail_rows = read_tsv(detail)
            by_gene = {row["output_gene"]: row for row in detail_rows}
            self.assertEqual(by_gene["g1"]["terminal_deficit"], "1")
            self.assertEqual(by_gene["g2"]["internal_deficit"], "1")
            self.assertEqual(by_gene["g2"]["fragmented_coverage"], "1")
            self.assertEqual(by_gene["g3"]["near_below_target_count"], "0")
            self.assertEqual(by_gene["g1"]["essential_gene"], "1")

            summary_rows = read_tsv(summary)
            by_rule = {row["rule"]: row for row in summary_rows}
            self.assertEqual(by_rule["near_below_target_count>0"]["selected_genes"], "2")
            self.assertEqual(
                by_rule["near_below_target_count>0"]["selected_essential_genes"], "1"
            )
            self.assertEqual(by_rule["near_below_target_count>0"]["recall"], "0.500000")


def read_tsv(path: Path) -> list[dict[str, str]]:
    header, *lines = path.read_text().strip().splitlines()
    fields = header.split("\t")
    return [dict(zip(fields, line.split("\t"))) for line in lines]


if __name__ == "__main__":
    unittest.main()
