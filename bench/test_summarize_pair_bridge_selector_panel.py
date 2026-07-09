import subprocess
import tempfile
import unittest
from pathlib import Path


class SummarizePairBridgeSelectorPanelTest(unittest.TestCase):
    def test_combines_seed_panels_and_scores_rules(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            seed_a = root / "seed_a.tsv"
            seed_b = root / "seed_b.tsv"
            panel = root / "panel.tsv"
            rules = root / "rules.tsv"
            pair_rules = root / "pair_rules.tsv"
            ranking = root / "ranking.tsv"
            ranking_summary = root / "ranking_summary.tsv"
            header = "\t".join(
                [
                    "output_gene",
                    "target_gene",
                    "records",
                    "record_pairs",
                    "observed_bridge_pairs",
                    "selected_bridge_pairs",
                    "effective_selected_bridge_pairs",
                    "terminal_anchor_bases",
                    "max_pair_support_reads",
                    "max_pair_effective_support_reads",
                    "max_pair_mean_read_pair_ambiguity",
                    "max_pair_novel_run_kmers",
                    "max_pair_unique_novel_fraction",
                    "min_pair_coverage_ratio",
                    "max_pair_coverage_ratio",
                    "min_pair_length_ratio",
                    "pair_bridge_score",
                    "effective_pair_bridge_score",
                    "min_record_bases",
                    "max_record_bases",
                    "record_lengths",
                ]
            )
            seed_a.write_text(
                header
                + "\n"
                + "MinTx_c0_g1\t1\t2\t1\t1\t1\t1\t40\t10\t10\t1\t25\t1\t1\t5\t1\t250\t250\t100\t200\t100,200\n"
                + "MinTx_c0_g2\t0\t2\t1\t1\t1\t1\t40\t8\t8\t1\t25\t1\t1\t2\t1\t200\t200\t100\t220\t100,220\n"
            )
            seed_b.write_text(
                header
                + "\n"
                + "MinTx_c0_g3\t1\t2\t1\t1\t1\t1\t40\t12\t12\t1\t25\t1\t1\t6\t1\t300\t300\t100\t210\t100,210\n"
                + "MinTx_c0_g4\t0\t2\t1\t1\t1\t1\t40\t5\t5\t1\t25\t1\t1\t1.5\t1\t100\t100\t100\t230\t100,230\n"
            )

            subprocess.run(
                [
                    "python3",
                    "bench/summarize_pair_bridge_selector_panel.py",
                    "--features",
                    f"seedA={seed_a}",
                    "--features",
                    f"seedB={seed_b}",
                    "--out",
                    str(panel),
                    "--rules-out",
                    str(rules),
                    "--pair-rules-out",
                    str(pair_rules),
                    "--ranking-out",
                    str(ranking),
                    "--ranking-summary-out",
                    str(ranking_summary),
                ],
                check=True,
            )

            panel_rows = read_tsv(panel)
            self.assertEqual(panel_rows[0]["panel_gene_id"], "seedA:MinTx_c0_g1")
            self.assertEqual(len(panel_rows), 4)

            rule_rows = read_tsv(rules)
            self.assertEqual(rule_rows[0]["precision"], "1")
            self.assertEqual(rule_rows[0]["recall"], "1")

            pair_rule_rows = read_tsv(pair_rules)
            self.assertIn("left_feature", pair_rule_rows[0])
            self.assertIn("right_feature", pair_rule_rows[0])

            summary_rows = read_tsv(ranking_summary)
            self.assertIn("coverage_divergent_pair_bridge_score_v2", {
                row["score_name"] for row in summary_rows
            })


def read_tsv(path: Path) -> list[dict[str, str]]:
    header, *lines = path.read_text().strip().splitlines()
    fields = header.split("\t")
    return [dict(zip(fields, line.split("\t"))) for line in lines]


if __name__ == "__main__":
    unittest.main()
