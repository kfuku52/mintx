import subprocess
import tempfile
import unittest
from pathlib import Path


class SummarizeBridgeTargetProxyTest(unittest.TestCase):
    def test_summarizes_features_and_ranks_proxy_rules(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            labels = root / "labels.tsv"
            candidates = root / "candidates.tsv"
            features = root / "features.tsv"
            rules = root / "rules.tsv"
            pair_rules = root / "pair_rules.tsv"
            ranking = root / "ranking.tsv"
            ranking_summary = root / "ranking_summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nAAAAGGGG\n"
                ">MinTx_c2_g1_i1\nTTTTCCCCAAAA\n"
                ">MinTx_c2_g1_i2\nCCCCAAAA\n"
            )
            labels.write_text(
                "output_gene\tnear_below_target_count\n"
                "MinTx_c1_g1\t1\n"
                "MinTx_c2_g1\t0\n"
            )
            candidates.write_text(
                "output_gene\tpatch_bases\tsupport\twindow_flank_min_side_support\twindow_both_flank_support\tflank_side_support_rescued\n"
                "MinTx_c1_g1\t47\t5\t3\t1\t1\n"
                "MinTx_c2_g1\t48\t12\t8\t2\t0\n"
            )

            subprocess.run(
                [
                    "python3",
                    "bench/summarize_bridge_target_proxy.py",
                    "--assembly",
                    str(assembly),
                    "--labels",
                    str(labels),
                    "--candidates",
                    str(candidates),
                    "--out",
                    str(features),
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

            feature_rows = read_tsv(features)
            by_gene = {row["output_gene"]: row for row in feature_rows}
            self.assertEqual(by_gene["MinTx_c1_g1"]["target_gene"], "1")
            self.assertEqual(by_gene["MinTx_c1_g1"]["candidate_len47"], "1")
            self.assertEqual(by_gene["MinTx_c2_g1"]["candidate_len48"], "1")
            self.assertEqual(by_gene["MinTx_c1_g1"]["rescued_candidates"], "1")

            rule_rows = read_tsv(rules)
            self.assertEqual(rule_rows[0]["precision"], "1")
            self.assertEqual(rule_rows[0]["recall"], "1")
            self.assertEqual(rule_rows[0]["f1"], "1")

            pair_rows = read_tsv(pair_rules)
            self.assertEqual(pair_rows[0]["precision"], "1")
            self.assertEqual(pair_rows[0]["recall"], "1")
            self.assertIn("left_feature", pair_rows[0])
            self.assertIn("right_feature", pair_rows[0])

            ranking_rows = read_tsv(ranking)
            self.assertEqual(
                {row["score_name"] for row in ranking_rows},
                {
                    "compact_short_candidate",
                    "short_or_candidate_diverse",
                    "bridge_need_score_v1",
                },
            )
            summary_rows = read_tsv(ranking_summary)
            self.assertIn("top_k", summary_rows[0])
            self.assertIn("f1", summary_rows[0])


def read_tsv(path: Path) -> list[dict[str, str]]:
    header, *lines = path.read_text().strip().splitlines()
    fields = header.split("\t")
    return [dict(zip(fields, line.split("\t"))) for line in lines]


if __name__ == "__main__":
    unittest.main()
