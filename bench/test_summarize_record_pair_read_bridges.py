import subprocess
import tempfile
import unittest
from pathlib import Path


class SummarizeRecordPairReadBridgesTest(unittest.TestCase):
    def test_detects_record_pair_read_bridge(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            labels = root / "labels.tsv"
            genes = root / "genes.tsv"
            pairs = root / "pairs.tsv"
            ranking = root / "ranking.tsv"
            ranking_summary = root / "ranking_summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1 mean_cov=12\nAAAACCCC\n"
                ">MinTx_c1_g1_i2 mean_cov=24\nGGGGTTTT\n"
                ">MinTx_c2_g1_i1\nACACACAC\n"
                ">MinTx_c2_g1_i2\nTGTGTGTG\n"
            )
            reads.write_text(
                "@r1\nAAAACCCCATATGGGGTTTT\n+\nIIIIIIIIIIIIIIIIIIII\n"
                "@r2\nAAAACCCCATATGGGGTTTT\n+\nIIIIIIIIIIIIIIIIIIII\n"
                "@r3\nACACACAC\n+\nIIIIIIII\n"
            )
            labels.write_text(
                "output_gene\tnear_below_target_count\n"
                "MinTx_c1_g1\t1\n"
                "MinTx_c2_g1\t0\n"
            )

            subprocess.run(
                [
                    "python3",
                    "bench/summarize_record_pair_read_bridges.py",
                    "--assembly",
                    str(assembly),
                    "--reads",
                    str(reads),
                    "--labels",
                    str(labels),
                    "--out",
                    str(genes),
                    "--pair-out",
                    str(pairs),
                    "--ranking-out",
                    str(ranking),
                    "--ranking-summary-out",
                    str(ranking_summary),
                    "-k",
                    "4",
                    "--min-record-anchor-kmers",
                    "2",
                    "--min-novel-run-kmers",
                    "4",
                    "--min-pair-support",
                    "2",
                ],
                check=True,
            )

            by_gene = {row["output_gene"]: row for row in read_tsv(genes)}
            self.assertEqual(by_gene["MinTx_c1_g1"]["target_gene"], "1")
            self.assertEqual(by_gene["MinTx_c1_g1"]["selected_bridge_pairs"], "1")
            self.assertEqual(by_gene["MinTx_c1_g1"]["max_pair_support_reads"], "2")
            self.assertEqual(by_gene["MinTx_c2_g1"]["selected_bridge_pairs"], "0")

            pair_rows = read_tsv(pairs)
            self.assertEqual(len(pair_rows), 1)
            self.assertEqual(pair_rows[0]["selected_pair"], "1")
            self.assertEqual(pair_rows[0]["support_reads"], "2")
            self.assertEqual(pair_rows[0]["effective_support_reads"], "2")
            self.assertEqual(pair_rows[0]["mean_read_pair_ambiguity"], "1")
            self.assertEqual(pair_rows[0]["pair_coverage_ratio"], "2")
            self.assertEqual(by_gene["MinTx_c1_g1"]["min_pair_coverage_ratio"], "2")

            summary_rows = read_tsv(ranking_summary)
            self.assertEqual(summary_rows[0]["precision"], "1")
            self.assertEqual(summary_rows[0]["recall"], "1")

    def test_discounts_reads_supporting_multiple_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            labels = root / "labels.tsv"
            genes = root / "genes.tsv"
            pairs = root / "pairs.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCC\n"
                ">MinTx_c1_g1_i2\nGGGGTTTT\n"
                ">MinTx_c1_g1_i3\nAAAAGGGG\n"
            )
            reads.write_text(
                "@r1\nAAAACCCCATATGGGGTTTT\n+\nIIIIIIIIIIIIIIIIIIII\n"
            )
            labels.write_text(
                "output_gene\tnear_below_target_count\n"
                "MinTx_c1_g1\t1\n"
            )

            subprocess.run(
                [
                    "python3",
                    "bench/summarize_record_pair_read_bridges.py",
                    "--assembly",
                    str(assembly),
                    "--reads",
                    str(reads),
                    "--labels",
                    str(labels),
                    "--out",
                    str(genes),
                    "--pair-out",
                    str(pairs),
                    "-k",
                    "4",
                    "--min-record-anchor-kmers",
                    "2",
                    "--min-novel-run-kmers",
                    "4",
                    "--min-pair-support",
                    "1",
                ],
                check=True,
            )

            pair_rows = read_tsv(pairs)
            self.assertGreaterEqual(len(pair_rows), 2)
            self.assertTrue(
                all(row["effective_support_reads"] != "1" for row in pair_rows)
            )
            self.assertTrue(
                all(row["mean_read_pair_ambiguity"] != "1" for row in pair_rows)
            )

    def test_terminal_anchor_filter_rejects_internal_only_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            labels = root / "labels.tsv"
            genes = root / "genes.tsv"
            pairs = root / "pairs.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nGATCAAAACCCCGATC\n"
                ">MinTx_c1_g1_i2\nTGCACCCCAAAATGCA\n"
            )
            reads.write_text(
                "@r1\nAAAACCCCATATCCCCAAAA\n+\nIIIIIIIIIIIIIIIIIIII\n"
                "@r2\nAAAACCCCATATCCCCAAAA\n+\nIIIIIIIIIIIIIIIIIIII\n"
            )
            labels.write_text(
                "output_gene\tnear_below_target_count\n"
                "MinTx_c1_g1\t1\n"
            )

            subprocess.run(
                [
                    "python3",
                    "bench/summarize_record_pair_read_bridges.py",
                    "--assembly",
                    str(assembly),
                    "--reads",
                    str(reads),
                    "--labels",
                    str(labels),
                    "--out",
                    str(genes),
                    "--pair-out",
                    str(pairs),
                    "-k",
                    "4",
                    "--min-record-anchor-kmers",
                    "2",
                    "--min-novel-run-kmers",
                    "4",
                    "--min-pair-support",
                    "1",
                    "--terminal-anchor-bases",
                    "4",
                ],
                check=True,
            )

            by_gene = {row["output_gene"]: row for row in read_tsv(genes)}
            self.assertEqual(by_gene["MinTx_c1_g1"]["selected_bridge_pairs"], "0")
            self.assertEqual(by_gene["MinTx_c1_g1"]["terminal_anchor_bases"], "4")
            self.assertEqual(read_tsv(pairs), [])


def read_tsv(path: Path) -> list[dict[str, str]]:
    header, *lines = path.read_text().strip().splitlines()
    fields = header.split("\t")
    return [dict(zip(fields, line.split("\t"))) for line in lines]


if __name__ == "__main__":
    unittest.main()
