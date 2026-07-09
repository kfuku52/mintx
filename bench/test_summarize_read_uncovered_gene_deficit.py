import subprocess
import tempfile
import unittest
from pathlib import Path


class SummarizeReadUncoveredGeneDeficitTest(unittest.TestCase):
    def test_detects_internal_uncovered_read_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            reads = root / "reads.fq"
            labels = root / "labels.tsv"
            features = root / "features.tsv"
            ranking = root / "ranking.tsv"
            ranking_summary = root / "ranking_summary.tsv"
            assembly.write_text(
                ">MinTx_c1_g1_i1\nAAAACCCCGGGG\n"
                ">MinTx_c2_g1_i1\nGATCGATCGATC\n"
            )
            reads.write_text(
                "@r1\nAAAATTTTGGGG\n+\nIIIIIIIIIIII\n"
                "@r2\nAAAATTTTGGGG\n+\nIIIIIIIIIIII\n"
                "@r3\nGATCGATCGATC\n+\nIIIIIIIIIIII\n"
            )
            labels.write_text(
                "output_gene\tnear_below_target_count\n"
                "MinTx_c1_g1\t1\n"
                "MinTx_c2_g1\t0\n"
            )

            subprocess.run(
                [
                    "python3",
                    "bench/summarize_read_uncovered_gene_deficit.py",
                    "--assembly",
                    str(assembly),
                    "--reads",
                    str(reads),
                    "--labels",
                    str(labels),
                    "--out",
                    str(features),
                    "--ranking-out",
                    str(ranking),
                    "--ranking-summary-out",
                    str(ranking_summary),
                    "-k",
                    "4",
                    "--min-anchor-kmers",
                    "2",
                    "--min-internal-run-kmers",
                    "3",
                ],
                check=True,
            )

            by_gene = {row["output_gene"]: row for row in read_tsv(features)}
            self.assertEqual(by_gene["MinTx_c1_g1"]["target_gene"], "1")
            self.assertEqual(by_gene["MinTx_c1_g1"]["bridge_deficit_reads"], "2")
            self.assertEqual(
                by_gene["MinTx_c1_g1"]["max_internal_uncovered_run_kmers"],
                "3",
            )
            self.assertEqual(by_gene["MinTx_c2_g1"]["bridge_deficit_reads"], "0")

            summary_rows = read_tsv(ranking_summary)
            self.assertEqual(summary_rows[0]["precision"], "1")
            self.assertEqual(summary_rows[0]["recall"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    header, *lines = path.read_text().strip().splitlines()
    fields = header.split("\t")
    return [dict(zip(fields, line.split("\t"))) for line in lines]


if __name__ == "__main__":
    unittest.main()
