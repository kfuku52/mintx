from __future__ import annotations

import gzip
import tempfile
import unittest
from pathlib import Path

from bench import run_public_abundance_stability as public


class PublicAbundanceStabilityTests(unittest.TestCase):
    def test_rank_metrics_reward_reference_rank_and_coverage(self) -> None:
        reference = {"t1": 60.0, "t2": 30.0, "t3": 10.0}
        perfect = public.rank_metrics(reference, reference)
        partial = public.rank_metrics(reference, {"t1": 60.0})
        self.assertAlmostEqual(perfect["abundance_rank_spearman"], 1.0)
        self.assertAlmostEqual(perfect["top_decile_overlap"], 1.0)
        self.assertAlmostEqual(perfect["reference_tpm_covered_fraction"], 1.0)
        self.assertAlmostEqual(partial["reference_tpm_covered_fraction"], 0.6)
        self.assertLess(partial["abundance_rank_spearman"], 1.0)

    def test_bootstrap_fastqs_are_deterministic_and_paired(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            left = root_path / "left.fq.gz"
            right = root_path / "right.fq.gz"
            self.write_fastq(left, "/1")
            self.write_fastq(right, "/2")
            first = public.make_bootstraps(
                left, right, root_path / "first", 2, 5, 7, False
            )
            second = public.make_bootstraps(
                left, right, root_path / "second", 2, 5, 7, False
            )
            self.assertEqual(first[0][0].read_bytes(), second[0][0].read_bytes())
            left_headers = self.headers(first[0][0])
            right_headers = self.headers(first[0][1])
            self.assertEqual(
                [value.removesuffix("/1") for value in left_headers],
                [value.removesuffix("/2") for value in right_headers],
            )
            self.assertTrue(all("bootstrap1:draw" in value for value in left_headers))

    def test_supported_truth_contains_only_oracle_observations(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            source = Path(root) / "truth.fa"
            source.write_text(">t1 one\nAAAA\n>t2 two\nCCCC\n>t3 three\nGGGG\n")
            destination = Path(root) / "supported.fa"
            public.write_supported_truth(
                source,
                destination,
                {1: {"t1": 10.0}, 2: {"t1": 5.0, "t3": 2.0}},
            )
            text = destination.read_text()
            self.assertIn(">t1 one", text)
            self.assertIn(">t3 three", text)
            self.assertNotIn(">t2 two", text)

    def test_summary_separates_bootstrap_and_between_sample_variation(self) -> None:
        rows = []
        for sample, value in (("s1", 0.2), ("s2", 0.8)):
            for bootstrap in (1, 2):
                rows.append(
                    {
                        "sample_id": sample,
                        "tool": "mintx",
                        "status": "ok",
                        "bootstrap": bootstrap,
                        "abundance_rank_spearman": value,
                        "top_decile_overlap": value,
                        "reference_tpm_covered_fraction": value,
                        "salmon_percent_mapped": 50,
                        "assembly_seconds": 1,
                        "assembly_peak_rss_bytes": 100,
                    }
                )
        summary = public.summarize(rows)[0]
        self.assertEqual(summary["abundance_rank_spearman_bootstrap_sd"], "0")
        self.assertEqual(summary["abundance_rank_spearman_between_sample_sd"], "0.3")

    def test_empty_assembly_is_retained_as_zero_utility(self) -> None:
        rows = public.empty_assembly_rows(
            {
                "sample_id": "s1",
                "scientific_name": "Example species",
                "accession": "RUN1",
            },
            "translig",
            {"seconds": "4.2", "peak_rss_bytes": "123"},
            {1: {"t1": 70.0, "t2": 30.0}, 2: {"t1": 100.0}},
        )
        self.assertEqual(len(rows), 2)
        self.assertTrue(all(row["status"] == "ok" for row in rows))
        self.assertTrue(all(row["assembly_outcome"] == "empty" for row in rows))
        self.assertTrue(all(row["abundance_rank_spearman"] == 0 for row in rows))
        self.assertTrue(all(row["reference_tpm_covered_fraction"] == 0 for row in rows))
        self.assertEqual(rows[0]["reference_supported_transcripts"], 2)
        self.assertEqual(public.summarize(rows)[0]["empty_assembly_samples"], 1)

    @staticmethod
    def write_fastq(path: Path, mate: str) -> None:
        with gzip.open(path, "wt") as handle:
            for index in range(3):
                handle.write(f"@read{index}{mate}\nACGT\n+\nIIII\n")

    @staticmethod
    def headers(path: Path) -> list[str]:
        with gzip.open(path, "rt") as handle:
            lines = handle.read().splitlines()
        return [lines[index] for index in range(0, len(lines), 4)]


if __name__ == "__main__":
    unittest.main()
