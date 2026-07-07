import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("aggregate_cycle_panel.py")


class AggregateCyclePanelTest(unittest.TestCase):
    def test_writes_numbered_per_dataset_and_aggregate_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            self._write_summary(outdir, "ds-a", seconds="2.0", rss="1000000")
            self._write_summary(outdir, "ds-b", seconds="4.0", rss="3000000")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--outdir",
                    str(outdir),
                    "--cycle",
                    "504",
                    "--datasets",
                    "ds-a",
                    "ds-b",
                ],
                check=True,
            )

            per_dataset = self._read_rows(outdir / "per_dataset_comparison.tsv")
            self.assertEqual(["ds-a", "ds-b"], [row["dataset"] for row in per_dataset])
            self.assertEqual("1.0", per_dataset[0]["peak_rss_mb"])
            self.assertEqual("3.0", per_dataset[1]["peak_rss_mb"])

            aggregate = self._read_rows(outdir / "aggregate_comparison.tsv")
            self.assertEqual("Cycle504", aggregate[0]["cycle"])
            self.assertEqual("504", aggregate[0]["measured_cycle"])
            self.assertEqual("3.0", aggregate[0]["mean_seconds"])
            self.assertEqual("2.0", aggregate[0]["mean_peak_rss_mb"])
            self.assertEqual("0.33", aggregate[0]["mean_full_contained"])

    def _write_summary(self, outdir, dataset, seconds, rss):
        path = outdir / dataset / "degraded" / "seed1" / "summary.tsv"
        path.parent.mkdir(parents=True)
        fields = {
            "seconds": seconds,
            "peak_rss_bytes": rss,
            "eval_full_interval_or_truth_contained_recall": "0.33",
            "eval_path_full_recall": "0.005",
            "eval_truth_contained_in_assembly_recall": "0.005",
            "eval_mean_transcript_coverage": "0.56",
            "eval_kmer_recall": "0.85",
            "eval_kmer_precision": "0.98",
            "eval_uncontained_contigs": "28",
            "eval_path_chimeric_rate": "0.37",
            "assembly_records": "82",
            "assembly_bases": "55585",
            "assembly_n50": "1435",
            "report_component_path_phase_read_terminal_extend_ms": "100",
            "report_component_path_phase_boundary_join_ms": "50",
            "report_component_path_phase_boundary_join_candidate_generation_ms": "40",
            "report_component_path_read_terminal_preflight_prefix_accepted_candidates": "0",
            "report_component_path_read_terminal_preflight_suffix_accepted_candidates": "0",
            "report_component_path_read_terminal_extended_paths": "34",
        }
        with path.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(fields), delimiter="\t")
            writer.writeheader()
            writer.writerow(fields)

    def _read_rows(self, path):
        with path.open(newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
