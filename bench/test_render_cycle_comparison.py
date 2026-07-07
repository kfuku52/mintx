import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("render_cycle_comparison.py")


class RenderCycleComparisonTest(unittest.TestCase):
    def test_renders_numbered_cycle_markdown_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            first = tmpdir / "cycle505.tsv"
            second = tmpdir / "cycle506.tsv"
            self._write_aggregate(first, "Cycle505", "505", "5.510999")
            self._write_aggregate(second, "Cycle506", "506", "5.420001")

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(first), str(second)],
                check=True,
                text=True,
                capture_output=True,
            )

            self.assertIn("| cycle | measured cycle | mean seconds |", result.stdout)
            self.assertIn("| Cycle505 | 505 | 5.511 |", result.stdout)
            self.assertIn("| Cycle506 | 506 | 5.420 |", result.stdout)
            self.assertNotIn("cycles ago", result.stdout)

    def test_accepts_legacy_aggregate_column_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            aggregate = Path(tmp) / "cycle496.tsv"
            aggregate.write_text(
                "\t".join(
                    [
                        "reported_cycle",
                        "measurement_cycle_num",
                        "mean_seconds",
                        "mean_peak_rss_mb",
                        "mean_full_plus_contained",
                        "mean_path_full",
                        "mean_truth_contained",
                        "mean_transcript_coverage",
                        "mean_kmer_recall",
                        "mean_kmer_precision",
                        "mean_uncontained_contigs",
                        "mean_path_chimeric_rate",
                        "mean_read_terminal_extend_ms",
                        "mean_boundary_join_ms",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "Cycle496",
                        "496",
                        "13.415",
                        "32.9",
                        "0.3300",
                        "0.0050",
                        "0.0050",
                        "0.5618",
                        "0.8578",
                        "0.9804",
                        "28.00",
                        "0.3716",
                        "12557.8",
                        "553.8",
                    ]
                )
                + "\n"
            )

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(aggregate)],
                check=True,
                text=True,
                capture_output=True,
            )

            self.assertIn("| Cycle496 | 496 | 13.415 | 32.9 | 0.3300 |", result.stdout)
            self.assertIn("| 12557.8 | 553.8 |", result.stdout)

    def test_overrides_reported_cycle_for_reused_measurement_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            aggregate = Path(tmp) / "cycle505.tsv"
            self._write_aggregate(aggregate, "Cycle505", "505", "5.510999")

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(aggregate),
                    "--override-cycle",
                    "1:Cycle507:505",
                ],
                check=True,
                text=True,
                capture_output=True,
            )

            self.assertIn("| Cycle507 | 505 | 5.511 |", result.stdout)
            self.assertNotIn("| Cycle505 | 505 |", result.stdout)

    def _write_aggregate(self, path, cycle, measured_cycle, seconds):
        fields = {
            "cycle": cycle,
            "measured_cycle": measured_cycle,
            "mean_seconds": seconds,
            "mean_peak_rss_mb": "28.265472",
            "mean_full_contained": "0.33",
            "mean_path_full": "0.005",
            "mean_truth_contained": "0.005",
            "mean_mean_transcript_coverage": "0.561804791",
            "mean_kmer_recall": "0.857824881",
            "mean_kmer_precision": "0.980398213",
            "mean_uncontained": "28",
            "mean_chimeric_rate": "0.371559139",
            "mean_read_terminal_ms": "4724.5",
            "mean_boundary_join_ms": "482.5",
        }
        path.write_text("\t".join(fields) + "\n" + "\t".join(fields.values()) + "\n")


if __name__ == "__main__":
    unittest.main()
