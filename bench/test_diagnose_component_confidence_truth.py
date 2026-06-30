#!/usr/bin/env python3
"""Tests for diagnose_component_confidence_truth.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("diagnose_component_confidence_truth.py")


class DiagnoseComponentConfidenceTruthTest(unittest.TestCase):
    def test_joins_confidence_with_truth_status_and_summarizes_tiers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            confidence = root / "confidence.tsv"
            confidence.write_text(
                "record_id\ttier\tscore\tpair_consistency_rate\tlong_pair_rate\t"
                "fit_abundance_fraction\tfit_residual_fraction\n"
                "MinTx_cp1\thard\t10\t4\t1\t0.5\t0.1\n"
                "MinTx_cp2\tsoft\t2\t0\t0\t0.0\t1.2\n"
            )
            per_record = root / "records.tsv"
            per_record.write_text(
                "record\tstatus\tcontained_in_truth\treverse_complement_contained\t"
                "contains_truth\thit_transcripts\thit_genes\thit_copy_groups\t"
                "copy_ambiguous\tmax_truth_fraction\trecord_kmers\ttruth_kmer_hits\t"
                "truth_kmer_precision\tbest_truth_kmer_transcript\t"
                "best_truth_kmer_coverage\tcontained_truth_transcripts\thits\n"
                "MinTx_cp1\ttruth_contained\t1\t0\t0\t1\t1\t1\t0\t0.9\t100\t95\t0.95\ttx1\t0.9\t\ttx1:0-90:+\n"
                "MinTx_cp2\tuncontained\t0\t0\t0\t0\t0\t0\t0\t0\t100\t20\t0.2\ttx2\t0.1\t\t\n"
            )
            out = root / "joined.tsv"
            summary = root / "summary.tsv"
            filter_summary = root / "filter_summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--confidence",
                    str(confidence),
                    "--per-record",
                    str(per_record),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--filter-summary-out",
                    str(filter_summary),
                ],
                check=True,
            )

            joined = read_tsv(out)
            self.assertEqual(joined[0]["truth_status"], "truth_contained")
            self.assertEqual(joined[1]["truth_status"], "uncontained")
            summary_rows = {row["tier"]: row for row in read_tsv(summary)}
            self.assertEqual(summary_rows["hard"]["truth_contained_records"], "1")
            self.assertEqual(summary_rows["hard"]["truth_kmer_precision_median"], "0.95")
            self.assertEqual(summary_rows["soft"]["uncontained_records"], "1")
            filter_rows = read_tsv(filter_summary)
            low_fit = next(
                row
                for row in filter_rows
                if row["filter"]
                == "soft:fit_abundance_fraction<=0.0+fit_residual_fraction>=0.15"
            )
            self.assertEqual(low_fit["records"], "2")
            self.assertEqual(low_fit["dropped_records"], "1")
            self.assertEqual(low_fit["dropped_uncontained_records"], "1")
            self.assertEqual(low_fit["dropped_truth_supported_records"], "0")
            self.assertEqual(low_fit["drop_precision"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
