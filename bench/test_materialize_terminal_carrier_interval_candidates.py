#!/usr/bin/env python3
"""Tests for materialize_terminal_carrier_interval_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_carrier_interval_candidates.py")


class MaterializeTerminalCarrierIntervalCandidatesTest(unittest.TestCase):
    def test_materializes_supported_carrier_interval_and_measures_recovery(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            assembly = root / "assembly.fa"
            assembly.write_text(">carrier1\nGGGGTTTT\n")
            edge_fa = root / "edge.fa"
            edge_fa.write_text(">source1\nAAAACCCCGGGG\n")
            edge_tsv = root / "edge.tsv"
            write_tsv(edge_tsv, [{"materialized_id": "source1", "status": "materialized"}])
            pairs_tsv = root / "pairs.tsv"
            write_tsv(pairs_tsv, [])
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "assembly": str(assembly), "truth": str(truth)}])
            intervals = root / "intervals.tsv"
            write_tsv(
                intervals,
                [
                    {
                        "target_id": "target1",
                        "dataset": "ds",
                        "case": "caseA",
                        "output_gene": "gene1",
                        "transcript": "tx1",
                        "best_source_id": "source1",
                        "carrier_record": "carrier1",
                        "largest_interval_start": "0",
                        "largest_interval_end": "7",
                        "status": "ok",
                    }
                ],
            )
            support = root / "support.tsv"
            write_tsv(support, [{"target_id": "target1", "fully_read_supported": "1"}])
            mates = root / "mates.tsv"
            write_tsv(mates, [{"target_id": "target1", "has_pair_link": "1", "source_to_carrier_pair_reads": "2"}])
            out = root / "detail.tsv"
            summary = root / "summary.tsv"
            fasta = root / "candidates.fa"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case-summary",
                    str(cases),
                    "--edge-candidates",
                    str(edge_tsv),
                    "--edge-fasta",
                    str(edge_fa),
                    "--pair-combinations",
                    str(pairs_tsv),
                    "--carrier-intervals",
                    str(intervals),
                    "--carrier-read-support",
                    str(support),
                    "--carrier-mate-links",
                    str(mates),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                    "-k",
                    "4",
                    "--full-threshold",
                    "1.0",
                    "--spacer-bases",
                    "4",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["status"], "materialized")
            self.assertEqual(row["materialized_id"], "terminal_carrier_interval_candidate_1")
            self.assertEqual(row["source_fraction"], "0.692308")
            self.assertEqual(row["materialized_fraction"], "1")
            self.assertEqual(row["gap_reduction"], "4")
            self.assertEqual(row["converts_full"], "1")
            self.assertEqual(row["source_to_carrier_pair_reads"], "2")
            self.assertIn("NNNN", fasta.read_text())
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["input_rows"], "1")
            self.assertEqual(summary_row["materialized_rows"], "1")
            self.assertEqual(summary_row["full_rows"], "1")

    def test_filters_rows_without_required_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            truth = root / "truth.fa"
            truth.write_text(">tx1\nAAAACCCCGGGGTTTT\n")
            assembly = root / "assembly.fa"
            assembly.write_text(">carrier1\nGGGGTTTT\n")
            edge_fa = root / "edge.fa"
            edge_fa.write_text(">source1\nAAAACCCCGGGG\n")
            edge_tsv = root / "edge.tsv"
            write_tsv(edge_tsv, [{"materialized_id": "source1", "status": "materialized"}])
            pairs_tsv = root / "pairs.tsv"
            write_tsv(pairs_tsv, [])
            cases = root / "cases.tsv"
            write_tsv(cases, [{"case": "caseA", "assembly": str(assembly), "truth": str(truth)}])
            intervals = root / "intervals.tsv"
            write_tsv(
                intervals,
                [
                    {
                        "target_id": "target1",
                        "case": "caseA",
                        "transcript": "tx1",
                        "best_source_id": "source1",
                        "carrier_record": "carrier1",
                        "largest_interval_start": "0",
                        "largest_interval_end": "7",
                        "status": "ok",
                    }
                ],
            )
            support = root / "support.tsv"
            write_tsv(support, [{"target_id": "target1", "fully_read_supported": "0"}])
            mates = root / "mates.tsv"
            write_tsv(mates, [{"target_id": "target1", "has_pair_link": "1", "source_to_carrier_pair_reads": "2"}])
            out = root / "detail.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case-summary",
                    str(cases),
                    "--edge-candidates",
                    str(edge_tsv),
                    "--edge-fasta",
                    str(edge_fa),
                    "--pair-combinations",
                    str(pairs_tsv),
                    "--carrier-intervals",
                    str(intervals),
                    "--carrier-read-support",
                    str(support),
                    "--carrier-mate-links",
                    str(mates),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "-k",
                    "4",
                    "--spacer-bases",
                    "4",
                ],
                check=True,
            )

            self.assertEqual(read_tsv(out)[0]["status"], "read_support_filtered")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["input_rows"], "1")
            self.assertEqual(summary_row["materialized_rows"], "0")
            self.assertEqual(summary_row["fasta_records"], "0")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        if not fieldnames:
            handle.write("status\n")
            return
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
