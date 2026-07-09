#!/usr/bin/env python3
"""Tests for summarize_selector_failure_geometry.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_selector_failure_geometry.py")


class SummarizeSelectorFailureGeometryTest(unittest.TestCase):
    def test_summarizes_selector_hit_and_miss_geometry(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            targets = root / "case" / "targets.tsv"
            targets.parent.mkdir()
            write_tsv(
                targets,
                [
                    {
                        "output_gene": "MinTx_c0_g1",
                        "near_target_count": "1",
                        "recommended_action": "internal_bridge_or_patch",
                        "records": "4",
                        "near_target_internal_missing_kmers": "12",
                        "near_target_left_missing_kmers": "0",
                        "near_target_right_missing_kmers": "1",
                        "near_target_covered_runs": "3",
                        "near_target_main_internal_kmers": "12",
                        "min_near_fraction": "0.91",
                        "max_missing_fraction": "0.04",
                        "near_target_contributing_records": "tx1:r1,r2,r3",
                    },
                    {
                        "output_gene": "MinTx_c0_g2",
                        "near_target_count": "1",
                        "recommended_action": "terminal_extend",
                        "records": "2",
                        "near_target_internal_missing_kmers": "0",
                        "near_target_left_missing_kmers": "5",
                        "near_target_right_missing_kmers": "2",
                        "near_target_covered_runs": "1",
                        "near_target_main_internal_kmers": "0",
                        "min_near_fraction": "0.93",
                        "max_missing_fraction": "0.02",
                        "near_target_contributing_records": "tx2:r4",
                    },
                ],
            )
            case_summary = root / "cases.tsv"
            write_tsv(
                case_summary,
                [
                    {
                        "case": "cycle809_conservative_sequence_terminal_pair_validation/main/seed7",
                        "near_below_targets": str(targets),
                    }
                ],
            )
            pair_panel = root / "panel.tsv"
            write_tsv(
                pair_panel,
                [
                    {
                        "panel_gene_id": "c809_main_seed7:MinTx_c0_g1",
                        "observed_bridge_pairs": "7",
                        "max_pair_coverage_ratio": "3",
                        "effective_pair_bridge_score": "1200",
                    },
                    {
                        "panel_gene_id": "c809_main_seed7:MinTx_c0_g2",
                        "observed_bridge_pairs": "1",
                        "max_pair_coverage_ratio": "1",
                        "effective_pair_bridge_score": "10",
                    },
                ],
            )
            out = root / "detail.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--case-summary",
                    str(case_summary),
                    "--pair-panel",
                    str(pair_panel),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            detail_rows = read_tsv(out)
            self.assertEqual(detail_rows[0]["hit_observed_and_coverage_ratio"], "1")
            self.assertEqual(detail_rows[1]["max_terminal_missing_kmers"], "7")

            summary_rows = {row["group"]: row for row in read_tsv(summary)}
            self.assertEqual(summary_rows["all_targets"]["target_genes"], "2")
            self.assertEqual(summary_rows["hit_observed_ge_threshold=1"]["target_genes"], "1")
            self.assertEqual(summary_rows["hit_observed_ge_threshold=0"]["terminal_action_genes"], "1")


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
