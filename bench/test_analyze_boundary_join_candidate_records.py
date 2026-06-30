#!/usr/bin/env python3
"""Tests for analyze_boundary_join_candidate_records.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("analyze_boundary_join_candidate_records.py")


class AnalyzeBoundaryJoinCandidateRecordsTest(unittest.TestCase):
    def test_summarizes_strata_and_gate_retention(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            records = root / "records.tsv"
            write_tsv(
                records,
                [
                    record(
                        "bj1",
                        "accepted",
                        "positive",
                        "truth_contained",
                        "truth_supported",
                        "0.5",
                        "60",
                        "3",
                    ),
                    record(
                        "bj2",
                        "no_containment_rejected",
                        "rejected",
                        "truth_contained",
                        "truth_supported",
                        "0.2",
                        "50",
                        "1",
                    ),
                    record(
                        "bj3",
                        "selection_rejected",
                        "rejected",
                        "uncontained",
                        "truth_uncontained",
                        "0.05",
                        "30",
                        "2",
                    ),
                    record(
                        "bj4",
                        "fit_rejected",
                        "rejected",
                        "uncontained",
                        "truth_uncontained",
                        "0",
                        "-1",
                        "0",
                    ),
                ],
            )
            summary = root / "summary.tsv"
            gates = root / "gates.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"smoke={records}",
                    f"copy={records}",
                    "--out",
                    str(summary),
                    "--gates-out",
                    str(gates),
                    "--recommend-out",
                    str(recommendations),
                    "--include-combined",
                    "--combined-label",
                    "combined",
                    "--group-column",
                    "status_class",
                    "--group-column",
                    "truth_class",
                    "--numeric-field",
                    "abundance_fraction",
                    "--gate",
                    "abundance_fraction=0.1",
                    "--gate",
                    "score=45",
                    "--compound-gate",
                    "score=45+abundance_fraction=0.1,0.3",
                ],
                check=True,
            )

            summaries = {(row["label"], row["group"]): row for row in read_tsv(summary)}
            rejected_supported = summaries[
                ("smoke", "status_class=rejected|truth_class=truth_supported")
            ]
            self.assertEqual(rejected_supported["records"], "1")
            self.assertEqual(rejected_supported["truth_contained_records"], "1")
            self.assertEqual(rejected_supported["abundance_fraction_min"], "0.2")
            self.assertEqual(rejected_supported["abundance_fraction_max"], "0.2")

            gate_rows = {
                (row["label"], row["gate_field"], row["threshold"]): row
                for row in read_tsv(gates)
            }
            abundance_gate = gate_rows[("smoke", "abundance_fraction", "0.1")]
            self.assertEqual(abundance_gate["kept_records"], "2")
            self.assertEqual(abundance_gate["kept_positive_records"], "1")
            self.assertEqual(abundance_gate["positive_recall"], "1")
            self.assertEqual(abundance_gate["kept_truth_supported_records"], "2")
            self.assertEqual(abundance_gate["truth_supported_recall"], "1")
            self.assertEqual(abundance_gate["dropped_truth_uncontained_records"], "2")
            self.assertEqual(abundance_gate["truth_uncontained_drop_rate"], "1")
            self.assertEqual(abundance_gate["kept_no_containment_rejected_records"], "1")
            self.assertEqual(abundance_gate["no_containment_rejected_drop_rate"], "0")

            score_gate = gate_rows[("smoke", "score", "45")]
            self.assertEqual(score_gate["kept_records"], "2")
            self.assertEqual(score_gate["truth_supported_recall"], "1")
            self.assertEqual(score_gate["truth_uncontained_drop_rate"], "1")

            compound_gate = gate_rows[
                ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.1")
            ]
            self.assertEqual(compound_gate["kept_records"], "2")
            self.assertEqual(compound_gate["truth_supported_recall"], "1")
            self.assertEqual(compound_gate["truth_uncontained_drop_rate"], "1")

            strict_compound_gate = gate_rows[
                ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.3")
            ]
            self.assertEqual(strict_compound_gate["kept_records"], "1")
            self.assertEqual(strict_compound_gate["dropped_truth_supported_records"], "1")
            self.assertEqual(strict_compound_gate["truth_supported_recall"], "0.5")

            combined_gate = next(
                row
                for row in read_tsv(gates)
                if row["label"] == "combined"
                and row["gate_field"] == "abundance_fraction"
                and row["threshold"] == "0.1"
            )
            self.assertEqual(combined_gate["records"], "8")
            self.assertEqual(combined_gate["kept_records"], "4")
            self.assertEqual(combined_gate["truth_supported_recall"], "1")

            recommended_rows = {
                (row["label"], row["gate_field"], row["threshold"]): row
                for row in read_tsv(recommendations)
            }
            self.assertEqual(
                recommended_rows[("smoke", "abundance_fraction", "0.1")]["recommended"],
                "true",
            )
            self.assertEqual(
                recommended_rows[
                    ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.3")
                ]["recommendation_status"],
                "rejected",
            )
            self.assertIn(
                "truth_supported_recall_below_min",
                recommended_rows[
                    ("smoke", "score+abundance_fraction", "score>=45;abundance_fraction>=0.3")
                ]["recommendation_reason"],
            )


def record(
    name: str,
    status: str,
    status_class: str,
    truth_status: str,
    truth_class: str,
    abundance_fraction: str,
    score: str,
    min_bridge_support: str,
) -> dict[str, str]:
    return {
        "label": "old",
        "source": "old.tsv",
        "record": name,
        "status": status,
        "status_class": status_class,
        "truth_status": truth_status,
        "truth_class": truth_class,
        "truth_kmer_precision": "1",
        "best_truth_kmer_coverage": "1",
        "best_truth_record_kmer_fraction": "1",
        "novel_kmers": "0",
        "uncontained_truth_kmer_supported": "0",
        "abundance_fraction": abundance_fraction,
        "abundance": "1",
        "fit": "0.1",
        "score": score,
        "cross_max": "1",
        "cross_sum": "1",
        "novel": "0",
        "pair_frac": "1",
        "long_frac": "0",
        "len": "100",
        "min_bridge_support": min_bridge_support,
        "bridge_support_sum": "10",
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
