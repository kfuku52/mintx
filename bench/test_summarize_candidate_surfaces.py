#!/usr/bin/env python3
"""Tests for summarize_candidate_surfaces.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_candidate_surfaces.py")


class SummarizeCandidateSurfacesTest(unittest.TestCase):
    def test_summarizes_truth_supported_non_existing_container_surface(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            write_tsv(
                candidates,
                [
                    {
                        "candidate_id": "rt1",
                        "status": "accepted",
                        "truth_status": "truth_contained",
                        "truth_class": "truth_supported",
                        "extension_bases": "10",
                    },
                    {
                        "candidate_id": "rt2",
                        "status": "support_rejected",
                        "truth_status": "uncontained",
                        "truth_class": "truth_uncontained",
                        "extension_bases": "5",
                    },
                    {
                        "record": "s2s1",
                        "status": "truth_contained",
                        "contained_in_truth": "1",
                    },
                    {
                        "applied_id": "rta1",
                        "truth_class": "truth_supported",
                        "sequence_after_contains_same_component_records": "2",
                        "applied_total_extension_bases": "7",
                        "terminal_truth_gap_bases": "100",
                    },
                    {
                        "candidate_id": "rt3",
                        "status": "accepted",
                        "truth_status": "truth_contained",
                        "truth_class": "truth_supported",
                        "candidate_contained_by_same_component_records": "1",
                        "extension_bases": "3",
                    },
                ],
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"surface={candidates}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                    "--recommendation-out",
                    str(recommendations),
                ],
                check=True,
            )

            row = read_tsv(summary)[0]
            self.assertEqual(row["records"], "5")
            self.assertEqual(row["positive_records"], "3")
            self.assertEqual(row["rejected_records"], "1")
            self.assertEqual(row["unknown_status_records"], "1")
            self.assertEqual(row["truth_supported_records"], "4")
            self.assertEqual(row["truth_uncontained_records"], "1")
            self.assertEqual(row["existing_container_records"], "1")
            self.assertEqual(row["non_existing_container_records"], "4")
            self.assertEqual(row["absorbs_existing_partial_records"], "1")
            self.assertEqual(row["truth_supported_non_existing_container_records"], "3")
            self.assertEqual(row["truth_uncontained_non_existing_container_records"], "1")
            self.assertEqual(
                row["positive_truth_supported_non_existing_container_records"],
                "2",
            )
            self.assertEqual(
                row["unknown_status_truth_supported_non_existing_container_records"],
                "1",
            )
            self.assertEqual(
                row["rejected_truth_uncontained_non_existing_container_records"],
                "1",
            )
            self.assertEqual(row["truth_supported_absorbs_existing_partial_records"], "1")
            self.assertEqual(row["extension_bases_sum"], "25")
            self.assertEqual(
                row["truth_supported_non_existing_container_extension_bases_sum"],
                "17",
            )
            self.assertEqual(
                row[
                    "truth_supported_non_existing_container_terminal_truth_gap_bases_sum"
                ],
                "100",
            )

            parsed = {row["record"]: row for row in read_tsv(records)}
            self.assertEqual(parsed["s2s1"]["status"], "unknown")
            self.assertEqual(parsed["s2s1"]["truth_status"], "truth_contained")
            self.assertEqual(parsed["s2s1"]["truth_class"], "truth_supported")
            self.assertEqual(parsed["rta1"]["status"], "applied")
            self.assertEqual(parsed["rta1"]["existing_container"], "false")
            self.assertEqual(parsed["rta1"]["absorbs_existing_partial"], "true")
            self.assertEqual(parsed["rt3"]["existing_container"], "true")

            recommendation = read_tsv(recommendations)[0]
            self.assertEqual(recommendation["recommended"], "true")
            self.assertEqual(recommendation["recommendation_status"], "surface_present")

    def test_can_reject_recommendation_by_uncontained_surface(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            write_tsv(
                candidates,
                [
                    {
                        "candidate_id": "rt1",
                        "status": "accepted",
                        "truth_status": "truth_contained",
                        "truth_class": "truth_supported",
                    },
                    {
                        "candidate_id": "rt2",
                        "status": "support_rejected",
                        "truth_status": "uncontained",
                        "truth_class": "truth_uncontained",
                    },
                ],
            )
            summary = root / "summary.tsv"
            recommendations = root / "recommendations.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"surface={candidates}",
                    "--out",
                    str(summary),
                    "--recommendation-out",
                    str(recommendations),
                    "--max-truth-uncontained-non-existing-container-records",
                    "0",
                ],
                check=True,
            )

            recommendation = read_tsv(recommendations)[0]
            self.assertEqual(recommendation["recommended"], "false")
            self.assertEqual(
                recommendation["recommendation_status"],
                "surface_present_uncontained_above_max",
            )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields = sorted({field for row in rows for field in row})
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
