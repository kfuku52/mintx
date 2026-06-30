#!/usr/bin/env python3
"""Tests for aggregate_boundary_join_candidate_sweeps.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("aggregate_boundary_join_candidate_sweeps.py")


class AggregateBoundaryJoinCandidateSweepsTest(unittest.TestCase):
    def test_aggregates_matrix_sweeps_by_variant_and_threshold(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root, "seed37", "memory", "2", "2", "8", "6", "8", "2")
            write_run(root, "seed53", "memory", "4", "3", "16", "14", "16", "1")

            out = root / "aggregate.tsv"
            per_run = root / "per_run.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--matrix",
                    f"seed37={root / 'seed37' / 'matrix.tsv'}",
                    "--matrix",
                    f"seed53={root / 'seed53' / 'matrix.tsv'}",
                    "--thresholds",
                    "0.1",
                    "--recommend",
                    "--min-positive-recall",
                    "0.8",
                    "--out",
                    str(out),
                    "--per-run-out",
                    str(per_run),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["group"], "memory")
            self.assertEqual(row["threshold"], "0.1")
            self.assertEqual(row["recommended"], "true")
            self.assertEqual(row["recommendation_rank"], "1")
            self.assertEqual(row["recommendation_status"], "recommended")
            self.assertEqual(row["runs"], "2")
            self.assertEqual(row["records"], "30")
            self.assertEqual(row["kept_records"], "25")
            self.assertEqual(row["positive_records"], "6")
            self.assertEqual(row["kept_positive_records"], "5")
            self.assertEqual(row["positive_recall"], "0.833333333333")
            self.assertEqual(row["rejected_records"], "24")
            self.assertEqual(row["dropped_rejected_records"], "4")
            self.assertEqual(row["rejected_drop_rate"], "0.166666666667")
            self.assertEqual(row["truth_uncontained_records"], "24")
            self.assertEqual(row["dropped_truth_uncontained_records"], "3")
            self.assertEqual(row["truth_uncontained_drop_rate"], "0.125")

            per_run_rows = read_tsv(per_run)
            self.assertEqual(len(per_run_rows), 2)
            self.assertEqual({item["_matrix_label"] for item in per_run_rows}, {"seed37", "seed53"})

    def test_direct_sweeps_can_be_grouped_together(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep_a = root / "a.tsv"
            sweep_b = root / "b.tsv"
            write_sweep(sweep_a, "1", "1", "3", "2", "3", "1")
            write_sweep(sweep_b, "2", "2", "4", "3", "4", "1")

            out = root / "aggregate.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"a={sweep_a}",
                    "--sweep",
                    f"b={sweep_b}",
                    "--group-by",
                    "all",
                    "--threshold",
                    "0.1",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["group"], "all")
            self.assertEqual(row["runs"], "2")
            self.assertEqual(row["records"], "10")
            self.assertEqual(row["positive_recall"], "1")
            self.assertEqual(row["rejected_drop_rate"], "0.285714285714")

    def test_summary_rows_can_group_by_metadata_columns(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            arabidopsis = root / "arabidopsis.tsv"
            yeast = root / "yeast.tsv"
            write_sweep(arabidopsis, "1", "1", "3", "2", "3", "1")
            write_sweep(yeast, "1", "1", "5", "5", "5", "0")
            summary = root / "summary.tsv"
            write_tsv(
                summary,
                [
                    summary_row("mintx", "arabidopsis_thaliana", "fresh", arabidopsis),
                    summary_row("mintx", "saccharomyces_cerevisiae", "fresh", yeast),
                ],
            )

            out = root / "aggregate.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--summary",
                    f"panel={summary}",
                    "--group-by",
                    "columns",
                    "--group-column",
                    "species",
                    "--group-column",
                    "scenario",
                    "--recommend",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["group"]: row for row in read_tsv(out)}
            arabidopsis_group = "species=arabidopsis_thaliana|scenario=fresh"
            yeast_group = "species=saccharomyces_cerevisiae|scenario=fresh"
            self.assertEqual(rows[arabidopsis_group]["truth_uncontained_drop_rate"], "0.333333333333")
            self.assertEqual(rows[arabidopsis_group]["recommended"], "true")
            self.assertEqual(rows[yeast_group]["truth_uncontained_drop_rate"], "0")
            self.assertEqual(rows[yeast_group]["recommended"], "true")

    def test_recommendation_rejects_truth_supported_loss(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            sweep = root / "sweep.tsv"
            write_tsv(
                sweep,
                [
                    recommendation_row("0", "4", "4", "1", "1", "3", "3", "0"),
                    recommendation_row("0.1", "4", "3", "1", "1", "3", "2", "1"),
                    recommendation_row("0.5", "4", "0", "1", "0", "3", "0", "3"),
                ],
            )

            out = root / "aggregate.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--sweep",
                    f"truthy={sweep}",
                    "--group-by",
                    "all",
                    "--recommend",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["threshold"]: row for row in read_tsv(out)}
            self.assertEqual(rows["0.1"]["recommended"], "true")
            self.assertEqual(rows["0.1"]["recommendation_rank"], "1")
            self.assertEqual(rows["0.1"]["recommendation_status"], "recommended")
            self.assertEqual(rows["0.5"]["recommended"], "false")
            self.assertEqual(rows["0.5"]["recommendation_status"], "rejected")
            self.assertIn("truth_supported_recall_below_min", rows["0.5"]["recommendation_reason"])
            self.assertEqual(rows["0.5"]["truth_uncontained_drop_rate"], "1")


def write_run(
    root: Path,
    seed: str,
    variant: str,
    positive: str,
    kept_positive: str,
    rejected: str,
    kept_rejected: str,
    truth_uncontained: str,
    dropped_truth_uncontained: str,
) -> None:
    run_dir = root / seed
    run_dir.mkdir()
    sweep = run_dir / "sweep.tsv"
    write_sweep(
        sweep,
        positive,
        kept_positive,
        rejected,
        kept_rejected,
        truth_uncontained,
        dropped_truth_uncontained,
    )
    write_tsv(
        run_dir / "matrix.tsv",
        [
            {
                "variant": variant,
                "boundary_join_candidate_sweep_status": "ok",
                "boundary_join_candidate_sweep": str(sweep),
            }
        ],
    )


def write_sweep(
    path: Path,
    positive: str,
    kept_positive: str,
    rejected: str,
    kept_rejected: str,
    truth_uncontained: str,
    dropped_truth_uncontained: str,
) -> None:
    positive_count = int(positive)
    kept_positive_count = int(kept_positive)
    rejected_count = int(rejected)
    kept_rejected_count = int(kept_rejected)
    truth_uncontained_count = int(truth_uncontained)
    dropped_truth_uncontained_count = int(dropped_truth_uncontained)
    records = positive_count + rejected_count
    kept_records = kept_positive_count + kept_rejected_count
    write_tsv(
        path,
        [
            {
                "label": "mintx",
                "source": str(path.with_suffix(".fa")),
                "threshold": "0.1",
                "records": str(records),
                "kept_records": str(kept_records),
                "dropped_records": str(records - kept_records),
                "positive_records": positive,
                "kept_positive_records": kept_positive,
                "dropped_positive_records": str(positive_count - kept_positive_count),
                "rejected_records": rejected,
                "kept_rejected_records": kept_rejected,
                "dropped_rejected_records": str(rejected_count - kept_rejected_count),
                "truth_uncontained_records": truth_uncontained,
                "kept_truth_uncontained_records": str(
                    truth_uncontained_count - dropped_truth_uncontained_count
                ),
                "dropped_truth_uncontained_records": dropped_truth_uncontained,
                "accepted_records": kept_positive,
                "accepted_kept": kept_positive,
                "accepted_dropped": "0",
            }
        ],
    )


def summary_row(tool: str, species: str, scenario: str, sweep: Path) -> dict[str, str]:
    return {
        "tool": tool,
        "species": species,
        "scenario": scenario,
        "status": "ok",
        "boundary_join_candidate_sweep_status": "ok",
        "boundary_join_candidate_sweep": str(sweep),
    }


def recommendation_row(
    threshold: str,
    records: str,
    kept_records: str,
    truth_supported: str,
    kept_truth_supported: str,
    truth_uncontained: str,
    kept_truth_uncontained: str,
    dropped_truth_uncontained: str,
) -> dict[str, str]:
    truth_supported_count = int(truth_supported)
    kept_truth_supported_count = int(kept_truth_supported)
    records_count = int(records)
    kept_records_count = int(kept_records)
    truth_uncontained_count = int(truth_uncontained)
    kept_truth_uncontained_count = int(kept_truth_uncontained)
    return {
        "label": "mintx",
        "source": "candidates.fa",
        "threshold": threshold,
        "records": records,
        "kept_records": kept_records,
        "dropped_records": str(records_count - kept_records_count),
        "positive_records": truth_supported,
        "kept_positive_records": kept_truth_supported,
        "dropped_positive_records": str(truth_supported_count - kept_truth_supported_count),
        "rejected_records": truth_uncontained,
        "kept_rejected_records": kept_truth_uncontained,
        "dropped_rejected_records": str(truth_uncontained_count - kept_truth_uncontained_count),
        "truth_supported_records": truth_supported,
        "kept_truth_supported_records": kept_truth_supported,
        "dropped_truth_supported_records": str(truth_supported_count - kept_truth_supported_count),
        "truth_contained_records": truth_supported,
        "kept_truth_contained_records": kept_truth_supported,
        "dropped_truth_contained_records": str(truth_supported_count - kept_truth_supported_count),
        "truth_uncontained_records": truth_uncontained,
        "kept_truth_uncontained_records": kept_truth_uncontained,
        "dropped_truth_uncontained_records": dropped_truth_uncontained,
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
