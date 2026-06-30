#!/usr/bin/env python3
"""Tests for compare_mintx_runs.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("compare_mintx_runs.py")


class CompareMinTxRunsTest(unittest.TestCase):
    def test_summarizes_matching_outputs_and_phase_totals(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for seed, base_total, new_total, base_count, new_count in [
                ("31", "10", "8", "3", "2"),
                ("37", "20", "25", "5", "4"),
            ]:
                write_run(root / f"base-{seed}" / "bucket", "same\n", base_total, base_count, "7", "11")
                write_run(root / f"new-{seed}" / "bucket", "same\n", new_total, new_count, "7", "11")

            out = root / "ab.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seeds",
                    "31,37",
                    "--principal-file",
                    "mintx.fa",
                    "--counter-key",
                    "pair_link_edges",
                    "--counter-key",
                    "component_paths",
                    "--phase-key",
                    "phase_total_ms",
                    "--phase-key",
                    "phase_count_kmers_ms",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = read_tsv(out)
            seed_rows = [row for row in rows if row["row_type"] == "seed"]
            self.assertEqual([row["status"] for row in seed_rows], ["ok", "ok"])
            self.assertEqual(seed_rows[0]["note"], "files_equal=true;counters_equal=true")

            phase_rows = {(row["row_type"], row["item"]): row for row in rows}
            total = phase_rows[("phase_total", "phase_total_ms")]
            self.assertEqual(total["base"], "30")
            self.assertEqual(total["new"], "33")
            self.assertEqual(total["delta"], "3")
            self.assertEqual(total["ratio"], "1.1")

            count = phase_rows[("phase_total", "phase_count_kmers_ms")]
            self.assertEqual(count["base"], "8")
            self.assertEqual(count["new"], "6")
            self.assertEqual(count["delta"], "-2")

    def test_reports_file_and_counter_mismatches(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "bucket", "base\n", "10", "3", "7", "11")
            write_run(root / "new-31" / "bucket", "new\n", "8", "2", "9", "11")

            out = root / "ab.tsv"
            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "31",
                    "--principal-file",
                    "mintx.fa",
                    "--counter-key",
                    "pair_link_edges",
                    "--counter-key",
                    "component_paths",
                    "--phase-key",
                    "phase_total_ms",
                    "--out",
                    str(out),
                    "--fail-on-mismatch",
                ],
                check=False,
            )
            self.assertEqual(result.returncode, 1)

            rows = read_tsv(out)
            by_type = {row["row_type"]: row for row in rows}
            self.assertEqual(by_type["seed"]["status"], "mismatch")
            self.assertEqual(by_type["seed"]["note"], "files_equal=false;counters_equal=false")
            self.assertEqual(by_type["file_mismatch"]["item"], "mintx.fa")
            self.assertEqual(by_type["file_mismatch"]["status"], "different")
            self.assertEqual(by_type["counter_mismatch"]["item"], "pair_link_edges")
            self.assertEqual(by_type["counter_mismatch"]["base"], "7")
            self.assertEqual(by_type["counter_mismatch"]["new"], "9")

    def test_ignores_principal_files_missing_from_both_runs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_run(root / "base-31" / "bucket", "same\n", "10", "3", "7", "11")
            write_run(root / "new-31" / "bucket", "same\n", "8", "2", "7", "11")

            out = root / "ab.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--base-pattern",
                    str(root / "base-{seed}"),
                    "--new-pattern",
                    str(root / "new-{seed}"),
                    "--seed",
                    "31",
                    "--principal-file",
                    "mintx.fa",
                    "--principal-file",
                    "mintx.paths.fa",
                    "--counter-key",
                    "pair_link_edges",
                    "--phase-key",
                    "phase_total_ms",
                    "--out",
                    str(out),
                    "--fail-on-mismatch",
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertFalse(any(row["row_type"] == "file_mismatch" for row in rows))
            seed = next(row for row in rows if row["row_type"] == "seed")
            self.assertEqual(seed["status"], "ok")


def write_run(
    run_dir: Path,
    fasta_text: str,
    phase_total: str,
    phase_count: str,
    pair_links: str,
    component_paths: str,
) -> None:
    run_dir.mkdir(parents=True)
    (run_dir / "mintx.fa").write_text(fasta_text)
    write_tsv(
        run_dir / "mintx.report.tsv",
        [
            {"metric": "phase_total_ms", "value": phase_total},
            {"metric": "phase_count_kmers_ms", "value": phase_count},
            {"metric": "pair_link_edges", "value": pair_links},
            {"metric": "component_paths", "value": component_paths},
        ],
    )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=["metric", "value"])
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
