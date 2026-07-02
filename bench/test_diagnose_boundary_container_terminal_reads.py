#!/usr/bin/env python3
"""Tests for diagnose_boundary_container_terminal_reads.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("diagnose_boundary_container_terminal_reads.py")


class DiagnoseBoundaryContainerTerminalReadsTest(unittest.TestCase):
    def test_reports_supported_and_missing_terminal_read_overlap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component_fasta = root / "components.fa"
            component_fasta.write_text(
                ">c0\nCCCCGGGG\n"
                ">c1\nAAAACCCCGGGGTTTT\n"
            )
            unmatched = root / "unmatched.tsv"
            unmatched.write_text(
                "label\trecord\tcontainer_idx\tcontainer_relation\t"
                "container_component_match\ttruth_class\n"
                "sample\tbj_missing\t0\texact\ttrue\ttruth_supported\n"
                "sample\tbj_supported\t1\texact\ttrue\ttruth_supported\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nGGAAAACC\n+\nIIIIIIII\n"
                "@r2\nTGGAAAACC\n+\nIIIIIIIII\n"
            )
            out = root / "diagnostic.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={unmatched}",
                    "--component-fasta",
                    f"sample={component_fasta}",
                    "--left",
                    str(reads),
                    "--min-anchor",
                    "4",
                    "--max-overlap",
                    "6",
                    "--min-support",
                    "2",
                    "--out",
                    str(out),
                ],
                check=True,
            )

            rows = {row["record"]: row for row in read_tsv(out)}
            missing = rows["bj_missing"]
            self.assertEqual(missing["terminal_candidate_generation_hint"], "no_terminal_read_overlap")
            self.assertEqual(missing["prefix_read_matches"], "0")
            self.assertEqual(missing["suffix_read_matches"], "0")

            supported = rows["bj_supported"]
            self.assertEqual(
                supported["terminal_candidate_generation_hint"],
                "supported_preflight_overlap_check_raw_novelty",
            )
            self.assertEqual(supported["container_record_name"], "c1")
            self.assertEqual(supported["prefix_read_matches"], "2")
            self.assertEqual(supported["prefix_supported_overlaps"], "1")
            self.assertEqual(supported["prefix_max_support"], "2")
            self.assertEqual(supported["prefix_max_conflicts"], "0")
            self.assertEqual(supported["prefix_max_extension_bases"], "3")
            self.assertEqual(supported["prefix_max_overlap"], "6")
            self.assertEqual(supported["suffix_supported_overlaps"], "0")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
