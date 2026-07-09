#!/usr/bin/env python3
"""Tests for scan_near_below_positive_cases.py."""

from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from bench.scan_near_below_positive_cases import case_name, inputs_from_report, safe_name


class ScanNearBelowPositiveCasesTest(unittest.TestCase):
    def test_inputs_from_report_parses_mintx_command_and_infers_truth(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            input_dir = root / "inputs" / "seed17"
            input_dir.mkdir(parents=True)
            (input_dir / "sim_1.fq").write_text("@r1\nACGT\n+\n!!!!\n")
            (input_dir / "sim_2.fq").write_text("@r2\nTGCA\n+\n!!!!\n")
            (input_dir / "sim.transcripts.fa").write_text(">tx1 gene=g1\nACGTACGT\n")
            assembly = root / "run" / "mintx_readext.raw_component_paths.fa"
            assembly.parent.mkdir()
            assembly.write_text(">MinTx_c0_g1_i1\nACGTACGT\n")
            report = root / "run" / "mintx_readext.report.tsv"
            report.write_text(
                "readext_mintx_command\tmintx assemble "
                f"-1 {input_dir / 'sim_1.fq'} "
                f"-2 {input_dir / 'sim_2.fq'} "
                f"--component-paths {assembly}\n"
            )

            parsed = inputs_from_report(report)

            self.assertEqual(parsed.left, input_dir / "sim_1.fq")
            self.assertEqual(parsed.right, input_dir / "sim_2.fq")
            self.assertEqual(parsed.truth, input_dir / "sim.transcripts.fa")
            self.assertEqual(parsed.assembly, assembly)

    def test_case_name_and_safe_name_are_stable_for_work_paths(self) -> None:
        report = Path("work/cycle809/foo/seed7/mintx_readext.report.tsv")

        self.assertEqual(case_name(report), "cycle809/foo/seed7")
        self.assertEqual(safe_name(case_name(report)), "cycle809__foo__seed7")


if __name__ == "__main__":
    unittest.main()
