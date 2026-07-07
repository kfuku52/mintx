#!/usr/bin/env python3
"""Tests for compare.py read-remap tool resolution."""

from __future__ import annotations

import argparse
import tempfile
import unittest
from pathlib import Path

from bench import compare


class CompareReadRemapTest(unittest.TestCase):
    def test_explicit_missing_bowtie2_paths_report_missing_tool(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            assembly = tmp_path / "assembly.fa"
            assembly.write_text(">a\nACGT\n")
            args = argparse.Namespace(
                bowtie2=str(tmp_path / "missing-bowtie2"),
                bowtie2_build=str(tmp_path / "missing-bowtie2-build"),
                left="reads.fq",
                right=None,
            )

            result = compare.run_read_remap("mintx", assembly, args, tmp_path, 1)

            self.assertEqual(result["remap_status"], "missing_tool")
            self.assertEqual(result["remap_bowtie2"], "")
            self.assertEqual(result["remap_bowtie2_build"], "")
            self.assertIn("missing-bowtie2-build", (tmp_path / "mintx.remap.log").read_text())
            self.assertIn("missing-bowtie2", (tmp_path / "mintx.remap.log").read_text())

    def test_remap_profile_overrides_global_method(self) -> None:
        args = argparse.Namespace(read_remap_method="bowtie2")
        self.assertEqual(
            compare.mintx_profile_read_remap_method(args, "mintx_remap_internal"),
            "internal",
        )
        self.assertEqual(
            compare.mintx_profile_read_remap_method(args, "mintx_remap_bowtie2"),
            "bowtie2",
        )

    def test_explicit_bowtie2_paths_are_used_and_recorded(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            assembly = tmp_path / "assembly.fa"
            reads = tmp_path / "reads.fq"
            assembly.write_text(">a\nACGTACGTACGT\n")
            reads.write_text("@r1\nACGT\n+\n!!!!\n")
            bowtie2_build = tmp_path / "fake-bowtie2-build"
            bowtie2 = tmp_path / "fake-bowtie2"
            bowtie2_build.write_text("#!/bin/sh\necho building \"$@\"\n")
            bowtie2.write_text(
                "#!/bin/sh\n"
                "echo '100 reads; of these:'\n"
                "echo '  87.65% overall alignment rate'\n"
            )
            bowtie2_build.chmod(0o755)
            bowtie2.chmod(0o755)
            args = argparse.Namespace(
                bowtie2=str(bowtie2),
                bowtie2_build=str(bowtie2_build),
                left=str(reads),
                right=None,
            )

            result = compare.run_read_remap("mintx", assembly, args, tmp_path, 1)

            self.assertEqual(result["remap_status"], "ok")
            self.assertEqual(result["remap_bowtie2"], str(bowtie2))
            self.assertEqual(result["remap_bowtie2_build"], str(bowtie2_build))
            self.assertTrue(result["remap_index_command"].startswith(str(bowtie2_build)))
            self.assertTrue(result["remap_command"].startswith(str(bowtie2)))
            self.assertEqual(result["remap_bowtie2_input_reads"], "100")
            self.assertEqual(result["remap_overall_alignment_rate"], "0.8765")
            self.assertEqual(result["remap_query_unit"], "reads")
            self.assertEqual(result["remap_query_records"], "100")

    def test_bowtie2_paired_log_records_pair_unit(self) -> None:
        result = compare.parse_bowtie2_remap_log(
            "\n".join(
                [
                    "10,000 reads; of these:",
                    "  10,000 (100.00%) were paired; of these:",
                    "  80.34% overall alignment rate",
                    "",
                ]
            )
        )

        self.assertEqual(result["remap_query_unit"], "pairs")
        self.assertEqual(result["remap_query_records"], "10000")
        self.assertEqual(result["remap_query_pairs"], "10000")
        self.assertEqual(result["remap_overall_alignment_rate"], "0.8034")
        self.assertEqual(result["remap_pair_any_mate_rate"], "0.8034")

    def test_internal_paired_remap_records_mate_and_pair_rates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            assembly = tmp_path / "assembly.fa"
            left = tmp_path / "reads_1.fq"
            right = tmp_path / "reads_2.fq"
            assembly.write_text(">a\nACGTACGTACGT\n")
            left.write_text("@r1\nACGT\n+\n!!!!\n@r2\nTTTT\n+\n!!!!\n")
            right.write_text("@r1\nCGTA\n+\n!!!!\n@r2\nGGGG\n+\n!!!!\n")
            args = argparse.Namespace(
                read_remap_method="internal",
                left=str(left),
                right=str(right),
            )

            result = compare.run_read_remap("mintx", assembly, args, tmp_path, 1)

            self.assertEqual(result["remap_status"], "ok")
            self.assertEqual(result["remap_query_unit"], "mates")
            self.assertEqual(result["remap_query_records"], "4")
            self.assertEqual(result["remap_query_pairs"], "2")
            self.assertEqual(result["remap_overall_alignment_rate"], "0.5")
            self.assertEqual(result["remap_pair_any_mate_rate"], "0.5")
            self.assertEqual(result["remap_pair_both_mates_rate"], "0.5")

    def test_internal_remap_matches_reverse_complements_without_window_index(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            assembly = tmp_path / "assembly.fa"
            left = tmp_path / "reads.fq"
            assembly.write_text(">a\nAAAACCCCGGGGTTTT\n")
            left.write_text(
                "@r1\nCCCC\n+\n!!!!\n"
                "@r2\nGGGG\n+\n!!!!\n"
                "@r3\nACAC\n+\n!!!!\n"
            )
            args = argparse.Namespace(
                read_remap_method="internal",
                left=str(left),
                right=None,
            )

            result = compare.run_read_remap("mintx", assembly, args, tmp_path, 1)

            self.assertEqual(result["remap_status"], "ok")
            self.assertEqual(result["remap_query_unit"], "reads")
            self.assertEqual(result["remap_query_records"], "3")
            self.assertEqual(result["remap_overall_alignment_rate"], "0.666666666667")
            log_text = (tmp_path / "mintx.remap.log").read_text()
            self.assertIn("read_storage: streamed_two_pass", log_text)
            self.assertIn("window_matcher: direct_exact", log_text)
            self.assertIn("unique_query_orientations:", log_text)
            self.assertIn("estimated_windows:", log_text)
            self.assertIn("scanned_windows:", log_text)
            self.assertIn("full_window_checks:", log_text)

    def test_internal_remap_uses_query_find_for_sparse_large_window_surface(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            assembly = tmp_path / "assembly.fa"
            left = tmp_path / "reads.fq"
            target = "CCCCCCCCCCCCCCCCCCCC"
            assembly.write_text(">a\n" + ("A" * 260_000) + target + "\n")
            left.write_text(
                f"@r1\n{target}\n+\n{'!' * len(target)}\n"
                "@r2\nGGGGAAAAGGGGAAAAGGGG\n+\n!!!!!!!!!!!!!!!!!!!!\n"
            )
            args = argparse.Namespace(
                read_remap_method="internal",
                left=str(left),
                right=None,
            )

            result = compare.run_read_remap("mintx", assembly, args, tmp_path, 1)

            self.assertEqual(result["remap_status"], "ok")
            self.assertEqual(result["remap_overall_alignment_rate"], "0.5")
            log_text = (tmp_path / "mintx.remap.log").read_text()
            self.assertIn("window_matcher: query_find_exact", log_text)
            self.assertIn("query_find_checks:", log_text)
            self.assertIn("scanned_windows: 0", log_text)

    def test_internal_remap_matcher_keeps_seed_bucket_for_dense_large_surface(self) -> None:
        self.assertEqual(
            compare.internal_exact_remap_matcher_mode(
                estimated_windows=1_000_000,
                query_orientations=200_000,
                contigs=1,
            ),
            "seed_bucket_exact",
        )
        self.assertEqual(
            compare.internal_exact_remap_matcher_mode(
                estimated_windows=1_000_000,
                query_orientations=100,
                contigs=1,
            ),
            "query_find_exact",
        )
        self.assertEqual(
            compare.internal_exact_remap_matcher_mode(
                estimated_windows=100_000,
                query_orientations=100,
                contigs=1,
            ),
            "direct_exact",
        )

    def test_internal_paired_remap_counts_unbalanced_valid_mates(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            assembly = tmp_path / "assembly.fa"
            left = tmp_path / "reads_1.fq"
            right = tmp_path / "reads_2.fq"
            assembly.write_text(">a\nACGTACGTACGT\n")
            left.write_text(
                "@r1\nACGT\n+\n!!!!\n"
                "@r2\nTTTT\n+\n!!!!\n"
                "@r3\nCGTA\n+\n!!!!\n"
            )
            right.write_text("@r1\nACGT\n+\n!!!!\n@r2\nNNNN\n+\n!!!!\n")
            args = argparse.Namespace(
                read_remap_method="internal",
                left=str(left),
                right=str(right),
            )

            result = compare.run_read_remap("mintx", assembly, args, tmp_path, 1)

            self.assertEqual(result["remap_status"], "ok")
            self.assertEqual(result["remap_query_records"], "4")
            self.assertEqual(result["remap_query_pairs"], "1")
            self.assertEqual(result["remap_overall_alignment_rate"], "0.75")
            self.assertEqual(result["remap_pair_any_mate_rate"], "1")
            self.assertEqual(result["remap_pair_both_mates_rate"], "1")

    def test_timing_efficiency_stats_keep_assembler_and_workflow_times(self) -> None:
        result = compare.assembly_efficiency_stats(
            {
                "seconds": "10.000",
                "remap_seconds": "2.500",
                "remap_overall_alignment_rate": "0.75",
                "assembly_bases": "1500000",
                "assembly_nonredundant_bases": "1000000",
            }
        )

        self.assertEqual(result["assembler_seconds"], "10")
        self.assertEqual(result["workflow_seconds_with_remap"], "12.5")
        self.assertEqual(result["remap_fraction_of_workflow"], "0.2")
        self.assertEqual(result["remap_per_assembly_mbase"], "0.5")
        self.assertEqual(result["remap_per_nonredundant_mbase"], "0.75")


if __name__ == "__main__":
    unittest.main()
