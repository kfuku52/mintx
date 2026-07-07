#!/usr/bin/env python3
"""Tests for replay_read_terminal_support_rejected.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("replay_read_terminal_support_rejected.py")


class ReplayReadTerminalSupportRejectedTest(unittest.TestCase):
    def test_replays_longest_guarded_boundary_singleton(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=a\n"
                "AAACCC\n"
                ">rec2 len=6 path=b\n"
                "GGGTTT\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt1\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCGGG\ttrue\t1\t1\t1\t5\tGGG\t35\n"
                "rt2\t0\tsuffix\t1\t5\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTTTT\ttrue\t1\t1\t1\t5\tTTTTT\t36\n"
                "rt3\t0\tprefix\t1\t3\tsource_rejected\tsupport_rejected\t"
                "GGGAAACCC\ttrue\t1\t1\t1\t5\tGGG\t35\n"
                "rt4\t1\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "GGGTTTAAA\tfalse\t0\t0\t0\t0\tAAA\t35\n"
                "rt5\t1\tsuffix\t2\t3\tlocal_pass\taccepted\t"
                "GGGTTTCCC\ttrue\t1\t1\t1\t5\tCCC\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            applied = root / "applied.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--applied-out",
                    str(applied),
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][0], "rec1 len=11 path=a|support_rejected_replay_suffix=5|support_rejected_replay_suffix_candidate=rt2")
            self.assertEqual(parsed[0][1], "AAACCCTTTTT")
            self.assertEqual(parsed[1][0], "rec2 len=6 path=b")
            self.assertEqual(parsed[1][1], "GGGTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["candidate_rows"], "5")
            self.assertEqual(summary_row["eligible_rows"], "2")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["patched_records"], "1")
            self.assertEqual(summary_row["suffix_added_bases"], "5")
            self.assertEqual(summary_row["rejected_novelty_status"], "1")
            self.assertEqual(summary_row["rejected_boundary_source"], "1")
            self.assertEqual(summary_row["rejected_status"], "1")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt2")
            self.assertEqual(selected_row["added_bases"], "5")
            self.assertEqual(selected_row["compatible_support"], "1")

            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["record_idx"], "0")
            self.assertEqual(applied_row["side"], "suffix")
            self.assertEqual(applied_row["extension_bases"], "5")
            self.assertEqual(applied_row["source_bridge_support_sum"], "5")
            self.assertEqual(applied_row["sequence_after"], "AAACCCTTTTT")

            rejected_rows = {
                row["candidate_id"]: row for row in read_tsv(rejected)
            }
            self.assertEqual(rejected_rows["rt3"]["reject_reason"], "novelty_status")
            self.assertEqual(
                rejected_rows["rt3"]["candidate_sequence_relation"], "prefix_added"
            )
            self.assertEqual(
                rejected_rows["rt4"]["reject_reason"], "boundary_source"
            )
            self.assertEqual(
                rejected_rows["rt4"]["candidate_sequence_relation"], "suffix_added"
            )

    def test_resolve_record_idx_by_path_uses_stitched_fasta_path(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=stale\n"
                "GGGTTT\n"
                ">rec2 len=6 path=source_path|read_terminal_prefix=4\n"
                "AAACCC\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_path\t0\tsource_path\tsuffix\t1\t3\tlocal_pass\t"
                "support_rejected\tAAACCCTTT\ttrue\t1\t1\t1\t5\tTTT\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--resolve-record-idx-by-path",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "GGGTTT")
            self.assertEqual(parsed[1][1], "AAACCCTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["resolve_record_idx_by_path"], "true")
            self.assertEqual(summary_row["selected_path_resolved_rows"], "1")
            self.assertEqual(summary_row["selected_path_resolved_changed_rows"], "1")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_path")
            self.assertEqual(selected_row["record_idx"], "1")
            self.assertEqual(selected_row["original_record_idx"], "0")
            self.assertEqual(selected_row["source_resolution"], "path_normalized")

    def test_open_terminal_surface_profile_allows_not_required_non_boundary_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=a\n"
                "AAACCC\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_open\t0\tsuffix\t1\t3\tnot_required\tsupport_rejected\t"
                "AAACCCTTT\tfalse\t0\t0\t0\t0\tTTT\t35\n"
                "rt_status\t0\tprefix\t1\t3\tnot_required\taccepted\t"
                "GGGAAACCC\tfalse\t0\t0\t0\t0\tGGG\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--surface-profile",
                    "open_terminal",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["surface_profile"], "open_terminal")
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["boundary_container_records_sum"], "0")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_open")
            rejected_rows = read_tsv(rejected)
            self.assertEqual(rejected_rows[0]["reject_reason"], "status")

    def test_open_terminal_max5_surface_profile_caps_short_tails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=a\n"
                "AAACCC\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_short\t0\tsuffix\t1\t5\tnot_required\tsupport_rejected\t"
                "AAACCCTTTTT\tfalse\t0\t0\t0\t0\tTTTTT\t35\n"
                "rt_long\t0\tprefix\t1\t6\tnot_required\tsupport_rejected\t"
                "GGGGGGAAACCC\tfalse\t0\t0\t0\t0\tGGGGGG\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--surface-profile",
                    "open_terminal_max5",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCTTTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["surface_profile"], "open_terminal_max5")
            self.assertEqual(summary_row["max_trimmed_extension_bases"], "5")
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_short")
            rejected_rows = {row["candidate_id"]: row for row in read_tsv(rejected)}
            self.assertEqual(rejected_rows["rt_long"]["reject_reason"], "extension_bases")

    def test_open_terminal_bridge12_max30_profile_replays_shorter_bridge_tail(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(">rec1 len=8 path=a\nAAAACCCC\n")
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_strong\t0\tsuffix\t1\t20\tnot_required\tsupport_rejected\t"
                "AAAACCCCGGGG\tfalse\t0\t0\t0\t12\tGGGGTTTTTTTTTTTTTTTT\t35\n"
                "rt_weak\t0\tprefix\t1\t20\tnot_required\tsupport_rejected\t"
                "TTTTAAAACCCC\tfalse\t0\t0\t0\t11\tTTTTAAAAAAAAAAAAAAAA\t35\n"
                "rt_long\t0\tprefix\t1\t31\tnot_required\tsupport_rejected\t"
                "GGGGAAAACCCC\tfalse\t0\t0\t0\t12\tGGGGCCCCCCCCCCCCCCCCCCCCCCCCCCC\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--surface-profile",
                    "open_terminal_bridge12_max30",
                ],
                check=True,
            )

            self.assertEqual(read_fasta(out)[0][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["surface_profile"], "open_terminal_bridge12_max30")
            self.assertEqual(summary_row["max_trimmed_extension_bases"], "30")
            self.assertEqual(summary_row["min_source_bridge_support_sum"], "12")
            self.assertEqual(summary_row["min_source_mean_cov"], "0")
            self.assertEqual(summary_row["allow_primary_shorter_sequence_added_bases"], "true")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_shorter_sequence_added_bases_rows"], "1")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_strong")
            self.assertEqual(selected_row["added_bases"], "4")
            self.assertEqual(selected_row["trimmed_minus_added_bases"], "16")
            rejected_rows = {row["candidate_id"]: row for row in read_tsv(rejected)}
            self.assertEqual(
                rejected_rows["rt_weak"]["reject_reason"],
                "source_bridge_support",
            )
            self.assertEqual(rejected_rows["rt_long"]["reject_reason"], "extension_bases")

    def test_copy_source_extension_rows_preserves_source_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=source_path\n"
                "AAACCC\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_copy\t0\tsource_path\tsuffix\t1\t3\tlocal_pass\t"
                "support_rejected\tAAACCCTTT\ttrue\t1\t1\t1\t5\tTTT\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            applied = root / "applied.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--applied-out",
                    str(applied),
                    "--copy-source-extension-rows",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual([seq for _header, seq in parsed], ["AAACCC", "AAACCCTTT"])
            self.assertIn("source_extension_copy_rt_copy", parsed[1][0])

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["copy_source_extension_rows"], "true")
            self.assertEqual(summary_row["patched_records"], "0")
            self.assertEqual(summary_row["selected_source_extension_copy_rows"], "1")
            self.assertEqual(summary_row["selected_source_extension_copy_bases"], "9")
            self.assertEqual(
                summary_row["selected_source_extension_copy_added_bases"],
                "3",
            )

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["sequence_mode"], "copy_source_extension")
            self.assertEqual(selected_row["candidate_sequence_relation"], "suffix_added")
            self.assertEqual(read_tsv(applied), [])

    def test_copy_contained_source_rows_emits_resolved_source_copy(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">stale len=4 path=stale\n"
                "GGGG\n"
                ">source len=8 path=source_path|rank=1\n"
                "AAACCCGG\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_contained\t0\tsource_path\tsuffix\t1\t3\tlocal_pass\t"
                "support_rejected\tAAACCC\ttrue\t1\t1\t1\t5\tGG\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--resolve-record-idx-by-path",
                    "--copy-contained-source-rows",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(
                [seq for _header, seq in parsed],
                ["GGGG", "AAACCCGG", "AAACCCGG"],
            )
            self.assertIn("contained_source_copy_rt_contained", parsed[2][0])

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["copy_contained_source_rows"], "true")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["patched_records"], "0")
            self.assertEqual(summary_row["selected_contained_source_copy_rows"], "1")
            self.assertEqual(summary_row["selected_contained_source_copy_bases"], "8")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["record_idx"], "1")
            self.assertEqual(selected_row["original_record_idx"], "0")
            self.assertEqual(selected_row["source_resolution"], "path_normalized")
            self.assertEqual(selected_row["sequence_mode"], "copy_contained_source")
            self.assertEqual(
                selected_row["candidate_sequence_relation"],
                "candidate_contained_by_source",
            )
            self.assertEqual(read_tsv(rejected), [])

    def test_copy_contained_source_rows_can_terminal_read_extend_copy(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">source len=8 path=source_path\n"
                "AAACCCGG\n"
            )
            reads = root / "reads.fq"
            reads.write_text(
                "@r1\nAAACCCGGTT\n+\nIIIIIIIIII\n"
                "@r2\nGGGTTTCC\n+\nIIIIIIII\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\trecord_path\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_contained\t0\tsource_path\tsuffix\t1\t2\tlocal_pass\t"
                "support_rejected\tAAACCC\ttrue\t1\t1\t1\t5\tGG\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--copy-contained-source-rows",
                    "--copy-contained-source-terminal-read-extend",
                    "--copy-contained-source-terminal-read-extend-left",
                    str(reads),
                    "--copy-contained-source-terminal-read-extend-k",
                    "4",
                    "--copy-contained-source-terminal-read-extend-min-anchor",
                    "4",
                    "--copy-contained-source-terminal-read-extend-max-overlap",
                    "8",
                    "--copy-contained-source-terminal-read-extend-min-raw-kmer-count",
                    "1",
                    "--copy-contained-source-terminal-read-extend-max-add-per-side",
                    "10",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(
                [seq for _header, seq in parsed],
                ["AAACCCGG", "AAACCCGGTT"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "selected_contained_source_copy_terminal_read_extend_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "selected_contained_source_copy_terminal_read_extend_bases"
                ],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "selected_contained_source_copy_terminal_read_extend_prefix_bases"
                ],
                "0",
            )
            self.assertEqual(
                summary_row[
                    "selected_contained_source_copy_terminal_read_extend_suffix_bases"
                ],
                "2",
            )
            self.assertEqual(
                summary_row["selected_contained_source_copy_terminal_read_extend_k"],
                "4",
            )

            both_out = root / "patched_both.fa"
            both_summary = root / "summary_both.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(both_out),
                    "--summary-out",
                    str(both_summary),
                    "--copy-contained-source-rows",
                    "--copy-contained-source-terminal-read-extend",
                    "--copy-contained-source-terminal-read-extend-left",
                    str(reads),
                    "--copy-contained-source-terminal-read-extend-k",
                    "4",
                    "--copy-contained-source-terminal-read-extend-min-anchor",
                    "4",
                    "--copy-contained-source-terminal-read-extend-max-overlap",
                    "8",
                    "--copy-contained-source-terminal-read-extend-min-raw-kmer-count",
                    "1",
                    "--copy-contained-source-terminal-read-extend-max-add-per-side",
                    "10",
                    "--copy-contained-source-terminal-read-extend-direction",
                    "both",
                    "--copy-contained-source-terminal-read-extend-include-revcomp",
                ],
                check=True,
            )
            self.assertEqual(
                [seq for _header, seq in read_fasta(both_out)],
                ["AAACCCGG", "GGAAACCCGGTT"],
            )
            both_summary_row = read_tsv(both_summary)[0]
            self.assertEqual(
                both_summary_row[
                    "selected_contained_source_copy_terminal_read_extend_bases"
                ],
                "4",
            )
            self.assertEqual(
                both_summary_row[
                    "selected_contained_source_copy_terminal_read_extend_prefix_bases"
                ],
                "2",
            )
            self.assertEqual(
                both_summary_row[
                    "selected_contained_source_copy_terminal_read_extend_suffix_bases"
                ],
                "2",
            )
            self.assertEqual(
                both_summary_row[
                    "selected_contained_source_copy_terminal_read_extend_direction"
                ],
                "both",
            )
            self.assertEqual(
                both_summary_row[
                    "selected_contained_source_copy_terminal_read_extend_include_revcomp"
                ],
                "true",
            )

    def test_min_selected_sides_per_record_filters_single_sided_replay(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=a\n"
                "AAACCC\n"
                ">rec2 len=6 path=b\n"
                "GGGTTT\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "extension_sequence\toverlap\n"
                "rt1\t0\tprefix\t1\t3\tsource_rejected\tsupport_rejected\t"
                "GGGAAACCC\ttrue\t1\t1\t1\tGGG\t35\n"
                "rt2\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTT\ttrue\t1\t1\t1\tTTT\t35\n"
                "rt3\t1\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "GGGTTTAAA\ttrue\t1\t1\t1\tAAA\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            applied = root / "applied.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--applied-out",
                    str(applied),
                    "--novelty-status",
                    "local_pass,source_rejected",
                    "--min-selected-sides-per-record",
                    "2",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "GGGAAACCCTTT")
            self.assertEqual(parsed[1][1], "GGGTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["pre_side_filter_selected_rows"], "3")
            self.assertEqual(summary_row["selected_rows"], "2")
            self.assertEqual(summary_row["selection_min_sides_per_record"], "2")
            self.assertEqual(summary_row["selection_side_filtered_rows"], "1")
            self.assertEqual(summary_row["selection_side_filtered_records"], "1")

            selected_rows = read_tsv(selected)
            self.assertEqual([row["candidate_id"] for row in selected_rows], ["rt1", "rt2"])
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["side"], "prefix,suffix")
            self.assertEqual(applied_row["extension_bases"], "6")
            self.assertEqual(applied_row["sequence_after"], "GGGAAACCCTTT")

    def test_min_source_bridge_support_sum_filters_weak_source_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=a\n"
                "AAACCC\n"
                ">rec2 len=6 path=b\n"
                "GGGTTT\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\tsource_bridge_support_sum\t"
                "extension_sequence\toverlap\n"
                "rt1\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTT\ttrue\t1\t1\t1\t4\tTTT\t35\n"
                "rt2\t1\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "GGGTTTAAA\ttrue\t1\t1\t1\t0\tAAA\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            applied = root / "applied.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--applied-out",
                    str(applied),
                    "--min-source-bridge-support-sum",
                    "1",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCTTT")
            self.assertEqual(parsed[1][1], "GGGTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["rejected_source_bridge_support"], "1")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt1")
            self.assertEqual(selected_row["source_bridge_support_sum"], "4")
            applied_row = read_tsv(applied)[0]
            self.assertEqual(applied_row["source_bridge_support_sum"], "4")
            self.assertEqual(applied_row["sequence_after"], "AAACCCTTT")

    def test_source_cov_and_component_novel_kmer_gates_filter_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(">rec1 len=6 path=a\nAAACCC\n")
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_mean_cov\tcomponent_introduced_novel_kmers\t"
                "source_min_bridge_support\textension_sequence\toverlap\n"
                "rt_lowcov\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCGGG\ttrue\t1\t1\t1\t3.2\t3\t0\tGGG\t35\n"
                "rt_highnovel\t0\tsuffix\t1\t4\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTTT\ttrue\t1\t1\t1\t5.5\t9\t0\tTTTT\t36\n"
                "rt_keep\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCAAA\ttrue\t1\t1\t1\t5.7\t4\t1\tAAA\t34\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--min-source-mean-cov",
                    "4.0",
                    "--max-component-introduced-novel-kmers",
                    "5",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCAAA")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["min_source_mean_cov"], "4")
            self.assertEqual(summary_row["max_component_introduced_novel_kmers"], "5")
            self.assertEqual(summary_row["rejected_source_mean_cov"], "1")
            self.assertEqual(summary_row["rejected_component_novel_kmers"], "1")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_keep")
            self.assertEqual(selected_row["source_mean_cov"], "5.7")
            self.assertEqual(selected_row["component_introduced_novel_kmers"], "4")
            self.assertEqual(selected_row["source_min_bridge_support"], "1")

    def test_same_component_shared_context_gates_filter_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(">rec1 len=6 path=a\nAAACCC\n")
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_terminal_same_component_shared_fraction\t"
                "candidate_contains_same_component_records\t"
                "candidate_contained_by_same_component_records\t"
                "extension_sequence\toverlap\n"
                "rt_lowmax\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCGGG\ttrue\t1\t1\t1\t0.25\t0.20\t0\t0\tGGG\t35\n"
                "rt_lowterminal\t0\tsuffix\t1\t4\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTTT\ttrue\t1\t1\t1\t0.80\t0.02\t0\t0\tTTTT\t36\n"
                "rt_keep\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCAAA\ttrue\t1\t1\t1\t0.70\t0.20\t1\t0\tAAA\t34\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--min-candidate-max-same-component-shared-fraction",
                    "0.5",
                    "--min-candidate-terminal-same-component-shared-fraction",
                    "0.1",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCAAA")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(
                summary_row["rejected_candidate_max_same_component_shared"], "1"
            )
            self.assertEqual(
                summary_row["rejected_candidate_terminal_same_component_shared"], "1"
            )
            self.assertEqual(
                summary_row["selected_candidate_max_same_component_shared_rows"], "1"
            )
            self.assertEqual(
                summary_row["selected_candidate_terminal_same_component_shared_rows"], "1"
            )

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_keep")
            self.assertEqual(
                selected_row["candidate_max_same_component_shared_fraction"], "0.70"
            )

    def test_same_component_rescue_keeps_primary_fallback_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=a\nAAACCC\n"
                ">rec2 len=6 path=b\nGGGTTT\n"
                ">rec3 len=6 path=c\nCCCGGG\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_terminal_same_component_shared_fraction\t"
                "component_introduced_novel_kmers\tsource_mean_cov\t"
                "extension_sequence\toverlap\n"
                "rt_primary\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCAAA\ttrue\t1\t1\t1\t0\t0\t3\t5.0\tAAA\t35\n"
                "rt_rescue\t1\tsuffix\t1\t8\tlocal_pass\tsupport_rejected\t"
                "GGGTTTCCCC\ttrue\t1\t1\t1\t0.75\t0.25\t8\t1.0\tCCCCCCCC\t34\n"
                "rt_primary_short\t2\tsuffix\t1\t5\tlocal_pass\tsupport_rejected\t"
                "CCCGGGTTTT\ttrue\t1\t1\t1\t0\t0\t3\t5.0\tTTTTT\t33\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--min-source-mean-cov",
                    "4",
                    "--max-component-introduced-novel-kmers",
                    "5",
                    "--max-trimmed-extension-bases",
                    "5",
                    "--allow-shorter-sequence-added-bases",
                    "--same-component-rescue-min-candidate-max-same-component-shared-fraction",
                    "0.5",
                    "--same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
                    "0.1",
                    "--same-component-rescue-max-component-introduced-novel-kmers",
                    "10",
                    "--same-component-rescue-max-trimmed-extension-bases",
                    "10",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCAAA")
            self.assertEqual(parsed[1][1], "GGGTTTCCCC")
            self.assertEqual(parsed[2][1], "CCCGGG")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "2")
            self.assertEqual(summary_row["selected_rows"], "2")
            self.assertEqual(summary_row["eligible_same_component_rescue_rows"], "1")
            self.assertEqual(summary_row["selected_same_component_rescue_rows"], "1")
            self.assertEqual(
                summary_row["selected_shorter_sequence_added_bases_rows"], "1"
            )
            self.assertEqual(summary_row["selected_trimmed_minus_added_bases_sum"], "4")
            self.assertEqual(summary_row["rejected_sequence_added_bases"], "1")

            selected_rows = {
                row["candidate_id"]: row for row in read_tsv(selected)
            }
            self.assertEqual(selected_rows["rt_primary"]["selection_class"], "primary")
            self.assertEqual(
                selected_rows["rt_rescue"]["selection_class"],
                "same_component_rescue",
            )
            self.assertEqual(
                selected_rows["rt_rescue"]["trimmed_minus_added_bases"], "4"
            )

    def test_same_component_rescue_path_relation_gates_filter_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=6 path=a\nAAACCC\n"
                ">rec2 len=6 path=b\nGGGTTT\n"
                ">rec3 len=6 path=c\nCCCGGG\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_terminal_same_component_shared_fraction\t"
                "candidate_max_same_component_shared_path_relation\t"
                "candidate_terminal_same_component_shared_path_relation\t"
                "component_introduced_novel_kmers\tsource_mean_cov\t"
                "extension_sequence\toverlap\n"
                "rt_bad_max_path\t0\tsuffix\t1\t8\tlocal_pass\tsupport_rejected\t"
                "AAACCCGGGG\ttrue\t1\t1\t1\t0.75\t0.25\t"
                "mate_extends_source_right\tshared_suffix\t8\t1.0\tGGGGGGGG\t34\n"
                "rt_bad_terminal_path\t1\tsuffix\t1\t8\tlocal_pass\tsupport_rejected\t"
                "GGGTTTCCCC\ttrue\t1\t1\t1\t0.75\t0.25\t"
                "shared_suffix\tsource_extends_mate_right\t8\t1.0\tCCCCCCCC\t34\n"
                "rt_keep\t2\tsuffix\t1\t8\tlocal_pass\tsupport_rejected\t"
                "CCCGGGTTTT\ttrue\t1\t1\t1\t0.75\t0.25\t"
                "shared_suffix\tshared_suffix\t8\t1.0\tTTTTTTTT\t34\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--min-source-mean-cov",
                    "4",
                    "--max-component-introduced-novel-kmers",
                    "5",
                    "--max-trimmed-extension-bases",
                    "5",
                    "--allow-shorter-sequence-added-bases",
                    "--same-component-rescue-min-candidate-max-same-component-shared-fraction",
                    "0.5",
                    "--same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
                    "0.1",
                    "--same-component-rescue-max-component-introduced-novel-kmers",
                    "10",
                    "--same-component-rescue-max-trimmed-extension-bases",
                    "10",
                    "--same-component-rescue-require-candidate-max-same-component-shared-path-relation",
                    "shared_suffix,shared_prefix",
                    "--same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
                    "shared_suffix,shared_prefix",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCC")
            self.assertEqual(parsed[1][1], "GGGTTT")
            self.assertEqual(parsed[2][1], "CCCGGGTTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_same_component_rescue_rows"], "1")
            self.assertEqual(
                summary_row[
                    "same_component_rescue_required_candidate_max_same_component_shared_path_relations"
                ],
                "shared_prefix,shared_suffix",
            )
            self.assertEqual(
                summary_row[
                    "same_component_rescue_required_candidate_terminal_same_component_shared_path_relations"
                ],
                "shared_prefix,shared_suffix",
            )
            self.assertEqual(
                summary_row[
                    "rejected_candidate_max_same_component_shared_path_relation"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "rejected_candidate_terminal_same_component_shared_path_relation"
                ],
                "1",
            )

            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_keep")
            self.assertEqual(selected_row["selection_class"], "same_component_rescue")

            rejected_rows = {
                row["candidate_id"]: row for row in read_tsv(rejected)
            }
            self.assertEqual(
                rejected_rows["rt_bad_max_path"]["reject_reason"],
                "candidate_max_same_component_shared_path_relation",
            )
            self.assertEqual(
                rejected_rows["rt_bad_max_path"][
                    "candidate_max_same_component_shared_path_relation"
                ],
                "mate_extends_source_right",
            )
            self.assertEqual(
                rejected_rows["rt_bad_terminal_path"]["reject_reason"],
                "candidate_terminal_same_component_shared_path_relation",
            )

    def test_same_component_path_anchor_appends_no_source_subsequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=8 path=a\nAAAACCCC\n"
                ">rec2 len=8 path=b\nGGGGTTTT\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_terminal_same_component_shared_fraction\t"
                "candidate_max_same_component_shared_path_relation\t"
                "candidate_terminal_same_component_shared_path_relation\t"
                "component_introduced_novel_kmers\tsource_mean_cov\t"
                "extension_sequence\toverlap\n"
                "rt_append\t0\tsuffix\t1\t4\tlocal_pass\tsupport_rejected\t"
                "TTTTGGGG\ttrue\t1\t1\t1\t0.75\t0.25\t"
                "shared_suffix\tshared_suffix\t4\t2.0\tGGGG\t30\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            applied = root / "applied.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--applied-out",
                    str(applied),
                    "--min-source-mean-cov",
                    "4",
                    "--same-component-rescue-min-candidate-max-same-component-shared-fraction",
                    "0.5",
                    "--same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
                    "0.1",
                    "--same-component-rescue-min-source-mean-cov",
                    "1",
                    "--same-component-rescue-max-component-introduced-novel-kmers",
                    "10",
                    "--same-component-rescue-require-candidate-max-same-component-shared-path-relation",
                    "shared_suffix",
                    "--same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
                    "shared_suffix",
                    "--same-component-rescue-append-no-source-subsequence",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual([seq for _header, seq in parsed], ["AAAACCCC", "GGGGTTTT", "TTTTGGGG"])
            self.assertIn("path_anchor_append_rt_append", parsed[2][0])

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["patched_records"], "0")
            self.assertEqual(summary_row["suffix_added_bases"], "0")
            self.assertEqual(summary_row["selected_path_anchor_append_rows"], "1")
            self.assertEqual(summary_row["selected_path_anchor_append_bases"], "8")

            selected_row = read_tsv(selected)[0]
            self.assertEqual(
                selected_row["selection_class"],
                "same_component_path_anchor_append",
            )
            self.assertEqual(selected_row["sequence_mode"], "append_candidate")
            self.assertEqual(
                selected_row["candidate_sequence_relation"], "no_source_subsequence"
            )
            self.assertEqual(read_tsv(applied), [])

    def test_same_component_rescue_novel_kmer_bypass_requires_bridge_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(
                ">rec1 len=8 path=a\nAAAACCCC\n"
                ">rec2 len=8 path=b\nGGGGTTTT\n"
            )
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "candidate_max_same_component_shared_fraction\t"
                "candidate_terminal_same_component_shared_fraction\t"
                "candidate_max_same_component_shared_path_relation\t"
                "candidate_terminal_same_component_shared_path_relation\t"
                "component_introduced_novel_kmers\tsource_mean_cov\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_high_bridge\t0\tsuffix\t1\t4\tlocal_pass\tsupport_rejected\t"
                "TTTTGGGG\ttrue\t1\t1\t1\t0.75\t0.25\t"
                "shared_suffix\tshared_suffix\t21\t2.0\t4\tGGGG\t30\n"
                "rt_low_bridge\t1\tsuffix\t1\t4\tlocal_pass\tsupport_rejected\t"
                "CCCCAAAA\ttrue\t1\t1\t1\t0.75\t0.25\t"
                "shared_suffix\tshared_suffix\t21\t2.0\t2\tAAAA\t30\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--min-source-mean-cov",
                    "4",
                    "--same-component-rescue-min-candidate-max-same-component-shared-fraction",
                    "0.5",
                    "--same-component-rescue-min-candidate-terminal-same-component-shared-fraction",
                    "0.1",
                    "--same-component-rescue-min-source-mean-cov",
                    "1",
                    "--same-component-rescue-max-component-introduced-novel-kmers",
                    "10",
                    "--same-component-rescue-novel-kmer-bypass-min-source-bridge-support-sum",
                    "4",
                    "--same-component-rescue-require-candidate-max-same-component-shared-path-relation",
                    "shared_suffix",
                    "--same-component-rescue-require-candidate-terminal-same-component-shared-path-relation",
                    "shared_suffix",
                    "--same-component-rescue-append-no-source-subsequence",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(
                [seq for _header, seq in parsed],
                ["AAAACCCC", "GGGGTTTT", "TTTTGGGG"],
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_path_anchor_append_rows"], "1")
            self.assertEqual(
                summary_row[
                    "same_component_rescue_novel_kmer_bypass_min_source_bridge_support_sum"
                ],
                "4",
            )
            self.assertEqual(summary_row["rejected_component_novel_kmers"], "1")
            self.assertEqual(read_tsv(selected)[0]["candidate_id"], "rt_high_bridge")
            rejected_rows = {row["candidate_id"]: row for row in read_tsv(rejected)}
            self.assertEqual(
                rejected_rows["rt_low_bridge"]["reject_reason"],
                "component_novel_kmers",
            )

    def test_max_trimmed_extension_bases_filters_long_singletons(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(">rec1 len=6 path=a\nAAACCC\n")
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "extension_sequence\toverlap\n"
                "rt_short\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTT\ttrue\t1\t1\t1\tTTT\t35\n"
                "rt_long\t0\tsuffix\t1\t7\tlocal_pass\tsupport_rejected\t"
                "AAACCCGGGGGGG\ttrue\t1\t1\t1\tGGGGGGG\t36\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--max-trimmed-extension-bases",
                    "4",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(parsed[0][1], "AAACCCTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["eligible_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["max_trimmed_extension_bases"], "4")
            self.assertEqual(summary_row["rejected_extension_bases"], "1")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_short")
            self.assertEqual(selected_row["added_bases"], "3")

    def test_candidate_id_filter_keeps_only_requested_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(">rec1 len=6 path=a\nAAACCC\n")
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "extension_sequence\toverlap\n"
                "rt_keep\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTT\ttrue\t1\t1\t1\tTTT\t35\n"
                "rt_skip\t0\tsuffix\t1\t4\tlocal_pass\tsupport_rejected\t"
                "AAACCCGGGG\ttrue\t1\t1\t1\tGGGG\t36\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--candidate-id",
                    "rt_keep",
                ],
                check=True,
            )

            self.assertEqual(read_fasta(out)[0][1], "AAACCCTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["rejected_candidate_id"], "1")
            self.assertEqual(read_tsv(selected)[0]["candidate_id"], "rt_keep")

    def test_candidate_filter_tsv_matches_stable_fields_not_candidate_id(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(">rec1 len=6 path=a\nAAACCC\n")
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\trecord_path\tcomponent_id\tside\t"
                "compatible_support\ttrimmed_extension_bases\textension_bases\t"
                "novelty_status\tstatus\tcandidate_sequence\t"
                "boundary_container_source\tboundary_container_records\t"
                "boundary_container_exact_records\tboundary_container_same_component_records\t"
                "extension_sequence\toverlap\n"
                "rt_rerun_1\t0\tpath=a\t7\tsuffix\t1\t3\t3\t"
                "local_pass\tsupport_rejected\tAAACCCTTT\ttrue\t1\t1\t1\tTTT\t35\n"
                "rt_rerun_2\t0\tpath=a\t7\tsuffix\t1\t4\t4\t"
                "local_pass\tsupport_rejected\tAAACCCGGGG\ttrue\t1\t1\t1\tGGGG\t36\n"
            )
            candidate_filter = root / "filter.tsv"
            candidate_filter.write_text(
                "candidate_id\trecord_path\tcomponent_id\tside\tstatus\t"
                "compatible_support\ttrimmed_extension_bases\textension_bases\n"
                "rt_old\tpath=a\t7\tsuffix\tsupport_rejected\t1\t3\t3\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--candidate-filter-tsv",
                    str(candidate_filter),
                ],
                check=True,
            )

            self.assertEqual(read_fasta(out)[0][1], "AAACCCTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["rejected_candidate_filter"], "1")
            self.assertEqual(read_tsv(selected)[0]["candidate_id"], "rt_rerun_1")

    def test_allow_primary_shorter_sequence_added_bases_replays_bridge_tail(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "component.fa"
            fasta.write_text(">rec1 len=8 path=a\nAAAACCCC\n")
            records = root / "records.tsv"
            records.write_text(
                "candidate_id\trecord_idx\tside\tcompatible_support\t"
                "trimmed_extension_bases\tnovelty_status\tstatus\t"
                "candidate_sequence\tboundary_container_source\t"
                "boundary_container_records\tboundary_container_exact_records\t"
                "boundary_container_same_component_records\t"
                "source_bridge_support_sum\textension_sequence\toverlap\n"
                "rt_shorter\t0\tsuffix\t1\t10\tlocal_pass\tsupport_rejected\t"
                "AAAACCCCGGGG\ttrue\t1\t1\t1\t5\tGGGGTTTTTT\t35\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"
            rejected = root / "rejected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--min-source-bridge-support-sum",
                    "4",
                ],
                check=True,
            )
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "0")
            self.assertEqual(read_tsv(rejected)[0]["reject_reason"], "sequence_added_bases")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(records),
                    "--component-fasta",
                    str(fasta),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--rejected-out",
                    str(rejected),
                    "--min-source-bridge-support-sum",
                    "4",
                    "--allow-primary-shorter-sequence-added-bases",
                ],
                check=True,
            )

            self.assertEqual(read_fasta(out)[0][1], "AAAACCCCGGGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["allow_primary_shorter_sequence_added_bases"], "true")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["added_bases"], "4")
            selected_row = read_tsv(selected)[0]
            self.assertEqual(selected_row["candidate_id"], "rt_shorter")
            self.assertEqual(selected_row["added_bases"], "4")
            self.assertEqual(selected_row["trimmed_minus_added_bases"], "6")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header:
                    records.append((header, "".join(parts)))
                header = line[1:]
                parts = []
            else:
                parts.append(line)
    if header:
        records.append((header, "".join(parts)))
    return records


if __name__ == "__main__":
    unittest.main()
