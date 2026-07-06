#!/usr/bin/env python3
"""Tests for materialize_terminal_read_overlap_extensions.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("materialize_terminal_read_overlap_extensions.py")


class MaterializeTerminalReadOverlapExtensionsTest(unittest.TestCase):
    def test_materializes_left_read_overlap_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n>other\nACAC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAACCCCGGGG\n+\n############\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCCGGGG\n+\n############\n"
                "@read2/2\nCCCCGGGG\n+\n########\n"
            )

            out = root / "extensions.tsv"
            selected_out = root / "extensions.selected.tsv"
            summary = root / "summary.tsv"
            fasta = root / "extensions.fa"
            replay = root / "replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--selected-out",
                    str(selected_out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["selected"], "true")
            self.assertEqual(row["terminal_side"], "left")
            self.assertEqual(row["overlap_bases"], "4")
            self.assertEqual(row["extension_bases"], "4")
            self.assertEqual(row["component_novel_kmers"], "4")
            self.assertEqual(row["read_support_fraction"], "1")
            self.assertEqual(row["extended_sequence"], "AAAACCCCGGGG")

            selected_rows = read_tsv(selected_out)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["extension_id"], row["extension_id"])
            self.assertEqual(selected_rows[0]["selected"], "true")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["dropped_source_records"], "1")
            self.assertEqual(summary_row["selected_extension_bases"], "4")
            self.assertEqual(summary_row["selected_out"], str(selected_out))
            self.assertEqual(read_fasta(fasta)[0][1], "AAAACCCCGGGG")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["other", "terminal_read_overlap_extension_1"],
            )

    def test_read_overlap_materialization_preserves_source_target_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source transcript=target1\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCCGG\n+\n######\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            fasta = root / "extensions.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--fasta-out",
                    str(fasta),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["source_metadata_terminal_target_records"], "target1")
            header = read_fasta(fasta)[0][0]
            self.assertIn("source=source", header)
            self.assertIn("transcripts=target1", header)

    def test_source_metadata_overlay_seeds_read_derived_target_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source record_id=source_cp\nAAAACCCC\n")
            metadata = root / "metadata.tsv"
            metadata.write_text(
                "record_id\ttranscripts\tterminal_side\tgap_remaining_bases\n"
                "source_cp\ttarget1\tright\t2\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCCGG\n+\n######\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            audit = root / "audit.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--source-metadata-records",
                    f"tiny={metadata}",
                    "--source-records-from-target-metadata",
                    "--min-protein-supported-metadata-source-gap-bases",
                    "1",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--derived-terminal-target-audit-out",
                    str(audit),
                ],
                check=True,
            )

            target_rows = [
                row
                for row in read_tsv(out)
                if row["terminal_target_derived_from_reads"] == "true"
            ]
            self.assertEqual(len(target_rows), 1)
            self.assertEqual(target_rows[0]["source_record"], "source")
            self.assertEqual(target_rows[0]["terminal_target_record"], "target1")
            self.assertEqual(
                target_rows[0]["source_metadata_terminal_target_records"],
                "target1",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["source_metadata_overlay_rows"], "1")
            self.assertEqual(
                summary_row["source_metadata_overlay_matched_records"], "1"
            )
            self.assertEqual(summary_row["source_metadata_overlay_targets"], "target1")
            self.assertEqual(
                summary_row["source_records_from_target_metadata"],
                "true",
            )
            self.assertEqual(summary_row["source_record_filters"], "source")
            self.assertEqual(summary_row["target_metadata_source_records"], "source")
            audit_row = read_tsv(audit)[0]
            self.assertEqual(
                audit_row["source_metadata_terminal_target_records"],
                "target1",
            )
            self.assertEqual(audit_row["source_metadata_terminal_side"], "right")
            self.assertEqual(audit_row["source_metadata_gap_remaining_bases"], "2")

    def test_side_filter_excludes_right_extension(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCCGGGG\n+\n########\n")
            right.write_text("@read1/2\nAAAACCCCGGGG\n+\n############\n")

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(root / "extensions.tsv"),
                    "--summary-out",
                    str(root / "summary.tsv"),
                    "--replay-out",
                    str(root / "replay.fa"),
                ],
                check=True,
            )

            self.assertEqual(read_tsv(root / "extensions.tsv"), [])
            self.assertEqual(read_tsv(root / "summary.tsv")[0]["selected_rows"], "0")

    def test_nested_right_read_overlap_extension_is_opt_in_and_source_filtered(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nAAAACCCCGGGG\n>other\nTTTT\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCCGGGGATAT\n+\n############\n")
            right.write_text("@read1/2\nAAAACCCCGGGG\n+\n############\n")

            default_out = root / "default.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(default_out),
                    "--summary-out",
                    str(root / "default.summary.tsv"),
                ],
                check=True,
            )
            self.assertEqual(read_tsv(default_out), [])

            filtered_out = root / "filtered.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--source-record",
                    "other",
                    "--scan-nested-read-overlaps",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(filtered_out),
                    "--summary-out",
                    str(root / "filtered.summary.tsv"),
                ],
                check=True,
            )
            self.assertEqual(read_tsv(filtered_out), [])

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            replay = root / "accepted.replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--source-record",
                    "source",
                    "--scan-nested-read-overlaps",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected = [
                row for row in read_tsv(accepted_out) if row["selected"] == "true"
            ]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["materialization_ready"], "true")
            self.assertEqual(selected[0]["overlap_bases"], "8")
            self.assertEqual(selected[0]["extension_bases"], "4")
            self.assertEqual(selected[0]["extended_sequence"], "AAAACCCCGGGGATAT")
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(summary_row["source_record_filters"], "source")
            self.assertEqual(summary_row["scan_nested_read_overlaps"], "true")
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["other", "terminal_read_overlap_extension_1"],
            )

    def test_chained_source_filter_extends_selected_descendant_in_later_pass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nAAAACCCCGGGG\n>other\nTTTT\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCCGGGGATAT\n+\n############\n"
                "@read2/1\nATATCGTA\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCCGGGG\n+\n############\n"
                "@read2/2\nGGGGATAT\n+\n########\n"
            )

            unchained_out = root / "unchained.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--source-record",
                    "source",
                    "--scan-nested-read-overlaps",
                    "--overlap-pass-bases",
                    "4",
                    "--overlap-pass-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(unchained_out),
                    "--summary-out",
                    str(root / "unchained.summary.tsv"),
                ],
                check=True,
            )
            self.assertEqual(
                sum(row["selected"] == "true" for row in read_tsv(unchained_out)),
                1,
            )

            chained_out = root / "chained.tsv"
            chained_summary = root / "chained.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--source-record",
                    "source",
                    "--chain-source-record-filters",
                    "--scan-nested-read-overlaps",
                    "--overlap-pass-bases",
                    "4",
                    "--overlap-pass-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(chained_out),
                    "--summary-out",
                    str(chained_summary),
                ],
                check=True,
            )

            selected = [
                row for row in read_tsv(chained_out) if row["selected"] == "true"
            ]
            self.assertEqual(len(selected), 2)
            self.assertEqual(selected[0]["source_record"], "source")
            self.assertEqual(
                selected[1]["source_record"],
                "terminal_read_overlap_extension_1",
            )
            self.assertEqual(selected[1]["pass_index"], "2")
            self.assertEqual(selected[1]["extended_sequence"], "AAAACCCCGGGGATATCGTA")
            summary_row = read_tsv(chained_summary)[0]
            self.assertEqual(summary_row["chain_source_record_filters"], "true")
            self.assertEqual(summary_row["selected_extension_bases"], "8")

    def test_terminal_target_tail_completion_extends_chained_descendant(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nAAAACCCCGGGG\n>other\nTTTT\n")
            target = root / "target.fa"
            target.write_text(">target1\nAAAACCCCGGGGATATCGTATT\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCCGGGGATAT\n+\n############\n"
                "@read2/1\nATATCGTA\n+\n########\n"
                "@read3/1\nGTATT\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCCGGGG\n+\n############\n"
                "@read2/2\nGGGGATAT\n+\n########\n"
                "@read3/2\nAAAACCCC\n+\n########\n"
            )

            chained_out = root / "chained.tsv"
            chained_summary = root / "chained.summary.tsv"
            replay = root / "chained.replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--source-record",
                    "source",
                    "--chain-source-record-filters",
                    "--scan-nested-read-overlaps",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(target),
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--min-terminal-target-tail-chain-mate-source-kmers",
                    "4",
                    "--overlap-pass-bases",
                    "4",
                    "--overlap-pass-bases",
                    "4",
                    "--overlap-pass-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(chained_out),
                    "--summary-out",
                    str(chained_summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected = [
                row for row in read_tsv(chained_out) if row["selected"] == "true"
            ]
            self.assertEqual(len(selected), 3)
            self.assertEqual(
                selected[2]["materialize_reason"],
                "terminal_target_tail_completion",
            )
            self.assertEqual(
                selected[2]["source_record"],
                "terminal_read_overlap_extension_2",
            )
            self.assertEqual(selected[2]["terminal_target_record"], "target1")
            self.assertEqual(selected[2]["terminal_target_tail_bases"], "2")
            self.assertEqual(selected[2]["terminal_target_context_kmers"], "2")
            self.assertEqual(
                selected[2]["terminal_target_context_read_supported_kmers"],
                "2",
            )
            self.assertEqual(selected[2]["extended_sequence"], "AAAACCCCGGGGATATCGTATT")
            summary_row = read_tsv(chained_summary)[0]
            self.assertEqual(summary_row["allow_terminal_target_tail_completion"], "true")
            self.assertEqual(summary_row["terminal_target_tail_candidate_rows"], "3")
            self.assertEqual(summary_row["terminal_target_tail_ready_rows"], "1")
            self.assertEqual(
                summary_row["selected_terminal_target_tail_completion_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["selected_terminal_target_tail_completion_bases"],
                "2",
            )
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["other", "terminal_read_overlap_extension_3"],
            )

    def test_terminal_target_tail_completion_can_require_protein_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nAAAACCCC\n")
            target = root / "target.fa"
            target.write_text(">target1\nAAAACCCCGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCGG\n+\n#####\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")

            rejected_out = root / "rejected.tsv"
            empty_records = root / "empty.tsv"
            empty_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(target),
                    "--require-terminal-target-protein-support",
                    "--terminal-target-protein-records",
                    f"empty={empty_records}",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(root / "rejected.summary.tsv"),
                ],
                check=True,
            )
            rejected_row = read_tsv(rejected_out)[0]
            self.assertEqual(
                rejected_row["materialize_reason"],
                "terminal_target_protein_support",
            )
            self.assertEqual(rejected_row["selected"], "false")

            protein_records = root / "protein.tsv"
            protein_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )
            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(target),
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            accepted_row = [
                row
                for row in read_tsv(accepted_out)
                if row["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(accepted_row["selected"], "true")
            self.assertEqual(
                accepted_row["materialize_reason"],
                "terminal_target_tail_completion",
            )
            self.assertEqual(accepted_row["terminal_target_protein_supported"], "true")
            self.assertEqual(accepted_row["terminal_target_protein_records"], "1")
            self.assertEqual(
                accepted_row["terminal_target_protein_full_status_records"],
                "1",
            )
            self.assertEqual(
                accepted_row["terminal_target_protein_strong_unique_records"],
                "1",
            )
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(
                summary_row["terminal_target_protein_supported_targets"],
                "1",
            )
            self.assertEqual(
                summary_row["terminal_target_tail_protein_supported_rows"],
                "1",
            )
            self.assertEqual(summary_row["selected_rows"], "1")

            source_mismatch_records = root / "source_mismatch.tsv"
            source_mismatch_records.write_text(
                "query_id\thits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "other_source\t1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )
            source_mismatch_out = root / "source_mismatch.out.tsv"
            source_mismatch_summary = root / "source_mismatch.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(target),
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--terminal-target-protein-records",
                    f"mismatch={source_mismatch_records}",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(source_mismatch_out),
                    "--summary-out",
                    str(source_mismatch_summary),
                ],
                check=True,
            )
            source_mismatch_row = [
                row
                for row in read_tsv(source_mismatch_out)
                if row["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(
                source_mismatch_row["materialize_reason"],
                "terminal_target_protein_support",
            )
            self.assertEqual(
                source_mismatch_row["terminal_target_protein_source_matched"],
                "false",
            )
            self.assertEqual(source_mismatch_row["selected"], "false")
            source_mismatch_summary_row = read_tsv(source_mismatch_summary)[0]
            self.assertEqual(
                source_mismatch_summary_row[
                    "require_terminal_target_protein_source_match"
                ],
                "true",
            )
            self.assertEqual(
                source_mismatch_summary_row[
                    "terminal_target_tail_protein_source_matched_rows"
                ],
                "0",
            )
            self.assertEqual(source_mismatch_summary_row["selected_rows"], "0")

            source_match_records = root / "source_match.tsv"
            source_match_records.write_text(
                "query_id\thits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "source\t1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )
            source_match_out = root / "source_match.out.tsv"
            source_match_summary = root / "source_match.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(target),
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--terminal-target-protein-records",
                    f"match={source_match_records}",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(source_match_out),
                    "--summary-out",
                    str(source_match_summary),
                ],
                check=True,
            )
            source_match_row = [
                row
                for row in read_tsv(source_match_out)
                if row["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(
                source_match_row["materialize_reason"],
                "terminal_target_tail_completion",
            )
            self.assertEqual(
                source_match_row["terminal_target_protein_source_matched"],
                "true",
            )
            self.assertEqual(source_match_row["selected"], "true")

    def test_can_derive_terminal_target_tail_from_read_kmers(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCGG\n+\n#####\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")
            protein_records = root / "protein.tsv"
            protein_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )

            out = root / "derived.tsv"
            summary = root / "derived.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["selected"], "true")
            self.assertEqual(row["materialize_reason"], "terminal_target_tail_completion")
            self.assertEqual(row["terminal_target_record"], "target1")
            self.assertEqual(row["terminal_target_tail_bases"], "2")
            self.assertEqual(row["terminal_target_derived_from_reads"], "true")
            self.assertEqual(row["terminal_target_derived_tail_bases"], "2")
            self.assertEqual(row["terminal_target_derived_min_kmer_count"], "1")
            self.assertEqual(row["extended_sequence"], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["derive_terminal_targets_from_read_kmers"],
                "true",
            )
            self.assertEqual(summary_row["derived_terminal_target_tail_rows"], "1")
            self.assertEqual(
                summary_row["selected_derived_terminal_target_tail_rows"],
                "1",
            )
            self.assertEqual(summary_row["selected_rows"], "1")

    def test_read_derived_terminal_target_tail_can_cap_unanchored_tails(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source transcript=target1\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCGTA\n+\n######\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")

            out = root / "capped.tsv"
            summary = root / "capped.summary.tsv"
            audit = root / "capped.audit.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--max-unanchored-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "3",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--derived-terminal-target-audit-out",
                    str(audit),
                ],
                check=True,
            )

            row = [
                candidate
                for candidate in read_tsv(out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(row["terminal_target_record"], "target1")
            self.assertEqual(row["terminal_target_tail_bases"], "3")
            self.assertEqual(row["terminal_target_derived_from_reads"], "true")
            self.assertEqual(
                row["materialize_reason"],
                "unanchored_terminal_target_tail_too_long",
            )
            self.assertEqual(row["selected"], "false")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["max_unanchored_terminal_target_tail_bases"],
                "2",
            )
            self.assertEqual(summary_row["derived_terminal_target_tail_rows"], "1")
            self.assertEqual(
                summary_row["selected_derived_terminal_target_tail_rows"],
                "0",
            )
            self.assertEqual(summary_row["selected_rows"], "0")
            audit_row = read_tsv(audit)[0]
            self.assertEqual(audit_row["target_emitted"], "true")
            self.assertEqual(audit_row["tail_stop_reason"], "no_next_kmer")

            accepted_out = root / "linear_cap.tsv"
            accepted_summary = root / "linear_cap.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--max-unanchored-terminal-target-tail-bases",
                    "2",
                    "--max-linear-unanchored-terminal-target-tail-bases",
                    "3",
                    "--min-linear-unanchored-terminal-target-tail-kmer-count",
                    "1",
                    "--min-derived-terminal-target-tail-bases",
                    "3",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            accepted_row = [
                candidate
                for candidate in read_tsv(accepted_out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(
                accepted_row["materialize_reason"],
                "terminal_target_tail_completion",
            )
            self.assertEqual(accepted_row["selected"], "true")
            accepted_summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(
                accepted_summary_row[
                    "max_linear_unanchored_terminal_target_tail_bases"
                ],
                "3",
            )
            self.assertEqual(
                accepted_summary_row[
                    "min_linear_unanchored_terminal_target_tail_kmer_count"
                ],
                "1",
            )
            self.assertEqual(
                accepted_summary_row["linear_unanchored_terminal_target_tail_rows"],
                "1",
            )
            self.assertEqual(
                accepted_summary_row[
                    "selected_linear_unanchored_terminal_target_tail_rows"
                ],
                "1",
            )
            self.assertEqual(
                accepted_summary_row[
                    "rejected_linear_unanchored_terminal_target_tail_low_count_rows"
                ],
                "0",
            )
            self.assertEqual(accepted_summary_row["selected_rows"], "1")

            floor_out = root / "linear_cap_floor.tsv"
            floor_summary = root / "linear_cap_floor.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--max-unanchored-terminal-target-tail-bases",
                    "2",
                    "--max-linear-unanchored-terminal-target-tail-bases",
                    "3",
                    "--min-linear-unanchored-terminal-target-tail-kmer-count",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "3",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(floor_out),
                    "--summary-out",
                    str(floor_summary),
                ],
                check=True,
            )

            floor_row = [
                candidate
                for candidate in read_tsv(floor_out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(
                floor_row["materialize_reason"],
                "unanchored_terminal_target_tail_too_long",
            )
            self.assertEqual(floor_row["selected"], "false")
            floor_summary_row = read_tsv(floor_summary)[0]
            self.assertEqual(
                floor_summary_row[
                    "min_linear_unanchored_terminal_target_tail_kmer_count"
                ],
                "2",
            )
            self.assertEqual(
                floor_summary_row["linear_unanchored_terminal_target_tail_rows"],
                "1",
            )
            self.assertEqual(
                floor_summary_row[
                    "selected_linear_unanchored_terminal_target_tail_rows"
                ],
                "0",
            )
            self.assertEqual(
                floor_summary_row[
                    "rejected_linear_unanchored_terminal_target_tail_low_count_rows"
                ],
                "1",
            )
            self.assertEqual(floor_summary_row["selected_rows"], "0")

            protein_records = root / "linear_cap_floor.protein.tsv"
            protein_records.write_text(
                "query_id\thits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "source\t1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )
            protein_floor_out = root / "linear_cap_floor_protein.tsv"
            protein_floor_summary = root / "linear_cap_floor_protein.summary.tsv"
            protein_floor_worklist = root / "linear_cap_floor_protein.worklist.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--max-unanchored-terminal-target-tail-bases",
                    "2",
                    "--max-linear-unanchored-terminal-target-tail-bases",
                    "3",
                    "--min-linear-unanchored-terminal-target-tail-kmer-count",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "3",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(protein_floor_out),
                    "--summary-out",
                    str(protein_floor_summary),
                    "--protein-source-matched-linear-tail-worklist-out",
                    str(protein_floor_worklist),
                ],
                check=True,
            )
            protein_floor_row = [
                candidate
                for candidate in read_tsv(protein_floor_out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(
                protein_floor_row["terminal_target_protein_source_matched"],
                "true",
            )
            self.assertEqual(
                protein_floor_row["materialize_reason"],
                "unanchored_terminal_target_tail_too_long",
            )
            protein_floor_summary_row = read_tsv(protein_floor_summary)[0]
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_unanchored_terminal_target_tail_rows"
                ],
                "1",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "rejected_protein_source_matched_linear_unanchored_terminal_target_tail_rows"
                ],
                "1",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "rejected_protein_source_matched_linear_unanchored_terminal_target_tail_low_count_rows"
                ],
                "1",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_unanchored_terminal_target_tail_sources"
                ],
                "source",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_unanchored_terminal_target_tail_targets"
                ],
                "target1",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_tail_worklist_out"
                ],
                str(protein_floor_worklist),
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_tail_worklist_rows"
                ],
                "1",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_tail_worklist_raw_rows"
                ],
                "1",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_tail_relaxation_ready_rows"
                ],
                "0",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_tail_blocked_rows"
                ],
                "1",
            )
            self.assertEqual(
                protein_floor_summary_row[
                    "protein_source_matched_linear_tail_blocker_classes"
                ],
                "novel_kmer_pair_support_below_relaxed_floor",
            )
            worklist_row = read_tsv(protein_floor_worklist)[0]
            self.assertEqual(
                worklist_row["worklist_reason"],
                "linear_tail_low_count_floor",
            )
            self.assertEqual(
                worklist_row["worklist_candidate_id"],
                "protein_linear_tail_candidate_1",
            )
            self.assertEqual(worklist_row["worklist_occurrences"], "1")
            self.assertEqual(worklist_row["worklist_pass_indices"], "1")
            self.assertEqual(worklist_row["worklist_pass_min_overlap_bases"], "8")
            self.assertEqual(worklist_row["source_record"], "source")
            self.assertEqual(worklist_row["terminal_target_record"], "target1")
            self.assertEqual(worklist_row["terminal_target_tail_bases"], "3")
            self.assertEqual(
                worklist_row["terminal_target_derived_min_kmer_count"],
                "1",
            )
            self.assertEqual(
                worklist_row[
                    "min_linear_unanchored_terminal_target_tail_kmer_count"
                ],
                "2",
            )
            self.assertEqual(worklist_row["min_component_novel_pair_support"], "1")
            self.assertEqual(
                worklist_row[
                    "min_protein_source_matched_linear_tail_novel_pair_support"
                ],
                "2",
            )
            self.assertEqual(
                worklist_row["protein_linear_tail_current_floor_blockers"],
                "tail_kmer_count_below_current_floor;"
                "novel_kmer_pair_support_below_relaxed_floor",
            )
            self.assertEqual(
                worklist_row["protein_linear_tail_relaxed_floor_blockers"],
                "novel_kmer_pair_support_below_relaxed_floor",
            )
            self.assertEqual(
                worklist_row["protein_linear_tail_relaxation_ready"],
                "false",
            )
            self.assertEqual(
                worklist_row["protein_linear_tail_review_status"],
                "blocked",
            )

            duplicate_worklist = root / "linear_cap_floor_protein.dedup.worklist.tsv"
            duplicate_summary = root / "linear_cap_floor_protein.dedup.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--max-unanchored-terminal-target-tail-bases",
                    "2",
                    "--max-linear-unanchored-terminal-target-tail-bases",
                    "3",
                    "--min-linear-unanchored-terminal-target-tail-kmer-count",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "3",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--overlap-pass-bases",
                    "8",
                    "--overlap-pass-bases",
                    "7",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(root / "linear_cap_floor_protein.dedup.tsv"),
                    "--summary-out",
                    str(duplicate_summary),
                    "--protein-source-matched-linear-tail-worklist-out",
                    str(duplicate_worklist),
                ],
                check=True,
            )
            duplicate_summary_row = read_tsv(duplicate_summary)[0]
            self.assertEqual(
                duplicate_summary_row[
                    "protein_source_matched_linear_tail_worklist_raw_rows"
                ],
                "2",
            )
            self.assertEqual(
                duplicate_summary_row[
                    "protein_source_matched_linear_tail_worklist_rows"
                ],
                "1",
            )
            duplicate_worklist_row = read_tsv(duplicate_worklist)[0]
            self.assertEqual(duplicate_worklist_row["worklist_occurrences"], "2")
            self.assertEqual(duplicate_worklist_row["worklist_pass_indices"], "1;2")
            self.assertEqual(
                duplicate_worklist_row["worklist_pass_min_overlap_bases"],
                "7;8",
            )

            relaxed_left = root / "linear_cap_floor_protein.relaxed.left.fq"
            relaxed_right = root / "linear_cap_floor_protein.relaxed.right.fq"
            relaxed_left.write_text(
                "@read1/1\nCCCGTA\n+\n######\n"
                "@read2/1\nCCGTA\n+\n#####\n"
            )
            relaxed_right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
                "@read2/2\nAAAACCCC\n+\n########\n"
            )
            relaxed_out = root / "linear_cap_floor_protein.relaxed.tsv"
            relaxed_summary = root / "linear_cap_floor_protein.relaxed.summary.tsv"
            relaxed_worklist = root / "linear_cap_floor_protein.relaxed.worklist.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(relaxed_left),
                    "--right",
                    str(relaxed_right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--max-unanchored-terminal-target-tail-bases",
                    "2",
                    "--max-linear-unanchored-terminal-target-tail-bases",
                    "3",
                    "--min-linear-unanchored-terminal-target-tail-kmer-count",
                    "2",
                    "--allow-protein-source-matched-linear-tail-relaxed-floor",
                    "--min-protein-source-matched-linear-tail-novel-pair-support",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "3",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--terminal-target-tail-component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "3",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(relaxed_out),
                    "--summary-out",
                    str(relaxed_summary),
                    "--protein-source-matched-linear-tail-worklist-out",
                    str(relaxed_worklist),
                ],
                check=True,
            )
            relaxed_row = [
                candidate
                for candidate in read_tsv(relaxed_out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(relaxed_row["selected"], "true")
            self.assertEqual(
                relaxed_row["materialize_reason"],
                "protein_source_matched_linear_tail_relaxed_floor",
            )
            self.assertEqual(
                relaxed_row["terminal_target_derived_min_kmer_count"],
                "1",
            )
            self.assertEqual(relaxed_row["min_component_novel_pair_support"], "2")
            relaxed_summary_row = read_tsv(relaxed_summary)[0]
            self.assertEqual(
                relaxed_summary_row[
                    "allow_protein_source_matched_linear_tail_relaxed_floor"
                ],
                "true",
            )
            self.assertEqual(
                relaxed_summary_row[
                    "selected_protein_source_matched_linear_tail_relaxed_rows"
                ],
                "1",
            )
            self.assertEqual(
                relaxed_summary_row[
                    "selected_protein_source_matched_linear_tail_relaxed_bases"
                ],
                "3",
            )
            self.assertEqual(
                relaxed_summary_row[
                    "selected_linear_unanchored_terminal_target_tail_rows"
                ],
                "0",
            )
            self.assertEqual(
                relaxed_summary_row[
                    "protein_source_matched_linear_tail_worklist_rows"
                ],
                "0",
            )

    def test_cap_stopped_read_derived_terminal_target_tail_is_opt_in(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source transcript=target1\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCGTA\n+\n######\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")

            blocked_out = root / "cap_stopped_blocked.tsv"
            blocked_summary = root / "cap_stopped_blocked.summary.tsv"
            blocked_audit = root / "cap_stopped_blocked.audit.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--max-unanchored-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(blocked_out),
                    "--summary-out",
                    str(blocked_summary),
                    "--derived-terminal-target-audit-out",
                    str(blocked_audit),
                ],
                check=True,
            )

            blocked_row = [
                candidate
                for candidate in read_tsv(blocked_out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(blocked_row["terminal_target_tail_bases"], "2")
            self.assertEqual(
                blocked_row["terminal_target_derived_stop_reason"],
                "max_tail_bases",
            )
            self.assertEqual(
                blocked_row["materialize_reason"],
                "unanchored_terminal_target_tail_too_long",
            )
            self.assertEqual(blocked_row["selected"], "false")
            blocked_summary_row = read_tsv(blocked_summary)[0]
            self.assertEqual(
                blocked_summary_row[
                    "max_cap_stopped_unanchored_terminal_target_tail_bases"
                ],
                "0",
            )
            self.assertEqual(blocked_summary_row["selected_rows"], "0")
            blocked_audit_row = read_tsv(blocked_audit)[0]
            self.assertEqual(blocked_audit_row["target_emitted"], "true")
            self.assertEqual(blocked_audit_row["tail_stop_reason"], "max_tail_bases")

            accepted_out = root / "cap_stopped_accepted.tsv"
            accepted_summary = root / "cap_stopped_accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--max-unanchored-terminal-target-tail-bases",
                    "1",
                    "--max-cap-stopped-unanchored-terminal-target-tail-bases",
                    "2",
                    "--min-cap-stopped-unanchored-terminal-target-tail-kmer-count",
                    "1",
                    "--min-cap-stopped-unanchored-terminal-target-context-kmers",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            accepted_row = [
                candidate
                for candidate in read_tsv(accepted_out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(
                accepted_row["materialize_reason"],
                "terminal_target_tail_completion",
            )
            self.assertEqual(accepted_row["selected"], "true")
            accepted_summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(
                accepted_summary_row[
                    "max_cap_stopped_unanchored_terminal_target_tail_bases"
                ],
                "2",
            )
            self.assertEqual(
                accepted_summary_row[
                    "min_cap_stopped_unanchored_terminal_target_tail_kmer_count"
                ],
                "1",
            )
            self.assertEqual(
                accepted_summary_row[
                    "min_cap_stopped_unanchored_terminal_target_context_kmers"
                ],
                "2",
            )
            self.assertEqual(
                accepted_summary_row[
                    "selected_cap_stopped_unanchored_terminal_target_tail_rows"
                ],
                "1",
            )
            self.assertEqual(
                accepted_summary_row[
                    "selected_cap_stopped_unanchored_terminal_target_tail_bases"
                ],
                "2",
            )
            self.assertEqual(accepted_summary_row["selected_rows"], "1")

            context_floor_out = root / "cap_stopped_context_floor.tsv"
            context_floor_summary = root / "cap_stopped_context_floor.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--max-unanchored-terminal-target-tail-bases",
                    "1",
                    "--max-cap-stopped-unanchored-terminal-target-tail-bases",
                    "2",
                    "--min-cap-stopped-unanchored-terminal-target-tail-kmer-count",
                    "1",
                    "--min-cap-stopped-unanchored-terminal-target-context-kmers",
                    "3",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "0",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "0",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(context_floor_out),
                    "--summary-out",
                    str(context_floor_summary),
                ],
                check=True,
            )

            context_floor_row = [
                candidate
                for candidate in read_tsv(context_floor_out)
                if candidate["status"] == "terminal_target_tail_completion_candidate"
            ][0]
            self.assertEqual(context_floor_row["terminal_target_context_kmers"], "2")
            self.assertEqual(
                context_floor_row["materialize_reason"],
                "unanchored_terminal_target_tail_too_long",
            )
            context_floor_summary_row = read_tsv(context_floor_summary)[0]
            self.assertEqual(
                context_floor_summary_row[
                    "min_cap_stopped_unanchored_terminal_target_context_kmers"
                ],
                "3",
            )
            self.assertEqual(context_floor_summary_row["selected_rows"], "0")

    def test_existing_extension_cap_stopped_tail_cap_is_source_scoped(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nCCCGTA\n+\n######\n")
            right.write_text("@read1/2\nAAAACCCC\n+\n########\n")

            def run(component_text: str, stem: str) -> tuple[dict[str, str], dict[str, str]]:
                component = root / f"{stem}.fa"
                component.write_text(component_text)
                out = root / f"{stem}.tsv"
                summary = root / f"{stem}.summary.tsv"
                subprocess.run(
                    [
                        sys.executable,
                        str(SCRIPT),
                        "--component-fasta",
                        str(component),
                        "--left",
                        str(left),
                        "--right",
                        str(right),
                        "--side",
                        "right",
                        "--allow-terminal-target-tail-completion",
                        "--derive-terminal-targets-from-read-kmers",
                        "--derived-terminal-target-record",
                        "target1",
                        "--max-terminal-target-tail-bases",
                        "2",
                        "--max-unanchored-terminal-target-tail-bases",
                        "1",
                        "--max-existing-extension-cap-stopped-unanchored-terminal-target-tail-bases",
                        "2",
                        "--min-cap-stopped-unanchored-terminal-target-tail-kmer-count",
                        "1",
                        "--min-cap-stopped-unanchored-terminal-target-context-kmers",
                        "2",
                        "--min-derived-terminal-target-tail-bases",
                        "2",
                        "--min-derived-terminal-target-tail-kmer-count",
                        "1",
                        "--min-terminal-target-tail-read-support-fraction",
                        "1",
                        "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                        "0",
                        "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                        "0",
                        "--component-novel-pair-support-threshold",
                        "1",
                        "--min-overlap-bases",
                        "8",
                        "--component-kmer-k",
                        "4",
                        "--read-kmer-support-k",
                        "4",
                        "--out",
                        str(out),
                        "--summary-out",
                        str(summary),
                    ],
                    check=True,
                )
                row = [
                    candidate
                    for candidate in read_tsv(out)
                    if candidate["status"] == "terminal_target_tail_completion_candidate"
                ][0]
                return row, read_tsv(summary)[0]

            ordinary_row, ordinary_summary = run(
                ">source transcript=target1\nAAAACCCC\n",
                "ordinary_source",
            )
            self.assertEqual(
                ordinary_row["materialize_reason"],
                "unanchored_terminal_target_tail_too_long",
            )
            self.assertEqual(
                ordinary_row["source_existing_terminal_read_overlap_extension"],
                "false",
            )
            self.assertEqual(ordinary_summary["selected_rows"], "0")
            self.assertEqual(
                ordinary_summary["selected_existing_terminal_extension_source_rows"],
                "0",
            )

            existing_row, existing_summary = run(
                ">terminal_read_overlap_extension_1 transcript=target1\nAAAACCCC\n",
                "existing_source",
            )
            self.assertEqual(
                existing_row["materialize_reason"],
                "terminal_target_tail_completion",
            )
            self.assertEqual(
                existing_row["source_existing_terminal_read_overlap_extension"],
                "true",
            )
            self.assertEqual(
                existing_summary[
                    "max_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases"
                ],
                "2",
            )
            self.assertEqual(
                existing_summary[
                    "selected_existing_extension_cap_stopped_unanchored_terminal_target_tail_rows"
                ],
                "1",
            )
            self.assertEqual(
                existing_summary[
                    "selected_existing_extension_cap_stopped_unanchored_terminal_target_tail_bases"
                ],
                "2",
            )
            self.assertEqual(existing_summary["selected_rows"], "1")
            self.assertEqual(
                existing_summary["selected_existing_terminal_extension_source_rows"],
                "1",
            )
            self.assertEqual(
                existing_summary["selected_existing_terminal_extension_source_bases"],
                "2",
            )
            self.assertEqual(
                existing_summary[
                    "selected_existing_terminal_extension_source_read_overlap_rows"
                ],
                "0",
            )
            self.assertEqual(
                existing_summary[
                    "selected_existing_terminal_extension_source_target_tail_rows"
                ],
                "1",
            )
            self.assertEqual(
                existing_summary[
                    "max_selected_existing_terminal_extension_source_pass_index"
                ],
                "1",
            )

    def test_can_infer_read_derived_terminal_target_record_from_source_metadata(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">source transcript=target1\nAAAACCCC\n"
                ">unsupported transcript=target2\nTTTTAAAA\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCGG\n+\n#####\n"
                "@read2/1\nAAACT\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
                "@read2/2\nTTTTAAAA\n+\n########\n"
            )
            protein_records = root / "protein.tsv"
            protein_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )

            out = root / "metadata.tsv"
            summary = root / "metadata.summary.tsv"
            audit = root / "metadata.audit.tsv"
            audit_summary = root / "metadata.audit.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--derived-terminal-target-audit-out",
                    str(audit),
                    "--derived-terminal-target-audit-summary-out",
                    str(audit_summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            derived_rows = [
                row
                for row in rows
                if row["terminal_target_derived_from_reads"] == "true"
            ]
            self.assertEqual(len(derived_rows), 1)
            row = derived_rows[0]
            self.assertEqual(row["source_record"], "source")
            self.assertEqual(row["terminal_target_record"], "target1")
            self.assertEqual(row["selected"], "true")
            self.assertEqual(row["terminal_target_derived_from_reads"], "true")
            self.assertEqual(row["extended_sequence"], "AAAACCCCGG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["derived_terminal_target_record"], "")
            self.assertEqual(
                summary_row["derived_terminal_target_record_mode"],
                "source_metadata",
            )
            self.assertEqual(summary_row["source_record_filters"], "source")
            self.assertEqual(
                summary_row["source_records_from_protein_supported_metadata"],
                "true",
            )
            self.assertEqual(
                summary_row["protein_supported_metadata_source_records"],
                "source",
            )
            self.assertEqual(summary_row["derived_terminal_target_records"], "target1")
            self.assertEqual(summary_row["derived_terminal_target_sources"], "source")
            self.assertEqual(summary_row["derived_terminal_target_audit_rows"], "1")
            self.assertEqual(
                summary_row["derived_terminal_target_audit_emitted_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["derived_terminal_target_audit_summary_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["derived_terminal_target_audit_summary_selected_sources"],
                "1",
            )
            self.assertEqual(summary_row["derived_terminal_target_tail_rows"], "1")
            self.assertEqual(summary_row["selected_rows"], "1")
            audit_row = read_tsv(audit)[0]
            self.assertEqual(audit_row["source_record"], "source")
            self.assertEqual(audit_row["target_record"], "target1")
            self.assertEqual(audit_row["target_emitted"], "true")
            self.assertEqual(audit_row["reject_reason"], "emitted")
            audit_summary_row = read_tsv(audit_summary)[0]
            self.assertEqual(audit_summary_row["source_record"], "source")
            self.assertEqual(audit_summary_row["target_records"], "target1")
            self.assertEqual(audit_summary_row["emitted_rows"], "1")
            self.assertEqual(audit_summary_row["rejected_rows"], "0")
            self.assertEqual(audit_summary_row["selected_target_tail_rows"], "1")

    def test_protein_supported_metadata_source_seed_can_require_source_match(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">source transcript=target1\nAAAACCCC\n"
                ">other transcript=target1\nTTTTAAAA\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCGG\n+\n#####\n"
                "@read2/1\nAAACT\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
                "@read2/2\nTTTTAAAA\n+\n########\n"
            )
            protein_records = root / "protein.tsv"
            protein_records.write_text(
                "query_id\thits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "source\t1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )

            out = root / "metadata.tsv"
            summary = root / "metadata.summary.tsv"
            source_audit = root / "metadata.source_audit.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-source-match",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--protein-supported-metadata-source-audit-out",
                    str(source_audit),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["source_record_filters"], "source")
            self.assertEqual(
                summary_row["protein_supported_metadata_source_records"],
                "source",
            )
            self.assertEqual(
                summary_row["protein_supported_metadata_source_audit_rows"],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "protein_supported_metadata_source_audit_source_matched_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "protein_supported_metadata_source_audit_source_mismatch_rows"
                ],
                "1",
            )

            audit_rows = {row["source_record"]: row for row in read_tsv(source_audit)}
            self.assertEqual(
                audit_rows["source"]["protein_target_supported_records"],
                "target1",
            )
            self.assertEqual(
                audit_rows["source"]["protein_source_matched_target_records"],
                "target1",
            )
            self.assertEqual(
                audit_rows["source"]["protein_supported_target_records"],
                "target1",
            )
            self.assertEqual(audit_rows["source"]["seed_selected"], "true")
            self.assertEqual(audit_rows["source"]["reject_reason"], "selected")
            self.assertEqual(
                audit_rows["other"]["protein_target_supported_records"],
                "target1",
            )
            self.assertEqual(
                audit_rows["other"]["protein_source_matched_target_records"],
                "",
            )
            self.assertEqual(
                audit_rows["other"]["protein_supported_target_records"],
                "",
            )
            self.assertEqual(audit_rows["other"]["protein_source_mismatch"], "true")
            self.assertEqual(
                audit_rows["other"]["reject_reason"],
                "protein_source_mismatch",
            )

    def test_protein_supported_metadata_source_seed_can_require_terminal_gap(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">gapped transcript=target1 terminal_side=right gap_remaining_bases=2\n"
                "AAAACCCC\n"
                ">closed transcript=target1 terminal_side=left gap_remaining_bases=0\n"
                "TTTTAAAA\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCGG\n+\n#####\n"
                "@read2/1\nAAACT\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nGGGGCCCC\n+\n########\n"
                "@read2/2\nTTTTAAAA\n+\n########\n"
            )
            protein_records = root / "protein.tsv"
            protein_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )

            out = root / "gap.tsv"
            summary = root / "gap.summary.tsv"
            source_audit = root / "gap.source_audit.tsv"
            audit = root / "gap.audit.tsv"
            audit_summary = root / "gap.audit.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--min-protein-supported-metadata-source-gap-bases",
                    "1",
                    "--audit-rejected-protein-supported-metadata-sources",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--protein-supported-metadata-source-audit-out",
                    str(source_audit),
                    "--derived-terminal-target-audit-out",
                    str(audit),
                    "--derived-terminal-target-audit-summary-out",
                    str(audit_summary),
                ],
                check=True,
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["source_record_filters"], "gapped")
            self.assertEqual(
                summary_row["min_protein_supported_metadata_source_gap_bases"],
                "1",
            )
            self.assertEqual(
                summary_row["protein_supported_metadata_source_records"],
                "gapped",
            )
            self.assertEqual(
                summary_row["protein_supported_metadata_source_audit_rows"],
                "2",
            )
            self.assertEqual(
                summary_row["protein_supported_metadata_source_audit_selected_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["protein_supported_metadata_source_audit_rejected_rows"],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "protein_supported_metadata_source_audit_gap_filter_failed_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "protein_supported_metadata_source_audit_side_filter_failed_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row["audit_rejected_protein_supported_metadata_sources"],
                "true",
            )
            self.assertEqual(
                summary_row["derived_terminal_target_audit_probe_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["derived_terminal_target_audit_probe_source_records"],
                "closed",
            )
            source_audit_rows = {
                row["source_record"]: row for row in read_tsv(source_audit)
            }
            self.assertEqual(source_audit_rows["gapped"]["seed_selected"], "true")
            self.assertEqual(source_audit_rows["gapped"]["reject_reason"], "selected")
            self.assertEqual(
                source_audit_rows["gapped"]["protein_supported_target_records"],
                "target1",
            )
            self.assertEqual(source_audit_rows["closed"]["seed_selected"], "false")
            self.assertEqual(
                source_audit_rows["closed"]["reject_reason"],
                "gap_below_min",
            )
            self.assertEqual(
                source_audit_rows["closed"]["gap_filter_passed"],
                "false",
            )
            self.assertEqual(
                source_audit_rows["closed"]["side_filter_passed"],
                "false",
            )
            audit_rows = {row["source_record"]: row for row in read_tsv(audit)}
            self.assertEqual(
                audit_rows["gapped"]["source_record_filter_selected"],
                "true",
            )
            self.assertEqual(
                audit_rows["gapped"]["source_metadata_seed_probe"],
                "false",
            )
            self.assertEqual(
                audit_rows["gapped"]["source_metadata_terminal_side"],
                "right",
            )
            self.assertEqual(
                audit_rows["gapped"]["source_metadata_gap_remaining_bases"],
                "2",
            )
            self.assertEqual(
                audit_rows["closed"]["source_record_filter_selected"],
                "false",
            )
            self.assertEqual(audit_rows["closed"]["source_metadata_seed_probe"], "true")
            self.assertEqual(
                audit_rows["closed"]["source_metadata_seed_reject_reason"],
                "gap_below_min",
            )
            audit_summary_rows = {
                row["source_record"]: row for row in read_tsv(audit_summary)
            }
            audit_summary_row = audit_summary_rows["gapped"]
            self.assertEqual(audit_summary_row["source_record"], "gapped")
            self.assertEqual(
                audit_summary_row["source_metadata_gap_remaining_bases"],
                "2",
            )

            promoted_out = root / "promoted.tsv"
            promoted_summary = root / "promoted.summary.tsv"
            promoted_source_audit = root / "promoted.source_audit.tsv"
            promoted_audit = root / "promoted.audit.tsv"
            promoted_selection_summary = root / "promoted.selection_summary.tsv"
            promoted_gate_diagnostic = root / "promoted.gate_diagnostic.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--min-protein-supported-metadata-source-gap-bases",
                    "1",
                    "--audit-rejected-protein-supported-metadata-sources",
                    "--source-records-from-rejected-protein-supported-metadata-probes",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "2",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(promoted_out),
                    "--summary-out",
                    str(promoted_summary),
                    "--protein-supported-metadata-source-audit-out",
                    str(promoted_source_audit),
                    "--derived-terminal-target-audit-out",
                    str(promoted_audit),
                    "--promoted-probe-source-selection-summary-out",
                    str(promoted_selection_summary),
                    "--promoted-probe-source-gate-diagnostic-out",
                    str(promoted_gate_diagnostic),
                ],
                check=True,
            )
            promoted_summary_row = read_tsv(promoted_summary)[0]
            self.assertEqual(
                promoted_summary_row["source_record_filters"],
                "closed;gapped",
            )
            self.assertEqual(
                promoted_summary_row[
                    "source_records_from_rejected_protein_supported_metadata_probes"
                ],
                "true",
            )
            self.assertEqual(
                promoted_summary_row[
                    "rejected_protein_supported_metadata_probe_source_records"
                ],
                "closed",
            )
            self.assertEqual(
                promoted_summary_row[
                    "rejected_protein_supported_metadata_probe_promoted_source_records"
                ],
                "closed",
            )
            self.assertEqual(
                promoted_summary_row[
                    "promoted_probe_source_selection_summary_sources"
                ],
                "1",
            )
            self.assertEqual(
                promoted_summary_row[
                    "promoted_probe_source_gate_diagnostic_out"
                ],
                str(promoted_gate_diagnostic),
            )
            promoted_audit_rows = {
                row["source_record"]: row for row in read_tsv(promoted_audit)
            }
            self.assertEqual(
                promoted_audit_rows["closed"]["source_record_filter_selected"],
                "true",
            )
            self.assertEqual(
                promoted_audit_rows["closed"]["source_metadata_seed_probe"],
                "true",
            )
            promoted_selection_row = read_tsv(promoted_selection_summary)[0]
            self.assertEqual(promoted_selection_row["source_record"], "closed")
            self.assertEqual(
                promoted_summary_row[
                    "promoted_probe_source_selection_summary_candidate_rows"
                ],
                promoted_selection_row["candidate_rows"],
            )
            self.assertGreaterEqual(
                int(promoted_selection_row["candidate_rows"]),
                1,
            )
            self.assertEqual(promoted_selection_row["ready_rows"], "0")
            self.assertEqual(promoted_selection_row["selected_rows"], "0")
            self.assertGreaterEqual(
                int(promoted_selection_row["unselected_rows"]),
                1,
            )
            self.assertTrue(promoted_selection_row["unselected_reasons"])
            promoted_gate_rows = read_tsv(promoted_gate_diagnostic)
            self.assertEqual(
                promoted_summary_row[
                    "promoted_probe_source_gate_diagnostic_rows"
                ],
                promoted_selection_row["candidate_rows"],
            )
            self.assertEqual(
                len(promoted_gate_rows),
                int(
                    promoted_summary_row[
                        "promoted_probe_source_gate_diagnostic_rows"
                    ]
                ),
            )
            self.assertGreaterEqual(len(promoted_gate_rows), 1)
            self.assertEqual(
                {row["source_record"] for row in promoted_gate_rows},
                {"closed"},
            )
            self.assertTrue(
                all(row["candidate_gate_class"] for row in promoted_gate_rows)
            )
            self.assertTrue(
                promoted_summary_row[
                    "promoted_probe_source_gate_diagnostic_gate_classes"
                ]
            )

    def test_read_derived_terminal_target_audit_reports_branch_rejection(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source transcript=target1\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCGA\n+\n#####\n"
                "@read2/1\nCCCGT\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
                "@read2/2\nAAAACCCC\n+\n########\n"
            )

            out = root / "branch.tsv"
            summary = root / "branch.summary.tsv"
            audit = root / "branch.audit.tsv"
            audit_summary = root / "branch.audit.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--derived-terminal-target-audit-out",
                    str(audit),
                    "--derived-terminal-target-audit-summary-out",
                    str(audit_summary),
                ],
                check=True,
            )

            audit_row = read_tsv(audit)[0]
            self.assertEqual(audit_row["target_record"], "target1")
            self.assertEqual(audit_row["tail_sequence"], "G")
            self.assertEqual(audit_row["tail_bases"], "1")
            self.assertEqual(audit_row["tail_stop_reason"], "branch")
            self.assertEqual(audit_row["target_emitted"], "false")
            self.assertEqual(audit_row["reject_reason"], "branch")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["derived_terminal_target_audit_rows"], "1")
            self.assertEqual(
                summary_row["derived_terminal_target_audit_branch_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["derived_terminal_target_audit_summary_rejected_sources"],
                "1",
            )
            self.assertEqual(summary_row["derived_terminal_target_tail_rows"], "0")
            audit_summary_row = read_tsv(audit_summary)[0]
            self.assertEqual(audit_summary_row["source_record"], "source")
            self.assertEqual(audit_summary_row["branch_rows"], "1")
            self.assertEqual(audit_summary_row["reject_reasons"], "branch")
            self.assertEqual(audit_summary_row["selected_rows"], "0")

    def test_short_branch_stopped_read_derived_target_can_be_emitted(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source transcript=target1\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCGA\n+\n#####\n"
                "@read2/1\nCCCGT\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
                "@read2/2\nAAAACCCC\n+\n########\n"
            )

            out = root / "branch_emit.tsv"
            summary = root / "branch_emit.summary.tsv"
            audit = root / "branch_emit.audit.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-branch-stopped-derived-terminal-target-tail-bases",
                    "1",
                    "--max-terminal-target-tail-bases",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--derived-terminal-target-audit-out",
                    str(audit),
                ],
                check=True,
            )

            audit_row = read_tsv(audit)[0]
            self.assertEqual(audit_row["tail_stop_reason"], "branch")
            self.assertEqual(audit_row["target_emitted"], "true")
            self.assertEqual(audit_row["reject_reason"], "emitted_branch")
            row = read_tsv(out)[0]
            self.assertEqual(row["selected"], "true")
            self.assertEqual(row["materialize_reason"], "terminal_target_tail_completion")
            self.assertEqual(row["terminal_target_record"], "target1")
            self.assertEqual(row["terminal_target_tail_bases"], "1")
            self.assertEqual(row["terminal_target_derived_from_reads"], "true")
            self.assertEqual(row["extended_sequence"], "AAAACCCCG")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "max_branch_stopped_derived_terminal_target_tail_bases"
                ],
                "1",
            )
            self.assertEqual(
                summary_row["derived_terminal_target_audit_branch_emitted_rows"],
                "1",
            )
            self.assertEqual(summary_row["derived_terminal_target_tail_rows"], "1")
            self.assertEqual(
                summary_row["selected_derived_terminal_target_tail_rows"],
                "1",
            )

    def test_existing_extension_branch_stopped_tail_overrides_unanchored_cap(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">terminal_read_overlap_extension_1 transcript=target1\nAAAACCCC\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nCCCGAAC\n+\n#######\n"
                "@read2/1\nCCCGATC\n+\n#######\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCC\n+\n########\n"
                "@read2/2\nAAAACCCC\n+\n########\n"
            )

            out = root / "existing_branch.tsv"
            summary = root / "existing_branch.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--derived-terminal-target-record",
                    "target1",
                    "--max-branch-stopped-derived-terminal-target-tail-bases",
                    "2",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--max-unanchored-terminal-target-tail-bases",
                    "1",
                    "--max-existing-extension-branch-stopped-unanchored-terminal-target-tail-bases",
                    "2",
                    "--min-existing-extension-branch-stopped-unanchored-terminal-target-tail-kmer-count",
                    "1",
                    "--min-existing-extension-branch-stopped-unanchored-terminal-target-context-kmers",
                    "2",
                    "--min-derived-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["selected"], "true")
            self.assertEqual(row["terminal_target_derived_stop_reason"], "branch")
            self.assertEqual(row["source_existing_terminal_read_overlap_extension"], "true")
            self.assertEqual(row["terminal_target_tail_bases"], "2")
            self.assertEqual(row["extended_sequence"], "AAAACCCCGA")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "max_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases"
                ],
                "2",
            )
            self.assertEqual(
                summary_row[
                    "selected_existing_extension_branch_stopped_unanchored_terminal_target_tail_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "selected_existing_extension_branch_stopped_unanchored_terminal_target_tail_bases"
                ],
                "2",
            )

    def test_zero_novel_terminal_target_tail_completion_is_opt_in(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source transcript=target1\nCCCCGGGG\n>prefix\nAAAACCCC\n")
            targets = root / "targets.fa"
            targets.write_text(">target1\nAAAACCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            default_out = root / "default.tsv"
            default_summary = root / "default.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(targets),
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(default_out),
                    "--summary-out",
                    str(default_summary),
                ],
                check=True,
            )

            default_target_rows = [
                row
                for row in read_tsv(default_out)
                if row["status"] == "terminal_target_tail_completion_candidate"
            ]
            self.assertEqual(len(default_target_rows), 1)
            self.assertEqual(
                default_target_rows[0]["materialize_reason"],
                "no_component_novel_kmers",
            )
            self.assertEqual(default_target_rows[0]["selected"], "false")

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            replay = root / "accepted.replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(targets),
                    "--allow-zero-novel-terminal-extensions",
                    "--min-zero-novel-extension-overlap-bases",
                    "8",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected = [
                row for row in read_tsv(accepted_out) if row["selected"] == "true"
            ]
            self.assertEqual(len(selected), 1)
            self.assertEqual(
                selected[0]["materialize_reason"],
                "zero_novel_terminal_target_tail_completion",
            )
            self.assertEqual(selected[0]["component_novel_kmers"], "0")
            self.assertEqual(selected[0]["terminal_target_tail_bases"], "4")
            self.assertEqual(selected[0]["extended_sequence"], "AAAACCCCGGGG")
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(
                summary_row["selected_terminal_target_tail_completion_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["selected_terminal_target_tail_completion_bases"],
                "4",
            )
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["prefix", "terminal_read_overlap_extension_1"],
            )

    def test_zero_novel_terminal_target_tail_can_reject_existing_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">source transcript=target1\nCCCCGGGG\n"
                ">prefix\nAAAACCCC\n"
                ">carrier\nAAAACCCCGGGG\n"
            )
            targets = root / "targets.fa"
            targets.write_text(">target1\nAAAACCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            out = root / "rejected.tsv"
            summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--allow-terminal-target-tail-completion",
                    "--terminal-target-fasta",
                    str(targets),
                    "--allow-zero-novel-terminal-extensions",
                    "--zero-novel-reject-existing-sequence",
                    "--min-zero-novel-extension-overlap-bases",
                    "8",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--min-overlap-bases",
                    "8",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            target_rows = [
                row
                for row in read_tsv(out)
                if row["status"] == "terminal_target_tail_completion_candidate"
            ]
            self.assertEqual(len(target_rows), 1)
            self.assertEqual(
                target_rows[0]["materialize_reason"],
                "zero_novel_existing_sequence",
            )
            self.assertEqual(target_rows[0]["selected"], "false")

    def test_zero_novel_terminal_extension_is_opt_in(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n>prefix\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            default_out = root / "default.tsv"
            default_summary = root / "default.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(default_out),
                    "--summary-out",
                    str(default_summary),
                ],
                check=True,
            )

            default_row = read_tsv(default_out)[0]
            self.assertEqual(default_row["component_novel_kmers"], "0")
            self.assertEqual(default_row["materialize_reason"], "no_component_novel_kmers")
            self.assertEqual(read_tsv(default_summary)[0]["selected_rows"], "0")

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            replay = root / "accepted.replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--allow-zero-novel-terminal-extensions",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected = [
                row for row in read_tsv(accepted_out) if row["selected"] == "true"
            ]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["materialize_reason"], "zero_novel_terminal_extension")
            self.assertEqual(selected[0]["component_novel_kmers"], "0")
            self.assertEqual(selected[0]["mate_source_kmers"], "3")
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(summary_row["allow_zero_novel_terminal_extensions"], "true")
            self.assertEqual(summary_row["min_zero_novel_extension_mate_source_kmers"], "3")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["prefix", "terminal_read_overlap_extension_1"],
            )

    def test_zero_novel_terminal_extension_respects_mate_source_floor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n>prefix\nAAAACCCC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--allow-zero-novel-terminal-extensions",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialize_reason"], "no_component_novel_kmers")
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "0")

    def test_promoted_probe_kmer_redundant_read_overlap_is_source_scoped(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">gapped transcript=target1 terminal_side=right gap_remaining_bases=2\n"
                "AAAACCCC\n"
                ">closed transcript=target1 terminal_side=left gap_remaining_bases=0\n"
                "TTTTAAAA\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nTTTTAAAA\n+\n########\n")
            protein_records = root / "protein.tsv"
            protein_records.write_text(
                "hits\ttop_query_cover_fraction\tprotein_guidance_class\t"
                "mate_chain_full_status\tmate_chain_transcripts\n"
                "1\t0.950000\tstrong_unique\ttrue\ttarget1\n"
            )

            out = root / "extensions.tsv"
            selected = root / "selected.tsv"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"
            gate_diagnostic = root / "gate_diagnostic.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--min-protein-supported-metadata-source-gap-bases",
                    "1",
                    "--audit-rejected-protein-supported-metadata-sources",
                    "--source-records-from-rejected-protein-supported-metadata-probes",
                    "--allow-promoted-probe-kmer-redundant-read-overlap-extensions",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--min-derived-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "4",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--selected-out",
                    str(selected),
                    "--summary-out",
                    str(summary),
                    "--promoted-probe-source-gate-diagnostic-out",
                    str(gate_diagnostic),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected_rows = read_tsv(selected)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(selected_rows[0]["source_record"], "closed")
            self.assertEqual(
                selected_rows[0]["materialize_reason"],
                "promoted_probe_kmer_redundant_read_overlap_extension",
            )
            self.assertEqual(selected_rows[0]["component_novel_kmers"], "0")
            self.assertEqual(selected_rows[0]["mate_source_kmers"], "3")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row[
                    "allow_promoted_probe_kmer_redundant_read_overlap_extensions"
                ],
                "true",
            )
            self.assertEqual(
                summary_row[
                    "selected_promoted_probe_kmer_redundant_read_overlap_rows"
                ],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "selected_promoted_probe_kmer_redundant_read_overlap_bases"
                ],
                "4",
            )

            gate_rows = read_tsv(gate_diagnostic)
            special_gate_rows = [
                row
                for row in gate_rows
                if row["candidate_gate_class"]
                == "promoted_probe_kmer_redundant_read_overlap_extension"
            ]
            self.assertEqual(len(special_gate_rows), 1)
            self.assertEqual(
                special_gate_rows[0]["candidate_gate_class"],
                "promoted_probe_kmer_redundant_read_overlap_extension",
            )
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["gapped", "terminal_read_overlap_extension_1"],
            )

            confirmed_out = root / "confirmed.tsv"
            confirmed_selected = root / "confirmed.selected.tsv"
            confirmed_summary = root / "confirmed.summary.tsv"
            confirmed_replay = root / "confirmed.replay.fa"
            confirmed_gate_diagnostic = root / "confirmed.gate_diagnostic.tsv"
            confirmed_confirmation_summary = root / "confirmed.confirmation_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--min-protein-supported-metadata-source-gap-bases",
                    "1",
                    "--audit-rejected-protein-supported-metadata-sources",
                    "--source-records-from-rejected-protein-supported-metadata-probes",
                    "--allow-promoted-probe-kmer-redundant-read-overlap-extensions",
                    "--confirm-promoted-probe-kmer-redundant-read-overlap-extensions",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--min-derived-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "4",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(confirmed_out),
                    "--selected-out",
                    str(confirmed_selected),
                    "--summary-out",
                    str(confirmed_summary),
                    "--promoted-probe-source-gate-diagnostic-out",
                    str(confirmed_gate_diagnostic),
                    "--promoted-probe-source-confirmation-summary-out",
                    str(confirmed_confirmation_summary),
                    "--replay-out",
                    str(confirmed_replay),
                ],
                check=True,
            )

            confirmed_selected_rows = read_tsv(confirmed_selected)
            self.assertEqual(len(confirmed_selected_rows), 1)
            self.assertEqual(
                confirmed_selected_rows[0]["materialize_reason"],
                "promoted_probe_kmer_redundant_read_overlap_confirmation",
            )
            self.assertEqual(confirmed_selected_rows[0]["materialized_record"], "")
            confirmed_summary_row = read_tsv(confirmed_summary)[0]
            self.assertEqual(
                confirmed_summary_row[
                    "confirm_promoted_probe_kmer_redundant_read_overlap_extensions"
                ],
                "true",
            )
            self.assertEqual(
                confirmed_summary_row[
                    "selected_promoted_probe_kmer_redundant_read_overlap_rows"
                ],
                "0",
            )
            self.assertEqual(
                confirmed_summary_row[
                    "selected_promoted_probe_kmer_redundant_read_overlap_confirmation_rows"
                ],
                "1",
            )
            self.assertEqual(
                confirmed_summary_row[
                    "promoted_probe_source_confirmation_summary_sources"
                ],
                "1",
            )
            self.assertEqual(
                confirmed_summary_row[
                    "promoted_probe_source_confirmation_summary_rows"
                ],
                "1",
            )
            self.assertEqual(
                confirmed_summary_row[
                    "promoted_probe_source_confirmation_summary_bases"
                ],
                "4",
            )
            self.assertEqual(
                confirmed_summary_row[
                    "promoted_probe_source_confirmation_summary_confirmed_targets"
                ],
                "1",
            )
            self.assertEqual(confirmed_summary_row["output_records"], "2")
            confirmed_confirmation_rows = read_tsv(confirmed_confirmation_summary)
            self.assertEqual(len(confirmed_confirmation_rows), 1)
            self.assertEqual(
                confirmed_confirmation_rows[0]["source_record"],
                "closed",
            )
            self.assertEqual(
                confirmed_confirmation_rows[0]["terminal_side"],
                "right",
            )
            self.assertEqual(
                confirmed_confirmation_rows[0]["confirmed_target_records"],
                "target1",
            )
            self.assertEqual(
                confirmed_confirmation_rows[0]["confirmation_rows"],
                "1",
            )
            self.assertEqual(
                confirmed_confirmation_rows[0]["confirmation_bases"],
                "4",
            )
            self.assertEqual(
                confirmed_confirmation_rows[0]["confirmation_reads"],
                "read1/1",
            )
            self.assertEqual(
                confirmed_confirmation_rows[0]["replay_mutation"],
                "false",
            )
            self.assertEqual(
                confirmed_confirmation_rows[0]["confirmed_without_replay_mutation"],
                "true",
            )
            self.assertEqual(
                [
                    row["candidate_gate_class"]
                    for row in read_tsv(confirmed_gate_diagnostic)
                    if row["selected"] == "true"
                ],
                ["promoted_probe_kmer_redundant_read_overlap_confirmation"],
            )
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(confirmed_replay)],
                ["gapped", "closed"],
            )

            stitched_out = root / "stitched.tsv"
            stitched_summary = root / "stitched.summary.tsv"
            stitched_replay = root / "stitched.replay.fa"
            stitched_stitch_summary = root / "stitched.stitch_summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--min-protein-supported-metadata-source-gap-bases",
                    "1",
                    "--audit-rejected-protein-supported-metadata-sources",
                    "--source-records-from-rejected-protein-supported-metadata-probes",
                    "--allow-promoted-probe-kmer-redundant-read-overlap-extensions",
                    "--confirm-promoted-probe-kmer-redundant-read-overlap-extensions",
                    "--stitch-promoted-probe-confirmed-sources",
                    "--min-promoted-probe-confirmed-source-stitch-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--min-derived-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "4",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(stitched_out),
                    "--summary-out",
                    str(stitched_summary),
                    "--promoted-probe-source-stitch-summary-out",
                    str(stitched_stitch_summary),
                    "--replay-out",
                    str(stitched_replay),
                ],
                check=True,
            )
            stitched_summary_row = read_tsv(stitched_summary)[0]
            self.assertEqual(
                stitched_summary_row["stitch_promoted_probe_confirmed_sources"],
                "true",
            )
            self.assertEqual(
                stitched_summary_row["promoted_probe_source_stitch_selected_rows"],
                "1",
            )
            self.assertEqual(
                stitched_summary_row["promoted_probe_source_stitch_bases"],
                "12",
            )
            self.assertEqual(
                stitched_summary_row["promoted_probe_source_stitch_added_bases"],
                "4",
            )
            stitched_rows = read_tsv(stitched_stitch_summary)
            selected_stitches = [
                row for row in stitched_rows if row["selected"] == "true"
            ]
            self.assertEqual(len(selected_stitches), 1)
            self.assertEqual(selected_stitches[0]["source_record"], "closed")
            self.assertEqual(selected_stitches[0]["partner_record"], "gapped")
            self.assertEqual(
                selected_stitches[0]["materialized_record"],
                "promoted_probe_confirmed_source_stitch_1",
            )
            self.assertEqual(selected_stitches[0]["overlap_bases"], "4")
            self.assertEqual(selected_stitches[0]["stitched_bases"], "12")
            self.assertEqual(selected_stitches[0]["added_bases"], "4")
            self.assertEqual(
                selected_stitches[0]["shared_target_records"],
                "target1",
            )
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(stitched_replay)],
                ["gapped", "closed", "promoted_probe_confirmed_source_stitch_1"],
            )

            dropped_stitched_out = root / "dropped_stitched.tsv"
            dropped_stitched_summary = root / "dropped_stitched.summary.tsv"
            dropped_stitched_replay = root / "dropped_stitched.replay.fa"
            dropped_stitched_stitch_summary = (
                root / "dropped_stitched.stitch_summary.tsv"
            )
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "right",
                    "--allow-terminal-target-tail-completion",
                    "--derive-terminal-targets-from-read-kmers",
                    "--source-records-from-protein-supported-metadata",
                    "--min-protein-supported-metadata-source-gap-bases",
                    "1",
                    "--audit-rejected-protein-supported-metadata-sources",
                    "--source-records-from-rejected-protein-supported-metadata-probes",
                    "--allow-promoted-probe-kmer-redundant-read-overlap-extensions",
                    "--confirm-promoted-probe-kmer-redundant-read-overlap-extensions",
                    "--stitch-promoted-probe-confirmed-sources",
                    "--drop-promoted-probe-confirmed-source-stitch-parts",
                    "--min-promoted-probe-confirmed-source-stitch-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--max-terminal-target-tail-bases",
                    "4",
                    "--min-derived-terminal-target-tail-bases",
                    "1",
                    "--min-derived-terminal-target-tail-kmer-count",
                    "1",
                    "--require-terminal-target-protein-support",
                    "--require-terminal-target-protein-full-status",
                    "--require-terminal-target-protein-strong-unique",
                    "--min-terminal-target-protein-top-query-cover-fraction",
                    "0.9",
                    "--terminal-target-protein-records",
                    f"tiny={protein_records}",
                    "--min-terminal-target-tail-read-support-fraction",
                    "1",
                    "--min-terminal-target-tail-component-novel-pair-supported-kmers",
                    "4",
                    "--min-terminal-target-tail-component-novel-pair-supported-fraction",
                    "1",
                    "--component-novel-pair-support-threshold",
                    "1",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(dropped_stitched_out),
                    "--summary-out",
                    str(dropped_stitched_summary),
                    "--promoted-probe-source-stitch-summary-out",
                    str(dropped_stitched_stitch_summary),
                    "--replay-out",
                    str(dropped_stitched_replay),
                ],
                check=True,
            )
            dropped_summary_row = read_tsv(dropped_stitched_summary)[0]
            self.assertEqual(
                dropped_summary_row[
                    "drop_promoted_probe_confirmed_source_stitch_parts"
                ],
                "true",
            )
            self.assertEqual(dropped_summary_row["output_records"], "1")
            self.assertEqual(dropped_summary_row["output_bases"], "12")
            self.assertEqual(
                dropped_summary_row[
                    "promoted_probe_source_stitch_dropped_part_records"
                ],
                "2",
            )
            self.assertEqual(
                dropped_summary_row[
                    "promoted_probe_source_stitch_dropped_part_bases"
                ],
                "16",
            )
            dropped_stitch_row = [
                row
                for row in read_tsv(dropped_stitched_stitch_summary)
                if row["selected"] == "true"
            ][0]
            self.assertEqual(dropped_stitch_row["drop_source_record"], "true")
            self.assertEqual(dropped_stitch_row["drop_partner_record"], "true")
            self.assertEqual(dropped_stitch_row["dropped_part_records"], "2")
            self.assertEqual(dropped_stitch_row["dropped_part_bases"], "16")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(dropped_stitched_replay)],
                ["promoted_probe_confirmed_source_stitch_1"],
            )

    def test_zero_novel_terminal_extension_can_reject_existing_sequence(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">source\nCCCCGGGG\n"
                ">prefix\nAAAACCCC\n"
                ">carrier\nAAAACCCCGGGG\n"
            )
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            accepted_out = root / "accepted.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--allow-zero-novel-terminal-extensions",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(root / "accepted.summary.tsv"),
                ],
                check=True,
            )
            self.assertEqual(
                [row["selected"] for row in read_tsv(accepted_out)],
                ["true"],
            )

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--allow-zero-novel-terminal-extensions",
                    "--zero-novel-reject-existing-sequence",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            row = read_tsv(rejected_out)[0]
            self.assertEqual(row["materialize_reason"], "zero_novel_existing_sequence")
            self.assertEqual(row["selected"], "false")
            summary_row = read_tsv(rejected_summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(summary_row["zero_novel_reject_existing_sequence"], "true")

    def test_can_absorb_source_when_zero_novel_extension_already_exists(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n>carrier\nAAAACCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            out = root / "extensions.tsv"
            selected_out = root / "selected.tsv"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--allow-zero-novel-terminal-extensions",
                    "--zero-novel-reject-existing-sequence",
                    "--allow-existing-sequence-source-absorption",
                    "--min-zero-novel-extension-overlap-bases",
                    "4",
                    "--min-zero-novel-extension-mate-source-kmers",
                    "3",
                    "--out",
                    str(out),
                    "--selected-out",
                    str(selected_out),
                    "--summary-out",
                    str(summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["materialize_reason"], "existing_sequence_source_absorption")
            self.assertEqual(row["existing_sequence_record"], "carrier")
            self.assertEqual(row["existing_sequence_orientation"], "+")
            self.assertEqual(row["existing_sequence_offset"], "0")
            self.assertEqual(row["materialized_record"], "")

            selected_rows = read_tsv(selected_out)
            self.assertEqual(len(selected_rows), 1)
            self.assertEqual(
                selected_rows[0]["materialize_reason"],
                "existing_sequence_source_absorption",
            )
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["selected_absorption_rows"], "1")
            self.assertEqual(summary_row["dropped_source_records"], "1")
            self.assertEqual(summary_row["absorbed_source_records"], "1")
            self.assertEqual(summary_row["allow_existing_sequence_source_absorption"], "true")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["carrier"],
            )

    def test_can_append_without_dropping_source_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n>other\nACAC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nAAAACCCCGGGG\n+\n############\n")

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--no-drop-source-records",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected = [row for row in read_tsv(out) if row["selected"] == "true"]
            self.assertEqual(len(selected), 1)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["drop_source_records"], "false")
            self.assertEqual(summary_row["dropped_source_records"], "0")
            self.assertEqual(summary_row["output_records"], "3")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["source", "other", "terminal_read_overlap_extension_1"],
            )

    def test_preserves_short_overlap_source_record_when_dropping_sources(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n>other\nACAC\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nAAAACCCCGGGG\n+\n############\n")

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--preserve-short-overlap-source-records-max-overlap-bases",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected = [row for row in read_tsv(out) if row["selected"] == "true"]
            self.assertEqual(len(selected), 1)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["drop_source_records"], "true")
            self.assertEqual(summary_row["dropped_source_records"], "0")
            self.assertEqual(summary_row["preserved_source_records"], "1")
            self.assertEqual(
                summary_row[
                    "preserve_short_overlap_source_records_max_overlap_bases"
                ],
                "4",
            )
            self.assertEqual(summary_row["output_records"], "3")
            self.assertEqual(
                [record[0].split()[0] for record in read_fasta(replay)],
                ["source", "other", "terminal_read_overlap_extension_1"],
            )

    def test_component_novel_pair_support_guard_rejects_single_pair_novelty(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nTTTTTTTT\n+\n########\n")

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "component_novel_pair_support")
            self.assertEqual(row["component_novel_kmers"], "4")
            self.assertEqual(row["component_novel_pair_supported_kmers"], "0")
            self.assertEqual(row["min_component_novel_pair_support"], "1")
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "0")

    def test_all_novelty_pair_guard_disables_small_novel_bypass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            common_args = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--left",
                str(left),
                "--right",
                str(right),
                "--side",
                "left",
                "--min-overlap-bases",
                "4",
                "--component-kmer-k",
                "4",
                "--component-novel-pair-support-threshold",
                "2",
                "--min-selected-component-novel-pair-supported-kmers",
                "1",
                "--max-single-pair-component-novel-kmers",
                "10",
                "--read-kmer-support-k",
                "4",
            ]
            subprocess.run(
                common_args
                + [
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            accepted_row = read_tsv(accepted_out)[0]
            self.assertEqual(accepted_row["materialization_ready"], "true")
            self.assertEqual(accepted_row["component_novel_kmers"], "4")
            self.assertEqual(accepted_row["component_novel_pair_guard_applied"], "false")
            self.assertEqual(read_tsv(accepted_summary)[0]["selected_rows"], "1")

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                common_args
                + [
                    "--component-novel-pair-guard-applies-to-all-novelty",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            rejected_row = read_tsv(rejected_out)[0]
            self.assertEqual(rejected_row["materialization_ready"], "false")
            self.assertEqual(rejected_row["materialize_reason"], "component_novel_pair_support")
            self.assertEqual(rejected_row["component_novel_pair_guard_applied"], "true")
            rejected_summary_row = read_tsv(rejected_summary)[0]
            self.assertEqual(rejected_summary_row["selected_rows"], "0")
            self.assertEqual(
                rejected_summary_row[
                    "component_novel_pair_guard_applies_to_all_novelty"
                ],
                "true",
            )

    def test_component_novel_pair_support_fraction_guard_rejects_sparse_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(
                row["materialize_reason"],
                "component_novel_pair_support_fraction",
            )
            self.assertEqual(row["component_novel_kmers"], "4")
            self.assertEqual(row["component_novel_pair_supported_kmers"], "2")
            self.assertEqual(row["component_novel_pair_supported_fraction"], "0.5")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(summary_row["max_component_novel_pair_supported_fraction"], "0.5")

    def test_count_backed_pair_support_allows_sparse_fraction_with_strong_count(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            common_args = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--left",
                str(left),
                "--right",
                str(right),
                "--side",
                "left",
                "--min-overlap-bases",
                "4",
                "--component-kmer-k",
                "4",
                "--component-novel-pair-support-threshold",
                "2",
                "--min-selected-component-novel-pair-supported-kmers",
                "1",
                "--min-selected-component-novel-pair-supported-fraction",
                "0.75",
                "--read-kmer-support-k",
                "4",
                "--min-read-kmer-support-fraction",
                "0.6",
            ]

            rejected_out = root / "rejected.tsv"
            subprocess.run(
                common_args
                + [
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(root / "rejected.summary.tsv"),
                ],
                check=True,
            )
            rejected_row = read_tsv(rejected_out)[0]
            self.assertEqual(
                rejected_row["materialize_reason"],
                "component_novel_pair_support_fraction",
            )
            self.assertEqual(
                rejected_row["component_novel_pair_support_count_backed"],
                "false",
            )

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                common_args
                + [
                    "--count-backed-pair-support-max-overlap-bases",
                    "4",
                    "--count-backed-min-selected-component-novel-pair-supported-kmers",
                    "2",
                    "--count-backed-min-selected-component-novel-pair-supported-fraction",
                    "0.5",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            accepted_row = read_tsv(accepted_out)[0]
            self.assertEqual(accepted_row["materialization_ready"], "true")
            self.assertEqual(accepted_row["selected"], "true")
            self.assertEqual(accepted_row["component_novel_pair_supported_kmers"], "2")
            self.assertEqual(accepted_row["component_novel_pair_supported_fraction"], "0.5")
            self.assertEqual(
                accepted_row["component_novel_pair_support_count_backed"],
                "true",
            )
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(
                summary_row["count_backed_component_novel_pair_supported_rows"],
                "1",
            )
            self.assertEqual(
                summary_row[
                    "count_backed_min_selected_component_novel_pair_supported_kmers"
                ],
                "2",
            )

    def test_count_backed_terminal_context_support_can_bypass_full_record_read_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGAGAGAGA\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAACCCC\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nTTTTTTTT\n+\n########\n"
            )

            common_args = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--left",
                str(left),
                "--right",
                str(right),
                "--side",
                "left",
                "--min-overlap-bases",
                "4",
                "--component-kmer-k",
                "4",
                "--component-novel-pair-support-threshold",
                "2",
                "--min-selected-component-novel-pair-supported-kmers",
                "4",
                "--min-selected-component-novel-pair-supported-fraction",
                "1.0",
                "--count-backed-pair-support-max-overlap-bases",
                "4",
                "--count-backed-min-selected-component-novel-pair-supported-kmers",
                "4",
                "--count-backed-min-selected-component-novel-pair-supported-fraction",
                "1.0",
                "--read-kmer-support-k",
                "4",
                "--min-read-kmer-support-fraction",
                "1.0",
            ]

            rejected_out = root / "rejected.tsv"
            subprocess.run(
                common_args
                + [
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(root / "rejected.summary.tsv"),
                ],
                check=True,
            )
            rejected_row = read_tsv(rejected_out)[0]
            self.assertEqual(rejected_row["materialize_reason"], "read_support_fraction")
            self.assertEqual(
                rejected_row["component_novel_pair_support_count_backed"],
                "true",
            )
            self.assertEqual(rejected_row["terminal_context_kmers"], "4")
            self.assertEqual(rejected_row["terminal_context_read_supported_kmers"], "4")
            self.assertEqual(rejected_row["terminal_context_read_support_fraction"], "1")
            self.assertEqual(rejected_row["terminal_context_read_support_bypass"], "false")

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                common_args
                + [
                    "--allow-count-backed-terminal-context-read-support",
                    "--min-terminal-context-read-kmer-support-fraction",
                    "1.0",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            accepted_row = read_tsv(accepted_out)[0]
            self.assertEqual(accepted_row["materialization_ready"], "true")
            self.assertEqual(accepted_row["selected"], "true")
            self.assertEqual(
                accepted_row["terminal_context_read_support_bypass"],
                "true",
            )
            summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(
                summary_row["selected_count_backed_terminal_context_read_support_rows"],
                "1",
            )
            self.assertEqual(
                summary_row["allow_count_backed_terminal_context_read_support"],
                "true",
            )
            self.assertEqual(
                summary_row["min_count_backed_terminal_context_mate_source_kmers"],
                "0",
            )

            anchored_out = root / "anchored.tsv"
            anchored_summary = root / "anchored.summary.tsv"
            subprocess.run(
                common_args
                + [
                    "--allow-count-backed-terminal-context-read-support",
                    "--min-terminal-context-read-kmer-support-fraction",
                    "1.0",
                    "--min-count-backed-terminal-context-mate-source-kmers",
                    "1",
                    "--out",
                    str(anchored_out),
                    "--summary-out",
                    str(anchored_summary),
                ],
                check=True,
            )

            anchored_row = read_tsv(anchored_out)[0]
            self.assertEqual(anchored_row["materialize_reason"], "read_support_fraction")
            self.assertEqual(
                anchored_row["terminal_context_read_support_bypass"],
                "false",
            )
            anchored_summary_row = read_tsv(anchored_summary)[0]
            self.assertEqual(
                anchored_summary_row[
                    "min_count_backed_terminal_context_mate_source_kmers"
                ],
                "1",
            )
            self.assertEqual(
                anchored_summary_row[
                    "selected_count_backed_terminal_context_read_support_rows"
                ],
                "0",
            )

    def test_unanchored_fraction_guard_rejects_sparse_unanchored_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--unanchored-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.7",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "component_novel_pair_support_fraction")
            self.assertEqual(row["component_novel_pair_supported_fraction"], "0.5")
            self.assertEqual(row["chain_mate_source_kmers"], "0")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0.75")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(
                summary_row[
                    "unanchored_min_selected_component_novel_pair_supported_fraction"
                ],
                "0.75",
            )

    def test_unanchored_fraction_guard_allows_mate_anchored_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nCCCCGGGG\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--unanchored-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["component_novel_pair_supported_fraction"], "0.5")
            self.assertEqual(row["chain_mate_source_kmers"], "3")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0")
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "1")

    def test_short_overlap_non_run_source_fraction_guard_rejects_sparse_support(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nCCCCGGGG\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--short-overlap-non-run-source-max-overlap-bases",
                    "4",
                    "--short-overlap-non-run-source-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            row = read_tsv(rejected_out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "component_novel_pair_support_fraction")
            self.assertEqual(row["component_novel_pair_supported_fraction"], "0.5")
            self.assertEqual(row["source_run_mate_source_kmers"], "0")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0.75")
            summary_row = read_tsv(rejected_summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(summary_row["short_overlap_non_run_source_max_overlap_bases"], "4")

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--short-overlap-non-run-source-max-overlap-bases",
                    "3",
                    "--short-overlap-non-run-source-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            row = read_tsv(accepted_out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0")
            self.assertEqual(read_tsv(accepted_summary)[0]["selected_rows"], "1")

    def test_low_overlap_fraction_guard_tightens_only_short_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--min-selected-component-novel-pair-supported-fraction",
                    "0.0",
                    "--low-overlap-pair-support-max-overlap-bases",
                    "4",
                    "--low-overlap-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.7",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            row = read_tsv(rejected_out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "component_novel_pair_support_fraction")
            self.assertEqual(row["component_novel_pair_supported_fraction"], "0.5")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0.75")
            self.assertEqual(read_tsv(rejected_summary)[0]["selected_rows"], "0")

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--min-selected-component-novel-pair-supported-fraction",
                    "0.0",
                    "--low-overlap-pair-support-max-overlap-bases",
                    "3",
                    "--low-overlap-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.7",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            row = read_tsv(accepted_out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0")
            self.assertEqual(read_tsv(accepted_summary)[0]["selected_rows"], "1")

    def test_low_overlap_pair_count_guard_tightens_only_short_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "0",
                    "--low-overlap-pair-support-max-overlap-bases",
                    "4",
                    "--low-overlap-min-selected-component-novel-pair-supported-kmers",
                    "3",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.7",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            row = read_tsv(rejected_out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "component_novel_pair_support")
            self.assertEqual(row["component_novel_pair_supported_kmers"], "2")
            self.assertEqual(row["effective_min_component_novel_pair_supported_kmers"], "3")
            summary_row = read_tsv(rejected_summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(
                summary_row["low_overlap_min_selected_component_novel_pair_supported_kmers"],
                "3",
            )

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "0",
                    "--low-overlap-pair-support-max-overlap-bases",
                    "3",
                    "--low-overlap-min-selected-component-novel-pair-supported-kmers",
                    "3",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.7",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            row = read_tsv(accepted_out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["effective_min_component_novel_pair_supported_kmers"], "0")
            self.assertEqual(read_tsv(accepted_summary)[0]["selected_rows"], "1")

    def test_ultra_low_overlap_pair_guards_override_low_overlap_floor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAAC\n+\n#####\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nGGGGG\n+\n#####\n"
            )

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "0",
                    "--low-overlap-pair-support-max-overlap-bases",
                    "4",
                    "--low-overlap-min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--low-overlap-min-selected-component-novel-pair-supported-fraction",
                    "0.25",
                    "--ultra-low-overlap-pair-support-max-overlap-bases",
                    "4",
                    "--ultra-low-overlap-min-selected-component-novel-pair-supported-kmers",
                    "3",
                    "--ultra-low-overlap-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.7",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            row = read_tsv(rejected_out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "component_novel_pair_support")
            self.assertEqual(row["component_novel_pair_supported_kmers"], "2")
            self.assertEqual(row["effective_min_component_novel_pair_supported_kmers"], "3")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0.75")
            summary_row = read_tsv(rejected_summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(summary_row["ultra_low_overlap_pair_support_max_overlap_bases"], "4")
            self.assertEqual(
                summary_row["ultra_low_overlap_min_selected_component_novel_pair_supported_kmers"],
                "3",
            )

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--component-novel-pair-support-threshold",
                    "2",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "0",
                    "--low-overlap-pair-support-max-overlap-bases",
                    "4",
                    "--low-overlap-min-selected-component-novel-pair-supported-kmers",
                    "1",
                    "--low-overlap-min-selected-component-novel-pair-supported-fraction",
                    "0.25",
                    "--ultra-low-overlap-pair-support-max-overlap-bases",
                    "3",
                    "--ultra-low-overlap-min-selected-component-novel-pair-supported-kmers",
                    "3",
                    "--ultra-low-overlap-min-selected-component-novel-pair-supported-fraction",
                    "0.75",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.7",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            row = read_tsv(accepted_out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["effective_min_component_novel_pair_supported_kmers"], "1")
            self.assertEqual(row["effective_min_component_novel_pair_supported_fraction"], "0.25")
            self.assertEqual(read_tsv(accepted_summary)[0]["selected_rows"], "1")

    def test_ultra_low_overlap_mate_source_guard_requires_mate_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nTTTTTTTT\n+\n########\n")

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "0",
                    "--ultra-low-overlap-pair-support-max-overlap-bases",
                    "4",
                    "--ultra-low-overlap-min-selected-mate-source-kmers",
                    "1",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.5",
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            row = read_tsv(rejected_out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(row["materialize_reason"], "mate_source_anchor")
            self.assertEqual(row["mate_source_kmers"], "0")
            self.assertEqual(row["effective_min_mate_source_kmers"], "1")
            summary_row = read_tsv(rejected_summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(summary_row["ultra_low_overlap_min_selected_mate_source_kmers"], "1")

            right.write_text("@read1/2\nTTTTCCCC\n+\n########\n")
            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--min-selected-component-novel-pair-supported-kmers",
                    "0",
                    "--ultra-low-overlap-pair-support-max-overlap-bases",
                    "4",
                    "--ultra-low-overlap-min-selected-mate-source-kmers",
                    "1",
                    "--mate-source-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--min-read-kmer-support-fraction",
                    "0.5",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            row = read_tsv(accepted_out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["mate_source_kmers"], "1")
            self.assertEqual(row["effective_min_mate_source_kmers"], "1")
            self.assertEqual(read_tsv(accepted_summary)[0]["selected_rows"], "1")

    def test_materializes_chained_overlap_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAACCCCGGGG\n+\n############\n"
                "@read3/1\nTTTAAAA\n+\n#######\n"
            )
            right.write_text(
                "@read1/2\nAAAACCCCGGGG\n+\n############\n"
                "@read2/2\nAAAACCCCGGGG\n+\n############\n"
                "@read3/2\nTTTAAAA\n+\n#######\n"
            )

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--overlap-pass-bases",
                    "4",
                    "--overlap-pass-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            selected = [row for row in read_tsv(out) if row["selected"] == "true"]
            self.assertEqual([row["pass_index"] for row in selected], ["1", "2"])
            self.assertEqual([row["extension_bases"] for row in selected], ["4", "3"])
            self.assertEqual(selected[-1]["source_record"], "terminal_read_overlap_extension_1")
            self.assertEqual(read_fasta(replay)[0][1], "TTTAAAACCCCGGGG")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["passes"], "2")
            self.assertEqual(summary_row["overlap_pass_bases"], "4;4")
            self.assertEqual(summary_row["selected_rows"], "2")
            self.assertEqual(summary_row["selected_extension_bases"], "7")

    def test_chained_extension_can_require_mate_source_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">source\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nTTTAAAA\n+\n#######\n"
                "@read3/1\nCCCCGGGG\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nTGTGTGTG\n+\n########\n"
                "@read3/2\nTTTTTTTT\n+\n########\n"
            )

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            replay = root / "replay.fa"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--overlap-pass-bases",
                    "4",
                    "--overlap-pass-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--min-chained-extension-mate-source-kmers",
                    "1",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--replay-out",
                    str(replay),
                ],
                check=True,
            )

            rows = read_tsv(out)
            selected = [row for row in rows if row["selected"] == "true"]
            rejected = [
                row
                for row in rows
                if row["materialize_reason"] == "chained_extension_mate_source_anchor"
            ]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["chain_mate_source_kmers"], "0")
            self.assertEqual(len(rejected), 1)
            self.assertEqual(rejected[0]["source_run_mate_source_kmers"], "0")
            self.assertEqual(rejected[0]["mate_source_kmers"], "0")
            self.assertEqual(read_fasta(replay)[0][1], "AAAACCCCGGGG")

    def test_existing_extension_can_require_mate_source_anchor(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminal_read_overlap_extension_1\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nCCCCGGGG\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nTTTTTTTT\n+\n########\n"
            )

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--min-existing-extension-mate-source-kmers",
                    "1",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(
                row["materialize_reason"],
                "existing_extension_mate_source_anchor",
            )
            self.assertEqual(row["source_existing_terminal_read_overlap_extension"], "true")
            self.assertEqual(row["mate_source_kmers"], "0")
            self.assertEqual(row["read_support_fraction"], "1")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "0")
            self.assertEqual(summary_row["min_existing_extension_mate_source_kmers"], "1")

    def test_terminal_overlap_stitch_is_existing_extension_source(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminal_overlap_stitch_1\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nCCCCGGGG\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nTTTTTTTT\n+\n########\n"
            )

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--min-existing-extension-mate-source-kmers",
                    "1",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "false")
            self.assertEqual(
                row["materialize_reason"],
                "existing_extension_mate_source_anchor",
            )
            self.assertEqual(row["source_existing_terminal_read_overlap_extension"], "true")
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "0")

    def test_existing_extension_pair_supported_bypass(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminal_read_overlap_extension_1\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text(
                "@read1/1\nAAAACCCC\n+\n########\n"
                "@read2/1\nAAAACCCC\n+\n########\n"
                "@read3/1\nCCCCGGGG\n+\n########\n"
            )
            right.write_text(
                "@read1/2\nTTTTTTTT\n+\n########\n"
                "@read2/2\nTTTTTTTT\n+\n########\n"
                "@read3/2\nTTTTTTTT\n+\n########\n"
            )

            rejected_out = root / "rejected.tsv"
            rejected_summary = root / "rejected.summary.tsv"
            common_args = [
                sys.executable,
                str(SCRIPT),
                "--component-fasta",
                str(component),
                "--left",
                str(left),
                "--right",
                str(right),
                "--side",
                "left",
                "--min-overlap-bases",
                "4",
                "--component-kmer-k",
                "4",
                "--component-novel-pair-support-threshold",
                "2",
                "--component-novel-pair-guard-applies-to-all-novelty",
                "--min-selected-component-novel-pair-supported-kmers",
                "4",
                "--min-selected-component-novel-pair-supported-fraction",
                "1.0",
                "--mate-source-kmer-k",
                "4",
                "--min-existing-extension-mate-source-kmers",
                "1",
                "--read-kmer-support-k",
                "4",
            ]
            subprocess.run(
                common_args
                + [
                    "--out",
                    str(rejected_out),
                    "--summary-out",
                    str(rejected_summary),
                ],
                check=True,
            )

            rejected_rows = read_tsv(rejected_out)
            self.assertIn(
                "existing_extension_mate_source_anchor",
                {row["materialize_reason"] for row in rejected_rows},
            )
            self.assertEqual(read_tsv(rejected_summary)[0]["selected_rows"], "0")

            accepted_out = root / "accepted.tsv"
            accepted_summary = root / "accepted.summary.tsv"
            subprocess.run(
                common_args
                + [
                    "--allow-existing-extension-pair-supported-bypass",
                    "--min-existing-extension-pair-bypass-overlap-bases",
                    "4",
                    "--min-existing-extension-pair-bypass-component-novel-pair-supported-kmers",
                    "4",
                    "--min-existing-extension-pair-bypass-component-novel-pair-supported-fraction",
                    "1.0",
                    "--out",
                    str(accepted_out),
                    "--summary-out",
                    str(accepted_summary),
                ],
                check=True,
            )

            accepted_rows = read_tsv(accepted_out)
            selected = [row for row in accepted_rows if row["selected"] == "true"]
            self.assertEqual(len(selected), 1)
            self.assertEqual(selected[0]["existing_extension_pair_supported_bypass"], "true")
            self.assertEqual(selected[0]["mate_source_kmers"], "0")
            self.assertEqual(selected[0]["component_novel_pair_supported_kmers"], "4")
            accepted_summary_row = read_tsv(accepted_summary)[0]
            self.assertEqual(accepted_summary_row["selected_rows"], "1")
            self.assertEqual(
                accepted_summary_row["allow_existing_extension_pair_supported_bypass"],
                "true",
            )

    def test_existing_extension_mate_source_anchor_allows_supported_candidate(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">terminal_read_overlap_extension_1\nCCCCGGGG\n")
            left = root / "left.fq"
            right = root / "right.fq"
            left.write_text("@read1/1\nAAAACCCC\n+\n########\n")
            right.write_text("@read1/2\nCCCCGGGG\n+\n########\n")

            out = root / "extensions.tsv"
            summary = root / "summary.tsv"
            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--component-fasta",
                    str(component),
                    "--left",
                    str(left),
                    "--right",
                    str(right),
                    "--side",
                    "left",
                    "--min-overlap-bases",
                    "4",
                    "--component-kmer-k",
                    "4",
                    "--mate-source-kmer-k",
                    "4",
                    "--min-existing-extension-mate-source-kmers",
                    "1",
                    "--read-kmer-support-k",
                    "4",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["materialization_ready"], "true")
            self.assertEqual(row["source_existing_terminal_read_overlap_extension"], "true")
            self.assertEqual(row["mate_source_kmers"], "3")
            self.assertEqual(
                row["effective_min_existing_extension_mate_source_kmers"],
                "1",
            )
            self.assertEqual(read_tsv(summary)[0]["selected_rows"], "1")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return [dict(row) for row in csv.DictReader(handle, delimiter="\t")]


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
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
