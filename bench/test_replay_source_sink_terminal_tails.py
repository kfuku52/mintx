#!/usr/bin/env python3
"""Tests for replay_source_sink_terminal_tails.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("replay_source_sink_terminal_tails.py")


class ReplaySourceSinkTerminalTailsTest(unittest.TestCase):
    def test_default_status_replays_selected_similar_only(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(">MinTx_cp1 len=6 path=a\nAAACCC\n")
            handoff = root / "handoff.tsv"
            handoff.write_text(
                "candidate_idx\tstatus\tcomponent_id\tpath\tbest_component_record_idx\t"
                "best_component_name\ttail_side\ttail_bases\t"
                "handoff_class\ttail_sequence\tcandidate_sequence\n"
                "0\tselected_similar\t1\tp0\t0\tMinTx_cp1\tsuffix\t3\t"
                "short_tail_read_pair\tTTT\tAAACCCTTT\n"
                "1\tpair_rescued\t1\tp1\t0\tMinTx_cp1\tsuffix\t3\t"
                "short_tail_read_pair\tGGG\tAAACCCGGG\n"
            )
            support = root / "support.tsv"
            support.write_text(
                "candidate_idx\tbest_anchor\tbest_bridge_read_matches\t"
                "bridge_read_supported\n"
                "0\t20\t1\ttrue\n"
                "1\t20\t1\ttrue\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--handoff",
                    str(handoff),
                    "--read-support",
                    str(support),
                    "--component-fasta",
                    str(component),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                ],
                check=True,
            )

            self.assertEqual(read_fasta(out)[0][1], "AAACCCTTT")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["selected_rows"], "1")
            self.assertEqual(summary_row["rejected_status"], "1")
            self.assertEqual(read_tsv(selected)[0]["candidate_idx"], "0")

    def test_replays_only_read_supported_short_tail_handoffs(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            component = root / "component.fa"
            component.write_text(
                ">MinTx_cp1 len=6 path=a\n"
                "AAACCC\n"
                ">MinTx_cp2 len=6 path=b\n"
                "GGGTTT\n"
            )
            handoff = root / "handoff.tsv"
            handoff.write_text(
                "candidate_idx\tstatus\tcomponent_id\tpath\tbest_component_record_idx\t"
                "best_component_name\ttail_side\ttail_bases\ttail_kmer_windows\t"
                "tail_k_possible\thandoff_class\ttail_sequence\tcandidate_sequence\t"
                "component_sequence_bases\tcandidate_sequence_bases\n"
                "0\tselected_similar\t1\tp0\t0\tMinTx_cp1\tsuffix\t2\t0\tfalse\t"
                "short_tail_read_pair\tTT\tAAACCCTT\t6\t8\n"
                "1\tpair_rescued\t1\tp1\t0\tMinTx_cp1\tsuffix\t3\t0\tfalse\t"
                "short_tail_read_pair\tTTT\tAAACCCTTT\t6\t9\n"
                "2\tterminal_supported\t2\tp2\t1\tMinTx_cp2\tprefix\t3\t0\tfalse\t"
                "short_tail_read_pair\tCCC\tCCCGGGTTT\t6\t9\n"
                "3\tselected_similar\t2\tp3\t1\tMinTx_cp2\tsuffix\t3\t1\ttrue\t"
                "solid_tail_restore_candidate\tAAA\tGGGTTTAAA\t6\t9\n"
                "4\tselected_similar\t2\tp4\t1\tMinTx_cp2\tsuffix\t3\t0\tfalse\t"
                "short_tail_read_pair\tGGG\tGGGTTTGGG\t6\t9\n"
            )
            support = root / "support.tsv"
            support.write_text(
                "candidate_idx\tstatus\tbest_component_name\ttail_side\ttail_bases\t"
                "handoff_class\tconfigured_min_anchor\tconfigured_max_anchor\t"
                "configured_min_support\tbest_anchor\tbest_bridge_read_matches\t"
                "bridge_read_supported\tbest_bridge_sequence\ttail_sequence\t"
                "candidate_sequence_bases\n"
                "0\tselected_similar\tMinTx_cp1\tsuffix\t2\tshort_tail_read_pair\t20\t60\t"
                "1\t20\t0\tfalse\tACCCTT\tTT\t8\n"
                "1\tpair_rescued\tMinTx_cp1\tsuffix\t3\tshort_tail_read_pair\t20\t60\t"
                "1\t25\t2\ttrue\tAAACCCTTT\tTTT\t9\n"
                "2\tterminal_supported\tMinTx_cp2\tprefix\t3\tshort_tail_read_pair\t20\t60\t"
                "1\t22\t1\ttrue\tCCCGGGTTT\tCCC\t9\n"
                "3\tselected_similar\tMinTx_cp2\tsuffix\t3\tsolid_tail_restore_candidate\t20\t"
                "60\t1\t22\t2\ttrue\tGGGTTTAAA\tAAA\t9\n"
            )
            out = root / "patched.fa"
            summary = root / "summary.tsv"
            selected = root / "selected.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--handoff",
                    str(handoff),
                    "--read-support",
                    str(support),
                    "--component-fasta",
                    str(component),
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                    "--selected-out",
                    str(selected),
                    "--status",
                    "selected_similar,pair_rescued,terminal_supported",
                ],
                check=True,
            )

            parsed = read_fasta(out)
            self.assertEqual(
                parsed[0][0],
                "MinTx_cp1 len=9 path=a|source_sink_tail_replay_suffix=3|source_sink_tail_replay_suffix_candidate=1",
            )
            self.assertEqual(parsed[0][1], "AAACCCTTT")
            self.assertEqual(
                parsed[1][0],
                "MinTx_cp2 len=9 path=b|source_sink_tail_replay_prefix=3|source_sink_tail_replay_prefix_candidate=2",
            )
            self.assertEqual(parsed[1][1], "CCCGGGTTT")

            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["handoff_rows"], "5")
            self.assertEqual(summary_row["support_rows"], "4")
            self.assertEqual(summary_row["eligible_rows"], "2")
            self.assertEqual(summary_row["selected_rows"], "2")
            self.assertEqual(summary_row["added_bases"], "6")
            self.assertEqual(summary_row["selected_pair_rescued_rows"], "1")
            self.assertEqual(summary_row["rejected_missing_support"], "1")
            self.assertEqual(summary_row["rejected_bridge_support"], "1")
            self.assertEqual(summary_row["rejected_handoff_class"], "1")

            selected_rows = read_tsv(selected)
            self.assertEqual([row["candidate_idx"] for row in selected_rows], ["1", "2"])
            self.assertEqual(
                [row["added_bases"] for row in selected_rows],
                ["3", "3"],
            )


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
