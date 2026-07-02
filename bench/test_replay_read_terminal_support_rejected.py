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
                "extension_sequence\toverlap\n"
                "rt1\t0\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "AAACCCGGG\ttrue\t1\t1\t1\tGGG\t35\n"
                "rt2\t0\tsuffix\t1\t5\tlocal_pass\tsupport_rejected\t"
                "AAACCCTTTTT\ttrue\t1\t1\t1\tTTTTT\t36\n"
                "rt3\t0\tprefix\t1\t3\tsource_rejected\tsupport_rejected\t"
                "GGGAAACCC\ttrue\t1\t1\t1\tGGG\t35\n"
                "rt4\t1\tsuffix\t1\t3\tlocal_pass\tsupport_rejected\t"
                "GGGTTTAAA\tfalse\t0\t0\t0\tAAA\t35\n"
                "rt5\t1\tsuffix\t2\t3\tlocal_pass\taccepted\t"
                "GGGTTTCCC\ttrue\t1\t1\t1\tCCC\t35\n"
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
