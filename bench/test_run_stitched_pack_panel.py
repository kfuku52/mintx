#!/usr/bin/env python3
"""Tests for run_stitched_pack_panel.py."""

from __future__ import annotations

import argparse
import unittest
from pathlib import Path
from unittest import mock

from bench import run_stitched_pack_panel as panel


class RunStitchedPackPanelTest(unittest.TestCase):
    def test_parse_positive_ints(self) -> None:
        self.assertEqual(panel.parse_positive_ints("1,2,5", "--overlap-edges"), [1, 2, 5])
        with self.assertRaises(SystemExit):
            panel.parse_positive_ints("0", "--overlap-edges")
        with self.assertRaises(SystemExit):
            panel.parse_positive_ints("", "--overlap-edges")

    def test_run_materialize_builds_overlap_specific_manifest_row(self) -> None:
        args = argparse.Namespace(
            outdir=Path("/tmp/out"),
            k=25,
            min_anchor_kmers=3,
            min_pack_records=3,
            max_pack_records=4,
            max_packs_per_group=3,
            min_linked_pair_fraction=0.5,
            min_total_pair_link_reads=1,
            max_selected_jaccard=0.8,
            max_selected_union_records=5,
            min_selected_pack_stitch_links=1,
            spacer_bases=100,
        )
        row = {
            "dataset": "seed 1",
            "label": "candidate",
            "assembly": "assembly.fa",
            "left": "left.fq",
            "right": "right.fq",
            "truth": "truth.fa",
            "summary": "summary.tsv",
        }
        with mock.patch.object(panel.subprocess, "run") as run:
            out = panel.run_materialize(row, 2, args)

        self.assertEqual(out["dataset"], "seed 1")
        self.assertEqual(out["tool"], "candidate_overlap2")
        self.assertEqual(out["truth"], "truth.fa")
        self.assertEqual(out["summary"], "summary.tsv")
        self.assertTrue(out["assembly"].endswith("seed_1_candidate_overlap2.fa"))
        command = run.call_args.args[0]
        self.assertIn("--min-selected-pack-stitch-overlap-edges", command)
        self.assertIn("2", command)


if __name__ == "__main__":
    unittest.main()
