#!/usr/bin/env python3
"""Tests for TransLiG command construction in compare.py."""

from __future__ import annotations

import argparse
import unittest
from pathlib import Path

from bench import compare


class CompareTransligTest(unittest.TestCase):
    def test_paired_translig_command_uses_native_cli(self) -> None:
        args = argparse.Namespace(
            left="left.fq",
            right="right.fq",
            translig_read_type="fq",
            min_len=200,
            k=31,
            translig_extra=["-m RF -g 260"],
        )
        cmd = compare.build_translig_command(args, Path("out"), "/opt/translig/TransLiG")
        self.assertEqual(
            cmd,
            [
                "/opt/translig/TransLiG",
                "-s",
                "fq",
                "-p",
                "pair",
                "-l",
                "left.fq",
                "-r",
                "right.fq",
                "-o",
                "out/translig",
                "-t",
                "200",
                "-k",
                "31",
                "-m",
                "RF",
                "-g",
                "260",
            ],
        )

    def test_single_translig_command_uses_single_input_flag(self) -> None:
        args = argparse.Namespace(
            left="reads.fa",
            right="",
            translig_read_type="fa",
            min_len=150,
            k=25,
            translig_extra=[],
        )
        cmd = compare.build_translig_command(args, Path("out"), "TransLiG")
        self.assertEqual(
            cmd,
            [
                "TransLiG",
                "-s",
                "fa",
                "-p",
                "single",
                "-u",
                "reads.fa",
                "-o",
                "out/translig",
                "-t",
                "150",
                "-k",
                "25",
            ],
        )


if __name__ == "__main__":
    unittest.main()
