from __future__ import annotations

import subprocess
import tempfile
import unittest
from pathlib import Path


class FilterV2CandidatesTests(unittest.TestCase):
    def test_high_tier_is_preserved_and_discovery_requires_evidence(self) -> None:
        script = Path(__file__).with_name("filter_v2_candidates.py")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            confidence = root / "confidence.tsv"
            confidence.write_text(
                "transcript\ttier\tconfidence\tread_support\tpair_support\tambiguous_transitions\n"
                "MinTx_v2_tx1\thigh\t0.9\t0\t0\t99\n"
                "MinTx_v2_tx2\tdiscovery\t0.8\t8\t1\t4\n"
                "MinTx_v2_tx3\tdiscovery\t0.8\t2\t1\t2\n"
            )
            fasta = root / "candidates.fa"
            fasta.write_text(
                ">MinTx_v2_tx1\nAAAA\n"
                ">MinTx_v2_tx2\nCCCC\n"
                ">MinTx_v2_tx3\nGGGG\n"
            )
            output = root / "selected.fa"
            subprocess.run(
                [
                    "python3",
                    str(script),
                    "--confidence",
                    str(confidence),
                    "--fasta",
                    str(fasta),
                    "--min-confidence",
                    "0",
                    "--discovery-min-read-support",
                    "8",
                    "--discovery-min-pair-support",
                    "3",
                    "--max-ambiguous-transitions",
                    "8",
                    "--output",
                    str(output),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            selected = output.read_text()
            self.assertIn(">MinTx_v2_tx1 ", selected)
            self.assertIn(">MinTx_v2_tx2 ", selected)
            self.assertNotIn(">MinTx_v2_tx3 ", selected)

    def test_ambiguity_guard_applies_only_to_non_high_tiers(self) -> None:
        script = Path(__file__).with_name("filter_v2_candidates.py")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            confidence = root / "confidence.tsv"
            confidence.write_text(
                "transcript\ttier\tconfidence\tread_support\tpair_support\tambiguous_transitions\n"
                "MinTx_v2_tx1\thigh\t0.9\t0\t0\t20\n"
                "MinTx_v2_tx2\tdiscovery\t0.8\t20\t20\t9\n"
            )
            fasta = root / "candidates.fa"
            fasta.write_text(">MinTx_v2_tx1\nAAAA\n>MinTx_v2_tx2\nCCCC\n")
            output = root / "selected.fa"
            subprocess.run(
                [
                    "python3",
                    str(script),
                    "--confidence",
                    str(confidence),
                    "--fasta",
                    str(fasta),
                    "--min-confidence",
                    "0",
                    "--max-ambiguous-transitions",
                    "8",
                    "--output",
                    str(output),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            selected = output.read_text()
            self.assertIn(">MinTx_v2_tx1 ", selected)
            self.assertNotIn(">MinTx_v2_tx2 ", selected)

    def test_path_transition_guards_reject_only_unvalidated_discovery_paths(self) -> None:
        script = Path(__file__).with_name("filter_v2_candidates.py")
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            confidence = root / "confidence.tsv"
            confidence.write_text(
                "transcript\ttier\tconfidence\tread_support\tpair_support\t"
                "non_dominant_transitions\tunsupported_ambiguous_transitions\n"
                "MinTx_v2_tx1\thigh\t0.9\t0\t0\t4\t4\n"
                "MinTx_v2_tx2\tdiscovery\t0.8\t20\t20\t0\t0\n"
                "MinTx_v2_tx3\tdiscovery\t0.8\t20\t20\t1\t0\n"
                "MinTx_v2_tx4\tdiscovery\t0.8\t20\t20\t0\t1\n"
            )
            fasta = root / "candidates.fa"
            fasta.write_text(
                ">MinTx_v2_tx1\nAAAA\n"
                ">MinTx_v2_tx2\nCCCC\n"
                ">MinTx_v2_tx3\nGGGG\n"
                ">MinTx_v2_tx4\nTTTT\n"
            )
            output = root / "selected.fa"
            subprocess.run(
                [
                    "python3",
                    str(script),
                    "--confidence",
                    str(confidence),
                    "--fasta",
                    str(fasta),
                    "--min-confidence",
                    "0",
                    "--max-non-dominant-transitions",
                    "0",
                    "--max-unsupported-ambiguous-transitions",
                    "0",
                    "--output",
                    str(output),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            selected = output.read_text()
            self.assertIn(">MinTx_v2_tx1 ", selected)
            self.assertIn(">MinTx_v2_tx2 ", selected)
            self.assertNotIn(">MinTx_v2_tx3 ", selected)
            self.assertNotIn(">MinTx_v2_tx4 ", selected)


if __name__ == "__main__":
    unittest.main()
