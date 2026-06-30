#!/usr/bin/env python3
"""Tests for probe_component_cross_compact_safety.py helpers."""

from __future__ import annotations

import importlib.util
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace


SCRIPT = Path(__file__).with_name("probe_component_cross_compact_safety.py")


def load_module():
    spec = importlib.util.spec_from_file_location("probe_component_cross_compact_safety", SCRIPT)
    assert spec is not None
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


class ProbeComponentCrossCompactSafetyTest(unittest.TestCase):
    def test_write_terminal_overlap_truth_builds_below_k_traps(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "truth.fa"
            gene_map = root / "gene_map.tsv"
            expression = root / "expression.tsv"

            module.write_terminal_overlap_truth(
                fasta,
                gene_map,
                expression,
                seed=17,
                trap_pairs=2,
                body_len=12,
                overlap_len=4,
            )

            records = read_fasta(fasta)
            self.assertEqual(sorted(records), ["trap1a", "trap1b", "trap2a", "trap2b"])
            for pair in (1, 2):
                left = records[f"trap{pair}a"]
                right = records[f"trap{pair}b"]
                overlap = left[-4:]
                self.assertEqual(right[:4], overlap)
                self.assertLess(len(overlap), 5)
                self.assertEqual(len(left), 16)
                self.assertEqual(len(right), 16)

            self.assertEqual(
                gene_map.read_text().splitlines(),
                [
                    "transcript_id\tgene_id\tcopy_group",
                    "trap1a\tgene1a\tcopy1a",
                    "trap1b\tgene1b\tcopy1b",
                    "trap2a\tgene2a\tcopy2a",
                    "trap2b\tgene2b\tcopy2b",
                ],
            )
            self.assertEqual(
                expression.read_text().splitlines(),
                [
                    "transcript_id\texpression_weight",
                    "trap1a\t1",
                    "trap1b\t1",
                    "trap2a\t1",
                    "trap2b\t1",
                ],
            )

    def test_parse_variants_accepts_same_and_cross_only(self) -> None:
        module = load_module()

        self.assertEqual(module.parse_variants("same,cross"), ["same", "cross"])
        self.assertEqual(module.parse_variants(" cross "), ["cross"])
        with self.assertRaises(SystemExit):
            module.parse_variants("same,unsafe")

    def test_mintx_command_adds_cross_flag_only_for_cross_variant(self) -> None:
        module = load_module()
        args = SimpleNamespace(
            mintx_bin="target/release/mintx",
            k=25,
            min_count=2,
            min_len=80,
            counter="bucket",
            minimizer_len=12,
            buckets=256,
            max_bucket_kmers=1_000_000,
            split_buckets=16,
            max_split_depth=8,
            bucket_overflow="chunk",
            merge_fan_in=64,
            component_output_mode="ranked",
            component_max_output_bases=0,
            component_approx_min_overlap=10,
            component_approx_max_overlap=24,
            component_approx_min_identity=0.90,
            component_approx_seed_k=6,
            component_approx_max_prefix_hits=32,
            component_approx_max_iterations=1,
            component_approx_cross_min_pair_support=0,
            extra_assemble_args='--sample-name "terminal trap"',
        )

        same = module.mintx_command(
            args,
            "same",
            Path("left.fq"),
            Path("right.fq"),
            Path("run"),
            Path("mintx.fa"),
            Path("mintx.component_paths.fa"),
            Path("mintx.report.tsv"),
        )
        cross = module.mintx_command(
            args,
            "cross",
            Path("left.fq"),
            Path("right.fq"),
            Path("run"),
            Path("mintx.fa"),
            Path("mintx.component_paths.fa"),
            Path("mintx.report.tsv"),
        )

        self.assertIn("--component-approx-overlap-compact-min-overlap", same)
        self.assertIn("--component-approx-overlap-compact-max-overlap", same)
        self.assertIn("--component-approx-overlap-compact-min-identity", same)
        self.assertEqual(
            same[same.index("--component-approx-overlap-compact-cross-min-pair-support") + 1],
            "0",
        )
        self.assertNotIn("--component-approx-overlap-compact-cross-component", same)
        self.assertIn("--component-approx-overlap-compact-cross-component", cross)
        self.assertEqual(same[-2:], ["--sample-name", "terminal trap"])


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    with path.open() as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records[name] = "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records[name] = "".join(chunks)
    return records


if __name__ == "__main__":
    unittest.main()
