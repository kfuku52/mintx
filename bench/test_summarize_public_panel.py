#!/usr/bin/env python3
"""Tests for summarize_public_panel.py."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_public_panel.py")


class SummarizePublicPanelTest(unittest.TestCase):
    def test_remap_tool_provenance_is_kept_near_remap_metrics(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            metadata = root / "metadata.json"
            summary = root / "summary.aggregate.tsv"
            out = root / "panel.tsv"
            metadata.write_text(
                json.dumps(
                    {
                        "accession": "DRRTEST",
                        "pairs_written": 123,
                        "metadata": {"scientific_name": "Example species"},
                    }
                )
            )
            write_tsv(
                summary,
                [
                    {
                        "tool": "mintx_adaptive",
                        "runs": "3",
                        "ok_runs": "3",
                        "seconds_mean": "1.23",
                        "remap_overall_alignment_rate_mean": "0.5",
                        "remap_per_assembly_mbase_mean": "2.5",
                        "assembly_mbase_per_remap_mean": "0.4",
                        "remap_bowtie2": "/opt/env/bin/bowtie2",
                        "remap_bowtie2_build": "/opt/env/bin/bowtie2-build",
                        "remap_index_command": "/opt/env/bin/bowtie2-build asm.fa idx",
                        "remap_command": "/opt/env/bin/bowtie2 -x idx -U reads.fq",
                    }
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--out",
                    str(out),
                    "--aggregate",
                    "DRRTEST",
                    str(metadata),
                    str(summary),
                ],
                check=True,
            )

            header = out.read_text().splitlines()[0].split("\t")
            rows = read_tsv(out)
            self.assertEqual(rows[0]["remap_bowtie2"], "/opt/env/bin/bowtie2")
            self.assertEqual(rows[0]["remap_bowtie2_build"], "/opt/env/bin/bowtie2-build")
            self.assertEqual(rows[0]["remap_index_command"], "/opt/env/bin/bowtie2-build asm.fa idx")
            self.assertEqual(rows[0]["remap_command"], "/opt/env/bin/bowtie2 -x idx -U reads.fq")
            self.assertLess(
                header.index("remap_bowtie2"),
                header.index("report_adaptive_variant"),
            )


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fieldnames: list[str] = []
    for row in rows:
        for key in row:
            if key not in fieldnames:
                fieldnames.append(key)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
