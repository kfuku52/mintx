#!/usr/bin/env python3
"""Tests for summarize_uncontained_origins.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_uncontained_origins.py")


class SummarizeUncontainedOriginsTest(unittest.TestCase):
    def test_groups_uncontained_records_by_header_origin(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            assembly = root / "assembly.fa"
            per_record = root / "per_record.tsv"
            out = root / "summary.tsv"
            records_out = root / "records.tsv"
            assembly.write_text(
                ">rec1 len=8 path=source_sink_rescue:foo\nACGTACGT\n"
                ">rec2|terminal_kmer_extend|k=17 len=8 path=foo\nACGTACGT\n"
                ">rec3 len=8 path=boundary_join:left_cut=10\nACGTACGT\n"
            )
            write_tsv(
                per_record,
                [
                    row("rec1", "uncontained", "0", "5", "95", "100", "0.95", "0.4"),
                    row(
                        "rec2|terminal_kmer_extend|k=17",
                        "uncontained",
                        "1",
                        "0",
                        "80",
                        "80",
                        "1.0",
                        "0.8",
                    ),
                    row("rec3", "truth_contained", "0", "0", "100", "100", "1.0", "1.0"),
                ],
            )

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--per-record",
                    str(per_record),
                    "--assembly",
                    str(assembly),
                    "--out",
                    str(out),
                    "--records-out",
                    str(records_out),
                ],
                check=True,
            )

            rows = {row["origin"]: row for row in read_tsv(out)}
            self.assertEqual(rows["all"]["uncontained_records"], "2")
            self.assertEqual(rows["source_sink_rescue"]["uncontained_novel_kmer_records"], "1")
            self.assertEqual(
                rows["terminal_kmer_extend"]["uncontained_truth_kmer_supported_records"],
                "1",
            )
            self.assertEqual(rows["boundary_join"]["truth_contained_records"], "1")
            detail = {row["record"]: row for row in read_tsv(records_out)}
            self.assertEqual(detail["rec3"]["origin"], "boundary_join")


def row(
    record: str,
    status: str,
    supported: str,
    novel: str,
    truth_hits: str,
    record_kmers: str,
    precision: str,
    coverage: str,
) -> dict[str, str]:
    return {
        "record": record,
        "length": "100",
        "status": status,
        "contains_truth": "0",
        "novel_kmers": novel,
        "truth_kmer_hits": truth_hits,
        "record_kmers": record_kmers,
        "truth_kmer_precision": precision,
        "best_truth_kmer_coverage": coverage,
        "uncontained_truth_kmer_supported": supported,
        "kmer_multi_gene": "0",
        "kmer_multi_copy_group": "0",
    }


def write_tsv(path: Path, rows: list[dict[str, str]]) -> None:
    fields = list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, delimiter="\t", fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
