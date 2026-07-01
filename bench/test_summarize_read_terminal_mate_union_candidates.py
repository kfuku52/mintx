#!/usr/bin/env python3
"""Tests for summarize_read_terminal_mate_union_candidates.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_mate_union_candidates.py")


class SummarizeReadTerminalMateUnionCandidatesTest(unittest.TestCase):
    def test_summarizes_candidate_source_truth_deltas(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            candidates = root / "candidates.tsv"
            candidates.write_text(
                "candidate_id\tmate_kind\talignment_mode\tcandidate_status\t"
                "union_mode\tapplied_id\trecord_idx\tcomponent_id\tside\t"
                "mate_record_id\tsource_bases\tmate_bases\tanchor_bases\t"
                "overlap_bases\tadded_bases\tcandidate_bases\tcandidate_sequence\n"
                "cand1\tsequence_after_max_shared\tanchor\tanchor_union_candidate\t"
                "source_left_mate_right\tsample_rta1\t1\t7\tprefix\t"
                "MinTx_cp2\t100\t120\t80\t80\t20\t120\tAAAACCCC\n"
                "cand2\tsequence_after_max_shared\tanchor\tanchor_union_candidate\t"
                "mate_left_source_right\tsample_rta2\t2\t7\tsuffix\t"
                "MinTx_cp3\t90\t105\t70\t70\t15\t105\tCCCCGGGG\n"
            )
            candidate_per_record = root / "candidate.per_record.tsv"
            candidate_per_record.write_text(
                "record\tlength\tstatus\tcontains_truth\ttruth_kmer_precision\t"
                "novel_kmers\tuncontained_truth_kmer_supported\t"
                "best_truth_kmer_transcript\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\n"
                "cand1\t120\ttruth_contained\t0\t1.0\t0\t0\ttruthA\t0.8\t1.0\n"
                "cand2\t105\tuncontained\t0\t0.9\t3\t1\ttruthB\t0.4\t0.7\n"
            )
            source_per_record = root / "source.per_record.tsv"
            source_per_record.write_text(
                "record\tlength\tstatus\tcontains_truth\ttruth_kmer_precision\t"
                "novel_kmers\tuncontained_truth_kmer_supported\t"
                "best_truth_kmer_transcript\tbest_truth_kmer_coverage\t"
                "best_truth_record_kmer_fraction\n"
                "sample_rta1\t100\tuncontained\t0\t1.0\t0\t1\ttruthA\t0.6\t0.8\n"
                "sample_rta2\t90\ttruth_contained\t0\t1.0\t0\t0\ttruthB\t0.5\t1.0\n"
            )
            summary = root / "summary.tsv"
            records = root / "records.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    f"sample={candidates}",
                    "--candidate-per-record",
                    f"sample={candidate_per_record}",
                    "--source-per-record",
                    f"sample={source_per_record}",
                    "--out",
                    str(summary),
                    "--records-out",
                    str(records),
                ],
                check=True,
            )

            rows = read_tsv(summary)
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["rows"], "2")
            self.assertEqual(row["unique_candidate_sequences"], "2")
            self.assertEqual(row["source_truth_supported"], "1")
            self.assertEqual(row["candidate_truth_supported"], "1")
            self.assertEqual(row["source_truth_uncontained"], "1")
            self.assertEqual(row["candidate_truth_uncontained"], "1")
            self.assertEqual(row["candidate_uncontained_truth_kmer_supported"], "1")
            self.assertEqual(row["candidate_uncontained_novel"], "1")
            self.assertEqual(row["truth_class_improved"], "1")
            self.assertEqual(row["truth_class_worsened"], "1")
            self.assertEqual(row["coverage_delta_min"], "-0.100000")
            self.assertEqual(row["coverage_delta_median"], "0.050000")
            self.assertEqual(row["coverage_delta_max"], "0.200000")
            self.assertEqual(row["record_fraction_delta_median"], "-0.050000")
            self.assertEqual(row["added_bases_median"], "17.500000")
            self.assertEqual(row["anchor_bases_median"], "75.000000")

            parsed = {row["candidate_id"]: row for row in read_tsv(records)}
            self.assertEqual(parsed["cand1"]["truth_class_delta"], "improved")
            self.assertEqual(parsed["cand1"]["coverage_delta"], "0.200000")
            self.assertEqual(parsed["cand2"]["truth_class_delta"], "worsened")
            self.assertEqual(parsed["cand2"]["candidate_novel_kmers"], "3")


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
