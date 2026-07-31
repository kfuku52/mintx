#!/usr/bin/env python3

from __future__ import annotations

import csv
import tempfile
import unittest
from pathlib import Path

from bench import diagnose_v2_failure_attribution as diagnose


class DiagnoseV2FailureAttributionTest(unittest.TestCase):
    def test_paf_sets_summary_and_post_infer_selection_bucket(self) -> None:
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            truth = root / "truth.fa"
            truth.write_text(
                ">shared\n" + "A" * 120 + "\n"
                ">sota_candidate\n" + "C" * 120 + "\n"
                ">sota_graph_unknown\n" + "G" * 120 + "\n"
                ">mintx_only\n" + "T" * 120 + "\n"
                ">not_expressed\n" + "AC" * 60 + "\n"
            )
            quant = root / "quant.sf"
            quant.write_text(
                "Name\tLength\tEffectiveLength\tTPM\tNumReads\n"
                "shared\t120\t100\t2\t2\n"
                "sota_candidate\t120\t100\t2\t2\n"
                "sota_graph_unknown\t120\t100\t2\t2\n"
                "mintx_only\t120\t100\t2\t2\n"
                "not_expressed\t120\t100\t0\t0\n"
            )
            mintx_paf = root / "mintx.paf"
            mintx_paf.write_text(
                paf_line("m_shared", "shared", 120)
                + paf_line("m_only", "mintx_only", 120)
                + paf_line("m_unexpressed", "not_expressed", 120)
            )
            sota_paf = root / "sota.paf"
            sota_paf.write_text(
                paf_line("s_shared", "shared", 120)
                + paf_line("s_candidate", "sota_candidate", 120)
                + paf_line("s_unknown", "sota_graph_unknown", 120)
            )
            candidate_paf = root / "candidate.paf"
            candidate_paf.write_text(
                paf_line("c_candidate", "sota_candidate", 120)
            )
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"

            result = diagnose.main(
                [
                    "--truth",
                    str(truth),
                    "--mintx-paf",
                    str(mintx_paf),
                    "--sota-paf",
                    str(sota_paf),
                    "--candidate-paf",
                    str(candidate_paf),
                    "--quant",
                    str(quant),
                    "--out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                ]
            )

            self.assertEqual(result, 0)
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["population_transcripts"], "4")
            self.assertEqual(summary_row["mintx_bi90"], "2")
            self.assertEqual(summary_row["sota_bi90"], "3")
            self.assertEqual(summary_row["intersection"], "1")
            self.assertEqual(summary_row["sota_only"], "2")
            self.assertEqual(summary_row["mintx_only"], "1")
            self.assertEqual(summary_row["net_gap"], "1")
            self.assertEqual(summary_row["sota_only_candidate_bi90"], "1")
            self.assertEqual(
                summary_row["stage_candidate_present_selection_absent"], "1"
            )
            self.assertEqual(summary_row["stage_graph_unmeasured"], "1")
            self.assertEqual(summary_row["candidate_pool"], "post_infer_sidecar")
            self.assertEqual(summary_row["graph_scope"], "primary")

            by_name = {row["transcript"]: row for row in read_tsv(detail)}
            self.assertEqual(set(by_name), {"sota_candidate", "sota_graph_unknown"})
            self.assertEqual(
                by_name["sota_candidate"]["stage_failure"],
                "candidate_present_selection_absent",
            )
            self.assertEqual(
                by_name["sota_graph_unknown"]["stage_failure"],
                "graph_unmeasured",
            )
            self.assertEqual(
                by_name["sota_candidate"]["geometry"], "candidate_complete"
            )

    def test_targeted_gfa_stage_buckets_preserve_explicit_scope(self) -> None:
        with tempfile.TemporaryDirectory() as raw:
            root = Path(raw)
            truth = root / "truth.fa"
            truth.write_text(
                ">graph_path\nAAACCC\n"
                ">graph_disconnected\nGGGAAA\n"
                ">graph_absent\nCCCGGG\n"
            )
            empty_paf = root / "empty.paf"
            empty_paf.write_text("")
            sota_paf = root / "sota.paf"
            sota_paf.write_text(
                paf_line("s_path", "graph_path", 6)
                + paf_line("s_disconnected", "graph_disconnected", 6)
                + paf_line("s_absent", "graph_absent", 6)
            )
            gfa = root / "primary.gfa"
            gfa.write_text(
                "H\tVN:Z:1.0\n"
                "S\tpath\tAAACCC\n"
                "S\td1\tGGG\n"
                "S\td2\tGGA\n"
                "S\td3\tGAA\n"
                "S\td4\tAAA\n"
            )
            detail = root / "detail.tsv"
            summary = root / "summary.tsv"

            diagnose.main(
                [
                    "--truth",
                    str(truth),
                    "--mintx-paf",
                    str(empty_paf),
                    "--sota-paf",
                    str(sota_paf),
                    "--candidate-paf",
                    str(empty_paf),
                    "--gfa",
                    str(gfa),
                    "--graph-scope",
                    "low-k",
                    "-k",
                    "3",
                    "--min-block-bases",
                    "1",
                    "--out",
                    str(detail),
                    "--summary-out",
                    str(summary),
                ]
            )

            by_name = {row["transcript"]: row for row in read_tsv(detail)}
            self.assertEqual(
                by_name["graph_path"]["stage_failure"],
                "path_present_candidate_absent",
            )
            self.assertEqual(
                by_name["graph_disconnected"]["stage_failure"],
                "graph_disconnected",
            )
            self.assertEqual(
                by_name["graph_absent"]["stage_failure"],
                "graph_absent",
            )
            self.assertEqual(by_name["graph_path"]["graph_path_full"], "1")
            self.assertEqual(
                by_name["graph_disconnected"]["graph_kmer_fraction"], "1"
            )
            self.assertEqual(
                by_name["graph_disconnected"]["graph_longest_path_fraction"],
                "0.5",
            )
            self.assertTrue(
                all(row["graph_scope"] == "low-k" for row in by_name.values())
            )

            summary_row = read_tsv(summary)[0]
            self.assertEqual(
                summary_row["stage_path_present_candidate_absent"], "1"
            )
            self.assertEqual(summary_row["stage_graph_disconnected"], "1")
            self.assertEqual(summary_row["stage_graph_absent"], "1")
            self.assertEqual(summary_row["graph_scope"], "low-k")
            self.assertIn("graph_scope=low-k", summary_row["limitations"])

    def test_terminal_geometry_uses_candidate_paf_coordinates(self) -> None:
        hit = diagnose.PafHit(
            query="partial",
            query_length=80,
            query_start=0,
            query_end=80,
            target="truth",
            target_length=100,
            target_start=20,
            target_end=100,
            identity=1.0,
            block_length=80,
            cigar="80M",
        )
        self.assertEqual(
            diagnose.classify_geometry(hit, False, 0.90),
            "terminal_deficit",
        )
        self.assertEqual(diagnose.internal_target_gap_bases("30M5D45M"), 5)


def paf_line(query: str, target: str, length: int) -> str:
    return (
        f"{query}\t{length}\t0\t{length}\t+\t"
        f"{target}\t{length}\t0\t{length}\t{length}\t{length}\t60"
        f"\tcg:Z:{length}M\n"
    )


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
