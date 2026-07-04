#!/usr/bin/env python3
"""Tests for summarize_terminal_branch_worklist.py."""

from __future__ import annotations

import csv
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_terminal_branch_worklist.py")


class SummarizeTerminalBranchWorklistTest(unittest.TestCase):
    def test_classifies_ready_branch_actions(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row("b1", ready=True)
                + bridge_row("b2", ready=True)
                + bridge_row("b3", ready=True)
                + bridge_row("b4", ready=False)
            )
            selected_proxy = root / "selected_proxy.tsv"
            selected_proxy.write_text(
                proxy_header()
                + proxy_row("b2", "reject_existing_carrier_branch")
            )
            full_validation = root / "full_validation.tsv"
            full_validation.write_text(
                validation_header()
                + validation_row(
                    "b1",
                    "reject_unsupported_novel_tail",
                    "branch_novel_kmers;unvalidated_tail_bases",
                    unvalidated_tail=18,
                    novel_kmers=5,
                )
                + validation_row(
                    "b3",
                    "validated_branch",
                    "passes_read_novel_tail_validation",
                    unvalidated_tail=0,
                    novel_kmers=0,
                )
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            run(bridges, selected_proxy, full_validation, out, summary)

            rows = {row["bridge_id"]: row for row in read_tsv(out)}
            self.assertEqual(rows["b1"]["next_action"], "drop_unsupported_novel_tail")
            self.assertEqual(rows["b2"]["next_action"], "drop_existing_carrier_branch")
            self.assertEqual(rows["b3"]["next_action"], "replay_validated_branch")
            self.assertEqual(rows["b4"]["next_action"], "not_ready")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["worklist_rows"], "4")
            self.assertEqual(summary_row["ready_rows"], "3")
            self.assertEqual(summary_row["drop_unsupported_novel_tail_rows"], "1")
            self.assertEqual(summary_row["drop_existing_carrier_branch_rows"], "1")
            self.assertEqual(summary_row["replay_validated_branch_rows"], "1")
            self.assertEqual(summary_row["not_ready_rows"], "1")
            self.assertEqual(summary_row["max_full_validation_unvalidated_tail_bases"], "18")

    def test_filters_by_gene_terminal_and_transcript(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            bridges = root / "bridges.tsv"
            bridges.write_text(
                bridge_header()
                + bridge_row("keep", gene="geneA", terminal="sourceA", transcripts="tx1;tx2")
                + bridge_row("wrong_gene", gene="geneB", terminal="sourceA", transcripts="tx1")
                + bridge_row("wrong_terminal", gene="geneA", terminal="sourceB", transcripts="tx1")
                + bridge_row("wrong_transcript", gene="geneA", terminal="sourceA", transcripts="tx3")
            )
            out = root / "out.tsv"
            summary = root / "summary.tsv"

            subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    "--bridges",
                    str(bridges),
                    "--gene-id",
                    "geneA",
                    "--terminal-record",
                    "sourceA",
                    "--transcript",
                    "tx2",
                    "--out",
                    str(out),
                    "--summary-out",
                    str(summary),
                ],
                check=True,
            )

            rows = read_tsv(out)
            self.assertEqual([row["bridge_id"] for row in rows], ["keep"])
            self.assertEqual(rows[0]["next_action"], "audit_missing_branch_proxy")
            summary_row = read_tsv(summary)[0]
            self.assertEqual(summary_row["worklist_rows"], "1")
            self.assertEqual(summary_row["gene_id_filter"], "geneA")
            self.assertEqual(summary_row["terminal_record_filter"], "sourceA")
            self.assertEqual(summary_row["transcript_filter"], "tx2")


def run(
    bridges: Path,
    selected_proxy: Path,
    full_validation: Path,
    out: Path,
    summary: Path,
) -> None:
    subprocess.run(
        [
            sys.executable,
            str(SCRIPT),
            "--bridges",
            str(bridges),
            "--selected-proxy",
            str(selected_proxy),
            "--full-validation",
            str(full_validation),
            "--out",
            str(out),
            "--summary-out",
            str(summary),
        ],
        check=True,
    )


def bridge_header() -> str:
    return "\t".join(
        [
            "bridge_id",
            "gene_id",
            "transcripts",
            "source_kind",
            "source_component_record",
            "target_kind",
            "target_component_record",
            "terminal_boundary_side",
            "materialization_ready",
            "selected_terminal_extension_bases",
            "selected_terminal_extension_read_unsupported_kmers",
            "selected_terminal_extension_read_support_fraction",
            "selected_component_contained",
            "selected_component_novel_kmers",
            "selected_component_containing_records",
        ]
    ) + "\n"


def bridge_row(
    bridge_id: str,
    *,
    gene: str = "geneA",
    terminal: str = "sourceA",
    transcripts: str = "tx1",
    ready: bool = True,
) -> str:
    return "\t".join(
        [
            bridge_id,
            gene,
            transcripts,
            "terminal",
            terminal,
            "mate",
            "mateA",
            "right",
            "true" if ready else "false",
            "40" if ready else "0",
            "0",
            "1",
            "true",
            "0",
            "carrier:+:0",
        ]
    ) + "\n"


def proxy_header() -> str:
    return "\t".join(["bridge_id", "proxy_recommendation"]) + "\n"


def proxy_row(bridge_id: str, recommendation: str) -> str:
    return "\t".join([bridge_id, recommendation]) + "\n"


def validation_header() -> str:
    return "\t".join(
        [
            "bridge_id",
            "validation_recommendation",
            "validation_reason",
            "unvalidated_tail_bases",
            "branch_novel_kmers",
            "selected_read_unsupported_kmers",
        ]
    ) + "\n"


def validation_row(
    bridge_id: str,
    recommendation: str,
    reason: str,
    *,
    unvalidated_tail: int,
    novel_kmers: int,
) -> str:
    return "\t".join(
        [
            bridge_id,
            recommendation,
            reason,
            str(unvalidated_tail),
            str(novel_kmers),
            "0",
        ]
    ) + "\n"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
