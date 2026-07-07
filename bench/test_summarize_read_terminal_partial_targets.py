import csv
import subprocess
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("summarize_read_terminal_partial_targets.py")


class SummarizeReadTerminalPartialTargetsTest(unittest.TestCase):
    def test_counts_expected_side_candidates_for_partial_targets(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_tx = root / "per_transcript.tsv"
            records = root / "records.tsv"
            out = root / "summary.tsv"
            details = root / "details.tsv"
            replay = root / "replay.tsv"
            write_tsv(
                per_tx,
                [
                    "transcript",
                    "partial_completion_class",
                    "partial_completion_action",
                    "partial_missing_side",
                    "interval_coverage",
                    "left_gap_bases",
                    "right_gap_bases",
                    "largest_gap_bases",
                ],
                [
                    {
                        "transcript": "tx_right",
                        "partial_completion_class": "high_partial",
                        "partial_completion_action": "extend_right",
                        "partial_missing_side": "right",
                        "interval_coverage": "0.8",
                        "left_gap_bases": "0",
                        "right_gap_bases": "50",
                        "largest_gap_bases": "50",
                    },
                    {
                        "transcript": "tx_full",
                        "partial_completion_class": "full",
                        "partial_completion_action": "none",
                        "partial_missing_side": "",
                        "interval_coverage": "1.0",
                        "left_gap_bases": "0",
                        "right_gap_bases": "0",
                        "largest_gap_bases": "0",
                    },
                ],
            )
            write_tsv(
                records,
                [
                    "candidate_id",
                    "truth_best_truth_kmer_transcript",
                    "side",
                    "status",
                    "trimmed_extension_bases",
                    "extension_bases",
                    "truth_class",
                    "truth_status",
                    "truth_novel_kmers",
                    "truth_best_truth_kmer_coverage",
                ],
                [
                    {
                        "candidate_id": "rt_prefix",
                        "truth_best_truth_kmer_transcript": "tx_right",
                        "side": "prefix",
                        "status": "accepted",
                        "trimmed_extension_bases": "100",
                        "extension_bases": "100",
                        "truth_class": "truth_supported",
                        "truth_status": "truth_contained",
                        "truth_novel_kmers": "0",
                        "truth_best_truth_kmer_coverage": "0.9",
                    },
                    {
                        "candidate_id": "rt_suffix",
                        "truth_best_truth_kmer_transcript": "tx_right",
                        "side": "suffix",
                        "status": "support_rejected",
                        "trimmed_extension_bases": "40",
                        "extension_bases": "40",
                        "truth_class": "truth_supported",
                        "truth_status": "truth_contained",
                        "truth_novel_kmers": "0",
                        "truth_best_truth_kmer_coverage": "0.85",
                    },
                ],
            )

            subprocess.run(
                [
                    "python3",
                    str(SCRIPT),
                    "--per-transcript",
                    str(per_tx),
                    "--candidate-records",
                    str(records),
                    "--out",
                    str(out),
                    "--details-out",
                    str(details),
                    "--replay-candidates-out",
                    str(replay),
                ],
                check=True,
            )

            summary_rows = read_tsv(out)
            self.assertEqual(len(summary_rows), 1)
            row = summary_rows[0]
            self.assertEqual(row["target_transcripts"], "1")
            self.assertEqual(row["expected_sides"], "suffix")
            self.assertEqual(row["candidate_rows"], "2")
            self.assertEqual(row["expected_side_candidate_rows"], "1")
            self.assertEqual(row["expected_side_accepted_rows"], "0")
            self.assertEqual(row["expected_side_support_rejected_rows"], "1")
            self.assertEqual(row["expected_side_replay_candidate_rows"], "1")
            detail = read_tsv(details)[0]
            self.assertEqual(detail["best_expected_side_candidate_id"], "rt_suffix")
            self.assertEqual(detail["expected_side_replay_candidate_rows"], "1")
            replay_rows = read_tsv(replay)
            self.assertEqual(len(replay_rows), 1)
            self.assertEqual(replay_rows[0]["candidate_id"], "rt_suffix")
            self.assertEqual(
                replay_rows[0]["recommendation_reason"],
                "high_partial_right_support_rejected_suffix",
            )

    def test_component_fasta_filters_replay_candidates_to_true_extensions(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            per_tx = root / "per_transcript.tsv"
            records = root / "records.tsv"
            component = root / "component.fa"
            truth = root / "truth.fa"
            out = root / "summary.tsv"
            details = root / "details.tsv"
            replay = root / "replay.tsv"
            write_tsv(
                per_tx,
                [
                    "transcript",
                    "partial_completion_class",
                    "partial_completion_action",
                    "partial_missing_side",
                    "interval_coverage",
                    "left_gap_bases",
                    "right_gap_bases",
                    "largest_gap_bases",
                ],
                [
                    {
                        "transcript": "tx_right",
                        "partial_completion_class": "high_partial",
                        "partial_completion_action": "extend_right",
                        "partial_missing_side": "right",
                        "interval_coverage": "0.8",
                        "left_gap_bases": "0",
                        "right_gap_bases": "50",
                        "largest_gap_bases": "50",
                    },
                ],
            )
            component.write_text(
                ">stale path=stale\nGGGG\n"
                ">source path=source|rank=1\nAAACCC\n"
            )
            truth.write_text(">tx_right\nTTTCCGG\n")
            write_tsv(
                records,
                [
                    "candidate_id",
                    "truth_best_truth_kmer_transcript",
                    "record_idx",
                    "record_path",
                    "component_id",
                    "side",
                    "status",
                    "compatible_support",
                    "trimmed_extension_bases",
                    "extension_bases",
                    "candidate_sequence",
                    "truth_class",
                    "truth_status",
                    "truth_novel_kmers",
                    "truth_best_truth_kmer_coverage",
                ],
                [
                    {
                        "candidate_id": "rt_suffix_contained",
                        "truth_best_truth_kmer_transcript": "tx_right",
                        "record_idx": "1",
                        "record_path": "source|rank=1",
                        "component_id": "c1",
                        "side": "suffix",
                        "status": "support_rejected",
                        "compatible_support": "2",
                        "trimmed_extension_bases": "40",
                        "extension_bases": "40",
                        "candidate_sequence": "AAAC",
                        "truth_class": "truth_supported",
                        "truth_status": "truth_contained",
                        "truth_novel_kmers": "0",
                        "truth_best_truth_kmer_coverage": "0.85",
                    },
                    {
                        "candidate_id": "rt_suffix_added",
                        "truth_best_truth_kmer_transcript": "tx_right",
                        "record_idx": "0",
                        "record_path": "source|rank=1",
                        "component_id": "c1",
                        "side": "suffix",
                        "status": "support_rejected",
                        "compatible_support": "2",
                        "trimmed_extension_bases": "3",
                        "extension_bases": "3",
                        "candidate_sequence": "AAACCCTTT",
                        "truth_class": "truth_supported",
                        "truth_status": "truth_contained",
                        "truth_novel_kmers": "0",
                        "truth_best_truth_kmer_coverage": "0.84",
                    },
                ],
            )

            subprocess.run(
                [
                    "python3",
                    str(SCRIPT),
                    "--per-transcript",
                    str(per_tx),
                    "--candidate-records",
                    str(records),
                    "--out",
                    str(out),
                    "--details-out",
                    str(details),
                    "--replay-candidates-out",
                    str(replay),
                    "--component-fasta",
                    str(component),
                    "--resolve-record-idx-by-path",
                    "--truth-fasta",
                    str(truth),
                    "-k",
                    "2",
                ],
                check=True,
            )

            row = read_tsv(out)[0]
            self.assertEqual(row["expected_side_replay_candidate_rows"], "1")
            self.assertEqual(row["expected_side_replay_extension_candidate_rows"], "1")
            self.assertEqual(row["expected_side_replay_post_apply_contained_rows"], "1")
            self.assertEqual(row["max_replay_post_apply_source_overhang_bases"], "2")
            self.assertEqual(
                row["max_replay_post_apply_overhang_truth_kmer_fraction"],
                "1.000000",
            )
            self.assertEqual(row["min_replay_post_apply_truth_left_gap_bases"], "3")
            self.assertEqual(row["min_replay_post_apply_truth_right_gap_bases"], "2")
            detail = read_tsv(details)[0]
            self.assertIn(
                "candidate_contained_by_source:1",
                detail["replay_candidate_relation_counts"],
            )
            self.assertEqual(
                detail["best_replay_extension_candidate_id"],
                "rt_suffix_added",
            )
            replay_rows = read_tsv(replay)
            self.assertEqual(len(replay_rows), 1)
            self.assertEqual(replay_rows[0]["candidate_id"], "rt_suffix_added")
            self.assertEqual(
                replay_rows[0]["replay_candidate_sequence_relation"],
                "suffix_added",
            )
            self.assertEqual(
                replay_rows[0]["replay_candidate_sequence_added_bases"],
                "3",
            )
            self.assertEqual(
                replay_rows[0]["replay_candidate_source_overhang_bases"],
                "0",
            )
            self.assertEqual(replay_rows[0]["replay_source_truth_left_gap_bases"], "3")
            self.assertEqual(replay_rows[0]["replay_source_truth_right_gap_bases"], "2")

            replay_with_contained = root / "replay_with_contained.tsv"
            subprocess.run(
                [
                    "python3",
                    str(SCRIPT),
                    "--per-transcript",
                    str(per_tx),
                    "--candidate-records",
                    str(records),
                    "--out",
                    str(root / "summary_with_contained.tsv"),
                    "--replay-candidates-out",
                    str(replay_with_contained),
                    "--component-fasta",
                    str(component),
                    "--resolve-record-idx-by-path",
                    "--truth-fasta",
                    str(truth),
                    "-k",
                    "2",
                    "--include-post-apply-contained",
                ],
                check=True,
            )
            replay_rows = {
                row["candidate_id"]: row for row in read_tsv(replay_with_contained)
            }
            self.assertEqual(
                set(replay_rows),
                {"rt_suffix_added", "rt_suffix_contained"},
            )
            self.assertEqual(
                replay_rows["rt_suffix_contained"][
                    "replay_candidate_sequence_relation"
                ],
                "candidate_contained_by_source",
            )


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


if __name__ == "__main__":
    unittest.main()
