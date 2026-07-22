from __future__ import annotations

import argparse
import tempfile
import unittest
from pathlib import Path

from bench import evaluate_real_rnaseq_assemblies as evaluate


class RealRnaseqEvaluationTests(unittest.TestCase):
    def test_annotated_splice_junction_precision_and_recall(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            gtf = root_path / "annotation.gtf"
            gtf.write_text(
                'chr1\tsrc\texon\t101\t150\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
                'chr1\tsrc\texon\t251\t300\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
            )
            paf = root_path / "assembly.paf"
            paf.write_text(
                "q1\t100\t0\t100\t+\tchr1\t1000\t100\t300\t100\t100\t60\tcg:Z:50M100N50M\n"
            )
            annotated, by_transcript = evaluate.read_annotated_junctions(gtf)
            self.assertEqual(annotated, {("chr1", 150, 250)})
            metrics = evaluate.splice_junction_metrics(
                paf, annotated, by_transcript, {"t1"}
            )
            self.assertEqual(metrics["splice_junction_precision"], "1.00000000")
            self.assertEqual(metrics["expressed_splice_junction_recall"], "1.00000000")

    def test_gff3_parent_transcript_is_supported(self) -> None:
        self.assertEqual(
            evaluate.annotation_transcript_ids("ID=exon:1;Parent=transcript:t1,t2"),
            ["t1", "t2"],
        )

    def test_chimera_diagnostics_include_incompatible_alignment_pair(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            paf = root_path / "assembly.paf"
            paf.write_text(
                "q1\t500\t0\t200\t+\tchr1\t1000000\t100\t300\t200\t200\t60\n"
                "q1\t500\t250\t450\t+\tchr2\t1000000\t500\t700\t200\t200\t60\n"
            )
            diagnostics = root_path / "chimera.tsv"
            metrics = evaluate.chimera_metrics(paf, 2, diagnostics)
            self.assertEqual(metrics["chimera_candidate_sequences"], "1")
            text = diagnostics.read_text()
            self.assertIn("q1", text)
            self.assertIn("chr1", text)
            self.assertIn("chr2", text)

    def test_cached_rows_require_matching_assembly_and_evaluation_inputs(self) -> None:
        row = {
            "status": "ok",
            "assembly_sha256": "assembly-a",
            "evaluation_signature": "inputs-a",
        }
        self.assertTrue(
            evaluate.cached_row_matches(
                row,
                assembly_sha256="assembly-a",
                evaluation_signature="inputs-a",
            )
        )
        self.assertFalse(
            evaluate.cached_row_matches(
                row,
                assembly_sha256="assembly-b",
                evaluation_signature="inputs-a",
            )
        )
        self.assertFalse(
            evaluate.cached_row_matches(
                row,
                assembly_sha256="assembly-a",
                evaluation_signature="inputs-b",
            )
        )

    def test_manifest_signature_changes_with_quantification(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            inputs = {}
            for name in ["left", "right", "cdna", "genome", "gtf", "quant"]:
                path = root_path / name
                path.write_text(name)
                inputs[name] = path
            executable = root_path / "tool"
            executable.write_text("tool")
            args = argparse.Namespace(
                left=inputs["left"],
                right=inputs["right"],
                reference_cdna=inputs["cdna"],
                reference_genome=inputs["genome"],
                reference_gtf=inputs["gtf"],
                salmon_quant=inputs["quant"],
                minimap2=str(executable),
                bowtie2=str(executable),
                bowtie2_build=str(executable),
                skip_remap=False,
                skip_reference=False,
                skip_chimera=False,
            )
            before = evaluate.manifest_signature(evaluate.evaluation_input_manifest(args))
            inputs["quant"].write_text("different quant")
            after = evaluate.manifest_signature(evaluate.evaluation_input_manifest(args))
            self.assertNotEqual(before, after)


if __name__ == "__main__":
    unittest.main()
