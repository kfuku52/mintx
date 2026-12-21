from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import evaluate_real_rnaseq_assemblies as evaluate


class RealRnaseqEvaluationTests(unittest.TestCase):
    def test_exact_containment_matches_direct_substring_search(self) -> None:
        rng = random.Random(318)
        prefix = "A" * 24
        families = [
            [],
            [""],
            ["", "N", "ACGTN", "ACGTN"],
            ["AA", "AA", "TT", "CC"],
            [prefix, prefix + "T", prefix + "G", "C" + prefix * 3 + "T"],
        ]
        for _ in range(30):
            parents = ["".join(rng.choices("ACGTN", k=120)) for _ in range(8)]
            fragments = []
            for parent in parents:
                start = rng.randrange(40)
                child = parent[start : start + 72]
                fragments.extend([child, child[-24:], child[8:48], child[:24] + "A" * 24])
            family = parents + fragments + parents[:2]
            rng.shuffle(family)
            families.append(family)
        for records in families:
            counts = collections.Counter(records)
            expected = {
                seq for seq in counts
                if any(len(seq) < len(other) and seq in other for other in counts)
            }
            self.assertEqual(evaluate.exact_contained_sequences(counts), expected)

    def test_contained_copies_are_counted_separately_from_exact_duplicates(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            fasta = Path(root) / "assembly.fa"
            parent = "G" + "AC" * 30
            child = parent[-24:]
            records = [child, parent, child, parent, "T" * 24]
            fasta.write_text("".join(f">{i}\n{seq}\n" for i, seq in enumerate(records)))
            stats = evaluate.fasta_stats(fasta)
            self.assertEqual(stats["exact_contained_sequences"], "2")
            self.assertEqual(stats["exact_duplicate_sequences"], "2")
            self.assertEqual(stats["nonredundant_sequences"], "2")
            self.assertEqual(stats["redundant_sequence_fraction"], "0.60000000")

    @staticmethod
    def manifest_inputs(root: Path) -> argparse.Namespace:
        inputs = {}
        for name in ("left", "right", "cdna", "genome", "gtf", "quant", "tool"):
            path = root / name
            path.write_text(name)
            inputs[name] = path
        return argparse.Namespace(
            left=inputs["left"], right=inputs["right"],
            reference_cdna=inputs["cdna"], reference_genome=inputs["genome"],
            reference_gtf=inputs["gtf"], salmon_quant=inputs["quant"],
            minimap2=str(inputs["tool"]), bowtie2=str(inputs["tool"]),
            bowtie2_build=str(inputs["tool"]), skip_remap=False,
            skip_reference=False, skip_chimera=False,
        )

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

    def test_refseq_exons_match_quantified_accessions(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            gff = Path(root) / "genomic.gff"
            gff.write_text(
                "ctg\tRefSeq\texon\t101\t150\t.\t-\t.\tParent=rna-XM_1.1;transcript_id=XM_1.1\n"
                "ctg\tRefSeq\texon\t251\t300\t.\t-\t.\ttranscript_id=XM_1.1;Parent=rna-XM_1.1\n"
            )
            annotated, by_transcript = evaluate.read_annotated_junctions(gff)
            self.assertEqual(annotated, {("ctg", 150, 250)})
            self.assertEqual(by_transcript, {"XM_1.1": annotated})
        self.assertEqual(evaluate.annotation_transcript_ids("Parent=rna-t1"), ["rna-t1"])
        self.assertEqual(
            evaluate.annotation_transcript_ids("Parent=t1,t2;transcript_id=t1"), ["t1", "t2"]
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

    def test_forward_only_cached_evaluation_is_invalidated(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            args = self.manifest_inputs(Path(root))
            current = evaluate.evaluation_input_manifest(args)
            historical = dict(current)
            historical["evaluation_schema_version"] = 2
            del historical["alignment_parameters"]
            for key in ("minimap2", "bowtie2", "bowtie2_build"):
                historical[key] = {
                    name: value for name, value in historical[key].items()
                    if name != "sha256"
                }
            row = {
                "status": "ok", "assembly_sha256": "same-assembly",
                "evaluation_signature": evaluate.manifest_signature(historical),
            }
            self.assertFalse(evaluate.cached_row_matches(
                row, assembly_sha256="same-assembly",
                evaluation_signature=evaluate.manifest_signature(current),
            ))

    def test_alignment_configuration_is_bound_into_signature(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            args = self.manifest_inputs(Path(root))
            current = evaluate.evaluation_input_manifest(args)
            forward_only = json.loads(json.dumps(current))
            options = forward_only["alignment_parameters"]["genome"]
            options[options.index("-u") + 1] = "f"
            self.assertNotEqual(
                evaluate.manifest_signature(current),
                evaluate.manifest_signature(forward_only),
            )

    def test_tool_content_changes_signature_with_same_size_and_mtime(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            args = self.manifest_inputs(Path(root))
            executable = Path(args.minimap2)
            stat = executable.stat()
            before = evaluate.manifest_signature(evaluate.evaluation_input_manifest(args))
            executable.write_text("TOOL")
            os.utime(executable, ns=(stat.st_atime_ns, stat.st_mtime_ns))
            self.assertEqual(executable.stat().st_size, stat.st_size)
            self.assertEqual(executable.stat().st_mtime_ns, stat.st_mtime_ns)
            after = evaluate.manifest_signature(evaluate.evaluation_input_manifest(args))
            self.assertNotEqual(before, after)

    def test_live_minimap2_transcript_and_reverse_complement_have_equal_junctions(self) -> None:
        minimap2 = os.environ.get("MINTX_TEST_MINIMAP2") or shutil.which("minimap2")
        if not minimap2:
            self.skipTest("minimap2 absent; set MINTX_TEST_MINIMAP2 to run the live strand fixture")
        with tempfile.TemporaryDirectory() as root:
            root_path = Path(root)
            rng = random.Random(20261013)

            def dna(length: int) -> str:
                return "".join(rng.choice("ACGT") for _ in range(length))

            exons = [dna(400) for _ in range(3)]
            introns = ["GTG" + dna(length - 6) + "TAG" for length in (1000, 1300)]
            genome = dna(300) + exons[0] + introns[0] + exons[1] + introns[1] + exons[2] + dna(300)
            transcript = "".join(exons)
            reverse = transcript.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            assemblies = root_path / "assemblies"
            assemblies.mkdir()
            for name, sequence in (("forward", transcript), ("reverse", reverse)):
                (assemblies / f"{name}.fa").write_text(f">{name}\n{sequence}\n")
            cdna, genome_path = root_path / "cdna.fa", root_path / "genome.fa"
            cdna.write_text(f">txToy\n{transcript}\n")
            genome_path.write_text(f">chrToy\n{genome}\n")
            gtf, quant = root_path / "annotation.gtf", root_path / "quant.sf"
            gtf.write_text("".join(
                f'chrToy\ttest\texon\t{start}\t{end}\t.\t+\t.\tgene_id "geneToy"; transcript_id "txToy";\n'
                for start, end in ((301, 700), (1701, 2100), (3401, 3800))
            ))
            quant.write_text("Name\tTPM\ntxToy\t10\n")
            left, right = root_path / "left.fastq", root_path / "right.fastq"
            for path in (left, right):
                path.write_text("@toy\nACGT\n+\nIIII\n")
            argv = [
                "evaluate", "--root", str(root_path), "--left", str(left),
                "--right", str(right), "--reference-cdna", str(cdna),
                "--reference-genome", str(genome_path), "--reference-gtf", str(gtf),
                "--salmon-quant", str(quant), "--minimap2", minimap2,
                "--threads", "2", "--skip-remap",
            ]
            with patch.object(sys, "argv", argv):
                self.assertEqual(evaluate.main(), 0)
            with (root_path / "metrics/assembly_quality.tsv").open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual({row["tool"] for row in rows}, {"forward", "reverse"})
            for row in rows:
                self.assertEqual(row["assembly_splice_junctions"], "2", row)
                self.assertEqual(row["splice_junction_precision"], "1.00000000", row)
                self.assertEqual(row["expressed_splice_junction_recall"], "1.00000000", row)
                self.assertEqual(row["reference_bidirectional_90_recovered"], "1", row)
            for name in ("forward", "reverse"):
                indexed = root_path / "tmp/evaluation" / f"{name}.to-genome.paf"
                direct = root_path / f"{name}.direct.paf"
                direct_log = root_path / f"{name}.direct.log"
                evaluate.run_to_file(
                    [minimap2, *evaluate.GENOME_ALIGNMENT_OPTIONS, "-t", "2", str(genome_path), str(assemblies / f"{name}.fa")],
                    direct, direct_log,
                )
                self.assertEqual(indexed.read_text(), direct.read_text())
                indexed_log = root_path / "logs/evaluation" / f"{name}.to-genome.log"
                self.assertNotIn("overridden", indexed_log.read_text())
                self.assertNotIn("overridden", direct_log.read_text())
                annotated, by_transcript = evaluate.read_annotated_junctions(gtf)
                self.assertEqual(evaluate.splice_junction_metrics(indexed, annotated, by_transcript, {"txToy"}),
                                 evaluate.splice_junction_metrics(direct, annotated, by_transcript, {"txToy"}))
                self.assertEqual(evaluate.chimera_metrics(indexed, 1), evaluate.chimera_metrics(direct, 1))

    def index_cache_fixture(self, root: Path) -> tuple[Path, list[str]]:
        (root / "assemblies").mkdir()
        (root / "assemblies/tool.fa").write_text(">query\n" + "ACGT" * 125 + "\n")
        for name in ("left", "right", "cdna", "genome"):
            (root / name).write_text(">reference gene:g\n" + "ACGT" * 125 + "\n")
        executable = root / "builder"
        executable.write_text("AAAA")
        return executable, ["evaluate", "--root", str(root), "--left", str(root / "left"),
            "--right", str(root / "right"), "--reference-cdna", str(root / "cdna"),
            "--reference-genome", str(root / "genome"), "--minimap2", str(executable),
            "--bowtie2", str(executable), "--bowtie2-build", str(executable), "--skip-remap", "--skip-reference"]

    def test_genome_index_rebuilds_for_changed_builder_and_reuses_when_unchanged(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            executable, argv = self.index_cache_fixture(root)
            stamp = executable.stat()
            built, queried = [], []

            def build(command, log):
                path = Path(command[command.index("-d") + 1])
                path.write_text(executable.read_text())
                self.assertEqual(command[1:4], ["-x", "splice:hq", "-d"])
                built.append(path)

            def align(command, destination, log):
                index = Path(command[-2])
                queried.append((index, index.read_text()))
                Path(destination).write_text("")

            with patch.object(sys, "argv", argv), patch.object(evaluate, "run_checked", side_effect=build), patch.object(evaluate, "run_to_file", side_effect=align):
                evaluate.main()
                executable.write_text("BBBB")
                os.utime(executable, ns=(stamp.st_atime_ns, stamp.st_mtime_ns))
                evaluate.main()
                evaluate.main()
            self.assertEqual(len(built), 2)
            self.assertEqual([contents for _, contents in queried], ["AAAA", "BBBB"])
            self.assertNotEqual(queried[0][0], queried[1][0])
            self.assertTrue(all(not path.exists() for path in built))

    def test_failed_index_build_does_not_publish_or_reuse_partial_bytes(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            _, argv = self.index_cache_fixture(root)
            attempts = []

            def build(command, log):
                path = Path(command[command.index("-d") + 1])
                path.write_text("partial" if not attempts else "complete")
                attempts.append(path)
                if len(attempts) == 1:
                    raise subprocess.CalledProcessError(1, command)

            def align(command, destination, log):
                self.assertEqual(Path(command[-2]).read_text(), "complete")
                Path(destination).write_text("")

            with patch.object(sys, "argv", argv), patch.object(evaluate, "run_checked", side_effect=build), patch.object(evaluate, "run_to_file", side_effect=align):
                with self.assertRaises(subprocess.CalledProcessError):
                    evaluate.main()
                self.assertEqual(list((root / "tmp/evaluation").glob("genome.*.mmi")), [])
                self.assertTrue(all(not path.exists() for path in attempts))
                evaluate.main()
            self.assertEqual(len(attempts), 2)

    def test_genome_index_key_binds_full_genome_builder_and_creation_options(self) -> None:
        with tempfile.TemporaryDirectory() as root:
            args = self.manifest_inputs(Path(root))
            manifest = evaluate.evaluation_input_manifest(args)
            self.assertEqual(manifest["evaluation_schema_version"], 5)
            before = evaluate.genome_index_signature(manifest)
            manifest["alignment_parameters"]["genome"] = ["different-query-mode"]
            self.assertEqual(before, evaluate.genome_index_signature(manifest))
            manifest["alignment_parameters"]["genome_index"] = ["-x", "splice", "-d"]
            self.assertNotEqual(before, evaluate.genome_index_signature(manifest))
            manifest = evaluate.evaluation_input_manifest(args)
            manifest["reference_genome"]["sha256"] = manifest["reference_genome"]["sha256"][:16] + "0" * 48
            self.assertNotEqual(before, evaluate.genome_index_signature(manifest))
            manifest = evaluate.evaluation_input_manifest(args)
            manifest["minimap2"]["sha256"] = "0" * 64
            self.assertNotEqual(before, evaluate.genome_index_signature(manifest))


if __name__ == "__main__":
    unittest.main()
