import importlib.util
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
from unittest import mock


SCRIPT = Path(__file__).with_name("run_mintx_multik.py")


def load_module():
    spec = importlib.util.spec_from_file_location("run_mintx_multik", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class MultiKConsensusTests(unittest.TestCase):
    def test_paired_run_explicitly_enables_guarded_evidence_rescue(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as directory:
            args = SimpleNamespace(
                mintx_bin="mintx",
                left="left.fq",
                right="right.fq",
                min_count=4,
                min_len=200,
                counter="bucket",
                buckets=16,
                unitig_provider="native",
                ggcat_bin="ggcat",
                ggcat_memory_gb=1.0,
                ggcat_threads=1,
                component_preset="default",
                revcomp_left=False,
                revcomp_right=True,
                assembler_arg=[],
            )
            with mock.patch.object(module.subprocess, "run") as run:
                run.return_value.returncode = 0
                module.run_mintx(args, Path(directory), 25)

            command = run.call_args.args[0]
            self.assertIn("--continuous-full-evidence-rescue", command)

    def test_explicit_rescue_disable_overrides_paired_default(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as directory:
            args = SimpleNamespace(
                mintx_bin="mintx",
                left="left.fq",
                right="right.fq",
                min_count=4,
                min_len=200,
                counter="bucket",
                buckets=16,
                unitig_provider="native",
                ggcat_bin="ggcat",
                ggcat_memory_gb=1.0,
                ggcat_threads=1,
                component_preset="default",
                revcomp_left=False,
                revcomp_right=False,
                assembler_arg=["--no-continuous-full-evidence-rescue"],
            )
            with mock.patch.object(module.subprocess, "run") as run:
                run.return_value.returncode = 0
                module.run_mintx(args, Path(directory), 25)

            command = run.call_args.args[0]
            self.assertNotIn("--continuous-full-evidence-rescue", command)
            self.assertIn("--no-continuous-full-evidence-rescue", command)

    def test_k_values_are_sorted_and_deduplicated(self) -> None:
        module = load_module()
        self.assertEqual(
            module.parse_positive_ints("31,19,25,19", "--k-values"),
            [19, 25, 31],
        )

    def test_exact_containment_provides_independent_k_support(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            k19 = root / "k19.fa"
            k25 = root / "k25.fa"
            k31 = root / "k31.fa"
            k19.write_text(">short\nAACCGG\n")
            k25.write_text(">long\nTTAACCGGAA\n")
            k31.write_text(">other\nCCCCCC\n")

            module = load_module()
            evidence, counts = module.collect_cross_k_consensus(
                {19: k19, 25: k25, 31: k31}
            )
            by_sequence = {item.sequence: item for item in evidence}

            self.assertEqual(by_sequence["AACCGG"].related_k, {19, 25})
            self.assertEqual(by_sequence["TTAACCGGAA"].related_k, {19, 25})
            self.assertEqual(by_sequence["CCCCCC"].related_k, {31})
            self.assertEqual(counts["input_records"], 3)
            self.assertEqual(counts["containment_relations"], 1)

    def test_exact_duplicates_count_each_k_once(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            paths = {}
            for k in (19, 21, 25):
                path = root / f"k{k}.fa"
                path.write_text(">one\nAACCGG\n>duplicate\nAACCGG\n")
                paths[k] = path

            module = load_module()
            evidence, counts = module.collect_cross_k_consensus(paths)

            self.assertEqual(len(evidence), 1)
            self.assertEqual(evidence[0].direct_k, {19, 21, 25})
            self.assertEqual(evidence[0].consensus_support, 3)
            self.assertEqual(counts["exact_duplicate_records"], 5)

    def test_collect_consensus_preserves_source_header(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "k25.fa"
            path.write_text(
                ">candidate read_thread_path=1 path_min_thread_support=7\nAACCGG\n"
            )
            module = load_module()

            evidence, _ = module.collect_cross_k_consensus({25: path})

            self.assertEqual(
                evidence[0].source_header,
                "candidate read_thread_path=1 path_min_thread_support=7",
            )

    def test_containment_tree_compaction_keeps_only_near_boundary_chain(self) -> None:
        module = load_module()

        def evidence(sequence: str):
            return module.SequenceEvidence(sequence=sequence, name=sequence)

        root = evidence("A" * 100)
        near = evidence("A" * 93)
        deep_near = evidence("A" * 87)
        distant = evidence("A" * 80)
        independent = evidence("C" * 70)

        compacted = module.compact_containment_tree(
            [distant, root, independent, deep_near, near],
            min_parent_ratio=0.925,
        )

        self.assertEqual(
            [item.sequence for item in compacted],
            [root.sequence, near.sequence, deep_near.sequence, independent.sequence],
        )

    def test_containment_tree_rejection_stops_descendant_rescue(self) -> None:
        module = load_module()

        def evidence(sequence: str):
            return module.SequenceEvidence(sequence=sequence, name=sequence)

        root = evidence("G" * 100)
        rejected = evidence("G" * 90)
        close_to_rejected = evidence("G" * 84)

        compacted = module.compact_containment_tree(
            [close_to_rejected, rejected, root],
            min_parent_ratio=0.925,
        )

        self.assertEqual([item.sequence for item in compacted], [root.sequence])

    def test_maximal_exact_keeps_only_longest_containers(self) -> None:
        module = load_module()

        def evidence(sequence: str):
            return module.SequenceEvidence(sequence=sequence, name=sequence)

        root = evidence("T" * 100)
        contained = evidence("T" * 99)
        independent = evidence("A" * 80)

        compacted = module.compact_maximal_exact([contained, independent, root])

        self.assertEqual(
            [item.sequence for item in compacted],
            [root.sequence, independent.sequence],
        )

    def test_evidence_path_cover_prefers_shortest_equally_supported_near_path(self) -> None:
        module = load_module()

        def evidence(sequence: str, support: int):
            item = module.SequenceEvidence(sequence=sequence, name=sequence)
            item.related_k.update(range(support))
            return item

        root = evidence("T" * 100, 4)
        near = evidence("T" * 90, 4)
        too_distant = evidence("T" * 79, 4)
        independent = evidence("A" * 80, 2)

        compacted = module.compact_evidence_path_cover(
            [too_distant, independent, root, near],
            max_terminal_trim=20,
        )

        self.assertEqual(
            [item.sequence for item in compacted],
            [near.sequence, independent.sequence],
        )

    def test_evidence_path_cover_keeps_better_supported_root(self) -> None:
        module = load_module()

        root = module.SequenceEvidence(sequence="C" * 100, name="root")
        root.related_k.update(range(4))
        child = module.SequenceEvidence(sequence="C" * 95, name="child")
        child.related_k.update(range(3))

        compacted = module.compact_evidence_path_cover(
            [child, root],
            max_terminal_trim=20,
        )

        self.assertEqual([item.sequence for item in compacted], [root.sequence])

    def test_residual_cover_keeps_one_supported_independent_k_path(self) -> None:
        module = load_module()

        root = module.SequenceEvidence(sequence="G" * 100, name="root")
        root.direct_k.add(31)
        root.related_k.update((19, 21, 31))
        primary = module.SequenceEvidence(sequence="G" * 90, name="primary")
        primary.direct_k.update((19, 21))
        primary.related_k.update((19, 21, 25, 31))
        same_signature = module.SequenceEvidence(
            sequence="G" * 95, name="same_signature"
        )
        same_signature.direct_k.update((19, 21))
        same_signature.related_k.update((19, 21, 25, 31))

        compacted = module.compact_evidence_residual_cover(
            [same_signature, root, primary],
            primary_max_terminal_trim=20,
            residual_max_terminal_trim=75,
            residual_max_support_gap=1,
        )

        self.assertEqual(
            [item.sequence for item in compacted],
            [root.sequence, primary.sequence],
        )

    def test_residual_cover_rejects_weak_independent_k_path(self) -> None:
        module = load_module()

        root = module.SequenceEvidence(sequence="C" * 100, name="root")
        root.direct_k.add(31)
        root.related_k.update((19, 31))
        primary = module.SequenceEvidence(sequence="C" * 90, name="primary")
        primary.direct_k.update((19, 21))
        primary.related_k.update((19, 21, 25, 31))

        compacted = module.compact_evidence_residual_cover(
            [root, primary],
            primary_max_terminal_trim=20,
            residual_max_terminal_trim=75,
            residual_max_support_gap=1,
        )

        self.assertEqual([item.sequence for item in compacted], [primary.sequence])

    def test_internal_isoform_cover_rescues_one_buried_independent_path(self) -> None:
        module = load_module()

        root = module.SequenceEvidence(
            sequence="A" * 120 + "C" * 600 + "G" * 180,
            name="root",
            direct_k={41},
            related_k={19, 41},
        )
        buried = module.SequenceEvidence(
            sequence="C" * 600,
            name="buried",
            direct_k={19},
            related_k={19, 41},
        )
        terminal = module.SequenceEvidence(
            sequence="A" * 120 + "C" * 600,
            name="terminal",
            direct_k={19},
            related_k={19, 41},
        )

        compacted = module.compact_internal_isoform_cover(
            [root, buried, terminal],
            primary_max_terminal_trim=20,
            min_isoform_len=550,
            min_terminal_trim=100,
            max_support_gap=0,
        )

        self.assertEqual(
            [item.sequence for item in compacted],
            [root.sequence, buried.sequence],
        )

    def test_internal_isoform_cover_rejects_weak_or_short_paths(self) -> None:
        module = load_module()

        root = module.SequenceEvidence(
            sequence="A" * 150 + "C" * 600 + "G" * 150,
            name="root",
            direct_k={41},
            related_k={19, 41, 49},
        )
        weak = module.SequenceEvidence(
            sequence="C" * 600,
            name="weak",
            direct_k={19},
            related_k={19},
        )
        short = module.SequenceEvidence(
            sequence="C" * 500,
            name="short",
            direct_k={19},
            related_k={19, 41, 49},
        )

        compacted = module.compact_internal_isoform_cover(
            [root, weak, short],
            primary_max_terminal_trim=20,
            min_isoform_len=550,
            min_terminal_trim=100,
            max_support_gap=1,
        )

        self.assertEqual([item.sequence for item in compacted], [root.sequence])

    def test_read_rescue_guard_rejects_one_internal_kmer_island(self) -> None:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            left = root / "reads.fq"
            left.write_text("@r1\n" + "A" * 40 + "\n+\n" + "I" * 40 + "\n")
            module = load_module()

            base = module.SequenceEvidence(sequence="A" * 60, name="base")
            base.direct_k.update((19, 25))
            base.related_k.update((19, 25))
            internal = module.SequenceEvidence(
                sequence="A" * 20 + "C" + "A" * 39,
                name="k31|internal",
                source_header=(
                    "internal read_thread_path=1 path_min_thread_support=100"
                ),
            )
            internal.direct_k.add(31)
            internal.related_k.add(31)
            terminal = module.SequenceEvidence(
                sequence="C" + "A" * 59,
                name="k31|terminal",
                source_header=(
                    "terminal read_thread_path=1 path_min_thread_support=100"
                ),
            )
            terminal.direct_k.add(31)
            terminal.related_k.add(31)

            compacted, metrics = module.compact_evidence_read_rescue_cover(
                [base],
                [base, internal, terminal],
                left,
                None,
                base_primary_max_terminal_trim=20,
                base_residual_max_terminal_trim=75,
                final_residual_max_terminal_trim=50,
                residual_max_support_gap=1,
                min_len=1,
                marker_k=3,
                bic_multiplier=0.1,
                island_max_novel_kmers=3,
                output_profile="uncompressed",
            )

            sequences = {item.sequence for item in compacted}
            self.assertIn(base.sequence, sequences)
            self.assertIn(terminal.sequence, sequences)
            self.assertNotIn(internal.sequence, sequences)
            self.assertEqual(metrics["rescue_selected"], 1)

    def test_compact_read_rescue_output_collapses_reverse_terminal_twins(self) -> None:
        module = load_module()
        core = "ACGTTGCA" * 80
        first = module.SequenceEvidence(sequence="AAAA" + core, name="first")
        first.related_k.update((19, 21))
        second = module.SequenceEvidence(
            sequence=module.canonical("TTTT" + core.translate(module.DNA_COMPLEMENT)[::-1]),
            name="second",
        )
        second.related_k.update((19, 21))

        compacted = module.compact_read_rescue_output([first, second], "compact")

        self.assertEqual(len(compacted), 1)

    def test_max_recall_output_profile_protects_long_support_sentinel(self) -> None:
        module = load_module()
        core = "ACGTCAGT" * 85
        strong = module.SequenceEvidence(sequence="AAAA" + core, name="strong")
        strong.related_k.update((19, 21, 25, 31))
        sentinel = module.SequenceEvidence(sequence=core + "TTTT", name="sentinel")
        sentinel.related_k.add(19)

        compact = module.compact_read_rescue_output([strong, sentinel], "compact")
        protected = module.compact_read_rescue_output(
            [strong, sentinel], "max-recall"
        )

        self.assertEqual(len(compact), 1)
        self.assertEqual(len(protected), 2)

    def test_standard_output_profile_uses_cardinality_policy(self) -> None:
        module = load_module()
        core = "ACGTCAGT" * 125
        strong = module.SequenceEvidence(sequence=core, name="strong")
        strong.related_k.update((19, 21, 25, 31))
        near = list(core)
        near[100] = "A" if near[100] != "A" else "C"
        near[700] = "A" if near[700] != "A" else "C"
        near = module.SequenceEvidence(sequence="".join(near), name="near")
        near.related_k.update((19, 21, 25, 31))

        compact = module.compact_read_rescue_output([strong, near], "compact")
        standard = module.compact_read_rescue_output([strong, near], "standard")

        self.assertEqual(len(compact), 2)
        self.assertEqual(len(standard), 1)

    def test_reciprocal_best_overlap_stitches_cross_k_chain(self) -> None:
        module = load_module()
        records = [
            module.SequenceEvidence(
                sequence="AAAACCCC", name="left", direct_k={19}, related_k={19}
            ),
            module.SequenceEvidence(
                sequence="CCCCGGGG", name="middle", direct_k={25}, related_k={25}
            ),
            module.SequenceEvidence(
                sequence="GGGGTTTT", name="right", direct_k={31}, related_k={31}
            ),
        ]

        stitched = module.reciprocal_best_overlap_stitches(
            records,
            min_overlap=4,
            max_rounds=2,
            max_prefix_fanout=4,
        )

        self.assertEqual(len(stitched), 1)
        self.assertEqual(stitched[0].sequence, "AAAACCCCGGGGTTTT")
        self.assertEqual(stitched[0].direct_k, {19, 25, 31})
        self.assertIn("cross_k_overlap_stitch=1", stitched[0].source_header)


if __name__ == "__main__":
    unittest.main()
