import importlib.util
import sys
import unittest
import tempfile
from pathlib import Path


SCRIPT = Path(__file__).with_name("probe_read_kmer_refill.py")


def load_module():
    spec = importlib.util.spec_from_file_location("probe_read_kmer_refill", SCRIPT)
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class ReadKmerRefillTests(unittest.TestCase):
    def test_canonical_kmers_are_orientation_invariant(self) -> None:
        module = load_module()
        sequence = "AACCGTTAGC"
        reverse = sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        self.assertEqual(
            list(module.canonical_kmers(sequence, 5)),
            list(reversed(list(module.canonical_kmers(reverse, 5)))),
        )

    def test_greedy_selection_uses_marginal_not_duplicate_coverage(self) -> None:
        module = load_module()
        records = [
            module.Record("a", "AAAAACCCCC", "x"),
            module.Record("b", "AAAAACCCCG", "x"),
            module.Record("c", "GATCGTACGA", "x"),
        ]
        all_kmers = {
            kmer
            for record in records
            for kmer in module.canonical_kmers(record.sequence, 5)
        }
        uncovered = module.collections.Counter({kmer: 1 for kmer in all_kmers})

        selected, _ = module.greedy_select(
            records, uncovered, k=5, max_records=2
        )

        self.assertEqual(selected[0].header, "a")
        self.assertEqual(selected[1].header, "c")

    def test_sam_filter_selects_only_unmapped_primary_mates(self) -> None:
        module = load_module()
        with tempfile.TemporaryDirectory() as directory:
            sam = Path(directory) / "reads.sam"
            sam.write_text(
                "@HD\tVN:1.0\n"
                "pair1\t69\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
                "pair1\t137\tref\t1\t42\t4M\t*\t0\t0\tACGT\tIIII\n"
                "pair2\t133\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
                "pair2\t389\t*\t0\t0\t*\t*\t0\t0\tACGT\tIIII\n"
            )

            self.assertEqual(
                module.unmapped_mates_from_sam(sam),
                {("pair1", 1), ("pair2", 2)},
            )
            self.assertEqual(
                module.mapped_reference_counts_from_sam(sam),
                module.collections.Counter({"ref": 1}),
            )
            self.assertEqual(module.mapped_mates_from_sam(sam), {("pair1", 2)})

    def test_direct_mate_cover_prefers_complementary_candidate(self) -> None:
        module = load_module()
        candidates = [
            module.Record("a", "AAAAA", "x"),
            module.Record("b", "CCCCC", "x"),
            module.Record("c", "GGGGG", "x"),
        ]
        covers = {
            "a": {("p1", 1), ("p2", 1)},
            "b": {("p1", 1), ("p2", 1)},
            "c": {("p3", 1)},
        }

        selected, _ = module.greedy_select_mate_cover(
            candidates,
            covers,
            set(),
            max_records=2,
            partner_mapped_weight=2,
        )

        self.assertEqual(selected[0].header, "a")
        self.assertEqual(selected[1].header, "c")

    def test_pair_completion_bonus_prefers_both_mates(self) -> None:
        module = load_module()
        candidates = [
            module.Record("single", "AAAAA", "x"),
            module.Record("pair", "CCCCC", "x"),
        ]
        covers = {
            "single": {("p1", 1), ("p2", 1), ("p3", 1)},
            "pair": {("p4", 1), ("p4", 2)},
        }

        selected, _ = module.greedy_select_mate_cover(
            candidates,
            covers,
            set(),
            max_records=1,
            partner_mapped_weight=1,
            pair_completion_bonus=2,
        )

        self.assertEqual(selected[0].header, "pair")

    def test_pair_completion_bonus_activates_after_first_mate(self) -> None:
        module = load_module()
        candidates = [
            module.Record("first", "AAAAA", "x"),
            module.Record("second", "CCCCC", "x"),
            module.Record("unpaired", "GGGGG", "x"),
        ]
        covers = {
            "first": {("p1", 1), ("p2", 1)},
            "second": {("p1", 2)},
            "unpaired": {("p3", 1), ("p4", 1)},
        }

        selected, _ = module.greedy_select_mate_cover(
            candidates,
            covers,
            set(),
            max_records=2,
            partner_mapped_weight=1,
            pair_completion_bonus=3,
        )

        self.assertEqual([record.header for record in selected], ["first", "second"])

    def test_contained_baseline_replacement_preserves_container(self) -> None:
        module = load_module()
        baseline = [
            module.Record("base_a", "AAAACCCC", "base"),
            module.Record("base_b", "GGGGTTTT", "base"),
        ]
        candidates = [
            module.Record("extend_a", "TTAAAACCCCGG", "candidate"),
            module.Record("unmapped_b", "AAGGGGTTTTCC", "candidate"),
        ]
        covers = {"extend_a": {("pair", 1)}}

        remaining, replacements, covered, rows = (
            module.select_contained_baseline_replacements(
                baseline,
                candidates,
                covers,
                min_added_bases=2,
                max_added_bases=10,
                max_contained_baselines=1,
                mode="shortest",
            )
        )

        self.assertEqual([record.header for record in remaining], ["base_b"])
        self.assertEqual([record.header for record in replacements], ["extend_a"])
        self.assertEqual(covered, {("pair", 1)})
        self.assertEqual(rows[0]["replacement_baselines"], "1")


if __name__ == "__main__":
    unittest.main()
