from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from bench.evaluate_real_rnaseq_assemblies import read_fasta
from bench.long_read_panel import generate


class LongReadPanelTests(TestCase):
    def test_truth_and_controls(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp) / "panel"
            generate(directory, 2, 73)

            def sequences(name):
                return [seq for _, _, seq in read_fasta(directory / f"{name}.fa")]

            truth = sequences("ref")
            self.assertEqual(len(set(truth)), 8)
            self.assertEqual(sequences("single"), truth)
            self.assertEqual(sequences("perfect")[::6], truth)
            self.assertEqual(
                sequences("perfect")[1::6],
                [s.translate(str.maketrans("ACGT", "TGCA"))[::-1] for s in truth],
            )
            self.assertEqual(sequences("partial")[::6], [s[:620] for s in truth])
            self.assertEqual(
                sequences("chimera")[::6],
                [s[:740] + truth[3][1200:] for s in truth[4:]],
            )
            self.assertEqual({len(seq) for seq in sequences("short")}, {100})
            with self.assertRaises(FileExistsError):
                generate(directory, 1, 71)

    def test_withhold_alternative_combinations(self):
        with TemporaryDirectory() as tmp:
            directory = Path(tmp)
            generate(directory / "all", 1, 42)
            generate(directory / "pairs", 1, 42, paired_choices=True)
            all_tx = list(read_fasta(directory / "all/ref.fa"))
            paired = list(read_fasta(directory / "pairs/ref.fa"))
            self.assertEqual(all_tx[:2], paired)
            self.assertEqual(len(paired), 2)
            self.assertEqual(len(all_tx), 4)
