from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from bench import representative_expression as rexp


class RepresentativeExpressionTests(TestCase):
    def test_rank_within_frozen_groups_and_keep_orf_or_length_boundary(self):
        lengths = {"a": 650, "b": 600, "c": 600, "d": 450, "e": 500, "f": 449, "g": 450}
        mapping = {
            k: {"representative": rep, "orf_aa": aa}
            for k, rep, aa in zip(
                lengths, "aaaeeee", [200, 180, 179, 0, 0, 0, 0], strict=True
            )
        }
        tpm = {"a": 1, "b": 10, "c": 11, "d": 2, "e": 1, "f": 12, "g": 2}
        sets = rexp.choose(lengths, mapping, tpm)
        self.assertEqual(sets["longest_orf"], {"a", "e"})
        self.assertEqual(sets["highest_expression"], {"c", "f"})
        self.assertEqual(sets["balanced"], {"b", "d"})
        self.assertTrue(
            all(
                ids == {"a", "e"}
                for ids in rexp.choose(
                    lengths, mapping, dict.fromkeys(lengths, 0)
                ).values()
            )
        )
        with self.assertRaises(ValueError):
            rexp.choose(lengths, mapping, dict(tpm, a=float("nan")))
        mapping["a"]["representative"] = "c"
        with self.assertRaises(ValueError):
            rexp.choose(lengths, mapping, tpm)

    def test_one_gene_can_only_be_recovered_once(self):
        with TemporaryDirectory() as tmp:
            gff = Path(tmp) / "ref.gff"
            gff.write_text(
                "".join(
                    f"chr\ts\tmRNA\t1\t300\t.\t+\t.\ttranscript_id={tx};Dbxref=GenBank:{tx},GeneID:{gene}\n"
                    for tx, gene in [("u", 4), ("v", 4), ("w", 5), ("w", 6), ("z", 1)]
                )
            )
            genes = rexp.read_genes(gff, {"u", "v", "w"})
            self.assertEqual(genes, {"u": "4", "v": "4"})
            paf = Path(tmp) / "rna.paf"
            paf.write_text(
                "a\t300\t0\t300\t+\tu\t300\t0\t300\t300\t300\t60\n"
                + "b\t300\t0\t300\t+\tv\t300\t0\t300\t300\t300\t60\n"
            )
            lengths = {"a": 300, "b": 300}
            hits = rexp.output.collect_hits(lengths, paf, set(genes), set(genes))
            row = rexp.score(
                lengths,
                {key: {"orf_aa": 0} for key in lengths},
                {"a": 0, "b": 1},
                {"longest_orf": set(lengths)},
                hits,
                genes,
                set(genes),
            )["longest_orf"]
            self.assertEqual((row["recovered"], row["genes"]), (2, 1))
