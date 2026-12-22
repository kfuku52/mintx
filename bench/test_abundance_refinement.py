import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from bench import abundance_refinement as ar


class AbundanceTests(TestCase):
    def test_singletons_by_name_and_not_index_or_multi_count(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "classes.gz"
            with gzip.open(path, "wt") as stream:
                stream.write("2\n3\nb\na\n1 0 2\n2 0 1 80\n1 0 3\n")
            self.assertEqual(ar.unique_counts(path, {"a": 200, "b": 300}), {"b": 5})
            with self.assertRaises(ValueError):
                ar.unique_counts(path, {"a": 200, "c": 300})

    def test_reject_invalid_equivalence_classes(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "classes"
            for line in (
                "1 1 4",
                "1 -1 4",
                "2 0 0 5",
                "1 0 -4",
                "1 0 1 4",
                "1 0 4\n1 0 5",
                "",
            ):
                path.write_text(f"1\n1\na\n{line}\n")
                with self.subTest(line=line), self.assertRaises(ValueError):
                    ar.unique_counts(path, {"a": 150})

    def test_require_exact_candidate_join_and_finite_values(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            conf, quant, eq = d / "conf", d / "quant", d / "eq"
            conf.write_text(
                "transcript\tlength\tfragment_bridges\tmean_depth\na\t300\t1\t2.5\n"
            )
            eq.write_text("1\n1\na\n1 0 4\n")
            header = "Name\tLength\tNumReads\tTPM\n"
            line = "a\t300\t4\t10\n"
            quant.write_text(header + line)
            self.assertEqual(
                ar.evidence({"a": 300}, conf, quant, eq)["a"],
                ar.Evidence(300, 2.5, 1, 4, 4, 10),
            )
            for bad in (
                "",
                line * 2,
                line.replace("300", "200"),
                line.replace("10", "nan"),
            ):
                quant.write_text(header + bad)
                with self.assertRaises(ValueError):
                    ar.evidence({"a": 300}, conf, quant, eq)

    def test_control_for_length_and_protect_supported_short_transcripts(self):
        rows = {
            "a": ar.Evidence(275, 1, 0, 0, 0, 0),
            "b": ar.Evidence(275, 1, 0, 0, 20, 30),
            "c": ar.Evidence(150, 1, 1, 0, 0, 0),
        }
        sets = ar.selections(rows, 1)
        self.assertEqual(sets["matched_length"], {"a"})
        self.assertEqual(sets["matched_support"], {"a"})
        self.assertEqual(sets["matched_support_em"], {"b"})
        self.assertEqual(sets["protect_unique"], {"c"})
        self.assertEqual(sets["protect_em"], {"b", "c"})
        with self.assertRaises(ValueError):
            ar.rankings(rows, 4)

    def test_recompute_union_and_matching_for_each_subset(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "rna.paf"
            path.write_text(
                "a\t200\t0\t200\t+\tt\t215\t0\t200\t200\t200\t60\n"
                "b\t200\t0\t200\t+\ts\t300\t0\t200\t200\t200\t60\n"
                "c\t200\t0\t200\t+\ts\t300\t100\t300\t200\t200\t60\n"
            )
            lengths = {"a": 200, "b": 200, "c": 200}
            sets = {"all": set(lengths), "subset": {"b"}}
            results = ar.evaluate(lengths, sets, path, {"s", "t"}, {"s", "t"})
            self.assertEqual(results["all"]["union90"], 2)
            self.assertEqual(results["all"]["recovered"], 1)
            self.assertEqual(results["all"]["recovered95"], 0)
            self.assertEqual(results["subset"]["union90"], 0)
            self.assertEqual(results["subset"]["partial"], 1)
            self.assertEqual(results["subset"]["recovered"], 0)

    def test_native_scores_keep_original_ids_and_break_ties_in_fasta_order(self):
        with TemporaryDirectory() as tmp:
            d = Path(tmp)
            report, quant = d / "audit", d / "counts"
            lengths = {"tx1": 150, "tx2": 150, "tx3": 900}
            header = "candidate\ttranscript\tlength\testimated\tdecision\n"
            rows = (
                "tx3\ttx2\t900\t2\tkeep\n"
                "tx2\ttx1\t150\t2\tunresolved\n"
                "tx1\t.\t150\t1\tweak_short\n"
            )
            report.write_text(header + rows)
            quant.write_text(
                "Name\tLength\tNumReads\ntx1\t150\t4\ntx2\t150\t1\ntx3\t900\t1\n"
            )
            sets = ar.native_selections(lengths, report, quant, 1)
            self.assertEqual(sets["refine"], {"tx2", "tx3"})
            self.assertEqual(sets["same_size_length"], {"tx1", "tx3"})
            self.assertEqual(sets["matched_graph"], {"tx2"})
            self.assertEqual(sets["matched_quant"], {"tx1"})
            self.assertEqual(sets["keep80_graph"], sets["refine"])
            self.assertEqual(
                ar.native_selections(lengths, report, None, None)["refine"],
                sets["refine"],
            )
            for bad in (
                rows.replace("keep", "bad"),
                rows.replace("\t2\tkeep", "\tnan\tkeep"),
            ):
                report.write_text(header + bad)
                with self.assertRaises(ValueError):
                    ar.native_selections(lengths, report, None, None)
