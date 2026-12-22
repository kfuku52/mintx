from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase

from bench import transcript_output as output


class TranscriptOutputTests(TestCase):
    def test_limits_include_unaligned_and_keep_input_order_at_ties(self):
        ids = output.limits({"a": 101, "z": 200, "b": 200, "c": 250}, 2, 560)
        self.assertEqual(ids["by_records"], {"c", "z"})
        self.assertEqual(ids["by_bases"], {"c", "z"})
        self.assertEqual(ids["at_least_200"], {"c", "b", "z"})
        self.assertEqual(output.limits({"a": 100}, 0, 100)["by_bases"], {"a"})
        with self.assertRaises(ValueError):
            output.limits({}, -1, 0)

    def test_recompute_matching_count_fragments_once_and_merge_overlapping_spans(self):
        with TemporaryDirectory() as tmp:
            paf = Path(tmp) / "a.paf"
            paf.write_text(
                "x\t200\t0\t200\t+\tt1\t200\t0\t200\t190\t200\t60\n"
                "x\t200\t0\t200\t+\tt2\t200\t0\t200\t200\t200\t0\n"
                "y\t200\t0\t200\t-\tt1\t200\t0\t200\t200\t200\t60\n"
                "y\t200\t0\t200\t-\tt3\t300\t0\t200\t200\t200\t0\n"
                "f\t100\t0\t100\t+\tt3\t300\t170\t270\t100\t100\t60\n"
                "f\t100\t0\t100\t+\tt3\t300\t170\t270\t100\t100\t0\n"
                "g\t100\t0\t100\t+\torg\t100\t0\t100\t100\t100\t60\n"
                "h\t100\t0\t100\t+\torg\t100\t0\t100\t100\t100\t60\n"
                "h\t100\t0\t100\t+\tt4\t300\t0\t100\t100\t100\t0\n"
            )
            lens = {"u": 300, "x": 200, "y": 200, "f": 100, "g": 100, "h": 100}
            ts = {"t1", "t2", "t3"}
            info = output.analyze(lens, paf, ts | {"t4"}, ts, 2, 700)
            self.assertEqual(info["partial"], 1)
            self.assertEqual(info["union_recovered"], 3)
            self.assertEqual(
                output.covered_bases([(170, 270), (0, 200), (0, 100)]), 270
            )
            sets = info["subsets"]
            self.assertEqual(sets["all"]["one_to_one"], 2)
            self.assertEqual(sets["by_records"]["one_to_one"], 1)
            self.assertEqual(sets["by_bases"]["one_to_one"], 2)
            self.assertEqual(sets["without_non_nuclear"]["records"], 5)
            self.assertEqual(sets["without_non_nuclear"]["f1"], 50)
            with self.assertRaises(ValueError):
                output.analyze({}, paf, ts, ts, 2, 700)

    def test_rerank_under_new_limits_and_validate_full_catalog(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "rank.tsv"
            header = "rank\ttranscript\tlength\tNumReads\tselected\n"
            rows = "1\tz\t90\t5\ttrue\n2\tb\t100\t3\tfalse\n3\tc\t120\t1\tfalse\n"
            lengths = {"c": 120, "b": 100, "z": 90}
            for metric in ("NumReads", "mean_depth"):
                path.write_text(header.replace("NumReads", metric) + rows)
                subsets = output.limits(lengths, 1, 190, ranking=path)
                self.assertEqual(subsets["by_bases"], {"z", "b"})
                self.assertEqual(subsets["by_records"], {"z"})
            for bad in (
                rows.replace("90", "91"),
                rows.replace("2\tb", "1\tb"),
                rows.replace("b\t100", "z\t90"),
                rows.splitlines()[0],
            ):
                path.write_text(header + bad)
                with self.assertRaises(ValueError):
                    output.limits(lengths, 1, 190, ranking=path)

    def test_no_eligible_reference_and_duplicate_ids(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "a"
            path.write_text("")
            info = output.analyze({}, path, set(), set(), 0, 0)
            self.assertIsNone(info["subsets"]["all"]["f1"])
            path.write_text(">q\nAT\n>q\nAA\n")
            with self.assertRaises(ValueError):
                output.lengths_of(path)

    def test_evidence_filter_survives_budget_replay(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "ranks.tsv"
            path.write_text(
                "rank\ttranscript\tlength\tNumReads\tselected\teligible\n"
                "1\ta\t400\t0\tfalse\ttrue\n2\tb\t300\t0\tfalse\tfalse\n"
            )
            limits = output.limits({"a": 400, "b": 300}, 10, 1000, ranking=path)
            self.assertEqual(limits["all"], {"a", "b"})
            self.assertEqual(limits["by_bases"], {"a"})
            self.assertEqual(limits["by_records"], {"a"})
