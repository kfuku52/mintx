import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import compare_completeness as compare
else:
    import compare_completeness as compare


SUMMARY = """set\testimator\tlineage\tcreation_date\tn\tC\tS\tD\tF\tM\tmintx_version
full\tmodel\ttest_odb12\t2026-05-13\t13\t8\t4\t4\t2\t3\t0.7.2
"""
MARKERS = """marker_id\tfull_status\tfull_hit_ids\tfull_coverage\tfull_score\testimator
a\tS\tname%3B%25%253B%2525:iso:1-2\t1\t8\tmodel
b\tD\tx;y\t1;1\t6;5\tmodel
c\tD\tx;y;z;lo\t1;1;1;1\t9;10;10;8\tmodel
d\tS\tsame\t1\t9\tmodel
e\tD\tx;lo\t1;1\t10;9\tmodel
f\tF\tu;v\t0.5;0.4\t4;3\tmodel
g\tD\tu;v\t1;1\t7;7\tmodel
h\tF\tx\t0.5\t2\tmodel
i\tM\t\t\t\tmodel
j\tS\tx\t1\t6\tmodel
k\tM\t\t\t\tmodel
l\tS\ty\t1\t6\tmodel
m\tM\t\t\t\tmodel
"""
BUSCO = """# BUSCO version is: 6.0.0
# The lineage dataset is: test_odb12 (Creation date: 2026-05-13, number of genomes: 7, number of BUSCOs: 13)
# Busco id\tStatus\tSequence\tScore\tLength
a\tComplete\tname;%%3B%25:iso:1-2:-8-+13\t7.5\t42
b\tDuplicated\ty:0-3\t6\t42
c\tDuplicated\tx:1-5\t10\t42
b\tDuplicated\tx:+7--8\t7\t42
c\tDuplicated\tx:9-17\t8\t42
d\tDuplicated\tsame:2-7\t8\t42
d\tDuplicated\tsame:9-17\t7\t42
e\tComplete\tx:1-8\t9\t42
f\tDuplicated\tu:1-5\t5\t42
f\tDuplicated\tv:1-5\t4\t42
g\tFragmented\tv:0-4\t4\t42
h\tFragmented\tx:1-2\t3\t42
i\tMissing
j\tMissing
k\tComplete\tx:6-7\t4\t42
l\tComplete\tx:1-2\t4\t42
m\tDuplicated\tz:1-2\t4\t42
m\tDuplicated\tz:3-4\t4\t42
"""
REPORTS = {"summary": SUMMARY, "markers": MARKERS, "busco": BUSCO}
HEADER = (
    "n\tcomplete_missed\tcomplete_extra\tduplicate_missed\tduplicate_extra\t"
    "exact_calls\tshared_ids\tmissed_ids\textra_ids\tboth_D\texact_D_sets\textra_top_ids"
)
TOTAL = "13\t3\t2\t3\t2\t6\t6\t5\t8\t2\t1\t6"


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.paths = {}
        for name, text in REPORTS.items():
            path = Path(directory.name) / f"{name}.tsv"
            path.write_text(text, encoding="utf-8")
            self.paths[name] = path

    def use_joint_reports(self):
        # REPORTS represents a separate MinTx and BUSCO run on the subset.
        header, subset = SUMMARY.splitlines()
        summary = (
            f"{header}\ttranscripts\tsource_sha256\tgenetic_code\n"
            "full\tmodel\ttest_odb12\t2026-05-13\t13\t10\t5\t5\t1\t2\t0.7.2"
            "\t20\tabc\t1\n"
            f"{subset.replace('full', 'representatives')}\t10\tabc\t1\n"
        )
        self.paths["summary"].write_text(summary, encoding="utf-8")

        # Competition in the full run changes the winning IDs and top scores.
        full_calls = {
            "a": ("S", "other", "1", "9"),
            "c": ("D", "x;p;q;r", "1;1;1;1", "9;8;7;6"),
            "f": ("D", "s;t", "1;1", "7;6"),
            "i": ("S", "w", "1", "7"),
        }
        markers = [
            "marker_id\tfull_status\tfull_hit_ids\tfull_coverage\tfull_score\t"
            "representatives_status\trepresentatives_hit_ids\t"
            "representatives_coverage\trepresentatives_score\testimator"
        ]
        for line in reversed(MARKERS.splitlines()[1:]):
            marker, *hits, estimator = line.split("\t")
            full = full_calls.get(marker, hits)
            markers.append("\t".join([marker, *full, *hits, estimator]))
        self.paths["markers"].write_text("\n".join(markers) + "\n", encoding="utf-8")

    def compress(self, name):
        path = self.paths[name]
        self.paths[name] = path.with_suffix(".tsv.gz")
        self.paths[name].write_bytes(gzip.compress(path.read_bytes()))

    def cli(self, *flags):
        cmd = [sys.executable, "-B", compare.__file__]
        for name, path in self.paths.items():
            cmd.extend([f"--{name}", path])
        return subprocess.run(
            [*cmd, *flags], capture_output=True, text=True, check=False
        )

    def test_cli_totals_and_gzip(self):
        for name in REPORTS:
            with self.subTest(before_compressing=name):
                result = self.cli()
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, f"{HEADER}\n{TOTAL}\n")
            self.compress(name)
        result = self.cli("--per-marker")
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = list(csv.DictReader(result.stdout.splitlines(), delimiter="\t"))
        self.assertEqual([r["marker_id"] for r in rows], list("abcdefghijklm"))
        for key, expected in zip(HEADER.split()[1:], TOTAL.split()[1:]):
            self.assertEqual(sum(int(r[key]) for r in rows), int(expected), key)
        self.assertEqual((rows[3]["mintx_status"], rows[3]["busco_status"]), ("S", "D"))

    def test_support_is_per_marker_and_only_for_complete_hits(self):
        _, rows = compare.compare(**self.paths)
        keys = ("shared_ids", "missed_ids", "extra_ids", "extra_top_ids")
        support = {r["marker_id"]: tuple(r[key] for key in keys) for r in rows}
        # Decode once and keep inner coordinates.
        self.assertEqual(support["a"], (1, 0, 0, 0))
        self.assertEqual(support["b"], (2, 0, 0, 0))
        self.assertEqual(support["c"], (1, 0, 3, 2))  # Two top ties and a lower extra.
        self.assertEqual(support["d"], (1, 0, 0, 0))
        self.assertEqual(support["e"], (1, 0, 1, 0))
        self.assertEqual(support["f"], (0, 2, 0, 0))
        self.assertEqual(support["g"], (0, 0, 2, 2))
        self.assertEqual(support["h"], (0, 0, 0, 0))
        self.assertEqual(support["l"], (0, 1, 1, 1))
        self.assertEqual(support["m"], (0, 1, 0, 0))
        self.assertEqual([r["marker_id"] for r in rows if r["both_D"]], ["b", "c"])
        self.assertEqual([r["marker_id"] for r in rows if r["exact_D_sets"]], ["b"])
        self.assertEqual(
            [r["marker_id"] for r in rows if r["duplicate_missed"]], ["d", "f", "m"]
        )

    def test_close_scores_are_not_ties(self):
        markers = MARKERS.replace("9;10;10;8", "10;10.0000000000000001;10;8")
        self.paths["markers"].write_text(markers, encoding="utf-8")
        _, rows = compare.compare(**self.paths)
        self.assertEqual(rows[2]["extra_top_ids"], 1)

    def test_busco_with_orthodb_annotations(self):
        expected = compare.compare(**self.paths)
        lines = BUSCO.splitlines()
        lines[2] += "\tOrthoDB url\tDescription"
        for i in range(3, len(lines)):
            if not lines[i].endswith("\tMissing"):
                lines[i] += "\tlink\tdescription with spaces"
        self.paths["busco"].write_bytes("\r\n".join(lines).encode())
        self.assertEqual(compare.compare(**self.paths), expected)

    def test_two_sets_use_full_even_when_second(self):
        expected = compare.compare(**self.paths)
        header, full = SUMMARY.splitlines()
        other = "selected\tmodel\ttest_odb12\t2026-05-13\t13\t0\t0\t0\t0\t13\t0.7.2"
        summary = f"{header}\n{other}\n{full}\n"
        self.paths["summary"].write_text(summary, encoding="utf-8")
        rows = MARKERS.splitlines()
        rows[0] = (
            "selected_status\tselected_hit_ids\tselected_coverage\tselected_score\t"
            + rows[0]
        )
        rows[1:] = ["M\t\t\t\t" + row for row in rows[1:]]
        self.paths["markers"].write_text("\n".join(rows), encoding="utf-8")
        self.assertEqual(compare.compare(**self.paths), expected)
        with self.assertRaisesRegex(ValueError, "missing representatives set"):
            compare.compare(**self.paths, selection="representatives")
        for key in ("model", "test_odb12", "0.7.2"):
            mixed = summary.replace(key, "other", 1)
            self.paths["summary"].write_text(mixed, encoding="utf-8")
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "mixed"):
                compare.compare(**self.paths)

    def test_representatives_match_separate_subset_report(self):
        expected = compare.compare(**self.paths)
        self.use_joint_reports()
        full = compare.compare(**self.paths)
        self.assertEqual(compare.compare(**self.paths, selection="full"), full)
        self.assertNotEqual(full, expected)
        summary = self.paths["summary"]
        header, original, subset = summary.read_text(encoding="utf-8").splitlines()
        for first, second in ((original, subset), (subset, original)):
            with self.subTest(first=first.split("\t")[0]):
                summary.write_text(f"{header}\n{first}\n{second}\n", encoding="utf-8")
                self.assertEqual(
                    compare.compare(**self.paths, selection="representatives"), expected
                )

    def test_cli_set_help(self):
        result = self.cli("--help")
        self.assertEqual(result.returncode, 0, result.stderr)
        help_text = " ".join(result.stdout.split())
        self.assertIn("--set {full,representatives}", help_text)
        self.assertIn("matching FASTA", help_text)

    def test_cli_representatives_gzip(self):
        expected = self.cli("--set", "full", "--per-marker")
        self.assertEqual(expected.returncode, 0, expected.stderr)
        self.use_joint_reports()
        for name in self.paths:
            self.compress(name)
        result = self.cli("--set", "representatives")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, f"{HEADER}\n{TOTAL}\n")
        result = self.cli("--set", "representatives", "--per-marker")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, expected.stdout)

    def test_invalid_or_unavailable_selection(self):
        for selection in ("selected", "", None):
            with self.subTest(selection=selection), self.assertRaisesRegex(
                ValueError, "invalid selection"
            ):
                compare.compare(**self.paths, selection=selection)
        with self.assertRaisesRegex(ValueError, "missing representatives set"):
            compare.compare(**self.paths, selection="representatives")
        self.use_joint_reports()
        self.paths["markers"].write_text(MARKERS, encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "missing representatives_status"):
            compare.compare(**self.paths, selection="representatives")

    def test_representative_evidence_and_counts(self):
        self.use_joint_reports()
        self.reject(
            "summary",
            {
                "\t8\t4\t4\t2\t3\t": ["\t8\t3\t5\t2\t3\t", "\t9\t4\t4\t2\t3\t"],
                "\t10\tabc\t1": ["\t10\tother\t1", "\t10\tabc\t2"],
            },
            selection="representatives",
        )
        self.reject(
            "markers",
            {
                "representatives_score": ["full_score", "selected_score"],
                "representatives_hit_ids": ["selected_hit_ids"],
                "model": ["other", ""],
                "F\tu;v": ["S\tu;v", "M\tu;v"],
                "x;y;z;lo": ["x;y;z;z", "x;y;;lo", "x;y;z%25;z%"],
                "0.5;0.4": ["1.1;0.4", "0.5", "nan;0.4"],
                "9;10;10;8": ["9;10;10", "9;10;-1;8", "9;10;inf;8"],
            },
            selection="representatives",
        )

    def reject(self, name, changes, **options):
        path = self.paths[name]
        original = path.read_text(encoding="utf-8")
        for old, replacements in changes.items():
            self.assertIn(old, original)
            for new in replacements:
                with self.subTest(old=old, new=new):
                    path.write_text(original.replace(old, new, 1), encoding="utf-8")
                    with self.assertRaises(ValueError):
                        compare.compare(**self.paths, **options)
        path.write_text(original, encoding="utf-8")

    def test_summary_consistency(self):
        self.reject(
            "summary",
            {
                "full": ["selected", SUMMARY.splitlines()[1] + "\nfull"],
                "estimator": ["lineage", "absent"],
                "model": ["", "other"],
                "test_odb12": ["other"],
                "05-13": ["05-14"],
                "\t13\t": ["\t14\t"],
                "\t8\t": ["\t9\t"],
                "\t4\t4\t": ["\t5\t3\t"],
                "\t2\t3\t": ["\t1\t4\t"],
                "\t3\t0.": ["\t3.0\t0."],
                "0.7.2": [""],
            },
        )

    def test_invalid_date_even_if_both_reports_agree(self):
        for name in ("summary", "busco"):
            text = REPORTS[name].replace("05-13", "02-31")
            self.paths[name].write_text(text, encoding="utf-8")
        with self.assertRaises(ValueError):
            compare.compare(**self.paths)

    def test_marker_annotations_and_identity(self):
        self.reject(
            "markers",
            {
                "full_score": ["full_hit_ids", "selected_score"],
                "model": ["other", ""],
                "a\tS": ["b\tS", "alien\tS", "\tS", "a\tC"],
                "x;y\t1;1\t6;5": ["x\t1\t6"],
                "x;y": ["x;x", "x;", "x; y"],
                "same\t1\t9": ["s;t\t1;1\t9;9"],
                "x\t0.5\t2": ["\t\t"],
                "M\t\t\t\t": ["M\tx\t1\t9\t", "M\t\t\t1\t"],
                "1;1": ["1"],
                "0.5": ["1.1", "-1", "nan"],
                "4;3": ["nan;3"],
                "6;5": ["6", "6;5;", "6;inf", "6;-5", "1e999;5", "6;;5", "6\t5"],
            },
        )

    def test_busco_annotations_and_identity(self):
        self.reject(
            "busco",
            {
                "6.0.0": ["5.9.9", "6.bad"],
                "BUSCOs: 13": ["BUSCOs: 12"],
                "Sequence": ["Gene Start"],
                "test_odb12": ["other"],
                "05-13": ["05-14"],
                "Complete": ["Single"],
                "a\tComplete": ["alien\tComplete"],
                "x:9-17": ["x:1-5", "x:+1-5"],
                "b\tDuplicated": ["b\tComplete"],
                "c\tDuplicated\tx:9-17\t8\t42\n": [""],
                "j\tMissing": ["j\tMissing\nj\tMissing"],
                "i\tMissing": ["i\tMissing\tx:1-2"],
                "v:0-4": ["v", ":0-4", "v:0-4x"],
                "\t7.5\t42": ["\tNaN\t42", "\t7.5\t0", "\t7.5"],
                "k\tComplete": ["l\tComplete"],
                "j\tMissing\n": [""],
            },
        )

    def assert_cli_error(self, *flags, message=None):
        result = self.cli("--per-marker", *flags)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertIn("error:", result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        if message is not None:
            self.assertIn(message, result.stderr)

    def test_cli_set_errors(self):
        self.assert_cli_error("--set", "selected", message="invalid choice")
        self.assert_cli_error(
            "--set", "representatives", message="missing representatives set"
        )
        self.use_joint_reports()
        path = self.paths["markers"]
        broken = path.read_text(encoding="utf-8").replace("0.5;0.4", "0.5;1.1")
        path.write_text(broken, encoding="utf-8")
        self.assert_cli_error(
            "--set", "representatives", message="invalid representatives_coverage"
        )

    def test_cli_error_has_no_partial_output(self):
        for suffix, data in (
            (".tsv", (BUSCO + BUSCO).encode()),
            (".gz", gzip.compress(BUSCO.encode())[:-4]),
        ):
            path = self.paths["busco"].with_suffix(suffix)
            self.paths["busco"] = path
            path.write_bytes(data)
            with self.subTest(suffix=suffix):
                self.assert_cli_error()


if __name__ == "__main__":
    unittest.main()
