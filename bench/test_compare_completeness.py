import csv
import gzip
import subprocess
import sys
import tempfile
import unittest
from decimal import Decimal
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
REP_IDS = ("name;%%3B%25:iso:1-2", "x", "y", "z", "lo", "same", "u", "v", "X", "Txα")
FULL_IDS = REP_IDS + ("other", "p", "q", "r", "s", "t", "w", "one", "two", "three")
HEADER = (
    "n\tcomplete_missed\tcomplete_extra\tduplicate_missed\tduplicate_extra\t"
    "exact_calls\tshared_ids\tmissed_ids\textra_ids\tboth_D\texact_D_sets\textra_top_ids"
)
TOTAL = "13\t3\t2\t3\t2\t6\t6\t5\t8\t2\t1\t6"
TIE_HEADER = "extra_tied_ids\tC_both_disjoint\textra_D_tied"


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

    def write_fasta(self, ids):
        path = self.paths["summary"].with_name("input.fa")
        text = "".join(f">{hit}\tdescription with spaces\nAcG\ntNn\n" for hit in ids)
        path.write_text(text, encoding="utf-8")
        return path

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

    def test_support_ties_require_one_exact_mintx_pair_at_any_rank(self):
        # Only top and low match. Count low once despite both x and z matching
        # it and BUSCO reporting two loci for x.
        hits = [
            ("x", "0.50", "9"),
            ("y", "0.75", "11"),
            ("z", "0.5", "9.0"),
            ("top", "0.750", "11.0"),
            ("low", "5e-1", "9.00"),
            ("mixed", "0.75", "9"),
            ("near_score", "0.5", "9.00000000000000000000000000001"),
            ("near_coverage", "0.50000000000000000000000000001", "9"),
            ("busco_score", "0.5", "10"),
        ]
        fields = "\t".join(";".join(column) for column in zip(*hits))
        markers = MARKERS.replace("x;y;z;lo\t1;1;1;1\t9;10;10;8", fields)
        self.paths["markers"].write_text(markers, encoding="utf-8")
        busco = BUSCO + "c\tDuplicated\ty:1-5\t8\t42\nc\tDuplicated\tz:1-5\t7\t42\n"
        self.paths["busco"].write_text(busco, encoding="utf-8")
        totals, rows = compare.compare(**self.paths, support_ties=True)
        c = rows[2]
        self.assertEqual((c["shared_ids"], c["extra_ids"]), (3, 6))
        self.assertEqual(c["extra_top_ids"], 1)
        self.assertEqual(c["extra_tied_ids"], 2)
        self.assertEqual(totals["extra_tied_ids"], 2)

    def test_support_ties_count_complete_ids_once_per_marker(self):
        # c is D in both reports despite its two BUSCO loci sharing one ID.
        # g's BUSCO fragment v cannot support u even though their values match.
        base = MARKERS.replace("9;10;10;8", "9;9;9;9")
        for scores, tied, all_tied in (("10;10;10", 2, 1), ("10;10;9", 1, 0)):
            with self.subTest(scores=scores):
                markers = base.replace("x;lo\t1;1\t10;9", f"x;lo;y\t1;1;1\t{scores}")
                self.paths["markers"].write_text(markers, encoding="utf-8")
                totals, rows = compare.compare(**self.paths, support_ties=True)
                keys = TIE_HEADER.split()
                evidence = {r["marker_id"]: tuple(r[k] for k in keys) for r in rows}
                expected = dict.fromkeys("abcdefghijklm", (0, 0, 0))
                expected.update(c=(3, 0, 0), e=(tied, 0, all_tied), l=(0, 1, 0))
                self.assertEqual(evidence, expected)
                self.assertEqual(
                    tuple(totals[k] for k in keys), (3 + tied, 1, all_tied)
                )

    def test_disjoint_complete_calls_include_duplicates(self):
        markers = MARKERS.replace("x;y\t1;1\t6;5", "p;q\t1;1\t6;6")
        markers = markers.replace("S\tsame", "S\tq")
        markers = markers.replace("x;lo\t1;1\t10;9", "p;q\t1;1\t9;9")
        self.paths["markers"].write_text(markers, encoding="utf-8")
        totals, rows = compare.compare(**self.paths, support_ties=True)
        # D/D, S/D, D/S, and S/S respectively. Extras cannot support each other.
        disjoint = [r["marker_id"] for r in rows if r["C_both_disjoint"]]
        self.assertEqual(disjoint, ["b", "d", "e", "l"])
        self.assertEqual(totals["C_both_disjoint"], 4)
        self.assertEqual(totals["extra_tied_ids"], 0)
        self.assertEqual(totals["extra_D_tied"], 0)

    def test_support_ties_require_only_selected_coverage(self):
        expected = compare.compare(**self.paths)
        self.use_joint_reports()
        path = self.paths["markers"]
        markers = path.read_text(encoding="utf-8")
        path.write_text(
            markers.replace("representatives_coverage", "other"), encoding="utf-8"
        )
        options = dict(self.paths, selection="representatives")
        self.assertEqual(compare.compare(**options, support_ties=False), expected)
        summary = compare.read_summary(self.paths["summary"], "representatives")
        calls = compare.read_markers(path, summary)
        self.assertEqual(calls["e"], ("D", {"x": Decimal("10"), "lo": Decimal("9")}))
        self.assertEqual(calls["f"], ("F", {}))
        self.assert_cli_error(
            "--set",
            "representatives",
            "--support-ties",
            message="missing representatives_coverage column",
        )
        path.write_text(markers, encoding="utf-8")
        self.reject(
            "markers",
            {
                "0.5;0.4": ["0.5", "nan;0.4", "0.5;1.1"],
                "9;10;10;8": ["9;10;10", "9;10;inf;8"],
                "x;y;z;lo": ["x;y;z;z"],
            },
            selection="representatives",
            support_ties=True,
        )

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
        self.assertIn("--support-ties", help_text)
        self.assertIn("matching FASTA", help_text)
        self.assertIn("--fasta FILE[.gz]", help_text)
        self.assertIn("cannot verify sequences", help_text)
        self.assertIn("reused IDs", help_text)

    def test_fasta_preserves_results_for_each_set(self):
        self.use_joint_reports()
        self.paths["busco"].write_text(
            BUSCO.replace("x:6-7", "Txα:6-7"), encoding="utf-8"
        )
        for selection, ids, flags in (
            ("full", FULL_IDS, ()),
            ("representatives", REP_IDS, ("--set", "representatives", "--per-marker")),
        ):
            with self.subTest(selection=selection):
                fasta = self.write_fasta(ids)
                expected = compare.compare(**self.paths, selection=selection)
                self.assertEqual(
                    compare.compare(**self.paths, selection=selection, fasta=fasta),
                    expected,
                )
                compressed = fasta.with_suffix(".fa.gz")
                compressed.write_bytes(gzip.compress(fasta.read_bytes()))
                baseline = self.cli(*flags)
                result = self.cli(*flags, "--fasta", compressed)
                self.assertEqual(baseline.returncode, 0, baseline.stderr)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual(result.stdout, baseline.stdout)

    def test_fasta_requires_selected_transcript_count(self):
        fasta = self.write_fasta(REP_IDS)
        self.assert_cli_error("--fasta", fasta, message="transcripts")
        self.use_joint_reports()
        self.assert_cli_error("--fasta", fasta, message="20 transcripts")
        self.reject(
            "summary",
            {"\t10\tabc": ["\t\tabc", "\t10.0\tabc", "\t-10\tabc"]},
            selection="representatives",
            fasta=fasta,
        )
        # All representative hits are present in the full input.
        fasta = self.write_fasta(FULL_IDS)
        self.assert_cli_error(
            "--set", "representatives", "--fasta", fasta, message="10 transcripts"
        )

    def test_full_fasta_wrong_id_with_matching_count(self):
        self.use_joint_reports()
        # Only the unselected representatives share BUSCO's ID for marker a.
        for source, hit in (("MinTx", "other"), ("BUSCO", REP_IDS[0])):
            with self.subTest(source=source):
                fasta = self.write_fasta(s.upper() if s == hit else s for s in FULL_IDS)
                self.assert_cli_error(
                    "--fasta", fasta, message=f"{source} hit ID {hit!r}"
                )

    def test_fasta_checks_each_report_including_fragments(self):
        self.use_joint_reports()
        fasta = self.write_fasta(REP_IDS)
        for name, old, new, missing in (
            ("markers", "x;y;z;lo", "x;y;z;other", "other"),
            ("markers", "F\tu;v", "F\tu;frag%3B%25", "frag;%"),
            ("busco", "x:+7--8", "other:+7--8", "other"),
            ("busco", "v:0-4", "frag:1-2:0-4", "frag:1-2"),
        ):
            with self.subTest(report=name, missing=missing):
                path = self.paths[name]
                original = path.read_text(encoding="utf-8")
                self.assertIn(old, original)
                path.write_text(original.replace(old, new), encoding="utf-8")
                self.assert_cli_error(
                    "--set", "representatives", "--fasta", fasta, message=repr(missing)
                )
                path.write_text(original, encoding="utf-8")

    def test_invalid_fasta(self):
        self.use_joint_reports()
        fasta = self.paths["summary"].with_name("input.fa")
        for text, message in (
            ("", "no FASTA records"),
            (" \n\t\n", "no FASTA records"),
            ("ACG\n>x\nA\n", "before first header"),
            (">  \t\nA\n", "blank FASTA ID"),
            (">x first\nA\n>x second\nC\n", "duplicate FASTA ID"),
            (">x\n \t\n>y\nA\n", "empty FASTA entry"),
            (">x\nA\n>y\n", "empty FASTA entry"),
        ):
            with self.subTest(text=text):
                fasta.write_text(text, encoding="utf-8")
                self.assert_cli_error("--fasta", fasta, message=message)

    def test_unreadable_fasta(self):
        self.use_joint_reports()
        fasta = self.write_fasta(FULL_IDS)
        content = fasta.read_bytes()
        for suffix, data in (
            (".fa", content + b">\xff\nA\n"),
            (".fa.gz", b"not gzip"),
            (".fa.gz", gzip.compress(content)[:-4]),
        ):
            path = fasta.with_suffix(suffix)
            with self.subTest(suffix=suffix, size=len(data)):
                path.write_bytes(data)
                self.assert_cli_error(
                    "--fasta", path, message=f"{path}: cannot read FASTA"
                )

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

    def test_cli_support_ties_append_to_gzipped_representative_results(self):
        baseline = self.cli("--per-marker")
        self.assertEqual(baseline.returncode, 0, baseline.stderr)
        self.use_joint_reports()
        path = self.paths["markers"]
        # Tie lo to x below the top score in the selected set only.
        markers = path.read_text(encoding="utf-8").replace("9;10;10;8", "9;10;10;9")
        path.write_text(markers.replace("full_coverage", "unused"), encoding="utf-8")
        self.paths["fasta"] = self.write_fasta(REP_IDS)
        for name in self.paths:
            self.compress(name)
        flags = ("--set", "representatives", "--support-ties")
        result = self.cli(*flags)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout, f"{HEADER}\t{TIE_HEADER}\n{TOTAL}\t1\t1\t0\n")
        result = self.cli(*flags, "--per-marker")
        self.assertEqual(result.returncode, 0, result.stderr)
        suffixes = {"marker_id": TIE_HEADER, "c": "1\t0\t0", "l": "0\t1\t0"}
        expected = []
        for line in baseline.stdout.splitlines():
            suffix = suffixes.get(line.split("\t")[0], "0\t0\t0")
            expected.append(f"{line}\t{suffix}\n")
        self.assertEqual(result.stdout, "".join(expected))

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

    def test_large_unquoted_marker_field(self):
        limit = csv.field_size_limit()
        hits = ";".join(f"tx{i:05d}" for i in range(25000))
        self.assertGreater(len(hits), 131072)
        values = ";".join(["1.0000"] * 25000)
        markers = MARKERS.replace("x;y\t1;1\t6;5", f"{hits}\t{values}\t{values}")
        self.paths["markers"].write_text(markers, encoding="utf-8")
        _, rows = compare.compare(**self.paths)
        self.assertEqual(rows[1]["extra_ids"], 25000)
        self.assertEqual(rows[1]["extra_top_ids"], 25000)
        self.reject(
            "markers", {"tx24999": ["tx00000", "tx24999\textra", "tx24999\0"]}
        )
        self.assertEqual(csv.field_size_limit(), limit)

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
