import gzip
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


SCRIPT = Path(__file__).with_name("audit_codon_rescue.py")
SHA = "a" * 64
FASTA = ">x description\nACG\n>y\nACT\n>z;\nTGG\n"
BUSCO = """# BUSCO version is: 6.0.0
# The lineage dataset is: test_odb12 (Creation date: 2026-05-13, number of genomes: 7, number of BUSCOs: 9)
# Busco id\tStatus\tSequence\tScore\tLength
a\tComplete\tx:1-3\t7\t1
b\tMissing
c\tDuplicated\tx:1-3\t7\t1
c\tDuplicated\ty:1-3\t6\t1
d\tDuplicated\tx:1-3\t7\t1
d\tDuplicated\ty:1-3\t6\t1
e\tComplete\tx:1-3\t7\t1
f\tFragmented\ty:1-3\t6\t1
g\tMissing
h\tDuplicated\tx:1-3\t7\t1
h\tDuplicated\ty:1-3\t6\t1
i\tMissing
"""


def reports(estimator, counts, calls):
    meta = f"{estimator}\ttest_odb12\t2026-05-13\t{SHA}\t1\t0.7.6"
    summary = (
        "set\testimator\tlineage\tcreation_date\tsource_sha256\tgenetic_code\t"
        "mintx_version\ttranscripts\tn\tC\tS\tD\tF\tM\n"
        f"full\t{meta}\t3\t9\t{counts}\n"
        f"representatives\t{meta}\t1\t9\t1\t1\t0\t0\t8\n"
    )
    markers = (
        "marker_id\tfull_status\tfull_hit_ids\tfull_score\trepresentatives_status\t"
        "representatives_hit_ids\trepresentatives_score\testimator\n"
    )
    for call in calls.splitlines():
        subset = "S\tz%3B\t7" if call.startswith("a\t") else "M\t\t"
        markers += f"{call}\t{subset}\t{estimator}\n"
    return summary, markers


SUMMARY, MARKERS = reports(
    "mintx-completeness-v4-estimate", "8\t4\t4\t1\t0",
    """i\tF\ty\t1
h\tD\tx;y\t7;6
g\tS\ty\t6
f\tS\tx\t7
e\tD\tx;y\t7;6
d\tS\tx\t7
c\tD\tx;y\t7;6
b\tS\tx\t7
a\tD\tx;z%3B\t8;7""",
)
ORF_SUMMARY, ORF_MARKERS = reports(
    "mintx-completeness-v4-orf-estimate", "4\t2\t2\t2\t3",
    """a\tD\tz%3B;x\t7;6
b\tS\ty\t6
c\tS\tx\t7
d\tD\ty;x\t8;7
e\tF\tx\t1
f\tM\t\t
g\tF\tx\t1
h\tM\t\t
i\tM\t\t""",
)
HEADER = (
    "n\tdefault_C\torf_C\tdefault_D\torf_D\tdependent_C\tD_added\tD_lost\t"
    "shared_complete_markers"
)
TOTAL = "9\t8\t4\t4\t2\t4\t3\t1\t3"


def matching_summaries(old, new):
    return dict(
        summary=SUMMARY.replace(old, new),
        orf_summary=ORF_SUMMARY.replace(old, new),
    )


class AuditTests(unittest.TestCase):
    def cli(self, *flags, compressed=False, **inputs):
        files = dict(
            summary=SUMMARY, markers=MARKERS, orf_summary=ORF_SUMMARY,
            orf_markers=ORF_MARKERS, fasta=FASTA,
        )
        files.update(inputs)
        cmd = [sys.executable, "-B", SCRIPT, *flags]
        with tempfile.TemporaryDirectory() as directory:
            for name, contents in files.items():
                path = Path(directory) / (name + ".gz" if compressed else name)
                data = contents.encode()
                path.write_bytes(gzip.compress(data) if compressed else data)
                cmd.extend(["--" + name.replace("_", "-"), path])
            return subprocess.run(cmd, text=True, capture_output=True)

    def output(self, *flags, **inputs):
        result = self.cli(*flags, **inputs)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stderr, "")
        return result.stdout

    def reject(self, message, **inputs):
        result = self.cli("--per-marker", **inputs)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertIn(message, result.stderr)
        self.assertNotIn("Traceback", result.stderr)

    def test_totals_with_and_without_busco(self):
        self.assertEqual(self.output(), f"{HEADER}\n{TOTAL}\n")
        self.assertEqual(
            self.output(busco=BUSCO, compressed=True),
            f"{HEADER}\tdependent_C_BUSCO_C\tdependent_C_BUSCO_F\tdependent_C_BUSCO_M"
            f"\tD_added_BUSCO_D\tD_lost_BUSCO_D\n{TOTAL}\t2\t1\t1\t2\t1\n",
        )

    def test_marker_changes_and_shared_complete_ids(self):
        self.assertEqual(
            self.output("--per-marker", busco=BUSCO),
            """marker_id\tdefault\torf\tBUSCO\tshared_ids\tdependent_C\tD_added\tD_lost
a\tD\tD\tS\t2\t0\t0\t0
b\tS\tS\tM\t0\t0\t0\t0
c\tD\tS\tD\t1\t0\t1\t0
d\tS\tD\tD\t1\t0\t0\t1
e\tD\tF\tS\t0\t1\t1\t0
f\tS\tM\tF\t0\t1\t0\t0
g\tS\tF\tM\t0\t1\t0\t0
h\tD\tM\tD\t0\t1\t1\t0
i\tF\tM\tM\t0\t0\t0\t0
""",
        )
        self.assertNotIn("BUSCO", self.output("--per-marker"))

    def test_fixed_representatives(self):
        result = self.output(
            "--set", "representatives", fasta=">z;\nTGG\n", compressed=True
        )
        self.assertEqual(result, f"{HEADER}\n9\t1\t1\t0\t0\t0\t0\t0\t1\n")

    def test_incompatible_reports(self):
        for old, new, message in (
            ("-orf-", "-", "expected estimator"),
            ("test_odb12", "other_odb12", "lineage"),
            ("2026-05-13", "2026-05-14", "creation_date"),
            (SHA, "b" * 64, "source_sha256"),
            ("\t1\t0.7.6", "\t2\t0.7.6", "genetic_code"),
            ("0.7.6", "0.7.7", "mintx_version"),
            ("\t3\t9", "\t2\t9", "transcripts"),
        ):
            with self.subTest(field=message):
                self.reject(message, orf_summary=ORF_SUMMARY.replace(old, new))
        self.reject("expected estimator", summary=ORF_SUMMARY, markers=ORF_MARKERS)
        self.reject("estimator", markers=ORF_MARKERS)
        self.reject("transcripts", fasta=FASTA + ">extra\nACG\n")
        # One more missing marker keeps both ORF summary rows internally valid.
        larger = ORF_SUMMARY.replace("\t9\t", "\t10\t")
        larger = larger.replace("\t3\n", "\t4\n").replace("\t8\n", "\t9\n")
        self.reject("mixed n", orf_summary=larger)
        self.reject("marker sets", orf_markers=ORF_MARKERS.replace("i\tM", "j\tM"))
        self.reject("marker sets", busco=BUSCO.replace("i\tMissing", "j\tMissing"))
        self.reject("lineage", busco=BUSCO.replace("test_odb12", "other"))

    def test_invalid_even_if_both_agree(self):
        for old, new, field in (
            ("05-13", "02-31", "creation_date"),
            ("test_odb12", "bad name", "lineage"),
            (SHA, "x" * 64, "source_sha256"),
            ("genetic_code", "unused", "genetic_code"),
            ("0.7.6", "", "mintx_version"),
            ("transcripts", "unused", "transcripts"),
        ):
            with self.subTest(field=field):
                self.reject(field, **matching_summaries(old, new))

    def test_genetic_codes(self):
        def inputs(code):
            return matching_summaries("\t1\t0.7.6", f"\t{code}\t0.7.6")

        for code in (1, 6, 9, 10, 16, 21, 29, 30, 33):
            with self.subTest(code=code):
                self.assertEqual(self.output(**inputs(code)), f"{HEADER}\n{TOTAL}\n")
        for code in ("01", 0, 7, 8, 17, 18, 19, 20, 34):
            with self.subTest(code=code):
                self.reject("genetic_code", **inputs(code))

    def test_lineage_names(self):
        for name in ("0_odb12", "Ab-_" * 30 + "_odb12.2"):
            with self.subTest(name=name):
                result = self.output(**matching_summaries("test_odb12", name))
                self.assertEqual(result, f"{HEADER}\n{TOTAL}\n")
        for name in (
            "other", "_odb12", "-a_odb12", "_a_odb12", "a.b_odb12",
            "é_odb12", "aβ_odb12", "a" * 121 + "_odb12",
            "a_odb12.1", "a_odb12x2", "a_odb12.2x",
        ):
            with self.subTest(name=name):
                self.reject("lineage", **matching_summaries("test_odb12", name))

    def test_all_hit_ids_including_fragments(self):
        self.reject("not in FASTA", markers=MARKERS.replace("F\ty", "F\tother"))
        self.reject("not in FASTA", orf_markers=ORF_MARKERS.replace("F\tx", "F\tother"))
        self.reject(
            "not in FASTA", busco=BUSCO.replace("Fragmented\ty", "Fragmented\tother")
        )
        self.reject("not in FASTA", fasta=FASTA.replace(">z;", ">z"))

    def test_reverse_loss_at_last_marker_has_no_partial_output(self):
        swapped = ORF_MARKERS.replace("b\tS\ty\t6", "b\tM\t\t").replace(
            "i\tM\t\t", "i\tS\ty\t6"
        )
        self.reject("i: reverse C loss", orf_markers=swapped)


if __name__ == "__main__":
    unittest.main()
