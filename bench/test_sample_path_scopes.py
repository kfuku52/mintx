import csv
import tempfile
import unittest
from pathlib import Path

from bench.prepare_sample_path_scopes import prepare_scopes, SCOPES
from bench.compare_sample_path_scopes import compare_scopes, MEASURES


def write_tsv(path, rows):
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


class SamplePathScopeTests(unittest.TestCase):
    def test_tied_alignment_choice_does_not_depend_on_paf_line_order(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            attribution, paf, assembly, reference = [root / name for name in ("a.tsv", "a.paf", "a.fa", "r.fa")]
            attribution.write_text("transcript\nref\n")
            first = "sample\t105\t1\t101\t+\tref\t110\t0\t100\t100\t100\t60\n"
            second = "sample\t105\t3\t103\t+\tref\t110\t2\t102\t100\t100\t60\n"
            assembly.write_text(">sample\n" + "A" * 105 + "\n")
            reference.write_text(">ref\n" + "C" * 110 + "\n")
            paf.write_text(first + second)
            a = prepare_scopes(attribution, paf, assembly, reference)
            paf.write_text(second + first)
            b = prepare_scopes(attribution, paf, assembly, reference)
            self.assertEqual(a, b)
            self.assertEqual(a[0][0]["query_start"], 3)

    def test_paired_aligned_spans_exclude_different_ends_on_reverse_strand(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            attribution, paf, assembly, reference = [root / name for name in ("a.tsv", "a.paf", "a.fa", "r.fa")]
            attribution.write_text("transcript\nref\n")
            # An insertion makes homologous alignment spans unequal in length.
            paf.write_text("sample\t102\t1\t101\t-\tref\t105\t3\t102\t98\t100\t60\n")
            comparator = "A" + "C" * 100 + "G"
            reference_sequence = "TTT" + "G" * 99 + "AAA"
            assembly.write_text(f">sample\n{comparator}\n")
            reference.write_text(f">ref\n{reference_sequence}\n")
            rows, sequences = prepare_scopes(attribution, paf, assembly, reference)
            per_scope = {r["sequence_scope"]: sequences[r["audit_id"]] for r in rows}
            self.assertEqual(per_scope["reference_full"], reference_sequence)
            self.assertEqual(per_scope["reference_aligned"], "G" * 99)
            self.assertEqual(per_scope["comparator_full"], comparator)
            self.assertEqual(per_scope["comparator_aligned"], "C" * 100)
            self.assertEqual({r["strand"] for r in rows}, {"-"})

    def test_missing_scope_fails_instead_of_silently_dropping_a_target(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            mapping, audit, attribution = [root / name for name in ("m.tsv", "a.tsv", "t.tsv")]
            attribution.write_text("transcript\tstage_failure\nref\tgraph_absent\n")
            write_tsv(mapping, [{"audit_id": "id", "transcript": "ref", "sequence_scope": "reference_full", "scope_length": 100}])
            write_tsv(audit, [{"transcript": "id", "length": 100}])
            with self.assertRaisesRegex(ValueError, "incomplete scopes"):
                compare_scopes(mapping, audit, attribution)

    def test_paired_crosstab_separates_trimming_and_sequence_change(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            mapping, audit, attribution = [root / name for name in ("m.tsv", "a.tsv", "t.tsv")]
            attribution.write_text("transcript\tstage_failure\nref\tgraph_absent\n")
            mappings, audits = [], []
            for scope in SCOPES:
                mappings.append({"audit_id": scope, "transcript": "ref", "sequence_scope": scope,
                                 "scope_length": 100, "identity": .98, "comparator_query": "sample"})
                row = {key: "0" for key in MEASURES}
                row.update(transcript=scope, length=100, classification="raw_read_absent",
                           raw_path_meets_full_threshold="0", solid_path_meets_full_threshold="0")
                if scope != "reference_full":
                    row.update(classification="subthreshold", raw_path_meets_full_threshold="1")
                audits.append(row)
            write_tsv(mapping, mappings)
            write_tsv(audit, audits)
            detail, summary = compare_scopes(mapping, audit, attribution)
            self.assertEqual(detail[0]["identity_bin"], "identity_lt_0.99")
            trim = [r for r in summary if r["group"] == "all" and r["source_scope"] == "reference_full"
                    and r["destination_scope"] == "reference_aligned" and r["measure"] == "raw_path_meets_full_threshold"]
            sequence = [r for r in summary if r["group"] == "all" and r["source_scope"] == "reference_aligned"
                        and r["destination_scope"] == "comparator_aligned" and r["measure"] == "raw_path_meets_full_threshold"]
            self.assertEqual((trim[0]["source_value"], trim[0]["destination_value"], trim[0]["transcripts"]), ("0", "1", 1))
            self.assertEqual((sequence[0]["source_value"], sequence[0]["destination_value"]), ("1", "1"))


if __name__ == "__main__":
    unittest.main()
