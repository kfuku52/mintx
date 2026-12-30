"""Fail-closed contracts for data accounting, nulls and command isolation."""

import argparse
import csv
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

if __package__:
    from . import diversity_benchmark as benchmark, diversity_runtime as runtime
    from .diversity_contrasts import Contrasts, Point
    from .diversity_io import Tables, fresh, read_fasta, text_input
    from .diversity_panel import SMALL
    from .diversity_profile import (HET, REFERENCES, check_metric, check_metrics, check_spectrum,
                                    compare_metadata, load, supplied)
    from .diversity_reports import spectrum_row, spectrum_summary
else:
    import diversity_benchmark as benchmark
    import diversity_runtime as runtime
    from diversity_contrasts import Contrasts, Point
    from diversity_io import Tables, fresh, read_fasta, text_input
    from diversity_panel import SMALL
    from diversity_profile import (HET, REFERENCES, check_metric, check_metrics, check_spectrum,
                                   compare_metadata, load, supplied)
    from diversity_reports import spectrum_row, spectrum_summary


LOG = ("mintx phase: fragments=3 bases=600 capped=false oversized=0 adapters=0 placed=2 "
       "raw_pi=unknown error_proxy=unknown biallelic=0 replicated_snps=0 prefix_eligible=3 "
       "unflagged_min=3 min_starts=3 candidates=2 eligible_sites=2 eligible_links=1 "
       "contradicted=1 repaired=1 vetoed=0 records=2 changed=1 substitutions=2\n")


class Contracts(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def test_parse_preserves_seed_order_and_reserves_io(self):
        args = benchmark.parse(["--mintx", sys.executable, "--output", str(self.root/"out"),
                                "--seeds", "79,31", "--candidate-arg=--no-orf-branches",
                                "--candidate-arg=--correction", "--candidate-arg=off"])
        self.assertEqual(args.seeds, [79, 31])
        self.assertEqual(args.candidate_arg, ["--no-orf-branches", "--correction", "off"])
        for value in ("", "1,", "0,0", "-3", "1.5"):
            with self.assertRaises(argparse.ArgumentTypeError):
                benchmark.seeds(value)
        for tokens in [["--output=x"], ["--profile-ploidy=4"], ["--max-reads=50"],
                       ["-1", "file"], ["--correction", "--help"], ["--k"]]:
            with self.assertRaises(ValueError):
                runtime.check_extra(tokens)

    def test_stale_output_no_child_or_cleanup(self):
        output = fresh(self.root/"existing")
        sentinel = output/"sentinel"
        sentinel.write_text("unchanged")
        args = benchmark.parse(["--mintx", sys.executable, "--output", str(output), "--smoke"])
        with patch.object(benchmark, "run_sample") as run_sample, self.assertRaises(FileExistsError):
            benchmark.run(args)
        run_sample.assert_not_called()
        self.assertEqual(sentinel.read_text(), "unchanged")
        self.assertEqual(list(output.iterdir()), [sentinel])

    def test_fasta_strict_ids_and_records(self):
        f = self.root/"x.fa"
        for invalid in [">x\n>x2\nAC", "AC", ">x\nAC\n>x label\nTT", ">x\nTT4", ">\nAC",
                        ">x len=50\nAC", ">x len=2 len=2\nAC"]:
            f.write_text(invalid)
            with self.assertRaises(ValueError):
                read_fasta(f)

    def test_nullable_schema_and_fractions(self):
        self.assertEqual(len({k[0] for k in REFERENCES.values()}), 16)
        metric = dict(value=0, unit="fraction", numerator=0, denominator=30,
                      missing_reason=None, uncertainty="descriptive_only",
                      scope="raw", denominator_unit="fragments")
        check_metric("m", metric)
        for override in [dict(value=None), dict(value=float("nan")), dict(value=True),
                         dict(value=1.1), dict(denominator=-1), dict(numerator=2),
                         dict(missing_reason="unknown"), dict(uncertainty="no_evidence")]:
            with self.assertRaises(ValueError):
                check_metric("m", metric | override)
        check_metric("m", metric | dict(value=None, denominator=0, uncertainty="no_evidence",
                                        missing_reason="no_observations"))
        check_metric("m", metric | dict(value=None, uncertainty="unidentified",
                                        missing_reason="unknown_number_of_individuals"))

    def test_duplicate_and_nonfinite_json(self):
        f = self.root/"profile.json"
        for bad in ['{"a":1,"a":2}', '{"a":{"k":4,"k":1}}', '{"x":NaN}', '{"a":1e1000}']:
            f.write_text(bad)
            with self.assertRaises(ValueError):
                load(f)

    def test_phred_evidence_is_additive_and_only_absence_is_legacy(self):
        raw, retained = "phred_expected_error", "phred_expected_error_q20"
        self.assertEqual(REFERENCES[raw], ("error", "error_rate", "biological_bases"))
        self.assertNotIn(retained, REFERENCES)
        known = runtime.quality_counts({"#5": 10000}, 20000)
        row = dict(value=(10**-0.2 + 0.01)/2, unit="errors_per_base", scope="raw_short_read_prefix",
                   numerator=None, denominator=20000, denominator_unit="scored_bases",
                   uncertainty="descriptive_only", missing_reason=None)
        kept = row | dict(value=0.01, denominator=10000, denominator_unit="retained_scored_bases")
        check_metrics({raw: row}, known)
        check_metrics({raw: row, retained: kept}, known)
        for bad in (None, {}, row, kept | dict(value=0.009), kept | dict(value=0.010000000000000002),
                    kept | dict(denominator=9999), kept | dict(denominator_unit="scored_bases"),
                    kept | dict(scope="sites"), kept | dict(unit="fraction"),
                    kept | dict(numerator=100), kept | dict(uncertainty="limited_support"),
                    kept | dict(value=None, missing_reason="few", uncertainty="unidentified")):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                check_metrics({raw: row, retained: bad}, known)
        with self.assertRaises(ValueError):
            check_metrics({raw: row | dict(value=0.01), retained: kept}, known)
        masked = runtime.quality_counts({"!": 20000}, 20000)
        empty = kept | dict(value=None, denominator=0, uncertainty="no_evidence",
                            missing_reason="no_retained_base_qualities")
        check_metrics({raw: row | dict(value=1), retained: empty}, masked)
        with self.assertRaises(ValueError):
            check_metrics({raw: row | dict(value=1), retained: empty | dict(missing_reason="few")},
                          masked)

    def test_metadata_only_changes_declared_applicability(self):
        self.assertIsNone(supplied(SMALL[1], False)["individuals"])
        self.assertEqual(supplied(SMALL[1], True)["individuals"], 2)
        blind = {"supplied": {}, "metrics": {HET: None, "expressed_pi": 0.02}, "evidence": {}}
        changed = {"supplied": {"individuals": 1},
                   "metrics": {HET: 0.04, "expressed_pi": 0.02}, "evidence": {}}
        compare_metadata(blind, changed)
        with self.assertRaises(ValueError):
            compare_metadata(blind, changed | {"evidence": {"sites": 5}})

    def test_spectrum_false_is_a_call_and_null_needs_reason(self):
        fit = dict(multiple_template_windows=0, all_depth_multiple_template_windows=0,
                   depth_qualified_biallelic=0, maf_deciles_folded=[0]*5, depth_ge_50=0,
                   low_maf_depth_ge_50=0, fits=[], all_depth_fits=[], dosage_pattern=None,
                   heterogeneous_excess=None, dosage_abstention="few", heterogeneity_abstention="few")
        metrics = {"biallelic_multiple_template_fraction": {"numerator": 0}}
        check_spectrum(fit, metrics, [[0]*10]*3)
        for override in (dict(dosage_pattern="1/2"), dict(heterogeneity_abstention=None),
                         dict(dosage_abstention=""), dict(heterogeneous_excess=False)):
            with self.assertRaises(ValueError):
                check_spectrum(fit | override, metrics, [[0]*10]*3)
        known = dict(shape="1/2", heterogeneous_reference=False, biallelic=26,
                     variable=26, donors=1, ploidy=2)
        called = fit | dict(heterogeneous_excess=False, heterogeneity_abstention=None,
                            multiple_template_windows=25, all_depth_multiple_template_windows=26)
        rows = [spectrum_row(known, f) for f in (fit, called)]
        with Tables(self.root) as out:
            spectrum_summary(out, rows)
        with (self.root/"spectrum_summary.tsv").open() as stream:
            _, row = csv.DictReader(stream, delimiter="\t")
        self.assertEqual((row["calls"], row["abstentions"], row["agree"]), ("1", "1", "1"))
        self.assertEqual((row["truth_sites"], row["main_fit_sites"]), ("52", "25"))

    def test_phase_line_and_real_edit_counts(self):
        stats = runtime.phase_line("other output\n" + LOG)
        self.assertIsNone(stats["raw_pi"])
        before = {"tx1": "AAAA", "tx2": "CCCC"}
        after = before | {"tx1": "ACAC"}
        raw = dict(fragments=3, read_bases=600, motif_hits=0)
        runtime.check_phase(stats, before, after, raw, None)
        for override in [dict(fragments=2), dict(substitutions=0), dict(changed=2), dict(records=1)]:
            with self.assertRaises(ValueError):
                runtime.check_phase(stats | override, before, after, raw, None)
        for line in ["", LOG*2, LOG.replace("records=2", ""), LOG.replace("placed=2", "bases=2")]:
            with self.assertRaises(ValueError):
                runtime.phase_line(line)

    def test_phase_error_uses_the_supported_maximum_for_each_schema_one_release(self):
        before = {"tx1": "AAAA", "tx2": "CCCC"}
        after = before | {"tx1": "ACAC"}
        stats = runtime.phase_line(LOG) | dict(fragments=100, prefix_eligible=100,
                                              unflagged_min=100, bases=20000)
        known = dict(fragments=100, read_bases=20000, motif_hits=0, extra_identical_pairs=0)
        metrics = dict(biallelic_multiple_template_fraction=dict(numerator=0, denominator=0),
                       expressed_pi=dict(denominator=0, value=None),
                       phred_expected_error=dict(denominator=20000, value=0.04),
                       mate_error_proxy=dict(denominator=999, value=0.03),
                       singleton_disagreement=dict(denominator=999, value=0.02))
        new = dict(phred_expected_error_q20=dict(denominator=10000, value=0.001))
        sparse = dict(phred_expected_error_q20=dict(denominator=9999, value=0.001))
        # Fully masked reads leave no centers for the empirical proxies either.
        absent = dict(denominator=0, value=None)
        masked = dict(phred_expected_error_q20=absent, mate_error_proxy=absent,
                      singleton_disagreement=absent)
        mate = dict(mate_error_proxy=dict(denominator=1000, value=0.03))
        quiet = dict(mate_error_proxy=dict(denominator=1000, value=0.0005))
        zero = dict(mate_error_proxy=dict(denominator=1000, value=0.0))
        single = dict(singleton_disagreement=dict(denominator=1000, value=0.02))
        for changes, expected, wrong in [
            ({}, 0.04, 0.001), (new, 0.001, 0.04),
            (masked, None, 0.0), (sparse, None, 0.001), (new, 0.001, None),
            (sparse | zero, 0.0, None),
            (sparse | quiet, 0.0005, 0.001), (new | quiet, 0.001, 0.0005),
            (sparse | single, 0.02, None), (new | single, 0.02, 0.001),
            (new | mate | single, 0.03, 0.02),
        ]:
            with self.subTest(changes=changes, expected=expected, wrong=wrong):
                report = dict(metrics=metrics | changes)
                runtime.check_phase(stats | dict(error_proxy=expected), before, after, known, report)
                with self.assertRaisesRegex(ValueError, "phase error evidence"):
                    runtime.check_phase(stats | dict(error_proxy=wrong), before, after, known, report)
        # A sparse retained metric cannot make the old, well-supported raw mean eligible.
        with self.assertRaisesRegex(ValueError, "phase error evidence"):
            runtime.check_phase(stats | dict(error_proxy=0.04), before, after, known,
                                dict(metrics=metrics | sparse))

    def test_limited_report_cannot_drop_the_new_metric_as_legacy(self):
        options = argparse.Namespace(mintx="mintx", baseline=None, candidate_arg=[])
        run = dict(primary_sha256="same", alternate_sha256="same")
        full = runtime.Product({}, {}, {"metrics": {"phred_expected_error_q20": {}}}, {}, run)
        limited = runtime.Product({}, {}, {"metrics": {}}, {}, run)
        with patch.object(runtime, "invoke", side_effect=[full, full, full, full, limited]), \
                self.assertRaisesRegex(ValueError, "limited profile changed Phred"):
            runtime.replay(self.root, options, SMALL[0], {}, ())

    def test_missing_product_and_mutated_input_abort(self):
        for name in runtime.MATES:
            (self.root/name).write_text("a")
        hashes = tuple(runtime.digest(self.root/name) for name in runtime.MATES)
        args = (self.root, sys.executable, [], "combined", SMALL[0], {}, hashes)
        with patch.object(runtime, "measure", return_value=("", {})):
            with self.assertRaises(FileNotFoundError):
                runtime.invoke(*args)
            (self.root/"r2.fq").write_text("b")
            with self.assertRaisesRegex(ValueError, "input changed"):
                runtime.invoke(*args)

    def test_grouping_preserves_missing_seed_and_units(self):
        with Tables(self.root) as out:
            pairs = Contrasts(out, SMALL, [31, 79])
            left = {"m": Point(0.5, 100, 0.4, 150)}
            for seed, point in [(31, Point(0.7, 20, 0.5, 160)), (79, Point(None, 0, 0.5, 160, "few"))]:
                pairs.compare(seed, "base", "blind", "test", "blind", left, {"m": point})
            pairs.finish()
        with (self.root/"paired_summary.tsv").open() as stream:
            row, = csv.DictReader(stream, delimiter="\t")
        self.assertEqual((row["complete"], row["missing"], row["truth_pairs"]), ("1", "1", "2"))
        self.assertAlmostEqual(float(row["mean_delta"]), 0.2)
        self.assertAlmostEqual(float(row["mean_delta_minus_truth_delta"]), 0.1)
        with text_input(self.root/"contrasts.tsv.gz") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        self.assertEqual(rows[1]["missing"], "few")
        self.assertEqual(rows[0]["truth_support"], "160")

    def test_incomplete_group_and_negative_control_refused(self):
        with Tables(self.root) as out:
            grouped = Contrasts(out, SMALL, [31, 79])
            with self.assertRaises(ValueError):
                grouped.record_seed(31, {})
            with self.assertRaises(ValueError):
                grouped.compare(31, "a", "x", "b", "y", {"q": Point(0, 1)}, {})
        with self.assertRaisesRegex(ValueError, "hashes"):
            benchmark.check_negative({"hashes": ["a"]}, {"hashes": ["b"]})


if __name__ == "__main__":
    unittest.main()
