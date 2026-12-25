"""Exercise the simulator, statistics and CLI without either quantifier or public data."""

import json
import math
import random
import tempfile
import unittest
from argparse import Namespace
from collections import Counter
from pathlib import Path
from unittest.mock import patch

import quant_accuracy as q


class SimulationTests(unittest.TestCase):
    def test_enrichment_changes_only_one_targets_positions(self):
        rng = random.Random(17)
        sequences = {k: "".join(rng.choices("ACGT", k=2400)) for k in "abc"}
        starts, weights = q.sites(sequences)
        draws = q.sample(rng, starts, weights["null"], dict(a=1, b=8, c=2), 12000)
        local = q.enrich_target(rng, sequences, draws, "b")
        self.assertEqual([k for k, _ in draws], [k for k, _ in local])
        self.assertEqual([s for s in draws if s[0] != "b"], [s for s in local if s[0] != "b"])
        preference = dict(zip(starts, weights["sequence"], strict=True))

        def favored(sample):
            return sum(preference[s] == q.END_FACTOR ** 2 for s in sample if s[0] == "b")

        self.assertGreater(favored(local), 2 * favored(draws))

    def test_global_sampling_and_independent_biases(self):
        rng = random.Random(73)
        sequences, mass = q.catalog(rng)
        self.assertEqual((sequences, mass), q.catalog(random.Random(73)))
        self.assertNotEqual(sequences, q.catalog(random.Random(74))[0])
        starts, weights = q.sites(sequences)
        self.assertEqual(len(starts), sum(len(s) - q.INSERT + 1 for s in sequences.values()))
        for kind, bias in weights.items():
            draws = q.sample(rng, starts, bias, mass, q.PAIRS)
            self.assertGreater(len(set(draws)), len(draws) / 2)
            counts = Counter(k for k, _ in draws)
            self.assertEqual(counts.keys(), mass.keys())
            # A naive length correction should work under the null and miss
            # the molecule proportions under each selection mechanism.
            naive = q.tpm({k: counts[k] / (len(s) - q.INSERT + 1) for k, s in sequences.items()})
            tv = sum(abs(naive[k] - v) for k, v in q.tpm(mass).items()) / 2e6
            if kind == "null":
                self.assertLess(tv, 0.05)
            else:
                self.assertGreater(tv, 0.12)
        for i, (k, start) in enumerate(starts):
            self.assertEqual(weights["combined"][i], weights["sequence"][i] * weights["gc"][i])
            if start == 0:
                stop = i + len(sequences[k]) - q.INSERT + 1
                self.assertEqual(len(set(weights["sequence"][i:stop])), 3)
                gc = weights["gc"][i:stop]
                self.assertGreater(max(gc) / min(gc), 2)

    def test_quality_is_the_only_discriminator(self):
        targets, ratios, reads = q.quality_case(random.Random(9))
        origins = Counter()
        self.assertGreater(q.INSERT, q.READ * 2)
        for fragment, quality in reads:
            end = targets["A"].index(fragment[-q.READ:]) + q.READ
            for name, sequence in targets.items():
                ref = sequence[end - q.INSERT:end]
                errors = [i for i, base in enumerate(fragment) if base != ref[i]]
                self.assertEqual(len(errors), 1)
                if quality[errors[0]] == "&":
                    origins[name] += 1
        self.assertEqual(sum(origins.values()), len(reads))
        self.assertEqual(q.tpm(origins), q.tpm(ratios))
        with tempfile.TemporaryDirectory() as folder:
            left, right = q.write_pairs(Path(folder), reads[:1])
            frag, qual = reads[0]
            self.assertEqual(left.read_text().splitlines(), ["@r0/1", frag[:q.READ], "+", qual])
            mate = frag[::-1][:q.READ].translate(str.maketrans("ACGT", "TGCA"))
            self.assertEqual(right.read_text().splitlines(), ["@r0/2", mate, "+", "I" * q.READ])


class StatisticsTests(unittest.TestCase):
    def test_midrank_and_ercc_composition_include_zeros_exclude_sirvs(self):
        truth = q.tpm(dict(zip("abcd", [1, 1, 2, 4])))
        fit = {k: q.Estimate(x, 1000 * x) for k, x in zip("abcdS", [0, 0, 4, 2, 994])}
        result = q.score(truth, fit, spike=True)
        self.assertAlmostEqual(result["spearman"], 7 / 9)
        self.assertAlmostEqual(result["total_variation"], 5 / 12)
        self.assertEqual(result["detected"], 2)
        self.assertEqual(result["assigned"], 6)
        self.assertEqual(result["assigned_total"], 1000)
        empty = q.score(truth, dict.fromkeys(fit, q.Estimate(0, 0)), spike=True)
        self.assertIsNone(empty["spearman"])
        self.assertIsNone(empty["total_variation"])

    def test_fold_changes_center_direction_and_threshold(self):
        truth = dict(enumerate([2, -2, 2, 0, 0, 0, 0]))
        fitted = [2, -2, -2, 1, 0, 0, 0]
        groups = {
            "A": [dict.fromkeys(truth, n) for n in (88, 110)],
            "B": [{i: 200 * 2**x - 1 for i, x in enumerate(fitted)}] * 2,
        }
        result = q.fold_changes(groups, truth)
        self.assertEqual(result["median_shift"], 1)
        self.assertEqual(result["directional_recall"], 2 / 3)
        self.assertEqual(result["wrong_direction"], 1)
        self.assertEqual(result["false_change_rate_unchanged"], 1 / 4)
        self.assertAlmostEqual(result["mae"], 5 / 7)
        self.assertAlmostEqual(result["rmse"], math.sqrt(17 / 7))

    def test_bootstrap_sd_and_each_sum(self):
        samples = [{"minor": q.Estimate(x, 500 * x), "major": q.Estimate(2000 - x, 1e6 - 500 * x)}
                   for x in (481, 500, 519)]
        result = q.bootstrap_stats(samples)
        self.assertAlmostEqual(result["binomial_sd"], math.sqrt(375))
        self.assertEqual(result["sample_sd"], 19)
        self.assertTrue(result["sums_ok"])
        self.assertFalse(q.bootstrap_stats(samples[:1] * 3)["sd_within_20_percent"])
        for i, offset in enumerate((-1, 1)):
            x = samples[i]["minor"]
            samples[i]["minor"] = q.Estimate(x.count + offset, x.tpm - offset)
        result = q.bootstrap_stats(samples)
        self.assertFalse(result["sums_ok"])
        self.assertEqual(result["max_tpm_sum_error"], 1)
        self.assertEqual(result["max_count_sum_error"], 1)


class TableTests(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)

    def test_reject_invalid_estimates(self):
        path = self.root / "test.tsv"
        header = "Name\tNumReads\tTPM\n"
        good = "a\t1\t1000000\n"
        for content in [
            header, header + good * 2, header + "b\t1\t0", header + "a\t1",
            header + "a\t1\t2\t3", header + "a\t-1\t0", header + "a\tinf\t1",
            header + "a\t1\tnan", "Name\tTPM\tTPM\n" + good,
            "Name\tNumReads\tTPM\tTPM\na\t1\t2\t2", "Replicate\t" + header + "1\t" + good,
        ]:
            with self.subTest(content=content), self.assertRaises(ValueError):
                path.write_text(content)
                q.estimates(path, {"a"})
        for ids in ((0, 1), (1, 3), (1, 1), (1,)):
            path.write_text("Replicate\t" + header + "".join(f"{i}\t{good}" for i in ids))
            with self.subTest(ids=ids), self.assertRaises(ValueError):
                q.estimates(path, {"a"}, 2)

    def test_spike_catalog_and_roles(self):
        reference = self.root / "reference"
        reference.mkdir()
        fasta = reference / "SIRV_ERCC.truth.fa"
        truth = fasta.with_suffix(".tsv")
        controls = [f"ERCC-{i:05}" for i in range(92)]
        fasta.write_text("".join(f">{name}\nACGT\n" for name in [*controls, "SIRV1"]))
        rows = "transcript\tgene\tconcentration\tstructural\tabundance\tspike_class\n"
        rows += "".join(f"{name}\t{name}\t{i+1}\t0\t1\tERCC\n" for i, name in enumerate(controls))
        sirv = "SIRV1\tgene\t1\t1\t0\tSIRV\n"
        truth.write_text(rows + sirv)
        args = Namespace(spike_root=self.root)
        with patch.object(q, "compare") as compare:
            q.spike_case(args)
            _, catalog, reads, concentrations = compare.call_args.args
            self.assertEqual(catalog, fasta)
            self.assertEqual(reads, [self.root / f"data/ERR1898120_{i}.fastq.gz" for i in (1, 2)])
            self.assertEqual(list(concentrations), controls)
            self.assertIn("SIRV1", compare.call_args.kwargs["spike_ids"])
            for bad in (rows, rows + sirv * 2, rows + sirv.replace("SIRV1", "other"),
                        rows + sirv.replace("0\tSIRV", "1\tSIRV")):
                truth.write_text(bad)
                with self.assertRaises(ValueError):
                    q.spike_case(args)

    def test_synthetic_cli_and_byte_invariants(self):
        output = self.root / "results.json"
        seed = str(2**64 - 1)
        argv = ["--mintx", "new", "--baseline", "old", "--output", str(output), "--seed", seed]

        def quant(command, *, check, timeout):
            binary, _, _, fasta, _, left, _, right, _, out, _, threads, *flags = command
            self.assertEqual(command[1:3], ["quant", "--transcripts"])
            self.assertEqual(command[4:11:2], ["-1", "-2", "-o", "-t"])
            self.assertTrue(check and timeout > 0)
            self.assertEqual(threads, "4")
            self.assertTrue(left.is_file() and right.is_file())
            if binary == "old":
                self.assertFalse(flags)
            elif "--bootstraps" not in flags:
                self.assertEqual(flags, q.MODES[out.stem])
            ids = [s[1:] for s in fasta.read_text().splitlines() if s.startswith(">")]
            header = "Name\tNumReads\tTPM\n"
            rows = [f"{k}\t1\t{1e6 / len(ids)}\n" for k in ids]
            if "--bootstraps" in flags:
                self.assertEqual(flags[-2:], ["--bootstrap-seed", seed])
                count = int(flags[flags.index("--bootstraps") + 1])
                path = flags[flags.index("--bootstrap-out") + 1]
                path.write_text("Replicate\t" + header + "".join(
                    f"{i}\tminor\t500\t250000\n{i}\tmajor\t1500\t750000\n"
                    for i in range(1, count + 1)))
            text = header + "".join(rows)
            if change_bytes and (binary == "old" or "--bootstraps" in flags):
                text = text.replace("\n", "\r\n")  # equal values, different bytes
            out.write_bytes(text.encode())

        with patch.object(q.subprocess, "run", quant):
            change_bytes = False
            self.assertEqual(q.main(argv), 0)
            original = output.read_bytes()
            self.assertEqual(q.main(argv), 0)
            self.assertEqual(output.read_bytes(), original)
            change_bytes = True
            self.assertEqual(q.main(argv), 1)
        self.assertNotIn(str(self.root), output.read_text())
        report = json.loads(output.read_text())
        self.assertEqual(set(report),
                         {"parameters", "libraries", "default_bytes_equal", "fold_changes"})
        self.assertEqual(report["parameters"]["modes"], q.MODES)
        self.assertEqual(len(report["libraries"]), 12)
        self.assertFalse(report["default_bytes_equal"])
        cases = report["libraries"]
        boot = cases["resampling"]["bootstrap"]
        self.assertFalse(boot["point_bytes_equal"])
        self.assertEqual(boot["sd_ratio"], 0)
        self.assertEqual(cases["null"]["truth_tpm"], cases["gc"]["truth_tpm"])
        self.assertNotEqual(cases["null"]["sampled_pairs"], cases["gc"]["sampled_pairs"])
        self.assertEqual(cases["quality"]["quality"]["mae_tpm"], 300000)
        self.assertEqual(report["fold_changes"]["enhanced"]["directional_recall"], 0)

    def test_auto_bias_cli_and_independent_checks(self):
        output = self.root / "auto.json"
        argv = ["--auto-bias", "--mintx", "new", "--baseline", "old", "--output", str(output)]
        modes = {
            "default": [], "uncorrected": ["--no-bias"],
            "sequence": ["--seq-bias"], "gc": ["--gc-bias"],
            "both": ["--seq-bias", "--gc-bias"], "quality": ["--no-bias", "--quality-aware"],
            "enhanced": ["--gc-bias", "--seq-bias", "--quality-aware"],
        }
        raw_key = "baseline_uncorrected_bytes_equal"
        auto_key = "default_both_bytes_equal"

        def quant(command, *, check, timeout):
            binary, _, _, fasta, _, left, _, right, _, out, _, _, *flags = command
            mode = out.stem
            ids = [s[1:] for s in fasta.read_text().splitlines() if s.startswith(">")]
            header = "Name\tNumReads\tTPM\n"
            if mode == "baseline":
                self.assertEqual((binary, flags), ("old", []))
                libraries.append((fasta, left, right))
            else:
                self.assertEqual(binary, "new")
                self.assertEqual((fasta, left, right), libraries[-1])
            if mode == "point":
                self.assertEqual(flags, ["--bootstraps", str(q.BOOT_REPS), "--bootstrap-out",
                                         flags[3], "--bootstrap-seed", "42"])
                minor = 501 if breach == "sums" else 500
                flags[3].write_text("Replicate\t" + header + "".join(
                    f"{i}\tminor\t{minor}\t250000\n{i}\tmajor\t1500\t750000\n"
                    for i in range(1, q.BOOT_REPS + 1)))
            elif mode != "baseline":
                self.assertEqual(flags, modes[mode])

            # Raw, automatic and quality-aware fits intentionally disagree.
            counts = dict.fromkeys(ids, 1)
            if mode not in ("baseline", "uncorrected"):
                counts[ids[0]] = 2 if "--quality-aware" in flags else len(libraries) + 2
            text = header + "".join(f"{k}\t{counts[k]}\t{v}\n" for k, v in q.tpm(counts).items())
            # Change only the quality library (or the bootstrap point output).
            if mode == breach and (ids == ["A", "B"] or mode == "point"):
                text = text.replace("\n", "\r\n")
            out.write_bytes(text.encode())

        for breach in (None, "uncorrected", "both", "point", "sums"):
            libraries = []
            with self.subTest(breach=breach), patch.object(q.subprocess, "run", quant):
                self.assertEqual(q.main(argv), int(breach is not None))
                report = json.loads(output.read_text())
                cases = report["libraries"]
                self.assertEqual(len(libraries), len(cases))
                self.assertEqual(report["parameters"]["modes"], modes)
                self.assertNotIn("default_bytes_equal", report)
                for key, mode in [(raw_key, "uncorrected"), (auto_key, "both")]:
                    self.assertEqual(report[key], breach != mode)
                    for label, case in cases.items():
                        self.assertEqual(case[key], breach != mode or label != "quality")
                boot = cases["resampling"]["bootstrap"]
                self.assertEqual(boot["point_bytes_equal"], breach != "point")
                self.assertEqual(boot["sums_ok"], breach != "sums")
                self.assertEqual(sum(boot["point_counts"].values()),
                                 cases["resampling"]["default"]["assigned"])
                if breach is None:
                    self.check_auto_libraries(report)

    def check_auto_libraries(self, report):
        cases = report["libraries"]
        for case in cases.values():
            self.assertNotEqual(case["uncorrected"]["tpm"], case["default"]["tpm"])
            self.assertEqual(case["default"], case["both"])
            self.assertNotEqual(case["default"]["tpm"], case["enhanced"]["tpm"])
        self.assertIn("quality", cases["quality"])
        for kind in ("sequence", "gc"):
            self.assertIn(kind, cases[kind])
            self.assertIn(kind, cases["null"])
        change = report["fold_changes"]
        self.assertNotEqual(change["uncorrected"]["rmse"], change["default"]["rmse"])
        self.assertEqual(change["default"], change["both"])

        sequences, _ = q.catalog(random.Random(42))

        def naive_tv(label):
            case = cases[label]
            fit = q.tpm({k: n / (len(sequences[k]) - q.INSERT + 1)
                         for k, n in case["sampled_pairs"].items()})
            return sum(abs(fit[k] - v) for k, v in case["truth_tpm"].items()) / 2e6

        self.assertEqual(cases["weak_combined"]["truth_tpm"], cases["null"]["truth_tpm"])
        self.assertLess(naive_tv("null"), 0.05)
        self.assertTrue(0.05 < naive_tv("weak_combined") < 0.15)
        self.assertGreater(naive_tv("combined"), 0.15)
        control, local = cases["dominant_null"], cases["local_sequence"]
        target = local["dominant_target"]
        self.assertEqual(target, control["dominant_target"])
        self.assertAlmostEqual(local["truth_tpm"][target], 500000)
        self.assertEqual(local["truth_tpm"], control["truth_tpm"])
        self.assertEqual(local["sampled_pairs"], control["sampled_pairs"])
        self.assertLess(local["distinct_starts"], control["distinct_starts"])
        self.assertLess(naive_tv("local_sequence"), 0.05)
        for case in (control, local):
            for mode in ("default", "uncorrected", "both", "sequence", "enhanced"):
                fit = case[mode]
                errors = [abs(fit["tpm"][k] - v)
                          for k, v in case["truth_tpm"].items() if k != target]
                self.assertAlmostEqual(fit["off_target_mae_tpm"], sum(errors) / len(errors))


if __name__ == "__main__":
    unittest.main()
