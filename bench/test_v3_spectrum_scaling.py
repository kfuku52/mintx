import argparse
import contextlib
import io
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest import mock

if __package__:
    from . import v3_spectrum_scaling as scaling
else:
    import v3_spectrum_scaling as scaling


class ScalingTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        self.fasta, self.report = root / "out.fa", root / "report.tsv"
        self.fasta.write_bytes(b">test\nATGC\n")
        self.fields = dict.fromkeys(scaling.DETAILS, "1")
        self.fields.update(engine="v3", organism="eukaryote", input_records="10", threads="1",
                           correction="false", another_field="42")
        self.args = argparse.Namespace(base="base", candidate="candidate", left=self.fasta,
                                       right=self.fasta, mates=[scaling.digest(self.fasta)] * 2,
                                       threads=[1, 4], pairs=5, sample="sample", force_if_off=True,
                                       tmp=root, frozen_fasta=None)

    def checked(self, **changes):
        fields = dict(self.fields, **dict.fromkeys(scaling.TIMERS, "30"))
        fields.update(changes)
        self.report.write_text("".join(f"{k}\t{v}\n" for k, v in fields.items()))
        return scaling.check(self.report, self.fasta, 5, 1, False, self.args.mates[0])

    def test_validation(self):
        sha, fields, times = self.checked()
        self.assertEqual(sha, self.args.mates[0])
        self.assertEqual(list(fields.items()), list(self.fields.items()))
        self.assertEqual(times, dict.fromkeys(scaling.TIMERS, 30))
        for key, value in (("threads", "8"), ("input_records", "11"), ("correction", "maybe"),
                           ("engine", "v2"), ("output_records", "0"), ("build_ms", "-1")):
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.checked(**{key: value})
        self.checked()
        with self.assertRaisesRegex(ValueError, "correction"):
            scaling.check(self.report, self.fasta, 5, 1, True, None)
        with self.report.open("a") as stream:
            stream.write("threads\t1\n")
        with self.assertRaisesRegex(ValueError, "duplicate"):
            scaling.check(self.report, self.fasta, 5, 1, False, None)
        self.fasta.write_bytes(b">test\nATGA\n")
        with self.assertRaisesRegex(ValueError, "frozen"):
            self.checked()

    def test_linux_units_command_and_failure(self):
        self.args.frozen_fasta = "wrong for forced"
        usage = argparse.Namespace(ru_utime=2.25, ru_stime=0.5, ru_maxrss=3072)

        def launch(command, **kwargs):
            self.assertEqual(command[1:3], ["assemble", "--no-default-outputs"])
            self.assertEqual(command[-2:], ["--correction", "on"])
            self.checked(correction="true")
            command[command.index("--report") + 1].write_bytes(self.report.read_bytes())
            command[command.index("-o") + 1].write_bytes(self.fasta.read_bytes())
            return mock.MagicMock()

        with mock.patch.object(scaling, "explicit_outputs", return_value=["--no-default-outputs"]), \
                mock.patch.object(subprocess, "Popen", side_effect=launch), \
                mock.patch.object(scaling.os, "wait4", return_value=(123, 0, usage)) as wait:
            _, _, metrics = scaling.measure("base", self.args, 1, True)
            self.assertEqual(metrics["rss_mib"], 3)
            self.assertEqual(metrics["cpu_s"], 2.75)
            wait.return_value = (123, 1 << 8, usage)
            with self.assertRaises(subprocess.CalledProcessError):
                scaling.measure("base", self.args, 1, True)

    def simulate(self, change=None, auto="false"):
        self.calls = []

        def measure(binary, args, threads, forced):
            self.calls.append((binary, threads, forced))
            fields = dict(self.fields, threads=str(threads), correction="true" if forced else auto)
            i = len(self.calls)
            metrics = dict.fromkeys(scaling.METRICS, 10)
            metrics["build_ms"] = i
            sha = "forced" if forced else "default"
            if change:
                sha = change(i, fields, metrics) or sha
            return sha, fields, metrics

        with mock.patch.object(scaling, "measure", side_effect=measure), \
                contextlib.redirect_stderr(io.StringIO()):
            return list(scaling.rows(self.args))

    def test_alternation_exclusion_and_distinct_forced_arm(self):
        rows = self.simulate()
        self.assertEqual([row["repeats"] for row in rows], [2, 2, 2, 4])
        self.assertEqual([name for name, _, _ in self.calls[:6]],
                         ["candidate", "base", "base", "candidate", "candidate", "base"])
        self.assertEqual(rows[0]["base_build_ms_runs"], "3,6")
        self.assertEqual(rows[1]["base_build_ms_runs"], "10,11")
        self.assertNotEqual(rows[0]["counters_sha256"], rows[1]["counters_sha256"])
        self.assertEqual(rows[0]["normalized_sha256"], rows[1]["normalized_sha256"])
        self.assertEqual(rows[2]["sample"], "sample_forced_on")
        self.assertEqual(rows[2]["correction_mode"], "on")
        self.assertEqual(rows[2]["base_sha256"], "forced")
        self.assertEqual(len(self.simulate(auto="true")), 2)

    def test_additional_pairs_retain_first_measurements(self):
        def change(i, fields, metrics):
            if i in (4, 5):
                metrics["cpu_s"] = 11
            if i == 14:
                metrics["wall_s"] = 15

        rows = self.simulate(change)
        self.assertEqual(rows[0]["candidate_cpu_s_runs"], "11,11,10,10")
        self.assertEqual(rows[0]["extra_pairs_reason"], "cpu_s_increase")
        self.assertEqual(rows[1]["extra_pairs_reason"], "wall_s_spread")

    def test_drift_within_and_across_threads_including_warmups(self):
        for i in (2, 5, 7, 10):
            with self.subTest(i=i), self.assertRaisesRegex(ValueError, "FASTA"):
                self.simulate(lambda n, fields, metrics: "changed" if n == i else None)
            with self.subTest(i=i), self.assertRaisesRegex(ValueError, "non-timing"):
                self.simulate(lambda n, fields, metrics: fields.update(another_field="41")
                              if n == i else None)
        self.args.mates[1] = "wrong"
        with self.assertRaisesRegex(ValueError, "mate"):
            self.simulate()
        self.assertEqual(self.calls, [])
