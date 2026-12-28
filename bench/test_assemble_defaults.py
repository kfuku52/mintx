"""Check output comparisons and the recorded four-way measurements."""
from contextlib import redirect_stderr, redirect_stdout
import gzip
from io import StringIO
import json
from pathlib import Path
from statistics import median
import sys
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import assemble_defaults as bench
else:
    import assemble_defaults as bench


class EvidenceDestination(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.output = self.root / "measurements.json"
        self.binaries = [self.root / name for name in ("old", "new")]
        self.mates = [self.root / pattern.format(side)
                      for pattern in bench.SAMPLES.values() for side in (1, 2)]
        for path in self.binaries + self.mates:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"input")
        self.compare = self.enterContext(patch.object(bench, "compare", wraps=bench.compare))

    def invoke(self, output):
        args = ["assemble_defaults.py", *map(str, self.binaries), str(output), "--work", str(self.root)]
        with patch.object(sys, "argv", args):
            bench.main()

    def reject(self, output):
        with redirect_stderr(StringIO()) as err, self.assertRaises(SystemExit) as caught:
            self.invoke(output)
        self.assertEqual(caught.exception.code, 2)
        self.assertIn("evidence", err.getvalue())

    def test_all_inputs_protected_before_first_trial(self):
        for path in self.binaries + self.mates:
            with self.subTest(path=path.name):
                self.reject(path)
                for link in (self.output.symlink_to, self.output.hardlink_to):
                    link(path)
                    self.reject(self.output)
                    self.assertTrue(self.output.samefile(path))
                    self.output.unlink()
                self.assertEqual(path.read_bytes(), b"input")
        self.compare.assert_not_called()

    def test_directory_syntax_never_replaces_an_existing_file(self):
        target = self.root / "README.md"
        target.write_bytes(b"keep")
        for raw in (f"{target}/", f"{target}/."):
            with self.subTest(raw=raw):
                with redirect_stderr(StringIO()) as err, self.assertRaises(SystemExit) as caught:
                    self.invoke(raw)
                self.assertEqual(caught.exception.code, 2)
                self.assertIn(repr(raw), err.getvalue())
                self.compare.assert_not_called()
                self.assertEqual(target.read_bytes(), b"keep")

    def test_late_input_alias_is_preserved(self):
        def compare(*args):
            if not self.output.exists():
                self.output.hardlink_to(self.mates[-1])
            return {}

        self.compare.side_effect = compare
        self.reject(self.output)
        self.assertTrue(self.output.samefile(self.mates[-1]))
        self.assertEqual(self.output.read_bytes(), b"input")

    def test_success_replaces_instead_of_truncating_previous_evidence(self):
        self.compare.return_value = {}
        self.output.write_bytes(b"previous")
        backup = self.root / "backup"
        backup.hardlink_to(self.output)
        self.invoke(self.output)
        self.assertEqual(backup.read_bytes(), b"previous")
        evidence = json.loads(self.output.read_bytes())
        self.assertEqual(evidence["samples"].keys(), bench.SAMPLES.keys())
        digest = bench.sha(b"input")
        self.assertEqual(evidence["binary_sha256"], dict(old=digest, new=digest))
        for sample in evidence["samples"].values():
            self.assertEqual(sample["mates_sha256"], [digest, digest])

    def test_input_change_during_hashing_stops_before_warmup(self):
        sha256 = bench.sha256

        def digest(path):
            if path == self.binaries[0].resolve():
                self.mates[-1].write_bytes(b"changed")
            return sha256(path)

        with patch.object(bench, "sha256", digest), self.assertRaisesRegex(ValueError, "benchmark file changed"):
            self.invoke(self.output)
        self.compare.assert_not_called()
        self.assertFalse(self.output.exists())

    def test_replacement_during_trial_stops_even_with_identical_outputs(self):
        self.output.write_bytes(b"previous")
        mate = self.mates[0]
        mate.write_bytes(gzip.compress(b"reads", mtime=1))
        for path, data in [(self.binaries[1], b"input"), (mate, gzip.compress(b"reads", mtime=2))]:
            with self.subTest(path=path), patch.object(bench, "trial") as trial:
                replacement = self.root / "replacement"
                replacement.write_bytes(data)

                def constant_trial(*args):
                    if trial.call_count == 5:
                        replacement.replace(path)
                    return {"wall_s": 1, "manifest": "stable"}, {}, {}, {bench.OUTPUT: b"same"}

                trial.side_effect = constant_trial
                with redirect_stdout(StringIO()), self.assertRaisesRegex(ValueError, "benchmark file changed"):
                    self.invoke(self.output)
                self.assertEqual(trial.call_count, 5)
                self.assertEqual(self.output.read_bytes(), b"previous")

    def test_previous_sample_still_protected_at_publication(self):
        def compare(*args):
            if self.compare.call_count == 2:
                self.mates[0].unlink()
            return {}

        self.compare.side_effect = compare
        with self.assertRaisesRegex(ValueError, "benchmark file removed"):
            self.invoke(self.output)
        self.assertFalse(self.output.exists())


class OutputChecks(unittest.TestCase):
    def test_only_known_times_are_ignored(self):
        lines = (b"threads\t4\ninput_records\t2000000\noutput_records\t2\n"
                 b"representative_records\t1\nother_ms\t12\n")
        report = lines + b"".join(f"{key}\t0\n".encode() for key in bench.TIMES)
        self.assertEqual(bench.stable_report(report)[0], lines)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            bench.stable_report(report + b"threads\t4\n")
        with self.assertRaises(ValueError):
            bench.stable_report(report.replace(b"2000000", b"1999998"))

    def test_evidence(self):
        path = Path(__file__).resolve().parents[1] / "docs/evidence/assemble_defaults.json"
        evidence = json.loads(path.read_bytes())
        self.assertEqual(evidence["threads"], 4)
        self.assertEqual(evidence["samples"].keys(), bench.SAMPLES.keys())
        for sample in evidence["samples"].values():
            self.assertEqual(sample["pairs"], 1_000_000)
            self.assertEqual(len(sample["manifests"]), 2)
            self.assertEqual(len({m[bench.OUTPUT] for m in sample["manifests"].values()}), 1)
            for key, files in sample["manifests"].items():
                self.assertEqual(key, bench.sha(json.dumps(files, sort_keys=True).encode()))
                for digest in files.values():
                    self.assertRegex(digest, r"^[0-9a-f]{64}$")
            runs = sample["runs"]
            self.assertEqual(len(runs), 20)
            self.assertEqual({r["arm"] for r in runs[4::4]}, set(bench.ARMS))
            for arm in bench.ARMS:
                group = [r for r in runs if r["arm"] == arm]
                self.assertEqual([r["repeat"] for r in group], list(range(5)))
                names = {bench.OUTPUT, "stderr"}
                if arm in ("new_default", "old_explicit"):
                    names.update(bench.OPTIONS.values())
                for row in group:
                    self.assertEqual(sample["manifests"][row["manifest"]].keys(), names)
                    self.assertGreater(row["wall_s"], 0)
                    self.assertGreater(row["rss_bytes"], 0)
                for metric, value in sample["medians"][arm].items():
                    self.assertEqual(median(row[metric] for row in group[1:]), value)
