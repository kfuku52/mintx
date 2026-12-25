import gzip
import hashlib
import io
import json
import math
import random
import subprocess
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import quant_bias_split as bench


# Mate sequences, independently calculated sequence and GC log odds.
CASES = [
    ("AGtt", "CTaa", 2.2, -3),
    ("ACGC", "GTCG", -2.2, 3),
    ("GATC", "ATGC", 0, 0),
    ("NC", "GNCA", 0, 3),
    ("T", "NN", 0, -6),
    ("NN", "N", 0, 0),
]
HEADER = "Name\tTPM\tNumReads\n"


def record(i, mate, seq):
    return f"@r{i}/{mate} {mate}:N:0:ACGT\n{seq}\n+r{i}/{mate}\n{'I' * len(seq)}\n".encode()


class BiasSplitTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.left, self.right = self.root / "R1.fq.gz", self.root / "R2.fq"
        self.fa, self.output = self.root / "private catalog.fa", self.root / "result.json"
        self.fa.write_text(">x first\nAT\nGC\n>y\nAACG\n>z\nCCGT\n")
        self.argv = ["--mintx", sys.executable, "--transcripts", str(self.fa),
                     "--left", str(self.left), "--right", str(self.right),
                     "--seed", "211", "--output", str(self.output)]

    def library(self):
        pairs = [(record(i, 1, a), record(i, 2, b)) for i, (a, b, *_) in enumerate(CASES * 10)]
        self.left.write_bytes(gzip.compress(b"".join(a for a, b in pairs)))
        self.right.write_bytes(b"".join(b for a, b in pairs))
        return pairs

    def test_logistic_selection(self):
        for a, b, end, gc in CASES:
            for case, z in (("null", 0), ("sequence", end), ("gc", gc), ("joint", end + gc)):
                p = bench.probability(a.upper().encode(), b.upper().encode(), *bench.WEIGHTS[case])
                self.assertAlmostEqual(p, 1 / (1 + math.exp(-z)), msg=(case, a, b))

    def test_replay_and_report(self):
        pairs = self.library()
        expected = {}
        for case in ("null", "sequence", "gc", "joint"):
            rng = random.Random(211)
            groups = {"A": [], "B": []}
            for pair, (_, _, end, gc) in zip(pairs, CASES * 10, strict=True):
                z = {"null": 0, "sequence": end, "gc": gc, "joint": end + gc}[case]
                groups["A" if rng.random() < 1 / (1 + math.exp(-z)) else "B"].append(pair)
            expected[case] = groups

        calls = {}
        folders = []

        def quant(cmd, **kwargs):
            self.assertEqual(cmd[:4], [Path(sys.executable), "quant", "--transcripts", self.fa])
            self.assertEqual(cmd[cmd.index("-t") + 1], "4")
            self.assertIn(cmd[12:], ([], ["--no-bias"]))
            left, right, out = (cmd[cmd.index(flag) + 1] for flag in ("-1", "-2", "-o"))
            if left.parent not in folders:
                self.assertTrue(all(not p.exists() for p in folders))
                folders.append(left.parent)
            case = list(expected)[folders.index(left.parent)]
            side = left.name[0]
            group = expected[case][side]
            self.assertEqual(left.read_bytes(), b"".join(a for a, b in group))
            self.assertEqual(right.read_bytes(), b"".join(b for a, b in group))
            key = case, side
            auto = "--no-bias" not in cmd
            if auto:
                calls[key] = left, right
            else:
                self.assertEqual(calls[key], (left, right))
            # Reorder B, keep unsupported z, make auto less similar than no_bias.
            x = (750000 if auto else 500000) if side == "A" else 250000
            rows = [f"x\t{x}\t1.25\n", f"y\t{1000000-x}\t0.75\n", "z\t0\t0\n"]
            out.write_text(HEADER + "".join(rows if side == "A" else reversed(rows)))
            log = f"assigned 2/{len(group)} bias warning {left} {self.fa} /private/unrelated"
            return subprocess.CompletedProcess(cmd, 0, stderr=log)

        with patch.object(bench.subprocess, "run", side_effect=quant) as run:
            bench.main(self.argv)
        self.assertEqual(run.call_count, 16)
        self.assertTrue(all(not p.exists() for p in folders))
        raw = self.output.read_text()
        self.assertNotIn(str(self.root), raw)
        self.assertNotIn("/private/", raw)
        report = json.loads(raw)
        self.assertEqual(report["pairs"], len(pairs))
        digest = hashlib.sha256(b"".join(a + b for a, b in pairs)).hexdigest()
        self.assertEqual(report["interleaved_fastq_sha256"], digest)
        self.assertEqual(report["transcripts"], 3)
        self.assertEqual(report["parameters"]["seed"], 211)
        self.assertEqual(report["parameters"]["modes"], {"auto": [], "no_bias": ["--no-bias"]})
        self.assertEqual(report["scenarios"]["null"]["mean_p_A"], 0.5)
        for case, groups in expected.items():
            result = report["scenarios"][case]
            self.assertEqual(result["pairs"], {s: len(g) for s, g in groups.items()})
            self.assertEqual(result["auto"]["tv"], 0.5)
            self.assertEqual(result["no_bias"]["tv"], 0.25)
            self.assertEqual(result["tv_auto_minus_no_bias"], 0.25)
            for mode in ("auto", "no_bias"):
                for s in groups:
                    stats = result[mode][s]
                    self.assertEqual(stats["assigned"], 2)
                    self.assertEqual(stats["tpm_sum"], 1e6)
                    self.assertIn(f"assigned 2/{len(groups[s])} bias warning", stats["stderr"])

    def test_fastq_validation(self):
        left = b"@a\nAC\n+\nII\n"
        right = b"@a\nTG\n+\nII\n"
        paths = {s: [self.root / f"{s}{i}" for i in (1, 2)] for s in "AB"}
        args = SimpleNamespace(left=self.left, right=self.right, seed=211)
        for bad in (b"", left * 2, left[1:], left[:-3], left.replace(b"AC", b""),
                    left.replace(b"@", b"!"), left.replace(b"AC", b"A*"),
                    left.replace(b"+", b"-"), left.replace(b"+", b"+b"),
                    left.replace(b"II", b"I"), left.replace(b"II", b"I "),
                    left.replace(b"a", b"b"), left.replace(b"a", b"a/2"),
                    left.replace(b"a", b"a 2:N:0:AA")):
            with self.subTest(bad=bad):
                self.left.write_bytes(gzip.compress(left * 8 + bad))
                self.right.write_bytes(right * 9)
                with self.assertRaises(ValueError):
                    bench.split(args, paths, bench.WEIGHTS["null"])
        for n in (0, 1):
            self.left.write_bytes(gzip.compress(left * n))
            self.right.write_bytes(right * n)
            with self.assertRaisesRegex(ValueError, "empty"):
                bench.split(args, paths, bench.WEIGHTS["null"])

    def test_catalog(self):
        self.fa.write_bytes(gzip.compress(self.fa.read_bytes()))
        self.assertEqual(bench.catalog(self.fa), {"x", "y", "z"})
        for bad in ("", ">\nAC", ">x\nAC\n>x extra\nAG", "AG", ">x", ">x\n>y\nAG"):
            self.fa.write_text(bad)
            with self.assertRaises(ValueError):
                bench.catalog(self.fa)

    def test_quant_validation(self):
        table = self.root / "test.tsv"
        first, second = "x\t500000\t0.4\n", "y\t500000\t0.6\n"
        for header in ("Name\tTPM\tLength\n", "Name\tTPM\tTPM\tNumReads\n",
                       "Name\tTPM\tNumReads\tReplicate\n"):
            table.write_text(header + first + second)
            with self.assertRaisesRegex(ValueError, "columns"):
                bench.profile(table, {"x", "y"}, 2)
        for bad in (first, first * 2, first + second.replace("y", "z"), "y\t0\t0\n",
                    first + "y\tNaN\t0.6\n", first + "y\t500000\tinf\n",
                    "x\t-1\t1\ny\t1000001\t0\n", "x\t500000\t-1\ny\t500000\t2\n",
                    "x\t0\t0\ny\t0\t0\n", "x\t1000000\t0\ny\t0\t0\n", first + "y\t100\t0.6\n",
                    first + "y\t500000\t2.6\n", first + "y\t500000\t0.5\n",
                    first + "y\t500000\n", first + second.rstrip() + "\textra"):
            with self.subTest(bad=bad):
                table.write_text(HEADER + bad)
                with self.assertRaises(ValueError):
                    bench.profile(table, {"x", "y"}, 2)

    def test_conflicting_inputs(self):
        self.library()
        original = self.left.read_bytes()
        self.output.hardlink_to(self.left)
        with redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            bench.main(self.argv)
        self.assertEqual(self.left.read_bytes(), original)

    def test_changed_library(self):
        self.library()

        def change(*args):
            self.right.write_bytes(self.right.read_bytes().replace(b"II", b"JJ"))
            return {"tv": 0}

        with patch.object(bench, "compare", side_effect=change):
            with self.assertRaisesRegex(ValueError, "library changed"):
                bench.main(self.argv)
        self.assertFalse(self.output.exists())

    def test_quant_failure(self):
        self.library()
        error = subprocess.CompletedProcess([], 7, stderr=f"failed {self.fa}")
        with patch.object(bench.subprocess, "run", return_value=error) as run:
            with self.assertRaisesRegex(RuntimeError, "exited 7") as exc:
                bench.main(self.argv)
        self.assertNotIn(str(self.root), str(exc.exception))
        self.assertFalse(self.output.exists())
        cmd = run.call_args.args[0]
        self.assertFalse(cmd[cmd.index("-1") + 1].parent.exists())
