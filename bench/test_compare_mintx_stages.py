import contextlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from bench import compare_mintx_stages as stages


class CompareStagesTests(unittest.TestCase):
    def test_stage_boundaries_and_empty_intervals(self):
        times = dict(build_ms=70, simplify_ms=0, compact_ms=20, inference_ms=30, total_ms=140)
        samples = [(40, 14), (60, 6), (70, 15), (90, 13), (120, 999)]
        self.assertEqual(stages.stage_peaks(samples, times), {
            "build": {"samples": 2, "peak_kib": 14},
            "simplify": {"samples": 0, "peak_kib": None},
            "compact": {"samples": 1, "peak_kib": 15},
            "inference": {"samples": 1, "peak_kib": 13},
        })

    def test_measurement_surfaces_command_errors(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(subprocess.CalledProcessError) as caught:
                stages.measure([sys.executable, "-c", "raise SystemExit(8)"], Path(tmp), False)
            self.assertEqual(caught.exception.returncode, 8)

    def test_execution_order_and_checks(self):
        with tempfile.TemporaryDirectory() as tmp, contextlib.redirect_stderr(io.StringIO()):
            base = Path(tmp) / "base"
            final = Path(tmp) / "final"
            reads = Path(tmp) / "reads.fq"
            reads.write_bytes(b"test")
            program = """#!{python}
import pathlib, sys
for name in ['transcripts.fa', 'graph.gfa', 'confidence.tsv']:
    pathlib.Path(name).write_text('constant')
pathlib.Path('report.tsv').write_text('build_ms\\t{build}\\nsimplify_ms\\t0\\ncompact_ms\\t0\\ninference_ms\\t0\\noutput_records\\t1\\n')
"""
            base.write_text(program.format(python=sys.executable, build=1))
            final.write_text(program.format(python=sys.executable, build=2))
            for binary in (base, final):
                binary.chmod(0o700)
            result = stages.compare(base, final, reads, None, 1, "ABBA")
            json.dumps(result)
            self.assertEqual([r["build"] for r in result["runs"]], list("ABABBA"))
            self.assertEqual([r["times"]["build_ms"] for r in result["runs"]], [1, 2, 1, 2, 2, 1])
            self.assertEqual([i for i,r in enumerate(result["runs"]) if "sampled_stages" in r], [0, 1])
            self.assertEqual(result["outputs"]["report"], {"output_records": "1"})
            for suffix in [
                "pathlib.Path('graph.gfa').write_bytes(b'changed')",
                "with open('report.tsv', 'a') as f: f.write('different\\t1\\n')",
            ]:
                final.write_text(program.format(python=sys.executable, build=1) + suffix)
                with self.assertRaisesRegex(ValueError, "mismatch"):
                    stages.compare(base, final, reads, reads, 4, "ABBA")

    @patch.object(sys, "platform", "linux")
    def test_procfs_and_exit_during_poll(self):
        with patch.object(Path, "read_bytes", return_value=b"Name:\tx\nVmRSS:\t  164 kB\n"):
            self.assertEqual(stages.resident_kib(42), 164)
        with patch.object(Path, "read_bytes", side_effect=ProcessLookupError):
            self.assertIsNone(stages.resident_kib(42))
