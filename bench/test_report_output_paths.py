import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

if __package__:
    from . import aggregate_gene_isoform_panel as gene
else:
    import aggregate_gene_isoform_panel as gene


def report_commands():
    runs = ("--base-pattern", "base", "--new-pattern", "new", "--seed", "1", "--variant", ".")
    summary = ("--summary", "summary.tsv")
    variants = (
        *summary, "--baseline-variant", "default", "--candidate-variant", "fast",
        "--pair-key", "seed", "--require-report-sum", "count>=1",
    )
    for flag in ("--out", "-o"):
        yield "compare_mintx_runs", runs, (flag,)
        yield "summarize_mintx_run_deltas", runs, (flag,)
        yield "summarize_mintx_report_sum_groups", (*summary, "--metric", "count"), (flag,)
        yield "summarize_compare_variant_delta_groups", variants, (flag,)
    yield "summarize_compare_variants", summary, ("--out",)
    yield "summarize_tool_leaderboard", summary, ("--out",)
    yield "summarize_public_operating_points", summary, ("--out",)
    panel = ("--aggregate", "sample", "metadata.json", "summary.tsv")
    yield "summarize_public_panel", panel, ("--out",)
    snapshot = ("--snapshot", "one=summary.tsv")
    yield "summarize_cycle_performance", snapshot, ("--out", "--markdown-out")
    cycle = ("--outdir", "cycles/", "--cycle", "1", "--datasets", "sample")
    yield "aggregate_cycle_panel", cycle, ("--per-dataset-out", "--aggregate-out")
    genes = ("--base-dir", "genes/", "--panels", "sample", "--seeds", "1")
    yield "aggregate_gene_isoform_panel", genes, ("--runs-out", "--aggregate-out")


class ReportOutputPathsTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        summary = (
            "tool\tcompare_variant\tseed\tseconds\teval_full_transcript_recall\treport_count\n"
            "mintx\tdefault\t1\t2\t1\t1\n"
            "mintx\tfast\t1\t1\t1\t1\n"
        )
        self.write("summary.tsv", summary)
        self.write("metadata.json", "{}")
        self.write("cycles/sample/degraded/seed1/summary.tsv", summary)
        for run in ("base", "new"):
            self.write(f"{run}/mintx.eval.tsv", "metric\tvalue\nfull_transcript_recall\t1\n")
            self.write(f"{run}/mintx.report.tsv", "metric\tvalue\nphase_total_ms\t1\n")
        for name, metrics in (
            ("eval", gene.SIM_METRICS),
            ("gene_isoform_eval", gene.GENE_METRICS),
            ("post_regroup.report", gene.REPORT_METRICS),
        ):
            rows = "".join(f"{key}\t1\n" for key in sorted(metrics))
            self.write(f"genes/sample/seed1/mintx_readext.{name}.tsv", "metric\tvalue\n" + rows)

    def write(self, name, text):
        path = self.root / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")

    def cli(self, script, args, outputs):
        command = [sys.executable, "-B", Path(__file__).resolve().with_name(script + ".py"), *args]
        for flag, value in outputs.items():
            command.extend((flag, value))
        return subprocess.run(command, cwd=self.root, capture_output=True, text=True, timeout=5)

    def test_directory_syntax_preserves_reports(self):
        report = self.root / "report"
        other = self.root / "other"
        report.touch()
        (self.root / "symlink").symlink_to(report)
        os.link(report, self.root / "hardlink")
        for script, args, flags in report_commands():
            for flag in flags:
                for bad in ("report/", "report/.", "symlink/", "hardlink/."):
                    with self.subTest(script=script, flag=flag, path=bad):
                        report.write_bytes(b"keep")
                        other.write_bytes(b"keep other")
                        outputs = dict.fromkeys(flags, "other")
                        outputs[flag] = bad
                        result = self.cli(script, args, outputs)
                        self.assertEqual(report.read_bytes(), b"keep")
                        self.assertEqual(other.read_bytes(), b"keep other")
                        self.assertEqual(result.returncode, 2, result.stderr)
                        self.assertEqual(result.stdout, "")
                        self.assertNotIn("Traceback", result.stderr)
                        error = result.stderr.splitlines()[-1]
                        self.assertIn(flag, error)
                        self.assertIn(f"expected a file path, got {bad!r}", error)

    def test_valid_relative_outputs(self):
        for script, args, flags in report_commands():
            with self.subTest(script=script, flags=flags):
                outputs = {flag: f"./結果{flag}" for flag in flags}
                for path in outputs.values():
                    self.write(path, "old")
                result = self.cli(script, args, outputs)
                self.assertEqual(result.returncode, 0, result.stderr)
                for path in outputs.values():
                    self.assertIn(b"\n", (self.root / path).read_bytes())
                if script in ("compare_mintx_runs", "summarize_mintx_run_deltas"):
                    stdout = self.cli(script, args, {})
                    self.assertEqual(stdout.returncode, 0, stdout.stderr)
                    self.assertEqual(stdout.stdout, (self.root / outputs[flags[0]]).read_text())


if __name__ == "__main__":
    unittest.main()
