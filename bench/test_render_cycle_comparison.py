import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import render_cycle_comparison as render
else:
    import render_cycle_comparison as render


SCRIPT = Path(__file__).with_name("render_cycle_comparison.py")


class RenderCycleComparisonTest(unittest.TestCase):
    def test_renders_numbered_cycle_markdown_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmpdir = Path(tmp)
            first = tmpdir / "cycle505.tsv"
            second = tmpdir / "cycle506.tsv"
            self._write_aggregate(first, "Cycle505", "505", "5.510999")
            self._write_aggregate(second, "Cycle506", "506", "5.420001")

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(first), str(second)],
                check=True,
                text=True,
                capture_output=True,
            )

            self.assertIn("| cycle | measured cycle | mean seconds |", result.stdout)
            self.assertIn("| Cycle505 | 505 | 5.511 |", result.stdout)
            self.assertIn("| Cycle506 | 506 | 5.420 |", result.stdout)
            self.assertNotIn("cycles ago", result.stdout)

    def test_accepts_legacy_aggregate_column_names(self):
        with tempfile.TemporaryDirectory() as tmp:
            aggregate = Path(tmp) / "cycle496.tsv"
            aggregate.write_text(
                "\t".join(
                    [
                        "reported_cycle",
                        "measurement_cycle_num",
                        "mean_seconds",
                        "mean_peak_rss_mb",
                        "mean_full_plus_contained",
                        "mean_path_full",
                        "mean_truth_contained",
                        "mean_transcript_coverage",
                        "mean_kmer_recall",
                        "mean_kmer_precision",
                        "mean_uncontained_contigs",
                        "mean_path_chimeric_rate",
                        "mean_read_terminal_extend_ms",
                        "mean_boundary_join_ms",
                    ]
                )
                + "\n"
                + "\t".join(
                    [
                        "Cycle496",
                        "496",
                        "13.415",
                        "32.9",
                        "0.3300",
                        "0.0050",
                        "0.0050",
                        "0.5618",
                        "0.8578",
                        "0.9804",
                        "28.00",
                        "0.3716",
                        "12557.8",
                        "553.8",
                    ]
                )
                + "\n"
            )

            result = subprocess.run(
                [sys.executable, str(SCRIPT), str(aggregate)],
                check=True,
                text=True,
                capture_output=True,
            )

            self.assertIn("| Cycle496 | 496 | 13.415 | 32.9 | 0.3300 |", result.stdout)
            self.assertIn("| 12557.8 | 553.8 |", result.stdout)

    def test_overrides_reported_cycle_for_reused_measurement_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            aggregate = Path(tmp) / "cycle505.tsv"
            self._write_aggregate(aggregate, "Cycle505", "505", "5.510999")

            result = subprocess.run(
                [
                    sys.executable,
                    str(SCRIPT),
                    str(aggregate),
                    "--override-cycle",
                    "1:Cycle507:505",
                ],
                check=True,
                text=True,
                capture_output=True,
            )

            self.assertIn("| Cycle507 | 505 | 5.511 |", result.stdout)
            self.assertNotIn("| Cycle505 | 505 |", result.stdout)

    def _write_aggregate(self, path, cycle, measured_cycle, seconds):
        fields = {
            "cycle": cycle,
            "measured_cycle": measured_cycle,
            "mean_seconds": seconds,
            "mean_peak_rss_mb": "28.265472",
            "mean_full_contained": "0.33",
            "mean_path_full": "0.005",
            "mean_truth_contained": "0.005",
            "mean_mean_transcript_coverage": "0.561804791",
            "mean_kmer_recall": "0.857824881",
            "mean_kmer_precision": "0.980398213",
            "mean_uncontained": "28",
            "mean_chimeric_rate": "0.371559139",
            "mean_read_terminal_ms": "4724.5",
            "mean_boundary_join_ms": "482.5",
        }
        path.write_text("\t".join(fields) + "\n" + "\t".join(fields.values()) + "\n")


class RenderCycleComparisonCliTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.first = self.root / "first.tsv"
        self.second = self.root / "second.tsv"
        self.out = self.root / "report.md"
        self.first.write_bytes(b"cycle\nA\n")
        self.second.write_bytes(b"cycle\nB\n")
        self.out.write_bytes(b"keep")

    def cli(self, *args, check=True):
        return subprocess.run(
            [sys.executable, "-B", str(SCRIPT), *args],
            check=check, capture_output=True, text=True, timeout=5,
        )

    def assert_rejected(self, *args, error):
        result = self.cli(*args, check=False)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, "")
        self.assertIn(error, result.stderr)
        self.assertNotIn("Traceback", result.stderr)
        self.assertEqual(self.out.read_bytes(), b"keep")

    def test_first_row_with_bom_fallback_and_escaped_labels(self):
        self.assertIn("first data row", " ".join(self.cli("--help").stdout.split()))
        self.first.write_text(
            'cycle\tmeasured_cycle\tmeasurement_cycle_num\tmean_seconds\t'
            'mean_full_contained\tmean_full_plus_contained\n'
            '"A\\path\\|B\r\nC"\t\t"D|E\rF"\t1.2346\t\t0.25\n'
            'ignored\t2\t\tbad\t\t\n',
            encoding="utf-8-sig",
        )
        args = (self.first, self.first, "--override-cycle", "2:X|Y\nZ:M\\\\|N\r\nO")
        table = self.cli(*args).stdout
        self.assertEqual(len(table.splitlines()), 4)
        self.assertIn(r"| A\path\\\|B<br>C | D\|E<br>F | 1.235 |  | 0.2500 |", table)
        self.assertIn(r"| X\|Y<br>Z | M\\\\\|N<br>O | 1.235 |  | 0.2500 |", table)
        nested = self.root / "nested" / "report.md"
        self.assertEqual(self.cli(*args, "--out", nested).stdout, "")
        self.assertEqual(nested.read_bytes(), table.encode())
        link = self.root / "link"
        link.symlink_to(self.out)
        self.assertEqual(self.cli(*args, "--out", link).stdout, "")
        self.assertTrue(link.is_symlink())
        self.assertEqual(self.out.read_bytes(), table.encode())

    def test_rejects_output_aliases_of_any_input(self):
        symlink = self.root / "symlink"
        symlink.symlink_to(self.second)
        hardlink = self.root / "hardlink"
        os.link(self.second, hardlink)
        for out in (self.first, self.second, symlink, hardlink):
            with self.subTest(out=out):
                source = self.first if out == self.first else self.second
                self.assert_rejected(
                    self.first, self.second, "--out", out,
                    error=f"--out {out} conflicts with input file {source}",
                )
                self.assertEqual(self.first.read_bytes(), b"cycle\nA\n")
                self.assertEqual(self.second.read_bytes(), b"cycle\nB\n")

    def test_rejects_invalid_paths_and_nonregular_files(self):
        fifo = self.root / "pipe"
        os.mkfifo(fifo)
        loop = self.root / "loop"
        loop.symlink_to(loop)
        for path in (fifo, self.root, loop, self.first / "child"):
            with self.subTest(path=path):
                self.assert_rejected(path, error=str(path))
                self.assert_rejected(self.first, "--out", path, error=f"--out {path}")
        for suffix in ("/", "/."):
            path = str(self.out) + suffix
            self.assert_rejected(self.first, "--out", path, error=path)

    def test_rejects_bad_second_aggregate_before_writing(self):
        for data, error in (
            (b"", "missing TSV header"),
            (b"cycle\n\n", "no aggregate rows"),
            (b"cycle\t \nA\tB\n", "blank header"),
            (b"cycle\tcycle\nA\tB\n", "duplicate header"),
            (b"cycle\tmean_seconds\nA\t1\nB\n", "line 3: expected 2 columns"),
            (b"cycle\nA\nB\tC\n", "line 3: expected 1 columns"),
            (b'cycle\nA\n"B\n', "line 3: invalid TSV"),
            (b"cycle\nA\n\xff\n", "invalid UTF-8"),
            (b"mean_seconds\nbad\n", "mean_seconds: invalid number"),
            (b"mean_seconds\nNaN\n", "mean_seconds: non-finite"),
            (b"mean_peak_rss_mb\n1e400\n", "mean_peak_rss_mb: non-finite"),
            (
                b"mean_uncontained\tmean_uncontained_contigs\n\t-inf\n",
                "mean_uncontained_contigs: non-finite",
            ),
        ):
            with self.subTest(data=data):
                self.second.write_bytes(data)
                self.assert_rejected(
                    self.first, self.second, "--out", self.out, error=f"{self.second}: {error}"
                )

    def test_unencodable_override_preserves_output(self):
        label = os.fsdecode(b"\xff")
        args = (self.first, "--override-cycle", f"1:{label}:1")
        self.assert_rejected(*args, error="stdout: 'utf-8' codec can't encode")
        for out in (self.out, self.root / "missing" / "report.md"):
            self.assert_rejected(
                *args, "--out", out, error=f"--out {out}: 'utf-8' codec can't encode"
            )
        self.assertFalse((self.root / "missing").exists())

    def test_destination_change_during_input_read_preserves_new_contents(self):
        read = render.read_aggregate

        def change_output(path):
            self.out.write_bytes(b"new contents")
            return read(path)

        argv = [str(SCRIPT), str(self.first), "--out", str(self.out)]
        with patch.object(sys, "argv", argv), patch.object(render, "read_aggregate", change_output):
            with self.assertRaisesRegex(SystemExit, "destination changed"):
                render.main()
        self.assertEqual(self.out.read_bytes(), b"new contents")


if __name__ == "__main__":
    unittest.main()
