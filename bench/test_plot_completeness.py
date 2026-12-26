import csv
import struct
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from importlib.util import find_spec
from itertools import combinations
from pathlib import Path

if __package__:
    from . import plot_completeness as plot
else:
    import plot_completeness as plot

EUK, BAC = "eukaryota_odb12.2", "bacteria_odb12"


def sample(run, mintx, busco, lineage=EUK):
    n = 125 if lineage == EUK else 116
    row = {
        "run": run,
        "fasta_sha256": f"{run:064x}",
        "lineage": lineage,
        "n": n,
        "cohort": "hold" if lineage == EUK else "phase1",
        "extra": "ignored",
        "species": "Arabidopsis thaliana"
        if lineage == EUK
        else "Synechocystis sp. PCC 6803",
    }
    for tool, c in (("mintx", mintx), ("busco", busco)):
        row.update(
            {
                f"{tool}_C": c,
                f"{tool}_S": c - 1,
                f"{tool}_D": 1,
                f"{tool}_F": 1,
                f"{tool}_M": n - c - 1,
            }
        )
    return row


class MatchedTSV(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.path = Path(directory.name) / "matched.tsv"
        self.rows = [
            sample(5285482, 80, 77),
            sample(11214545, 78, 79),
            sample(15294172, 78, 78),
            sample(14, 100, 102, BAC),
        ]

    def write(self, rows):
        with self.path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=self.rows[0], delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
        return self.path


class DataTests(MatchedTSV):
    def test_percentages_and_paired_metrics_by_lineage(self):
        groups = plot.read_runs(self.write(self.rows))
        self.assertEqual(len(groups[EUK]), 3)
        self.assertEqual(groups[BAC][0].xy, (10200 / 116, 10000 / 116))
        signed, mae = plot.metrics(groups[EUK])
        self.assertAlmostEqual(signed, 200 / 375)
        self.assertAlmostEqual(mae, 400 / 375)
        self.assertEqual(plot.metrics(groups[BAC]), (-200 / 116, 200 / 116))
        self.assertEqual(
            [s.split()[-1] for s in plot.labels(groups[EUK])], ["5482", "4545", "4172"]
        )

    def test_empty_or_missing_input(self):
        for rows in (
            [],
            [dict(self.rows[0], run=" ")],
            [dict(self.rows[0], species="")],
            [dict(self.rows[0], fasta_sha256="")],
        ):
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                plot.read_runs(self.write(rows))
        self.path.write_text("run\tspecies\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "column"):
            plot.read_runs(self.path)

    def test_duplicate_keys_across_lineages(self):
        first, last = self.rows[0], self.rows[-1]
        for change in (
            {"run": first["run"]},
            {"fasta_sha256": first["fasta_sha256"].upper()},
        ):
            with (
                self.subTest(change=change),
                self.assertRaisesRegex(ValueError, "duplicate"),
            ):
                plot.read_runs(self.write([first, {**last, **change}]))

    def test_bad_groups_and_denominators(self):
        for change in (
            {"cohort": "test"},
            {"lineage": "other"},
            {"n": 116},
            {"lineage": BAC},
        ):
            with self.subTest(change=change), self.assertRaises(ValueError):
                plot.read_runs(self.write([{**self.rows[0], **change}]))

    def test_both_count_partitions_and_integer_domains(self):
        for tool in ("busco", "mintx"):
            for change in (
                {"D": 2},
                {"M": 0},
                {"F": "1.0"},
                {"S": "1.5"},
                {"D": -1, "S": self.rows[0][f"{tool}_C"] + 1},
            ):
                row = self.rows[0] | {f"{tool}_{k}": v for k, v in change.items()}
                with (
                    self.subTest(tool=tool, change=change),
                    self.assertRaisesRegex(ValueError, tool),
                ):
                    plot.read_runs(self.write([row]))


@unittest.skipUnless(find_spec("matplotlib"), "rendering requires matplotlib")
class RenderTests(MatchedTSV):
    def test_cli_outputs_and_summary(self):
        prefix = self.path.parent / "fig.1"
        args = ["--input", self.write(self.rows), "--out", prefix]
        stdout = subprocess.check_output(
            [sys.executable, "-B", plot.__file__, *args], text=True
        )
        self.assertIn(f"{EUK}\t3\t125\t+0.5333\t1.0667", stdout)
        self.assertIn(f"{BAC}\t1\t116\t-1.7241\t1.7241", stdout)
        self.assertEqual(
            {p.name for p in self.path.parent.iterdir()},
            {"matched.tsv", "fig.1.png", "fig.1.pdf", "fig.1.svg"},
        )
        png = Path(f"{prefix}.png").read_bytes()
        self.assertEqual(png[:8], b"\x89PNG\r\n\x1a\n")
        self.assertGreaterEqual(struct.unpack(">I", png[16:20])[0], 2300)
        pdf = Path(f"{prefix}.pdf").read_bytes()
        self.assertTrue(pdf.startswith(b"%PDF-"))
        self.assertIn(b"/ToUnicode", pdf)
        svg = ET.parse(f"{prefix}.svg")
        self.assertIsNone(svg.find(".//{*}image"))
        text = " ".join(svg.getroot().itertext())
        for name in (
            "Eukaryota",
            "Bacteria",
            "Synechocystis",
            "Phase 1",
            "Hold",
            "MAE",
        ):
            self.assertIn(name, text)
        self.assertEqual(text.count("Arabidopsis"), 3)

    def test_crowded_panel(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        fig = Figure(figsize=(5, 5), dpi=72)
        canvas = FigureCanvasAgg(fig)
        ax = fig.add_axes([0.06, 0.06, 0.88, 0.88])
        runs = [
            plot.Run(str(i), "Arabidopsis thaliana", "hold", 125, c, c)
            for i, c in enumerate(
                [0, 125, 125, 124, 123, 121, 118, 115, 111, 110, 110, 108]
            )
        ]
        plot.panel(ax, EUK, runs)
        canvas.draw()
        self.assertEqual(ax.get_xlim(), ax.get_ylim())
        self.assertAlmostEqual(ax.bbox.width, ax.bbox.height)
        labels = [
            t.get_window_extent() for t in ax.texts if t.get_fontstyle() == "italic"
        ]
        markers = [
            line.get_window_extent() for line in ax.lines if line.get_marker() == "D"
        ]
        self.assertEqual(len(labels), len(runs))
        self.assertEqual(len(markers), len(runs))
        for box in labels:
            self.assertTrue(ax.bbox.contains(*box.min) and ax.bbox.contains(*box.max))
            self.assertFalse(any(box.overlaps(marker) for marker in markers))
        self.assertFalse(any(a.overlaps(b) for a, b in combinations(labels, 2)))


if __name__ == "__main__":
    unittest.main()
