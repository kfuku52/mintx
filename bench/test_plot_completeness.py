import csv
import struct
import subprocess
import sys
import tempfile
import unittest
import xml.etree.ElementTree as ET
from importlib.util import find_spec
from itertools import combinations
from math import dist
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


def animal_rows():
    # The second fly shares both coordinates and the last four run digits.
    return [
        dict(
            sample(run, mintx, busco),
            cohort="animals",
            species=species,
            run=f"SRR{run}",
        )
        for run, species, mintx, busco in (
            (99040027, "Drosophila melanogaster", 83, 81),
            (99045551, "Danio rerio", 106, 110),
            (99045552, "Mus musculus", 108, 109),
        )
    ]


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
        text = self.check_formats(prefix)
        self.assertNotIn("Animals", text)
        self.assertEqual(text.count("Arabidopsis"), 3)

    def check_formats(self, prefix):
        png = Path(f"{prefix}.png").read_bytes()
        self.assertEqual(png[:8], b"\x89PNG\r\n\x1a\n")
        self.assertGreaterEqual(struct.unpack(">I", png[16:20])[0], 2300)
        pdf = Path(f"{prefix}.pdf").read_bytes()
        self.assertTrue(pdf.startswith(b"%PDF-"))
        self.assertIn(b"/ToUnicode", pdf)
        source = Path(f"{prefix}.svg").read_text(encoding="utf-8")
        self.assertTrue(all(line == line.rstrip() for line in source.splitlines()))
        svg = ET.fromstring(source)
        self.assertIsNone(svg.find(".//{*}date"))
        self.assertIsNone(svg.find(".//{*}image"))
        text = " ".join(svg.itertext())
        for name in (
            "Eukaryota",
            "Bacteria",
            "Synechocystis",
            "Phase 1",
            "Hold",
            "Equal scores",
            "MAE",
        ):
            self.assertIn(name, text)
        return text

    def test_animals_and_reproducible_svg(self):
        # The two high-scoring animals also coincide with earlier runs.
        prior = [
            dict(sample(run, mintx, busco), species=name)
            for run, name, mintx, busco in (
                (1, "Chlamydomonas", 41, 44),
                (27930027, "Drosophila melanogaster", 83, 81),
                (3, "Naegleria", 106, 110),
                (4, "Oryza", 120, 121),
                (5, "Salpingoeca", 108, 109),
                (6, "Tetrahymena", 109, 114),
            )
        ]
        groups = plot.read_runs(self.write(self.rows + prior + animal_rows()))
        runs = groups[EUK]
        labels = list(plot.labels(runs))
        self.assertEqual(
            [s.split() for s in labels if s.startswith("Drosophila")],
            [["Drosophila", "30027"], ["Drosophila", "40027"]],
        )
        self.assertEqual(labels[-2:], ["Danio", "Mus"])
        prefix = self.path.parent / "animals"
        fig = plot.render(groups, prefix)
        fig.canvas.draw()
        self.assertEqual(len(fig.axes), 2)
        self.check_panel(fig.axes[0], runs)
        self.check_panel(fig.axes[1], groups[BAC])
        legend = fig.legends[0]
        self.assertEqual(
            [t.get_text() for t in legend.get_texts()],
            ["Phase 1", "Hold", "Animals", "Equal scores"],
        )
        self.assertLess(
            fig.texts[0].get_window_extent().x1, legend.get_window_extent().x0
        )
        self.assertEqual([m for _, m, _ in plot.COHORTS.values()], ["o", "D", "^"])
        self.assertEqual(len({c for _, _, c in plot.COHORTS.values()}), 3)
        text = self.check_formats(prefix)
        self.assertEqual(text.count("Animals"), 1)
        for label in labels:
            self.assertIn(label, text)

        other = self.path.parent / "again"
        stdout = subprocess.check_output(
            [sys.executable, "-B", plot.__file__, "--input", self.path, "--out", other],
            text=True,
        )
        self.assertIn(f"{EUK}\t12\t125\t-0.8667\t1.8000", stdout)
        self.assertIn(f"{BAC}\t1\t116\t-1.7241\t1.7241", stdout)
        self.assertEqual(
            prefix.with_suffix(".svg").read_bytes(),
            other.with_suffix(".svg").read_bytes(),
        )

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
        self.check_panel(ax, runs)

    def test_crossing_leaders(self):
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        from matplotlib.figure import Figure

        # The first and last leaders can cross well clear of all three points.
        for counts in (
            [(69, 15), (58, 23), (64, 19)],
            [(104, 27), (89, 16), (95, 24)],
        ):
            with self.subTest(counts=counts):
                fig = Figure(figsize=(2.5, 2.5), dpi=72)
                canvas = FigureCanvasAgg(fig)
                ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 100), ylim=(0, 100))
                runs = [
                    plot.Run(name, name, "phase1", 125, mintx, busco)
                    for name, (mintx, busco) in zip(("Alpha", "Gamma", "Delta"), counts)
                ]
                plot.draw_runs(ax, runs)
                canvas.draw()
                self.check_panel(ax, runs, check_clearance=True)

    def test_archived_panels(self):
        evidence = Path(__file__).parents[1] / "docs" / "evidence"
        for name in (
            "completeness_pairs",
            "completeness_v3_pairs",
            "completeness_v4_pairs",
        ):
            with self.subTest(name=name):
                groups = plot.read_runs(evidence / f"{name}.tsv")
                if name == "completeness_v4_pairs":
                    self.assertEqual((len(groups[EUK]), len(groups[BAC])), (15, 4))
                prefix = self.path.parent / name
                fig = plot.render(groups, prefix)
                self.check_formats(prefix)
                fig.canvas.draw()
                self.assertEqual(len(fig.axes), len(groups))
                for ax, runs in zip(fig.axes, groups.values()):
                    self.check_panel(ax, runs, check_clearance=True)

    def check_leaders(self, ax, runs, labels, leaders):
        # At 72 dpi the rendered coordinates are in points.
        centers = ax.transData.transform([run.xy for run in runs])
        for run, center, box in zip(runs, centers, labels):
            links = [p for p in leaders if dist(center, p.vertices[0]) < 1e-6]
            if links or any(0 < dist(center, other) < 18 for other in centers):
                self.assertTrue(
                    any(box.padded(4).contains(*p.vertices[1]) for p in links),
                    run.species,
                )

        def distance(point, line):
            start, end = line.vertices
            delta = end - start
            t = (point - start) @ delta / (delta @ delta)
            return dist(point, start + max(0, min(1, t)) * delta)

        # The v4 Tetrahymena and Mus leaders used to cut through Naegleria
        # and Salpingoeca. Some older runs start less than 4.5 pt apart.
        for line in leaders:
            start, end = line.vertices
            self.assertGreater(dist(start, end), 0)
            self.assertTrue(any(dist(start, c) < 1e-6 for c in centers))
            for run, center in zip(runs, centers):
                separation = dist(start, center)
                if separation > 1e-6:
                    with self.subTest(near=run.species, start=start):
                        self.assertGreaterEqual(
                            distance(center, line) + 1e-6, min(4.5, separation)
                        )

        for a, b in combinations(leaders, 2):
            if dist(a.vertices[0], b.vertices[0]) > 1e-6:
                self.assertFalse(a.intersects_path(b, filled=False))
                self.assertGreaterEqual(distance(a.vertices[1], b), 4.5)
                self.assertGreaterEqual(distance(b.vertices[1], a), 4.5)

    def check_panel(self, ax, runs, *, check_clearance=False):
        self.assertEqual(ax.get_xlim(), ax.get_ylim())
        self.assertAlmostEqual(ax.bbox.width, ax.bbox.height)
        texts = [t for t in ax.texts if t.get_fontstyle() == "italic"]
        self.assertEqual([t.get_text() for t in texts], list(plot.labels(runs)))
        labels = [t.get_bbox_patch().get_window_extent() for t in texts]
        leaders = [
            line.get_path().transformed(line.get_transform())
            for line in ax.lines
            if line.get_marker() == "None" and line.get_linestyle() == "-"
        ]
        points = [line for line in ax.lines if line.get_marker() != "None"]
        markers = [line.get_window_extent() for line in points]
        self.assertEqual(len(labels), len(runs))
        self.assertEqual(len(markers), len(runs))
        for line, run in zip(points, runs):
            _, marker, color = plot.COHORTS[run.cohort]
            self.assertEqual((line.get_marker(), line.get_color()), (marker, color))
            self.assertEqual(line.get_xydata().tolist(), [list(run.xy)])
        for box in labels:
            self.assertTrue(ax.bbox.contains(*box.min) and ax.bbox.contains(*box.max))
            self.assertFalse(any(box.overlaps(marker) for marker in markers))
            self.assertFalse(
                any(line.intersects_bbox(box, filled=False) for line in leaders)
            )
        self.assertFalse(any(a.overlaps(b) for a, b in combinations(labels, 2)))
        if check_clearance:
            self.check_leaders(ax, runs, labels, leaders)


if __name__ == "__main__":
    unittest.main()
