"""Offline CLI tests for the two gene/isoform panel tables."""

import errno
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

if __package__:
    from . import aggregate_gene_isoform_panel as gene_panel
else:
    import aggregate_gene_isoform_panel as gene_panel


SCRIPT = Path(__file__).resolve().with_name("aggregate_gene_isoform_panel.py")
SIM = "mintx_readext.eval.tsv"
GENE = "mintx_readext.gene_isoform_eval.tsv"
REPORT = "mintx_readext.post_regroup.report.tsv"

TABLES = {
    SIM: (
        "metric\tvalue\n"
        "assembly_records\t10\n"
        "full_interval_or_truth_contained_recall\t0.75\n"
        "partial_or_full_transcript_recall\t1\n"
        "mean_transcript_coverage\t0.12345678\n"
        "kmer_recall\t0.25\n"
        "kmer_precision\t0.875\n"
        "path_chimeric_rate\t0\n"
        "uncontained_contigs\t2\n"
        "label\tdummy run\n"
    ),
    GENE: (
        "metric\tvalue\n"
        "output_gene_groups\t8\n"
        "output_gene_group_purity\t0.9\n"
        "output_gene_group_merge_rate\t0.1\n"
        "truth_gene_split_rate\t0.2\n"
        "called_truth_transcript_recall\t0.3\n"
        "multi_isoform_gene_complete_call_recall\t0.4\n"
        "same_truth_gene_pair_recall\t0.5\n"
        "same_output_gene_pair_precision\t0.6\n"
    ),
    REPORT: (
        "metric\tvalue\n"
        "terminal_pair_links\t4\n"
        "intra_component_terminal_overlap_links\t3\n"
    ),
}

RUN_HEADER = (
    b"panel\tseed\tassembly_records\tcalled_truth_transcript_recall\t"
    b"full_interval_or_truth_contained_recall\tintra_component_terminal_overlap_links\t"
    b"kmer_precision\tkmer_recall\tmean_transcript_coverage\tmulti_isoform_gene_complete_call_recall\t"
    b"output_gene_group_merge_rate\toutput_gene_group_purity\toutput_gene_groups\t"
    b"partial_or_full_transcript_recall\tpath_chimeric_rate\tsame_output_gene_pair_precision\t"
    b"same_truth_gene_pair_recall\tterminal_pair_links\ttruth_gene_split_rate\tuncontained_contigs\r\n"
)
AGGREGATE_HEADER = (
    b"panel\truns\trecords_sum\tfull_contained_mean\tpartial_full_mean\tmean_cov\tkmer_recall\t"
    b"kmer_precision\tchimeric\tuncontained_sum\toutput_gene_groups_sum\tgene_purity\t"
    b"min_gene_purity\tgene_merge_rate\tmax_gene_merge_rate\ttruth_gene_split_rate\tisoform_recall\t"
    b"complete_multi_iso_gene\tsame_gene_pair_recall\tsame_output_gene_pair_precision\t"
    b"terminal_pair_links_sum\tintra_component_terminal_overlap_links_sum\r\n"
)


class AggregateGeneIsoformPanelTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(tempfile.TemporaryDirectory()))
        self.base = self.root / "data"
        for panel in ("b", "a"):
            for seed in ("2", "1"):
                directory = self.base / panel / f"seed{seed}"
                directory.mkdir(parents=True)
                for name, contents in TABLES.items():
                    (directory / name).write_text(contents, encoding="utf-8")
        self.last = self.base / "a" / "seed1"
        self.runs = self.root / "runs.tsv"
        self.aggregate = self.root / "aggregate.tsv"
        self.runs.write_bytes(b"old runs\n")
        self.aggregate.write_bytes(b"old aggregate\n")

    def cli(self, runs=None, aggregate=None, *, panels=("b", "a"), seeds=("2", "1")):
        return subprocess.run(
            [
                sys.executable, "-B", str(SCRIPT),
                "--base-dir", str(self.base),
                "--panels", *panels,
                "--seeds", *seeds,
                "--runs-out", str(runs or self.runs),
                "--aggregate-out", str(aggregate or self.aggregate),
            ],
            cwd=self.root, capture_output=True, text=True, timeout=10,
        )

    def snapshot(self):
        return {
            path: path.readlink() if path.is_symlink() else path.read_bytes()
            for path in self.root.rglob("*")
            if path.is_symlink() or path.is_file()
        }

    def assert_rejected(self, *messages, **options):
        before = self.snapshot()
        result = self.cli(**options)
        self.assertEqual(self.snapshot(), before)
        self.assertNotEqual(result.returncode, 0)
        self.assertNotIn("Traceback", result.stderr)
        for message in messages:
            self.assertIn(str(message), result.stderr)

    def test_duplicate_and_blank_labels(self):
        for kind, labels in (("panel", ("b", "a")), ("seed", ("2", "1"))):
            option = kind + "s"
            with self.subTest(duplicate=kind):
                self.assert_rejected(
                    f"duplicate {kind}", repr(labels[0]), **{option: (*labels, labels[0])}
                )
            for blank in ("", " \t"):
                with self.subTest(kind=kind, blank=blank):
                    self.assert_rejected(
                        f"blank {kind}", "position 2", **{option: (labels[0], blank)}
                    )

    def test_only_exact_combined_panel_is_reserved(self):
        reserved = self.base / "combined"
        reserved.symlink_to(self.base / "a")
        self.assert_rejected("panel", "combined", "reserved", panels=("b", "combined"))
        reserved.unlink()
        (self.base / "Combined").symlink_to(self.base / "a")
        (self.base / "a" / "seedcombined").symlink_to(self.last)
        result = self.cli(panels=("Combined",), seeds=("combined",))
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(self.runs.read_bytes().startswith(RUN_HEADER + b"Combined\tcombined\t"))

    def test_duplicate_run_paths(self):
        (self.base / "alias").symlink_to(self.base / "b")
        for alias in ("./b", "a/../b", "alias"):
            with self.subTest(alias=alias):
                self.assert_rejected(
                    "duplicate run", "panel 'b', seed '2'", f"panel {alias!r}, seed '2'",
                    panels=("b", alias), seeds=("2",),
                )
        self.assert_rejected(
            "duplicate run", "panel 'a', seed '1'", "panel 'a', seed '1/.'",
            panels=("a",), seeds=("1", "1/."),
        )

    def test_duplicate_run_via_linked_files(self):
        source = self.base / "b" / "seed2"
        for link in (Path.symlink_to, Path.hardlink_to):
            with self.subTest(link=link.__name__):
                for name in TABLES:
                    (self.last / name).unlink()
                    link(self.last / name, source / name)
                self.assert_rejected("duplicate run", "panel 'b', seed '2'", "panel 'a', seed '1'")

    def test_copies_partial_sharing_and_swapped_inputs_are_distinct(self):
        result = self.cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        expected = self.runs.read_bytes(), self.aggregate.read_bytes()
        source = self.base / "b" / "seed2"
        # Both files can be parsed in either role, but have different identities.
        for name in (SIM, GENE):
            (source / name).write_text(TABLES[SIM] + TABLES[GENE].partition("\n")[2])
        for inputs in (
            (None, GENE, REPORT),
            (SIM, None, REPORT),
            (SIM, GENE, None),
            (GENE, SIM, REPORT),
        ):
            with self.subTest(inputs=inputs):
                for name, target in zip((SIM, GENE, REPORT), inputs, strict=True):
                    path = self.last / name
                    path.unlink()
                    if target is None:
                        path.write_text(TABLES[name])
                    else:
                        path.hardlink_to(source / target)
                self.runs.unlink()
                self.aggregate.unlink()
                result = self.cli()
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertEqual((self.runs.read_bytes(), self.aggregate.read_bytes()), expected)

    def test_exact_reports(self):
        (self.last / SIM).write_text(TABLES[SIM].replace("records\t10", "records\t14"))
        (self.last / GENE).write_text(
            TABLES[GENE].replace("purity\t0.9", "purity\t0.5").replace("rate\t0.1", "rate\t0.3")
        )
        (self.last / REPORT).write_text("metric\tvalue\n")
        result = self.cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        common = (
            b"10\t0.300000\t0.750000\t3\t0.875000\t0.250000\t0.123457\t0.400000\t0.100000\t"
            b"0.900000\t8\t1\t0\t0.600000\t0.500000\t4\t0.200000\t2\r\n"
        )
        self.assertEqual(
            self.runs.read_bytes(),
            RUN_HEADER + b"b\t2\t" + common + b"b\t1\t" + common + b"a\t2\t" + common
            + b"a\t1\t14\t0.300000\t0.750000\t0\t0.875000\t0.250000\t0.123457\t0.400000\t"
            b"0.300000\t0.500000\t8\t1\t0\t0.600000\t0.500000\t0\t0.200000\t2\r\n",
        )
        self.assertEqual(
            self.aggregate.read_bytes(),
            AGGREGATE_HEADER
            + b"b\t2\t20\t0.750000\t1\t0.123457\t0.250000\t0.875000\t0\t4\t16\t0.900000\t0.900000\t"
            b"0.100000\t0.100000\t0.200000\t0.300000\t0.400000\t0.500000\t0.600000\t8\t6\r\n"
            b"a\t2\t24\t0.750000\t1\t0.123457\t0.250000\t0.875000\t0\t4\t16\t0.700000\t0.500000\t"
            b"0.200000\t0.300000\t0.200000\t0.300000\t0.400000\t0.500000\t0.600000\t4\t3\r\n"
            b"combined\t4\t44\t0.750000\t1\t0.123457\t0.250000\t0.875000\t0\t8\t32\t0.800000\t"
            b"0.500000\t0.150000\t0.300000\t0.200000\t0.300000\t0.400000\t0.500000\t0.600000\t12\t9\r\n",
        )

    def test_bom_metadata_nested_parents_and_valid_links(self):
        result = self.cli()
        self.assertEqual(result.returncode, 0, result.stderr)
        expected = self.runs.read_bytes(), self.aggregate.read_bytes()
        for name, contents in TABLES.items():
            path = self.last / name
            path.write_text(contents + 'note\t"one\ttwo"\n', encoding="utf-8-sig")
        source = self.last / SIM
        target = source.rename(self.root / "table.tsv")
        source.symlink_to(target)
        runs = self.root / "new" / "runs" / "table.tsv"
        aggregate = self.root / "new" / "summary" / "table.tsv"
        result = self.cli(runs, aggregate)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual((runs.read_bytes(), aggregate.read_bytes()), expected)

        runs.write_bytes(b"before")
        aggregate.write_bytes(b"before")
        linked_runs = self.root / "link.tsv"
        linked_runs.symlink_to(runs)
        linked_aggregate = self.root / "hard.tsv"
        linked_aggregate.hardlink_to(aggregate)
        result = self.cli(linked_runs, linked_aggregate)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(linked_runs.is_symlink())
        self.assertTrue(linked_aggregate.samefile(aggregate))
        self.assertEqual((runs.read_bytes(), aggregate.read_bytes()), expected)

    def test_conflicts_with_selected_inputs(self):
        for name in TABLES:
            source = self.last / name
            symlink = self.root / ("link-" + name)
            symlink.symlink_to(source)
            hardlink = self.root / ("hard-" + name)
            hardlink.hardlink_to(source)
            for output in ("runs", "aggregate"):
                for path in (source, symlink, hardlink):
                    with self.subTest(output=output, path=path):
                        self.assert_rejected(f"--{output}-out", source, **{output: path})

    def test_conflicts_between_outputs(self):
        symlink = self.root / "link.tsv"
        symlink.symlink_to(self.runs)
        hardlink = self.root / "hard.tsv"
        hardlink.hardlink_to(self.runs)
        new = self.root / "missing"
        for runs, aggregate in (
            (self.runs, self.runs),
            (self.runs, symlink),
            (self.runs, hardlink),
            (new, new / "child.tsv"),
            (new / "child.tsv", new),
            (new, self.root / "sub" / ".." / new.name),
        ):
            with self.subTest(runs=runs, aggregate=aggregate):
                self.assert_rejected("--runs-out", "--aggregate-out", runs=runs, aggregate=aggregate)

    def test_invalid_destinations(self):
        fifo = self.root / "pipe"
        os.mkfifo(fifo)
        loop = self.root / "loop"
        loop.symlink_to(loop)
        dangling = self.root / "dangling"
        dangling.symlink_to(self.root / "missing")
        for output in ("runs", "aggregate"):
            for path in (self.base, fifo, loop, dangling / "out", self.last / SIM / "out"):
                with self.subTest(output=output, path=path):
                    self.assert_rejected(f"--{output}-out", path, **{output: path})
        self.assert_rejected("--aggregate-out", runs=self.root / "new.tsv", aggregate=fifo)

    def test_rejects_runs_link_retargeted_to_same_inode_during_render(self):
        target = self.runs.rename(self.root / "original")
        alias = self.root / "alias"
        os.link(target, alias)
        self.runs.symlink_to(target.name)
        render = gene_panel._tsv_bytes

        def redirect(rows, columns):
            if columns == gene_panel.OUTPUT_COLUMNS:
                self.runs.unlink()
                self.runs.symlink_to(alias.name)
            return render(rows, columns)

        argv = [
            str(SCRIPT), "--base-dir", str(self.base), "--panels", "a", "--seeds", "1",
            "--runs-out", str(self.runs), "--aggregate-out", str(self.aggregate),
        ]
        with patch.object(sys, "argv", argv), patch.object(gene_panel, "_tsv_bytes", redirect):
            with self.assertRaises(SystemExit) as error:
                gene_panel.main()
        self.assertIn(f"--runs-out {self.runs}: destination changed", str(error.exception))
        self.assertEqual(self.runs.readlink(), Path(alias.name))
        self.assertEqual(target.read_bytes(), b"old runs\n")
        self.assertEqual(self.aggregate.read_bytes(), b"old aggregate\n")

    def test_second_open_failure_preserves_existing_and_absent_first_output(self):
        # resolve() simplifies the path, but opening the link still needs "missing".
        broken = self.root / "broken"
        broken.symlink_to(self.root / "missing" / ".." / "target.tsv")
        self.assert_rejected("--aggregate-out", broken, aggregate=broken)
        self.runs.write_bytes(b"")
        self.assert_rejected("--aggregate-out", broken, aggregate=broken)
        self.assert_rejected("--aggregate-out", broken, runs=self.root / "new.tsv", aggregate=broken)

    def test_second_open_failure_preserves_other_writers_files(self):
        real_open = os.open
        replacement = self.root / "replacement.tsv"
        replacement.touch()
        target = self.root / "target.tsv"

        def open_output(name, flags, mode=0o777):
            path = Path(name)
            opened.append(path)
            if path == target:
                # Another writer creates the symlink target just before open.
                target.open("xb").close()
            if path == self.aggregate:
                if change == "replace":
                    replacement.replace(runs)
                elif change == "write":
                    runs.write_bytes(b"other writer")
                raise PermissionError("second open blocked")
            return real_open(name, flags, mode)

        for change in ("replace", "write", "symlink"):
            with self.subTest(change=change):
                runs = self.root / f"{change}.tsv"
                opened = []
                if change == "symlink":
                    runs.symlink_to(target)
                with patch.object(os, "open", open_output):
                    with self.assertRaises(SystemExit) as error:
                        gene_panel._write_tables(
                            ("--runs-out", runs, [], ["value"]),
                            ("--aggregate-out", self.aggregate, [], ["value"]),
                        )
                if change == "symlink":
                    self.assertEqual(opened, [target])
                    self.assertEqual(
                        str(error.exception), f"--runs-out {runs}: {os.strerror(errno.EEXIST)}"
                    )
                    self.assertEqual(runs.readlink(), target)
                else:
                    self.assertEqual(opened, [runs, self.aggregate])
                    self.assertEqual(
                        str(error.exception), f"--aggregate-out {self.aggregate}: second open blocked"
                    )
                self.assertTrue(runs.is_file())
                self.assertEqual(runs.read_bytes(), b"other writer" if change == "write" else b"")
                self.assertEqual(self.aggregate.read_bytes(), b"old aggregate\n")

    def test_invalid_sources(self):
        path = self.last / REPORT
        path.unlink()
        self.assert_rejected(path)
        path.symlink_to(self.root / "missing")
        self.assert_rejected(path)
        path.unlink()
        path.symlink_to(path)
        self.assert_rejected(path)
        path.unlink()
        path.mkdir()
        self.assert_rejected(path)
        path.rmdir()
        os.mkfifo(path)
        self.assert_rejected(path)

    def test_invalid_tables(self):
        path = self.last / REPORT
        for contents, message in (
            (b"", "header"),
            (b"key\tvalue\n", "metric"),
            (b"metric\tamount\n", "value"),
            (b"metric\tvalue\tvalue\n", "duplicate header"),
            (b"metric\tvalue\nterminal_pair_links\n", "columns"),
            (b"metric\tvalue\nterminal_pair_links\t1\t2\n", "columns"),
            (b"metric\tvalue\n\t1\n", "metric"),
            (b'metric\tvalue\nterminal_pair_links\t"1"x\n', "invalid TSV"),
            (b'metric\tvalue\nterminal_pair_links\t"1\n', "invalid TSV"),
            (b"metric\tvalue\nnote\t\xff\n", "UTF-8"),
        ):
            with self.subTest(contents=contents):
                path.write_bytes(contents)
                self.assert_rejected(path, message)

    def test_invalid_selected_metrics(self):
        for name, metric, value in (
            (SIM, "kmer_recall", "0.25"),
            (GENE, "output_gene_groups", "8"),
            (REPORT, "terminal_pair_links", "4"),
        ):
            path = self.last / name
            original = TABLES[name]
            entry = f"{metric}\t{value}\n"
            if name != REPORT:
                with self.subTest(missing=metric):
                    path.write_text(original.replace(entry, ""))
                    self.assert_rejected(path, metric, "missing")
            with self.subTest(duplicate=metric):
                path.write_text(original + f"{metric}\t99\n")
                self.assert_rejected(path, metric, "duplicate metric")
            for bad in ("", "oops", "NaN", "-Inf", "1e999"):
                with self.subTest(metric=metric, value=bad):
                    path.write_text(original.replace(entry, f"{metric}\t{bad}\n"))
                    self.assert_rejected(path, metric)
            path.write_text(original)

    def test_combined_sum_overflow_preserves_outputs(self):
        for panel in ("a", "b"):
            path = self.base / panel / "seed1" / SIM
            path.write_text(TABLES[SIM].replace("records\t10", "records\t1e308"))
        self.assert_rejected("combined", "assembly_records", "non-finite")


if __name__ == "__main__":
    unittest.main()
