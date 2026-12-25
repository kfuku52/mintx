"""Focused local rescue checks including real executable / paired FASTQ fixtures."""
import gzip
import os
from pathlib import Path
import random
import subprocess
import tempfile
import unittest
from unittest.mock import patch

if __package__:
    from . import local_multi_k as trial
else:
    import local_multi_k as trial

rev = trial.exact.stages.reverse


def sequence(n):
    return "".join(random.Random(92).choices("ACGT", k=n))


def fastq(reads):
    return "".join(f"@spot{i}\n{s}\n+\n{'I'*len(s)}\n" for i, s in enumerate(reads))


def parents(records):
    return "".join(f">tx{i+1} len={len(s)}\n{s}\n" for i, s in enumerate(records))


class Executable(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        work = tempfile.TemporaryDirectory()
        cls.addClassCleanup(work.cleanup)
        root = Path(work.name).resolve()
        trial.build(root, tests=True)
        subprocess.run(["cargo", "build", "--example", "local_multi_k", "--locked", "--offline", "-j4"],
                       check=True, cwd=root / "source", env=dict(os.environ, CARGO_TARGET_DIR=str(root/"target")))
        cls.binary = root / "target/debug/examples/local_multi_k"

    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.tmp = Path(work.name)
        self.s = sequence(440)
        self.base = [self.s[:200], rev(self.s[240:])]
        self.fasta = self.tmp / "base.fa"
        self.fasta.write_text(parents(self.base))
        self.reads = [self.s[130:230], rev(self.s[210:310])]
        self.first = fastq([self.reads[0], rev(self.s[210:311])])
        self.second = fastq([self.reads[1], self.s[129:230]])
        self.counter = 0

    def execute(self, k=21, a=None, b=None, bad=False):
        self.counter += 1
        dest = self.tmp / str(self.counter)
        for i, seq in enumerate((self.first if a is None else a, self.second if b is None else b)):
            with gzip.open(self.tmp / f"{i}.gz", "wt") as f:
                f.write(seq)
        run = subprocess.run([self.binary, str(k), self.fasta, self.tmp / "0.gz", self.tmp / "1.gz", dest],
                             capture_output=True)
        if bad:
            self.assertNotEqual(run.returncode, 0)
            self.assertFalse((dest / "combined.fa").exists())
            return
        self.assertEqual(run.returncode, 0, run.stderr)
        trial.prefix(self.fasta, dest / "combined.fa")
        return dest

    def test_reconstruct_only_at_short_k_and_reproduce_bytes(self):
        dest = self.execute()
        c, links = trial.trace(dest, self.base, 21, 2)
        self.assertEqual((c["links"], c["kept"], c["distinct"], c["gaps"]), (1, 1, 2, 1))
        extra, single, spans = trial.additions(dest, self.base, links)
        self.assertEqual((extra, single, spans), ({"tx3": self.s}, {}, {"tx3": [200, 240]}))
        again = self.execute()
        for name in ("combined.fa", "single.fa", "counts", "trace"):
            self.assertEqual((dest/name).read_bytes(), (again/name).read_bytes())
        native = self.execute(k=25)
        c, other = trial.trace(native, self.base, 25, 2)
        self.assertEqual(c["disconnected"], 1)
        self.assertEqual((native/"combined.fa").read_bytes(), self.fasta.read_bytes())
        self.assertEqual(list(trial.differences([links, other]))[0]["only_kept"], 1)

    def test_swapped_duplicate_coordinates_only_sensitivity(self):
        dest = self.execute(a=fastq(self.reads), b=fastq(self.reads[::-1]))
        c, links = trial.trace(dest, self.base, 21, 2)
        self.assertEqual((c["exact"], c["distinct"], c["kept"], c["one"]), (2, 1, 0, 1))
        self.assertEqual(trial.additions(dest, self.base, links)[:2], ({}, {"tx3": self.s}))

    def test_without_opposite_anchors_no_pair_or_walk(self):
        dest = self.execute(b=fastq(["N"*100, "N"*100]))
        c, links = trial.trace(dest, self.base, 21, 2)
        self.assertEqual((c["recruited"], c["two"], c["attempts"], links), (2, 0, 0, {}))
        self.assertEqual(self.fasta.read_bytes(), (dest/"combined.fa").read_bytes())

    def test_unplaced_mates_can_supply_local_edges(self):
        # Linked mates alone leave a gap. A third pair's unplaced mate covers it.
        a = [self.s[110:190], self.s[115:195], self.s[100:180]]
        b = [rev(self.s[250:330]), rev(self.s[245:325]), rev(self.s[165:266])]
        dest = self.execute(a=fastq(a), b=fastq(b))
        counts, links = trial.trace(dest, self.base, 21, 3)
        self.assertEqual((counts["recruited"], counts["votes"], counts["kept"]), (3, 2, 1))
        self.assertEqual(trial.additions(dest, self.base, links)[0], {"tx3": self.s})
        dest = self.execute(a=fastq(a[:2]), b=fastq(b[:2]))
        self.assertEqual(trial.trace(dest, self.base, 21, 2)[0]["walks"], 0)

    def test_toy_rescue_reaches_independent_low_matching(self):
        # Substitute only a known fragmented assembly, exercise the rest of
        # the comparison including rotation, gzip, rescue and actual minimap2.
        ref, quant = self.tmp / "ref.fa", self.tmp / "quant.sf"
        ref.write_text(f">L\n{self.s}\n")
        quant.write_text("Name\tTPM\nL\t1\n")
        files = self.tmp/"1.gz", self.tmp/"2.gz", quant
        for path, reads in zip(files, (self.first, self.second)):
            with gzip.open(path, "wt") as f:
                f.write(reads)
        digest = trial.panel.digest(self.fasta)
        row = dict(sample="toy", sha256=digest, inputs_sha256=trial.panel.digest(*files),
                   outputs="2", eligible="1", low_eligible="1", pairs="2", appended="0")
        saved = dict(base_sha256=digest, base_k=25, screen=1, gained_screen=1, species="toy",
                     base_match90=0, base_match95=0, base_low90=0, base_low95=0, base_hits_low90=0,
                     base_aligned=2, base_q90=2, base_bi90=0, base_expressed=0, base_split=0,
                     base_split5=0, base_conflict=0)
        report = dict(engine="v3", organism="eukaryote", threads="4", input_records="4",
                      orf_branch_paths="0", k="25", syncmer_s="17", output_records="2",
                      output_bases="400", **trial.prior.SETTINGS)
        with (
            patch.object(trial.prior, "assemble", return_value=(report, (1, 2, 3))),
            patch.object(trial.panel, "MM2", os.environ.get("MINTX_TEST_MINIMAP2", trial.panel.MM2)),
        ):
            stats, audit = trial.evaluate(self.tmp, self.tmp, (None, self.binary), row, files, saved,
                                          0, (ref, {"L": "g"}), {"L"}, {"L"})
        for key in ("added", "low90", "match95", "only_kept", "only_hits", "span", "recovered"):
            self.assertEqual([r[key] for r in stats], [0, 1], key)
        self.assertEqual([r["matched"] for r in audit], [0, 1])

    def test_bad_inputs(self):
        for k in [14, 20, 33]:
            self.execute(k=k, bad=True)
        for a in ["", "@spot0\nA\n+\n", self.first.replace("spot1", "wrong"),
                  self.first.replace("spot1", "spot1/2"), self.first.replace("A", "X"),
                  fastq(self.reads[:1])]:
            self.execute(a=a, bad=True)
        self.fasta.write_text(parents(self.base).replace("tx2", "tx1"))
        self.execute(bad=True)

    def test_trace_and_bytes_must_agree(self):
        dest = self.execute()
        with self.assertRaises(ValueError):
            trial.trace(dest, self.base, 21, 1)
        path = dest/"trace"
        path.write_text(path.read_text().replace("kept", "one"))
        with self.assertRaises(ValueError):
            trial.trace(dest, self.base, 21, 2)
        new = dest/"combined.fa"
        new.write_bytes(new.read_bytes().replace(b"tx1", b"bad"))
        with self.assertRaises(ValueError):
            trial.prefix(self.fasta, new)


class Analysis(unittest.TestCase):
    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.tmp = Path(work.name)

    def test_analysis_rejects_rc_and_out_of_order_extras(self):
        base = [sequence(160), sequence(200)]
        links = {(0, 3): dict(status="kept", tx=3, a=0, b=3, gap=0)}
        for name, seq in [("tx3", rev(base[0])), ("tx4", "".join(base)), ("tx3", "G"*360)]:
            (self.tmp/"combined.fa").write_text(f">{name}\n{seq}\n")
            with self.assertRaises(ValueError):
                trial.additions(self.tmp, base, links)

    def test_cutoffs_independent_matching_and_one_record_spans(self):
        paf = self.tmp / "tiny.paf"
        def line(q, t, n):
            return f"{q}\t200\t0\t{n}\t+\t{t}\t200\t0\t{n}\t{n}\t{n}\t60\n"
        paf.write_text(line("q", "A", 190) + line("q", "L", 180) + line("r", "L", 179))
        scores, graphs = trial.score(paf, {"A", "L"}, {"L"}, {"q": "T"*200, "r": "G"*200})
        self.assertEqual(scores, dict(match90=1, match95=1, low90=1, low95=0))
        self.assertEqual(trial.quality(paf, {"q"}, {"q": [28, 162]}), 1)
        self.assertEqual(trial.quality(paf, {"q"}, {"q": [28, 163]}), 0)
        self.assertEqual(trial.gains(graphs, graphs)["gain_match90"], 0)
        with self.assertRaises(ValueError):
            trial.gains(graphs, dict(graphs, low90={"r": {"L"}}))

    def test_same_attempts_required(self):
        link = dict(status="kept", votes=2, local=4)
        with self.assertRaises(ValueError):
            list(trial.differences([{(0, 3): link}, {(0, 3): dict(link, local=5)}]))

    def test_parent_touch_and_edge_are_separate(self):
        links = {(0, 3): dict(status="kept", local=3)}
        rows = list(trial.follow("s", "native", {"A", "B"}, {"A"},
                                 {"A": {"tx1"}, "B": {"tx1", "tx2"}}, links,
                                 {"B": "competition"}, {"B"}))
        self.assertEqual([r["links"] for r in rows], [1, 1])
        self.assertEqual([r["both_tried"] for r in rows], [0, 1])
        self.assertEqual([r["edge"] for r in rows], [0, 1])
        self.assertEqual([r["matched"] for r in rows], [0, 0])

    def test_frozen_cohorts(self):
        saved, prior, _ = trial.cohorts(None)
        self.assertEqual(sum(len(group) for group in prior.values()), 18)
        self.assertEqual(sum(int(r["screen"]) for r in saved.values()), 1083)

    def test_medians_keep_individual_values(self):
        times = trial.timing([(4., 5., 20., 1.), (2., 4., 22., .6)], "")
        self.assertEqual(times["wall_s"], 3.)
        self.assertEqual(times["scan_s"], .8)
        self.assertEqual(times["rss_mib_runs"], "20.00000,22.00000")


if __name__ == "__main__":
    unittest.main()
