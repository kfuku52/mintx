"""Run from the project root with -BS -m unittest bench.test_low_bridge_retry."""

import csv
from collections import Counter
import statistics
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from bench import low_bridge_retry as retry


class RetryTests(unittest.TestCase):
    def setUp(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root = Path(folder.name)

    def test_oriented_seed_and_vote_threshold(self):
        p = retry.pair("11-", "2+")
        self.assertEqual(p, ("2-", "11+"))
        self.assertEqual(p, retry.pair("2-", "11+"))
        self.assertNotEqual(p, retry.pair("11+", "2+"))
        r = dict(links="0:11-:2+:2:1:0,1:11-:2+:1:1:0,2:11-:2+:2:1:1,"
                       "3:11-:2+:2:0:0,4:2-:2+:2:1:0")
        self.assertEqual(list(retry.observations(r)), [("0:11-:2+:2:1:0", p, 2)])

    def test_trace_includes_other_seeds_and_prior_rejections(self):
        lines = ["retry-summary 8 4 3 1", "retry 1+ 3- 2 10 1 emit 201 tx8",
                 "retry 2+ 4- 4 22 0 repeat 0 tx8", "retry 5- 6- 3 7 1 prior_incomplete 194 ."]
        graph = dict(fragment_bridges="7", overlap_bridges="1")
        stats, trials = retry.flow(lines, {"tx8": 201}, graph)
        self.assertEqual((stats["prior"], stats["traversed"], stats["attempted"], stats["rejected"]),
                         (1, 2, 3, 2))
        targets = {"t": dict(links="20:4+:2-:4:1:0,60:5-:6-:3:1:0")}
        best = {("t", "tx8"): (.8, .8, 1., "tx8"), ("t", "*"): (.95, .95, 1., "tx9")}
        result, = retry.target_rows(targets, trials, best, {"t": "competition"})
        self.assertEqual(result["crossed"], "tx8")
        self.assertTrue(result["via_bridge"].startswith("tx8:"))
        self.assertTrue(result["best"].startswith("tx9:"))
        self.assertEqual(result["assignment"], "competition")
        for bad in (lines[:-1], lines[:2] + [lines[1], lines[3]],
                    [s.replace("tx8", "tx7") for s in lines],
                    [s.replace("2 10 1", "1 10 1") for s in lines]):
            with self.assertRaises(ValueError):
                retry.flow(bad, {"tx8": 201}, graph)

    def test_no_append_is_valid_only_with_complete_trace(self):
        graph = dict(fragment_bridges=4, overlap_bridges=0)
        stats, trials = retry.flow(["retry-summary 4 4 0 0"], {}, graph)
        self.assertEqual((stats["flow"], trials), (".", {}))
        with self.assertRaises(ValueError):
            retry.flow(["retry-summary 4 4 1 0"], {}, graph)
        with self.assertRaises(ValueError):
            retry.flow(["retry-summary 4 4 0 0"], {"tx1": 220}, graph)

    def test_rotation_and_header_bytes(self):
        self.assertEqual([retry.order(0, i)[0] for i in range(-1, 4)],
                         ["candidate", "base", "candidate", "base", "candidate"])
        self.assertEqual(retry.order(1, 0), retry.order(0, 1))
        base = ">tx1 len=4\nACTT\n"
        fa = self.root / "base.fa"
        fa.write_text(base)
        row = dict(sample="s", outputs="1", sha256=retry.panel.digest(fa), pairs="3", appended="0")
        report = dict(engine="v3", threads="4", organism="eukaryote", input_records="6",
                      orf_branch_paths="0", output_records="1")
        report.update(dict.fromkeys(("k min_len graph_nodes observed_edges unitigs fragment_links "
                                     "fragment_bridges overlap_bridges phased_paths splice_paths").split(), "1"))

        def run(binary, tmp, tag, files):
            (tmp / f"{tag}.fa").write_text(base if tag == "base" else base.replace("len", "Len"))
            return report, [], (1, 2, 3)

        with patch.object(retry, "run", run), self.assertRaisesRegex(ValueError, "original FASTA"):
            retry.benchmark(dict.fromkeys(retry.MODES), self.root, [], row, 0)

    def test_fasta_order_and_reverse_duplicates(self):
        fa = self.root / "candidate.fa"
        for q, seq in (("tx2", "AGTC"), ("tx2", "GACT"), ("tx3", "AGTT")):
            fa.write_text(f">tx1\nAGTC\n>{q}\n{seq}\n")
            with self.assertRaises(ValueError):
                retry.sequences(self.root, 1)
        fa.write_text(">tx1\nAGTC\n>tx2\nGACT\n>tx3\nAGTT\n")
        self.assertEqual(retry.sequences(self.root, 2), ({"tx3": 4}, 1))

    def test_matching_query_only_and_conflict(self):
        def line(q, a, b, t, length, mq=10, strand="+"):
            n = b - a
            return f"{q}\t200\t{a}\t{b}\t{strand}\t{t}\t{length}\t0\t{n}\t{n*95//100}\t{n}\t{mq}\n"
        paf = self.root / "example.paf"
        paf.write_text(line("old", 0, 180, "a", 200) + line("old", 0, 180, "b", 200)
                       + line("new", 0, 200, "c", 400)
                       + line("split", 0, 100, "a", 200) + line("split", 100, 200, "b", 200, 4)
                       + line("same", 0, 100, "a", 200) + line("same", 100, 200, "a2", 200)
                       + line("opp", 0, 100, "a", 200) + line("opp", 100, 200, "a2", 200, 8, "-"))
        genes = dict(a="A", a2="A", b="B", c="C")
        scores, _ = retry.panel.score(paf, set(genes), {"a", "b"})
        self.assertEqual(scores, dict(match90=1, match95=0, low90=1))
        added = {"new", "split", "same", "opp"}
        stats, best, assignments = retry.audit_hits(paf, genes, set(genes), {"a", "b"}, added, {"c"}, 1)
        self.assertEqual((stats["added_split"], stats["added_split5"], stats["base_conflict"]), (2, 1, 1))
        self.assertEqual((stats["added_q90"], stats["added_bi90"]), (1, 0))
        self.assertEqual(best["c", "*"], (.5, .5, 1., "new"))
        self.assertCountEqual(assignments.values(), ["competition", "matched"])


class EvidenceTests(unittest.TestCase):
    def test_frozen_panel_and_accounting(self):
        with retry.exact.FROZEN.open() as f:
            panel = {r["sample"]: r for r in csv.DictReader(f, delimiter="\t") if r["mode"] == "branch"}
        with retry.TARGETS.with_name("v3_low_bridge_retry.tsv").open() as f:
            results = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual([r["sample"] for r in results], list(panel))
        self.assertEqual(len(panel), 15)
        groups = retry.load_targets(None)
        for i, r in enumerate(results):
            sample = r["sample"]
            frozen = panel[sample]
            with self.subTest(sample=sample):
                self.assertEqual(r["base_sha256"], frozen["sha256"])
                for k in ("outputs", "match90", "match95", "low90"):
                    self.assertEqual(r["base_" + k], frozen[k])
                    self.assertGreaterEqual(int(r[k]), int(frozen[k]))
                self.assertEqual(int(r["outputs"]), int(frozen["outputs"]) + int(r["added"]))
                self.assertEqual(r["base_sha256"] == r["candidate_sha256"], r["added"] == "0")
                counts = Counter()
                if r["flow"] != ".":
                    for s in r["flow"].split(","):
                        status, n = s.split("=")
                        counts[status] += int(n)
                self.assertEqual(counts.total(), int(r["attempted"]))
                self.assertEqual(counts["emit"], int(r["added"]))
                self.assertEqual(counts.total()-counts["emit"], int(r["rejected"]))
                self.assertEqual(sum(n for key, n in counts.items() if key.startswith("prior_")), int(r["prior"]))
                self.assertEqual(int(r["lost"]), 0)
                self.assertEqual(int(r["targets"]), len(groups[sample]))
                self.assertEqual(int(r["repeats"]), 4 if sample in retry.REPEAT else 1)
                self.assertEqual(r["first"], retry.order(i, 0)[0])
                for mode in retry.MODES:
                    for metric in ("wall_s", "cpu_s", "rss_mib"):
                        key = mode + "_" + metric
                        values = list(map(float, r[key + "_runs"].split(",")))
                        self.assertEqual(len(values), int(r["repeats"]))
                        self.assertGreater(min(values), 0)
                        self.assertAlmostEqual(float(r[key]), statistics.median(values), delta=1.01e-6)

    def test_distinct_targets_and_shared_pairs(self):
        bridges = {}
        ids = set()
        observations = 0
        with retry.TARGETS.open() as f:
            for r in csv.DictReader(f, delimiter="\t"):
                name = r["sample"], r["target"]
                self.assertNotIn(name, ids)
                ids.add(name)
                self.assertGreaterEqual(10*int(r["covered"]), 9*int(r["length"]))
                self.assertGreaterEqual(int(r["simplified_runs"]), 5)
                for item, status, length, overlap in zip(
                        retry.observations(r), r["status"].split(","), r["bases"].split(","),
                        r["overlap"].split(","), strict=True):
                    _, p, n = item
                    info = n, status, length, overlap
                    self.assertEqual(bridges.setdefault((name[0], p), info), info)
                    self.assertGreater(int(overlap), 0)
                    observations += 1
        self.assertEqual((len(ids), observations, len(bridges)), (52, 58, 52))
        self.assertEqual(Counter(v[0] for v in bridges.values()), {2: 38, 3: 11, 4: 3})


if __name__ == "__main__":
    unittest.main()
