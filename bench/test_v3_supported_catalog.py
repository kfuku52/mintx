"""Tests for full-PAF scoring, subset integrity, timing design and raw-pair evidence."""
from collections import Counter
import gzip
from pathlib import Path
import tempfile
import unittest

if __package__:
    from . import v3_supported_catalog as bench, v3_supported_catalog_metrics as metrics
    from . import v3_supported_catalog_audit as audit
else:
    import v3_supported_catalog as bench
    import v3_supported_catalog_audit as audit
    import v3_supported_catalog_metrics as metrics


def hit(q, target, n=200):
    return (f"{q}\t200\t0\t{n}\t-\t{target}\t200\t0\t{n}\t{n}\t{n}\t0\ttp:A:S\n")


class Comparisons(unittest.TestCase):
    def test_target_preferences_are_deterministic_and_augment(self):
        # Initially q1 takes a. Matching b requires moving a to q2.
        graph = {"q1": {"a", "b"}, "q2": {"a", "c"}}
        self.assertEqual(metrics.matching(graph), {"a", "b"})
        self.assertEqual(metrics.matching(dict(reversed(graph.items()))), {"a", "b"})
        self.assertEqual(metrics.matching({}), set())

    def test_individual_turnover_despite_constant_totals(self):
        old = {"matches": {"x", "y"}}
        new = {"matches": {"x", "z"}}
        a = (None, old, {90: {("q", "y")}, 95: set()}, Counter(g=2))
        b = (None, new, {90: {("q", "z")}, 95: set()}, Counter(g=1, h=1))
        change, edges = metrics.compare(b, a)
        self.assertEqual(change["matches"], dict(lost=["y"], gained=["z"]))
        self.assertEqual(change["gene_counts"], {"g": [2, 1], "h": [0, 1]})
        self.assertEqual((edges["edges90_lost"], edges["edges90_gained"]), (1, 1))

    def test_lost_partial_coverage_is_visible_with_no_bilateral_edges(self):
        full = dict(left="A"*100, right="C"*100)
        intervals = {"left": {("x", 0, 100)}, "right": {("x", 80, 180)}}
        def score(ids):
            return metrics.score(ids, {90: {}, 95: {}}, intervals, full, {"x": "A"*200},
                                 {"x": "g"}, {"x"}, {"x"}, set())
        parent = score(set(full))
        subset = score({"left"})
        changes, edges = metrics.compare(subset, parent)
        self.assertEqual(changes, {"union90": {"lost": ["x"], "gained": []}})
        self.assertEqual(sum(edges.values()), 0)
        self.assertEqual(parent[0]["partial"], 2)

    def test_within_gene_drops_cross_gene_hits_before_rematching(self):
        graph = {"q1": {"a", "b"}, "q2": {"a"}, "q3": {"a", "c"}, "q4": {"c", "d"}}
        genes = dict(a="g", b="g", c="h", d="i")
        self.assertEqual(metrics.within_gene(graph, genes), {"a", "b"})

    def test_occurrence_labels_assigned_on_parent(self):
        records = {"z": "TT", "x": "AG", "a": "TT"}
        labels = metrics.labels(records, True)
        self.assertEqual(list(labels), list(bench.study.canonical(records)))
        self.assertEqual(list(labels.values()), ["x", "z", "a"])
        self.assertTrue(list(labels)[2].endswith("_1"))
        self.assertEqual(metrics.labels(records, False), {q: q for q in records})

    def test_balanced_serial_trials(self):
        for i in range(4):
            measured = [bench.order(i, trial) for trial in range(1, 7)]
            self.assertEqual(len(set(measured)), 6)
            for first, second in zip(measured[::2], measured[1::2]):
                self.assertEqual(first, second[::-1])
                self.assertEqual(set(first), set(bench.ARMS))


class Replay(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.dir = Path(tmp.name)
        self.q = [f">q{i} len=200\n{b*200}\n" for i, b in enumerate("ACGT")]
        self.write("full.fa", "".join(self.q))
        self.write("rep.fa", self.q[0])
        self.write("supported.fa", self.q[0] + self.q[1] + self.q[3])
        self.write("report.tsv", "output_records\t4\nrepresentative_records\t1\nsupported_records\t3\n")
        self.write("map.tsv", "transcript\trepresentative\tlength\torf_aa\n" +
                   "".join(f"q{i}\tq0\t200\t0\n" for i in range(4)))
        self.write("support.tsv", metrics.recovery.SUPPORT + "\n" +
                   "".join(f"q{i}\t200\t1\t0\t{i+3}\n" for i in range(4)))
        self.quant = self.write("quant.sf", "Name\tLength\tTPM\na\t200\t1\nb\t200\t5\nc\t200\t0.5\n")
        self.ref = self.write("ref.fa", "".join(f">{t} gene:g\n{b*200}\n" for t, b in zip("abc", "ACG")))
        self.hits = [("q0", "a", 190), ("q0", "b", 180), ("q1", "a", 180),
                     ("q2", "b", 200), ("q3", "c", 200)]
        self.paf = self.write("original.paf", "".join(hit(*args) for args in self.hits))
        full = bench.study.queries(self.dir / "full.fa")
        bench.study.write_query(self.dir / "stable.fa", bench.study.canonical(full))
        stable = {q: name for name, q in metrics.labels(full, True).items()}
        self.write("stable.paf", "".join(hit(stable[q], t, n) for q, t, n in self.hits))

    def write(self, name, data):
        path = self.dir / name
        path.write_text(data)
        return path

    def test_replay_matches_existing_audit_including_secondary_and_unaligned(self):
        rows, changes = bench.evaluate(self.dir, self.ref, self.quant, "test")
        self.assertEqual(len(rows), 6)
        for row in rows:
            audit = metrics.recovery.audit(self.dir / "full.fa", self.dir / (row["catalog"] + ".fa"),
                                           self.dir / "support.tsv", self.paf, salmon=self.quant)
            for key in ("matches", "matches95", "records", "targets", "depth_lt5"):
                self.assertEqual(row[key], audit[key])
            self.assertEqual(row["short_query"], audit["short"])
            self.assertEqual(row["low"], audit["tpm1to5_matches"])
            for key in ["F1_90", "F1_95"]:
                self.assertAlmostEqual(float(row[key]), audit[key], places=5)
        supported = rows[2]
        self.assertEqual([supported[k] for k in ["records", "targets", "low_targets", "matches",
                         "matches95", "eligible_multi", "eligible_extra", "multi", "extra"]],
                         [3, 2, 1, 2, 1, 1, 1, 1, 1])
        self.assertEqual(changes["original"]["supported"]["vs_full"]["hits95"]["lost"], ["b"])
        self.assertEqual(changes["stable"]["supported"]["vs_original"], {})

    def test_reject_invalid_subsets_and_map(self):
        for records in ([1, 3], [0, 0, 3], [1, 0, 3]):
            self.write("supported.fa", "".join(self.q[i] for i in records))
            with self.assertRaises(ValueError):
                bench.catalogs(self.dir)
        self.write("supported.fa", self.q[0] + self.q[1].replace("C", "A") + self.q[3])
        with self.assertRaises(ValueError):
            bench.catalogs(self.dir)
        self.write("supported.fa", self.q[0] + self.q[1] + self.q[3])
        path = self.dir / "map.tsv"
        path.write_text(path.read_text().replace("q3\tq0", "q3\tq1"))
        with self.assertRaises(ValueError):
            bench.catalogs(self.dir)

    def test_audit_uses_recorded_k_and_rejects_output_drift(self):
        with (self.dir / "report.tsv").open("a") as out:
            out.write("k\t23\nengine\tv3\nthreads\t2\norganism\teukaryote\ninput_records\t6\n"
                      "supported_rescued\t2\nsupported_pruned\t1\nassembly_ms\t10\n")
        common, counts = bench.report(self.dir, 3, True)
        entry = dict(pairs=3, shared=dict(bench.hashes(self.dir, bench.OUTPUTS), report_static=common),
                     supported=dict(counts, sha256=bench.sha(self.dir / "supported.fa")))
        for file, old, new in (("report.tsv", "23", "25"), ("map.tsv", "q1", "x1"),
                               ("supported.fa", "AAAA", "TTTT")):
            path = self.dir / file
            content = path.read_text()
            path.write_text(content.replace(old, new))
            with self.assertRaisesRegex(ValueError, "output changed"):
                audit.verify(self.dir, entry)
            path.write_text(content)
        report = self.dir / "report.tsv"
        report.write_text(report.read_text().replace("ms\t10", "ms\t89"))
        self.assertEqual(audit.verify(self.dir, entry), 23)

    def test_bad_paf_on_omitted_query_is_fatal(self):
        with self.paf.open("a") as out:
            out.write(hit("q2", "a").replace("q2\t200", "q2\t180"))
        with self.assertRaises(ValueError):
            bench.evaluate(self.dir, self.ref, self.quant, "test")

    def test_short_targets_are_separate_from_short_queries(self):
        full = dict(a="G"*500, b="A"*499)
        refs = dict(x="G"*499, y="A"*500)
        graph = {"a": {"x"}}
        score, *_ = metrics.score(set(full), {90: graph, 95: graph}, {}, full, refs,
                                  dict(x="X", y="Y"), set(refs), set(), set())
        self.assertEqual((score["short"], score["short_query"]), (1, 0))


class RawEvidence(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.left = Path(tmp.name) / "r1.fq"
        self.right = Path(tmp.name) / "r2.fq.gz"

    def test_global_subtraction_and_record_attribution(self):
        # The representative explains GTT and the rescued record explains AGG.
        # AAT occurs twice in a and in reverse on b. CCC occurs twice only in a.
        full = dict(rep="AAC", rescue="CCT", a="GTTNAGGNAATNAATNCCCC", b="ATT", c="AANA")
        ids = dict(full=set(full), rep={"rep"}, supported={"rep", "rescue"})
        owners, lost = audit.missing(full, ids, 3)
        self.assertEqual(owners, {b"AGG": None, b"AAT": None, b"CCC": "a"})
        self.assertEqual(lost, {b"AAT", b"CCC"})
        self.assertEqual(audit.missing(full, dict.fromkeys(ids, set(full)), 3), ({}, set()))

    def test_pair_deduplication_quality_and_strands(self):
        # A repeated window and a reverse hit on the other mate count once.
        # One occurrence with all bases at Q20 or higher qualifies the pair.
        self.left.write_bytes(b"@x/1 extra\nAATAATNCCC\n+\n!II555I555\n"
                              b"@y/1\natt\n+\n54I\n@z\nGGGG\n+\n5555\n")
        self.right.write_bytes(gzip.compress(b"@x/2\nATT\n+\nIII\n@y/2\nAGG\n+\nIII\n"
                                             b"@z other\nCCC\n+\nIII\n"))
        owners = {b"AGG": "r", b"AAT": None, b"CCC": "a", b"AAA": "b"}
        counts, clean, pairs, ambiguous = audit.count_pairs(
            self.left, self.right, 3, 3, owners, {b"AAT", b"CCC"})
        self.assertEqual(counts, {b"AAT": 2, b"CCC": 2, b"AGG": 1})
        self.assertEqual(clean, {b"AAT": 1, b"CCC": 2, b"AGG": 1})
        self.assertEqual(pairs, {"rep": 3, "supported": 3})
        self.assertEqual(ambiguous, {"rep": 2, "supported": 2})

    def test_pairs_with_two_private_words_and_no_shared_word(self):
        # The two mates implicate two records for rep but just one for supported.
        # Repeated observations with distinct names remain distinct raw pairs.
        self.left.write_bytes(b"@x\nAAC\n+\nIII\n@y\nAAC\n+\nIII\n")
        self.right.write_bytes(gzip.compress(b"@x\nCAT\n+\nIII\n@y\nCAT\n+\nIII\n"))
        owners = {b"AAC": "a", b"ATG": "b", b"ACC": "c"}
        counts, clean, pairs, ambiguous = audit.count_pairs(
            self.left, self.right, 2, 3, owners, {b"AAC", b"ACC"})
        self.assertEqual(counts, {b"AAC": 2, b"ATG": 2})
        self.assertEqual(clean, counts)
        self.assertEqual(pairs, {"rep": 2, "supported": 2})
        self.assertEqual((ambiguous["rep"], ambiguous["supported"]), (2, 0))

    def test_record_bins_and_shared_words(self):
        full = dict(a="CCCNAAT", b="AAA", c="ATT", d="GTT", e="GGA")
        owners = {b"CCC": "a", b"AAT": None, b"AAA": "b", b"AAC": "d"}
        counts = Counter({b"AAT": 3, b"CCC": 2, b"AAC": 1})
        result = audit.summarize(full, set(full), 3, owners.keys(), owners, counts,
                                 Counter({b"CCC": 2, b"AAT": 1}))
        self.assertEqual(result, dict(omitted=5, records_no_loss=1, records_zero=1,
                         records_one=1, records_ge2=2, records_private_ge2=1, records_q20_ge2=1,
                         lost_kmers=4, zero=1, one=1, ge2=2, max_pairs=3, shared=1, shared_ge2=1,
                         q20_any=2, q20_ge2=1))
        empty = audit.summarize(full, {"a"}, 3, set(), {}, Counter(), Counter())
        self.assertEqual((empty["records_no_loss"], empty["max_pairs"]), (1, 0))

    def test_raw_input_validation(self):
        ok = b"@x\nACG\n+\nIII\n"
        self.left.write_bytes(ok)
        for mate in (b"", ok + ok, ok.replace(b"x", b"y"), ok.replace(b"x", b"x/1"),
                     ok.replace(b"+", b"-"), ok[:-2], ok.replace(b"I", b" ")):
            self.right.write_bytes(gzip.compress(mate))
            with self.assertRaises(ValueError):
                audit.count_pairs(self.left, self.right, 1, 3, {}, set())
        self.right.write_bytes(gzip.compress(ok))
        with self.assertRaisesRegex(ValueError, "pair count"):
            audit.count_pairs(self.left, self.right, 2, 3, {}, set())
        self.left.write_bytes(ok + ok)
        self.right.write_bytes(gzip.compress(ok + ok))
        with self.assertRaisesRegex(ValueError, "duplicate"):
            audit.count_pairs(self.left, self.right, 2, 3, {}, set())

    def test_competition_distinguishes_lost_matches_and_checks_both_labels(self):
        ids = dict(full={"a", "b", "c"}, rep={"a"}, supported={"a", "b"})
        rows = [dict(run="test", method=method, catalog=name, records=len(keep),
                     bilateral=len(keep), matches=min(len(keep), 2),
                     edges90_lost=3-len(keep), edges95_lost=0)
                for method in ("original", "stable") for name, keep in ids.items()]
        self.assertEqual(audit.competition(rows, "test", ids, "rep"),
                         dict(bilateral_removed=2, matches_lost=1, competition_removed=1,
                              edges90_lost=2, edges95_lost=0))
        rows[-1]["edges95_lost"] = 1
        with self.assertRaisesRegex(ValueError, "stable"):
            audit.competition(rows, "test", ids, "supported")


if __name__ == "__main__":
    unittest.main()
