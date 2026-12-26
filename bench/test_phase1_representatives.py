"""Offline replay invariants and integrity of the paired release."""
from collections import Counter
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase1_completeness as p
import phase1_longest as longest
import phase1_representatives as replay


class Representatives(unittest.TestCase):
    def test_panel_transfer_does_not_publish_corruption(self):
        payload = b"verified reference"
        expected = p.digest(payload)
        with tempfile.TemporaryDirectory() as tmp, patch.object(replay.sp, "Popen") as popen:
            dest = Path(tmp)/"reference.gz"
            proc = popen.return_value.__enter__.return_value
            proc.wait.return_value = 0
            proc.stdout = io.BytesIO(payload[:-1])
            with self.assertRaisesRegex(ValueError, "digest"):
                replay.download("reference.gz", dest, expected)
            self.assertFalse(dest.exists())
            proc.stdout = io.BytesIO(payload)
            replay.download("reference.gz", dest, expected)
            self.assertEqual(dest.read_bytes(), payload)
            replay.download("reference.gz", dest, expected)
            self.assertEqual(popen.call_count, 2)

    def test_primary_bytes_and_ordered_self_maps(self):
        with tempfile.TemporaryDirectory() as tmp:
            full, rep, mapping = (Path(tmp)/name for name in ("full.fa", "rep.fa", "map.tsv"))
            a, b, c = b">a len=2\nAC\n", b">b len=2\nGT\n", b">c len=2\nAG\n"
            full.write_bytes(a+b+c)
            pin = p.sha(full)
            header = "transcript\trepresentative\tlength\torf_aa\n"
            body = "a\ta\t2\t0\nb\ta\t2\t0\nc\tc\t2\t0\n"

            def check(records=a+c, rows=body):
                rep.write_bytes(records)
                mapping.write_text(header+rows)
                return replay.subset(full, rep, mapping, pin, 3)

            self.assertEqual(check(), 2)
            for records in (c+a, a+a, a+c.replace(b"AG", b"AA"), a+c.replace(b"len=2", b"len=3")):
                with self.assertRaises(ValueError):
                    check(records)
            for rows in (body.replace("a\ta", "a\tc"), body.replace("b\ta", "b\tb"),
                         body.replace("b\ta", "b\tx"), body[:-8], body+body):
                with self.assertRaises(ValueError):
                    check(rows=rows)
            full.write_bytes(a+b+c+b"\n")
            with self.assertRaisesRegex(ValueError, "primary"):
                check()

    def test_cached_nested_samples_require_both_sizes_and_both_mates(self):
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp)
            raw = [dest/"left", dest/"right"]
            for path in raw:
                path.write_text(path.name)
            qc = dict(raw=[dict(sha256=p.sha(path)) for path in raw], samples={})
            for size in (p.plan.SMALL, p.plan.TARGET):
                mates = [dest/f"{size}_{i}.fq" for i in (1, 2)]
                for path in mates:
                    path.write_text(path.name)
                qc["samples"][str(size)] = dict(sha256=list(map(p.sha, mates)))
            (dest/"qc.json").write_bytes(p.plan.encode(qc))
            self.assertEqual(replay.sample(None, raw, qc, dest), mates)
            for path in dest.glob("*.fq"):
                path.write_text("corrupt")
                with self.assertRaisesRegex(ValueError, "nested pair"):
                    replay.sample(None, raw, qc, dest)
                path.write_text(path.name)
            with self.assertRaisesRegex(ValueError, "raw input"):
                replay.sample(None, raw[::-1], qc, dest)

    def test_replay_rejects_disagreement_before_native_scoring(self):
        original = dict(properly_paired=50, bi90=dict(one_to_one=3), chimera_candidate_sequences=2)
        with patch.object(replay, "marker_calls") as calls:
            for key in original:
                changed = dict(original, **{key: 0})
                with self.assertRaisesRegex(ValueError, "local full"):
                    replay.result(None, None, None, dict(quality=original), None, None, None, [changed, {}])
            calls.assert_not_called()

    def test_remap_counts_primary_qc_passed_reads_only(self):
        flags = [99, 147, 77, 141, 99+256, 147+512, 99+2048, 65, 129]
        lines = [b"@SQ\tSN:tx1\n"] + [f"read\t{flag}\ttx1\n".encode() for flag in flags]
        self.assertEqual(replay.tally(lines, 6), 2)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            replay.tally(lines, 8)

    def test_remap_reuse_requires_identical_inputs_and_count(self):
        with tempfile.TemporaryDirectory() as tmp, patch.object(replay.sp, "Popen") as popen, \
                patch.object(replay.plan, "TARGET", 1):
            mm, fa, left, right = paths = [Path(tmp)/x for x in ("mm", "in.fa", "left", "right")]
            for path in paths:
                path.write_text(path.name)
            proc = popen.return_value.__enter__.return_value
            proc.wait.return_value = 0
            for n, path in enumerate([None, *paths, fa.with_suffix(".remap.json")], 1):
                if path == fa.with_suffix(".remap.json"):
                    path.write_bytes(p.plan.encode(dict(replay.read(path), proper=1)))
                elif path:
                    path.write_text("changed")
                proc.stdout = io.BytesIO(b"a\t99\ttx\na\t147\ttx\n")
                for _ in range(2):
                    self.assertEqual(replay.remap(mm, fa, [left, right]), 2)
                self.assertEqual(popen.call_count, n)

    def test_complete_losses_are_distinct_from_duplicate_to_single(self):
        before = dict(zip("abcdef", "DDSFSM"))
        after = dict(zip("abcdef", "SFMMSM"))
        changes = replay.transitions(before, after)
        self.assertEqual(changes["D_to_S"], 1)
        self.assertEqual(changes["complete_lost"], 2)
        self.assertEqual(changes["changed_markers"],
                         dict(D_to_S=["a"], D_to_F=["b"], S_to_M=["c"], F_to_M=["d"]))
        with self.assertRaisesRegex(ValueError, "unpaired"):
            replay.transitions(before, dict(after, g="S"))

    def test_published_pairing_and_parent_identity(self):
        info = replay.read(p.EVIDENCE/"phase1_longest.json")
        with (p.EVIDENCE/"phase1_completeness.tsv").open() as f:
            parents = list(csv.DictReader(f, delimiter="\t"))
        self.assertEqual(len(parents), 32)
        path = p.EVIDENCE/"phase1_representatives.json"
        evidence = json.loads(path.read_bytes())
        self.assertEqual(evidence["previous"]["previous"]["parent_tsv_sha256"], replay.BASE)
        self.assertEqual(evidence["previous"]["previous"]["asof"], replay.ASOF)
        self.assertEqual(evidence["previous"]["sha256"], info["previous"]["representatives_sha256"])
        self.assertEqual(evidence["previous"]["sha256"],
                         "43fd75866841e7e9fe2b4bd4454235deb53d444df06f17a6a3395e98fb4daaff")
        self.assertEqual(p.digest(p.plan.encode(evidence["runs"][:6])),
                         "8cdaeaad8f94d040a19bf84cd7a71af0d20197955d5b852ef6c76aae3a9edba9")
        self.assertEqual(evidence["previous"]["previous"]["sha256"],
                         "9c32a1a198171b69d5a41b2f857a48454e0a2b2a6f43332f653261fd49f344b7")
        self.assertEqual(p.digest(p.plan.encode(evidence["runs"][:5])),
                         "ed485aef0b4575ac80ca5e3850d4305405a75c52be7d9083194a435dc05e0a51")
        self.assertEqual(evidence["parent_tsv_sha256"], info["parent_tsv_sha256"])
        self.assertEqual(evidence["parent_tsv_sha256"], info["representatives"]["parent_tsv_sha256"])
        self.assertEqual(evidence["files"], info["files"])
        self.assertEqual(evidence["asof"], info["asof"])
        self.assertEqual(p.sha(path), info["representatives"]["sha256"])
        with (p.EVIDENCE/"phase1_longest.tsv").open() as f:
            reps = {r["run"]: r for r in csv.DictReader(f, delimiter="\t")
                    if r["tool"] == p.REP and r["status"] == "ok"}
        rows = []
        for parent in parents:
            rows.append(parent)
            if parent["tool"] == "mintx-v3":
                rows.append(reps[parent["run"]])
        self.assertEqual(len(rows), 40)
        indices = [i for i, r in enumerate(rows) if r["tool"] == "mintx-v3"]
        self.assertEqual(tuple(rows[i]["run"] for i in indices), tuple(p.PANEL))
        for i, item in zip(indices, evidence["runs"], strict=True):
            parent, rep = rows[i:i+2]
            self.assertEqual(rep["tool"], p.REP)
            self.assertEqual(rep["status"], "ok")
            for k in ("run", "trial", "genetic_code", "estimator", "lineage_sha256", "n",
                      "targets", "reference_comparison"):
                self.assertEqual(parent[k], rep[k])
            self.assertEqual(item["run"], parent["run"])
            self.assertEqual(item["trial"], int(parent["trial"]))
            self.assertEqual(item["selection_code"], int(parent["genetic_code"]))
            self.assertEqual(item["selection_starts"], "ATG")
            if item["run"] == p.CILIATE:
                self.assertNotEqual(item["global_code6_primary_sha256"], item["primary_sha256"])
                self.assertRegex(item["selection_only_lib_sha256"], "^[a-f0-9]{64}$")
            else:
                self.assertNotIn("selection_only_lib_sha256", item)
            self.assertEqual(item["primary_sha256"], parent["assembly_sha256"])
            self.assertEqual(item["parent_assembly_sha256"], parent["assembly_sha256"])
            self.assertEqual(item["full_marker_sha256"], parent["marker_sha256"])
            self.assertTrue(item["full_quality_equal"])
            self.assertEqual(item["full_paf_equal"], dict(rna_paf_sha256=True, genome_paf_sha256=True))
            inputs = info["inputs"][parent["run"]]
            self.assertEqual(item["references"], inputs["references"])
            self.assertEqual(item["eligible_sha256"], inputs["eligible_sha256"])
            self.assertEqual(len(item["mates_sha256"]), 2)
            for field in ("map_sha256", "assembler_sha256", "commands_sha256",
                          "rna_paf_sha256", "genome_paf_sha256"):
                self.assertRegex(item[field], "^[a-f0-9]{64}$")
            if parent["run"] not in replay.RUNS:
                self.assertEqual(item["raw_sha256"], [m["sha256"] for m in p.PANEL[parent["run"]]["raw"]])
                self.assertEqual(item["summary_sha256"], rep["summary_sha256"])
                self.assertEqual(item["full_summary_sha256"], parent["summary_sha256"])
                self.assertEqual(item["properly_paired"], int(rep["properly_paired"]))
                self.assertEqual(item["full_properly_paired"], int(parent["properly_paired"]))
            if parent["run"] == longest.SIXTH:
                self.assertEqual((parent["records"], rep["records"]), ("49084", "30852"))
                self.assertEqual((item["full_properly_paired"], item["properly_paired"]), (9209136, 9082230))
                self.assertEqual({k: len(v) for k, v in item["changed_markers"].items()},
                                 {"D_to_S": 57, "F_to_M": 1})
                self.assertEqual(item["mates_sha256"], [
                    "7228ffd6061a0b01c28b022fd4f91339e6d74d5c6d2c8b5345056d4e4630efac",
                    "93b6f44cee4342de02286470f8c5c9a1f242dc194848f4bb4c3415351fe5772d"])
            for k in ("assembly_sha256", "marker_sha256"):
                self.assertEqual(rep[k], item[k])
                self.assertNotEqual(rep[k], parent[k])
            for k in ("job", "seconds", "cpu_seconds", "peak_rss_bytes", "sampled_group_rss_bytes",
                      "peak_work_bytes", "zip_sha256", "report_sha256", "receipt_sha256"):
                self.assertEqual(rep[k], "")
            n = int(rep["records"])
            self.assertLess(n, int(parent["records"]))
            self.assertEqual(n, item["records"])
            for field, matches in [("f1", int(rep["matches"])), ("f1_95", item["matches_95"])]:
                self.assertAlmostEqual(float(rep[field]), 200*matches/(n+int(rep["targets"])), places=7)
            self.assertAlmostEqual(float(rep["proper_pct"]), int(rep["properly_paired"])/100000)
            self.assertAlmostEqual(float(rep["chimera_pct"]), 100*int(rep["chimera_candidates"])/n, places=5)
            counts = Counter({k: int(parent[k]) for k in "SDFM"})
            changed = set()
            for transition, ids in item["changed_markers"].items():
                old, new = transition.split("_to_")
                self.assertEqual(len(changed.union(ids)), len(changed)+len(ids))
                changed.update(ids)
                counts[old] -= len(ids)
                counts[new] += len(ids)
            self.assertEqual(item["D_to_S"], len(item["changed_markers"].get("D_to_S", [])))
            self.assertEqual(int(parent["C"])-int(rep["C"]), item["complete_lost"])
            counts["C"] = counts["S"]+counts["D"]
            for k in "CSDFM":
                self.assertEqual(int(rep[k]), counts[k])
                self.assertAlmostEqual(float(rep[k+"_pct"]), 100*counts[k]/125)
        self.assertEqual(p.matched(rows)[0], p.matched(parents)[0])
        with self.assertRaisesRegex(ValueError, "pairing"):
            p.matched(rows[:1]+rows[2:])


if __name__ == "__main__":
    unittest.main()
