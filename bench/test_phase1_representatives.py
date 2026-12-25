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

    def test_remap_counts_primary_qc_passed_reads_only(self):
        flags = [99, 147, 77, 141, 99+256, 147+512, 99+2048, 65, 129]
        lines = [b"@SQ\tSN:tx1\n"] + [f"read\t{flag}\ttx1\n".encode() for flag in flags]
        self.assertEqual(replay.tally(lines, 6), 2)
        with self.assertRaisesRegex(ValueError, "incomplete"):
            replay.tally(lines, 8)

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
            parents = [r for r in csv.DictReader(f, delimiter="\t") if r["run"] in replay.RUNS]
        self.assertEqual(len(parents), 20)
        path = p.EVIDENCE/"phase1_representatives.json"
        evidence = json.loads(path.read_bytes())
        self.assertEqual(evidence["parent_tsv_sha256"], replay.BASE)
        self.assertEqual(evidence["files"], info["files"][:len(evidence["files"])])
        self.assertEqual(evidence["asof"], info["previous"]["asof"])
        self.assertEqual(p.sha(path), info["representatives"]["sha256"])
        with (p.EVIDENCE/"phase1_longest.tsv").open() as f:
            reps = {r["run"]: r for r in csv.DictReader(f, delimiter="\t")
                    if r["tool"] == p.REP and r["status"] == "ok"}
        rows = []
        for parent in parents:
            rows.append(parent)
            if parent["tool"] == "mintx-v3":
                rows.append(reps[parent["run"]])
        self.assertEqual(len(rows), 25)
        indices = [i for i, r in enumerate(rows) if r["tool"] == "mintx-v3"]
        self.assertEqual(tuple(rows[i]["run"] for i in indices), replay.RUNS)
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
