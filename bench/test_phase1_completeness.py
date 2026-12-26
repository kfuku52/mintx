"""Offline checks. No scheduler, archive host or lineage download required."""
import csv
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import phase1_completeness as p
import phase1_longest as longest
import phase1_panel as panel


class Completeness(unittest.TestCase):
    def test_matched_species_and_trial_selection(self):
        def cells(run, value):
            metrics = dict.fromkeys((*p.MEANS, *p.TOTALS), value)
            return [dict(metrics, run=run, tool=t, status="ok", trial=1 if run == p.RICE else 3)
                    for t in p.TOOLS]
        rows = cells(p.RICE, 10) + cells(p.CILIATE, 30) + cells("SRR31059543", 99)
        rows[-1]["status"] = "timeout"
        runs, aggregates = p.matched(rows)
        self.assertEqual(runs, [p.RICE, p.CILIATE])
        for row in aggregates.values():
            for key in ("matches", "records", "partial"):
                self.assertEqual(row[key], 40)
                self.assertIsInstance(row[key], int)
            for key in ("f1", "f1_95", "chimera_pct", "proper_pct", "seconds",
                        "sampled_group_rss_bytes", "C_pct"):
                self.assertEqual(row[key], 20)
        self.assertEqual(p.matched(rows[:-1]), (runs, aggregates))
        with self.assertRaises(ValueError):
            p.matched(rows + rows[:1])
        for index, trial in [(0, 3), (0, 0), (4, 1)]:
            changed = rows.copy()
            changed[index] = dict(rows[index], trial=trial)
            with self.assertRaises(ValueError):
                p.matched(changed)
        with self.assertRaises(ValueError):
            p.selected("SRR32251897", "mintx-v3")  # outside the eukaryotic panel

    def test_independent_recount_rejects_stale_summary_and_wrong_inventory(self):
        ids = set(map(str, range(p.N)))
        hits = {"S": "tx1", "D": "tx2;tx3", "F": "tx4", "M": ""}
        markers = [dict(marker_id=str(i), full_status=s, estimator=p.ESTIMATOR, full_hit_ids=hits[s])
                   for i, s in enumerate("SDF" + "M"*(p.N-3))]
        summary = dict(set="full", mintx_version=p.VERSION, source_sha256=p.LINEAGE_SHA,
                       estimator=p.ESTIMATOR, lineage=p.LINEAGE, creation_date=p.DATE,
                       genetic_code="6", n="125", transcripts="483")
        for k, n in zip("CSDFM", (2, 1, 1, 1, 122)):
            summary[k], summary[k+"_pct"] = str(n), f"{n*100/125:.4f}"
        actual = p.recount(summary, markers, ids, 6, 483)
        self.assertEqual((actual["C"], actual["D_pct"], actual["M"]), (2, "0.8000", 122))
        for changes in [dict(C=1), dict(F_pct="1.0000"), dict(genetic_code=1),
                        dict(set="representatives"), dict(transcripts=482), dict(source_sha256="")]:
            with self.assertRaises(ValueError):
                p.recount(dict(summary, **changes), markers, ids, 6, 483)
        for bad in [markers[:-1], markers[:-1]+markers[-2:-1],
                    markers[:1]+[dict(markers[1], full_hit_ids="tx2;tx2")]+markers[2:],
                    [dict(markers[0], full_hit_ids="tx1;tx2")]+markers[1:],
                    [dict(markers[0], full_status="C")]+markers[1:]]:
            with self.assertRaises(ValueError):
                p.recount(summary, bad, ids, 6, 483)

    def test_selected_report_keeps_both_f1_scores_and_rejects_substitution(self):
        target = str(p.plan.TARGET)
        tool = "mintx-v3"
        header = dict(cpu=p.campaign.CPU, assembly_sha256="c"*64)
        qc = ("fingerprint", 30)
        metrics = dict(status="ok", tool=tool, tool_sha256=p.campaign.BINARY,
                       version="mintx 0.3.11", runner_sha256=p.FROZEN["hashes"][p.plan.RUNNER],
                       left_sha256="a", right_sha256="b", assembly_sha256="c"*64, returncode=0,
                       seconds=2, cpu_seconds=3, peak_rss_bytes=400, sampled_group_rss_bytes=500,
                       peak_work_bytes=600)
        quality = dict(records=20, eligible_targets=30, partial=4,
                       bi90=dict(one_to_one=12, f1_percent=48), bi95=dict(one_to_one=9, f1_percent=36),
                       chimera_candidate_sequences=1, chimera_candidate_rate=.05,
                       properly_paired=9_000_000, properly_paired_fraction=.9)
        report = dict(trial=1, warmup=False, status="ok", metrics=metrics, quality=quality,
                      qc=dict(samples={target: dict(sha256=["a", "b"])}))
        with patch.object(p, "inputs", return_value=qc):
            row = p.original(p.RICE, tool, report, header, qc)
            self.assertEqual((row["matches"], float(row["f1"]), float(row["f1_95"]), float(row["proper_pct"])),
                             (12, 48, 36, 90))
            self.assertEqual((row["peak_rss_bytes"], row["sampled_group_rss_bytes"]), (400, 500))
            subset = p.quality_fields(quality, 30, remapped=False)
            self.assertNotIn("properly_paired", subset)
            self.assertNotIn("proper_pct", subset)
            self.assertEqual(subset, {k: row[k] for k in subset})
            with self.assertRaises(ValueError):
                p.quality_fields(dict(quality, properly_paired=0), 30)
            for changes in [dict(trial=3), dict(warmup=True), dict(metrics=dict(metrics, left_sha256="x")),
                            dict(quality=dict(quality, eligible_targets=31)),
                            dict(quality=dict(quality, bi90=dict(one_to_one=12, f1_percent=50))),
                            dict(quality=dict(quality, bi95=dict(one_to_one=9, f1_percent=48)))]:
                with self.assertRaises(ValueError):
                    p.original(p.RICE, tool, dict(report, **changes), header, qc)
            failed = dict(report, status="timeout", metrics=dict(metrics, status="timeout"))
            result = p.original(p.RICE, tool, failed, header, qc)
            self.assertEqual(result["status"], "timeout")
            self.assertNotIn("f1", result)
            self.assertNotIn("f1_95", result)

    def test_published_tables_round_trip_all_eight_eukaryotes(self):
        path = p.EVIDENCE / "phase1_completeness.tsv"
        info = json.loads(path.with_suffix(".json").read_bytes())
        self.assertEqual(p.sha(path), info["tsv_sha256"])
        lines = path.read_text().splitlines()
        self.assertTrue(all(line == line.rstrip() for line in lines))
        reader = csv.DictReader(lines, delimiter="\t")
        self.assertEqual(reader.fieldnames, p.FIELDS)
        rows = list(reader)
        runs, aggregates = p.matched(rows)
        self.assertEqual(runs, info["matched_runs"])
        self.assertEqual(info["status_counts"], dict(ok=32))
        self.assertEqual(info["marker_calls"], sum(int(r["n"]) for r in rows if r["status"] == "ok"))
        self.assertEqual(tuple(aggregates), p.TOOLS)
        self.assertEqual(aggregates["mintx-v3"]["matches"], 15106+2069+sum(int(rows[i]["matches"]) for i in (20, 24, 28)))
        self.assertEqual(tuple(runs), panel.RUNS)
        self.assertEqual([(x["run"], x["tool"]) for x in rows],
                         [(run, tool) for run in panel.RUNS for tool in p.TOOLS])
        self.assertTrue(all(row["status"] == "ok" for row in rows))
        body = (p.plan.ROOT / p.FILES[2]).read_text().split("<!-- results -->")[1].strip()
        with (p.EVIDENCE/"phase1_longest.tsv").open() as f:
            selected = list(csv.DictReader(f, delimiter="\t"))
        body, bacteria = body.split("\n\n## 細菌の集計")
        self.assertNotIn("F1", bacteria)
        self.assertEqual(body, longest.tables(rows, selected, expected=panel.RUNS, asof=panel.ASOF))
        tables = [block.splitlines() for block in body.split("\n\n") if block.startswith("|")]
        self.assertEqual([len(t)-2 for t in tables], [4, 3, 32, 24])
        self.assertNotIn("集計外", body)
        for i, (table, width) in enumerate(zip(tables, (15, 14, 17, 16), strict=True)):
            self.assertIn("|F1 90 %|F1 95 %|", table[0])
            self.assertTrue(all(line.count("|") == width+1 for line in table))
            self.assertEqual("|適正対 %|秒|群 RSS GiB|" in table[0], i % 2 == 0)
            self.assertEqual("|削減数|削減率 %|" in table[0], i % 2 == 1)
            self.assertEqual(sum("SRR10584696†" in line for line in table), (0, 0, 4, 3)[i])
            for line in table[2:]:
                self.assertEqual("最長" in line or "代表" in line, i % 2 == 1)
        mintx = [r for r in rows if r["run"] in runs and r["tool"] == "mintx-v3"]
        summary = tables[0][2].split("|")
        self.assertEqual(summary[4:7], [str(sum(int(r[k]) for r in mintx))
                                      for k in ("matches", "records", "partial")])
        group = sum(int(r["sampled_group_rss_bytes"]) for r in mintx)
        self.assertEqual(summary[10], f"{group/len(mintx)/2**30:.2f}")
        for line, row in zip(tables[2][2:], rows, strict=True):
            self.assertEqual(line.split("|")[12], f"{int(row['sampled_group_rss_bytes'])/2**30:.2f}")
        for line, row in zip(tables[3][2:], selected, strict=True):
            parent, = [x for x in rows if x["run"] == row["run"] and
                       longest.DERIVED.get(x["tool"]) == row["tool"]]
            n = int(parent["records"])
            removed = n-int(row["records"])
            self.assertEqual(line.split("|")[8:10], [str(removed), f"{100*removed/n:.2f}"])

    def test_transfer_checks_exact_bytes_even_on_cache_hit(self):
        unit = p.selected(p.RICE, "mintx-v3")
        record = dict(meta=dict(identity=dict(run=p.campaign.RUN, lock=p.campaign.PACKAGE,
                                              job="1", unit=unit), sha256="a"*64, size=1))
        raw, fasta = b'{"status":"ok"}', b">a\nACGT\n"
        header = dict(size=len(raw), report_sha256=p.digest(raw), assembly_sha256=p.digest(fasta))

        def receive(payload):
            def send(host, action, call, helpers, output):
                output.write(json.dumps(header).encode()+b"\n"+payload)
            with patch.object(p, "remote", send):
                return p.fetch(Path(tmp), unit, record)

        with tempfile.TemporaryDirectory() as tmp:
            _, _, fa = receive(raw+fasta)
            self.assertEqual(fa.read_bytes(), fasta)
            self.assertEqual(receive(raw)[2], fa)
            with self.assertRaisesRegex(ValueError, "report"):
                receive(raw.replace(b"ok", b"no"))
            fa.write_bytes(b"stale")
            with self.assertRaisesRegex(ValueError, "assembly"):
                receive(raw+fasta[:-1])

    def test_full_scoring_cache_is_bound_to_code_binary_and_outputs(self):
        def execute(cmd, check):
            self.assertTrue(check)
            self.assertEqual(cmd[1:4], ["completeness", "-i", fasta])
            self.assertFalse(any(str(a).startswith("--representative") for a in cmd))
            Path(cmd[cmd.index("-o")+1]).write_text("set\nfull\n")
            Path(cmd[cmd.index("--marker-out")+1]).write_text("full_status\nM\n")

        with tempfile.TemporaryDirectory() as tmp, patch.object(p, "recount", return_value={}), \
                patch.object(p.subprocess, "run", side_effect=execute) as run:
            work = Path(tmp)
            fasta = work/"input.fa"
            fasta.write_bytes(b">a\nAAA\n")
            row = dict(run=p.CILIATE, assembly_sha256=p.sha(fasta), records=1)
            for i, binary in enumerate(["bin1", "bin1", "bin2", "bin2", "bin2", "bin2"]):
                if i == 3:
                    fasta.with_suffix(".markers").write_text("truncated")
                if i == 4:
                    row["run"] = p.RICE
                if i == 5:
                    row["run"] = "SRR24874357"
                p.score(work, binary, work/"lineage", set(), fasta, row)
            fasta.write_bytes(b">a\nTTT\n")
            with self.assertRaisesRegex(ValueError, "changed FASTA"):
                p.score(work, "bin2", work/"lineage", set(), fasta, row)
            self.assertEqual([cmd[cmd.index("--genetic-code")+1]
                              for call in run.call_args_list for cmd in call.args], ["6", "6", "6", "1", "11"])

    def test_receipt_member_and_cleanup(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp).resolve()
            unit = p.selected(p.RICE, "translig")
            who = dict(run=p.campaign.RUN, lock=p.campaign.PACKAGE, job="123", unit=unit)
            folder = root/"result"
            (folder/"assemblies").mkdir(parents=True)
            fa = folder/"assemblies/translig.fa"
            fa.write_bytes(b">a\nAAA\n")
            p.store.put(folder/"report.json", dict(status="ok", metrics=dict(
                tool="translig", assembly_sha256=p.sha(fa))))
            p.store.put(folder/"environment.json", dict(queue="mjobs.q", slots=4, cpu="test"))
            path = root/(unit+"."+"a"*32+".zip")
            record = dict(meta=p.store.pack(folder, path, who), file=path.name)
            for suffix in (".verified", ".ack", ".accepted", ".ready"):
                p.store.put(root/(unit+suffix), record)
            p.store.put(root/"owner", dict(lock=who["lock"], mount="test"))
            args = (root, who["run"], who["lock"], unit)
            self.assertEqual(p.confirmed(*args), record)
            (root/(unit+".zip")).touch()
            with self.assertRaisesRegex(ValueError, "cleanup"):
                p.confirmed(*args)
            with patch.object(p, "ARCHIVE", root), patch.object(p, "mount", return_value="test"), \
                    patch.object(p.sys, "stdout", io.TextIOWrapper(io.BytesIO())) as output:
                p.archive(root, record, None)
                self.assertTrue(output.buffer.getvalue().endswith(fa.read_bytes()))
                with self.assertRaisesRegex(ValueError, "receipt"):
                    p.archive(root, dict(record, file="different.zip"), None)
                path.write_bytes(b"corrupt")
                with self.assertRaisesRegex(ValueError, "archive hash"):
                    p.archive(root, record, None)


if __name__ == "__main__":
    unittest.main()
