"""Read-only Phase 1 handoffs, local full-FASTA marker scoring. Run with -BS."""
import argparse
from collections import Counter
import csv
import datetime
import hashlib
import inspect
import json
import math
from pathlib import Path
import re
import shutil
from statistics import fmean
import subprocess
import sys
import tarfile
import tempfile
from typing import NamedTuple
import zipfile

import phase1_plan as plan
import phase1_single_hgc as campaign
import phase1_store as store
from phase1_plan import digest, require
from phase1_store import ARCHIVE, check, confirmed, directory, load, mount, regular, sha, verify_zip

EVIDENCE = plan.LOCK.parent
CHECKPOINT = json.loads((EVIDENCE / "phase1_single.json").read_bytes())
FROZEN = json.loads(plan.LOCK.read_bytes())
PANEL = {r["run"]: r for r in FROZEN["samples"] if r["group"] == "eukaryote"}
BACTERIA = {r["run"]: r for r in FROZEN["samples"][:12] if r["group"] == "bacterium"}
SAMPLES = PANEL | BACTERIA
TOOLS = ("mintx-v3", "translig", "rnaspades", "rnabloom")
REP = "mintx-representative"
RICE = "SRR12023559"
CILIATE = "SRR26924267"
VERSION = "0.5.1"
SOURCE = "09d147d372fcc24b23e1e9e4e4130adb69a0fe8eb1ab082098d231a300cf3e75"
LOCK_SHA = "dd5fb7fe02c9908d6addf1b25e0c1fd50e6f4ff3e72dcdd7aba01710b7773151"
ESTIMATOR = "mintx-completeness-v2-estimate"
LINEAGE = "eukaryota_odb12.2"
DATE = "2026-05-13"
LINEAGE_URL = f"https://busco-data.s3.amazonaws.com/lineages/{LINEAGE}.{DATE}.tar.gz"
LINEAGE_SHA = "6267f7b111fe7826e0d9f2a3dcd2e01d5b3bb0c6e54476e3d1b08dcba96424ce"
N = 125


class Lineage(NamedTuple):
    name: str
    date: str
    sha256: str
    n: int


EUK_DB = Lineage(LINEAGE, DATE, LINEAGE_SHA, N)
BACTERIAL_DB = Lineage("bacteria_odb12", "2026-05-22",
                       "8e727319e5692650c9998416458bd2b69f432b8658f9eb4e5a1aef623b7150a6", 116)
SSH = ["ssh", "-T", "-oBatchMode=yes", "-oStrictHostKeyChecking=yes", "-oUpdateHostKeys=no",
       "-oClearAllForwardings=yes", "-oForwardAgent=no", "-oForwardX11=no", "-oControlMaster=no",
       "-oControlPath=none", "-oConnectTimeout=15", "-oServerAliveInterval=30"]


def selected(run, tool):
    require(run in PANEL and tool in TOOLS, "outside the eukaryote panel")
    return f"{run}-{tool}.{1 if run == RICE else 3}"


def unit_for(run, tool):
    if run in BACTERIA:
        require(tool in TOOLS, "unknown tool")
        return f"{run}-{tool}.3"
    return selected(run, tool)


# Only these read-only helpers are sent to python3 -BS on the two endpoints.
def metadata(root, pin):
    directory(root)
    regular(root/"owner")
    check(sha(root/"owner") == pin["owner"], "campaign owner")
    owner = load(root/"owner")
    batches = owner["batches"]
    check(owner["lock"] == pin["lock"] and batches == pin["batches"], "frozen package")
    fence = directory(root/pin["first"])/"single-v1.json"
    regular(fence)
    check(sha(fence) == pin["contract"], "cutover contract")
    receipts, history, jobs = {}, [], {}
    for i, batch in enumerate(batches[:pin["stop"]]):
        stage = root/batch
        tag = "" if i < 22 else ".3"
        unit = batch if i < 18 else batch + (".1" if i < 22 else ".3")
        if not stage.exists():
            break
        directory(stage)
        jid = stage/("id"+tag)
        if not jid.exists():
            break
        regular(jid)
        job = jid.read_text().strip()
        check(job.isdigit() and job not in jobs.values() and
              job == pin["jobs"].get(batch, job), "scheduler ID")
        jobs[batch] = job
        end = stage/("exit"+tag)
        if not end.exists():
            break
        regular(end)
        check(end.read_text().strip() == "0", "nonzero job exit")
        if not (stage/(unit+".ack")).exists():
            break
        if i >= 22:
            check(not any(stage.glob(batch+".[012].*")), "unexpected earlier trial")
        # The first 35 receipts include the original control units and rice repeats.
        for name in ([batch+"."+str(j) for j in range(4)] if 18 <= i < 22 else [unit]):
            record = confirmed(stage, pin["run"], pin["lock"], name)
            check(record["meta"]["identity"]["job"] == job, "receipt job")
            history.append(record)
            if name == unit:
                receipts[name] = record
    check(not any((root/b).exists() for b in batches[len(receipts)+1:pin["stop"]]),
          "missing earlier handoff")
    check(load(fence) == dict(campaign=pin["run"], owner_sha256=pin["owner"],
                              prefix={b: jobs[b] for b in batches[:22]}, first=pin["first"],
                              select=1, begin=3, warmups=0, measurements=1), "trial selection")
    check(len(history) >= 35 and hashlib.sha256(json.dumps(history[:35], sort_keys=True)
          .encode()).hexdigest() == pin["prefix"], "checkpoint receipt history")
    return dict(jobs=jobs, receipts=receipts)


def archive(root, record, cached, replay=False):
    import time
    mounted = mount()
    directory(root)
    meta = record["meta"]
    who = meta["identity"]
    unit = who["unit"]
    check(root.stat().st_dev == ARCHIVE.stat().st_dev and
          load(root/"owner") == dict(lock=who["lock"], mount=mounted), "QNAP owner/mount")
    check(load(root/(unit+".verified")) == record and
          re.fullmatch(re.escape(unit)+r"\.[0-9a-f]{32}\.zip", record["file"]), "QNAP receipt")
    path = root/record["file"]
    stamp = regular(path)
    report = verify_zip(path, meta)
    with zipfile.ZipFile(path) as z:
        files = json.loads(z.read("manifest.json"))["files"]
        env = json.loads(z.read("environment.json"))
        raw = z.read("report.json")
        header = dict(report_sha256=files["report.json"], size=len(raw), mount=mounted,
                      slots=env["slots"], queue=env["queue"])
        member = None
        if not unit.startswith("qc-"):
            header["cpu"] = hashlib.sha256(env["cpu"].encode()).hexdigest()
            if report["status"] == "ok":
                member = "assemblies/" + unit.split("-", 1)[1].split(".")[0] + ".fa"
                header["assembly_sha256"] = files[member]
                check(files[member] == report["metrics"]["assembly_sha256"], "assembly member")
        if replay:
            extra = "metadata/assembler_commands.json" if member else "eligible.json"
            header["extra_sha256"] = files[extra]
        print(json.dumps(header), flush=True)
        payload = ["report.json"]
        if replay:
            payload.append(extra)
        elif member and files[member] != cached:
            payload.append(member)
        for name in payload:
            with z.open(name) as stream:
                while block := stream.read(256*1024):
                    time.sleep(len(block)/(19*2**20))
                    sys.stdout.buffer.write(block)
    check(regular(path) == stamp and mount() == mounted, "archive changed")


def remote(host, action, call, helpers, output=subprocess.PIPE):
    code = ("import hashlib,json,os,re,shutil,stat,sys,zipfile,subprocess as sp\n"
            "from pathlib import Path\nCHUNK=1048576\n")
    if action is archive:
        code += f"ARCHIVE=Path({str(ARCHIVE)!r})\n"
    for fn in [store.check, store.regular, store.directory, store.load, store.digest,
               store.sha, *helpers, action]:
        code += inspect.getsource(fn) + "\n"
    return subprocess.run([*SSH, host, "python3 -BS -"], input=(code+call+"\n").encode(),
                          stdout=output, check=True, timeout=360).stdout


def snapshot(limit=None):
    batches = list(plan.jobs(FROZEN))
    stop = 18 + len(PANEL)*len(TOOLS)
    require(sha(plan.LOCK) == LOCK_SHA and CHECKPOINT["campaign"] == campaign.RUN
            and CHECKPOINT["package_sha256"] == campaign.PACKAGE
            and CHECKPOINT["contract_sha256"] == campaign.CONTRACT and
            set(batches[18:stop]) == {r+"-"+t for r in PANEL for t in TOOLS}, "campaign mismatch")
    pin = dict(run=campaign.RUN, owner=campaign.OWNER, lock=campaign.PACKAGE, first=campaign.FIRST,
               contract=campaign.CONTRACT, batches=batches, stop=limit or stop, jobs=CHECKPOINT["jobs"],
               prefix=CHECKPOINT["verified_cutoff"]["through_first_single_sha256"])
    call = f"print(json.dumps(metadata((Path.home()/'benchmark_work').resolve()/{campaign.RUN!r}, {pin!r})))"
    return json.loads(remote("benchmark-compute", metadata, call, [store.validate, store.confirmed]))


def fetch(work, unit, record):
    meta = record["meta"]
    store.validate(meta, campaign.RUN, campaign.PACKAGE, unit)
    fasta = work/(unit+".fa")
    cached = sha(fasta) if fasta.is_file() else None
    call = f"archive(ARCHIVE/{campaign.RUN!r}, {record!r}, {cached!r})"
    with tempfile.TemporaryFile(dir=work) as stream:
        remote("benchmark-storage", archive, call, [store.mount, store.verify_zip], stream)
        stream.seek(0)
        header = json.loads(stream.readline())
        raw = stream.read(header["size"])
        require(digest(raw) == header["report_sha256"], "report SHA-256")
        if "assembly_sha256" in header and header["assembly_sha256"] != cached:
            with fasta.open("wb") as dest:
                shutil.copyfileobj(stream, dest)
            require(sha(fasta) == header["assembly_sha256"], "local assembly SHA-256")
        require(not stream.read(1), "unexpected payload")
    return json.loads(raw), header, fasta


def inputs(run, report, header):
    row, qc, expr = SAMPLES[run], report["qc"], report["expression"]
    require(header["slots"] == FROZEN["slots"] and header["queue"] == FROZEN["queue"]
            and all(report[k] == row[k] for k in ("run", "group", "accession", "index_sha256",
                                                   "reference_comparison"))
            and report["image"] == FROZEN["image_sha256"]
            and report["versions"]["mintx-v3"] == [campaign.BINARY, "mintx 0.3.11"], "input identity")
    require(qc["status"] == "ok" and qc["run"] == run and qc["raw"] == row["raw"]
            and qc["seed"] == plan.SEED and qc["shortfall"] == 0
            and qc["passing"] == qc["total"] == row["prior_qc"]["pairs"] >= plan.TARGET
            and qc["samples"][str(plan.SMALL)] == row["prior_qc"]["samples"][str(plan.SMALL)]
            and expr["eligible"] > 0, "ineligible QC")
    return digest(plan.encode([qc, report["versions"], expr["eligible_sha256"]])), expr["eligible"]


def verified_trial(run, tool, report, header, qc):
    trial = int(unit_for(run, tool)[-1])
    m, status = report["metrics"], report["status"]
    expected = FROZEN["external"].get(tool, dict(sha256=campaign.BINARY, version="mintx 0.3.11"))
    require(inputs(run, report, header) == qc and header["cpu"] == campaign.CPU
            and report["trial"] == trial and report["warmup"] is False
            and status == m["status"] and status in ("ok", "timeout", "failed")
            and m["tool"] == tool and m["tool_sha256"] == expected["sha256"]
            and m["version"] == expected["version"]
            and m["runner_sha256"] == FROZEN["hashes"][plan.RUNNER]
            and [m[k+"_sha256"] for k in ("left", "right")] ==
            report["qc"]["samples"][str(plan.TARGET)]["sha256"], "wrong trial, tool or inputs")
    result = {k: m[k] for k in ("seconds", "cpu_seconds", "peak_rss_bytes",
                                 "sampled_group_rss_bytes", "peak_work_bytes")}
    if status != "ok":
        return dict(result, status=status)
    require(m["assembly_sha256"] == header["assembly_sha256"] and int(m["returncode"]) == 0,
            "assembly identity or return code")
    return dict(result, status=status, assembly_sha256=m["assembly_sha256"])


def original(run, tool, report, header, qc):
    require(run in PANEL, "eukaryotic quality only")
    result = verified_trial(run, tool, report, header, qc)
    if result["status"] == "ok":
        result.update(quality_fields(report["quality"], qc[1]))
    return result


def paired_fields(q):
    proper = q["properly_paired"]
    require(0 <= proper <= 2*plan.TARGET and
            math.isclose(proper/(2*plan.TARGET), q["properly_paired_fraction"]), "proper pairs")
    return dict(properly_paired=proper, proper_pct=f"{100*q['properly_paired_fraction']:.5f}")


def quality_fields(q, eligible, *, remapped=True):
    records, targets = q["records"], q["eligible_targets"]
    require(records > 0 and targets == eligible, "report denominators")
    for cutoff in ("bi90", "bi95"):
        metric = q[cutoff]
        count = metric["one_to_one"]
        require(0 <= count <= min(records, targets) and
                math.isclose(metric["f1_percent"], 200*count/(records+targets)), cutoff + " scores")
    matches = q["bi90"]["one_to_one"]
    chimera = int(q["chimera_candidate_sequences"])
    require(0 <= q["partial"] <= records - matches and 0 <= chimera <= records
            and math.isclose(chimera/records, float(q["chimera_candidate_rate"]), abs_tol=1e-8),
            "report scores")
    result = dict(records=records, targets=targets, matches=matches, f1=f"{q['bi90']['f1_percent']:.8f}",
                  f1_95=f"{q['bi95']['f1_percent']:.8f}", partial=q["partial"],
                  chimera_candidates=chimera, chimera_pct=f"{100*chimera/records:.6f}")
    if remapped:
        result.update(paired_fields(q))
    return result


def recount(summary, markers, ids, code, records, *, calls=None):
    db = BACTERIAL_DB if code == 11 else EUK_DB
    require(summary["set"] == "full" and summary["mintx_version"] == VERSION
            and summary["estimator"] == ESTIMATOR and summary["lineage"] == db.name
            and summary["source_sha256"] == db.sha256 and summary["creation_date"] == db.date
            and int(summary["genetic_code"]) == code and int(summary["transcripts"]) == records
            and int(summary["n"]) == len(ids) == db.n, "wrong scorer, panel or transcript count")
    seen, counts = set(), Counter()
    for row in markers:
        key, status = row["marker_id"], row["full_status"]
        require(key in ids and key not in seen and status in {"S", "D", "F", "M"}
                and row["estimator"] == ESTIMATOR and "representatives_status" not in row,
                "invalid or repeated marker")
        hits = row["full_hit_ids"].split(";") if row["full_hit_ids"] else []
        require(len(set(hits)) == len(hits) and all(hits) and
                {"S": len(hits) == 1, "D": len(hits) > 1, "F": bool(hits), "M": not hits}[status],
                "marker status and hit IDs disagree")
        seen.add(key)
        counts[status] += 1
        if calls is not None:
            calls[key] = status
    require(seen == ids, "missing marker")
    counts["C"] = counts["S"] + counts["D"]
    result = dict(estimator=ESTIMATOR, lineage=db.name, lineage_sha256=db.sha256,
                  genetic_code=code, n=db.n)
    for k in "CSDFM":
        pct = f"{100*counts[k]/db.n:.4f}"
        require(int(summary[k]) == counts[k] and summary[k+"_pct"] == pct, "marker totals differ")
        result[k], result[k+"_pct"] = counts[k], pct
    return result


def native_command(work, lineage, fasta, code, summary, markers):
    return [work/"target/release/mintx", "completeness", "-i", fasta,
            "--lineage", lineage, "--db-dir", work/"db", "--no-auto-download-db",
            "--genetic-code", str(code), "-t", "4", "-o", summary, "--marker-out", markers]


def score(work, binary_hash, lineage, ids, fasta, row):
    run = row["run"]
    require(run in SAMPLES and sha(fasta) == row["assembly_sha256"], "unknown run or changed FASTA")
    db = BACTERIAL_DB if run in BACTERIA else EUK_DB
    code = 11 if run in BACTERIA else 6 if run == CILIATE else 1
    summary, markers, cache = [fasta.with_suffix(ext) for ext in (".summary", ".markers", ".key")]
    key = [row["assembly_sha256"], binary_hash, db.sha256, code]
    if not (cache.exists() and summary.exists() and markers.exists()
            and cache.read_bytes() == json.dumps(key + [sha(summary), sha(markers)]).encode()):
        subprocess.run(native_command(work, lineage, fasta, code, summary, markers), check=True)
    require(sha(fasta) == key[0], "changed local FASTA")
    calls = {}
    with summary.open() as f, markers.open() as g:
        full, = csv.DictReader(f, delimiter="\t")
        row.update(recount(full, csv.DictReader(g, delimiter="\t"), ids, code, int(row["records"]), calls=calls))
    hashes = [sha(summary), sha(markers)]
    cache.write_text(json.dumps(key + hashes))
    row.update(summary_sha256=hashes[0], marker_sha256=hashes[1])
    return calls


def scorer(work, db=EUK_DB):
    binary = work/"target/release/mintx"
    lineage = work/f"{db.name}.{db.date}.tar.gz"
    require(plan.source_hash(plan.source_files()) == SOURCE and
            subprocess.check_output([binary, "--version"], text=True).strip() == "mintx "+VERSION
            and sha(lineage) == db.sha256, "wrong source, version or lineage")
    binary_hash = sha(binary)
    with tarfile.open(lineage) as tar:
        ids = [Path(m.name).stem for m in tar if m.name.endswith(".hmm")]
    require(len(ids) == len(set(ids)) == db.n, "wrong marker inventory")
    return binary_hash, lineage, set(ids)


def collect(work):
    binary = work/"target/release/mintx"
    binary_hash, lineage, ids = scorer(work)
    state = snapshot()
    asof = datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=9))).isoformat(timespec="seconds")
    receipts = state["receipts"]
    rows, qcs, mounts = [], {}, set()
    for run in PANEL:
        if not any(run+"-"+t in state["jobs"] for t in TOOLS):
            continue
        unit = "qc-"+run
        report, header, _ = fetch(work, unit, receipts[unit])
        require(report["status"] == "ok", "QC failed")
        mounts.add(header["mount"])
        qc = inputs(run, report, header)
        qcs[run] = qc[0]
        for tool in TOOLS:
            unit = selected(run, tool)
            job = state["jobs"].get(run+"-"+tool, "")
            row = dict(run=run, tool=tool, trial=int(unit[-1]), job=job,
                       reference_comparison=PANEL[run]["reference_comparison"],
                       status="pending" if job else "not_submitted")
            rows.append(row)
            if unit not in receipts:
                continue
            print(unit, job, flush=True)
            record = receipts[unit]
            report, header, fasta = fetch(work, unit, record)
            mounts.add(header["mount"])
            require(len(mounts) == 1, "mount changed")
            row.update(zip_sha256=record["meta"]["sha256"], report_sha256=header["report_sha256"],
                       receipt_sha256=campaign.digest(record))
            row.update(original(run, tool, report, header, qc))
            if row["status"] == "ok":
                score(work, binary_hash, lineage, ids, fasta, row)
    require(sha(binary) == binary_hash and sha(lineage) == LINEAGE_SHA, "scoring inputs changed")
    return rows, dict(asof=asof, binary_sha256=binary_hash, mount_sha256=mounts.pop(), qc=qcs)


FIELDS = """run tool trial assembly_sha256 estimator lineage lineage_sha256 genetic_code n
C S D F M C_pct S_pct D_pct F_pct M_pct records targets matches f1 f1_95 partial chimera_candidates
chimera_pct seconds peak_rss_bytes properly_paired proper_pct reference_comparison job cpu_seconds
sampled_group_rss_bytes peak_work_bytes zip_sha256 report_sha256 receipt_sha256 summary_sha256
marker_sha256 status""".split()
FILES = ["bench/phase1_completeness.py", "bench/test_phase1_completeness.py",
         "docs/phase1_completeness.md", "docs/evidence/phase1_completeness.tsv",
         "docs/evidence/phase1_completeness.json"]
LABELS = dict(zip(TOOLS, ("Mintx", "TransLiG", "rnaSPAdes", "RNA-Bloom")))
LABELS[REP] = "Mintx 代表"
TOTALS = ("matches", "records", "partial")
MEANS = "f1 f1_95 chimera_pct proper_pct seconds sampled_group_rss_bytes C_pct S_pct D_pct F_pct M_pct".split()


def aggregate(group, means):
    totals = {k: sum(int(row[k]) for row in group) for k in TOTALS}
    return totals | {k: fmean(float(row[k]) for row in group) for k in means}


def matched(rows):
    cells = {}
    for r in rows:
        run, tool = r["run"], r["tool"]
        parent = "mintx-v3" if tool == REP else tool
        require((run, tool) not in cells and selected(run, parent) == f"{run}-{parent}.{r['trial']}",
                "duplicate or unselected cell")
        cells[run, tool] = r
    paired = {run for run, tool in cells if tool == REP}
    if paired:
        require(paired == {run for (run, tool), r in cells.items()
                           if tool == "mintx-v3" and r["status"] == "ok"} and
                all(cells[run, REP]["status"] == "ok" for run in paired), "incomplete pairing")
    runs = [run for run in PANEL if all(cells.get((run, t), {}).get("status") == "ok" for t in TOOLS)]
    aggregates = {}
    if runs:
        for tool in ((TOOLS[0], REP, *TOOLS[1:]) if paired else TOOLS):
            group = [cells[run, tool] for run in runs]
            means = [k for k in MEANS if tool != REP or k not in ("seconds", "sampled_group_rss_bytes")]
            aggregates[tool] = aggregate(group, means)
    return runs, aggregates


def comparison_values(row):
    return [f"{float(row['f1']):.2f}", f"{float(row['f1_95']):.2f}",
            *(str(row[k]) for k in TOTALS),
            f"{float(row['chimera_pct']):.2f}", f"{float(row['proper_pct']):.2f}",
            f"{float(row['seconds']):.2f}" if row.get("seconds") else "—",
            f"{float(row['sampled_group_rss_bytes'])/2**30:.2f}" if row.get("sampled_group_rss_bytes") else "—"]


def tables(rows, asof, runs, aggregates):
    good = [r for r in rows if r["status"] == "ok"]
    pairs = sum(r["tool"] == REP for r in good)
    extra = f"と Mintx 代表 {pairs} 件" if pairs else ""
    lines = [f"**{asof[:10]} {asof[11:19]} JST**　全出力 {len(good)-pairs} 件{extra}を掲載した。"
             f"集計対象は 4 法が揃った {len(runs)} 種に限った。",
             "", "## 4 法が揃った種の集計", ""]
    if aggregates:
        def span(k):
            values = [aggregates[t][k+"_pct"] for t in TOOLS]
            return f"{min(values):.2f}〜{max(values):.2f}%"

        lines.extend([f"一致・出力・部分は {len(runs)} 種の合計。割合・秒・RSS は種ごとの値の単純平均。"
                      f"4 法の全出力で、完全長相当の検出率 C は {span('C')}、"
                      f"単一の転写産物だけで完全長相当のヒットがあった割合 S は {span('S')} だった。", ""])
        if pairs:
            full, rep = aggregates["mintx-v3"], aggregates[REP]
            lines.extend([f"Mintx で代表を選ぶと、出力数は {full['records']:,} から {rep['records']:,}、"
                          f"一致数は {full['matches']:,} から {rep['matches']:,} に減った。"
                          f"出力数が F1 の分母にも入るため、一致数が減っても平均 F1 90 は"
                          f" {full['f1']:.2f}% から {rep['f1']:.2f}% に上がった。", ""])
    metrics = "手法|F1 90 %|F1 95 %|一致|出力|部分|キメラ候補 %|適正対 %|秒|群 RSS GiB|"
    numeric = "---:|" * (len(TOTALS) + len(MEANS))
    lines.extend(["|" + metrics + "C %|S %|D %|F %|M %|", "|---|" + numeric])
    for tool, m in aggregates.items():
        values = comparison_values(m) + [f"{m[k+'_pct']:.2f}" for k in "CSDFM"]
        lines.append("|" + "|".join([LABELS[tool]] + values) + "|")
    lines.extend(["", "## 公開 RNA-seq ごとの比較", "",
                  "C〜M はマーカー数（全 125 個に対する %）。† は参照配列との比較が探索的な種。", "",
                  "|Run|" + metrics + "C|S|D|F|M|",
                  "|---|---|" + numeric])
    for r in good:
        run = r["run"] + ("†" if r["reference_comparison"] == "exploratory" else "")
        values = [run, LABELS[r["tool"]]] + comparison_values(r)
        values += [f"{r[k]} ({float(r[k+'_pct']):.1f})" for k in "CSDFM"]
        lines.append("|" + "|".join(map(str, values)) + "|")
    for run in dict.fromkeys(r["run"] for r in rows if r["run"] not in runs):
        missing = [f"{LABELS[r['tool']]} ({r['status']})" for r in rows
                   if r["run"] == run and r["status"] != "ok"]
        lines.extend(["", f"{run} は集計から除外。未採点は " + "、".join(missing) + "。"])
    return "\n".join(lines)


def write_results(work, rows, info, supplement=None):
    runs, aggregates = matched(rows)
    table, evidence, doc = [work/Path(FILES[i]).name for i in (3, 4, 2)]
    with table.open("w", newline="") as f:
        writer = csv.DictWriter(f, FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    before, _, after = (plan.ROOT/FILES[2]).read_text().split("<!-- results -->")
    doc.write_text(before + "<!-- results -->\n" + tables(rows, info["asof"], runs, aggregates)
                   + "\n<!-- results -->" + after)
    result = dict(campaign=campaign.RUN, files=FILES, version=VERSION, **info,
                  source_commit="a2cc1e759998107add282196491f35a70b1771b1", source_sha256=SOURCE,
                  package_sha256=campaign.PACKAGE, contract_sha256=campaign.CONTRACT,
                  assembler_version="0.3.11", assembler_sha256=campaign.BINARY, owner_sha256=campaign.OWNER,
                  first_35_receipts_sha256=CHECKPOINT["verified_cutoff"]["through_first_single_sha256"],
                  lock_sha256=sha(plan.LOCK), estimator=ESTIMATOR, lineage=LINEAGE,
                  lineage_url=LINEAGE_URL,
                  lineage_md5="3df24ef73dfb0ce8487a889a163a4cff",
                  lineage_date=DATE, lineage_sha256=LINEAGE_SHA, n=N, tsv_sha256=sha(table),
                  commands=["cargo build --release --locked --offline --bin mintx -j 2",
                            "curl -q -fsS https://busco-data.s3.amazonaws.com/file_versions.tsv -o <versions>",
                            f"curl -q -fsS {LINEAGE_URL} -o <archive>",
                            "mintx db ensure completeness --lineage <archive> --db-dir <db> --no-auto-download-db",
                            "python3 -BS bench/phase1_completeness.py <work>",
                            "mintx completeness -i <full.fa> --lineage <archive> --db-dir <db> "
                            "--no-auto-download-db --genetic-code <1|6> -t 4 -o <summary> --marker-out <markers>",
                            "python3 -BS -m unittest discover -s bench -p test_phase1_completeness.py",
                            "cargo test --release --locked --offline --test cli_completeness -j 2 -- --test-threads=2"],
                  status_counts=Counter(r["status"] for r in rows), matched_runs=runs,
                  aggregation=dict(totals=TOTALS, equal_species_means=MEANS,
                                   rss_gib="sampled_group_rss_bytes / 2^30"),
                  marker_calls=sum(int(r["n"]) for r in rows if r["status"] == "ok"),
                  evidence="Rice .1, other eukaryotes .3. Exit 0, ready/accepted/ack agree, staged ZIP absent. "
                           "Mounted QNAP receipt, ZIP, manifest, members, QC and exact local FASTA verified. "
                           "Both F1 values verified against one-to-one counts. "
                           "All full marker IDs and S/D/F/M recounts agree with native summaries.")
    if supplement:
        result["files"] = supplement["files"]
        result["representatives"] = dict(file=supplement["files"][-1],
                                         sha256=sha(work/"phase1_representatives.json"),
                                         parent_tsv_sha256=supplement["parent_tsv_sha256"])
        result["commands"].extend(supplement["commands"][-2:])
        result["evidence"] += (" Five paired subsets from graph replays with byte-identical primary FASTAs. "
                               "Representative rows have no Linux job or resource measurements.")
    evidence.write_bytes(plan.encode(result))
    print(info["asof"], dict(result["status_counts"]), "matched", len(runs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="private scratch with target/release/mintx and lineage archive")
    work = parser.parse_args().work.resolve(strict=True)
    require(not work.is_relative_to(plan.ROOT), "use a private directory outside the project")
    write_results(work, *collect(work))
