"""Extend the authenticated six-species comparison to the first twelve Phase 1 samples."""
import argparse
import hashlib
from pathlib import Path
import re
import shutil
from statistics import fmean
import subprocess
import tarfile
import tempfile

import phase1_completeness as p
import phase1_longest as l
import phase1_representatives as r
from phase1_completeness import campaign, plan, require, sha

PREVIOUS = "f107510a366f12c4d63d5adb2d72cd56d35114cac0c3a2d67f75d617ecfa2c20"
PREVIOUS_SELECTED = "d6f768094049b056365d0c9466ebbf62da9f64399d39d91fddbf4281ec4de506"
ASOF = "2026-12-26T10:01:34+09:00"
LIMIT = 66
ARCHIVED = 66
LAST = "SRR24874357-translig"
SNAPSHOT = "3aab32857d78b37d0eef01057938e3241e7ae98ea1cefc38cc2045e591cfd8b1"
RUNS = tuple(p.PANEL)
BACTERIA = tuple(p.BACTERIA)
NAMES = dict(zip(BACTERIA, ("*Escherichia coli*", "*Bacillus subtilis*",
                            "*Synechocystis* sp. PCC 6803", "*Streptomyces coelicolor*"), strict=True))
LINEAGE, DATE, SHA, N = p.BACTERIAL_DB
MD5 = "a00b520c960409e7ffa01252e09cb733"
IMPORT_SOURCE = "698c5babbdcd03a0692b32b2a43f04effad5392230456b6d05c01bd8624a4d1b"
PROFILE = "crates/mintx-v3/src/completeness_profile.rs"
INDEX = Path("db/completeness/mintx-completeness-v2")/f"local-{SHA}.idx"
INDEX_SHA = "320750348646a29123d45b77a7e810f0d2297b285765f8b3720cc959b32a12f4"
FIELDS = (p.FIELDS[:p.FIELDS.index("records")] +
          """records bases n50 short eligible recovered recovery recovery_pct excluded_ambiguous
          short_cds short_cds_recovered short_recovery_pct chimera_candidates chimera_rate chimera_pct
          genome_paf_sha256 native_status""".split() + p.FIELDS[p.FIELDS.index("seconds"):])
TOTALS = "records eligible recovered short_cds short_cds_recovered excluded_ambiguous chimera_candidates".split()
MEANS = ["recovery_pct", "short_recovery_pct", "chimera_pct", *(k+"_pct" for k in "CSDFM")]
FULL_MEANS = MEANS + ["proper_pct", "seconds", "sampled_group_rss_bytes"]


def cutoff(state):
    batches = list(plan.jobs(p.FROZEN))[:LIMIT]
    units = batches[:18] + [p.unit_for(*b.split("-", 1)) for b in batches[18:]]
    jobs, receipts = state["jobs"], state["receipts"]
    require(list(jobs) == batches and batches[-1] == LAST and jobs[LAST] == "137281507"
            and len(receipts) == ARCHIVED and list(receipts) == units, "cutoff order")
    require(campaign.digest(state) == SNAPSHOT, "changed cutoff")
    l.cutoff({k: dict(list(v.items())[:l.LIMIT]) for k, v in state.items()})
    return state


def previous(old):
    return l.previous(old, PREVIOUS, PREVIOUS_SELECTED)


def identity(state, run, tool):
    unit = p.unit_for(run, tool)
    rec = state["receipts"][unit]
    job = state["jobs"][run+"-"+tool]
    require(rec["meta"]["identity"]["job"] == job, "receipt job")
    return dict(run=run, tool=tool, trial=unit[-1], job=job,
                reference_comparison=p.SAMPLES[run]["reference_comparison"],
                receipt_sha256=campaign.digest(rec), zip_sha256=rec["meta"]["sha256"])


def import_source(text):
    # The public archive is named odb12 but explicitly declares release 12.1.
    old = 'matches!(version, "12" | "12.0")'
    require(text.count(old) == 1, "unexpected OrthoDB version check")
    return text.replace(old, f'if name == "{LINEAGE}" && date == "{DATE}" '
                        '{ version == "12.1" } else { '+old+' }')


def build_bacterial_index(work, archive):
    """Only db ensure uses this isolated importer. Never edit the archive or scoring build."""
    files = plan.source_files()
    require(plan.source_hash(files) == p.SOURCE and sha(archive) == SHA, "wrong importer inputs")
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        root = Path(tmp)
        for path in files:
            (root/path).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(plan.ROOT/path, root/path)
        profile = root/PROFILE
        profile.write_text(import_source(profile.read_text()))
        require(plan.source_hash({k: sha(root/k) for k in files}) == IMPORT_SOURCE, "wrong importer source")
        subprocess.run(["cargo", "build", "--release", "--locked", "--offline", "--bin", "mintx",
                        "-j", "2", "--target-dir", root/"target"], cwd=root, check=True)
        subprocess.run([root/"target/release/mintx", "db", "ensure", "completeness", "--lineage", archive,
                        "--db-dir", work/"db", "--no-auto-download-db"], check=True)


def check_bacterial_db(work):
    scorer = p.scorer(work, p.BACTERIAL_DB)
    binary_hash, archive, ids = scorer
    with archive.open("rb") as f:
        require(hashlib.file_digest(f, "md5").hexdigest() == MD5, "bacterial lineage")
    with tarfile.open(archive) as tf:
        cfg = dict(line.split("=", 1) for line in tf.extractfile(LINEAGE+"/dataset.cfg").read().decode().splitlines())
        scores = tf.extractfile(LINEAGE+"/scores_cutoff").read().decode().splitlines()
        require(cfg["name"] == LINEAGE and cfg["creation_date"] == DATE and cfg["OrthoDB_version"] == "12.1"
                and int(cfg["number_of_BUSCOs"]) == len(scores) == N and ids == {x.split()[0] for x in scores}
                and LINEAGE+"/lengths_cutoff" not in tf.getnames(), "unexpected lineage inventory")
    if not (work/INDEX).exists():
        build_bacterial_index(work, archive)
    binary = work/"target/release/mintx"
    require(sha(work/INDEX) == INDEX_SHA and sha(binary) == binary_hash and sha(archive) == SHA,
            "changed index, scorer or lineage")
    subprocess.run([binary, "db", "ensure", "completeness", "--lineage", archive,
                    "--db-dir", work/"db", "--no-auto-download-db"], check=True)
    return scorer


def score_bacteria(work, scorer, rows):
    """Score full and derived FASTAs independently, retaining calls in fixed marker order."""
    binary_hash, archive, ids = scorer
    ordered = sorted(ids)
    calls = {}
    for row in rows:
        run, tool = row["run"], row["tool"]
        require(run in BACTERIA and tool in (*p.TOOLS, *l.DERIVED.values())
                and str(row["trial"]) == "3" and row["status"] == "ok", "wrong bacterial inputs")
        name = p.unit_for(run, tool) if tool in p.TOOLS else "rep" if tool == p.REP else tool
        key = run+"-"+tool
        require(key not in calls, "duplicate bacterial score")
        markers = p.score(work, *scorer, work/run/(name+".fa"), row)
        row["native_status"] = "ok"
        calls[key] = "".join(markers[k] for k in ordered)
    require(sha(work/"target/release/mintx") == binary_hash and sha(archive) == SHA
            and sha(work/INDEX) == INDEX_SHA, "changed bacterial scorer inputs")
    return dict(binary_sha256=binary_hash, marker_ids=ordered, calls=calls)


def cds_fields(q, expr, *, remapped=True):
    n, eligible, short = q["records"], expr["eligible"], expr["short_cds"]
    hits, small, chimeras = q["recovered"], q["short_cds_recovered"], q["chimera_candidates"]
    require(n > 0 and eligible == q["eligible"] > 0 and 0 <= short <= eligible
            and 0 <= small <= short and 0 <= hits-small <= eligible-short
            and 0 <= chimeras <= n and q["recovery"] == hits/eligible and q["chimera_rate"] == chimeras/n
            and expr["ambiguous"] == q["excluded_ambiguous"] >= 0 and q["partial"] is None, "CDS metrics")
    fields = {k: q[k] for k in ("records", "bases", "n50", "short", "eligible", "recovered", "recovery",
                                "excluded_ambiguous", "short_cds_recovered", "chimera_candidates",
                                "chimera_rate", "genome_paf_sha256")}
    if remapped:
        fields.update(p.paired_fields(q))
    return dict(fields, short_cds=short, recovery_pct=f"{100*hits/eligible:.8f}",
                short_recovery_pct=f"{100*small/short:.8f}" if short else "",
                chimera_pct=f"{100*chimeras/n:.6f}")


def score_cds(pro, fasta, bed, paf, circular, ids, expr):
    # The QC archive supplies the exact IDs in lieu of a depth file. Keep the
    # frozen parser, interval logic, origin joins, recovery and split rules.
    def from_qc(features, spans, depth):
        require(ids == sorted(set(ids)) and len(ids) == expr["eligible"] and set(ids) <= features.keys(),
                "CDS identifiers")
        sizes = {key: sum(b-a for _, a, b in features[key]) for key in ids}
        require(min(sizes.values()) >= 100 and sum(n < 300 for n in sizes.values()) == expr["short_cds"],
                "CDS lengths")
        return sizes, expr["ambiguous"]

    original = pro.eligible
    try:
        pro.eligible = from_qc
        details = pro.score(fasta, bed, None, paf, circular)
    finally:
        pro.eligible = original
    features, _ = pro.read_cds(bed, circular, {})
    small = sum(sum(b-a for _, a, b in features[k]) < 300 for k in details["recovered_ids"])
    hashes = {k+"_sha256": p.digest(plan.encode(details.pop(k))) for k in ("recovered_ids", "chimera_ids")}
    return dict(details, short_cds_recovered=small, partial=None), hashes


def bacterial_quality(worker, mm, fasta, dest, circular, expr):
    lengths = [len(seq) for _, _, seq in worker.ev.read_fasta(fasta)]
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        paf = Path(tmp)/"genome.paf"
        worker.redirect([mm, "-x", "asm5", "-c", "--eqx", "-t", "4", dest/"genomic.fna.gz", fasta], paf)
        q, trace = score_cds(worker.pro, fasta, dest/"cds.bed", paf, circular, r.read(dest/"eligible.json"), expr)
        q.update(bases=sum(lengths), n50=worker.ev.nx(lengths, .5), short=sum(n < 300 for n in lengths),
                 genome_paf_sha256=sha(paf))
    return q, trace


def checked_full(local, report):
    expected = {k: v for k, v in report["quality"].items()
                if k not in ("properly_paired", "properly_paired_fraction")}
    require(local == expected, "bacterial full replay differs: " +
            str([k for k in local if local[k] != report["quality"].get(k)]))


def bacterial_selection(work, worker, mm, parents, commands, source):
    run = source["run"]
    dest = work/run
    expr = source["expression"]
    mates = r.sampled_mates(work, worker, run, parents["mintx-v3"][1])
    asm = r.assemble(work, dest, mates, parents["mintx-v3"][0])
    # Require every genome-derived field and PAF byte digest on all four parents.
    checks = {}
    for tool, (row, report, fasta) in parents.items():
        require(expr == report["expression"], "different bacterial QC")
        if tool == "mintx-v3":
            fasta = dest/"full.fa"  # byte-identical primary verified by assemble()
        local, trace = bacterial_quality(worker, mm, fasta, dest, source["circular"], expr)
        checked_full(local, report)
        checks[tool] = trace
    source["full_replays"] = checks
    rows, traces = [], []
    for tool, label in l.DERIVED.items():
        parent, report, fasta = parents[tool]
        if tool == "mintx-v3":
            fa = dest/"rep.fa"
            stats = dict(asm, commands_sha256=commands, selection_code=11, selection_starts="table",
                         parent_records=parent["records"], parent_bases=parent["bases"],
                         removed=parent["records"]-asm["records"])
        else:
            fa = dest/(label+".fa")
            stats = l.longest(tool, fasta, fa)
        require(sha(fasta) == parent["assembly_sha256"] and stats["parent_records"] == parent["records"]
                and stats["parent_bases"] == parent["bases"], "bacterial parent")
        q, trace = bacterial_quality(worker, mm, fa, dest, source["circular"], expr)
        require(q["records"] == stats["records"] and q["bases"] == stats.get("bases", q["bases"]),
                "bacterial subset lengths")
        row = dict(run=run, trial=parent["trial"], tool=label, reference_comparison=parent["reference_comparison"],
                   status="ok", assembly_sha256=sha(fa), **cds_fields(q, expr, remapped=False))
        rows.append(row)
        traces.append(dict(stats, run=run, tool=label, parent_tool=tool, trial=int(row["trial"]),
                           parent_assembly_sha256=parent["assembly_sha256"], assembly_sha256=row["assembly_sha256"],
                           genome_paf_sha256=q["genome_paf_sha256"], **trace))
    require(list(map(sha, mates)) == source["mates_sha256"], "changed replay inputs")
    return rows, traces


def verify_run(work, state, main, run):
    receipts = state["receipts"]
    dest = work/run
    dest.mkdir(exist_ok=True)
    qc, header = r.eligible_targets(receipts, run, main, dest, new=True)
    refs = r.references(work, run)
    sample = p.SAMPLES[run]
    source = dict(qc=qc[0], report_sha256=header["report_sha256"], eligible_sha256=header["extra_sha256"],
                  targets=qc[1], accession=sample["accession"], references=refs,
                  receipt_sha256=campaign.digest(receipts["qc-"+run]),
                  zip_sha256=receipts["qc-"+run]["meta"]["sha256"])
    parents = {}
    for tool in p.TOOLS:
        unit = p.unit_for(run, tool)
        print("verify", unit, flush=True)
        report, h, fasta = p.fetch(dest, unit, receipts[unit])
        require(h["mount"] == main["mount_sha256"] and report["versions"]["minimap2"][1] == r.MM
                and report["status"] == "ok", "archive source or status")
        verify = p.original if run in p.PANEL else p.verified_trial
        row = dict(identity(state, run, tool), report_sha256=h["report_sha256"],
                   **verify(run, tool, report, h, qc))
        if run in p.BACTERIA:
            row.update(cds_fields(report["quality"], header["expression"]))
        parents[tool] = row, report, fasta
    parent, archived, _ = parents["mintx-v3"]
    report, commands = r.verify_parent(receipts, parent, main, dest, qc=qc)
    require(archived == report, "different Mintx report")
    source.update(raw_sha256=[m["sha256"] for m in sample["raw"]],
                  mates_sha256=report["qc"]["samples"][str(plan.TARGET)]["sha256"])
    if run in p.BACTERIA:
        ref = r.read(work/"pkg"/plan.REFERENCES)["samples"][sample["position"]-1]
        source.update(run=run, circular=ref["annotation"]["circular"], expression=header["expression"])
    return parents, commands, source


def euk_selection(work, worker, mm, scorer, parents, commands, source):
    parent, report, _ = parents["mintx-v3"]
    rep, trace = r.replay(work, work, worker, mm, {k: str(v) for k, v in parent.items()}, report,
                          commands, source["references"])
    require(all(trace["full_paf_equal"].values()), "changed full alignment")
    trace.update(raw_sha256=source["raw_sha256"], full_summary_sha256=parent["summary_sha256"],
                 summary_sha256=rep["summary_sha256"], full_properly_paired=parent["properly_paired"],
                 properly_paired=rep["properly_paired"])
    rows, longest = [rep], []
    for name in ("translig", "rnaspades"):
        row, report, fa = parents[name]
        result, stats = l.subset(work, worker, mm, scorer, row, fa, report["quality"])
        rows.append(result)
        longest.append(stats)
    return rows, trace, longest


def measure(work, mm, old):
    full, selected, main, extra, _ = previous(old)
    state = cutoff(p.snapshot(limit=LIMIT))
    for row in full:
        run = row["run"]
        require(identity(state, run, row["tool"]).items() <= row.items()
                and int(row["targets"]) == extra["inputs"][run]["targets"]
                and main["qc"][run] == extra["inputs"][run]["qc"], "changed previous parent")
    scorer = p.scorer(work)
    bacterial = check_bacterial_db(work)
    require(scorer[0] == bacterial[0], "different native scorers")
    mm_hash = sha(mm)
    require(subprocess.check_output([mm, "--version"]).strip() == r.MM.encode()
            and sha(work/"mm.tar.gz") == l.MM_SOURCE, "minimap2 release")
    worker = r.package(work)
    require(sha(work/"pkg"/plan.REFERENCES) == p.FROZEN["hashes"][plan.REFERENCES]
            and all(sha(work/"pkg"/k) == p.FROZEN["hashes"][k] for k in plan.MODULES), "frozen sources")
    assembler = r.build(work/"pkg", work/"asm")
    binaries = {mm: mm_hash, assembler: sha(assembler), work/"target/release/mintx": scorer[0],
                scorer[1]: p.LINEAGE_SHA, bacterial[1]: SHA, work/INDEX: INDEX_SHA}
    inputs = {run: verify_run(work, state, main, run) for run in list(p.SAMPLES)[6:]}
    data = dict(full=full, selected=selected, new_full=[], representatives=[], longest=[], inputs={},
                bacteria=[], subsets=[], traces=[], binary_sha256=scorer[0], minimap2_sha256=mm_hash,
                assembler_sha256=binaries[assembler])
    for run, (parents, commands, source) in inputs.items():
        print("measure", run, flush=True)
        for tool, (row, report, fa) in parents.items():
            if run in p.PANEL:
                p.score(work, *scorer, fa, row)
                full.append(row)
                data["new_full"].append(dict(unit=p.selected(run, tool),
                                             matches_95=report["quality"]["bi95"]["one_to_one"]))
            else:
                data["bacteria"].append(row)
        if run in p.PANEL:
            rows, trace, longest = euk_selection(work, worker, mm, scorer, parents, commands, source)
            selected.extend(rows)
            data["representatives"].append(trace)
            data["longest"].extend(longest)
        else:
            rows, traces = bacterial_selection(work, worker, mm, parents, commands, source)
            data["subsets"].extend(rows)
            data["traces"].extend(traces)
        require(all(sha(work/run/k) == v for k, v in source["references"].items())
                and sha(work/run/"eligible.json") == source["eligible_sha256"], "changed inputs")
        data["inputs"][run] = source
    data["native"] = score_bacteria(work, bacterial, data["bacteria"]+data["subsets"])
    require(all(sha(path) == digest for path, digest in binaries.items()), "changed scoring inputs")
    return data


def check_native(row, db, code):
    require(row["estimator"] == p.ESTIMATOR and row["lineage"] == db.name and row["lineage_sha256"] == db.sha256
            and int(row["n"]) == db.n and int(row["genetic_code"]) == code
            and all(re.fullmatch("[0-9a-f]{64}", row[k]) for k in ("summary_sha256", "marker_sha256")),
            "incomplete or incompatible native score")
    counts = {k: int(row[k]) for k in "CSDFM"}
    require(counts["C"] == counts["S"]+counts["D"] and counts["C"]+counts["F"]+counts["M"] == db.n
            and all(n >= 0 and row[k+"_pct"] == f"{100*n/db.n:.4f}" for k, n in counts.items()),
            "inconsistent marker totals")


def check_calls(rows, native):
    ids, calls = native["marker_ids"], native["calls"]
    require(len(ids) == N and ids == sorted(set(ids)) and len(calls) == len(rows), "marker inventory")
    for row in rows:
        statuses = calls.get(row["run"]+"-"+row["tool"], "")
        require(len(statuses) == N and set(statuses) <= set("SDFM")
                and all(statuses.count(k) == int(row[k]) for k in "SDFM"), "marker calls differ")


def bacterial_compare(full, selected):
    for row in full+selected:
        require(row.get("native_status") == "ok", "missing bacterial native score")
        check_native(row, p.BACTERIAL_DB, 11)
    parents, subsets = {}, {}
    for row in full:
        run, tool = key = row["run"], row["tool"]
        require(run in BACTERIA and tool in p.TOOLS and key not in parents and row["status"] == "ok"
                and str(row["trial"]) == "3", "invalid bacterial trial")
        parents[key] = row
    for row in selected:
        key = row["run"], row["tool"]
        require(key not in subsets and all(not row.get(k) for k in (*l.RESOURCES, "proper_pct", "properly_paired")),
                "invalid bacterial subset")
        subsets[key] = row
    expected = {(run, l.DERIVED[tool]): row for (run, tool), row in parents.items() if tool in l.DERIVED}
    require(expected.keys() == subsets.keys(), "unpaired bacterial selection")
    for key, parent in expected.items():
        row = subsets[key]
        require(0 < int(row["records"]) <= int(parent["records"]) and
                all(str(row[k]) == str(parent[k]) for k in ("eligible", "short_cds", "reference_comparison",
                    "trial", "status", "excluded_ambiguous")), "changed parent")
    for run in BACTERIA:
        denominators = {(int(x["eligible"]), int(x["short_cds"]), int(x["excluded_ambiguous"]))
                        for x in full if x["run"] == run}
        require(len(denominators) <= 1, "different denominators")
    runs = [run for run in BACTERIA if all((run, t) in parents for t in p.TOOLS)]

    def summarize(cells, labels, means):
        out = {}
        for label in labels:
            rows = [cells[run, label] for run in runs]
            values = {k: sum(int(x[k]) for x in rows) for k in TOTALS}
            for key in means:
                values[key] = (fmean(float(x[key]) for x in rows)
                               if all(x[key] != "" for x in rows) else "")
            out[label] = values
        return out
    return (runs, summarize(parents, p.TOOLS, FULL_MEANS),
            summarize(subsets, l.DERIVED.values(), MEANS))


def bacterial_table(rows, *, selected=False, summary=False):
    columns = [] if summary else ["種", "Run"]
    columns += ["手法", "発現 CDS", "復元", "復元率 %", "短い CDS", "短い CDS 復元", "短い CDS 復元率 %",
                "多重除外", "出力", "キメラ候補", "候補率 %"]
    if not selected:
        columns += ["適正対 %", "秒", "群 RSS GiB"]
    columns.extend(k+" %" if summary else k for k in "CSDFM")
    left = 1 if summary else 3
    lines = ["|"+"|".join(columns)+"|", "|"+"---|"*left+"---:|"*(len(columns)-left)]
    for tool, x in rows:
        def pct(k):
            return f"{float(x[k]):.2f}" if x[k] != "" else "—"
        fields = []
        if not summary:
            run = x["run"]
            fields.extend([NAMES[run], run+("†" if x["reference_comparison"] == "exploratory" else "")])
        fields.extend([l.LABELS[tool], x["eligible"], x["recovered"], pct("recovery_pct"), x["short_cds"],
                       x["short_cds_recovered"], pct("short_recovery_pct"), x["excluded_ambiguous"], x["records"],
                       x["chimera_candidates"], pct("chimera_pct")])
        if not selected:
            fields.extend([pct("proper_pct"), f"{float(x['seconds']):.2f}", f"{float(x['sampled_group_rss_bytes'])/2**30:.2f}"])
        for k in "CSDFM":
            rate = float(x[k+"_pct"])
            fields.append(f"{rate:.2f}" if summary else f"{x[k]} ({rate:.1f})")
        lines.append("|"+"|".join(map(str, fields))+"|")
    return "\n".join(lines)


def bacterial_tables(full, selected):
    runs, totals, reduced = bacterial_compare(full, selected)
    require(tuple(runs) == BACTERIA and len(full) == len(BACTERIA)*len(p.TOOLS), "incomplete bacteria")
    blocks = [f"## 細菌の集計（4 法が揃った {len(runs)} 種）",
              f"全出力 {len(full)} 件と代表・最長配列 {len(selected)} 件について、発現 CDS の復元と"
              f"保存マーカーの検出を比較した。全 {len(full)+len(selected)} 集合で同じ `{LINEAGE}`"
              f"（{N} マーカー）と遺伝暗号表 11 を使った。",
              "発現 CDS とその復元数、短い CDS とその復元数、多重除外、出力、キメラ候補は合計。"
              "割合・秒・群 RSS は種ごとの値の単純平均。全出力と選択後で同じ種を使った。"
              "真核生物との合算は行わない。",
              "### 全出力", bacterial_table(totals.items(), summary=True),
              f"発現 CDS の平均復元率は Mintx {totals['mintx-v3']['recovery_pct']:.2f}%、"
              f"rnaSPAdes {totals['rnaspades']['recovery_pct']:.2f}%、"
              f"TransLiG {totals['translig']['recovery_pct']:.2f}%、"
              f"RNA-Bloom {totals['rnabloom']['recovery_pct']:.2f}% だった。",
              "### 代表・最長配列（探索的）", bacterial_table(reduced.items(), selected=True, summary=True)]
    changes = "、".join(f"{l.LABELS[label]}で {reduced[label]['recovery_pct']-totals[tool]['recovery_pct']:+.2f} ポイント"
                       for tool, label in l.DERIVED.items())
    blocks.extend([f"選択による発現 CDS 復元率の変化は、各手法の全出力を基準にすると {changes}。"
                   "1 出力に複数の CDS が含まれるため、出力数の変化と復元数の変化は一対一に対応しない。",
                   "## 細菌の種別結果",
                   f"C〜M はマーカー数（全 {N} 個に対する %）。† は参照配列との比較が探索的な種。",
                   "### 全出力", bacterial_table([(x["tool"], x) for x in full]),
                   "### 代表・最長配列（探索的）",
                   bacterial_table([(x["tool"], x) for x in selected], selected=True)])
    return "\n\n".join(blocks)


def tables(full, selected, bacteria, subsets):
    for row in full+selected:
        check_native(row, p.EUK_DB, 6 if row["run"] == p.CILIATE else 1)
    return (l.tables(full, selected, expected=RUNS, asof=ASOF) + "\n\n" + bacterial_tables(bacteria, subsets))


def write(work, old, data):
    full, selected, bacteria, subsets = [data[k] for k in ("full", "selected", "bacteria", "subsets")]
    check_calls(bacteria+subsets, data["native"])
    body = tables(full, selected, bacteria, subsets)
    old_full, old_selected, main, extra, reps = previous(old)
    require(full[:24] == old_full and selected[:18] == old_selected, "previous measurements changed")
    prior = dict(commit="ed8cc92c", json_sha256=PREVIOUS, selected_json_sha256=PREVIOUS_SELECTED,
                 selected_tsv_sha256=extra["tsv_sha256"], representatives_sha256=extra["representatives"]["sha256"],
                 minimap2_sha256=extra["minimap2_sha256"],
                 **{k: main[k] for k in ("asof", "cutoff", "tsv_sha256", "binary_sha256", "new_full", "previous")})
    files = main["files"] + ["bench/phase1_panel.py", "bench/test_phase1_panel.py",
                             "docs/evidence/phase1_panel.json", "docs/evidence/phase1_bacteria.json",
                             "docs/evidence/phase1_bacteria.tsv", "docs/evidence/phase1_bacteria_selected.tsv"]
    commands = [x.replace("phase1_longest.py", "phase1_panel.py") for x in main["commands"]]
    freeze = dict(limit=LIMIT, archived=ARCHIVED, controls=18, snapshot_sha256=SNAPSHOT,
                  last=LAST, job="137281507", accepted=ARCHIVED == LIMIT)
    common = dict(asof=ASOF, files=files, commands=commands, cutoff=freeze, binary_sha256=data["binary_sha256"])
    euk = dict(common, matched_runs=RUNS, species=l.SPECIES, previous=prior)
    main.update(euk, **l.write_tsv(work/"phase1_completeness.tsv", full), new_full=data["new_full"],
                evidence="24 unchanged parents verified against receipts, trials and target counts. "
                         "Eight new full FASTAs checked against verified archives. All new native scores recounted.")
    sources = data["inputs"]
    for run in RUNS[6:]:
        main["qc"][run] = sources[run]["qc"]
        extra["inputs"][run] = sources[run]
    (work/"phase1_completeness.json").write_bytes(plan.encode(main))

    rep_path = work/"phase1_representatives.json"
    rep_history = {k: reps[k] for k in ("asof", "parent_tsv_sha256", "binary_sha256", "minimap2_sha256", "previous")}
    reps.update(asof=ASOF, files=files, parent_tsv_sha256=main["tsv_sha256"], cutoff=freeze,
                previous=dict(rep_history, sha256=prior["representatives_sha256"], runs=l.RUNS),
                binary_sha256=data["binary_sha256"], minimap2_sha256=data["minimap2_sha256"],
                commands=[x.replace("phase1_longest.py", "phase1_panel.py") for x in reps["commands"]],
                evidence="Six original traces preserved. Two paired graph replays with exact sampled mates, "
                         "primary FASTA, full alignment hashes, quality and native calls. Ordered subset and map verified.")
    reps["runs"].extend(data["representatives"])
    rep_path.write_bytes(plan.encode(reps))
    extra["subsets"].extend(data["longest"])
    extra.update(euk, **l.write_tsv(work/"phase1_longest.tsv", selected), parent_tsv_sha256=main["tsv_sha256"],
                 minimap2_sha256=data["minimap2_sha256"],
                 representatives=dict(file=extra["representatives"]["file"], sha256=sha(rep_path),
                                      parent_tsv_sha256=main["tsv_sha256"]),
                 evidence="18 unchanged selections. Four new longest subsets and two graph replays. "
                          "No read remap for eukaryotic longest subsets. No subset resource measurements.")
    (work/"phase1_longest.json").write_bytes(plan.encode(extra))

    matched, _, _ = bacterial_compare(bacteria, subsets)
    provenance = {k: main[k] for k in ("campaign", "version", "source_commit", "source_sha256", "package_sha256",
                  "contract_sha256", "owner_sha256", "lock_sha256", "mount_sha256", "assembler_version",
                  "assembler_sha256", "estimator")}
    native = dict(lineage=LINEAGE, lineage_date=DATE, lineage_md5=MD5, lineage_sha256=SHA, genetic_code=11,
                  lineage_url=f"https://busco-data.s3.amazonaws.com/lineages/{LINEAGE}.{DATE}.tar.gz",
                  n=N, hmm_count=N, native_status="ok", attempts=len(bacteria)+len(subsets), exit_code=0,
                  index=dict(sha256=INDEX_SHA, importer_source_sha256=IMPORT_SOURCE, ortho_db_version="12.1",
                             lengths_cutoff=False, stock_import_error="Error: inconsistent OrthoDB_version",
                             change=f"{PROFILE}: require 12.1 for {LINEAGE} dated {DATE} in db ensure only."),
                  **data["native"])
    info = dict(common | native, **provenance, matched_runs=matched, species=NAMES,
                **l.write_tsv(work/"phase1_bacteria.tsv", bacteria, FIELDS),
                inputs={run: sources[run] for run in BACTERIA}, minimap2=r.MM,
                minimap2_sha256=data["minimap2_sha256"], minimap2_source_sha256=l.MM_SOURCE,
                replay_binary_sha256=data["assembler_sha256"], worker="prokaryotic_recovery.score",
                aggregation=dict(totals=TOTALS, equal_species_means=FULL_MEANS),
                selected=dict(**l.write_tsv(work/"phase1_bacteria_selected.tsv", subsets, FIELDS),
                              matched_runs=matched, equal_species_means=MEANS, traces=data["traces"]),
                evidence="Exact QC ID sets and BED lengths replace depth selection only. Reproduced all full "
                         "genome-derived metrics and PAF hashes. Proper pairs from full reports only. "
                         "Original archive and unmodified 0.5.1 scorer. Separate importer for the declared "
                         "OrthoDB version. Each call string follows marker_ids order, one S/D/F/M per marker.")
    info["commands"] = [x.replace("<1|6>", "11") for x in commands] + [
        "minimap2 -x asm5 -c --eqx -t 4 <genomic.fna.gz> <fa>",
        next(x for x in reps["commands"] if x.startswith("mintx assemble")).replace("eukaryote", "prokaryote")
        + " --genetic-code 11"]
    info["commands"].insert(1, 'python3 -BS -c \'import sys; sys.path.insert(0, "bench"); '
                            'import phase1_panel as b; b.check_bacterial_db(b.Path(sys.argv[1]))\' <work>')
    (work/"phase1_bacteria.json").write_bytes(plan.encode(info))
    panel = dict(asof=ASOF, cutoff=freeze, previous_commit=prior["commit"], files=files,
                 jobs={x["run"]+"-"+x["tool"]: x["job"] for x in full+bacteria},
                 eukaryotes=dict(full=len(full), selected=len(selected), matched_runs=RUNS),
                 bacteria=dict(full=len(bacteria), selected=len(subsets), matched_runs=matched, lineage=LINEAGE,
                               lineage_sha256=SHA, n=N, genetic_code=11,
                               marker_calls=info["marker_calls"]+info["selected"]["marker_calls"]),
                 sha256={Path(f).name: sha(work/Path(f).name) for f in files
                         if f.startswith("docs/evidence/") and not f.endswith("phase1_panel.json")})
    (work/"phase1_panel.json").write_bytes(plan.encode(panel))
    before, _, after = (plan.ROOT/p.FILES[2]).read_text().split("<!-- results -->")
    (work/"phase1_completeness.md").write_text(before+"<!-- results -->\n"+body+"\n<!-- results -->"+after)
    print(ASOF, "full/selected", len(full), len(selected), "bacteria", len(bacteria), len(subsets), LINEAGE)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("minimap2", type=Path)
    parser.add_argument("previous", type=Path, help="ed8cc92c docs/evidence")
    args = parser.parse_args()
    work, old = args.work.absolute(), args.previous.resolve(strict=True)
    require(not work.resolve().is_relative_to(plan.ROOT) and work.resolve() != old, "private scratch required")
    write(work, old, measure(work, args.minimap2.absolute(), old))
