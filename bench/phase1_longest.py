"""Extend the 552d4e5e comparison through SRR10584696. Run locally with -BS."""
import argparse
from collections import Counter
import csv
import re
from pathlib import Path
import subprocess

import phase1_completeness as p
import phase1_representatives as r
from phase1_completeness import campaign, plan, require, sha

ASOF = "2026-12-25T20:34:17+09:00"
SIXTH = "SRR10584696"
RUNS = (*r.RUNS, SIXTH)
JOBS = {SIXTH+"-rnabloom": "137199624", SIXTH+"-mintx-v3": "137202578"}
LIMIT = 42
SNAPSHOT = "5e0315c8068966c768507c25457e6240660d6ad1ebf12cc28e6ac38f4d3960d4"
PREVIOUS = "7b002db6930c28ab85a5f5ad8f2520ea5481b4dc219b52688b1a93028440c8c2"
PREVIOUS_SELECTED = "b3dd2dc020c6c30432b9672eb9cbad0dad77a3225663a32f64775be10aa0cf2e"
MM_SOURCE = "bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b"
DERIVED = {"mintx-v3": p.REP, "translig": "translig-longest", "rnaspades": "rnaspades-longest"}


def cutoff(state):
    """Freeze the 18 controls and exactly six sets of four selected trials."""
    batches = list(plan.jobs(p.FROZEN))[:LIMIT]
    jobs, receipts = state["jobs"], state["receipts"]
    units = batches[:18] + [p.selected(*b.split("-", 1)) for b in batches[18:]]
    require(batches[-2:] == list(JOBS) and jobs.keys() == set(batches)
            and all(jobs[k] == v for k, v in JOBS.items()), "cutoff jobs")
    require(receipts.keys() == set(units), "cutoff receipts")
    require(campaign.digest(state) == SNAPSHOT, "changed cutoff")
    return state


def previous(directory, full_hash=PREVIOUS, selected_hash=PREVIOUS_SELECTED):
    """Authenticate the two parent tables and all selection traces together."""
    def table(stem, expected):
        path = directory/(stem+".json")
        require(sha(path) == expected, "wrong previous metadata")
        info = r.read(path)
        tsv = path.with_suffix(".tsv")
        require(sha(tsv) == info["tsv_sha256"], "wrong previous table")
        with tsv.open() as f:
            return list(csv.DictReader(f, delimiter="\t")), info

    full, main = table("phase1_completeness", full_hash)
    selected, extra = table("phase1_longest", selected_hash)
    path = directory/"phase1_representatives.json"
    require(sha(path) == extra["representatives"]["sha256"] and
            extra["parent_tsv_sha256"] == main["tsv_sha256"], "changed representative evidence")
    require(main["source_sha256"] == p.SOURCE and main["package_sha256"] == campaign.PACKAGE
            and main["lineage_sha256"] == p.LINEAGE_SHA and extra["minimap2"] == r.MM
            and extra["minimap2_source_sha256"] == MM_SOURCE, "changed measurement inputs")
    return full, selected, main, extra, r.read(path)


def group(tool, name, length):
    if tool == "rnaspades":
        m = re.fullmatch(rb"NODE_[0-9]+_length_([0-9]+)_cov_[0-9]+(?:\.[0-9]+)?_g([0-9]+)_i[0-9]+", name)
        require(m and int(m[1]) == length, f"invalid rnaSPAdes name or length: {name!r}")
        return "g", int(m[2])
    require(tool == "translig", "unsupported longest grouping")
    if name.isdigit():
        return "singleton", name
    m = re.fullmatch(rb"Graph_([0-9]+)_[0-9]+(?:_[0-9]+)*(?:\.[0-9]+)?", name)
    require(m, f"invalid TransLiG name: {name!r}")
    return "graph", int(m[1])


def longest(tool, source, dest):
    """Select by actual nucleotide length. Copy complete records in winning input order."""
    data = source.read_bytes()
    require(data.startswith(b">") and data.count(b">") == 1+data.count(b"\n>"), "invalid FASTA")
    seen, winners, tied = set(), {}, set()
    bases = 0
    for index, record in enumerate(data.split(b">")[1:]):
        header, _, body = record.partition(b"\n")
        require(header and header[:1].strip() and b">" not in header, "empty or invalid FASTA ID")
        name = header.split()[0]
        require(name not in seen, f"duplicate FASTA ID: {name!r}")
        seen.add(name)
        sequence = b"".join(body.splitlines())
        require(re.fullmatch(rb"[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+", sequence), "invalid or empty sequence")
        n = len(sequence)
        key = group(tool, name, n)
        bases += n
        if key not in winners or n > winners[key][0]:
            winners[key] = n, index, record
            tied.discard(key)
        elif n == winners[key][0]:
            tied.add(key)
    kept = sorted(winners.values(), key=lambda x: x[1])
    with dest.open("wb") as out:
        for _, _, record in kept:
            out.write(b">"+record)
    return dict(parent_records=len(seen), parent_bases=bases, records=len(kept),
                bases=sum(x[0] for x in kept), removed=len(seen)-len(kept),
                tied_groups=len(tied), numeric_singletons=sum(k == "singleton" for k, _ in winners))


def subset(work, worker, mm, scorer, row, fasta, quality):
    run, tool = row["run"], row["tool"]
    label = DERIVED[tool]
    dest = work/run/(label+".fa")
    stats = longest(tool, fasta, dest)
    require(stats["parent_records"] == int(row["records"]) and stats["parent_bases"] == quality["bases"]
            and sha(fasta) == row["assembly_sha256"], "parent FASTA")
    result = dict(run=run, tool=label, trial=row["trial"], status="ok",
                  reference_comparison=row["reference_comparison"], assembly_sha256=sha(dest))
    aligned = r.alignment(worker, mm, dest)
    require(all(stats[k] == aligned[k] for k in ("records", "bases")), "subset lengths")
    result.update(p.quality_fields(aligned, int(row["targets"]), remapped=False))
    p.score(work, *scorer, dest, result)
    trace = dict(run=run, tool=label, trial=int(row["trial"]), parent_tool=tool,
                 parent_assembly_sha256=row["assembly_sha256"], **stats,
                 matches_95=aligned["bi95"]["one_to_one"],
                 rna_paf_sha256=aligned["rna_paf_sha256"], genome_paf_sha256=aligned["genome_paf_sha256"],
                 **{k: result[k] for k in ("assembly_sha256", "summary_sha256", "marker_sha256", "genetic_code")})
    return result, trace


def measure(work, mm, old):
    full, selected, main, extra, _ = previous(old)
    state = cutoff(p.snapshot(limit=LIMIT))
    receipts = state["receipts"]
    scorer = p.scorer(work)
    binary_hash, lineage, _ = scorer
    mm_hash = sha(mm)
    require(subprocess.check_output([mm, "--version"]).strip() == r.MM.encode()
            and sha(work/"mm.tar.gz") == MM_SOURCE, "minimap2 release")
    worker = r.package(work)
    require(sha(work/"pkg"/plan.REFERENCES) == p.FROZEN["hashes"][plan.REFERENCES], "reference panel")
    dest = work/SIXTH
    dest.mkdir(exist_ok=True)
    qc, h = r.eligible_targets(receipts, SIXTH, main, dest)
    refs = r.references(work, SIXTH)
    require(extra["inputs"][SIXTH] == dict(qc=qc[0], report_sha256=h["report_sha256"],
            eligible_sha256=h["extra_sha256"], targets=qc[1], accession=p.PANEL[SIXTH]["accession"],
            references=refs), "changed sixth-species QC or references")

    new = []
    for row in full:
        run, tool = row["run"], row["tool"]
        unit = p.selected(run, tool)
        rec = receipts[unit]
        identity = dict(trial=unit[-1], job=state["jobs"][run+"-"+tool],
                        reference_comparison=p.PANEL[run]["reference_comparison"],
                        receipt_sha256=campaign.digest(rec), zip_sha256=rec["meta"]["sha256"])
        if row["status"] == "ok":
            require(all(row[k] == v for k, v in identity.items()) and
                    int(row["targets"]) == extra["inputs"][run]["targets"], "previous trial, receipt or QC changed")
            continue
        require(run == SIXTH and run+"-"+tool in JOBS, "unexpected unscored trial")
        print("verify", unit, flush=True)
        report, h, fasta = p.fetch(work, unit, rec)
        require(h["mount"] == main["mount_sha256"] and report["versions"]["minimap2"][1] == r.MM
                and report["status"] == "ok", "archive source or status")
        row.update(identity, report_sha256=h["report_sha256"], **p.original(run, tool, report, h, qc))
        p.score(work, *scorer, fasta, row)
        new.append(dict(unit=unit, matches_95=report["quality"]["bi95"]["one_to_one"]))

    parent, = [x for x in full if x["run"] == SIXTH and x["tool"] == "mintx-v3"]
    parent = {k: str(v) for k, v in parent.items()}
    report, cmd_hash = r.verify_parent(receipts, parent, main, dest, qc=qc)
    print("replay", SIXTH, flush=True)
    r.build(work/"pkg", work/"asm")
    rep, trace = r.replay(work, work, worker, mm, parent, report, cmd_hash, refs)
    trace.update(raw_sha256=[mate["sha256"] for mate in report["qc"]["raw"]],
                 full_summary_sha256=parent["summary_sha256"], summary_sha256=rep["summary_sha256"],
                 full_properly_paired=int(parent["properly_paired"]), properly_paired=rep["properly_paired"])
    slot, = [x for x in selected if x["run"] == SIXTH and x["tool"] == p.REP]
    slot.update(rep)
    require(len(new) == 2 and sha(mm) == mm_hash and sha(work/"target/release/mintx") == binary_hash
            and sha(lineage) == p.LINEAGE_SHA, "incomplete measurement or changed executables/lineage")
    return full, selected, dict(binary_sha256=binary_hash, minimap2_sha256=mm_hash,
                                new_full=new, representative=trace)


SPECIES = dict(zip(RUNS, ("イネ（*Oryza sativa*）", "*Chlamydomonas reinhardtii*", "*Salpingoeca rosetta*",
                          "*Tetrahymena thermophila*", "*Dictyostelium discoideum*", "*Emiliania huxleyi*"),
                   strict=True))
SPECIES.update(SRR6475615="*Guillardia theta*", SRR32097004="*Naegleria gruberi*")
LABELS = {**p.LABELS, "translig-longest": "TransLiG グラフ最長", "rnaspades-longest": "rnaSPAdes 最長"}
MEANS = ["f1", "f1_95", "chimera_pct", *[k+"_pct" for k in "CSDFM"]]
RESOURCES = ("job", "seconds", "cpu_seconds", "peak_rss_bytes", "sampled_group_rss_bytes",
             "peak_work_bytes", "zip_sha256", "report_sha256", "receipt_sha256")


def compare(full, selected):
    """Both summaries use exactly the same four-way complete runs."""
    runs, totals = p.matched(full)
    require(all(x["tool"] in p.TOOLS for x in full), "full methods only")
    parents = {(x["run"], DERIVED[x["tool"]]): x for x in full if x["tool"] in DERIVED}
    cells = {}
    for row in selected:
        key = row["run"], row["tool"]
        require(key in parents and key not in cells, "unexpected or repeated subset")
        parent = parents[key]
        fields = ["trial", "reference_comparison", "status"]
        if row["status"] == "ok":
            fields.extend(["targets", "genetic_code", "n", "lineage_sha256", "estimator"])
            require(0 < int(row["records"]) <= int(parent["records"]), "invalid subset size")
            if row["tool"] == p.REP:
                require(all(str(row.get(k, "")) for k in ("proper_pct", "properly_paired")), "missing remap")
        require(all(str(row[k]) == str(parent[k]) for k in fields), "unpaired subset")
        blank = RESOURCES if row["tool"] == p.REP else (*RESOURCES, "proper_pct", "properly_paired")
        require(all(row.get(k, "") == "" for k in blank), "unexpected subset measurements")
        cells[key] = row
    require(cells.keys() == parents.keys(), "missing subset")
    reduced = {tool: p.aggregate([cells[run, tool] for run in runs], MEANS)
               for tool in DERIVED.values()} if runs else {}
    return runs, totals, reduced


def table(rows, *, summary, subsets=False):
    columns = [] if summary else ["種", "Run"]
    columns.extend(["手法", "F1 90 %", "F1 95 %", "一致", "出力"])
    if subsets:
        columns.extend(["削減数", "削減率 %"])
    columns.extend(["部分", "キメラ候補 %"])
    if not subsets:
        columns.extend(["適正対 %", "秒", "群 RSS GiB"])
    columns.extend(k+" %" if summary else k for k in "CSDFM")
    left = 1 if summary else 3
    lines = ["|"+"|".join(columns)+"|", "|"+"---|"*left+"---:|"*(len(columns)-left)]
    for tool, row, parent in rows:
        values = []
        if not summary:
            run = row["run"]
            mark = "†" if row["reference_comparison"] == "exploratory" else ""
            values.extend([SPECIES[run], run+mark])
        values.append(LABELS[tool])
        if subsets:
            n = int(parent["records"])
            removed = n-int(row["records"])
            values.extend([f"{float(row['f1']):.2f}", f"{float(row['f1_95']):.2f}", row["matches"],
                           row["records"], removed, f"{100*removed/n:.2f}", row["partial"],
                           f"{float(row['chimera_pct']):.2f}"])
        else:
            values.extend(p.comparison_values(row))
        for k in "CSDFM":
            pct = float(row[k+"_pct"])
            values.append(f"{pct:.2f}" if summary else f"{row[k]} ({pct:.1f})")
        lines.append("|"+"|".join(map(str, values))+"|")
    return "\n".join(lines)


def tables(full, selected, *, expected=RUNS, asof=ASOF):
    runs, totals, reduced = compare(full, selected)
    parents = {(x["run"], DERIVED[x["tool"]]): x for x in full if x["tool"] in DERIVED}
    require(tuple(runs) == expected and len(full) == len(expected)*len(p.TOOLS)
            and len(selected) == len(expected)*len(DERIVED), "incomplete release")
    nrep = sum(x["tool"] == p.REP for x in selected)

    def detail(rows, subsets=False):
        cells = [(x["tool"], x, parents.get((x["run"], x["tool"]))) for x in rows]
        return table(cells, summary=False, subsets=subsets)

    a = table([(k, v, None) for k, v in totals.items()], summary=True)
    b = table([(label, reduced[label], totals[tool]) for tool, label in DERIVED.items()],
              summary=True, subsets=True)
    blocks = [
        f"**{asof[:10]} {asof[11:19]} JST**　真核生物は全出力 {len(full)} 件、Mintx 代表 {nrep} 件、"
        f"最長配列の集合 {len(selected)-nrep} 件を採点した。両集計とも 4 法の全出力が揃った {len(runs)} 種を使う。",
        f"## 真核生物 {len(runs)} 種の集計",
        "一致・出力・削減数・部分は合計。削減率は親の全出力の合計に対する削減数の割合。"
        "その他の割合、秒、RSS は各種を等しく重み付けした算術平均。",
        "### 全出力", a,
        f"Mintx の一致数は計 {totals['mintx-v3']['matches']:,} 件、"
        f"TransLiG は {totals['translig']['matches']:,} 件だった。"
        f"一方、平均 F1 90 はそれぞれ {totals['mintx-v3']['f1']:.2f}% と {totals['translig']['f1']:.2f}%。"
        "F1 の分母には出力数も入るので、一致数の多さだけでは F1 の高低は決まらない。",
        "### 代表・最長配列", b,
        "選択後は 3 法とも一致数と C が低下した。全出力に対する平均 F1 90 の変化は "
        + "、".join(f"{LABELS[label]}で {reduced[label]['f1']-totals[tool]['f1']:+.2f} ポイント"
                    for tool, label in DERIVED.items())+"。"
        f"Mintx では一致数が {totals['mintx-v3']['matches']-reduced[p.REP]['matches']:,} 件減ったが、"
        f"F1 の分母に入る出力数も {totals['mintx-v3']['records']-reduced[p.REP]['records']:,} 件減った。",
        "## 真核生物の種別結果",
        "C〜M はマーカー数（全 125 個に対する %）。† は参照配列との比較が探索的な種。"
        "削減数・削減率は同じ種・同じ手法の全出力を基準とする。",
        "### 全出力", detail(full), "### 代表・最長配列", detail(selected, True)]
    return "\n\n".join(blocks)


def write_tsv(path, rows, fields=p.FIELDS):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return dict(tsv_sha256=sha(path), status_counts=Counter(x["status"] for x in rows),
                marker_calls=sum(int(x["n"]) for x in rows if x.get("marker_sha256")))


def write(work, old, full, selected, data):
    body = tables(full, selected)
    prior_full, prior_selected, main, extra, reps = previous(old)
    for prior, rows in ((prior_full, full), (prior_selected, selected)):
        for before, after in zip(prior, rows, strict=True):
            require(all(before[k] == after[k] for k in ("run", "tool", "trial", "reference_comparison"))
                    and (before["status"] != "ok" or before == after), "changed previous row")

    previous_release = dict(commit="552d4e5e", asof=main["asof"], cutoff=main["cutoff"],
                            json_sha256=PREVIOUS, selected_json_sha256=PREVIOUS_SELECTED,
                            tsv_sha256=main["tsv_sha256"], selected_tsv_sha256=extra["tsv_sha256"],
                            representatives_sha256=extra["representatives"]["sha256"],
                            binary_sha256=main["binary_sha256"], minimap2_sha256=extra["minimap2_sha256"],
                            new_full=main["new_full"], previous=main["previous"])
    commands = main["commands"] + [
        "cargo test --release --locked --offline --workspace --no-fail-fast -j 2 -- --test-threads=2"]
    common = dict(asof=ASOF, matched_runs=RUNS, previous=previous_release, commands=commands,
                  cutoff=dict(limit=LIMIT, archived=LIMIT, jobs=JOBS, snapshot_sha256=SNAPSHOT),
                  binary_sha256=data["binary_sha256"])
    main.update(common, **write_tsv(work/"phase1_completeness.tsv", full), new_full=data["new_full"],
                evidence="22 full successes retained from 552d4e5e. Checked receipt and ZIP hashes, trials, "
                         "jobs and target counts. Only new_full uses this scorer binary. Verified both "
                         "archived reports, QC and FASTAs and recounted all native calls. Rice .1, others .3.")
    (work/"phase1_completeness.json").write_bytes(plan.encode(main))

    paired_path = work/"phase1_representatives.json"
    original = {k: reps[k] for k in ("asof", "parent_tsv_sha256", "binary_sha256", "minimap2_sha256")}
    reps.update(asof=ASOF, files=main["files"], parent_tsv_sha256=main["tsv_sha256"],
                previous=dict(original, sha256=previous_release["representatives_sha256"], runs=r.RUNS),
                binary_sha256=data["binary_sha256"], minimap2_sha256=data["minimap2_sha256"],
                commands=[cmd for cmd in reps["commands"] if not cmd.startswith("python3 ")]
                         + [cmd for cmd in commands if cmd.startswith("python3 ")],
                evidence="First five traces preserved from deef491b via 552d4e5e with their original binaries. "
                         "Only SRR10584696 replayed here. Verified commands, nested samples, primary SHA-256, "
                         "ordered subset, map, full quality, proper pairs and native calls on both FASTAs.")
    reps["runs"].append(data["representative"])
    paired_path.write_bytes(plan.encode(reps))
    extra.update(common, **write_tsv(work/"phase1_longest.tsv", selected),
                 parent_tsv_sha256=main["tsv_sha256"], minimap2_sha256=data["minimap2_sha256"],
                 representatives=dict(file=extra["representatives"]["file"], sha256=sha(paired_path),
                                      parent_tsv_sha256=main["tsv_sha256"]),
                 evidence="17 successes retained from 552d4e5e including all 12 longest subsets and their "
                          "original alignment and native traces. Only the sixth Mintx representative uses "
                          "the new binaries. No read remap for longest. No subset resource measurements.")
    (work/"phase1_longest.json").write_bytes(plan.encode(extra))
    before, _, after = (plan.ROOT/p.FILES[2]).read_text().split("<!-- results -->")
    (work/"phase1_completeness.md").write_text(before+"<!-- results -->\n"+body+"\n<!-- results -->"+after)
    print(ASOF, "full", dict(main["status_counts"]), "selected", dict(extra["status_counts"]), "matched", len(RUNS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="private scratch with scorer, lineage and mm.tar.gz")
    parser.add_argument("minimap2", type=Path)
    parser.add_argument("previous", type=Path, help="552d4e5e docs/evidence directory")
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    old = args.previous.resolve(strict=True)
    require(not work.is_relative_to(plan.ROOT) and work != old, "use private scratch outside the project")
    write(work, old, *measure(work, args.minimap2.resolve(strict=True), old))
