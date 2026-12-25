"""Pinned Phase 1 comparison. Read verified archives, measure subsets locally with -BS."""
import argparse
from collections import Counter
import csv
import re
from pathlib import Path
import subprocess

import phase1_completeness as p
import phase1_representatives as r
from phase1_completeness import campaign, plan, require, sha

ASOF = "2026-12-25T20:00:01+09:00"
PARTIAL = "SRR10584696"
PARTIAL_QC = "3cc2f7c5c98bc22308a605b121bc4dba29df06c476c509cba422e7509ac6851a"
RUNS = (*r.RUNS, PARTIAL)
NEXT = PARTIAL+"-rnabloom"
JOB = "137199624"
SNAPSHOT = "68f45e4ec3c6d44d9b0dea9fcb6b016f0a08463f1409b931cce0c1b4ad1b7e82"
PREVIOUS = "94fb62c5eaffee203b32139666f403a1138eb3fcaa19cdedf222064ef3105cd5"
MM_SOURCE = "bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b"
DERIVED = {"mintx-v3": p.REP, "translig": "translig-longest", "rnaspades": "rnaspades-longest"}


def cutoff(state):
    """A later receipt for job 41 must never move this release's boundary."""
    batches = list(plan.jobs(p.FROZEN))[:41]
    jobs = state["jobs"]
    require(batches[-1] == NEXT and jobs.get(NEXT) == JOB and set(jobs) == set(batches),
            "cutoff jobs")
    units = batches[:18] + [p.selected(*b.split("-", 1)) for b in batches[18:40]]
    receipts = state["receipts"]
    require(set(units) <= receipts.keys() <= set(units + [NEXT+".3"]), "cutoff receipts")
    fixed = dict(jobs=jobs, receipts={u: receipts[u] for u in units})
    require(campaign.digest(fixed) == SNAPSHOT, "changed cutoff")
    return fixed


def previous(directory):
    path = directory/"phase1_completeness.json"
    require(sha(path) == PREVIOUS, "wrong deef491b evidence")
    parents, info = r.parents(directory)
    require(sha(directory/"phase1_representatives.json") == info["representatives"]["sha256"],
            "changed representative evidence")
    with path.with_suffix(".tsv").open() as f:
        reps = {row["run"]: row for row in csv.DictReader(f, delimiter="\t") if row["tool"] == p.REP}
    require(tuple(reps) == r.RUNS, "previous representatives")
    return {(x["run"], x["tool"]): x for x in parents if x["status"] == "ok"}, reps, info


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
    cached, reps, info = previous(old)
    info["qc"][PARTIAL] = PARTIAL_QC
    state = cutoff(p.snapshot(limit=41))
    receipts = state["receipts"]
    scorer = p.scorer(work)
    binary_hash, lineage, _ = scorer
    mm_hash = sha(mm)
    require(subprocess.check_output([mm, "--version"]).strip() == r.MM.encode()
            and sha(work/"mm.tar.gz") == MM_SOURCE, "minimap2 release")
    worker = r.package(work)
    require(sha(work/"pkg"/plan.REFERENCES) == p.FROZEN["hashes"][plan.REFERENCES], "reference panel")
    full, selected, traces, inputs, new = [], [], [], {}, []
    for run in RUNS:
        dest = work/run
        dest.mkdir(exist_ok=True)
        qc, h = r.eligible_targets(receipts, run, info, dest)
        refs = r.references(work, run)
        inputs[run] = dict(qc=qc[0], report_sha256=h["report_sha256"], eligible_sha256=h["extra_sha256"],
                           targets=qc[1], accession=p.PANEL[run]["accession"], references=refs)
        for tool in p.TOOLS:
            unit = p.selected(run, tool)
            job = state["jobs"].get(run+"-"+tool, "")
            row = dict(run=run, tool=tool, trial=int(unit[-1]), job=job,
                       reference_comparison=p.PANEL[run]["reference_comparison"],
                       status="pending" if job else "not_submitted")
            if unit not in receipts:
                full.append(row)
                if tool in DERIVED:
                    selected.append(dict(row, tool=DERIVED[tool], job=""))
                continue
            rec = receipts[unit]
            row.update(receipt_sha256=campaign.digest(rec), zip_sha256=rec["meta"]["sha256"], status="ok")
            prior = cached.get((run, tool))
            if prior:
                require(all(str(v) == prior[k] for k, v in row.items()) and int(prior["targets"]) == qc[1],
                        "previous trial, receipt or QC changed")
            # Only pull assemblies used for local measurements. The other successful
            # rows are already bound to this receipt history and the previous TSV.
            if not prior or tool in ("rnaspades", "translig"):
                print("verify", unit, flush=True)
                report, h, fasta = p.fetch(work, unit, rec)
                require(h["mount"] == info["mount_sha256"] and report["versions"]["minimap2"][1] == r.MM
                        and report["status"] == "ok", "archive source or status")
                row.update(p.original(run, tool, report, h, qc), report_sha256=h["report_sha256"])
                if prior:
                    require(all(str(v) == prior[k] for k, v in row.items()), "changed archived report")
                else:
                    p.score(work, *scorer, fasta, row)
                    new.append(dict(unit=unit, matches_95=report["quality"]["bi95"]["one_to_one"]))
            full.append(prior or row)
            if tool == "mintx-v3":
                selected.append(reps[run])
            elif tool in DERIVED:
                result, trace = subset(work, worker, mm, scorer, row, fasta, report["quality"])
                print("scored", unit, trace["parent_records"], trace["records"], result["C"], flush=True)
                selected.append(result)
                traces.append(trace)
        require(sha(dest/"eligible.json") == inputs[run]["eligible_sha256"] and
                all(sha(dest/name) == value for name, value in refs.items()), "changed alignment inputs")
    require(len(new) == 4 and len(traces) == 12 and sha(mm) == mm_hash and
            sha(work/"target/release/mintx") == binary_hash and sha(lineage) == p.LINEAGE_SHA,
            "incomplete measurement or changed executables/lineage")
    return full, selected, dict(binary_sha256=binary_hash, minimap2_sha256=mm_hash, inputs=inputs,
                                new_full=new, subsets=traces)


SPECIES = dict(zip(RUNS, ("イネ（*Oryza sativa*）", "*Chlamydomonas reinhardtii*", "*Salpingoeca rosetta*",
                          "*Tetrahymena thermophila*", "*Dictyostelium discoideum*", "*Emiliania huxleyi*"),
                   strict=True))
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


def tables(full, selected):
    runs, totals, reduced = compare(full, selected)
    parents = {(x["run"], DERIVED[x["tool"]]): x for x in full if x["tool"] in DERIVED}
    full_ok = [x for x in full if x["status"] == "ok"]
    chosen = [x for x in selected if x["status"] == "ok"]
    nrep = sum(x["tool"] == p.REP for x in chosen)

    def detail(rows, matched, subsets=False):
        cells = [(x["tool"], x, parents.get((x["run"], x["tool"]))) for x in rows
                 if (x["run"] in runs) == matched]
        return table(cells, summary=False, subsets=subsets)

    a = table([(k, v, None) for k, v in totals.items()], summary=True)
    b = table([(label, reduced[label], totals[tool]) for tool, label in DERIVED.items()],
              summary=True, subsets=True)
    missing = "、".join(f"{LABELS[x['tool']]}（{x['status']}）" for x in full if x["status"] != "ok")
    blocks = [
        f"**{ASOF[:10]} {ASOF[11:19]} JST**　全出力 {len(full_ok)} 件、Mintx 代表 {nrep} 件、"
        f"最長配列の集合 {len(chosen)-nrep} 件を採点した。両集計とも 4 法の全出力が揃った {len(runs)} 種を使う。",
        f"## {len(runs)} 種の集計",
        "一致・出力・削減数・部分は合計。削減率は親の全出力の合計に対する削減数の割合。"
        "その他の割合、秒、RSS は各種を等しく重み付けした算術平均。",
        "### 全出力", a, "### 代表・最長配列", b,
        "選択後は 3 法とも一致数と C が低下した。全出力に対する平均 F1 90 の変化は "
        + "、".join(f"{LABELS[label]}で {reduced[label]['f1']-totals[tool]['f1']:+.2f} ポイント"
                    for tool, label in DERIVED.items())+"。"
        f"Mintx では一致数が {totals['mintx-v3']['matches']-reduced[p.REP]['matches']:,} 件減ったが、"
        f"F1 の分母に入る出力数も {totals['mintx-v3']['records']-reduced[p.REP]['records']:,} 件減った。",
        "## 種別の結果",
        "C〜M はマーカー数（全 125 個に対する %）。† は参照配列との比較が探索的な種。"
        "削減数・削減率は同じ種・同じ手法の全出力を基準とする。",
        "### 全出力", detail(full_ok, True), "### 代表・最長配列", detail(chosen, True, True),
        "## 一部の手法のみ完了した種（集計外）",
        f"{SPECIES[PARTIAL]}（{PARTIAL}†）の未採点は {missing}。"
        f"RNA-Bloom のジョブ {JOB} は受領待ちで、Mintx 代表も未取得。",
        "### 全出力", detail(full_ok, False), "### 最長配列", detail(chosen, False, True)]
    return "\n\n".join(blocks)


def write_tsv(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, p.FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return dict(tsv_sha256=sha(path), status_counts=Counter(x["status"] for x in rows),
                marker_calls=sum(int(x["n"]) for x in rows if x["status"] == "ok"))


def write(work, old, full, selected, data):
    runs, _, _ = compare(full, selected)
    require(tuple(runs) == r.RUNS and len(full) == 24 and len(selected) == 18, "incomplete release")
    _, _, base = previous(old)
    common = {k: base[k] for k in (
        "campaign", "version", "source_commit", "source_sha256", "package_sha256", "contract_sha256",
        "owner_sha256", "first_35_receipts_sha256", "mount_sha256", "lock_sha256", "estimator", "lineage",
        "lineage_url", "lineage_md5", "lineage_date", "lineage_sha256", "n")}
    common.update(asof=ASOF, matched_runs=runs,
                  files=base["files"]+["bench/phase1_longest.py", "bench/test_phase1_longest.py",
                                       "docs/evidence/phase1_longest.tsv", "docs/evidence/phase1_longest.json"],
                  cutoff=dict(limit=41, archived=40, pending=NEXT, job=JOB, snapshot_sha256=SNAPSHOT),
                  previous=dict(commit="deef491b", asof=r.ASOF, json_sha256=PREVIOUS,
                                tsv_sha256=base["tsv_sha256"], full_binary_sha256=base["binary_sha256"],
                                representative_binary_sha256=r.read(old/"phase1_representatives.json")["binary_sha256"]),
                  binary_sha256=data["binary_sha256"], species=SPECIES,
                  commands=["cargo build --release --locked --offline --bin mintx -j 2",
                            "mintx db ensure completeness --lineage <archive> --db-dir <db> --no-auto-download-db",
                            "make -C <minimap2-2.31> -j2 aarch64=1",
                            "python3 -BS bench/phase1_longest.py <work> <minimap2> <previous/docs/evidence>",
                            "mintx completeness -i <fa> --lineage <archive> --db-dir <db> --no-auto-download-db "
                            "--genetic-code <1|6> -t 4 -o <summary> --marker-out <markers>",
                            "python3 -BS -m unittest discover -s bench -p 'test_phase1_*.py'",
                            "cargo test --release --locked --offline --test cli_completeness -j 2 -- --test-threads=2"])
    main = dict(**common, **write_tsv(work/"phase1_completeness.tsv", full),
                assembler_version=base["assembler_version"], assembler_sha256=base["assembler_sha256"],
                qc={k: x["qc"] for k, x in data["inputs"].items()}, new_full=data["new_full"],
                aggregation=base["aggregation"],
                evidence="18 full successes reused unchanged after checking pinned TSV, receipts and QC. "
                         "Only new_full uses the new local binary. Verified archive reports and FASTAs for "
                         "the 4 new full scores and all 12 longest parents. Rice .1, all other runs .3.")
    (work/"phase1_completeness.json").write_bytes(plan.encode(main))
    extra = dict(**common, **write_tsv(work/"phase1_longest.tsv", selected),
                 parent_tsv_sha256=main["tsv_sha256"], representatives=base["representatives"],
                 minimap2=r.MM, minimap2_sha256=data["minimap2_sha256"], minimap2_source_sha256=MM_SOURCE,
                 alignments=["minimap2 -x asm5 -c --secondary=yes -N 20 -t 4 <rna.fna.gz> <fa>",
                             "minimap2 -x splice:hq -u b -C5 -c --secondary=yes -N 20 -t 4 <genomic.fna.gz> <fa>"],
                 worker="phase1_worker.euk_metrics", inputs=data["inputs"], subsets=data["subsets"],
                 aggregation=dict(totals=p.TOTALS, equal_species_means=MEANS,
                                  reduction="100 * sum(parent records - selected records) / sum(parent records)"),
                 evidence="5 graph representatives reused unchanged from deef491b. Only the 12 longest subsets use the new "
                          "local binaries. Longest nucleotide sequence per terminal rnaSPAdes gN or TransLiG "
                          "Graph_N proxy, numeric IDs retained separately. First wins ties, original record order. "
                          "No read remap or resources for longest. Native full-mode recount on each subset.")
    (work/"phase1_longest.json").write_bytes(plan.encode(extra))
    before, _, after = (plan.ROOT/p.FILES[2]).read_text().split("<!-- results -->")
    (work/"phase1_completeness.md").write_text(before+"<!-- results -->\n"+tables(full, selected)
                                              +"\n<!-- results -->"+after)
    print(ASOF, "full", dict(main["status_counts"]), "selected", dict(extra["status_counts"]), "matched", len(runs))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="private scratch with scorer, lineage and mm.tar.gz")
    parser.add_argument("minimap2", type=Path)
    parser.add_argument("previous", type=Path, help="deef491b docs/evidence directory")
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    old = args.previous.resolve(strict=True)
    require(not work.is_relative_to(plan.ROOT) and work != old, "use private scratch outside the project")
    write(work, old, *measure(work, args.minimap2.resolve(strict=True), old))
