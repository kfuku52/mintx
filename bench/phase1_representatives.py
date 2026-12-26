"""Paired graph selection replay. The standalone CLI targets the 16:38 JST release."""
import argparse
import csv
import json
from pathlib import Path
import shlex
import shutil
import subprocess as sp
import sys
import tarfile
import tempfile
import time

import phase1_completeness as p
from phase1_completeness import campaign, plan, require, sha

RUNS = (p.RICE, "SRR8306012", "SRR9945457", p.CILIATE, "SRR31059543")
ASOF = "2026-12-25T16:38:11+09:00"
BASE = "f3e47925bbc89cbe6097e757b81a73edbd2546611eda59598c3a3ff06e3efb04"
PANEL = "mintx-panel-20261222.57ymyxGT"
MM = "2.31-r1302"
OPTIONS = "assemble --threads 4 --organism eukaryote --high-depth auto --fragment-storage auto".split()
OUT = "/bench/result/tmp/assembler-work/mintx-v3/mintx-v3"
ARCHIVED = ["/bench/mintx", *OPTIONS, "--scratch-dir", "/bench/tmp",
            "-1", "/bench/reads/5000000_1.fq", "-2", "/bench/reads/5000000_2.fq",
            "-o", OUT+".fa", "--report", OUT+".report.tsv", "--component-confidence", OUT+".confidence.tsv"]


def read(path):
    return json.loads(path.read_bytes())


def parents(evidence=p.EVIDENCE):
    path = evidence/"phase1_completeness.tsv"
    with path.open() as stream:
        rows = [r for r in csv.DictReader(stream, delimiter="\t") if r["tool"] != p.REP]
    data = "\t".join(p.FIELDS)+"\n" + "".join("\t".join(r[k] for k in p.FIELDS)+"\n" for r in rows)
    info = read(path.with_suffix(".json"))
    require(p.digest(data.encode()) == BASE and info["asof"] == ASOF and info["tsv_sha256"] == sha(path)
            and info["source_sha256"] == p.SOURCE and info["package_sha256"] == campaign.PACKAGE,
            "wrong 16:38 release")
    return rows, info


def supplement(receipts, unit, info):
    record = receipts[unit]
    p.store.validate(record["meta"], campaign.RUN, campaign.PACKAGE, unit)
    call = f"archive(ARCHIVE/{campaign.RUN!r}, {record!r}, None, True)"
    data = p.remote("benchmark-storage", p.archive, call, [p.mount, p.verify_zip])
    head, data = data.split(b"\n", 1)
    h = json.loads(head)
    raw, extra = data[:h["size"]], data[h["size"]:]
    require(h["mount"] == info["mount_sha256"] and p.digest(raw) == h["report_sha256"]
            and p.digest(extra) == h["extra_sha256"], "archive transfer")
    return json.loads(raw), h, extra


def eligible_targets(receipts, run, info, dest, *, new=False):
    qc_report, h, eligible = supplement(receipts, "qc-"+run, info)
    qc = p.inputs(run, qc_report, h)
    ids = json.loads(eligible)
    require(qc_report["status"] == "ok" and (run not in info["qc"] if new else qc[0] == info["qc"][run])
            and len(ids) == qc[1]
            and all(isinstance(key, str) and key for key in ids)
            and ids == sorted(set(ids)) and h["extra_sha256"] == qc_report["expression"]["eligible_sha256"],
            "QC targets")
    (dest/"eligible.json").write_bytes(eligible)
    h["expression"] = qc_report["expression"]
    return qc, h


def organism_args(args, run):
    return [p.SAMPLES[run]["organism"] if arg == "eukaryote" else arg for arg in args]


def verify_parent(receipts, row, info, dest, *, qc=None):
    run = row["run"]
    unit = p.unit_for(run, "mintx-v3")
    if qc is None:
        qc, _ = eligible_targets(receipts, run, info, dest)
    report, h, commands = supplement(receipts, unit, info)
    rec = receipts[unit]
    verify = p.original if run in p.PANEL else p.verified_trial
    original = verify(run, "mintx-v3", report, h, qc)
    require(all(str(v) == str(row[k]) for k, v in original.items()) and
            (row["zip_sha256"], row["report_sha256"], row["receipt_sha256"], row["job"]) ==
            (rec["meta"]["sha256"], h["report_sha256"], campaign.digest(rec), rec["meta"]["identity"]["job"]),
            "changed parent")
    cmd, = json.loads(commands)
    require(cmd["command"] == report["metrics"]["command"]
            and shlex.split(cmd["command"]) == organism_args(ARCHIVED, run)
            and cmd["assembly_sha256"] == row["assembly_sha256"] and report["versions"]["minimap2"][1] == MM,
            "frozen parameters")
    return report, h["extra_sha256"]


def sample(worker, raw, qc, dest):
    # Passing population size is authenticated by the archived QC report. One
    # ordered draw per spot, exactly as in prepare(), including nested 1M.
    require([sha(f) for f in raw] == [m["sha256"] for m in qc["raw"]], "raw input")
    mates = [dest/f"{plan.TARGET}_{i}.fq" for i in (1, 2)]
    if not dest.exists():
        worker.sampler.write_nested(worker.sampler.pairs(raw), 2, qc["passing"], dest,
                                    plan.SMALL, plan.TARGET, plan.SEED, True, {})
    require(read(dest/"qc.json")["samples"] == qc["samples"] and
            all([sha(dest/f"{size}_{i}.fq") for i in (1, 2)] == qc["samples"][str(size)]["sha256"]
                for size in (plan.SMALL, plan.TARGET)), "nested pair digests")
    return mates


def fasta(path):
    records = {}
    raw = path.read_bytes()
    require(raw.startswith(b">") and raw.endswith(b"\n"), "invalid FASTA")
    for record in raw.split(b">")[1:]:
        header, _, body = record.partition(b"\n")
        key = header.split()[0].decode("ascii")
        length = len(body.replace(b"\n", b""))
        require(length and key not in records, "empty or duplicate record")
        records[key] = (length, record)
    return records


def subset(full, reps, mapping, expected, count):
    require(sha(full) == expected, "primary FASTA differs from archive")
    parent, selected = fasta(full), fasta(reps)
    require(len(parent) == count and list(selected) == [k for k in parent if k in selected]
            and all(parent[k] == v for k, v in selected.items()), "not an exact ordered subset")
    with mapping.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        for key, row in zip(parent, rows, strict=True):
            target = row["representative"]
            require(key == row["transcript"] and int(row["length"]) == parent[key][0]
                    and target in selected and (key == target) == (key in selected), "bad representative map")
    return len(selected)


def build(src, target):
    sp.run(["cargo", "build", "--release", "--locked", "--offline", "--bin", "mintx",
            "-j", "2", "--target-dir", target], cwd=src, check=True)
    binary = target/"release/mintx"
    require(sp.check_output([binary, "--version"]).strip() == b"mintx 0.3.11", "assembler release")
    return binary


def isolated_binary(work):
    # Keep code 1 (including ATG starts) in inference. Only the final select()
    # call sees code 6. Never patch either the checked-out or the extracted tree.
    with tempfile.TemporaryDirectory(dir=work) as temp:
        src = Path(temp)/"src"
        shutil.copytree(work/"pkg", src)
        path = src/"crates/mintx-v3/src/lib.rs"
        old = ("representatives::select(\n            &graph,\n"
               "            &assembly.transcripts,\n            config.genetic_code,")
        data = path.read_text()
        require(data.count(old) == 1, "selection site")
        new = old.replace("config.genetic_code", "representatives::GeneticCode::Ciliate")
        path.write_text(data.replace(old, new))
        return build(src, work/"asm6"), sha(path)


def generate(work, dest, mates, run):
    """Bind reusable local replay files to the executable, arguments and exact input pair."""
    binary = work/"asm/release/mintx"
    full, reps, mapping = dest/"full.fa", dest/"rep.fa", dest/"map.tsv"
    cmd = [*organism_args(OPTIONS, run), "--scratch-dir", dest, "-1", mates[0], "-2", mates[1], "-o", full,
           "--report", dest/"report.tsv", "--component-confidence", dest/"confidence.tsv",
           "--representatives", reps, "--representative-map", mapping]
    diag = {}
    if run == p.CILIATE:
        # This negative control is never a source of reported representatives.
        sp.run([binary, *cmd, "--genetic-code", "6", "--orf-starts", "atg"], check=True)
        diag["global_code6_primary_sha256"] = sha(full)
        binary, diag["selection_only_lib_sha256"] = isolated_binary(work)
    if run in p.BACTERIA:
        cmd.extend(["--genetic-code", "11"])
    cache = dest/"replay.key"
    outputs = [full, reps, mapping, dest/"report.tsv", dest/"confidence.tsv"]
    key = [sha(binary), list(map(str, cmd)), list(map(sha, mates))]
    if not (run != p.CILIATE and cache.is_file() and all(f.is_file() for f in outputs)
            and cache.read_bytes() == plan.encode(key + [list(map(sha, outputs))])):
        sp.run([binary, *cmd], check=True)
        cache.write_bytes(plan.encode(key + [list(map(sha, outputs))]))
    return binary, diag


def assemble(work, dest, mates, row):
    binary, diag = generate(work, dest, mates, row["run"])
    if row["run"] == p.CILIATE:
        require(diag["global_code6_primary_sha256"] != row["assembly_sha256"], "unexpected code 6 control")
    full, reps, mapping = dest/"full.fa", dest/"rep.fa", dest/"map.tsv"
    n = subset(full, reps, mapping, row["assembly_sha256"], int(row["records"]))
    with (dest/"report.tsv").open() as stream:
        stats = dict(csv.reader(stream, delimiter="\t"))
    code = "11" if row["run"] in p.BACTERIA else "1"
    require(int(stats["representative_records"]) == n and stats["genetic_code"] == code
            and stats["orf_starts"] == ("table" if code == "11" else "atg"),
            "selection report")
    return dict(primary_sha256=sha(full), assembly_sha256=sha(reps), map_sha256=sha(mapping),
                records=n, assembler_sha256=sha(binary), **diag)


def tally(lines, expected):
    primary = proper = 0
    for line in lines:
        if line.startswith(b"@"):
            continue
        flag = int(line.split(b"\t", 2)[1])
        if flag & (0x100 | 0x200 | 0x800):
            continue
        primary += 1
        if (flag & 3) == 3 and not (flag & 4):
            proper += 1
    require(primary == expected, "incomplete primary read remap")
    return proper


def remap(mm, fa, mates):
    cmd = [mm, "-ax", "sr", "-t", "3", fa, *mates]
    key = [list(map(str, cmd)), list(map(sha, [mm, fa, *mates])), 2*plan.TARGET]
    cache = fa.with_suffix(".remap.json")
    if cache.is_file():
        saved = read(cache)
        count = saved["proper"]
        if saved["sha256"] == p.digest(plan.encode([key, count])) and 0 <= count <= 2*plan.TARGET:
            return count
    with sp.Popen(cmd, stdout=sp.PIPE) as proc:
        with proc.stdout:
            count = tally(proc.stdout, 2*plan.TARGET)
        require(proc.wait() == 0, "remap failed")
    cache.write_bytes(plan.encode(dict(proper=count, sha256=p.digest(plan.encode([key, count])))))
    return count


def download(remote, dest, expected):
    if dest.is_file() and sha(dest) == expected:
        return
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        part = Path(tmp)/"transfer"
        with sp.Popen([*p.SSH, "benchmark-compute", "cat ~/benchmark_work/"+shlex.quote(remote)],
                      stdout=sp.PIPE) as proc, proc.stdout, part.open("xb") as out:
            while True:
                start = time.monotonic()
                block = proc.stdout.read(256*1024)
                if not block:
                    break
                out.write(block)
                time.sleep(max(0, len(block)/(19*2**20) - (time.monotonic()-start)))
            require(proc.wait() == 0, "input transfer failed")
        require(sha(part) == expected, "panel digest "+dest.name)
        part.replace(dest)


def references(work, run):
    row = p.SAMPLES[run]
    ref = read(work/"pkg"/plan.REFERENCES)["samples"][row["position"]-1]
    require(ref["run"] == run and ref["reference"]["assembly"] == row["accession"]
            and p.digest(plan.encode(ref["annotation"])) == row["index_sha256"], "reference")
    hashes = {}
    if run in p.BACTERIA:
        hashes["cds.bed"] = ref["annotation"]["bed_sha256"]
        download(f"{PANEL}/index/{row['position']}/cds.bed", work/run/"cds.bed", hashes["cds.bed"])
    for name in (("genomic.fna.gz",) if run in p.BACTERIA else ("rna.fna.gz", "genomic.fna.gz")):
        hashes[name] = ref["reference"]["inputs"][name]["sha256"]
        download(f"{PANEL}/refs/{row['accession']}/{name}", work/run/name, hashes[name])
    return hashes


def alignment(worker, mm, fa):
    dest = fa.parent
    lengths = [len(seq) for _, _, seq in worker.ev.read_fasta(fa)]
    n = len(lengths)
    with tempfile.TemporaryDirectory(dir=dest) as tmp:
        rna, genome = Path(tmp)/"rna.paf", Path(tmp)/"genome.paf"
        for ref, options, out in [("rna", worker.ev.REFERENCE_ALIGNMENT_OPTIONS, rna),
                                  ("genomic", worker.ev.GENOME_ALIGNMENT_OPTIONS, genome)]:
            worker.redirect([mm, *options, "-t", "4", dest/(ref+".fna.gz"), fa], out)
        metrics = worker.euk_metrics(rna, genome, set(read(dest/"eligible.json")), n)
        return dict(metrics, records=n, bases=sum(lengths), n50=worker.ev.nx(lengths, .5),
                    short=sum(k < 300 for k in lengths),
                    rna_paf_sha256=sha(rna), genome_paf_sha256=sha(genome))


def with_remap(metrics, proper):
    return dict(metrics, properly_paired=proper, properly_paired_fraction=proper/(2*plan.TARGET))


def marker_calls(work, dest, parent, asm):
    scorer = p.scorer(work)
    calls = []
    for name, data in [("full", parent), ("rep", asm)]:
        row = dict(run=parent["run"], assembly_sha256=data["assembly_sha256"], records=int(data["records"]))
        calls.append(p.score(work, *scorer, dest/(name+".fa"), row))
        if name == "full":
            require(all(str(v) == parent[k] for k, v in row.items()), "parent native score changed")
    return row, transitions(*calls)


def transitions(before, after):
    require(before.keys() == after.keys(), "unpaired markers")
    changes = {}
    lost = 0
    for key in sorted(before):
        a, b = before[key], after[key]
        if a != b:
            changes.setdefault(a+"_to_"+b, []).append(key)
            lost += a in ("S", "D") and b in ("F", "M")
    return dict(changed_markers=changes, D_to_S=len(changes.get("D_to_S", [])), complete_lost=lost)


def package(work):
    archive = work/"code.tgz"
    download(campaign.RUN+"/code.tgz", archive, campaign.PACKAGE)
    root = work/"pkg"
    with tarfile.open(archive) as tf:
        for m in tf:
            require((m.isfile() or m.isdir()) and not Path(m.name).is_absolute()
                    and ".." not in Path(m.name).parts, "unsafe archive member")
        tf.extractall(root, filter="data")
    require(sha(root/"plan.json") == p.LOCK_SHA == sha(plan.LOCK)
            and sha(root/"bench/phase1_plan.py") == sha(Path(plan.__file__)), "different frozen plan")
    sys.path.insert(0, str(root/"bench"))
    import phase1_worker
    return phase1_worker


def result(work, dest, parent, report, cmd_hash, ref_hashes, asm, measured):
    # PAF byte identity is reported separately from equality of all measures.
    original = report["quality"]
    fields = ("rna_paf_sha256", "genome_paf_sha256")
    full, rep = measured
    require(full.keys() == original.keys() and all(full[k] == original[k] for k in original if k not in fields),
            "local full recovery, chimera or remap differs")
    require(sha(dest/"eligible.json") == report["expression"]["eligible_sha256"] and
            subset(dest/"full.fa", dest/"rep.fa", dest/"map.tsv", parent["assembly_sha256"],
                   int(parent["records"])) == asm["records"] == rep["records"] and
            sha(dest/"map.tsv") == asm["map_sha256"] and sha(dest/"rep.fa") == asm["assembly_sha256"]
            and asm["primary_sha256"] == parent["assembly_sha256"], "replay changed")
    row, changes = marker_calls(work, dest, parent, asm)
    row.update(p.quality_fields(rep, int(parent["targets"])), trial=parent["trial"], tool=p.REP,
               status="ok", reference_comparison=parent["reference_comparison"])
    evidence = dict(run=row["run"], trial=int(row["trial"]), parent_assembly_sha256=parent["assembly_sha256"],
                    selection_code=row["genetic_code"], selection_starts="ATG",
                    **asm, commands_sha256=cmd_hash, eligible_sha256=sha(dest/"eligible.json"),
                    mates_sha256=report["qc"]["samples"][str(plan.TARGET)]["sha256"],
                    references=ref_hashes, full_quality_equal=True, full_paf_equal={k: full[k] == original[k] for k in fields},
                    full_marker_sha256=parent["marker_sha256"], marker_sha256=row["marker_sha256"],
                    matches_95=rep["bi95"]["one_to_one"], **{k: rep[k] for k in fields}, **changes)
    return row, evidence


def publish(work, mm, pairs):
    rows, info = parents()
    require(tuple(pairs) == RUNS and sp.check_output([mm, "--version"]).strip() == MM.encode(), "incomplete replay")
    combined = []
    for row in rows:
        combined.append(row)
        if row["tool"] == "mintx-v3":
            combined.append(pairs[row["run"]][0])
    extra_files = ["bench/phase1_representatives.py", "bench/test_phase1_representatives.py",
                   "docs/evidence/phase1_representatives.json"]
    commands = [
        "cargo build --release --locked --offline --bin mintx -j 2 --target-dir <target>",
        "make -C <minimap2-2.31> -j2 aarch64=1",
        "mintx "+" ".join(OPTIONS)+" --scratch-dir <tmp> -1 <mate1> -2 <mate2> -o <full.fa> "
        "--report <report.tsv> --component-confidence <confidence.tsv> "
        "--representatives <rep.fa> --representative-map <map.tsv>",
        "minimap2 -x asm5 -c --secondary=yes -N 20 -t 4 <rna.fna.gz> <fa>",
        "minimap2 -x splice:hq -u b -C5 -c --secondary=yes -N 20 -t 4 <genomic.fna.gz> <fa>",
        "minimap2 -ax sr -t 3 <fa> <mate1> <mate2>",
        "mintx completeness -i <fa> --lineage <archive> --db-dir <db> --no-auto-download-db "
        "--genetic-code <1|6> -t 4 -o <summary> --marker-out <markers>",
        "python3 -BS bench/phase1_representatives.py <work> <minimap2>",
        "python3 -BS -m unittest discover -s bench -p test_phase1_representatives.py"]
    evidence = dict(campaign=campaign.RUN, files=p.FILES+extra_files, asof=ASOF, version=p.VERSION,
                    parent_tsv_sha256=BASE, package_sha256=campaign.PACKAGE, assembler_version="0.3.11",
                    source_sha256=p.SOURCE, binary_sha256=sha(work/"target/release/mintx"),
                    minimap2=MM, minimap2_sha256=sha(mm), lineage_sha256=p.LINEAGE_SHA,
                    minimap2_source_sha256="bff334a0e4512644e2f3e29944aeec408f49450f4f74dc39fe89e5273869255b",
                    assembly_code=1, tetrahymena=dict(
                        rejected_options="--genetic-code 6 --orf-starts atg",
                        file="crates/mintx-v3/src/lib.rs",
                        change="Only in representatives::select replace config.genetic_code with "
                               "representatives::GeneticCode::Ciliate. Keep default ATG starts."),
                    commands=commands, runs=[e for _, e in pairs.values()],
                    evidence="Verified selected commands and QC. Exact 5M mate, primary FASTA, native summary "
                    "and marker hashes. Unique ordered whole-record subsets and complete self-map checks. "
                    "Frozen phase1_worker.euk_metrics, QC-passed primary SAM flags / 10000000. "
                    "Independent native recount on both FASTAs. Only changed marker IDs listed.")
    (work/"phase1_representatives.json").write_bytes(plan.encode(evidence))
    p.write_results(work, combined, {k: info[k] for k in ("asof", "binary_sha256", "mount_sha256", "qc")}, evidence)


def sampled_mates(root, worker, run, report):
    dest = root/run
    raw = []
    for i, mate in enumerate(p.SAMPLES[run]["raw"], 1):
        path = dest/f"{run}_{i}.fastq.gz"
        download(f"{PANEL}/data/{path.name}", path, mate["sha256"])
        raw.append(path)
    return sample(worker, raw, report["qc"], dest/"reads")


def replay(work, root, worker, mm, parent, report, cmd_hash, ref_hashes):
    run = parent["run"]
    dest = root/run
    mates = sampled_mates(root, worker, run, report)
    asm = assemble(root, dest, mates, parent)
    measured = [with_remap(alignment(worker, mm, fa), remap(mm, fa, mates))
                for fa in (dest/"full.fa", dest/"rep.fa")]
    require(all(sha(dest/name) == value for name, value in ref_hashes.items())
            and list(map(sha, mates)) == report["qc"]["samples"][str(plan.TARGET)]["sha256"],
            "changed alignment inputs")
    return result(work, dest, parent, report, cmd_hash, ref_hashes, asm, measured)


def refresh(work, mm):
    rows, info = parents()
    require(not work.is_relative_to(plan.ROOT) and sp.check_output([mm, "--version"]).strip() == MM.encode(),
            "use private scratch and minimap2 "+MM)
    receipts = p.snapshot(limit=36)["receipts"]  # 18 controls, then exactly 18 published trials
    pairs = {}
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        root = Path(tmp)
        worker = package(root)
        build(root/"pkg", root/"asm")
        for parent in rows:
            if parent["tool"] != "mintx-v3":
                continue
            run = parent["run"]
            print("replay", run, flush=True)
            dest = root/run
            dest.mkdir()
            report, cmd_hash = verify_parent(receipts, parent, info, dest)
            ref_hashes = references(root, run)
            pairs[run] = replay(work, root, worker, mm, parent, report, cmd_hash, ref_hashes)
            shutil.rmtree(dest)
    publish(work, mm, pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path, help="private work with pinned release scorer and lineage")
    parser.add_argument("minimap2", type=Path)
    args = parser.parse_args()
    refresh(args.work.resolve(strict=True), args.minimap2.resolve(strict=True))
