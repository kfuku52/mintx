"""Run inside the private node workspace. Only result/ goes to the archive."""
import collections
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess as sp
import sys

import evaluate_real_rnaseq_assemblies as ev
import one_to_one_recovery as oto
import prokaryotic_recovery as pro
import sample_nested_pairs as sampler
from phase1_plan import (IMAGE, REFERENCES, ROOT, RUNNER, SEED, SMALL, TARGET, TOOLS,
                         digest, encode, require, sha)


def read(path):
    return json.loads(Path(path).read_bytes())


def save(path, obj):
    with Path(path).open("xb") as f:
        f.write(encode(obj))


def checked_pairs(files, counts, seen):
    # A FASTQ spot identifier is the sampling unit. Equal biological sequences
    # from distinct spots are retained. Never pad, deduplicate or combine runs.
    for a, b in sampler.pairs(files):
        if seen is not None:
            require(a[0] not in seen, "duplicate spot identifier")
            seen.add(a[0])
        passed = True
        for mate in (a, b):
            header, _, _, quality = mate[2].splitlines()
            fields = header.split()
            if len(fields) > 1 and fields[1].startswith((b"1:", b"2:")):
                flag = fields[1].split(b":")[1]
                require(flag in (b"Y", b"N"), "unknown filter flag")
                passed &= flag == b"N"
            require(quality.isascii() and min(quality) >= 33 and max(quality) <= 126, "invalid Phred+33")
        counts["total"] += 1
        if passed:
            counts["passing"] += 1
            yield a, b


def prepare(files, row, out, small=SMALL, target=TARGET):
    require(len(files) == len(row["raw"]) == 2, "expected one PE run")
    for path, mate in zip(files, row["raw"]):
        require(path.stat().st_size == mate["bytes"] and sha(path) == mate["sha256"]
                and sampler.digest(path, "md5") == mate["md5"], "raw mate identity")
    counts = collections.Counter(total=0, passing=0)
    lengths = [collections.Counter(), collections.Counter()]
    for a, b in checked_pairs(files, counts, set()):
        lengths[0][str(a[1])] += 1
        lengths[1][str(b[1])] += 1
    result = dict(run=row["run"], raw=row["raw"], seed=SEED, lengths=lengths, **counts)
    n = counts["passing"]
    result["shortfall"] = max(0, target - n)
    if n < target:
        return dict(result, status="shortfall")
    prior = row["prior_qc"]
    if n != counts["total"] or n != prior["pairs"] or lengths != prior["lengths"]:
        return dict(result, status="population_changed")
    sampler.write_nested(checked_pairs(files, collections.Counter(), None), 2, n,
                         out, small, target, SEED, True, result)
    qc = read(out / "qc.json")
    require(qc["samples"][str(small)] == prior["samples"][str(small)], "nested 1M mismatch")
    return dict(qc, status="ok")


def stage(panel, row, ref, batch):
    """Read only this run's frozen dependencies at bounded bandwidth."""
    def copy(src, dest, expected):
        dest.parent.mkdir(parents=True, exist_ok=True)
        require(not dest.exists(), "refuse staging collision")
        sp.run(["rsync", "-L", "--bwlimit=20480", src, dest], check=True)
        require(sha(dest) == expected, "staging digest " + dest.name)

    for i, raw in enumerate(row["raw"], 1):
        name = row["run"] + f"_{i}.fastq.gz"
        copy(panel/"data"/name, Path(f"raw{i}.gz"), raw["sha256"])
    d = panel/"index"/str(row["position"])
    index = ref["annotation"]
    euk = row["organism"] == "eukaryote"
    qc = batch.parent / ("qc-" + row["run"])
    if euk and batch != qc:
        # The controller passes the verified QC fingerprint to prepare.
        with (qc/"eligible.json").open("rb") as src, Path("eligible.json").open("xb") as dst:
            shutil.copyfileobj(src, dst)
    else:
        for name, checksum in index["index"].items():
            require(not Path(name).is_absolute() and ".." not in Path(name).parts, "invalid index path")
            copy(d/name, Path("db")/name, checksum)
        name, key = ("nuclear.txt", "nuclear_sha256") if euk else ("cds.bed", "bed_sha256")
        copy(d/name, Path("db")/name, index[key])
    if batch == qc:
        return
    for name in (["genomic.fna.gz", "rna.fna.gz"] if euk else ["genomic.fna.gz"]):
        copy(panel/"refs"/row["accession"]/name, Path(name), ref["reference"]["inputs"][name]["sha256"])


def redirect(cmd, path):
    with Path(path).open("xb") as out:
        sp.run(cmd, check=True, stdout=out)


def expression(row, ref, mates):
    if row["organism"] == "eukaryote":
        sp.run(["salmon", "quant", "-i", "db/idx", "-l", "A", "-p", "4",
                "-1", mates[0], "-2", mates[1], "-o", "quant"], check=True)
        eligible = ev.read_expressed_transcripts(Path("quant/quant.sf"))
        eligible &= set(Path("db/nuclear.txt").read_text().split())
        meta = read("quant/aux_info/meta_info.json")
        info = dict(library_types=meta["library_types"], percent_mapped=meta["percent_mapped"])
    else:
        redirect(["minimap2", "-ax", "sr", "-t", "3", "db/genome.mmi", *mates], "raw.sam")
        for args in (["view", "-b", "-F", "2308", "-o", "primary.bam", "raw.sam"],
                     ["sort", "-@", "3", "-o", "all.bam", "primary.bam"],
                     ["view", "-b", "-e", "mapq >= 20 && mapq < 255", "-o", "unique.bam", "all.bam"]):
            sp.run(["samtools", *args], check=True)
        redirect(["samtools", "depth", "all.bam", "unique.bam"], "depth.tsv")
        features, spans = pro.read_cds(Path("db/cds.bed"), ref["annotation"]["circular"], {})
        eligible, ambiguous = pro.eligible(features, spans, Path("depth.tsv"))
        info = dict(ambiguous=ambiguous, short_cds=sum(n < 300 for n in eligible.values()),
                    depth_sha256=sha("depth.tsv"))
    require(eligible, "empty expression denominator")
    save("eligible.json", sorted(eligible))
    return dict(info, eligible=len(eligible), eligible_sha256=sha("eligible.json"))


def euk_metrics(paf, genome, eligible, n):
    metrics = oto.summarize(paf, eligible)
    covered = set()
    for h in ev.parse_paf(paf):
        if (h["target"] in eligible and h["identity"] >= .95 and h["block"] >= 100 and
                10 * (h["qend"] - h["qstart"]) >= 9 * h["qlen"]):
            covered.add(h["query"])
    # Every query with a bilateral hit is in covered, including unmatched ties.
    metrics["partial"] = len(covered) - metrics["bi90"]["queries"]
    for cutoff in ("bi90", "bi95"):
        m = metrics[cutoff]
        count = m["one_to_one"]
        m.update(f1_percent=200*count/(n+len(eligible)), precision=count/n,
                 recall=count/len(eligible))
    metrics.update(ev.chimera_metrics(genome, n))
    return metrics


def score(fa, row, ref, mates, directory):
    lengths = [len(seq) for _, _, seq in ev.read_fasta(fa)]
    n = len(lengths)
    require(n and min(lengths) > 0, "empty assembly")
    stats = dict(records=n, bases=sum(lengths), n50=ev.nx(lengths, .5),
                 short=sum(k < 300 for k in lengths))
    genome = directory/"genome.paf"
    eligible = set(read("eligible.json"))
    if row["organism"] == "eukaryote":
        paf = directory/"rna.paf"
        redirect(["minimap2", *ev.REFERENCE_ALIGNMENT_OPTIONS, "-t", "4", "rna.fna.gz", fa], paf)
        redirect(["minimap2", *ev.GENOME_ALIGNMENT_OPTIONS, "-t", "4", "genomic.fna.gz", fa], genome)
        stats.update(euk_metrics(paf, genome, eligible, n), rna_paf_sha256=sha(paf))
    else:
        redirect(["minimap2", "-x", "asm5", "-c", "--eqx", "-t", "4", "genomic.fna.gz", fa], genome)
        details = pro.score(fa, Path("db/cds.bed"), Path("depth.tsv"), genome,
                            ref["annotation"]["circular"])
        require(details["eligible"] == len(eligible), "CDS denominator")
        feats, _ = pro.read_cds(Path("db/cds.bed"), ref["annotation"]["circular"], {})
        short_hits = sum(sum(b-a for _, a, b in feats[key]) < 300 for key in details["recovered_ids"])
        stats.update({k: v for k, v in details.items() if not k.endswith("_ids")},
                     short_cds_recovered=short_hits, partial=None)
    sam = directory/"mapped.sam"
    redirect(["minimap2", "-ax", "sr", "-t", "3", fa, *mates], sam)
    flags = json.loads(sp.check_output(["samtools", "flagstat", "-O", "json", sam]))["QC-passed reads"]
    require(flags["primary"] == 2*TARGET, "incomplete remap")
    stats.update(genome_paf_sha256=sha(genome), properly_paired=flags["properly paired"],
                 properly_paired_fraction=flags["properly paired"]/(2*TARGET))
    return stats


def tools(plan):
    versions = {}
    for name in ("minimap2", "samtools", "salmon"):
        exe = shutil.which(name)
        versions[name] = [sha(exe), sp.check_output([exe, "--version"]).decode(errors="replace").splitlines()[0]]
    for tool, path in [("rnaspades", "/opt/conda/bin/rnaspades.py"), ("rnabloom", "/opt/conda/bin/rnabloom"),
                       ("translig", "tl/TransLiG")]:
        require(sha(path) == plan["external"][tool]["sha256"], tool + " changed")
    versions["tl_tree"] = digest(encode({str(p): sha(p) for p in sorted(Path("tl").rglob("*")) if p.is_file()}))
    versions["mintx-v3"] = [sha("mintx"), sp.check_output(["./mintx", "--version"], text=True).strip()]
    require(versions["mintx-v3"][1] == "mintx 0.3.11", "release version")
    return versions


def assemble(plan, row, ref, tool, trial, mates, qc):
    result = Path("result")
    scratch = Path(f"trial-{trial}")
    scratch.mkdir()
    require(tool in TOOLS and trial in range(4), "unexpected condition")
    args = [sys.executable, ROOT/RUNNER, "--root", result, "--tools", tool,
            "--mintx-bin", "mintx", "--tool-bin-dir", "/opt/conda/bin",
            "--threads", "4", "--memory-gb", "12", "--min-free-gb", "3",
            "--rnabloom-rcr", "--organism", row["organism"], "--high-depth", "auto",
            "--fragment-storage", "auto", "--scratch-dir", "tmp",
            "--timeout-minutes", str(plan["tool_minutes"]),
            "--translig-bin", "tl/TransLiG", "--left", mates[0], "--right", mates[1]]
    rc = sp.run(args).returncode
    with (result/"metrics/assembler_resources.tsv").open() as f:
        metrics, = csv.DictReader(f, delimiter="\t")
    expected = plan["external"].get(tool, dict(sha256=sha("mintx"), version="mintx 0.3.11"))
    require(metrics["tool"] == tool and metrics["tool_sha256"] == expected["sha256"] and
            metrics["version"] == expected["version"] and metrics["runner_sha256"] == plan["hashes"][RUNNER]
            and [metrics[k+"_sha256"] for k in ("left", "right")] ==
            qc["samples"][str(TARGET)]["sha256"] == list(map(sha, mates)), "trial provenance")
    status = metrics["status"]
    require((rc, status) in [(0, "ok"), (1, "failed"), (1, "timeout")], "runner exit mismatch")
    record = dict(status=status, trial=trial, warmup=trial == 0, metrics=metrics)
    if status == "ok":
        fa = result/"assemblies"/(tool+".fa")
        require(sha(fa) == metrics["assembly_sha256"] and fa.stat().st_size, "FASTA identity")
        if trial:
            record["quality"] = score(fa, row, ref, mates, scratch)
    return record


def check_mounts(text):
    mounts = {}
    for line in text.splitlines():
        spec, filesystem = line.split(" - ", 1)
        kind = filesystem.split()[0]
        fields = spec.split()
        require(kind not in ("lustre", "nfs", "nfs4", "cifs", "smb3"), "shared filesystem in container")
        mounts[fields[4]] = (kind, fields[5].split(","))
    for dest in ("/bench", "/project", "/localhome"):
        require(dest in mounts and mounts[dest][0] == "xfs", "missing local mount " + dest)
    require("ro" in mounts["/project"][1], "project must be read-only")


def main():
    phase, run, *args = sys.argv[1:]
    plan = read(ROOT/"plan.json")
    row, = [s for s in plan["samples"] if s["run"] == run]
    ref = read(ROOT/REFERENCES)["samples"][row["position"]-1]
    require(digest(encode(ref["annotation"])) == row["index_sha256"], "annotation drift")
    if phase == "stage":
        stage(Path(args[0]), row, ref, Path(args[1]))
        return
    check_mounts(Path("/proc/self/mountinfo").read_text())
    require(Path.cwd() == Path("/bench") and os.environ["HOME"] == "/localhome"
            and os.environ["TMPDIR"] == "/bench/tmp" and
            Path("/bench/tmp").stat().st_dev == Path("/bench").stat().st_dev, "wrong workspace")
    if phase == "isolation":
        tools(plan)
        print("isolation OK: local XFS, read-only project, no shared mount, tools checked")
        return
    mates = [Path(f"reads/{TARGET}_{i}.fq") for i in (1, 2)]
    if phase == "prepare":
        qc = prepare([Path("raw1.gz"), Path("raw2.gz")], row, Path("reads"))
        info = dict(qc=qc, run=run, accession=row["accession"], group=row["group"],
                    reference_comparison=row["reference_comparison"], index_sha256=row["index_sha256"],
                    image=IMAGE, versions=tools(plan), status=qc["status"])
        if info["status"] == "ok" and args and row["organism"] == "eukaryote":
            info["expression"] = dict(eligible=len(read("eligible.json")),
                                      eligible_sha256=sha("eligible.json"))
        elif info["status"] == "ok":
            info["expression"] = expression(row, ref, mates)
        save("input.json", info)
        if not args:
            shutil.copyfile("input.json", "result/report.json")
            if Path("eligible.json").exists():
                shutil.copyfile("eligible.json", "result/eligible.json")
        else:
            require(info["status"] == "ok" and fingerprint(info) == args[0], "changed QC, tools or expression")
    elif phase == "trial":
        info = read("input.json")
        info.update(assemble(plan, row, ref, args[0], int(args[1]), mates, info["qc"]))
        save("result/report.json", info)
    else:
        raise ValueError(phase)


def fingerprint(info):
    return digest(encode([info["qc"], info["versions"], info["expression"]["eligible_sha256"]]))


if __name__ == "__main__":
    main()
