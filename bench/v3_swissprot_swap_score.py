"""Independent panel scoring. Requires a complete frozen catalog manifest."""
import csv
import subprocess
import tarfile

import v3_swissprot_swap_cds as cds
from v3_swissprot_swap import (BACTERIA, OLD, code, digest, historical, paths, prior,
                               read, require, save, sha, study)

p, worker = prior.p, prior.worker


def lineage(work):
    db = p.EUK_DB
    archive = work/f"{db.name}.{db.date}.tar.gz"
    require(sha(archive) == db.sha256, "eukaryotic lineage")
    with tarfile.open(archive) as tf:
        ids = [m.name.split("/")[-1][:-4] for m in tf if m.name.endswith(".hmm")]
    require(len(set(ids)) == len(ids) == db.n, "eukaryotic marker inventory")
    subprocess.run([work/"base-mintx", "db", "ensure", "completeness", "--lineage", archive,
                    "--db-dir", work/"db", "--no-auto-download-db"], check=True)
    return archive, set(ids)


def native(work, db, fa, genetic_code, n):
    archive, ids = db
    summary, markers = fa.with_suffix(".summary"), fa.with_suffix(".markers")
    args = p.native_command(work, archive, fa, genetic_code, summary, markers)
    args[args.index("-t")+1] = str(prior.THREADS)
    subprocess.run([work/"base-mintx", *args[1:]], check=True)
    calls = {}
    previous = p.VERSION
    try:
        p.VERSION = study.panel.VERSION
        with summary.open() as s, markers.open() as m:
            row, = csv.DictReader(s, delimiter="\t")
            counts = p.recount(row, csv.DictReader(m, delimiter="\t"), ids, genetic_code, n, calls=calls)
    finally:
        p.VERSION = previous
    return dict(C=counts["C"], D=counts["D"], n=counts["n"], summary_sha256=sha(summary),
                marker_sha256=sha(markers)), calls


def restrict(source, target, keep):
    with source.open("rb") as stream, target.open("xb") as out:
        for line in stream:
            if line.partition(b"\t")[0].decode() in keep:
                out.write(line)


def align(work, dest, full):
    # The representative-selection study restricted full PAFs by exact
    # record ID after validating ordered, byte-identical FASTA subsets.
    mm = work/"minimap2-2.31/minimap2"
    rna = worker.ev.REFERENCE_ALIGNMENT_OPTIONS
    genome = worker.ev.GENOME_ALIGNMENT_OPTIONS
    inputs = [("rna", rna, "rna"), ("genomic", genome, "genome"), ("rna", [*rna, "--eqx"], "cds")]
    for ref, options, tag in inputs:
        worker.redirect([mm, *options, "-t", "2", dest/(ref+".fna.gz"), full],
                        full.with_suffix("."+tag+".paf"))


def euk_score(work, run, db, fa, full, eligible, spans, found):
    lengths = {k: len(s) for k, _, s in worker.ev.read_fasta(fa)}
    rna, genome = (fa.with_suffix(ext) for ext in (".rna.paf", ".genome.paf"))
    if fa != full:
        for suffix in (".rna.paf", ".genome.paf"):
            restrict(full.with_suffix(suffix), fa.with_suffix(suffix), lengths)
    n = len(lengths)
    q = worker.euk_metrics(rna, genome, eligible, n)
    row = p.quality_fields(dict(q, records=n), len(eligible), remapped=False)
    markers, calls = native(work, db, fa, code(run), n)
    hits = {k: sorted(found[k]) for k in lengths if k in found}
    recovered = set().union(*hits.values())
    short = {k for k, v in spans.items() if v["end"]-v["start"] < 300}
    details = dict(recovered=sorted(recovered), small=sorted(recovered & short), hits=hits, calls=calls)
    sets = fa.with_suffix(".sets.json")
    save(sets, details)
    return dict(records=n, bases=sum(lengths.values()), short=sum(v < 300 for v in lengths.values()),
                rna_targets=len(eligible), bi90=row["matches"], bi95=q["bi95"]["one_to_one"],
                f1=row["f1"], f1_95=row["f1_95"], partial=q["partial"], chimera=row["chimera_candidates"],
                rna_paf_sha256=sha(rna), genome_paf_sha256=sha(genome), fasta_sha256=sha(fa),
                **markers, targets=len(spans), cds=len(recovered), short_targets=len(short),
                short_hits=len(details["small"]), **prior.multiplicity(hits),
                recovered_sha256=digest(details["recovered"]), short_sha256=digest(details["small"]),
                sets_sha256=sha(sets))


def score(work, run):
    dest = work/run
    catalogs = paths(work, run)
    full = catalogs["full"]
    if run in BACTERIA:
        db = prior.lineage(work)
        rows = {m: study.panel.score(work, run, db, fa) for m, fa in catalogs.items()}
        reference = read(OLD)["samples"][run]
        for m in ("full", "rep"):
            require(rows[m] == reference["scores"][m], f"{m} bacterial scores changed")
        meta = reference["inputs"]
    else:
        db = lineage(work)
        eligible, spans, meta = cds.targets(dest, run)
        align(work, dest, full)
        lengths = {k: len(s) for k, _, s in worker.ev.read_fasta(full)}
        paf = full.with_suffix(".cds.paf")
        found = cds.witnesses(paf, spans, lengths)
        meta.update(cds_paf_sha256=sha(paf), historical_targets=int(historical(run)["rep"]["eligible"]))
        rows = {}
        for m, fa in catalogs.items():
            row = euk_score(work, run, db, fa, full, eligible, spans, found)
            rows[m] = row
            print(run, m, *(row[k] for k in ("bi90", "bi95", "cds", "duplicate_cds", "C", "D")),
                  flush=True)
    save(dest/"scores.json", dict(inputs=meta, scores=rows, freeze_sha256=sha(work/"freeze.json")))
