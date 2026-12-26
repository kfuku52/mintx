"""Exploratory bacterial veto on frozen balanced replacements. Offline only."""
import argparse
from pathlib import Path
import re
import time

import protein_redundancy as protein
import v3_swissprot_study_panel as scorer
import v3_swissprot_swap as panel
import v3_swissprot_swap_report as report
from v3_swissprot_study_select import catalog
from v3_swissprot_swap import BACTERIA, prior, read, require, save, select, sha

# Code 11 internal translation. Mark alternative starts until ORF extraction.
TABLE = dict(protein.STANDARD, GTG="v", TTG="l")
MIN_AA = 30
NAME = panel.STEM + "_short"


def frames(dna):
    for strand in (dna, dna.translate(protein.COMPLEMENT)[::-1]):
        for offset in range(3):
            yield "".join(TABLE.get(strand[i:i+3], "*")
                          for i in range(offset, len(strand)-2, 3))


def protected(translations):
    """First start to break or end, plus the open 5' fragment of each frame."""
    peptides = set()
    for frame in translations:
        for i, segment in enumerate(frame.split("*")):
            if not i and len(segment) >= MIN_AA:
                peptides.add(segment.upper())
            start = re.search("[Mvl]", segment)
            if start and len(segment)-start.start() >= MIN_AA:
                peptides.add(segment[start.start():].upper())
    return peptides


def covered(peptide, text):
    """Every qualifying exact window contains the same central substring."""
    trim = len(peptide) // 10
    width = len(peptide) - trim
    core = peptide[trim:width]
    pos = text.find(core)
    while pos >= 0:
        region = text[max(0, pos-trim):pos+width]
        if any(peptide[i:i+width] in region for i in range(trim+1)):
            return True
        pos = text.find(core, pos+1)
    return False


def veto(queries, fixed, alternatives):
    """Test the entire prospective catalog, rolling back failures together."""
    kept = dict(alternatives)
    rounds = []
    while kept:
        changing = "*".join(kept.get(old, original) for old, (original, _) in queries.items())
        failed = {}
        for old in kept:
            missing = sorted(len(p) for p in queries[old][1]
                             if not covered(p, changing) and not covered(p, fixed))
            if missing:
                failed[old] = missing
        if not failed:
            break
        rounds.append(failed)
        for old in failed:
            del kept[old]
    return set(kept), rounds


def trial(full, rep, groups, proposals, path):
    def translate(tx):
        dna = full[tx][1].partition(b"\n")[2].replace(b"\n", b"").decode("ascii")
        return tuple(frames(dna))

    start = time.monotonic()
    queries = {}
    for old in proposals:
        original = translate(old)
        queries[old] = ("*".join(original).upper(), protected(original))
    fixed = "*".join(frame for tx in rep if tx not in proposals for frame in translate(tx)).upper()
    incoming = {old: "*".join(translate(tx)).upper() for old, tx in proposals.items()}
    kept, rounds = veto(queries, fixed, incoming)
    swaps = {old: tx for old, tx in proposals.items() if old in kept}
    with path.open("xb") as out:
        for tx, (_, raw) in full.items():
            if swaps.get(groups[tx], groups[tx]) == tx:
                out.write(b">" + raw)
    seconds = round(time.monotonic()-start, 6)
    select.validate(full, rep, groups, catalog(path), swaps)
    return dict(swaps=swaps, missing_aa_by_round=rounds, fasta_sha256=sha(path),
                protected={tx: len(q) for tx, (_, q) in queries.items()}), seconds


def freeze(work, root, methods):
    samples = {}
    for run in BACTERIA:
        dest = root/run
        dest.mkdir()
        first = work/run/"first"
        full, rep, groups = select.catalogs(work/run/"base")
        orfs, lengths, seeds = select.features(first, full)
        best = select.supported(first, lengths)
        result = select.choose("balanced", groups, orfs, lengths, seeds, best)
        result.update(distinct=len(lengths), qualifying=len(best))
        require(result == read(first/"balanced.json"), "balanced replay changed")
        trials = [trial(full, rep, groups, result["swaps"], dest/(name+".fa"))
                  for name in panel.TRIALS]
        (a, t1), (b, t2) = trials
        require(a == b, "nonrepeatable veto")
        samples[run] = dict(**a, balanced=result["swaps"], first_s=t1, warm_s=t2)
        print(run, len(a["swaps"]), "of", len(result["swaps"]), t1, t2, flush=True)
    save(root/"freeze.json", dict(methods=methods, samples=samples))


def changes(before, after):
    delta = prior.turnover(before, after)
    old, new = map(report.duplicates, (before, after))
    for name, a, b in (("duplicate", old, new),
                       ("short_duplicate", old.intersection(before["small"]),
                        new.intersection(after["small"]))):
        delta[name] = dict(gained=sorted(b-a), lost=sorted(a-b))
    return delta


def summarize(work, root, lock):
    results = {}
    for run in BACTERIA:
        fa = root/run/"first.fa"
        scored = read(root/run/"score.json")
        require(scored["freeze_sha256"] == sha(root/"freeze.json"), "score provenance")
        metrics = scored["metrics"]
        after = report.checked_sets(fa, metrics, True)
        sample = read(work/run/"scores.json")
        require(sample["freeze_sha256"] == lock["methods"]["original"], "old score provenance")
        original = {m: report.checked_sets(panel.paths(work, run)[m], sample["scores"][m], True)
                    for m in ("full", "rep", "balanced")}
        hits = original["full"]["hits"]
        require(after["hits"] == {k: hits[k] for k in prior.r.fasta(fa) if k in hits},
                "different witnesses than full")
        scored["short_duplicates"] = len(report.duplicates(after).intersection(after["small"]))
        for m in ("rep", "balanced"):
            scored["vs_"+m] = changes(original[m], after)
        results[run] = scored
    save(work/(NAME+".json"), dict(freeze=lock, samples=results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("freeze", "score", "report"))
    parser.add_argument("work", type=Path)
    args = parser.parse_args()
    work = args.work.resolve(strict=True)
    require(not work.is_relative_to(prior.plan.ROOT) and not work.stat().st_mode & 0o077,
            "private scratch outside repository required")
    root = work/"short"
    root.mkdir(exist_ok=True)
    scorer.verified(work)
    for run in BACTERIA:
        panel.check(work, run)
    methods = dict(original=sha(work/"freeze.json"), helper=sha(Path(__file__)),
                   translation=sha(Path(protein.__file__)), report=sha(Path(report.__file__)))
    if args.stage == "freeze":
        require(not (root/"freeze.json").exists(), "already frozen")
        freeze(work, root, methods)
        return
    lock = read(root/"freeze.json")
    require(methods == lock["methods"], "changed methods")
    for run in BACTERIA:
        sample = lock["samples"][run]
        full, rep, groups = select.catalogs(work/run/"base")
        require(sample["balanced"] == read(work/run/"first/balanced.json")["swaps"]
                and sample["swaps"].items() <= sample["balanced"].items(), "not a balanced subset")
        for trial_name in panel.TRIALS:
            fa = root/run/(trial_name+".fa")
            require(sha(fa) == sample["fasta_sha256"], "changed selection")
            select.validate(full, rep, groups, catalog(fa), sample["swaps"])
    if args.stage == "report":
        summarize(work, root, lock)
        return
    db = prior.lineage(work)
    for run in BACTERIA:
        dest = root/run
        require(not (dest/"score.json").exists(), "already scored")
        start = time.monotonic()
        metrics = scorer.score(work, run, db, dest/"first.fa")
        save(dest/"score.json", dict(metrics=metrics, seconds=round(time.monotonic()-start, 6),
                                     freeze_sha256=sha(root/"freeze.json")))


if __name__ == "__main__":
    main()
