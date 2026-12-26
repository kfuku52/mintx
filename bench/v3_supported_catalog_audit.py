"""Offline raw-pair audit of full minus supported and full minus representatives."""
import argparse
from collections import Counter
import csv
import gzip
from pathlib import Path
import subprocess

if __package__:
    from . import v3_supported_catalog as bench
else:
    import v3_supported_catalog as bench

study, require, sha = bench.study, bench.require, bench.sha
SCORES = study.EVIDENCE / f"{bench.PREFIX}.tsv"


def inputs(data):
    meta = study.read(SCORES.with_suffix(".json"))
    require(sha(SCORES) == meta["scores"] and sha(study.EVIDENCE / study.HOLD) == meta["manifest"],
            "study inputs or scores changed")
    require(study.plan.source_hash(study.plan.source_files()) == meta["candidate_source"]
            and sha(study.plan.ROOT / "Cargo.lock") == meta["cargo_lock"]
            and bench.COMMON == meta["common"] and bench.EXTRA == meta["extra"],
            "study build or options changed")
    libraries = list(study.libraries(data))
    require({run: n for run, n, _ in libraries} ==
            {run: row["pairs"] for run, row in meta["libraries"].items()}, "libraries changed")
    return meta, libraries


def verify(dest, entry):
    common, counts = bench.report(dest, entry["pairs"], True)
    require(dict(bench.hashes(dest, bench.OUTPUTS), report_static=common) == entry["shared"],
            f"{dest.name} shared output changed")
    require(dict(counts, sha256=sha(dest / "supported.fa")) == entry["supported"],
            f"{dest.name} supported output changed")
    with (dest / "report.tsv").open() as stream:
        k = int(dict(csv.reader(stream, delimiter="\t"))["k"])
    require(15 <= k <= 31 and k % 2, "unexpected assembly k")
    return k


def assemble(work, data, binary):
    meta, libraries = inputs(data)
    binary_hash = sha(binary)
    print("candidate SHA-256", binary_hash, "matches recorded binary",
          binary_hash == meta["candidate_binary"], flush=True)
    work.mkdir(mode=0o700)
    for run, _, (left, right, _, _) in libraries:
        dest = work / run
        dest.mkdir()
        subprocess.run([binary, *bench.COMMON, *bench.EXTRA, "-1", left, "-2", right],
                       cwd=dest, check=True)
        k = verify(dest, meta["libraries"][run])
        print(run, "verified outputs, k =", k, flush=True)
    require(binary_hash == sha(binary), "binary changed during replay")


COMPLEMENT = bytes.maketrans(b"ACGT", b"TGCA")


def reverse(seq):
    return seq.translate(COMPLEMENT)[::-1]


def kmers(seq, k):
    """Canonical bytes. The study FASTA parser accepts only uppercase ACGTN."""
    for part in seq.encode().split(b"N"):
        rc = reverse(part)
        for i in range(len(part) - k + 1):
            j = len(part) - i
            yield min(part[i:i+k], rc[j-k:j])


def missing(full, ids, k):
    """Index only words on dropped records. None denotes multiple record owners."""
    owners = {}
    lost = set()
    for q in ids["full"] - ids["rep"]:
        words = set(kmers(full[q], k))
        for word in words:
            owners[word] = None if word in owners else q
        if q not in ids["supported"]:
            lost.update(words)
    # Representatives are a verified subset of supported. A rescued record
    # can explain a word missing from representatives anywhere in the catalog.
    for q in ids["rep"]:
        for word in kmers(full[q], k):
            owners.pop(word, None)
    lost.intersection_update(owners.keys())
    for q in ids["supported"] - ids["rep"]:
        lost.difference_update(kmers(full[q], k))
    return owners, lost


def fastq(path, mate):
    """Four-line FASTQ as in recovery_inputs. Use only the first header token."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        for i, header in enumerate(stream, 1):
            name = header.split(maxsplit=1)[0] if header.startswith(b"@") else b""
            if name.endswith((b"/1", b"/2")):
                require(name[-1] == 48 + mate, f"wrong mate at pair {i}")
                name = name[:-2]
            seq = stream.readline().rstrip(b"\r\n").upper()
            sep = stream.readline()
            qual = stream.readline().rstrip(b"\r\n")
            require(len(name) > 1 and seq and sep.startswith(b"+") and len(seq) == len(qual)
                    and min(qual) >= 33 and max(qual) <= 126, f"bad FASTQ mate {mate} at pair {i}")
            yield name, seq, qual


def count_pairs(left, right, expected, k, owners, lost):
    # Look up either orientation without hashing approximate fingerprints.
    lookup = {w: w for w in owners}
    lookup.update((reverse(w), w) for w in owners)
    counts, clean = Counter(), Counter()
    pairs, ambiguous = Counter(), Counter()
    seen = set()
    for i, (a, b) in enumerate(zip(fastq(left, 1), fastq(right, 2), strict=True), 1):
        require(a[0] == b[0] and a[0] not in seen, f"unpaired or duplicate ID at pair {i}")
        seen.add(a[0])
        hits, high = set(), set()
        for _, seq, qual in (a, b):
            for start in range(len(seq) - k + 1):
                word = lookup.get(seq[start:start+k])
                if word is not None:
                    hits.add(word)
                    if min(qual[start:start+k]) >= 33 + 20:
                        high.add(word)
        if hits:
            counts.update(hits)
            clean.update(high)
            for name, subset in (("rep", hits), ("supported", hits & lost)):
                if subset:
                    records = {owners[w] for w in subset}
                    pairs[name] += 1
                    ambiguous[name] += None in records or len(records) > 1
    require(len(seen) == expected, "wrong FASTQ pair count")
    return counts, clean, pairs, ambiguous


def summarize(full, omitted, k, words, owners, counts, clean):
    """Bin records by their best lost word. A shared word can credit several records."""
    depths = Counter()
    private = high = 0
    for q in omitted:
        hits = {w for w in kmers(full[q], k) if w in words}
        best = max((counts[w] for w in hits), default=-1)
        depths[min(best, 2)] += 1
        private += any(owners[w] == q and counts[w] >= 2 for w in hits)
        high += any(clean[w] >= 2 for w in hits)
    bins = Counter(min(counts[w], 2) for w in words)
    return dict(omitted=len(omitted), records_no_loss=depths[-1], records_zero=depths[0],
                records_one=depths[1], records_ge2=depths[2], records_private_ge2=private,
                records_q20_ge2=high, lost_kmers=len(words), zero=bins[0], one=bins[1], ge2=bins[2],
                max_pairs=max((counts[w] for w in words), default=0),
                shared=sum(owners[w] is None for w in words),
                shared_ge2=sum(owners[w] is None and counts[w] >= 2 for w in words),
                q20_any=sum(clean[w] > 0 for w in words),
                q20_ge2=sum(clean[w] >= 2 for w in words))


def competition(rows, run, ids, name):
    """Use the frozen full-PAF scores. B - M is independent of assignment ties."""
    results = []
    for method in ("original", "stable"):
        subset = [r for r in rows if r["run"] == run and r["method"] == method]
        by_name = {r["catalog"]: r for r in subset}
        require(len(subset) == len(ids) and by_name.keys() == ids.keys() and
                all(int(by_name[c]["records"]) == len(ids[c]) for c in ids), "wrong score rows")
        parent, kept = by_name["full"], by_name[name]
        dropped = int(parent["bilateral"]) - int(kept["bilateral"])
        lost = int(parent["matches"]) - int(kept["matches"])
        results.append(dict(bilateral_removed=dropped, matches_lost=lost,
                            competition_removed=dropped - lost,
                            edges90_lost=int(kept["edges90_lost"]),
                            edges95_lost=int(kept["edges95_lost"])))
    require(results[0] == results[1], "different removal effects under stable labels")
    return results[0]


def audit(work, data, output):
    meta, libraries = inputs(data)
    rows = []
    scores = study.rows(SCORES)
    for run, n, (left, right, _, _) in libraries:
        dest = work / run
        k = verify(dest, meta["libraries"][run])
        full, ids = bench.catalogs(dest)
        owners, lost = missing(full, ids, k)
        print(run, "lost k-mers (supported, rep)", len(lost), len(owners), flush=True)
        counts, clean, pairs, ambiguous = count_pairs(left, right, n, k, owners, lost)
        for name, words in (("supported", lost), ("rep", owners.keys())):
            stats = summarize(full, ids["full"] - ids[name], k, words, owners, counts, clean)
            rows.append(dict(run=run, catalog=name, k=k, pairs=n, **stats, hit_pairs=pairs[name],
                             ambiguous_pairs=ambiguous[name], **competition(scores, run, ids, name)))
            print(run, name, "records with repeated evidence", stats["records_ge2"], flush=True)
    bench.write_table(output, rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_subparsers(dest="stage", required=True)
    for stage, path in (("assemble", "binary"), ("audit", "output")):
        command = stages.add_parser(stage)
        for key in ("work", "data", path):
            command.add_argument(key, type=lambda p: Path(p).absolute())
    args = parser.parse_args()
    if args.stage == "assemble":
        assemble(args.work, args.data, args.binary)
    else:
        audit(args.work, args.data, args.output)


if __name__ == "__main__":
    main()
