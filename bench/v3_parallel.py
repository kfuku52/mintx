"""Compare two local releases on the frozen v3 panel, including thread scaling."""

import argparse
import csv
import gzip
import shutil
import statistics
import sys
import tempfile
from pathlib import Path

if __package__:
    from . import v3_performance as perf, v3_spectrum_scaling as scaling
    from .assembly_options import explicit_outputs
else:
    import v3_performance as perf
    import v3_spectrum_scaling as scaling
    from assembly_options import explicit_outputs


SCALE = {"DRR016127", "SRR4733601", "SRR12141748"}
HISTORY = perf.FROZEN.with_name("v3_spectrum_2026-12-24.tsv")


def measure(binary, mates, threads, frozen, history, tmp):
    with tempfile.TemporaryDirectory(dir=tmp) as folder:
        root = Path(folder)
        fasta, report = root / "out.fa", root / "report.tsv"
        usage = perf.timed([binary, "assemble", *explicit_outputs(binary),
                            "-1", mates[0], "-2", mates[1], "-t", str(threads),
                            "--scratch-dir", root, "--report", report, "-o", fasta])
        sha, data, metrics = scaling.check(report, fasta, int(frozen["pairs"]), threads, False,
                                           frozen["sha256"])
        if set(root.iterdir()) != {fasta, report}:
            raise ValueError("unexpected scratch files")
    # check() has already verified the actual thread count. Normalize just
    # that value in place for comparison with the historical four-thread row.
    fingerprint = scaling.fingerprint(data.items())
    data["threads"] = "4"
    if (scaling.fingerprint(data.items()) != history["counters_sha256"]
            or data["correction"] != history["correction"]
            or data["output_records"] != frozen["outputs"]
            or data["orf_branch_paths"] != frozen["appended"]):
        raise ValueError(f"{frozen['sample']} non-timing report changed")
    metrics.update(zip(perf.METRICS[:3], (round(x, 6) for x in usage)))
    return sha, fingerprint, metrics


def compare(bins, mates, threads, layout, offset, frozen, history, tmp, previous=None):
    sample = frozen["sample"]
    runs = {tag: [] for tag in scaling.TAGS}
    hashes = {}
    target = 4 if previous else (2 if sample in SCALE else 1)
    if previous:
        offset += int(previous["repeats"])
    reason = "none"
    for i in range(-1, 4):
        for tag in perf.order(offset, i):
            sha, counters, metrics = measure(bins[tag], mates, threads, frozen, history, tmp)
            print(sample, layout, threads, i + 1, tag, counters, sha, metrics,
                  file=sys.stderr, flush=True)
            hashes[tag] = sha
            if i >= 0:
                runs[tag].append(metrics)
        if i + 1 == target:
            if target >= 3:
                break
            reason = scaling.extend_reason(runs, threads == 8)
            if reason == "none":
                break
            target += 2
    row = dict(sample=sample, threads=threads, correction=history["correction"], layout=layout,
               base_sha256=hashes["base"], candidate_sha256=hashes["candidate"],
               repeats=len(runs["base"]), first=perf.order(offset, 0)[0],
               extra_pairs_reason=reason, counters_sha256=counters)
    for metric in perf.METRICS:
        for tag, series in runs.items():
            row[f"{tag}_{metric}_runs"] = ",".join(str(r[metric]) for r in series)
    if previous:
        for key in ("sample", "layout", "threads", "base_sha256", "candidate_sha256",
                    "correction", "counters_sha256"):
            if str(previous[key]) != str(row[key]):
                raise ValueError(f"changed {key} on revisit")
        row["first"] = previous["first"]
        row["extra_pairs_reason"] = previous["extra_pairs_reason"] + "+revisit"
        row["repeats"] += int(previous["repeats"])
        for key in row:
            if key.endswith("_runs"):
                row[key] = previous[key] + "," + row[key]
    return row


def revisit(row):
    def ratio(metric):
        base, candidate = (statistics.median(map(float, row[f"{tag}_{metric}_runs"].split(",")))
                           for tag in scaling.TAGS)
        return candidate / base

    # Revisit large apparent gains too. Host load can move both releases.
    return not 0.90 <= ratio("wall_s") <= 1.03 or abs(ratio("rss_mib") - 1) > 0.10


def panel(bins, tmp, prior=None):
    with HISTORY.open() as stream:
        history = {r["sample"]: r for r in csv.DictReader(stream, delimiter="\t")}
    offset = 0
    for sample, paths, frozen in perf.panel():
        if perf.digest(*paths) != frozen["inputs_sha256"]:
            raise ValueError(f"changed inputs for {sample}")
        with tempfile.TemporaryDirectory(dir=tmp) as folder:
            for layout in (("gzip", "plain") if sample == "DRR016127" else ("gzip",)):
                mates = paths[:2]
                if layout == "plain":
                    mates = [Path(folder) / f"{i}.fq" for i in (1, 2)]
                    for path, dest in zip(paths[:2], mates, strict=True):
                        with gzip.open(path, "rb") as source, dest.open("wb") as out:
                            shutil.copyfileobj(source, out)
                for threads in ((4, 8, 1) if sample in SCALE else (4,)):
                    previous = prior[offset] if prior else None
                    if previous and not revisit(previous):
                        yield previous
                    else:
                        yield compare(bins, mates, threads, layout, offset, frozen, history[sample],
                                      tmp, previous)
                    offset += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for tag in scaling.TAGS:
        parser.add_argument(tag, type=Path)
    parser.add_argument("--tmp", type=Path, required=True)
    args = parser.parse_args()
    bins = {tag: getattr(args, tag).resolve(strict=True) for tag in scaling.TAGS}
    hashes = {tag: perf.digest(path) for tag, path in bins.items()}
    if len(set(hashes.values())) != 2:
        parser.error("identical executables")
    print(hashes, file=sys.stderr)
    first = list(panel(bins, args.tmp))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(first[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(panel(bins, args.tmp, first))
    if hashes != {tag: perf.digest(path) for tag, path in bins.items()}:
        raise ValueError("release changed during measurement")


if __name__ == "__main__":
    main()
