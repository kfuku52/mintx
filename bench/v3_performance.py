"""Compare two release binaries against the frozen v3 branch panel. TSV to stdout."""

import argparse
import csv
import hashlib
import statistics
import sys
import tempfile
from pathlib import Path

if __package__:
    from .assembly_options import explicit_outputs
    from .orf_default_comparison import digest, libraries, timed
else:
    from assembly_options import explicit_outputs
    from orf_default_comparison import digest, libraries, timed


ROOT = Path(__file__).resolve().parents[1]
FROZEN = ROOT / "docs/evidence/v3_orf_default_comparison.tsv"
REPEAT = {"SRR22878494", "SRR27930027", "SRR12141748"}
PHASES = ("build_ms", "simplify_ms", "compact_ms", "inference_ms", "total_ms")
METRICS = ("wall_s", "cpu_s", "rss_mib", *PHASES)
COUNTERS = ("input_records", "input_bases", "correction", "corrected_bases", "merged_pairs",
            "graph_nodes", "observed_edges", "unitigs", "fragment_storage",
            "fragment_scratch_bytes", "fragment_links", "orf_branch_paths", "output_bases")


def panel():
    inputs = list(libraries())
    with FROZEN.open() as stream:
        rows = [r for r in csv.DictReader(stream, delimiter="\t") if r["mode"] == "branch"]
    frozen = {r["sample"]: r for r in rows}
    if len(inputs) != 15 or len(rows) != 15 or len(frozen) != 15 or frozen.keys() != dict(inputs).keys():
        raise ValueError("expected exactly one frozen branch row per library")
    return [(name, tuple(ROOT / path for path in paths), frozen[name]) for name, paths in inputs]


def check(report, fasta, expected):
    with report.open() as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    data = dict(rows)
    if len(rows) != len(data):
        raise ValueError("duplicate report fields")
    times = tuple(int(data.pop(key)) for key in PHASES)
    sha = digest(fasta)
    if (sha, data["output_records"], data["orf_branch_paths"], int(data["input_records"]),
        data["engine"], data["organism"], data["threads"]) != (
            expected["sha256"], expected["outputs"], expected["appended"],
            2 * int(expected["pairs"]), "v3", "eukaryote", "4"):
        raise ValueError(f"frozen output or settings mismatch for {expected['sample']}")
    # Preserve the order and presence of every non-timing field.
    counters = b"".join(f"{k}\t{v}\n".encode() for k, v in data.items())
    return sha, data, hashlib.sha256(counters).hexdigest(), times


def order(offset, iteration):
    pair = ("base", "candidate")
    return pair[::-1] if (offset + iteration) % 2 else pair


def compare(offset, paths, expected, bins, repeats, tmp, previous=None):
    sample = expected["sample"]
    if digest(*paths) != expected["inputs_sha256"]:
        raise ValueError(f"changed inputs for {sample}")
    left, right, _ = paths
    runs = {tag: [] for tag in bins}
    hashes = {}
    reference = None
    # Revisit the single-pair samples in a second pass. Keep their original
    # observations, alternate from the last pair and check the report again.
    first = int(previous["repeats"]) if previous else -1
    for iteration in range(first, repeats):  # -1 is the excluded warm-up
        for tag in order(offset, iteration):
            with tempfile.TemporaryDirectory(dir=tmp) as folder:
                root = Path(folder)
                fasta, report = root / "out.fa", root / "report.tsv"
                usage = timed([bins[tag], "assemble", *explicit_outputs(bins[tag]),
                               "-1", left, "-2", right, "-t", "4",
                               "--scratch-dir", root, "--report", report, "-o", fasta])
                sha, data, fingerprint, times = check(report, fasta, expected)
            if reference is None:
                if previous and fingerprint != previous["counters_sha256"]:
                    raise ValueError(f"{sample} non-timing report changed between passes")
                reference = data
            if list(data.items()) != list(reference.items()):
                changes = [k for k in data.keys() | reference.keys() if data.get(k) != reference.get(k)]
                raise ValueError(f"{sample} {tag} report changed (fields or order): {changes}")
            hashes[tag] = sha
            if iteration >= 0:
                runs[tag].append((*usage, *times))
    row = dict(sample=sample, base_sha256=hashes["base"], candidate_sha256=hashes["candidate"],
               outputs=data["output_records"])
    series = {}
    for i, metric in enumerate(METRICS):
        for tag in ("base", "candidate"):
            key = f"{tag}_{metric}"
            values = [run[i] for run in runs[tag]]
            if previous:
                number = int if metric in PHASES else float
                values = [number(v) for v in previous[key + "_runs"].split(",")] + values
            row[key] = round(statistics.median(values), 6)
            series[key + "_runs"] = ",".join(str(round(v, 6)) for v in values)
        if metric == "rss_mib":
            row["repeats"] = repeats
    row.update(first=order(offset, 0)[0], inputs_sha256=expected["inputs_sha256"],
               counters_sha256=fingerprint)
    row.update((key, data[key]) for key in COUNTERS)
    row.update(series)
    return row


def follow_up(rows, samples, bins, pairs, tmp):
    for i, (name, paths, expected) in enumerate(samples):
        if name in rows and int(rows[name]["repeats"]) < pairs:
            print(name, "follow-up", file=sys.stderr, flush=True)
            rows[name] = compare(i, paths, expected, bins, pairs, tmp, rows[name])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--tmp", type=Path, help="parent of private per-run directories")
    parser.add_argument("--sample", action="append", help="restrict to named samples (repeatable)")
    parser.add_argument("--pairs", type=int, default=3, help="minimum pairs per sample (default 3)")
    args = parser.parse_args()
    samples = panel()
    if args.sample and not set(args.sample) <= {s for s, _, _ in samples}:
        parser.error("unknown sample")
    if args.pairs < 1:
        parser.error("--pairs must be positive")
    bins = {"base": args.base.resolve(strict=True), "candidate": args.candidate.resolve(strict=True)}
    for tag, binary in bins.items():
        print(tag, digest(binary), file=sys.stderr)
    rows = {}
    for i, (name, paths, expected) in enumerate(samples):
        if args.sample and name not in args.sample:
            continue
        n = 4 if name in REPEAT else 1
        print(name, n, file=sys.stderr, flush=True)
        rows[name] = compare(i, paths, expected, bins, n, args.tmp)
    follow_up(rows, samples, bins, args.pairs, args.tmp)
    writer = csv.DictWriter(sys.stdout, fieldnames=list(next(iter(rows.values()))),
                            delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows.values())


if __name__ == "__main__":
    main()
