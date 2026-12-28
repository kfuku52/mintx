"""Run serial paired MinTx releases on one verified Linux input. TSV to stdout."""

import argparse
import csv
import hashlib
import os
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

if __package__:
    from .assembly_options import explicit_outputs
else:
    from assembly_options import explicit_outputs


TAGS = ("base", "candidate")
TIMERS = ("build_ms", "simplify_ms", "compact_ms", "inference_ms", "total_ms")
METRICS = ("wall_s", "cpu_s", "rss_mib", *TIMERS)
DETAILS = ("k", "input_bases", "corrected_reads", "corrected_bases", "graph_nodes",
           "fragment_storage", "fragment_scratch_bytes", "output_records", "output_bases")


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def fingerprint(fields):
    data = "".join(f"{key}\t{value}\n" for key, value in fields)
    return hashlib.sha256(data.encode()).hexdigest()


def check(report, fasta, pairs, threads, forced, frozen):
    with report.open() as stream:
        rows = list(csv.reader(stream, delimiter="\t"))
    data = dict(rows)
    if len(rows) != len(data):
        raise ValueError("duplicate report fields")
    expected = ("v3", "eukaryote", str(2 * pairs), str(threads))
    if (data["engine"], data["organism"], data["input_records"], data["threads"]) != expected:
        raise ValueError("unexpected engine, organism, read count or effective threads")
    if data["correction"] not in ("true", "false") or (forced and data["correction"] != "true"):
        raise ValueError("unexpected correction setting")
    times = {key: int(data.pop(key)) for key in TIMERS}
    if min(times.values()) < 0 or int(data["output_records"]) < 1 or not fasta.stat().st_size:
        raise ValueError("invalid timing or empty assembly")
    sha = digest(fasta)
    if frozen and sha != frozen:
        raise ValueError(f"frozen FASTA mismatch: {sha}")
    return sha, data, times


def measure(binary, args, threads, forced):
    with tempfile.TemporaryDirectory(dir=args.tmp) as folder:
        root = Path(folder)
        fasta, report = root / "out.fa", root / "report.tsv"
        command = [binary, "assemble", *explicit_outputs(binary),
                   "-1", args.left, "-2", args.right, "-t", str(threads),
                   "--scratch-dir", root, "--report", report, "-o", fasta]
        if forced:
            command.extend(["--correction", "on"])
        start = time.monotonic()
        with subprocess.Popen(command, stdout=subprocess.DEVNULL) as proc:
            _, status, usage = os.wait4(proc.pid, 0)
            elapsed = time.monotonic() - start
            proc.returncode = os.waitstatus_to_exitcode(status)
            if proc.returncode:
                raise subprocess.CalledProcessError(proc.returncode, command)
        sha, data, metrics = check(report, fasta, args.pairs, threads, forced,
                                   None if forced else args.frozen_fasta)
        metrics.update(wall_s=round(elapsed, 6), cpu_s=round(usage.ru_utime + usage.ru_stime, 6),
                       rss_mib=usage.ru_maxrss / 1024)
        return sha, data, metrics


def extend_reason(runs, key_case):
    """Decide once, after the first two pairs. Keep every measured run."""
    if key_case:
        return "max_threads"
    for key in ("wall_s", "cpu_s", "rss_mib"):
        base, candidate = [[r[key] for r in runs[tag]] for tag in TAGS]
        if statistics.median(candidate) > 1.03 * statistics.median(base):
            return key + "_increase"
        ratios = [c / b for b, c in zip(base, candidate)]
        if any(max(v) > 1.05 * min(v) for v in (base, candidate, ratios)):
            return key + "_spread"
    return "none"


def order(offset, iteration):
    return TAGS[::-1] if (offset + iteration) % 2 else TAGS


def compare(args, threads, forced, offset, reference):
    label = args.sample + ("_forced_on" if forced else "")
    runs = {tag: [] for tag in TAGS}
    hashes = {}
    reason = "none"
    for iteration in range(-1, 4):
        for tag in order(offset, iteration):
            sha, data, metrics = measure(getattr(args, tag), args, threads, forced)
            print(label, threads, iteration + 1, tag, data["correction"], metrics, sha,
                  fingerprint(data.items()),
                  file=sys.stderr, flush=True)
            # Within a cell, require exactly the same ordered non-timing fields.
            # Across cells, only the already validated thread count may vary.
            fields = list(data.items())
            normalized = [(k, v) for k, v in fields if k != "threads"]
            if reference is None:
                reference = (sha, normalized)
            if reference != (sha, normalized):
                raise ValueError(f"{label} {threads} {tag}: FASTA or non-timing fields changed")
            if not hashes:
                counters = fields
            elif fields != counters:
                raise ValueError("report order changed")
            hashes[tag] = sha
            if iteration >= 0:
                runs[tag].append(metrics)
        if iteration == 1:
            reason = extend_reason(runs, threads == max(args.threads) and data["correction"] == "true")
            if reason == "none":
                break
    row = dict(sample=label, pairs=args.pairs, threads=threads, correction=data["correction"],
               base_sha256=hashes["base"], candidate_sha256=hashes["candidate"],
               repeats=len(runs["base"]), correction_mode="on" if forced else "auto",
               first=order(offset, 0)[0], extra_pairs_reason=reason,
               r1_sha256=args.mates[0], r2_sha256=args.mates[1],
               counters_sha256=fingerprint(counters), normalized_sha256=fingerprint(normalized))
    row.update((key, data[key]) for key in DETAILS)
    for key in METRICS:
        for tag in TAGS:
            row[f"{tag}_{key}_runs"] = ",".join(str(r[key]) for r in runs[tag])
    return row, reference


def rows(args):
    if [digest(args.left), digest(args.right)] != args.mates:
        raise ValueError("input mate hash mismatch")
    for forced in (False, True):
        reference = None
        for index, threads in enumerate(args.threads):
            row, reference = compare(args, threads, forced, index + int(forced), reference)
            yield row
        if not args.force_if_off or row["correction"] == "true":
            break


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("base", "candidate", "left", "right"):
        parser.add_argument(key, type=Path)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--pairs", type=int, required=True)
    parser.add_argument("--mates", nargs=2, required=True, help="expected SHA-256 of each input")
    parser.add_argument("--threads", nargs="+", type=int, default=[1, 4, 8])
    parser.add_argument("--tmp", type=Path, required=True)
    parser.add_argument("--frozen-fasta", help="expected default FASTA SHA-256")
    parser.add_argument("--force-if-off", action="store_true")
    args = parser.parse_args()
    if sys.platform != "linux":
        parser.error("requires Linux wait4 RSS units")
    if args.pairs < 1 or min(args.threads) < 1 or len(set(args.threads)) != len(args.threads):
        parser.error("expected positive pairs and distinct positive thread counts")
    if max(args.threads) > int(os.environ.get("NSLOTS", len(os.sched_getaffinity(0)))):
        parser.error("requested threads exceed allocation")
    args.base, args.candidate = args.base.resolve(strict=True), args.candidate.resolve(strict=True)
    if digest(args.base) == digest(args.candidate):
        parser.error("identical executables")
    writer = None
    for row in rows(args):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), delimiter="\t", lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
        sys.stdout.flush()


if __name__ == "__main__":
    main()
