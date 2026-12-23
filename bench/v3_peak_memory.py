"""Run the frozen paired panel with extra repeats for peak RSS. TSV to stdout."""

import argparse
import csv
import hashlib
import sys
from pathlib import Path

if __package__:
    from . import v3_performance as perf
else:
    import v3_performance as perf


PAIRS = {"SRR4733601": 15, "SRR12141748": 5, "SRR5304369": 5,
         "SRR22878494": 3, "SRR11541883": 2}
REVISIT = {"DRR016127": 4, "SRR11214545": 2, "SRR5285482": 2,
           "SRR12141748": 2, "SRR5304369": 2}
# Recheck large wall-time swings in either direction and the two
# corrected libraries with slower wall times in at least six of seven pairs.
TIMING = dict.fromkeys(("DRR016127", "SRR27930027", "SRR11541883", "SRR11214545",
                        "SRR5285482", "SRR15294172", "SRR12141748", "SRR5304369"), 2)
FIELDS = ("sample", "base_sha256", "candidate_sha256", "repeats",
          "base_rss_mib_runs", "candidate_rss_mib_runs",
          "base_wall_s_runs", "candidate_wall_s_runs",
          "base_cpu_s_runs", "candidate_cpu_s_runs")
# Ordered sample and counter fingerprints from v3_performance_2026-12-23.md.
COUNTERS = "cb3e4572dddccc5fb68b4de4af364edf61d89f487f8ad7bb0acf59eb4f93f883"


def revisit(rows, samples, bins, tmp, plan=None):
    if plan is None:
        plan = REVISIT
    for i, (row, (name, paths, frozen)) in enumerate(zip(rows, samples, strict=True)):
        if name not in plan:
            continue
        n = int(row["repeats"])
        # Warm up both releases again, then continue the alternating order.
        print(name, "extra pairs", plan[name], file=sys.stderr, flush=True)
        extra = perf.compare(i + n, paths, frozen, bins, plan[name], tmp)
        if row["counters_sha256"] != extra["counters_sha256"]:
            raise ValueError(f"non-timing report changed between visits for {name}")
        row["repeats"] = n + plan[name]
        for key in FIELDS[4:]:
            row[key] += "," + extra[key]


def run(bins, tmp, stream):
    counters = hashlib.sha256()
    rows = []
    samples = perf.panel()
    for i, (name, paths, frozen) in enumerate(samples):
        repeats = PAIRS.get(name, 1)
        print(name, repeats, file=sys.stderr, flush=True)
        row = perf.compare(i, paths, frozen, bins, repeats, tmp)
        counters.update(f"{name}\t{row['counters_sha256']}\n".encode())
        rows.append(row)
    print("counters", counters.hexdigest(), file=sys.stderr)
    if counters.hexdigest() != COUNTERS:
        raise ValueError("non-timing reports differ from the frozen performance panel")
    revisit(rows, samples, bins, tmp)
    revisit(rows, samples, bins, tmp, TIMING)
    writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({key: row[key] for key in FIELDS})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--tmp", type=Path)
    args = parser.parse_args()
    bins = {"base": args.base.resolve(strict=True), "candidate": args.candidate.resolve(strict=True)}
    for tag, binary in bins.items():
        print(tag, perf.digest(binary), file=sys.stderr)
    run(bins, args.tmp, sys.stdout)


if __name__ == "__main__":
    main()
