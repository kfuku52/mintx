"""Measure the resident spectrum change on the frozen v3 panel. TSV to stdout."""

import argparse
import csv
import hashlib
import sys
from pathlib import Path

if __package__:
    from . import v3_peak_memory as peak
else:
    import v3_peak_memory as peak


FIELDS = (*peak.FIELDS, "correction", "counters_sha256",
          *(f"{tag}_{phase}_runs" for phase in peak.perf.PHASES for tag in ("base", "candidate")))


def measure(bins, tmp):
    rows = []
    for i, (name, paths, frozen) in enumerate(peak.perf.panel()):
        n = 5 if name in {"SRR12141748", "SRR4733601"} else 3
        print(name, n, file=sys.stderr, flush=True)
        rows.append(peak.perf.compare(i, paths, frozen, bins, n, tmp))
    return rows


def recheck(rows, bins, tmp, names):
    """Warm both builds again and continue the sequence with four more pairs."""
    for i, (row, (name, paths, frozen)) in enumerate(zip(rows, peak.perf.panel(), strict=True)):
        if name not in names:
            continue
        print(name, "recheck", file=sys.stderr, flush=True)
        extra = peak.perf.compare(i + row["repeats"], paths, frozen, bins, 4, tmp)
        if extra["counters_sha256"] != row["counters_sha256"]:
            raise ValueError(f"{name} non-timing report changed between visits")
        row["repeats"] += extra["repeats"]
        for key in FIELDS:
            if key.endswith("_runs"):
                row[key] += "," + extra[key]


def write(rows, stream):
    counters = hashlib.sha256()
    for row in rows:
        counters.update(f"{row['sample']}\t{row['counters_sha256']}\n".encode())
    if counters.hexdigest() != peak.COUNTERS:
        raise ValueError("ordered non-timing reports differ from the frozen panel")
    writer = csv.DictWriter(stream, fieldnames=FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows({key: row[key] for key in FIELDS} for row in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--tmp", type=Path)
    parser.add_argument("--recheck", action="append", default=[],
                        choices=[name for name, _, _ in peak.perf.panel()])
    args = parser.parse_args()
    bins = {"base": args.base.resolve(strict=True), "candidate": args.candidate.resolve(strict=True)}
    for tag, binary in bins.items():
        print(tag, peak.perf.digest(binary), file=sys.stderr)
    rows = measure(bins, args.tmp)
    recheck(rows, bins, args.tmp, args.recheck)
    write(rows, sys.stdout)


if __name__ == "__main__":
    main()
