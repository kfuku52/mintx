#!/usr/bin/env python3
"""Validate an ENA paired run and write an ordered, nested random sample.

The first pass determines the actual pair count. An archive record can also
count singletons that are absent from its two paired FASTQ files. The same
seed yields the same smaller sample whether or not the larger one is saved.
"""
from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import json
import random
import tempfile
from contextlib import ExitStack
from pathlib import Path


def digest(path, name="sha256"):
    h = hashlib.new(name)
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_record(stream, mate, pair):
    header = stream.readline()
    if not header:
        return None
    seq, separator, quality = stream.readline(), stream.readline(), stream.readline()
    bases = len(seq.rstrip(b"\r\n"))
    fields = header[1:].split()
    if (not header.startswith(b"@") or not fields or not separator.startswith(b"+")
            or not bases or len(quality.rstrip(b"\r\n")) != bases or not quality.endswith(b"\n")):
        raise ValueError(f"invalid FASTQ at pair {pair}, mate {mate}")
    key = fields[0]
    if key.endswith((b"/1", b"/2")):
        if not key.endswith(b"/" + mate) or len(key) <= 2:
            raise ValueError(f"wrong mate at pair {pair}")
        key = key[:-2]
    if len(fields) > 1 and fields[1].startswith((b"1:", b"2:")) and fields[1][:1] != mate:
        raise ValueError(f"wrong mate at pair {pair}")
    return key, bases, header + seq + separator + quality


def pairs(files):
    with gzip.open(files[0], "rb") as left, gzip.open(files[1], "rb") as right:
        pair = 1
        while True:
            a = read_record(left, b"1", pair)
            b = read_record(right, b"2", pair)
            if a is None and b is None:
                return
            if a is None or b is None or a[0] != b[0]:
                raise ValueError(f"unpaired FASTQ at pair {pair}")
            yield a, b
            pair += 1


def sample(files, md5, out, small=1_000_000, large=5_000_000, seed=20261221, both=False):
    if not 0 < small <= large:
        raise ValueError("invalid sample sizes")
    if out.exists():
        raise FileExistsError(out)
    if [digest(p, "md5") for p in files] != list(md5):
        raise ValueError("input MD5 mismatch")
    lengths = [collections.Counter(), collections.Counter()]
    count = 0
    for count, (a, b) in enumerate(pairs(files), 1):
        lengths[0][a[1]] += 1
        lengths[1][b[1]] += 1
    if count < large:
        raise ValueError(f"only {count} pairs, need {large}")
    info = {"pairs": count, "lengths": lengths, "seed": seed, "md5": md5}
    return write_nested(pairs(files), 2, count, out, small, large, seed, both, info)


def write_nested(records, mates, count, out, small, large, seed, both, metadata):
    """Sample ordered fragments with a known count, verifying the count at EOF."""
    if out.exists():
        raise FileExistsError(out)
    if not 0 < small <= large <= count:
        raise ValueError("invalid sample sizes")
    rng = random.Random(seed)
    sizes = sorted({small, large} if both else {small})
    # A common draw gives nested selections. Conditional on every prefix,
    # each remaining fragment has probability remaining_quota / remaining_fragments.
    remaining = {size: size for size in sizes}
    bases = dict.fromkeys(sizes, 0)
    info = {**metadata, "samples": {}}
    ends = range(1, mates + 1)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        root = Path(temp) / "sample"
        root.mkdir()
        with ExitStack() as stack:
            sinks = {}
            for size in sizes:
                sinks[size] = [stack.enter_context((root / f"{size}_{mate}.fq").open("wb"))
                               for mate in ends]
            left_to_read = count
            for fragment in records:
                if not left_to_read:
                    raise ValueError("input grew during sampling")
                draw = rng.randrange(left_to_read)
                left_to_read -= 1
                for size in sizes:
                    if draw < remaining[size]:
                        remaining[size] -= 1
                        for sink, (_, length, record) in zip(sinks[size], fragment, strict=True):
                            bases[size] += length
                            sink.write(record)
            if any(remaining.values()) or left_to_read:
                raise ValueError("input changed during sampling")
        for size in sizes:
            info["samples"][size] = {
                "bases": bases[size], "sha256": [digest(root / f"{size}_{mate}.fq") for mate in ends]
            }
        (root / "qc.json").write_text(json.dumps(info, indent=2) + "\n")
        root.rename(out)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("run")
    parser.add_argument("data", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--both", action="store_true", help="also write the 5M-pair sample")
    parser.add_argument("--seed", type=int, default=20261221)
    args = parser.parse_args()
    with args.manifest.open() as f:
        row, = [r for r in csv.DictReader(f, delimiter="\t") if r["run_accession"] == args.run]
    files = [args.data / Path(row[m + "_url"]).name for m in ("r1", "r2")]
    md5 = [row[m + "_md5"] for m in ("r1", "r2")]
    info = sample(files, md5, args.out, seed=args.seed, both=args.both)
    print(args.run, info["pairs"], info["samples"])


if __name__ == "__main__":
    main()
