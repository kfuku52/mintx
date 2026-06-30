#!/usr/bin/env python3
"""Fetch a small paired-end RNA-seq subset from ENA for public-data benchmarks."""

from __future__ import annotations

import argparse
import datetime as dt
import gzip
import hashlib
import io
import json
import os
import sys
import urllib.parse
import urllib.request
from pathlib import Path


ENA_FIELDS = [
    "run_accession",
    "experiment_accession",
    "study_accession",
    "sample_accession",
    "scientific_name",
    "library_strategy",
    "library_layout",
    "library_source",
    "library_selection",
    "instrument_model",
    "read_count",
    "base_count",
    "first_public",
    "experiment_title",
    "study_title",
    "fastq_ftp",
    "fastq_bytes",
]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--accession", required=True, help="ENA/SRA/DRA run accession")
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--max-pairs", type=int, default=20_000, help="maximum read pairs to keep")
    parser.add_argument(
        "--expected-scientific-name",
        help="Fail if ENA metadata scientific_name does not match this value.",
    )
    parser.add_argument(
        "--allow-species-mismatch",
        action="store_true",
        help="Record but do not fail an --expected-scientific-name mismatch.",
    )
    parser.add_argument("--force", action="store_true", help="overwrite existing subset FASTQ files")
    parser.add_argument("--dry-run", action="store_true", help="fetch metadata but do not download reads")
    parser.add_argument("--timeout", type=int, default=60, help="network timeout in seconds")
    args = parser.parse_args()

    if args.max_pairs <= 0:
        raise SystemExit("--max-pairs must be positive")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    metadata, api_url = fetch_ena_metadata(args.accession, args.timeout)
    validate_metadata(metadata)
    validate_expected_scientific_name(
        metadata,
        args.expected_scientific_name,
        args.allow_species_mismatch,
    )
    urls = [normalise_ena_url(url) for url in metadata["fastq_ftp"].split(";") if url]
    if len(urls) != 2:
        raise SystemExit(f"{args.accession}: expected two FASTQ URLs, found {len(urls)}")

    left = outdir / "reads_1.fq.gz"
    right = outdir / "reads_2.fq.gz"
    meta_path = outdir / "metadata.json"
    if args.dry_run:
        pairs_written = 0
        subset = {}
    else:
        if not args.force and (left.exists() or right.exists()):
            raise SystemExit(f"{left} or {right} already exists; use --force to overwrite")
        pairs_written = subset_paired_fastq(urls[0], urls[1], left, right, args.max_pairs, args.timeout)
        subset = {
            "left": str(left),
            "right": str(right),
            "left_sha256": sha256_file(left),
            "right_sha256": sha256_file(right),
            "left_bytes": left.stat().st_size,
            "right_bytes": right.stat().st_size,
        }

    report = {
        "accession": args.accession,
        "source": "ENA Portal API",
        "api_url": api_url,
        "retrieved_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "max_pairs": args.max_pairs,
        "expected_scientific_name": args.expected_scientific_name,
        "allow_species_mismatch": args.allow_species_mismatch,
        "pairs_written": pairs_written,
        "metadata": metadata,
        "fastq_urls": urls,
        "subset": subset,
    }
    meta_path.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(meta_path)
    return 0


def fetch_ena_metadata(accession: str, timeout: int) -> tuple[dict[str, str], str]:
    params = {
        "accession": accession,
        "result": "read_run",
        "fields": ",".join(ENA_FIELDS),
        "format": "json",
    }
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(url, timeout=timeout) as response:
        rows = json.loads(response.read().decode())
    if not rows:
        raise SystemExit(f"{accession}: no ENA read_run metadata found")
    if len(rows) > 1:
        rows = [row for row in rows if row.get("run_accession") == accession] or rows
    return rows[0], url


def validate_metadata(metadata: dict[str, str]) -> None:
    strategy = metadata.get("library_strategy", "")
    layout = metadata.get("library_layout", "")
    if strategy.upper() != "RNA-SEQ":
        raise SystemExit(f"{metadata.get('run_accession', '')}: library_strategy is {strategy!r}, not RNA-Seq")
    if layout.upper() != "PAIRED":
        raise SystemExit(f"{metadata.get('run_accession', '')}: library_layout is {layout!r}, not PAIRED")
    if not metadata.get("fastq_ftp"):
        raise SystemExit(f"{metadata.get('run_accession', '')}: no fastq_ftp URLs in ENA metadata")


def validate_expected_scientific_name(
    metadata: dict[str, str],
    expected: str | None,
    allow_mismatch: bool,
) -> None:
    if not expected:
        return
    observed = metadata.get("scientific_name", "")
    if normalize_name(observed) == normalize_name(expected):
        return
    message = (
        f"{metadata.get('run_accession', '')}: scientific_name is {observed!r}, "
        f"expected {expected!r}"
    )
    if allow_mismatch:
        print(f"warning: {message}", file=sys.stderr)
    else:
        raise SystemExit(message)


def normalize_name(value: str) -> str:
    return " ".join(value.lower().replace("_", " ").split())


def normalise_ena_url(value: str) -> str:
    if value.startswith("ftp://"):
        return "https://" + value[len("ftp://") :]
    if value.startswith("http://"):
        return "https://" + value[len("http://") :]
    if value.startswith("https://"):
        return value
    return "https://" + value


def subset_paired_fastq(
    left_url: str,
    right_url: str,
    left_out: Path,
    right_out: Path,
    max_pairs: int,
    timeout: int,
) -> int:
    left_tmp = left_out.with_suffix(left_out.suffix + ".part")
    right_tmp = right_out.with_suffix(right_out.suffix + ".part")
    pairs = 0
    try:
        with open_remote_fastq(left_url, timeout) as left_in, open_remote_fastq(
            right_url, timeout
        ) as right_in, open_gzip_text_for_write(left_tmp) as left_handle, open_gzip_text_for_write(
            right_tmp
        ) as right_handle:
            for _ in range(max_pairs):
                left_record = read_fastq_record(left_in)
                right_record = read_fastq_record(right_in)
                if left_record is None and right_record is None:
                    break
                if left_record is None or right_record is None:
                    raise RuntimeError("paired FASTQ streams ended at different positions")
                if read_core_name(left_record[0]) != read_core_name(right_record[0]):
                    raise RuntimeError(
                        "paired FASTQ read names do not match: "
                        f"{left_record[0].strip()} vs {right_record[0].strip()}"
                    )
                left_handle.writelines(left_record)
                right_handle.writelines(right_record)
                pairs += 1
        os.replace(left_tmp, left_out)
        os.replace(right_tmp, right_out)
    except Exception:
        left_tmp.unlink(missing_ok=True)
        right_tmp.unlink(missing_ok=True)
        raise
    return pairs


def open_remote_fastq(url: str, timeout: int):
    response = urllib.request.urlopen(url, timeout=timeout)
    gzip_handle = gzip.GzipFile(fileobj=response, mode="rb")
    text_handle = io.TextIOWrapper(gzip_handle)
    return ClosingStack(text_handle, gzip_handle, response)


def open_gzip_text_for_write(path: Path):
    raw = path.open("wb")
    gzip_handle = gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=6, mtime=0)
    text_handle = io.TextIOWrapper(gzip_handle)
    return ClosingStack(text_handle, gzip_handle, raw)


class ClosingStack:
    def __init__(self, *handles):
        self.handles = handles

    def __enter__(self):
        return self.handles[0]

    def __exit__(self, exc_type, exc, tb):
        for handle in self.handles:
            try:
                handle.close()
            except Exception:
                pass
        return False


def read_fastq_record(handle) -> list[str] | None:
    first = handle.readline()
    if not first:
        return None
    rest = [handle.readline() for _ in range(3)]
    if any(line == "" for line in rest):
        raise RuntimeError("truncated FASTQ record")
    return [first, *rest]


def read_core_name(header: str) -> str:
    name = header.strip()
    if name.startswith("@"):
        name = name[1:]
    name = name.split()[0]
    if name.endswith("/1") or name.endswith("/2"):
        name = name[:-2]
    return name


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


if __name__ == "__main__":
    raise SystemExit(main())
