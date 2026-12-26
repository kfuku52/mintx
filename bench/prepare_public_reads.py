#!/usr/bin/env python3
"""Fetch a small paired-end RNA-seq subset from ENA for public-data benchmarks."""

from __future__ import annotations

import argparse
import datetime as dt
import errno
import gzip
import hashlib
import http.client
import io
import json
import os
import sys
import urllib.error
import urllib.parse
import urllib.request
from contextlib import ExitStack, contextmanager
from pathlib import Path
from shutil import copyfileobj, rmtree
from tempfile import TemporaryDirectory, mkdtemp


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
    parser = argparse.ArgumentParser(
        epilog=(
            "Flat mode publishes files one at a time. On filesystems without hard links, "
            "the default mode creates each FASTQ exclusively. Readers may see a partial "
            "file while it is being copied."
        )
    )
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
    parser.add_argument("--atomic-generation", action="store_true", help="publish the complete subset via an immutable directory named in CURRENT")
    parser.add_argument("--timeout", type=int, default=60, help="network timeout in seconds")
    args = parser.parse_args()

    if args.max_pairs <= 0:
        raise SystemExit("--max-pairs must be positive")
    if args.timeout <= 0:
        raise SystemExit("--timeout must be positive")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    _preflight(outdir, args)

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

    # Another writer may have published during the metadata lookup.
    _preflight(outdir, args)
    stage = Path(mkdtemp(prefix=".mintx-reads-", dir=outdir))
    published_generation = False
    try:
        left, right, meta = _subset_paths(stage)
        final = stage if args.atomic_generation else outdir
        pairs = 0
        subset = {}
        if not args.dry_run:
            pairs = subset_paired_fastq(urls[0], urls[1], left, right, args.max_pairs, args.timeout)
            subset = {
                "left": str(final / left.name),
                "right": str(final / right.name),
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
            "pairs_written": pairs,
            "metadata": metadata,
            "fastq_urls": urls,
            "subset": subset,
        }
        meta.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        if args.dry_run:
            destination = _dry_run_destination(outdir)
            os.replace(meta, destination)
        elif args.atomic_generation:
            current = outdir / "CURRENT"
            validate_destination(current, overwrite=args.force)
            with TemporaryDirectory(dir=outdir) as switch:
                pointer = Path(switch) / "CURRENT"
                pointer.write_text(stage.name + "\n")
                published_generation = True
                try:
                    if args.force:
                        os.replace(pointer, current)
                    else:
                        os.link(pointer, current)
                except OSError:
                    published_generation = False
                    raise
            destination = meta
        else:
            destination = _publish_flat((left, right), meta, outdir, force=args.force)
        print(destination)
    finally:
        if not published_generation:
            rmtree(stage)
    return 0


def _subset_paths(folder: Path) -> tuple[Path, Path, Path]:
    return folder / "reads_1.fq.gz", folder / "reads_2.fq.gz", folder / "metadata.json"


def _preflight(outdir: Path, args: argparse.Namespace) -> None:
    if args.dry_run:
        _dry_run_destination(outdir)
    elif args.atomic_generation:
        validate_destination(outdir / "CURRENT", overwrite=args.force)
    else:
        left, right, meta = _subset_paths(outdir)
        _check_flat_destinations((left, right), meta, force=args.force)


def _dry_run_destination(outdir: Path) -> Path:
    left, right, meta = _subset_paths(outdir)
    if any(path.exists() for path in (outdir / "CURRENT", left, right, meta)):
        meta = outdir / "metadata.preview.json"
    validate_destination(meta)
    return meta


def validate_destination(path: Path, *, overwrite: bool = True) -> None:
    if path.exists() or path.is_symlink():
        if not path.is_file():
            raise SystemExit(f"{path}: destination is not a regular file")
        if not overwrite:
            raise _subset_conflict(path)


def _subset_conflict(path: Path) -> SystemExit:
    return SystemExit(f"{path}: subset already exists; use --force to overwrite")


def _check_flat_destinations(reads: tuple[Path, Path], meta: Path, *, force: bool) -> None:
    for target in reads:
        validate_destination(target, overwrite=force)
    validate_destination(meta)


def _publish_flat(reads: tuple[Path, Path], meta: Path, outdir: Path, *, force: bool) -> Path:
    """Check all destinations after staging, then install each file separately."""
    targets = tuple(outdir / source.name for source in reads)
    destination = outdir / meta.name
    _check_flat_destinations(targets, destination, force=force)

    with ExitStack() as pins, ExitStack() as rollback:
        for source, target in zip(reads, targets, strict=True):
            if force:
                os.replace(source, target)
            else:
                try:
                    _install_flat_read(source, target, rollback, pins)
                except FileExistsError as exc:
                    raise _subset_conflict(target) from exc
        os.replace(meta, destination)  # May supersede a dry-run report.
        rollback.pop_all()
    return destination


def _install_flat_read(source: Path, target: Path, rollback: ExitStack, pins: ExitStack) -> None:
    staged = source.lstat()
    try:
        os.link(source, target)
    except OSError as exc:
        if exc.errno not in (errno.ENOTSUP, errno.EOPNOTSUPP, errno.ENOSYS):
            raise
    else:
        rollback.callback(_rollback_flat_read, staged, target)
        return

    with source.open("rb") as src, target.open("xb") as dst:
        rollback.callback(_rollback_flat_read, os.fstat(dst.fileno()), target)
        # Keep the inode from being reused if a writer removes our copy before rollback.
        pins.callback(os.close, os.dup(dst.fileno()))
        copyfileobj(src, dst)


def _rollback_flat_read(ours: os.stat_result, target: Path) -> None:
    saved = None
    try:
        if not os.path.samestat(ours, target.lstat()):
            return

        # A writer can swap target after lstat. Recheck under a private name
        # outside staging so cleanup cannot discard a displaced replacement.
        holding = Path(mkdtemp(prefix=".mintx-rollback-", dir=target.parent))
        try:
            saved = target.rename(holding / target.name)
        except OSError:
            holding.rmdir()
            raise
        if not os.path.samestat(ours, saved.lstat()):
            # Restore without overwriting a still newer entry. On conflict
            # leave the displaced file in holding for recovery.
            os.link(saved, target, follow_symlinks=False)
        saved.unlink()
        holding.rmdir()
    except OSError as exc:
        if saved is not None:
            print(f"warning: incomplete rollback of {target}, check {saved}: {exc}", file=sys.stderr)
        elif not isinstance(exc, FileNotFoundError):
            print(f"warning: could not roll back {target}: {exc}", file=sys.stderr)


def _metadata_failure_reason(exc: OSError | http.client.HTTPException) -> str:
    if isinstance(exc, urllib.error.HTTPError):
        return f"HTTP {exc.code} {exc.reason}"
    reason = exc.reason if isinstance(exc, urllib.error.URLError) else exc
    if isinstance(reason, TimeoutError):
        return f"{str(reason) or 'timed out'}. Try increasing --timeout"
    if isinstance(reason, http.client.IncompleteRead):
        return f"incomplete HTTP response ({len(reason.partial)} bytes received). Retry the request"
    if isinstance(reason, http.client.HTTPException):
        # Protocol errors such as BadStatusLine can contain raw server data.
        return f"HTTP protocol error ({type(reason).__name__})"
    return str(reason) or type(reason).__name__


def fetch_ena_metadata(accession: str, timeout: int) -> tuple[dict[str, str], str]:
    params = {
        "accession": accession,
        "result": "read_run",
        "fields": ",".join(ENA_FIELDS),
        "format": "json",
    }
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode(params)
    operation = "open"
    try:
        with urllib.request.urlopen(url, timeout=timeout) as response:
            operation = "read"
            body = response.read()
    except (OSError, http.client.HTTPException) as exc:
        raise SystemExit(
            f"{accession}: failed to {operation} ENA read_run metadata: {_metadata_failure_reason(exc)}"
        ) from exc
    try:
        rows = json.loads(body.decode())
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise SystemExit(f"{accession}: invalid ENA read_run JSON: {exc}") from exc
    if not isinstance(rows, list):
        raise SystemExit(f"{accession}: expected a list of ENA read_run rows")
    if not rows:
        raise SystemExit(f"{accession}: no ENA read_run metadata found")

    matches = []
    for index, row in enumerate(rows, 1):
        if not isinstance(row, dict):
            raise SystemExit(f"{accession}: ENA row {index} must be an object")
        run = row.get("run_accession")
        if not isinstance(run, str) or not run.strip():
            raise SystemExit(f"{accession}: ENA row {index} has missing or invalid run_accession")
        for field in ("library_strategy", "library_layout", "fastq_ftp", "scientific_name"):
            if field in row and not isinstance(row[field], str):
                raise SystemExit(f"{accession}: ENA row {index} field {field} must be a string")
        if run == accession:
            matches.append(row)
    if not matches:
        first = rows[0]["run_accession"]
        raise SystemExit(f"{accession}: no exact ENA run_accession match (first result {first!r})")
    if len(matches) > 1:
        raise SystemExit(f"{accession}: ambiguous ENA response, {len(matches)} matching run_accession rows")
    return matches[0], url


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
    pairs = 0
    with open_remote_fastq(left_url, timeout) as left_in, open_remote_fastq(
        right_url, timeout
    ) as right_in, open_gzip_text_for_write(left_out) as left_handle, open_gzip_text_for_write(
        right_out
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
    if not pairs:
        raise RuntimeError("empty paired FASTQ subset: no read pairs found")
    return pairs


@contextmanager
def open_remote_fastq(url: str, timeout: int):
    with urllib.request.urlopen(url, timeout=timeout) as response:
        with gzip.open(response, "rt") as text:
            yield text


@contextmanager
def open_gzip_text_for_write(path: Path):
    with path.open("wb") as raw, gzip.GzipFile(filename=path.name + ".part", fileobj=raw, mode="wb", compresslevel=6, mtime=0) as compressed:
        with io.TextIOWrapper(compressed) as text:
            yield text


def read_fastq_record(handle) -> list[str] | None:
    first = handle.readline()
    if not first:
        return None
    sequence, separator, quality = (handle.readline() for _ in range(3))
    if not sequence or not separator or not quality:
        raise RuntimeError("truncated FASTQ record")
    if not first.startswith("@"):
        raise RuntimeError("FASTQ header must start with @")
    if len(first) < 2 or first[1].isspace() or not read_core_name(first):
        raise RuntimeError("empty FASTQ read name")
    if not separator.startswith("+"):
        raise RuntimeError("FASTQ separator must start with +")
    if sequence.isspace():
        raise RuntimeError("empty FASTQ sequence")
    if len(sequence.rstrip("\r\n")) != len(quality.rstrip("\r\n")):
        raise RuntimeError("FASTQ sequence and quality lengths differ")
    return [first, sequence, separator, quality]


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
