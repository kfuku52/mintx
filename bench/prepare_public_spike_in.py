#!/usr/bin/env python3
"""Prepare the pinned E-MTAB-5522 SIRV/ERCC paired-end benchmark.

The selected well (ERR1898120) contains equimolar SIRV E0 and ERCC Mix 1
spike-ins in a biological mouse single-cell RNA-seq library.  SIRV isoforms
provide structural truth; ERCC Mix 1 provides non-uniform abundance truth.
Every downloaded object is tied to a stable accession and verified before it
is used.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import stat
import subprocess
import urllib.request
import zipfile
from collections import defaultdict
from contextlib import suppress
from pathlib import Path
from typing import TextIO

try:
    from .atomic_output import staged_output
except ImportError:
    from atomic_output import staged_output  # type: ignore[no-redef]


SOURCES = {
    "left": {
        "accession": "ERR1898120/1",
        "url": "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR189/000/ERR1898120/ERR1898120_1.fastq.gz",
        "md5": "ea09491fe62a884d31142d6895a4b409",
        "filename": "ERR1898120_1.fastq.gz",
    },
    "right": {
        "accession": "ERR1898120/2",
        "url": "https://ftp.sra.ebi.ac.uk/vol1/fastq/ERR189/000/ERR1898120/ERR1898120_2.fastq.gz",
        "md5": "d33becfdbce15d6ffc1241ea013cc57d",
        "filename": "ERR1898120_2.fastq.gz",
    },
    "sirv_genome": {
        "accession": "ENCFF189VLW",
        "url": "https://www.encodeproject.org/files/ENCFF189VLW/@@download/ENCFF189VLW.fasta.gz",
        "sha256": "06b54f4868dcd737695ee11f5a29053f79329d9b8fcea2125b53ebc02048d3f1",
        "filename": "ENCFF189VLW.fasta.gz",
    },
    "sirv_gtf": {
        "accession": "ENCFF398JOO",
        "url": "https://www.encodeproject.org/files/ENCFF398JOO/@@download/ENCFF398JOO.gtf.gz",
        "sha256": "d3702146ba7dff29af5316a4667ab889803f4dae9e62dce9c8707d90d163a19c",
        "filename": "ENCFF398JOO.gtf.gz",
    },
    "ercc_reference": {
        "accession": "ThermoFisher ERCC92",
        "url": "https://assets.thermofisher.com/TFS-Assets/LSG/manuals/ERCC92.zip",
        "sha256": "8d5f23e997248084cc210061f07f1a51c2f1bf49ea07ee08a9f78bf6ff074807",
        "filename": "ERCC92.zip",
    },
    "ercc_concentrations": {
        "accession": "munrosa/erccdashboard:data/ERCC.RData@main",
        "url": "https://raw.githubusercontent.com/munrosa/erccdashboard/main/data/ERCC.RData",
        "sha256": "eefda35ce4c7358e9c8ccd151f9f416bd9ce37a888e74bba90e3406acf96c0ac",
        "filename": "ERCC.RData",
    },
}

DATASET = {
    "study": "E-MTAB-5522",
    "ena_study": "ERP022251",
    "run": "ERR1898120",
    "sample": "SAMEA103939364",
    "sample_title": "20547_8#10",
    "library": "trophoblast stem cell Smart-seq2; Premixed SIRV E0 + ERCC Mix 1",
    "layout": "paired",
    "read_length": 75,
    "instrument": "Illumina HiSeq 4000",
}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument(
        "--skip-reads",
        action="store_true",
        help="prepare references only (useful for a quick integrity smoke)",
    )
    args = parser.parse_args(argv)

    root = args.root.resolve()
    downloads = root / "downloads"
    data = root / "data"
    reference = root / "reference"
    metadata = root / "metadata"
    for directory in (downloads, data, reference, metadata):
        directory.mkdir(parents=True, exist_ok=True)

    acquired: dict[str, dict[str, object]] = {}
    for name, source in SOURCES.items():
        if args.skip_reads and name in {"left", "right"}:
            continue
        path = downloads / str(source["filename"])
        acquire(path, str(source["url"]), source)
        acquired[name] = file_manifest(path, source)

    sirv_genome = read_fasta(downloads / str(SOURCES["sirv_genome"]["filename"]))
    sirv_gtf = downloads / str(SOURCES["sirv_gtf"]["filename"])
    transcripts, genes = build_transcripts(sirv_genome, sirv_gtf)
    if len(transcripts) != 69:
        raise SystemExit(f"expected 69 SIRV transcripts, found {len(transcripts)}")
    sirv_fasta = reference / "SIRV_E0.transcripts.fa"
    write_fasta(sirv_fasta, transcripts)

    ercc_zip = downloads / str(SOURCES["ercc_reference"]["filename"])
    with zipfile.ZipFile(ercc_zip) as archive:
        ercc_text = archive.read("ERCC92.fa").decode("ascii")
    ercc = parse_fasta_lines(ercc_text.splitlines())
    if len(ercc) != 92:
        raise SystemExit(f"expected 92 ERCC transcripts, found {len(ercc)}")
    ercc_fasta = reference / "ERCC92.fa"
    write_fasta(ercc_fasta, ercc)

    ercc_concentrations = extract_ercc_mix1(
        downloads / str(SOURCES["ercc_concentrations"]["filename"]),
        args.rscript,
    )
    if set(ercc_concentrations) != set(ercc):
        missing = sorted(set(ercc) - set(ercc_concentrations))
        extra = sorted(set(ercc_concentrations) - set(ercc))
        raise SystemExit(
            f"ERCC sequence/concentration mismatch: missing={missing}, extra={extra}"
        )

    combined = reference / "SIRV_ERCC.truth.fa"
    write_fasta(combined, {**transcripts, **ercc})
    concentrations = reference / "SIRV_ERCC.truth.tsv"
    write_concentrations(concentrations, transcripts, genes, ercc_concentrations)

    prepared: dict[str, object] = {
        "sirv_transcripts": sequence_manifest(sirv_fasta, transcripts),
        "ercc_transcripts": sequence_manifest(ercc_fasta, ercc),
        "combined_truth": sequence_manifest(combined, {**transcripts, **ercc}),
        "concentrations": file_manifest(concentrations),
    }

    if not args.skip_reads:
        left_download = downloads / str(SOURCES["left"]["filename"])
        right_download = downloads / str(SOURCES["right"]["filename"])
        left = data / str(SOURCES["left"]["filename"])
        right = data / str(SOURCES["right"]["filename"])
        link_or_copy(left_download, left)
        link_or_copy(right_download, right)
        pairs, bases = validate_paired_fastq(left, right)
        prepared["reads"] = {
            "left": str(left),
            "right": str(right),
            "pairs": pairs,
            "bases": bases,
            "left_sha256": digest(left, "sha256"),
            "right_sha256": digest(right, "sha256"),
        }

    manifest = {
        "schema": 1,
        "dataset": DATASET,
        "roles": {
            "SIRV": "69 equimolar isoforms used for structural recovery, precision, and chimera metrics",
            "ERCC": "92 Mix-1 controls used for abundance rank correlation",
        },
        "sources": acquired,
        "prepared": prepared,
    }
    manifest_path = metadata / "input_manifest.json"
    atomic_write_text(manifest_path, json.dumps(manifest, indent=2) + "\n")
    print(manifest_path)
    return 0


def acquire(path: Path, url: str, expected: dict[str, object]) -> None:
    if path.is_file():
        if checksums_match(path, expected):
            return
        if path.is_symlink():
            raise SystemExit(f"refusing to replace non-matching cache link: {path}")
    elif path.exists() or path.is_symlink():
        raise SystemExit(f"expected a regular file: {path}")

    request = urllib.request.Request(url, headers={"User-Agent": "mintx-benchmark/1"})
    with staged_output(path) as partial:
        with urllib.request.urlopen(request) as response, partial.open("wb") as output:
            shutil.copyfileobj(response, output, length=1024 * 1024)
        if not checksums_match(partial, expected):
            observed = {
                algorithm: digest(partial, algorithm)
                for algorithm in ("md5", "sha256")
                if algorithm in expected
            }
            raise SystemExit(
                f"checksum mismatch for {url}: expected={expected}, observed={observed}"
            )


def checksums_match(path: Path, expected: dict[str, object]) -> bool:
    checks = [
        digest(path, algorithm) == str(expected[algorithm])
        for algorithm in ("md5", "sha256")
        if algorithm in expected
    ]
    return bool(checks) and all(checks)


def digest(path: Path, algorithm: str = "sha256") -> str:
    checksum = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            checksum.update(block)
    return checksum.hexdigest()


def file_manifest(path: Path, source: dict[str, object] | None = None) -> dict[str, object]:
    result: dict[str, object] = {
        "path": str(path),
        "bytes": path.stat().st_size,
        "sha256": digest(path),
    }
    if source is not None:
        result.update(
            {
                "accession": source.get("accession", ""),
                "url": source.get("url", ""),
            }
        )
        if "md5" in source:
            result["md5"] = digest(path, "md5")
    return result


def sequence_manifest(path: Path, sequences: dict[str, str]) -> dict[str, object]:
    result = file_manifest(path)
    result["records"] = len(sequences)
    result["bases"] = sum(map(len, sequences.values()))
    return result


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_fasta(path: Path) -> dict[str, str]:
    with open_text(path) as handle:
        return parse_fasta_lines(handle)


def parse_fasta_lines(lines: object) -> dict[str, str]:
    sequences: dict[str, list[str]] = {}
    current: str | None = None
    for raw in lines:  # type: ignore[union-attr]
        line = str(raw).strip()
        if not line:
            continue
        if line.startswith(">"):
            current = line[1:].split()[0]
            if current in sequences:
                raise ValueError(f"duplicate FASTA identifier: {current}")
            sequences[current] = []
        elif current is None:
            raise ValueError("sequence before first FASTA header")
        else:
            sequences[current].append(line.upper())
    return {name: "".join(parts) for name, parts in sequences.items()}


def build_transcripts(
    genome: dict[str, str], gtf_path: Path
) -> tuple[dict[str, str], dict[str, str]]:
    exons: dict[str, list[tuple[str, int, int, str]]] = defaultdict(list)
    genes: dict[str, str] = {}
    with open_text(gtf_path) as handle:
        for raw in handle:
            if raw.startswith("#") or not raw.strip():
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "exon":
                continue
            attrs = parse_gtf_attributes(fields[8])
            transcript = attrs.get("transcript_id")
            gene = attrs.get("gene_id")
            if not transcript or not gene:
                raise ValueError(f"missing transcript_id/gene_id in {raw.rstrip()}")
            start = int(fields[3]) - 1
            end = int(fields[4])
            exons[transcript].append((fields[0], start, end, fields[6]))
            genes[transcript] = gene

    transcripts: dict[str, str] = {}
    for transcript in sorted(exons):
        rows = exons[transcript]
        contigs = {row[0] for row in rows}
        strands = {row[3] for row in rows}
        if len(contigs) != 1 or len(strands) != 1:
            raise ValueError(f"inconsistent exon coordinates for {transcript}")
        contig = next(iter(contigs))
        strand = next(iter(strands))
        if contig not in genome:
            raise ValueError(f"missing GTF contig {contig!r}")
        ordered = sorted(rows, key=lambda row: (row[1], row[2]))
        sequence = "".join(genome[contig][start:end] for _, start, end, _ in ordered)
        transcripts[transcript] = reverse_complement(sequence) if strand == "-" else sequence
    return transcripts, genes


def parse_gtf_attributes(text: str) -> dict[str, str]:
    return {
        match.group(1): match.group(2)
        for match in re.finditer(r'(\S+)\s+"([^"]*)"\s*;?', text)
    }


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def write_fasta(path: Path, sequences: dict[str, str]) -> None:
    lines: list[str] = []
    for name, sequence in sequences.items():
        lines.append(f">{name}")
        lines.extend(sequence[index : index + 80] for index in range(0, len(sequence), 80))
    atomic_write_text(path, "\n".join(lines) + "\n")


def extract_ercc_mix1(path: Path, rscript: str) -> dict[str, float]:
    executable = shutil.which(rscript)
    if executable is None:
        raise SystemExit(
            f"{rscript!r} is required once to extract the pinned NIST erccdashboard truth"
        )
    expression = (
        "load(commandArgs(TRUE)[1]); "
        "x <- ERCCMix1and2[ERCCMix1and2$Mix1Conc.Attomoles_ul > 0, "
        "c('ERCC.AMB.Expected','Mix1Conc.Attomoles_ul')]; "
        "write.table(x, sep='\\t', row.names=FALSE, quote=FALSE)"
    )
    completed = subprocess.run(
        [executable, "-e", expression, str(path)],
        check=True,
        text=True,
        stdout=subprocess.PIPE,
    )
    rows = list(csv.DictReader(completed.stdout.splitlines(), delimiter="\t"))
    return {
        row["ERCC.AMB.Expected"]: float(row["Mix1Conc.Attomoles_ul"])
        for row in rows
    }


def write_concentrations(
    path: Path,
    sirv: dict[str, str],
    sirv_genes: dict[str, str],
    ercc: dict[str, float],
) -> None:
    lines = ["transcript\tgene\tconcentration\tstructural\tabundance\tspike_class"]
    for transcript in sirv:
        lines.append(f"{transcript}\t{sirv_genes[transcript]}\t1\t1\t0\tSIRV")
    for transcript in sorted(ercc):
        lines.append(f"{transcript}\t{transcript}\t{ercc[transcript]:.15g}\t0\t1\tERCC")
    atomic_write_text(path, "\n".join(lines) + "\n")


def link_or_copy(source: Path, destination: Path) -> None:
    if not stat.S_ISREG(source.stat().st_mode):
        raise SystemExit(f"expected a regular file: {source}")
    if destination.exists() or destination.is_symlink():
        if not destination.is_file():
            raise SystemExit(f"expected a regular file: {destination}")
        if destination.samefile(source):
            return
        if digest(destination) == digest(source):
            return
        raise SystemExit(f"refusing to replace non-matching input: {destination}")
    try:
        destination.hardlink_to(source)
    except FileExistsError:
        raise
    except (OSError, NotImplementedError):
        _copy_exclusive(source, destination)


def _copy_exclusive(source: Path, destination: Path) -> None:
    created = None
    try:
        with source.open("rb") as src, destination.open("xb") as dst:
            created = os.fstat(dst.fileno())
            shutil.copyfileobj(src, dst, length=1024 * 1024)
            dst.flush()
            # The destination name may now belong to a different writer.
            info = os.fstat(src.fileno())
            if os.chmod in os.supports_fd:
                os.chmod(dst.fileno(), stat.S_IMODE(info.st_mode))
            if os.utime in os.supports_fd:
                os.utime(dst.fileno(), ns=(info.st_atime_ns, info.st_mtime_ns))
    except BaseException:
        if created is not None:
            with suppress(FileNotFoundError):
                if os.path.samestat(created, destination.lstat()):
                    destination.unlink()
        raise


def validate_paired_fastq(left: Path, right: Path) -> tuple[int, int]:
    pairs = 0
    bases = 0
    with gzip.open(left, "rt") as left_handle, gzip.open(right, "rt") as right_handle:
        while True:
            left_record = read_fastq_record(left_handle)
            right_record = read_fastq_record(right_handle)
            if left_record is None and right_record is None:
                break
            if left_record is None or right_record is None:
                raise SystemExit("paired FASTQ files contain different record counts")
            left_name, left_seq, left_qual = left_record
            right_name, right_seq, right_qual = right_record
            if normalize_read_id(left_name) != normalize_read_id(right_name):
                raise SystemExit(f"paired FASTQ identifier mismatch: {left_name} / {right_name}")
            if len(left_seq) != len(left_qual) or len(right_seq) != len(right_qual):
                raise SystemExit(f"FASTQ sequence/quality mismatch at {left_name}")
            pairs += 1
            bases += len(left_seq) + len(right_seq)
    return pairs, bases


def read_fastq_record(handle: TextIO) -> tuple[str, str, str] | None:
    name = handle.readline()
    if not name:
        return None
    sequence = handle.readline().rstrip("\r\n")
    plus = handle.readline()
    quality = handle.readline().rstrip("\r\n")
    if not name.startswith("@") or not plus.startswith("+") or not quality:
        raise SystemExit(f"malformed four-line FASTQ record near {name.rstrip()}")
    return name[1:].strip(), sequence, quality


def normalize_read_id(name: str) -> str:
    token = name.split()[0]
    if token.endswith("/1") or token.endswith("/2"):
        token = token[:-2]
    return token


def atomic_write_text(path: Path, text: str) -> None:
    with staged_output(path) as temporary:
        temporary.write_text(text)


if __name__ == "__main__":
    raise SystemExit(main())
