#!/usr/bin/env python3
"""Prepare public transcript references for MinTx semi-real simulation.

The output directory contains:

* real_transcripts.fa
* gene_map.tsv
* expression.tsv
* metadata.json

The FASTA is intentionally plain text, because ``mintx simulate`` currently
expects an uncompressed transcript FASTA.
"""

from __future__ import annotations

import argparse
import csv
import datetime as dt
import errno
import gzip
import html.parser
import json
import os
import re
import shutil
import stat
import sys
import urllib.parse
import urllib.request
from contextlib import suppress
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Iterable, TextIO

if __package__:
    from .atomic_output import staged_output
else:
    from atomic_output import staged_output


GENCODE_BASES = {
    "human": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/",
    "homo_sapiens": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/",
    "mouse": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/latest_release/",
    "mus_musculus": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/latest_release/",
}

ENSEMBL_DIVISIONS = {"vertebrates", "plants", "fungi", "protists", "metazoa"}


@dataclass
class TranscriptRecord:
    transcript_id: str
    gene_id: str
    seq: str
    source_header: str
    gene_symbol: str = ""
    transcript_biotype: str = ""


@dataclass
class PreparedInputs:
    provider: str
    species: str
    division: str
    transcript_source: str
    annotation_source: str | None


class LinkParser(html.parser.HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.links: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        if tag != "a":
            return
        for name, value in attrs:
            if name == "href" and value:
                self.links.append(value)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Download/format GENCODE or Ensembl cDNA FASTA for MinTx simulation."
    )
    parser.add_argument("--provider", choices=["gencode", "ensembl"], required=True)
    parser.add_argument(
        "--species",
        required=True,
        help=(
            "GENCODE: human/mouse/homo_sapiens/mus_musculus. "
            "Ensembl: FTP species directory, e.g. homo_sapiens or arabidopsis_thaliana."
        ),
    )
    parser.add_argument(
        "--division",
        default="vertebrates",
        choices=sorted(ENSEMBL_DIVISIONS),
        help="Ensembl division. Use plants/fungi/protists/metazoa for Ensembl Genomes.",
    )
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument(
        "--transcript-fasta",
        help="Optional local path or URL overriding provider auto-discovery.",
    )
    parser.add_argument(
        "--annotation",
        help="Optional GTF/GFF3 local path or URL recorded in metadata. FASTA headers are used first.",
    )
    parser.add_argument(
        "--download-annotation",
        action="store_true",
        help="Also auto-discover and cache provider GTF/GFF3 annotation when --annotation is absent.",
    )
    parser.add_argument(
        "--expression-tsv",
        type=Path,
        help="Optional id<TAB>weight table. IDs may be transcript IDs, gene IDs, or gene symbols.",
    )
    parser.add_argument(
        "--expression-gct",
        type=Path,
        help="Optional GTEx/Expression-Atlas-style GCT expression matrix.",
    )
    parser.add_argument(
        "--expression-tissue",
        help="Column name to use from --expression-gct. Required when a GCT has several value columns.",
    )
    parser.add_argument(
        "--gene-expression-mode",
        choices=["split", "copy"],
        default="split",
        help=(
            "When expression is gene-level, split it equally across that gene's transcripts "
            "or copy the same weight to every transcript."
        ),
    )
    parser.add_argument(
        "--copy-group-source",
        choices=["none", "gene"],
        default="none",
        help=(
            "How to fill gene_map.tsv copy_group. 'gene' evaluates isoform/copy separation "
            "within each gene; 'none' leaves paralog grouping unspecified."
        ),
    )
    parser.add_argument(
        "--include-biotype",
        action="append",
        default=[],
        help="Keep only this transcript biotype. May be repeated or comma-separated.",
    )
    parser.add_argument("--min-transcript-len", type=int, default=0)
    parser.add_argument(
        "--max-transcripts",
        type=int,
        default=0,
        help="Optional cap after filtering; useful for smoke tests.",
    )
    parser.add_argument(
        "--default-expression-weight",
        type=float,
        default=1.0,
        help="Weight assigned when no expression source matches a transcript.",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Overwrite existing output files. Download cache files are reused when present.",
    )
    args = parser.parse_args()

    if args.min_transcript_len < 0:
        parser.error("--min-transcript-len must be >= 0")
    if args.max_transcripts < 0:
        parser.error("--max-transcripts must be >= 0")
    if args.default_expression_weight < 0 or not is_finite(args.default_expression_weight):
        parser.error("--default-expression-weight must be finite and >= 0")
    if args.expression_tsv and args.expression_gct:
        parser.error("use only one of --expression-tsv or --expression-gct")

    inputs = resolve_inputs(args)
    prepare_reference(args, inputs)
    return 0


def resolve_inputs(args: argparse.Namespace) -> PreparedInputs:
    provider = args.provider
    species = args.species
    division = args.division
    annotation_source = args.annotation

    if args.transcript_fasta:
        transcript_source = args.transcript_fasta
    elif provider == "gencode":
        base_url = GENCODE_BASES.get(species)
        if base_url is None:
            raise SystemExit(
                "GENCODE provider currently supports human/mouse "
                "(or homo_sapiens/mus_musculus)."
            )
        transcript_source = choose_gencode_transcript_url(base_url)
        if annotation_source is None and args.download_annotation:
            annotation_source = choose_optional_url(base_url, r"gencode\.v[^/]+\.annotation\.gff3\.gz$")
    else:
        transcript_source = choose_ensembl_cdna_url(species, division)
        if annotation_source is None and args.download_annotation:
            annotation_source = choose_ensembl_annotation_url(species, division)

    return PreparedInputs(
        provider=provider,
        species=species,
        division=division,
        transcript_source=transcript_source,
        annotation_source=annotation_source,
    )


def file_identity(path: Path, *, output: bool = False) -> tuple[int, int] | Path:
    try:
        info = path.lstat() if output else path.stat()
    except FileNotFoundError:
        # An annotation can be recorded without being opened, even if it is missing.
        return path.resolve()
    except OSError as exc:
        raise SystemExit(f"cannot inspect {path}: {exc}") from exc

    if output:
        if stat.S_ISLNK(info.st_mode):
            raise SystemExit(f"refusing to write output symlink: {path}")
        if not stat.S_ISREG(info.st_mode):
            raise SystemExit(f"output is not a regular file: {path}")
    return info.st_dev, info.st_ino


def validate_outputs(outputs: Iterable[Path], sources: Iterable[Path | None]) -> None:
    used = {file_identity(path): f"input {path}" for path in sources if path is not None}
    for path in outputs:
        identity = file_identity(path, output=True)
        if identity in used:
            raise SystemExit(f"refusing to write output {path}: same file as {used[identity]}")
        used[identity] = f"output {path}"


def refuse_overwrite(existing: Iterable[Path]) -> None:
    joined = ", ".join(str(path) for path in existing)
    if joined:
        raise SystemExit(f"refusing to overwrite existing output(s): {joined}; pass --force")


def install_new_output(temp: Path, output: Path) -> None:
    """Create the output exclusively, copying only when hard links are unsupported."""
    try:
        output.hardlink_to(temp)
        return
    except NotImplementedError:
        pass
    except OSError as exc:
        if exc.errno not in (errno.ENOTSUP, errno.EOPNOTSUPP, errno.ENOSYS):
            raise

    created = None
    try:
        with temp.open("rb") as source, output.open("xb") as target:
            created = os.fstat(target.fileno())
            shutil.copyfileobj(source, target)
    except BaseException:
        # The name may have been replaced while we were copying.
        with suppress(FileNotFoundError):
            if created is not None and os.path.samestat(created, output.lstat()):
                output.unlink()
        raise


def install_outputs(
    staged: dict[Path, Path], sources: Iterable[Path | None], *, force: bool
) -> None:
    """Recheck all destinations, then install sequentially with metadata last."""
    if force:
        # Apply prior permissions to the new files before replacing any names.
        for output, temp in staged.items():
            try:
                mode = output.lstat().st_mode
            except FileNotFoundError:
                continue
            if stat.S_ISREG(mode):
                temp.chmod(mode & 0o777)
    else:
        refuse_overwrite(output for output in staged if output.exists())

    validate_outputs(staged, sources)
    for output, temp in staged.items():
        if force:
            temp.replace(output)
        else:
            try:
                install_new_output(temp, output)
            except FileExistsError:
                refuse_overwrite([output])


def prepare_reference(args: argparse.Namespace, inputs: PreparedInputs) -> None:
    outdir: Path = args.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    source_dir = outdir / "source"
    source_dir.mkdir(exist_ok=True)

    transcript_output = outdir / "real_transcripts.fa"
    gene_map_output = outdir / "gene_map.tsv"
    expression_output = outdir / "expression.tsv"
    metadata_output = outdir / "metadata.json"
    outputs = [transcript_output, gene_map_output, expression_output, metadata_output]
    if not args.force:
        refuse_overwrite(path for path in outputs if path.exists())

    transcript_path = fetch_to_cache(inputs.transcript_source, source_dir, outputs=outputs)
    annotation_path = (
        fetch_to_cache(inputs.annotation_source, source_dir, outputs=outputs)
        if inputs.annotation_source
        else None
    )
    sources = [transcript_path, annotation_path, args.expression_tsv, args.expression_gct]
    validate_outputs(outputs, sources)

    biotypes = parse_include_biotypes(args.include_biotype)
    records_in = 0
    records_written = 0
    records_skipped_len = 0
    records_skipped_biotype = 0
    records: list[TranscriptRecord] = []

    for record in iter_fasta_records(transcript_path, args.provider):
        records_in += 1
        if args.min_transcript_len and len(record.seq) < args.min_transcript_len:
            records_skipped_len += 1
            continue
        if biotypes and record.transcript_biotype not in biotypes:
            records_skipped_biotype += 1
            continue
        records.append(record)
        records_written += 1
        if args.max_transcripts and records_written >= args.max_transcripts:
            break

    if not records:
        raise SystemExit("no transcript records survived filtering")

    expression_source = None
    expression = {}
    expression_columns: list[str] = []
    if args.expression_tsv:
        expression_source = str(args.expression_tsv)
        expression = read_expression_tsv(args.expression_tsv)
    elif args.expression_gct:
        expression_source = str(args.expression_gct)
        expression, expression_columns = read_expression_gct(args.expression_gct, args.expression_tissue)

    weights, expression_hits = resolve_expression_weights(
        records,
        expression,
        args.default_expression_weight,
        args.gene_expression_mode,
    )

    metadata = {
        "prepared_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "provider": inputs.provider,
        "species": inputs.species,
        "division": inputs.division,
        "sources": {
            "transcript_fasta": inputs.transcript_source,
            "annotation": inputs.annotation_source,
            "expression": expression_source,
        },
        "cached_files": {
            "transcript_fasta": str(transcript_path),
            "annotation": str(annotation_path) if annotation_path else None,
        },
        "outputs": {
            "transcript_fasta": str(transcript_output),
            "gene_map": str(gene_map_output),
            "expression_tsv": str(expression_output),
        },
        "filters": {
            "include_biotype": sorted(biotypes),
            "min_transcript_len": args.min_transcript_len,
            "max_transcripts": args.max_transcripts,
        },
        "expression": {
            "default_weight": args.default_expression_weight,
            "gene_expression_mode": args.gene_expression_mode,
            "gct_tissue": args.expression_tissue,
            "gct_columns": expression_columns,
            **expression_hits,
        },
        "copy_group_source": args.copy_group_source,
        "records_in": records_in,
        "records_written": len(records),
        "records_skipped_len": records_skipped_len,
        "records_skipped_biotype": records_skipped_biotype,
        "records_with_gene_id": sum(1 for record in records if record.gene_id),
        "records_with_gene_symbol": sum(1 for record in records if record.gene_symbol),
        "records_with_biotype": sum(1 for record in records if record.transcript_biotype),
    }
    with TemporaryDirectory(dir=outdir) as directory:
        staged = {path: Path(directory) / path.name for path in outputs}
        write_real_transcripts(staged[transcript_output], records)
        write_gene_map(staged[gene_map_output], records, args.copy_group_source)
        write_expression(staged[expression_output], records, weights)
        with staged[metadata_output].open("w") as handle:
            json.dump(metadata, handle, indent=2, sort_keys=True)
            handle.write("\n")

        install_outputs(staged, sources, force=args.force)

    print(
        "prepared "
        f"{len(records)} transcript(s) in {outdir} "
        f"from {inputs.provider}:{inputs.species}",
        file=sys.stderr,
    )


def choose_gencode_transcript_url(base_url: str) -> str:
    return choose_required_url(base_url, r"gencode\.v[^/]+\.transcripts\.fa\.gz$")


def choose_ensembl_cdna_url(species: str, division: str) -> str:
    if division == "vertebrates":
        base_url = f"https://ftp.ensembl.org/pub/current_fasta/{species}/cdna/"
    else:
        base_url = (
            "https://ftp.ensemblgenomes.ebi.ac.uk/pub/"
            f"current/{division}/fasta/{species}/cdna/"
        )
    return choose_required_url(base_url, r"\.cdna\.all\.fa\.gz$")


def choose_ensembl_annotation_url(species: str, division: str) -> str | None:
    if division == "vertebrates":
        base_url = f"https://ftp.ensembl.org/pub/current_gff3/{species}/"
        return choose_optional_url(base_url, r"\.gff3\.gz$")
    base_url = f"https://ftp.ensemblgenomes.ebi.ac.uk/pub/current/{division}/gtf/{species}/"
    return choose_optional_url(base_url, r"\.gtf\.gz$")


def choose_required_url(base_url: str, pattern: str) -> str:
    chosen = choose_optional_url(base_url, pattern)
    if chosen is None:
        raise SystemExit(f"could not find file matching {pattern!r} in {base_url}")
    return chosen


def choose_optional_url(base_url: str, pattern: str) -> str | None:
    try:
        links = list_url_links(base_url)
    except Exception as exc:  # pragma: no cover - exercised in real network use
        print(f"warning: could not list {base_url}: {exc}", file=sys.stderr)
        return None
    regex = re.compile(pattern)
    candidates = [link for link in links if regex.search(link)]
    if not candidates:
        return None

    def rank(link: str) -> tuple[int, str]:
        lower = link.lower()
        penalty = 0
        if "abinitio" in lower:
            penalty += 20
        if ".chr." in lower or ".chromosome." in lower:
            penalty += 10
        if "patch_hapl" in lower:
            penalty += 5
        return (penalty, natural_sort_key(link))

    candidates.sort(key=rank)
    return urllib.parse.urljoin(base_url, candidates[0])


def list_url_links(url: str) -> list[str]:
    with urllib.request.urlopen(url, timeout=60) as response:
        html = response.read().decode("utf-8", "replace")
    parser = LinkParser()
    parser.feed(html)
    return [link for link in parser.links if not link.startswith("?") and link not in {"../", "/"}]


def natural_sort_key(text: str) -> str:
    return re.sub(r"\d+", lambda m: f"{int(m.group()):012d}", text)


def fetch_to_cache(
    source: str | None, cache_dir: Path, *, outputs: Iterable[Path] = ()
) -> Path | None:
    if source is None:
        return None
    parsed = urllib.parse.urlparse(source)
    if parsed.scheme in {"http", "https", "ftp"}:
        name = Path(parsed.path).name
        if not name:
            raise SystemExit(f"could not derive file name from URL: {source}")
        dest = cache_dir / name
        if dest.is_file():
            return dest
        if dest.exists() or dest.is_symlink():
            raise SystemExit(f"cache path is not a regular file: {dest}")
        # A symlinked cache directory can redirect the download to a result path.
        validate_outputs(outputs, [dest])
        print(f"downloading {source}", file=sys.stderr)
        with (
            staged_output(dest) as staged,
            urllib.request.urlopen(source, timeout=120) as response,
            staged.open("wb") as handle,
        ):
            shutil.copyfileobj(response, handle)
        return dest
    return Path(source)


def open_text_auto(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def iter_fasta_records(path: Path, provider: str) -> Iterable[TranscriptRecord]:
    name = ""
    header = ""
    seq_parts: list[str] = []
    with open_text_auto(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    yield make_record(header, "".join(seq_parts), provider)
                header = line[1:]
                name = header.split()[0]
                seq_parts = []
            elif name:
                seq_parts.append(normalize_seq(line))
    if name:
        yield make_record(header, "".join(seq_parts), provider)


def normalize_seq(text: str) -> str:
    out = []
    for base in text:
        upper = base.upper()
        if upper == "U":
            upper = "T"
        if upper in {"A", "C", "G", "T", "N"}:
            out.append(upper)
    return "".join(out)


def make_record(header: str, seq: str, provider: str) -> TranscriptRecord:
    if not seq:
        raise SystemExit(f"empty FASTA record: {header}")
    if provider == "gencode":
        return parse_gencode_record(header, seq)
    return parse_ensembl_record(header, seq)


def parse_gencode_record(header: str, seq: str) -> TranscriptRecord:
    first = header.split()[0]
    parts = first.split("|")
    transcript_id = parts[0]
    gene_id = parts[1] if len(parts) > 1 else ""
    gene_symbol = parts[5] if len(parts) > 5 else ""
    biotype = parts[7] if len(parts) > 7 else ""
    if not gene_id:
        gene_id = parse_generic_gene_id(header)
    return TranscriptRecord(
        transcript_id=transcript_id,
        gene_id=gene_id,
        gene_symbol=gene_symbol,
        transcript_biotype=biotype,
        seq=seq,
        source_header=header,
    )


def parse_ensembl_record(header: str, seq: str) -> TranscriptRecord:
    transcript_id = header.split()[0]
    meta = parse_colon_metadata(header)
    gene_id = meta.get("gene") or meta.get("gene_id") or parse_generic_gene_id(header)
    gene_symbol = meta.get("gene_symbol", "")
    biotype = meta.get("transcript_biotype", "") or meta.get("biotype", "")
    return TranscriptRecord(
        transcript_id=transcript_id,
        gene_id=gene_id,
        gene_symbol=gene_symbol,
        transcript_biotype=biotype,
        seq=seq,
        source_header=header,
    )


def parse_colon_metadata(header: str) -> dict[str, str]:
    meta: dict[str, str] = {}
    for field in header.split()[1:]:
        delimiter = ":" if ":" in field else "=" if "=" in field else ""
        if not delimiter:
            continue
        key, value = field.split(delimiter, 1)
        if key and value:
            meta[key] = value
    return meta


def parse_generic_gene_id(header: str) -> str:
    for field in header.replace(";", " ").split():
        if "=" in field:
            key, value = field.split("=", 1)
        elif ":" in field:
            key, value = field.split(":", 1)
        else:
            continue
        if key in {"gene", "gene_id"} and value:
            return value.strip('"')
    return ""


def parse_include_biotypes(values: list[str]) -> set[str]:
    biotypes: set[str] = set()
    for value in values:
        for item in value.split(","):
            item = item.strip()
            if item:
                biotypes.add(item)
    return biotypes


def read_expression_tsv(path: Path) -> dict[str, float]:
    expression: dict[str, float] = {}
    with path.open(newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        for line_no, row in enumerate(reader, 1):
            if not row or row[0].startswith("#"):
                continue
            if len(row) < 2:
                raise SystemExit(f"expected id and weight at {path}:{line_no}")
            try:
                weight = float(row[1])
            except ValueError:
                if row[0] in {"id", "gene", "gene_id", "transcript", "transcript_id"}:
                    continue
                raise SystemExit(f"invalid expression weight at {path}:{line_no}: {row[1]!r}")
            if weight < 0 or not is_finite(weight):
                raise SystemExit(f"expression weight must be finite and >= 0 at {path}:{line_no}")
            expression[row[0]] = weight
    return expression


def read_expression_gct(path: Path, tissue: str | None) -> tuple[dict[str, float], list[str]]:
    with path.open(newline="") as handle:
        first = handle.readline()
        if first.startswith("#"):
            _dims = handle.readline()
        else:
            handle.seek(0)
        reader = csv.reader(handle, delimiter="\t")
        try:
            header = next(reader)
        except StopIteration:
            raise SystemExit(f"empty GCT file: {path}")
        if len(header) < 3 or header[0] != "Name":
            raise SystemExit(f"expected GCT header beginning with Name/Description in {path}")
        columns = header[2:]
        if tissue:
            if tissue not in columns:
                preview = ", ".join(columns[:12])
                raise SystemExit(
                    f"--expression-tissue {tissue!r} not found in {path}; "
                    f"available columns include: {preview}"
                )
            value_idx = header.index(tissue)
        elif len(columns) == 1:
            value_idx = 2
        else:
            preview = ", ".join(columns[:12])
            raise SystemExit(
                "--expression-tissue is required for multi-column GCT; "
                f"available columns include: {preview}"
            )

        expression: dict[str, float] = {}
        for line_no, row in enumerate(reader, 3):
            if len(row) <= value_idx:
                continue
            try:
                weight = float(row[value_idx])
            except ValueError:
                raise SystemExit(f"invalid GCT expression at {path}:{line_no}: {row[value_idx]!r}")
            if weight < 0 or not is_finite(weight):
                raise SystemExit(f"GCT expression must be finite and >= 0 at {path}:{line_no}")
            expression[row[0]] = weight
            if len(row) > 1 and row[1]:
                expression.setdefault(row[1], weight)
    return expression, columns


def resolve_expression_weights(
    records: list[TranscriptRecord],
    expression: dict[str, float],
    default_weight: float,
    gene_expression_mode: str,
) -> tuple[dict[str, float], dict[str, int]]:
    gene_counts: dict[str, int] = {}
    for record in records:
        gene_key = record.gene_id or record.gene_symbol or record.transcript_id
        gene_counts[gene_key] = gene_counts.get(gene_key, 0) + 1

    stats = {
        "transcript_expression_hits": 0,
        "gene_expression_hits": 0,
        "default_expression_hits": 0,
    }
    weights: dict[str, float] = {}
    for record in records:
        transcript_weight = lookup_expression(
            expression,
            [record.transcript_id, strip_version(record.transcript_id)],
        )
        if transcript_weight is not None:
            weights[record.transcript_id] = transcript_weight
            stats["transcript_expression_hits"] += 1
            continue

        gene_keys = [
            record.gene_id,
            strip_version(record.gene_id),
            record.gene_symbol,
        ]
        gene_weight = lookup_expression(expression, gene_keys)
        if gene_weight is not None:
            if gene_expression_mode == "split":
                gene_key = record.gene_id or record.gene_symbol or record.transcript_id
                gene_weight /= max(gene_counts.get(gene_key, 1), 1)
            weights[record.transcript_id] = gene_weight
            stats["gene_expression_hits"] += 1
        else:
            weights[record.transcript_id] = default_weight
            stats["default_expression_hits"] += 1
    return weights, stats


def lookup_expression(expression: dict[str, float], keys: Iterable[str]) -> float | None:
    for key in keys:
        if key and key in expression:
            return expression[key]
    return None


def strip_version(identifier: str) -> str:
    if not identifier:
        return ""
    return identifier.split(".", 1)[0]


def write_real_transcripts(path: Path, records: list[TranscriptRecord]) -> None:
    with path.open("w") as handle:
        for record in records:
            fields = [
                f"gene_id={record.gene_id or '.'}",
                f"gene_symbol={record.gene_symbol or '.'}",
                f"transcript_biotype={record.transcript_biotype or '.'}",
            ]
            handle.write(f">{record.transcript_id} {' '.join(fields)}\n")
            for start in range(0, len(record.seq), 80):
                handle.write(record.seq[start : start + 80])
                handle.write("\n")


def write_gene_map(path: Path, records: list[TranscriptRecord], copy_group_source: str) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", "gene_id", "copy_group"])
        for record in records:
            gene_id = record.gene_id or record.transcript_id
            copy_group = gene_id if copy_group_source == "gene" else "."
            writer.writerow([record.transcript_id, gene_id, copy_group])


def write_expression(path: Path, records: list[TranscriptRecord], weights: dict[str, float]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["transcript_id", "expression_weight"])
        for record in records:
            writer.writerow([record.transcript_id, f"{weights[record.transcript_id]:.10g}"])


def is_finite(value: float) -> bool:
    return value == value and value not in {float("inf"), float("-inf")}


if __name__ == "__main__":
    raise SystemExit(main())
