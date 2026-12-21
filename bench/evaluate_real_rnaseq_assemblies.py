#!/usr/bin/env python3
"""Evaluate real-RNA-seq assemblies with tool-neutral metrics.

The script deliberately separates reference-assisted diagnostics from BUSCO.
It reports FASTA size statistics, exact-containment redundancy, paired-read
remapping, annotation transcript recovery, a reference-assigned longest-per-
gene view, and conservative genome split-alignment chimera candidates.
"""

from __future__ import annotations

import argparse
import collections
import csv
import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Iterable, Iterator, TextIO


EVALUATION_SCHEMA_VERSION = 5
REFERENCE_ALIGNMENT_OPTIONS = ("-x", "asm5", "-c", "--secondary=yes", "-N", "20")
GENOME_ALIGNMENT_PRESET = "splice:hq"
GENOME_INDEX_OPTIONS = ("-x", GENOME_ALIGNMENT_PRESET, "-d")
# De novo assemblies can emit either orientation of a transcript, including
# canonical sequence/RC representatives. A forward-only assumption distorts
# splice junction coordinates for reverse-complemented records.
GENOME_ALIGNMENT_OPTIONS = (
    "-x", GENOME_ALIGNMENT_PRESET, "-u", "b", "-C5", "-c", "--secondary=yes", "-N", "20"
)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--reference-cdna", required=True, type=Path)
    parser.add_argument("--reference-genome", required=True, type=Path)
    parser.add_argument(
        "--reference-gtf",
        type=Path,
        help="optional GTF/GFF3 used for annotated splice-junction precision/recall",
    )
    parser.add_argument("--salmon-quant", type=Path)
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--tools", default="")
    parser.add_argument(
        "--minimap2",
        default="/opt/benchmark/user/miniforge3/envs/mintx-bench/bin/minimap2",
    )
    parser.add_argument(
        "--bowtie2",
        default="/opt/benchmark/user/miniforge3/envs/mintx-bench/bin/bowtie2",
    )
    parser.add_argument(
        "--bowtie2-build",
        default="/opt/benchmark/user/miniforge3/envs/mintx-bench/bin/bowtie2-build",
    )
    parser.add_argument("--skip-remap", action="store_true")
    parser.add_argument("--skip-reference", action="store_true")
    parser.add_argument("--skip-chimera", action="store_true")
    args = parser.parse_args()

    root = args.root.resolve()
    assemblies = discover_assemblies(root / "assemblies", args.tools)
    if not assemblies:
        raise SystemExit("no matching assemblies found")
    metrics_dir = root / "metrics"
    logs_dir = root / "logs" / "evaluation"
    work_dir = root / "tmp" / "evaluation"
    for path in (metrics_dir, logs_dir, work_dir):
        path.mkdir(parents=True, exist_ok=True)

    input_manifest = evaluation_input_manifest(args)
    evaluation_signature = manifest_signature(input_manifest)
    (metrics_dir / "evaluation_inputs.json").write_text(
        json.dumps(
            {
                "evaluation_schema_version": EVALUATION_SCHEMA_VERSION,
                "evaluation_signature": evaluation_signature,
                "inputs": input_manifest,
            },
            indent=2,
            ensure_ascii=False,
            sort_keys=True,
        )
        + "\n"
    )

    reference_transcripts, transcript_to_gene = read_reference_transcripts(
        args.reference_cdna.resolve()
    )
    expressed = read_expressed_transcripts(args.salmon_quant)
    annotated_junctions, junctions_by_transcript = read_annotated_junctions(
        args.reference_gtf
    )
    genome_index = work_dir / f"genome.{genome_index_signature(input_manifest)}.mmi"
    if not args.skip_chimera and not genome_index.exists():
        # A failed builder must not publish a partial index for the next run.
        with tempfile.TemporaryDirectory(prefix=genome_index.name + ".", dir=work_dir) as temporary:
            unpublished = Path(temporary) / "genome.mmi"
            run_checked(
                [args.minimap2, *GENOME_INDEX_OPTIONS, str(unpublished), str(args.reference_genome.resolve())],
                logs_dir / "minimap2-genome-index.log",
            )
            unpublished.replace(genome_index)

    output_path = metrics_dir / "assembly_quality.tsv"
    existing = read_rows(output_path)
    by_tool = {row["tool"]: row for row in existing if row.get("status") == "ok"}
    rows: list[dict[str, str]] = []
    for tool, assembly in assemblies:
        assembly_sha256 = sha256_file(assembly)
        prior = by_tool.get(tool)
        if prior is not None and cached_row_matches(
            prior,
            assembly_sha256=assembly_sha256,
            evaluation_signature=evaluation_signature,
        ):
            rows.append(by_tool[tool])
            print(f"[{tool}] already evaluated; skipping", flush=True)
            continue
        print(f"[{tool}] FASTA statistics", flush=True)
        row: dict[str, str] = {
            "tool": tool,
            "status": "running",
            "assembly": str(assembly),
            "assembly_sha256": assembly_sha256,
            "evaluation_signature": evaluation_signature,
        }
        row.update(fasta_stats(assembly))
        if not args.skip_reference:
            paf = work_dir / f"{tool}.to-cdna.paf"
            run_to_file(
                [
                    args.minimap2,
                    *REFERENCE_ALIGNMENT_OPTIONS,
                    "-t",
                    str(max(1, args.threads)),
                    str(args.reference_cdna.resolve()),
                    str(assembly),
                ],
                paf,
                logs_dir / f"{tool}.to-cdna.log",
            )
            row.update(
                reference_metrics(
                    paf,
                    reference_transcripts,
                    transcript_to_gene,
                    expressed,
                )
            )
        if not args.skip_chimera:
            paf = work_dir / f"{tool}.to-genome.paf"
            run_to_file(
                [
                    args.minimap2,
                    *GENOME_ALIGNMENT_OPTIONS,
                    "-t",
                    str(max(1, args.threads)),
                    str(genome_index),
                    str(assembly),
                ],
                paf,
                logs_dir / f"{tool}.to-genome.log",
            )
            row.update(
                chimera_metrics(
                    paf,
                    int(row["total_sequences"]),
                    metrics_dir / f"{tool}.chimera_candidates.tsv",
                )
            )
            if annotated_junctions:
                row.update(
                    splice_junction_metrics(
                        paf,
                        annotated_junctions,
                        junctions_by_transcript,
                        expressed,
                    )
                )
        if not args.skip_remap:
            row.update(
                paired_remap_metrics(
                    tool=tool,
                    assembly=assembly,
                    left=args.left.resolve(),
                    right=args.right.resolve(),
                    threads=max(1, args.threads),
                    bowtie2=args.bowtie2,
                    bowtie2_build=args.bowtie2_build,
                    work_dir=work_dir / f"{tool}.remap",
                    log=logs_dir / f"{tool}.remap.log",
                )
            )
        row["status"] = "ok"
        rows.append(row)
        write_rows(output_path, rows + [r for r in existing if r.get("tool") not in {x["tool"] for x in rows}])
    completed_tools = {row["tool"] for row in rows}
    write_rows(
        output_path,
        rows + [row for row in existing if row.get("tool") not in completed_tools],
    )
    (metrics_dir / "assembly_quality_definitions.json").write_text(
        json.dumps(metric_definitions(), indent=2, ensure_ascii=False) + "\n"
    )
    return 0


def discover_assemblies(directory: Path, selected_text: str) -> list[tuple[str, Path]]:
    selected = {part.strip() for part in selected_text.split(",") if part.strip()}
    result = []
    for path in sorted(directory.glob("*.fa")):
        if selected and path.stem not in selected:
            continue
        result.append((path.stem, path.resolve()))
    return result


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def file_manifest(path: Path | None) -> dict[str, object] | None:
    if path is None:
        return None
    resolved = path.resolve()
    stat = resolved.stat()
    return {
        "path": str(resolved),
        "size": stat.st_size,
        "sha256": sha256_file(resolved),
    }


def executable_manifest(command: str) -> dict[str, object]:
    resolved_text = shutil.which(command) or command
    resolved = Path(resolved_text).resolve()
    if not resolved.exists():
        return {"command": command, "path": str(resolved), "missing": True}
    stat = resolved.stat()
    return {
        "command": command,
        "path": str(resolved),
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "sha256": sha256_file(resolved),
    }


def evaluation_input_manifest(args: argparse.Namespace) -> dict[str, object]:
    return {
        "evaluation_schema_version": EVALUATION_SCHEMA_VERSION,
        "alignment_parameters": {
            "reference": list(REFERENCE_ALIGNMENT_OPTIONS),
            "genome_index": list(GENOME_INDEX_OPTIONS),
            "genome": list(GENOME_ALIGNMENT_OPTIONS),
            "remap": ["-k", "1"],
        },
        "left": file_manifest(args.left),
        "right": file_manifest(args.right),
        "reference_cdna": file_manifest(args.reference_cdna),
        "reference_genome": file_manifest(args.reference_genome),
        "reference_gtf": file_manifest(args.reference_gtf),
        "salmon_quant": file_manifest(args.salmon_quant),
        "minimap2": executable_manifest(args.minimap2),
        "bowtie2": executable_manifest(args.bowtie2),
        "bowtie2_build": executable_manifest(args.bowtie2_build),
        "skip_remap": bool(args.skip_remap),
        "skip_reference": bool(args.skip_reference),
        "skip_chimera": bool(args.skip_chimera),
    }


def manifest_signature(manifest: dict[str, object]) -> str:
    serialized = json.dumps(manifest, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(serialized.encode()).hexdigest()


def genome_index_signature(manifest: dict[str, object]) -> str:
    """Bind index bytes to the full genome SHA, builder/version identity and options."""
    return manifest_signature({
        "genome_sha256": manifest["reference_genome"]["sha256"],
        "builder": manifest["minimap2"],
        "index_options": manifest["alignment_parameters"]["genome_index"],
    })


def cached_row_matches(
    row: dict[str, str], *, assembly_sha256: str, evaluation_signature: str
) -> bool:
    return (
        row.get("status") == "ok"
        and row.get("assembly_sha256") == assembly_sha256
        and row.get("evaluation_signature") == evaluation_signature
    )


def open_text(path: Path) -> TextIO:
    if path.suffix == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def read_fasta(path: Path) -> Iterator[tuple[str, str, str]]:
    name = ""
    header = ""
    parts: list[str] = []
    with open_text(path) as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    yield name, header, "".join(parts).upper()
                header = line[1:]
                name = header.split()[0]
                parts = []
            else:
                parts.append(line)
    if name:
        yield name, header, "".join(parts).upper()


def nx(lengths: Iterable[int], fraction: float) -> int:
    ordered = sorted(lengths, reverse=True)
    target = sum(ordered) * fraction
    cumulative = 0
    for length in ordered:
        cumulative += length
        if cumulative >= target:
            return length
    return 0


def fasta_stats(path: Path) -> dict[str, str]:
    sequences = [sequence for _, _, sequence in read_fasta(path)]
    lengths = [len(sequence) for sequence in sequences]
    total = sum(lengths)
    counts = collections.Counter(sequences)
    contained = exact_contained_sequences(counts)
    redundant_records = sum(
        count if sequence in contained else max(0, count - 1)
        for sequence, count in counts.items()
    )
    return {
        "total_sequences": str(len(sequences)),
        "total_bases": str(total),
        "n50": str(nx(lengths, 0.5)),
        "n90": str(nx(lengths, 0.9)),
        "max_length": str(max(lengths) if lengths else 0),
        "mean_length": f"{total / len(lengths):.6f}" if lengths else "0",
        "exact_duplicate_sequences": str(len(sequences) - len(counts)),
        "exact_contained_sequences": str(sum(counts[s] for s in contained)),
        "nonredundant_sequences": str(len(sequences) - redundant_records),
        "redundant_sequence_fraction": f"{redundant_records / len(sequences):.8f}" if sequences else "0",
    }


def exact_contained_sequences(counts: collections.Counter[str]) -> set[str]:
    sequences = sorted(counts, key=len, reverse=True)
    if not sequences:
        return set()
    seed_len = min(24, len(sequences[-1]))
    # Only prefixes of actual queries will ever be looked up. Index each
    # possible container once per matching prefix, even in repetitive regions.
    containers: dict[str, list[str]] = {seq[:seed_len]: [] for seq in sequences}
    contained: set[str] = set()
    for sequence in sequences:
        if any(sequence in other for other in containers[sequence[:seed_len]]):
            contained.add(sequence)
            # Its container also contains every substring of this sequence.
            continue
        for offset in range(len(sequence) - seed_len + 1):
            bucket = containers.get(sequence[offset : offset + seed_len])
            if bucket is not None and (not bucket or bucket[-1] is not sequence):
                bucket.append(sequence)
    return contained


def read_reference_transcripts(path: Path) -> tuple[dict[str, int], dict[str, str]]:
    lengths: dict[str, int] = {}
    genes: dict[str, str] = {}
    for name, header, sequence in read_fasta(path):
        lengths[name] = len(sequence)
        match = re.search(r"(?:^|\s)gene:([^\s]+)", header)
        genes[name] = match.group(1) if match else name.split(".")[0]
    return lengths, genes


def read_expressed_transcripts(path: Path | None) -> set[str]:
    if path is None or not path.exists():
        return set()
    with path.open(newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        return {
            row["Name"]
            for row in rows
            if float(row.get("TPM", "0") or 0.0) >= 1.0
        }


def parse_paf(path: Path) -> Iterator[dict[str, int | float | str]]:
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 12:
                continue
            block = int(fields[10])
            matches = int(fields[9])
            tags = {
                parts[0]: parts[2]
                for field in fields[12:]
                if len(parts := field.split(":", 2)) == 3
            }
            yield {
                "query": fields[0],
                "qlen": int(fields[1]),
                "qstart": int(fields[2]),
                "qend": int(fields[3]),
                "strand": fields[4],
                "target": fields[5],
                "tlen": int(fields[6]),
                "tstart": int(fields[7]),
                "tend": int(fields[8]),
                "matches": matches,
                "block": block,
                "identity": matches / block if block else 0.0,
                "mapq": int(fields[11]),
                "cigar": tags.get("cg", ""),
            }


def read_annotated_junctions(
    path: Path | None,
) -> tuple[set[tuple[str, int, int]], dict[str, set[tuple[str, int, int]]]]:
    if path is None:
        return set(), {}
    exons: dict[str, list[tuple[str, int, int]]] = collections.defaultdict(list)
    with open_text(path) as handle:
        for raw in handle:
            if not raw.strip() or raw.startswith("#"):
                continue
            fields = raw.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2].lower() != "exon":
                continue
            transcript_ids = annotation_transcript_ids(fields[8])
            start = int(fields[3]) - 1
            end = int(fields[4])
            for transcript_id in transcript_ids:
                exons[transcript_id].append((fields[0], start, end))
    by_transcript: dict[str, set[tuple[str, int, int]]] = {}
    all_junctions: set[tuple[str, int, int]] = set()
    for transcript_id, intervals in exons.items():
        ordered = sorted(intervals, key=lambda value: (value[0], value[1], value[2]))
        junctions = {
            (left[0], left[2], right[1])
            for left, right in zip(ordered, ordered[1:])
            if left[0] == right[0] and left[2] < right[1]
        }
        by_transcript[transcript_id] = junctions
        all_junctions.update(junctions)
    return all_junctions, by_transcript


def annotation_transcript_ids(attributes: str) -> list[str]:
    match = re.search(r'(?:^|;)\s*transcript_id\s+"([^"]+)"', attributes)
    if match:
        return [match.group(1)]
    # RefSeq GFF3 exon parents refer to local feature IDs such as
    # rna-XM_004998501.1. The cDNA FASTA and Salmon use XM_004998501.1.
    # Use the explicit accession without rewriting arbitrary parent names.
    values: list[str] = []
    accession = ""
    for field in attributes.split(";"):
        if field.startswith("Parent="):
            for value in field.removeprefix("Parent=").split(","):
                values.append(value.removeprefix("transcript:"))
        elif field.startswith("transcript_id="):
            accession = field.removeprefix("transcript_id=")
    if accession and len(values) <= 1:
        return [accession]
    return values


def splice_junction_metrics(
    paf: Path,
    annotated: set[tuple[str, int, int]],
    by_transcript: dict[str, set[tuple[str, int, int]]],
    expressed: set[str],
) -> dict[str, str]:
    observed: set[tuple[str, int, int]] = set()
    for hit in parse_paf(paf):
        if float(hit["identity"]) < 0.95 or int(hit["mapq"]) < 5:
            continue
        cigar = str(hit.get("cigar", ""))
        if not cigar:
            continue
        target_position = int(hit["tstart"])
        for length_text, operation in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
            length = int(length_text)
            if operation == "N":
                observed.add(
                    (str(hit["target"]), target_position, target_position + length)
                )
            if operation in {"M", "D", "N", "=", "X"}:
                target_position += length
    recovered = observed & annotated
    expressed_annotated = set().union(
        *(by_transcript.get(transcript, set()) for transcript in expressed)
    ) if expressed else set()
    expressed_recovered = observed & expressed_annotated
    return {
        "assembly_splice_junctions": str(len(observed)),
        "annotated_splice_junctions": str(len(annotated)),
        "annotated_junctions_recovered": str(len(recovered)),
        "splice_junction_precision": (
            f"{len(recovered) / len(observed):.8f}" if observed else "0"
        ),
        "splice_junction_recall": f"{len(recovered) / len(annotated):.8f}",
        "expressed_annotated_splice_junctions": str(len(expressed_annotated)),
        "expressed_junctions_recovered": str(len(expressed_recovered)),
        "expressed_splice_junction_recall": (
            f"{len(expressed_recovered) / len(expressed_annotated):.8f}"
            if expressed_annotated
            else ""
        ),
    }


def reference_metrics(
    paf: Path,
    ref_lengths: dict[str, int],
    transcript_to_gene: dict[str, str],
    expressed: set[str],
) -> dict[str, str]:
    recovered: set[str] = set()
    bidirectional_recovered: set[str] = set()
    query_best: dict[str, tuple[float, str, int]] = {}
    for hit in parse_paf(paf):
        identity = float(hit["identity"])
        if identity < 0.95 or int(hit["block"]) < 100:
            continue
        transcript = str(hit["target"])
        target_cov = (int(hit["tend"]) - int(hit["tstart"])) / int(hit["tlen"])
        query_cov = (int(hit["qend"]) - int(hit["qstart"])) / int(hit["qlen"])
        if target_cov >= 0.90:
            recovered.add(transcript)
            if query_cov >= 0.90:
                bidirectional_recovered.add(transcript)
        score = min(target_cov, query_cov) * identity
        previous = query_best.get(str(hit["query"]))
        if previous is None or score > previous[0]:
            query_best[str(hit["query"])] = (score, transcript, int(hit["qlen"]))

    longest_by_gene: dict[str, int] = {}
    for score, transcript, query_length in query_best.values():
        if score < 0.50:
            continue
        gene = transcript_to_gene.get(transcript, transcript.split(".")[0])
        longest_by_gene[gene] = max(longest_by_gene.get(gene, 0), query_length)
    all_count = len(ref_lengths)
    expressed_ref = expressed & set(ref_lengths)
    expressed_recovered = recovered & expressed_ref
    expressed_bidirectional_recovered = bidirectional_recovered & expressed_ref
    return {
        "reference_transcripts": str(all_count),
        "reference_90_recovered": str(len(recovered)),
        "reference_90_recall": f"{len(recovered) / all_count:.8f}" if all_count else "0",
        "reference_bidirectional_90_recovered": str(len(bidirectional_recovered)),
        "reference_bidirectional_90_recall": (
            f"{len(bidirectional_recovered) / all_count:.8f}" if all_count else "0"
        ),
        "expressed_tpm1_transcripts": str(len(expressed_ref)),
        "expressed_90_recovered": str(len(expressed_recovered)),
        "expressed_90_recall": (
            f"{len(expressed_recovered) / len(expressed_ref):.8f}" if expressed_ref else ""
        ),
        "expressed_bidirectional_90_recovered": str(
            len(expressed_bidirectional_recovered)
        ),
        "expressed_bidirectional_90_recall": (
            f"{len(expressed_bidirectional_recovered) / len(expressed_ref):.8f}"
            if expressed_ref
            else ""
        ),
        "longest_per_gene_sequences": str(len(longest_by_gene)),
        "longest_per_gene_n50": str(nx(longest_by_gene.values(), 0.5)),
    }


def chimera_metrics(
    paf: Path,
    total_sequences: int,
    diagnostics: Path | None = None,
) -> dict[str, str]:
    by_query: dict[str, list[dict[str, int | float | str]]] = collections.defaultdict(list)
    query_lengths: dict[str, int] = {}
    for hit in parse_paf(paf):
        qlen = int(hit["qlen"])
        query_lengths[str(hit["query"])] = qlen
        qspan = int(hit["qend"]) - int(hit["qstart"])
        if (
            float(hit["identity"]) >= 0.95
            and int(hit["mapq"]) >= 5
            and qspan >= max(100, min(200, int(0.25 * qlen)))
        ):
            by_query[str(hit["query"])].append(hit)

    candidate_rows: list[dict[str, int | float | str]] = []
    for query, hits in by_query.items():
        found: tuple[dict[str, int | float | str], dict[str, int | float | str]] | None = None
        for index, left in enumerate(hits):
            for right in hits[index + 1 :]:
                left_span = int(left["qend"]) - int(left["qstart"])
                right_span = int(right["qend"]) - int(right["qstart"])
                overlap = max(
                    0,
                    min(int(left["qend"]), int(right["qend"]))
                    - max(int(left["qstart"]), int(right["qstart"])),
                )
                if overlap > 0.25 * min(left_span, right_span):
                    continue
                incompatible = (
                    left["target"] != right["target"]
                    or left["strand"] != right["strand"]
                    or locus_distance(left, right) > 100_000
                )
                if incompatible:
                    found = (left, right)
                    break
            if found:
                break
        if found is not None:
            left, right = found
            candidate_rows.append(
                {
                    "query": query,
                    "query_length": query_lengths[query],
                    "left_target": left["target"],
                    "left_strand": left["strand"],
                    "left_query_start": left["qstart"],
                    "left_query_end": left["qend"],
                    "left_target_start": left["tstart"],
                    "left_target_end": left["tend"],
                    "left_identity": f"{float(left['identity']):.8f}",
                    "left_mapq": left["mapq"],
                    "right_target": right["target"],
                    "right_strand": right["strand"],
                    "right_query_start": right["qstart"],
                    "right_query_end": right["qend"],
                    "right_target_start": right["tstart"],
                    "right_target_end": right["tend"],
                    "right_identity": f"{float(right['identity']):.8f}",
                    "right_mapq": right["mapq"],
                    "locus_distance": locus_distance(left, right),
                }
            )
    if diagnostics is not None:
        diagnostics.parent.mkdir(parents=True, exist_ok=True)
        fields = [
            "query",
            "query_length",
            "left_target",
            "left_strand",
            "left_query_start",
            "left_query_end",
            "left_target_start",
            "left_target_end",
            "left_identity",
            "left_mapq",
            "right_target",
            "right_strand",
            "right_query_start",
            "right_query_end",
            "right_target_start",
            "right_target_end",
            "right_identity",
            "right_mapq",
            "locus_distance",
        ]
        with diagnostics.open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(candidate_rows)
    candidates = len(candidate_rows)
    return {
        "genome_aligned_sequences": str(len(query_lengths)),
        "chimera_candidate_sequences": str(candidates),
        "chimera_candidate_rate": f"{candidates / total_sequences:.8f}" if total_sequences else "0",
    }


def locus_distance(left: dict[str, int | float | str], right: dict[str, int | float | str]) -> int:
    if left["target"] != right["target"]:
        return 10**12
    return max(
        0,
        max(int(left["tstart"]), int(right["tstart"]))
        - min(int(left["tend"]), int(right["tend"])),
    )


def paired_remap_metrics(
    *,
    tool: str,
    assembly: Path,
    left: Path,
    right: Path,
    threads: int,
    bowtie2: str,
    bowtie2_build: str,
    work_dir: Path,
    log: Path,
) -> dict[str, str]:
    work_dir.mkdir(parents=True, exist_ok=True)
    prefix = work_dir / "index"
    run_checked([bowtie2_build, str(assembly), str(prefix)], log)
    command = [
        bowtie2,
        "-x",
        str(prefix),
        "-p",
        str(threads),
        "-k",
        "1",
        "-1",
        str(left),
        "-2",
        str(right),
    ]
    started = time.perf_counter()
    with log.open("a") as handle:
        handle.write("$ " + shlex.join(command) + "\n")
        handle.flush()
        proc = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=handle,
            text=True,
            env=tool_env(),
        )
        assert proc.stdout is not None
        pairs = any_mate = both_mates = proper_pairs = mapped_mates = 0
        current_name = ""
        flags: list[int] = []

        def finish_pair() -> None:
            nonlocal pairs, any_mate, both_mates, proper_pairs, mapped_mates, flags
            if not flags:
                return
            mapped = [not (flag & 0x4) for flag in flags[:2]]
            if len(mapped) == 1:
                mapped.append(False)
            pairs += 1
            mapped_mates += sum(mapped)
            any_mate += int(any(mapped))
            both_mates += int(all(mapped))
            proper_pairs += int(all(mapped) and all(flag & 0x2 for flag in flags[:2]))
            flags = []

        for line in proc.stdout:
            if line.startswith("@"):
                continue
            fields = line.split("\t", 3)
            if len(fields) < 2:
                continue
            name = fields[0]
            flag = int(fields[1])
            if flag & (0x100 | 0x800):
                continue
            if current_name and name != current_name:
                finish_pair()
            current_name = name
            flags.append(flag)
        finish_pair()
        returncode = proc.wait()
    if returncode != 0:
        raise RuntimeError(f"bowtie2 failed for {tool}; see {log}")
    seconds = time.perf_counter() - started
    remove_tree(work_dir)
    return {
        "remap_pairs": str(pairs),
        "remap_mate_rate": f"{mapped_mates / (2 * pairs):.8f}" if pairs else "0",
        "remap_pair_any_rate": f"{any_mate / pairs:.8f}" if pairs else "0",
        "remap_pair_both_rate": f"{both_mates / pairs:.8f}" if pairs else "0",
        "remap_proper_pair_rate": f"{proper_pairs / pairs:.8f}" if pairs else "0",
        "fragment_explanation_rate": f"{both_mates / pairs:.8f}" if pairs else "0",
        "remap_seconds": f"{seconds:.3f}",
    }


def run_checked(command: list[str], log: Path) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as handle:
        handle.write("$ " + shlex.join(command) + "\n")
        handle.flush()
        proc = subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, text=True, env=tool_env())
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}); see {log}")


def run_to_file(command: list[str], output: Path, log: Path) -> None:
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as out, log.open("a") as err:
        err.write("$ " + shlex.join(command) + "\n")
        err.flush()
        proc = subprocess.run(command, stdout=out, stderr=err, text=True, env=tool_env())
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}); see {log}")


def tool_env() -> dict[str, str]:
    env = os.environ.copy()
    env["PATH"] = os.pathsep.join(
        ["/opt/benchmark/user/miniforge3/envs/mintx-bench/bin", "/opt/benchmark/user/miniforge3/bin", env.get("PATH", "")]
    )
    env["PYTHONNOUSERSITE"] = "1"
    return env


def remove_tree(path: Path) -> None:
    if not path.exists():
        return
    for child in sorted(path.rglob("*"), key=lambda item: len(item.parts), reverse=True):
        if child.is_file() or child.is_symlink():
            child.unlink()
        elif child.is_dir():
            child.rmdir()
    path.rmdir()


def metric_definitions() -> dict[str, object]:
    return {
        "reference_90_recall": "TAIR10 cDNA transcripts covered >=90% by one >=95%-identity assembly alignment; denominator is all annotated transcripts.",
        "expressed_90_recall": "Same recovery rule, restricted to Salmon TPM >=1 transcripts in the benchmark read sample.",
        "bidirectional_90_recall": "Stricter fusion-aware recovery: one >=95%-identity alignment must cover >=90% of both the reference transcript and the assembly sequence.",
        "longest_per_gene": "Each assembly sequence is assigned to its best >=50% reciprocal-quality cDNA alignment; the longest sequence per assigned reference gene is retained for count and N50.",
        "chimera_candidate": "Assembly sequence with two >=95%-identity, MAPQ>=5, mostly non-overlapping query alignments to different chromosomes/strands or loci >100 kb apart.",
        "splice_junction": "Distinct introns from >=95%-identity, MAPQ>=5 minimap2 spliced alignments considering both transcript orientations; precision is the annotated fraction and recall is recovery of annotation or TPM>=1-transcript junctions.",
        "remap": "Bowtie2 -k 1 paired mapping; mate, any-mate-pair, both-mates-pair, SAM proper-pair, and fragment-explanation rates are calculated from primary SAM flags.",
    }


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def write_rows(path: Path, rows: list[dict[str, str]]) -> None:
    if not rows:
        return
    fields: list[str] = []
    for row in rows:
        for field in row:
            if field not in fields:
                fields.append(field)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
