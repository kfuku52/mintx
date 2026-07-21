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
import json
import os
import re
import shlex
import subprocess
import time
from pathlib import Path
from typing import Iterable, Iterator, TextIO


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--left", required=True, type=Path)
    parser.add_argument("--right", required=True, type=Path)
    parser.add_argument("--reference-cdna", required=True, type=Path)
    parser.add_argument("--reference-genome", required=True, type=Path)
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

    reference_transcripts, transcript_to_gene = read_reference_transcripts(
        args.reference_cdna.resolve()
    )
    expressed = read_expressed_transcripts(args.salmon_quant)
    genome_index = work_dir / "TAIR10.genome.mmi"
    if not args.skip_chimera and not genome_index.exists():
        run_checked(
            [args.minimap2, "-d", str(genome_index), str(args.reference_genome.resolve())],
            logs_dir / "minimap2-genome-index.log",
        )

    output_path = metrics_dir / "assembly_quality.tsv"
    existing = read_rows(output_path)
    by_tool = {row["tool"]: row for row in existing if row.get("status") == "ok"}
    rows: list[dict[str, str]] = []
    for tool, assembly in assemblies:
        if tool in by_tool:
            rows.append(by_tool[tool])
            print(f"[{tool}] already evaluated; skipping", flush=True)
            continue
        print(f"[{tool}] FASTA statistics", flush=True)
        row: dict[str, str] = {"tool": tool, "status": "running", "assembly": str(assembly)}
        row.update(fasta_stats(assembly))
        if not args.skip_reference:
            paf = work_dir / f"{tool}.to-cdna.paf"
            run_to_file(
                [
                    args.minimap2,
                    "-x",
                    "asm5",
                    "-c",
                    "--secondary=yes",
                    "-N",
                    "20",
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
                    "-x",
                    "splice:hq",
                    "-uf",
                    "-C5",
                    "-c",
                    "--secondary=yes",
                    "-N",
                    "20",
                    "-t",
                    str(max(1, args.threads)),
                    str(genome_index),
                    str(assembly),
                ],
                paf,
                logs_dir / f"{tool}.to-genome.log",
            )
            row.update(chimera_metrics(paf, int(row["total_sequences"])))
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
    sequences = sorted(counts, key=lambda seq: (-len(seq), seq))
    if not sequences:
        return set()
    seed_len = min(24, min(map(len, sequences)))
    longer: list[str] = []
    seed_index: dict[str, list[int]] = collections.defaultdict(list)
    contained: set[str] = set()
    for sequence in sequences:
        if len(sequence) >= seed_len:
            candidates = seed_index.get(sequence[:seed_len], ())
            if any(sequence in longer[index] for index in candidates):
                contained.add(sequence)
        elif any(sequence in item for item in longer):
            contained.add(sequence)
        index = len(longer)
        longer.append(sequence)
        seen: set[str] = set()
        for offset in range(max(1, len(sequence) - seed_len + 1)):
            seed = sequence[offset : offset + seed_len]
            if seed not in seen:
                seed_index[seed].append(index)
                seen.add(seed)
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


def chimera_metrics(paf: Path, total_sequences: int) -> dict[str, str]:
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

    candidates = 0
    for hits in by_query.values():
        found = False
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
                    found = True
                    break
            if found:
                break
        candidates += int(found)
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
        pairs = any_mate = both_mates = mapped_mates = 0
        current_name = ""
        flags: list[int] = []

        def finish_pair() -> None:
            nonlocal pairs, any_mate, both_mates, mapped_mates, flags
            if not flags:
                return
            mapped = [not (flag & 0x4) for flag in flags[:2]]
            if len(mapped) == 1:
                mapped.append(False)
            pairs += 1
            mapped_mates += sum(mapped)
            any_mate += int(any(mapped))
            both_mates += int(all(mapped))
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
        "remap": "Bowtie2 -k 1 paired mapping; mate, any-mate-pair, and both-mates-pair rates are calculated from primary SAM flags.",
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
