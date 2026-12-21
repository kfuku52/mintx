#!/usr/bin/env python3
"""Validate de novo abundance rankings on bootstrapped public RNA-seq reads.

The reference-transcript Salmon result is an empirical baseline, not biological
ground truth.  Every assembler is evaluated on the same deterministic paired
bootstrap draws, after its records are mapped back to reference transcripts.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import random
import shutil
import statistics
import sys
from pathlib import Path

try:
    from .evaluate_decision_fidelity import spearman
    from .run_decision_fidelity_panel import (
        ASSEMBLER_TOOLS,
        DEFAULT_TOOLS,
        benchmark_env,
        cleanup_case_intermediates,
        format_float,
        parse_tools,
        read_tsv,
        require_paths,
        run_plain,
        run_timed,
        safe_float,
        safe_int,
        write_rows,
    )
except ImportError:  # direct ``python3 bench/...`` execution
    from evaluate_decision_fidelity import spearman
    from run_decision_fidelity_panel import (
        ASSEMBLER_TOOLS,
        DEFAULT_TOOLS,
        benchmark_env,
        cleanup_case_intermediates,
        format_float,
        parse_tools,
        read_tsv,
        require_paths,
        run_plain,
        run_timed,
        safe_float,
        safe_int,
        write_rows,
    )


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", action="append", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--tools", default=DEFAULT_TOOLS)
    parser.add_argument("--sample", action="append", default=[])
    parser.add_argument("--bootstraps", type=int, default=5)
    parser.add_argument("--bootstrap-pairs", type=int, default=20000)
    parser.add_argument("--seed", type=int, default=20260716)
    parser.add_argument("--threads", type=int, default=2)
    parser.add_argument(
        "--mintx-bin", default="target/release/mintx-legacy",
        help="historical binary with the legacy assembler (revision 5f2f3906)",
    )
    parser.add_argument(
        "--conda-prefix",
        type=Path,
        default=Path("/opt/benchmark/user/miniforge3/envs/mintx-bench"),
    )
    parser.add_argument("--salmon-bin", type=Path)
    parser.add_argument(
        "--translig-bin",
        type=Path,
        default=Path(__file__).with_name("run_translig_container.sh"),
    )
    parser.add_argument(
        "--compare-script", type=Path, default=Path(__file__).with_name("compare.py")
    )
    parser.add_argument(
        "--assignment-script",
        type=Path,
        default=Path(__file__).with_name("evaluate_gene_isoform_calls.py"),
    )
    parser.add_argument("--force", action="store_true")
    parser.add_argument("--cleanup-intermediates", action="store_true")
    args = parser.parse_args(argv)

    if args.bootstraps < 2:
        parser.error("--bootstraps must be at least 2")
    if args.bootstrap_pairs < 1 or args.threads < 1:
        parser.error("--bootstrap-pairs and --threads must be positive")
    tools = parse_tools(args.tools)
    if "oracle" not in tools:
        parser.error("--tools must include oracle as the reference-abundance baseline")
    tools = ["oracle"] + [tool for tool in tools if tool != "oracle"]
    salmon_bin = args.salmon_bin or args.conda_prefix / "bin" / "salmon"
    require_paths(
        [
            Path(args.mintx_bin),
            salmon_bin,
            args.compare_script,
            args.assignment_script,
            args.translig_bin,
        ]
    )
    env = benchmark_env(args.conda_prefix)
    samples = load_samples(args.manifest, set(args.sample))
    if not samples:
        raise SystemExit("no native manifest samples selected")

    args.outdir.mkdir(parents=True, exist_ok=True)
    all_rows: list[dict[str, object]] = []
    runs_path = args.outdir / "public_abundance_stability.tsv"
    for index, sample in enumerate(samples, start=1):
        print(f"[{index}/{len(samples)}] {sample['sample_id']}", flush=True)
        sample_rows = run_sample(args, sample, tools, salmon_bin, env)
        all_rows.extend(sample_rows)
        write_rows(runs_path, all_rows)
    write_rows(args.outdir / "public_abundance_summary.tsv", summarize(all_rows))
    print(runs_path)
    return 0


def load_samples(manifests: list[Path], selected: set[str]) -> list[dict[str, str]]:
    samples: dict[str, dict[str, str]] = {}
    for manifest in manifests:
        for row in read_tsv(manifest):
            if row.get("compare_variant", "native") != "native":
                continue
            sample_id = row["sample_id"]
            if selected and sample_id not in selected:
                continue
            samples.setdefault(sample_id, row)
    return [samples[key] for key in sorted(samples)]


def run_sample(
    args: argparse.Namespace,
    sample: dict[str, str],
    tools: list[str],
    salmon_bin: Path,
    env: dict[str, str],
) -> list[dict[str, object]]:
    sample_id = sample["sample_id"]
    sample_out = args.outdir / sample_id
    sample_out.mkdir(parents=True, exist_ok=True)
    bootstraps = make_bootstraps(
        Path(sample["left"]),
        Path(sample["right"]),
        sample_out / "bootstraps",
        args.bootstraps,
        args.bootstrap_pairs,
        args.seed + stable_text_seed(sample_id),
        args.force,
    )

    assembly_run = sample_out / "assembly_run"
    assembly_summary = assembly_run / "summary.tsv"
    assembly_tools = [tool for tool in tools if tool in ASSEMBLER_TOOLS]
    if args.force and assembly_run.exists():
        shutil.rmtree(assembly_run)
    if assembly_tools and not assembly_summary.exists():
        run_plain(
            [
                sys.executable,
                str(args.compare_script),
                "--tools",
                ",".join(assembly_tools),
                "--outdir",
                str(assembly_run),
                "--left",
                sample["left"],
                "--right",
                sample["right"],
                "--mintx-bin",
                str(Path(args.mintx_bin).resolve()),
                "--mintx-revcomp-right",
                "--translig-bin",
                str(args.translig_bin.resolve()),
                "--k",
                "25",
                "--min-count",
                "2",
                "--min-len",
                "120",
                "--threads",
                str(args.threads),
            ],
            sample_out / "compare.log",
            env,
        )
    assembly_rows = (
        {row["tool"]: row for row in read_tsv(assembly_summary)}
        if assembly_summary.exists()
        else {}
    )

    oracle_by_bootstrap: dict[int, dict[str, float]] = {}
    assignment_truth = Path(sample["truth"])
    rows: list[dict[str, object]] = []
    for tool in tools:
        tool_out = sample_out / tool
        tool_rows_path = tool_out / "bootstrap_metrics.tsv"
        if tool_rows_path.exists() and not args.force:
            tool_rows = read_tsv(tool_rows_path)
            rows.extend(tool_rows)
            if tool == "oracle":
                oracle_by_bootstrap = load_oracle_vectors(tool_out, args.bootstraps)
                assignment_truth = write_supported_truth(
                    Path(sample["truth"]),
                    sample_out / "reference_supported_transcripts.fa",
                    oracle_by_bootstrap,
                )
            continue
        if args.force and tool_out.exists():
            shutil.rmtree(tool_out)
        tool_out.mkdir(parents=True, exist_ok=True)
        if tool == "oracle":
            oracle_records, oracle_bases = fasta_stats(Path(sample["truth"]))
            assembly_row = {
                "tool": "oracle",
                "status": "ok",
                "assembly": sample["truth"],
                "seconds": "0",
                "peak_rss_bytes": "0",
                "assembly_records": str(oracle_records),
                "assembly_bases": str(oracle_bases),
            }
        else:
            assembly_row = assembly_rows.get(tool, {})
        if assembly_row.get("status") != "ok":
            failed = failure_rows(sample, tool, args.bootstraps, assembly_row)
            write_rows(tool_rows_path, failed)
            rows.extend(failed)
            continue
        tool_rows, vectors = run_tool(
            args,
            sample,
            tool,
            tool_out,
            assembly_row,
            bootstraps,
            salmon_bin,
            env,
            oracle_by_bootstrap,
            assignment_truth,
        )
        if tool == "oracle":
            oracle_by_bootstrap = vectors
            save_oracle_vectors(tool_out, vectors)
            assignment_truth = write_supported_truth(
                Path(sample["truth"]),
                sample_out / "reference_supported_transcripts.fa",
                oracle_by_bootstrap,
            )
        write_rows(tool_rows_path, tool_rows)
        rows.extend(tool_rows)

    if args.cleanup_intermediates:
        cleanup_case_intermediates(sample_out, tools)
    write_rows(sample_out / "public_abundance_stability.tsv", rows)
    return rows


def run_tool(
    args: argparse.Namespace,
    sample: dict[str, str],
    tool: str,
    tool_out: Path,
    assembly_row: dict[str, str],
    bootstraps: list[tuple[Path, Path]],
    salmon_bin: Path,
    env: dict[str, str],
    oracle_by_bootstrap: dict[int, dict[str, float]],
    assignment_truth: Path,
) -> tuple[list[dict[str, object]], dict[int, dict[str, float]]]:
    raw_assembly = assembly_row.get("assembly", "").strip()
    if not raw_assembly:
        if tool == "oracle":
            raise ValueError("oracle assembly path is empty")
        return empty_assembly_rows(sample, tool, assembly_row, oracle_by_bootstrap), {
            bootstrap: {} for bootstrap in oracle_by_bootstrap
        }
    source_assembly = Path(raw_assembly)
    if not source_assembly.is_absolute():
        source_assembly = Path.cwd() / source_assembly
    if not source_assembly.is_file() or source_assembly.stat().st_size == 0:
        if tool == "oracle":
            raise ValueError(f"oracle assembly is missing or empty: {source_assembly}")
        return empty_assembly_rows(sample, tool, assembly_row, oracle_by_bootstrap), {
            bootstrap: {} for bootstrap in oracle_by_bootstrap
        }
    assembly = tool_out / "assembly.fa"
    shutil.copy2(source_assembly, assembly)
    if tool == "oracle":
        assignments = {record_id: record_id for record_id in fasta_ids(assembly)}
    else:
        assignment_path = tool_out / "record_assignments.tsv"
        run_plain(
            [
                sys.executable,
                str(args.assignment_script),
                "--truth",
                str(assignment_truth),
                "--assembly",
                str(assembly),
                "--tool",
                tool,
                "--out",
                str(tool_out / "assignment_metrics.tsv"),
                "--per-record-out",
                str(assignment_path),
                "-k",
                "25",
            ],
            tool_out / "assignment.log",
            env,
        )
        assignments = {
            row["record_id"]: row["truth_transcript"]
            for row in read_tsv(assignment_path)
            if row.get("assigned") == "1" and row.get("truth_transcript")
        }

    index = tool_out / "salmon_index"
    index_resource = run_timed(
        [
            str(salmon_bin),
            "index",
            "-t",
            str(assembly),
            "-i",
            str(index),
            "-k",
            "21",
            "--keepDuplicates",
            "-p",
            str(args.threads),
        ],
        tool_out / "salmon_index.log",
        env,
    )
    require_success(index_resource, "salmon_index")

    rows: list[dict[str, object]] = []
    vectors: dict[int, dict[str, float]] = {}
    for bootstrap, (left, right) in enumerate(bootstraps, start=1):
        quant_out = tool_out / "quant" / f"boot{bootstrap}"
        resource = run_timed(
            [
                str(salmon_bin),
                "quant",
                "-i",
                str(index),
                "-l",
                "A",
                "-1",
                str(left),
                "-2",
                str(right),
                "-p",
                str(args.threads),
                "--validateMappings",
                "-o",
                str(quant_out),
            ],
            tool_out / f"salmon_quant_boot{bootstrap}.log",
            env,
        )
        require_success(resource, f"salmon_quant_boot{bootstrap}")
        abundance, assigned_tpm = aggregate_quant(quant_out / "quant.sf", assignments)
        vectors[bootstrap] = abundance
        reference = abundance if tool == "oracle" else oracle_by_bootstrap[bootstrap]
        metrics = rank_metrics(reference, abundance)
        meta = json.loads((quant_out / "aux_info" / "meta_info.json").read_text())
        row: dict[str, object] = {
            "sample_id": sample["sample_id"],
            "scientific_name": sample.get(
                "scientific_name", sample.get("ena_scientific_name", "")
            ),
            "accession": sample.get("accession", ""),
            "tool": tool,
            "bootstrap": bootstrap,
            "status": "ok",
            "assembly_seconds": assembly_row.get("seconds", "0"),
            "assembly_peak_rss_bytes": assembly_row.get("peak_rss_bytes", "0"),
            "assembly_records": assembly_row.get("assembly_records", ""),
            "assembly_bases": assembly_row.get("assembly_bases", ""),
            "assembly_full_transcript_recall": assembly_row.get(
                "eval_full_transcript_recall", "1" if tool == "oracle" else ""
            ),
            "assembly_partial_or_full_recall": assembly_row.get(
                "eval_partial_or_full_recall", "1" if tool == "oracle" else ""
            ),
            "assembly_kmer_precision": assembly_row.get(
                "eval_kmer_precision", "1" if tool == "oracle" else ""
            ),
            "salmon_index_seconds": format_float(float(index_resource["seconds"])),
            "salmon_quant_seconds": format_float(float(resource["seconds"])),
            "salmon_peak_rss_bytes": max(
                safe_int(index_resource.get("peak_rss_bytes"), 0),
                safe_int(resource.get("peak_rss_bytes"), 0),
            ),
            "salmon_percent_mapped": format_float(
                safe_float(meta.get("percent_mapped"), 0.0)
            ),
            "assigned_assembly_records": len(assignments),
            "truth_assigned_tpm_fraction": format_float(assigned_tpm / 1_000_000.0),
        }
        row.update({key: format_float(value) for key, value in metrics.items()})
        rows.append(row)
    return rows, vectors


def empty_assembly_rows(
    sample: dict[str, str],
    tool: str,
    assembly_row: dict[str, str],
    oracle_by_bootstrap: dict[int, dict[str, float]],
) -> list[dict[str, object]]:
    """Score a successful assembler run that emitted no usable transcripts.

    Dropping these runs would condition the public comparison on successful
    output and bias it in the tool's favor.  A zero-transcript result therefore
    remains an ``ok`` performance observation with zero downstream utility.
    """
    rows: list[dict[str, object]] = []
    for bootstrap, reference in sorted(oracle_by_bootstrap.items()):
        supported = sum(value > 0 for value in reference.values())
        rows.append(
            {
                "sample_id": sample["sample_id"],
                "scientific_name": sample.get(
                    "scientific_name", sample.get("ena_scientific_name", "")
                ),
                "accession": sample.get("accession", ""),
                "tool": tool,
                "bootstrap": bootstrap,
                "status": "ok",
                "assembly_outcome": "empty",
                "assembly_seconds": assembly_row.get("seconds", "0"),
                "assembly_peak_rss_bytes": assembly_row.get("peak_rss_bytes", "0"),
                "assembly_records": 0,
                "assembly_bases": 0,
                "assembly_full_transcript_recall": 0,
                "assembly_partial_or_full_recall": 0,
                "assembly_kmer_precision": 0,
                "salmon_index_seconds": 0,
                "salmon_quant_seconds": 0,
                "salmon_peak_rss_bytes": 0,
                "salmon_percent_mapped": 0,
                "assigned_assembly_records": 0,
                "truth_assigned_tpm_fraction": 0,
                "reference_supported_transcripts": supported,
                "abundance_rank_spearman": 0,
                "top_decile_overlap": 0,
                "reference_tpm_covered_fraction": 0,
            }
        )
    return rows


def rank_metrics(
    reference: dict[str, float], observed: dict[str, float]
) -> dict[str, float]:
    supported = sorted(key for key, value in reference.items() if value > 0)
    if not supported:
        return {
            "reference_supported_transcripts": 0.0,
            "abundance_rank_spearman": 0.0,
            "top_decile_overlap": 0.0,
            "reference_tpm_covered_fraction": 0.0,
        }
    reference_values = [reference[key] for key in supported]
    observed_values = [observed.get(key, 0.0) for key in supported]
    top_n = max(1, math.ceil(len(supported) * 0.10))
    reference_top = set(sorted(supported, key=reference.get, reverse=True)[:top_n])
    observed_top = set(
        sorted(supported, key=lambda key: observed.get(key, 0.0), reverse=True)[:top_n]
    )
    covered_tpm = sum(reference[key] for key in supported if observed.get(key, 0.0) > 0)
    return {
        "reference_supported_transcripts": float(len(supported)),
        "abundance_rank_spearman": spearman(reference_values, observed_values),
        "top_decile_overlap": len(reference_top & observed_top) / top_n,
        "reference_tpm_covered_fraction": covered_tpm / sum(reference_values),
    }


def aggregate_quant(
    path: Path, assignments: dict[str, str]
) -> tuple[dict[str, float], float]:
    result: dict[str, float] = {}
    assigned_tpm = 0.0
    for row in read_tsv(path):
        tpm = safe_float(row.get("TPM"), 0.0)
        truth_id = assignments.get(row["Name"])
        if not truth_id:
            continue
        result[truth_id] = result.get(truth_id, 0.0) + tpm
        assigned_tpm += tpm
    return result, assigned_tpm


def make_bootstraps(
    left: Path,
    right: Path,
    outdir: Path,
    replicates: int,
    pairs: int,
    seed: int,
    force: bool,
) -> list[tuple[Path, Path]]:
    outdir.mkdir(parents=True, exist_ok=True)
    outputs = [
        (outdir / f"boot{rep}_1.fq.gz", outdir / f"boot{rep}_2.fq.gz")
        for rep in range(1, replicates + 1)
    ]
    if not force and all(a.exists() and b.exists() for a, b in outputs):
        return outputs
    left_records = read_fastq(left)
    right_records = read_fastq(right)
    if len(left_records) != len(right_records) or not left_records:
        raise ValueError(f"invalid paired FASTQs: {left}, {right}")
    for rep, (left_out, right_out) in enumerate(outputs, start=1):
        rng = random.Random(seed + rep)
        with (
            gzip.open(left_out, "wt") as left_handle,
            gzip.open(right_out, "wt") as right_handle,
        ):
            for draw in range(pairs):
                index = rng.randrange(len(left_records))
                write_fastq_record(left_handle, left_records[index], rep, draw)
                write_fastq_record(right_handle, right_records[index], rep, draw)
    return outputs


def read_fastq(path: Path) -> list[tuple[str, str, str, str]]:
    opener = gzip.open if path.suffix == ".gz" else open
    records: list[tuple[str, str, str, str]] = []
    with opener(path, "rt") as handle:
        while True:
            lines = tuple(handle.readline() for _ in range(4))
            if not lines[0]:
                break
            if any(not line for line in lines) or not lines[0].startswith("@"):
                raise ValueError(f"malformed FASTQ: {path}")
            records.append(tuple(line.rstrip("\n") for line in lines))
    return records


def write_fastq_record(
    handle: object, record: tuple[str, str, str, str], rep: int, draw: int
) -> None:
    token = record[0].split()[0]
    suffix = f":bootstrap{rep}:draw{draw}"
    header = (
        token[:-2] + suffix + token[-2:]
        if token.endswith(("/1", "/2"))
        else token + suffix
    )
    handle.write(f"{header}\n{record[1]}\n+\n{record[3]}\n")


def summarize(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    ok = [row for row in rows if row.get("status") == "ok"]
    grouped: dict[str, list[dict[str, object]]] = {}
    for row in ok:
        grouped.setdefault(str(row["tool"]), []).append(row)
    result: list[dict[str, object]] = []
    for tool, tool_rows in sorted(grouped.items()):
        sample_groups: dict[str, list[dict[str, object]]] = {}
        for row in tool_rows:
            sample_groups.setdefault(str(row["sample_id"]), []).append(row)
        sample_spearman = [
            mean_field(values, "abundance_rank_spearman")
            for values in sample_groups.values()
        ]
        sample_bootstrap_sd = [
            statistics.pstdev(
                safe_float(row.get("abundance_rank_spearman"), 0.0) for row in values
            )
            for values in sample_groups.values()
        ]
        sample_top = [
            mean_field(values, "top_decile_overlap")
            for values in sample_groups.values()
        ]
        sample_covered = [
            mean_field(values, "reference_tpm_covered_fraction")
            for values in sample_groups.values()
        ]
        result.append(
            {
                "tool": tool,
                "samples": len(sample_groups),
                "bootstrap_rows": len(tool_rows),
                "abundance_rank_spearman_mean": format_float(
                    statistics.fmean(sample_spearman)
                ),
                "abundance_rank_spearman_min_sample": format_float(
                    min(sample_spearman)
                ),
                "abundance_rank_spearman_bootstrap_sd": format_float(
                    statistics.fmean(sample_bootstrap_sd)
                ),
                "abundance_rank_spearman_between_sample_sd": format_float(
                    statistics.pstdev(sample_spearman)
                ),
                "top_decile_overlap_mean": format_float(statistics.fmean(sample_top)),
                "reference_tpm_covered_fraction_mean": format_float(
                    statistics.fmean(sample_covered)
                ),
                "salmon_percent_mapped_mean": format_float(
                    mean_field(tool_rows, "salmon_percent_mapped")
                ),
                "assembly_seconds_mean": format_float(
                    mean_field(unique_sample_rows(tool_rows), "assembly_seconds")
                ),
                "assembly_peak_rss_bytes_max": max(
                    safe_int(row.get("assembly_peak_rss_bytes"), 0) for row in tool_rows
                ),
                "empty_assembly_samples": len(
                    {
                        str(row["sample_id"])
                        for row in tool_rows
                        if row.get("assembly_outcome") == "empty"
                    }
                ),
            }
        )
    return result


def failure_rows(
    sample: dict[str, str], tool: str, bootstraps: int, assembly_row: dict[str, str]
) -> list[dict[str, object]]:
    return [
        {
            "sample_id": sample["sample_id"],
            "scientific_name": sample.get("scientific_name", ""),
            "accession": sample.get("accession", ""),
            "tool": tool,
            "bootstrap": bootstrap,
            "status": "failed",
            "failure_stage": "assembly",
            "assembly_status": assembly_row.get("status", "missing"),
        }
        for bootstrap in range(1, bootstraps + 1)
    ]


def unique_sample_rows(rows: list[dict[str, object]]) -> list[dict[str, object]]:
    unique: dict[str, dict[str, object]] = {}
    for row in rows:
        unique.setdefault(str(row["sample_id"]), row)
    return list(unique.values())


def mean_field(rows: list[dict[str, object]], field: str) -> float:
    return statistics.fmean(safe_float(row.get(field), 0.0) for row in rows)


def stable_text_seed(value: str) -> int:
    return sum((index + 1) * ord(char) for index, char in enumerate(value))


def fasta_ids(path: Path) -> list[str]:
    return [
        line[1:].split()[0]
        for line in path.read_text().splitlines()
        if line.startswith(">")
    ]


def fasta_stats(path: Path) -> tuple[int, int]:
    records = 0
    bases = 0
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            records += 1
        else:
            bases += len(line.strip())
    return records, bases


def write_supported_truth(
    source: Path,
    destination: Path,
    vectors: dict[int, dict[str, float]],
) -> Path:
    supported = {
        transcript
        for vector in vectors.values()
        for transcript, tpm in vector.items()
        if tpm > 0
    }
    if not supported:
        raise ValueError("oracle quantification supported no reference transcripts")
    records: list[tuple[str, list[str]]] = []
    header = ""
    sequence: list[str] = []
    for line in source.read_text().splitlines():
        if line.startswith(">"):
            if header and header[1:].split()[0] in supported:
                records.append((header, sequence))
            header = line
            sequence = []
        else:
            sequence.append(line)
    if header and header[1:].split()[0] in supported:
        records.append((header, sequence))
    if {header[1:].split()[0] for header, _ in records} != supported:
        missing = sorted(supported - {header[1:].split()[0] for header, _ in records})
        raise ValueError(f"supported reference IDs missing from FASTA: {missing[:5]}")
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w") as handle:
        for record_header, record_sequence in records:
            handle.write(record_header + "\n")
            handle.write("\n".join(record_sequence) + "\n")
    return destination


def save_oracle_vectors(outdir: Path, vectors: dict[int, dict[str, float]]) -> None:
    rows = [
        {
            "bootstrap": bootstrap,
            "truth_transcript": transcript,
            "tpm": format_float(tpm),
        }
        for bootstrap, vector in sorted(vectors.items())
        for transcript, tpm in sorted(vector.items())
    ]
    write_rows(outdir / "oracle_abundance_vectors.tsv", rows)


def load_oracle_vectors(outdir: Path, bootstraps: int) -> dict[int, dict[str, float]]:
    vectors = {bootstrap: {} for bootstrap in range(1, bootstraps + 1)}
    for row in read_tsv(outdir / "oracle_abundance_vectors.tsv"):
        vectors[int(row["bootstrap"])][row["truth_transcript"]] = safe_float(
            row["tpm"], 0.0
        )
    return vectors


def require_success(resource: dict[str, object], stage: str) -> None:
    if int(resource.get("returncode") or 0) != 0:
        raise RuntimeError(
            f"{stage} failed with return code {resource.get('returncode')}"
        )


if __name__ == "__main__":
    raise SystemExit(main())
