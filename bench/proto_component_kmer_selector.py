#!/usr/bin/env python3
"""Prototype k-mer-based component FASTA selectors.

This script is intentionally runtime-plausible: it uses only read-derived
canonical k-mer counts and candidate component sequences. It can reproduce the
current greedy marginal read-kmer-cover shape and sweep a simple blended score
that adds a small total-support term to the marginal support score.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import shutil
import subprocess
import time
from collections import Counter
from dataclasses import dataclass
from pathlib import Path


ALIGNMENT_RATE_RE = re.compile(r"([0-9.]+)% overall alignment rate")
BASE_BITS = {
    ord("A"): 0,
    ord("C"): 1,
    ord("G"): 2,
    ord("T"): 3,
    ord("a"): 0,
    ord("c"): 1,
    ord("g"): 2,
    ord("t"): 3,
}


@dataclass(frozen=True)
class FastaRecord:
    name: str
    header: str
    seq: str
    kmers: tuple[int, ...]
    kmer_values: tuple[int, ...]
    total_value: int
    evidence_bonus: float = 0.0

    @property
    def length(self) -> int:
        return len(self.seq)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True)
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("-k", "--kmer", type=int, default=25)
    parser.add_argument("--min-count", type=int, default=2)
    parser.add_argument("--weight-cap", type=int, default=20)
    parser.add_argument("--budget-bases", type=int, action="append", required=True)
    parser.add_argument("--record-penalty", type=int, default=500)
    parser.add_argument(
        "--blend-weight",
        type=float,
        action="append",
        default=None,
        help="score = (marginal_value + blend_weight * total_value) / (length + penalty)",
    )
    parser.add_argument("--min-novel-kmer-fraction", type=float, default=0.0)
    parser.add_argument("--candidate-limit", type=int, default=0)
    parser.add_argument(
        "--evidence-tsv",
        help="optional per-record TSV keyed by record name for extra selector evidence",
    )
    parser.add_argument("--evidence-name-column", default="name")
    parser.add_argument(
        "--evidence-bonus",
        action="append",
        default=[],
        metavar="FIELD:SCALE",
        help="add SCALE * FIELD from --evidence-tsv to the score numerator",
    )
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--remap", action="store_true")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--bowtie2", default=shutil.which("bowtie2") or "bowtie2")
    parser.add_argument(
        "--bowtie2-build",
        default=shutil.which("bowtie2-build") or "bowtie2-build",
    )
    args = parser.parse_args()

    if args.kmer <= 0 or args.kmer > 31:
        raise SystemExit("--kmer must be in 1..31")
    blend_weights = args.blend_weight if args.blend_weight else [0.0]

    read_counts = read_kmer_counts([Path(args.left)] + ([Path(args.right)] if args.right else []), args.kmer)
    solid_counts = {
        kmer: min(count, args.weight_cap)
        for kmer, count in read_counts.items()
        if count >= args.min_count
    }
    evidence_bonus_by_name = (
        read_evidence_bonus(
            Path(args.evidence_tsv),
            args.evidence_name_column,
            parse_evidence_bonus_specs(args.evidence_bonus),
        )
        if args.evidence_tsv
        else {}
    )
    records = read_records(Path(args.assembly), solid_counts, args.kmer, evidence_bonus_by_name)
    if args.candidate_limit > 0:
        records = records[: args.candidate_limit]

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    summary_rows = []
    for budget in args.budget_bases:
        for blend_weight in blend_weights:
            label = f"blend{blend_weight:g}_budget{budget}"
            selected = select_blended_cover(
                records,
                budget,
                args.record_penalty,
                blend_weight,
                args.min_novel_kmer_fraction,
            )
            fasta = outdir / f"{label}.fa"
            write_fasta(fasta, selected)
            row = summarize_selection(label, budget, blend_weight, selected)
            if args.remap:
                row.update(
                    remap_subset(
                        fasta,
                        Path(args.left),
                        Path(args.right) if args.right else None,
                        args.threads,
                        args.bowtie2,
                        args.bowtie2_build,
                    )
                )
            summary_rows.append(row)
    write_summary(outdir / "summary.tsv", summary_rows)
    return 0


def read_kmer_counts(paths: list[Path], k: int) -> Counter[int]:
    counts: Counter[int] = Counter()
    for path in paths:
        for seq in iter_fastx(path):
            counts.update(canonical_kmers(seq, k))
    return counts


def open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt")
    return path.open()


def iter_fastx(path: Path):
    with open_text(path) as handle:
        first = ""
        for raw in handle:
            first = raw.strip()
            if first:
                break
        if not first:
            return
        if first.startswith("@"):
            header = first
            while header:
                seq = handle.readline().strip()
                plus = handle.readline()
                qual = handle.readline()
                if not seq or not plus or not qual:
                    raise SystemExit(f"truncated FASTQ record in {path}")
                yield seq
                header = handle.readline().strip()
            return
        if not first.startswith(">"):
            raise SystemExit(f"expected FASTA/FASTQ header in {path}")
        chunks = []
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                yield "".join(chunks)
                chunks = []
            else:
                chunks.append(line)
        yield "".join(chunks)


def read_records(
    path: Path,
    solid_counts: dict[int, int],
    k: int,
    evidence_bonus_by_name: dict[str, float] | None = None,
) -> list[FastaRecord]:
    records = []
    name = ""
    header = ""
    chunks = []
    evidence_bonus_by_name = evidence_bonus_by_name or {}
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append(
                        make_record(
                            name,
                            header,
                            "".join(chunks).upper(),
                            solid_counts,
                            k,
                            evidence_bonus_by_name.get(name, 0.0),
                        )
                    )
                header = line[1:]
                name = header.split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name:
        records.append(
            make_record(
                name,
                header,
                "".join(chunks).upper(),
                solid_counts,
                k,
                evidence_bonus_by_name.get(name, 0.0),
            )
        )
    return records


def make_record(
    name: str,
    header: str,
    seq: str,
    solid_counts: dict[int, int],
    k: int,
    evidence_bonus: float = 0.0,
) -> FastaRecord:
    kmers = tuple(kmer for kmer in canonical_kmers(seq, k) if kmer in solid_counts)
    kmer_values = tuple(solid_counts[kmer] for kmer in kmers)
    total_value = sum(kmer_values)
    return FastaRecord(name, header, seq, kmers, kmer_values, total_value, evidence_bonus)


def parse_evidence_bonus_specs(specs: list[str]) -> list[tuple[str, float]]:
    parsed = []
    for spec in specs:
        if ":" not in spec:
            raise SystemExit(f"--evidence-bonus must be FIELD:SCALE, got {spec!r}")
        field, scale = spec.rsplit(":", 1)
        if not field:
            raise SystemExit(f"--evidence-bonus field is empty in {spec!r}")
        try:
            parsed.append((field, float(scale)))
        except ValueError as exc:
            raise SystemExit(f"--evidence-bonus scale is not numeric in {spec!r}") from exc
    return parsed


def read_evidence_bonus(
    path: Path,
    name_column: str,
    specs: list[tuple[str, float]],
) -> dict[str, float]:
    if not specs:
        return {}
    bonuses: dict[str, float] = {}
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = set(reader.fieldnames or [])
        required = {name_column, *(field for field, _scale in specs)}
        missing = required - fieldnames
        if missing:
            raise SystemExit(
                f"{path} is missing evidence columns: {', '.join(sorted(missing))}"
            )
        for row in reader:
            name = row.get(name_column, "")
            if not name:
                continue
            bonus = 0.0
            for field, scale in specs:
                bonus += parse_float(row.get(field, "")) * scale
            bonuses[name] = bonus
    return bonuses


def parse_float(value: str) -> float:
    try:
        return float(value)
    except ValueError:
        return 0.0


def canonical_kmers(seq: str, k: int) -> set[int]:
    mask = (1 << (2 * k)) - 1
    forward = 0
    reverse = 0
    valid = 0
    kmers = set()
    for char in seq:
        code = BASE_BITS.get(ord(char))
        if code is None:
            forward = 0
            reverse = 0
            valid = 0
            continue
        forward = ((forward << 2) | code) & mask
        reverse = (reverse >> 2) | ((3 - code) << (2 * (k - 1)))
        valid += 1
        if valid >= k:
            kmers.add(min(forward, reverse))
    return kmers


def select_blended_cover(
    records: list[FastaRecord],
    budget_bases: int,
    record_penalty: int,
    blend_weight: float,
    min_novel_kmer_fraction: float,
) -> list[FastaRecord]:
    selected = []
    selected_bases = 0
    covered = set()
    remaining = list(range(len(records)))
    while remaining:
        best_pos = None
        best_key = None
        best_marginal = 0
        for pos, record_idx in enumerate(remaining):
            record = records[record_idx]
            if selected_bases + record.length > budget_bases:
                continue
            marginal = sum(
                value
                for kmer, value in zip(record.kmers, record.kmer_values)
                if kmer not in covered
            )
            if marginal == 0 and selected:
                continue
            if min_novel_kmer_fraction > 0.0 and record.kmers:
                novel_kmers = sum(1 for kmer in record.kmers if kmer not in covered)
                novel_fraction = novel_kmers / len(record.kmers)
                if novel_fraction < min_novel_kmer_fraction:
                    continue
            score = (
                marginal + blend_weight * record.total_value + record.evidence_bonus
            ) / max(1, record.length + record_penalty)
            key = (
                score,
                marginal,
                record.total_value,
                record.evidence_bonus,
                record.length,
            )
            if best_key is None or key > best_key:
                best_key = key
                best_pos = pos
                best_marginal = marginal
        if best_pos is None:
            break
        record_idx = remaining.pop(best_pos)
        record = records[record_idx]
        selected.append(record)
        selected_bases += record.length
        covered.update(record.kmers)
    return selected


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    with path.open("w") as handle:
        for idx, record in enumerate(records, start=1):
            handle.write(f">Proto_cp{idx} source={record.name} {record.header}\n")
            for start in range(0, len(record.seq), 80):
                handle.write(record.seq[start : start + 80] + "\n")


def summarize_selection(
    label: str, budget: int, blend_weight: float, selected: list[FastaRecord]
) -> dict[str, str]:
    lengths = [record.length for record in selected]
    bases = sum(lengths)
    return {
        "selector": label,
        "budget": str(budget),
        "blend_weight": f"{blend_weight:g}",
        "records": str(len(selected)),
        "bases": str(bases),
        "n50": str(n50(lengths)),
        "total_kmer_value": str(sum(record.total_value for record in selected)),
        "total_evidence_bonus": f"{sum(record.evidence_bonus for record in selected):.6g}",
        "remap_overall_alignment_rate": "",
        "remap_per_assembly_mbase": "",
        "remap_seconds": "",
    }


def n50(lengths: list[int]) -> int:
    total = sum(lengths)
    so_far = 0
    for length in sorted(lengths, reverse=True):
        so_far += length
        if so_far >= total / 2:
            return length
    return 0


def remap_subset(
    fasta: Path,
    left: Path,
    right: Path | None,
    threads: int,
    bowtie2: str,
    bowtie2_build: str,
) -> dict[str, str]:
    index_prefix = fasta.with_suffix(".bt2")
    log = fasta.with_suffix(".remap.log")
    start = time.perf_counter()
    subprocess.run(
        [bowtie2_build, str(fasta), str(index_prefix)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    cmd = [bowtie2, "-x", str(index_prefix), "-p", str(max(1, threads)), "--no-unal", "-S", "/dev/null"]
    if right:
        cmd.extend(["-1", str(left), "-2", str(right)])
    else:
        cmd.extend(["-U", str(left)])
    with log.open("w") as stderr:
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=stderr)
    elapsed = time.perf_counter() - start
    match = ALIGNMENT_RATE_RE.search(log.read_text(errors="replace"))
    rate = float(match.group(1)) / 100.0 if match else 0.0
    bases = sum(len(record.seq) for record in read_plain_fasta(fasta))
    return {
        "remap_overall_alignment_rate": f"{rate:.4f}",
        "remap_per_assembly_mbase": f"{(rate / (bases / 1_000_000)) if bases else 0.0:.11f}",
        "remap_seconds": f"{elapsed:.3f}",
    }


def read_plain_fasta(path: Path) -> list[FastaRecord]:
    return read_records(path, {}, 1)


def write_summary(path: Path, rows: list[dict[str, str]]) -> None:
    fields = [
        "selector",
        "budget",
        "blend_weight",
        "records",
        "bases",
        "n50",
        "total_kmer_value",
        "total_evidence_bonus",
        "remap_overall_alignment_rate",
        "remap_per_assembly_mbase",
        "remap_seconds",
    ]
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    raise SystemExit(main())
