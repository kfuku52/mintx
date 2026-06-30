#!/usr/bin/env python3
"""Diagnose read-remap density over a component-path FASTA.

This is an oracle-style benchmark helper. It maps reads back to a candidate
component FASTA with Bowtie2, counts primary alignments per record, and can
emit a budgeted FASTA ranked by read alignments per base. The result is not a
runtime MinTx feature; it tells us whether a better final selector might exist.
"""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path


HEADER_LEN_RE = re.compile(r"\blen=(\d+)\b")


@dataclass
class FastaRecord:
    name: str
    header: str
    seq: str

    @property
    def length(self) -> int:
        match = HEADER_LEN_RE.search(self.header)
        if match:
            return int(match.group(1))
        return len(self.seq)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--assembly", required=True, help="candidate component FASTA")
    parser.add_argument("--selected", help="optional selected FASTA for membership annotation")
    parser.add_argument("--left", required=True)
    parser.add_argument("--right")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--out-tsv", required=True)
    parser.add_argument("--oracle-fasta", help="optional read-density budgeted output FASTA")
    parser.add_argument("--budget-bases", type=int, default=0)
    parser.add_argument("--record-penalty", type=int, default=0)
    parser.add_argument(
        "--bowtie2-build",
        default=shutil.which("bowtie2-build") or "bowtie2-build",
    )
    parser.add_argument("--bowtie2", default=shutil.which("bowtie2") or "bowtie2")
    args = parser.parse_args()

    records = read_fasta(Path(args.assembly))
    selected_sequences = (
        {record.seq for record in read_fasta(Path(args.selected))} if args.selected else set()
    )
    counts = count_primary_alignments(records, args)
    write_tsv(Path(args.out_tsv), records, selected_sequences, counts, args.record_penalty)
    if args.oracle_fasta:
        if args.budget_bases <= 0:
            raise SystemExit("--oracle-fasta requires --budget-bases > 0")
        oracle = select_by_read_density(records, counts, args.budget_bases, args.record_penalty)
        write_fasta(Path(args.oracle_fasta), oracle)
    return 0


def read_fasta(path: Path) -> list[FastaRecord]:
    records: list[FastaRecord] = []
    name = ""
    header = ""
    chunks: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    records.append(FastaRecord(name=name, header=header, seq="".join(chunks)))
                header = line[1:]
                name = header.split()[0]
                chunks = []
            else:
                chunks.append(line.upper())
    if name:
        records.append(FastaRecord(name=name, header=header, seq="".join(chunks)))
    return records


def count_primary_alignments(records: list[FastaRecord], args: argparse.Namespace) -> dict[str, int]:
    with tempfile.TemporaryDirectory(prefix="mintx-remap-density-") as tmp:
        index_prefix = Path(tmp) / "assembly"
        build_cmd = [args.bowtie2_build, args.assembly, str(index_prefix)]
        subprocess.run(build_cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        cmd = [
            args.bowtie2,
            "-x",
            str(index_prefix),
            "-p",
            str(max(1, args.threads)),
            "--no-unal",
            "-S",
            "-",
        ]
        if args.right:
            cmd.extend(["-1", args.left, "-2", args.right])
        else:
            cmd.extend(["-U", args.left])
        counts = {record.name: 0 for record in records}
        proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
            text=True,
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            if not line or line.startswith("@"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 3:
                continue
            flag = int(fields[1])
            if flag & 0x4 or flag & 0x100 or flag & 0x800:
                continue
            reference = fields[2]
            if reference in counts:
                counts[reference] += 1
        returncode = proc.wait()
        if returncode != 0:
            raise subprocess.CalledProcessError(returncode, cmd)
        return counts


def write_tsv(
    path: Path,
    records: list[FastaRecord],
    selected_sequences: set[str],
    counts: dict[str, int],
    record_penalty: int,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = [
        "rank",
        "name",
        "length",
        "primary_alignments",
        "alignments_per_kbase",
        "score_with_penalty",
        "selected_sequence",
        "header",
    ]
    rows = []
    for idx, record in enumerate(records, start=1):
        count = counts.get(record.name, 0)
        denominator = record.length + record_penalty
        score = count / denominator if denominator else 0.0
        rows.append(
            {
                "rank": idx,
                "name": record.name,
                "length": record.length,
                "primary_alignments": count,
                "alignments_per_kbase": f"{(count * 1000 / record.length) if record.length else 0.0:.6f}",
                "score_with_penalty": f"{score:.9f}",
                "selected_sequence": str(record.seq in selected_sequences).lower(),
                "header": record.header,
            }
        )
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def select_by_read_density(
    records: list[FastaRecord],
    counts: dict[str, int],
    budget_bases: int,
    record_penalty: int,
) -> list[FastaRecord]:
    ranked = sorted(
        records,
        key=lambda record: (
            counts.get(record.name, 0) / max(1, record.length + record_penalty),
            counts.get(record.name, 0),
            record.length,
        ),
        reverse=True,
    )
    selected = []
    bases = 0
    for record in ranked:
        if bases + record.length > budget_bases:
            continue
        selected.append(record)
        bases += record.length
    return selected


def write_fasta(path: Path, records: list[FastaRecord]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w") as handle:
        for idx, record in enumerate(records, start=1):
            handle.write(f">Oracle_cp{idx} source={record.name} {record.header}\n")
            for start in range(0, len(record.seq), 80):
                handle.write(record.seq[start : start + 80] + "\n")


if __name__ == "__main__":
    raise SystemExit(main())
