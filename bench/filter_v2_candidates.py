#!/usr/bin/env python3
"""Rebuild a MinTx v2 FASTA from candidate tiers at a confidence threshold."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
from typing import Iterator


def read_fasta(path: Path) -> Iterator[tuple[str, str]]:
    name = ""
    parts: list[str] = []
    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts)
                name = line[1:].split()[0]
                parts = []
            else:
                parts.append(line)
    if name:
        yield name, "".join(parts)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--confidence", required=True, type=Path)
    parser.add_argument("--fasta", required=True, action="append", type=Path)
    parser.add_argument("--min-confidence", required=True, type=float)
    parser.add_argument(
        "--discovery-min-read-support",
        type=int,
        default=0,
        help="for non-high tiers, retain records meeting this read support",
    )
    parser.add_argument(
        "--discovery-min-pair-support",
        type=int,
        default=0,
        help="for non-high tiers, alternatively retain records meeting this pair support",
    )
    parser.add_argument(
        "--max-ambiguous-transitions",
        type=int,
        default=0,
        help="maximum ambiguous graph transitions for non-high tiers; 0 disables",
    )
    parser.add_argument(
        "--max-non-dominant-transitions",
        type=int,
        help="maximum evidence-nondominant ambiguous transitions for non-high tiers",
    )
    parser.add_argument(
        "--max-unsupported-ambiguous-transitions",
        type=int,
        help="maximum ambiguous transitions below the phase-support floor for non-high tiers",
    )
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    if not 0.0 <= args.min_confidence <= 1.0:
        raise SystemExit("--min-confidence must be between 0 and 1")
    if args.discovery_min_read_support < 0 or args.discovery_min_pair_support < 0:
        raise SystemExit("support thresholds must be non-negative")
    if args.max_ambiguous_transitions < 0:
        raise SystemExit("--max-ambiguous-transitions must be non-negative")
    if (
        args.max_non_dominant_transitions is not None
        and args.max_non_dominant_transitions < 0
    ):
        raise SystemExit("--max-non-dominant-transitions must be non-negative")
    if (
        args.max_unsupported_ambiguous_transitions is not None
        and args.max_unsupported_ambiguous_transitions < 0
    ):
        raise SystemExit(
            "--max-unsupported-ambiguous-transitions must be non-negative"
        )

    with args.confidence.open(newline="") as handle:
        evidence = {
            row["transcript"]: row for row in csv.DictReader(handle, delimiter="\t")
        }
    selected: dict[str, str] = {}
    for fasta in args.fasta:
        for name, sequence in read_fasta(fasta):
            row = evidence.get(name)
            if row is None or float(row["confidence"]) < args.min_confidence:
                continue
            support_filter_enabled = (
                args.discovery_min_read_support > 0
                or args.discovery_min_pair_support > 0
            )
            support_passes = (
                row.get("tier") == "high"
                or not support_filter_enabled
                or (
                    args.discovery_min_read_support > 0
                    and int(row.get("read_support", "0"))
                    >= args.discovery_min_read_support
                )
                or (
                    args.discovery_min_pair_support > 0
                    and int(row.get("pair_support", "0"))
                    >= args.discovery_min_pair_support
                )
            )
            if support_passes:
                ambiguity_passes = (
                    row.get("tier") == "high"
                    or args.max_ambiguous_transitions == 0
                    or int(row.get("ambiguous_transitions", "0"))
                    <= args.max_ambiguous_transitions
                )
                if not ambiguity_passes:
                    continue
                non_dominant_passes = (
                    row.get("tier") == "high"
                    or args.max_non_dominant_transitions is None
                    or int(row.get("non_dominant_transitions", "0"))
                    <= args.max_non_dominant_transitions
                )
                unsupported_passes = (
                    row.get("tier") == "high"
                    or args.max_unsupported_ambiguous_transitions is None
                    or int(row.get("unsupported_ambiguous_transitions", "0"))
                    <= args.max_unsupported_ambiguous_transitions
                )
                if not non_dominant_passes or not unsupported_passes:
                    continue
                selected[name] = sequence
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w") as handle:
        for name in sorted(selected, key=transcript_number):
            row = evidence[name]
            handle.write(
                f">{name} confidence={float(row['confidence']):.8f} "
                f"tier={row.get('tier', '')} "
                f"read_support={row.get('read_support', '0')} "
                f"pair_support={row.get('pair_support', '0')} "
                f"non_dominant_joins={row.get('non_dominant_transitions', '0')} "
                f"unsupported_joins={row.get('unsupported_ambiguous_transitions', '0')}\n"
            )
            sequence = selected[name]
            for offset in range(0, len(sequence), 80):
                handle.write(sequence[offset : offset + 80] + "\n")
    print(f"selected {len(selected)} candidates", flush=True)
    return 0


def transcript_number(name: str) -> tuple[int, str]:
    try:
        return int(name.rsplit("tx", 1)[1]), name
    except (IndexError, ValueError):
        return 2**63 - 1, name


if __name__ == "__main__":
    raise SystemExit(main())
