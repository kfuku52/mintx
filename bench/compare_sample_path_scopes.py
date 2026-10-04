#!/usr/bin/env python3
"""Compare paired exact-key classifications without conflating sequence scopes.

Consumes the native targeted audit of prepare_sample_path_scopes.py outputs.
Native classifications describe exact k/k+1 occurrence support, never fragment
phasing, graph connectivity, candidate availability, or biological truth.
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path

try:
    from bench.prepare_sample_path_scopes import SCOPES
except ModuleNotFoundError:
    from prepare_sample_path_scopes import SCOPES


COMPARISONS = (
    ("reference_full", "reference_aligned"),
    ("reference_full", "comparator_full"),
    ("reference_aligned", "comparator_aligned"),
    ("comparator_full", "comparator_aligned"),
)
MEASURES = ("classification", "length", "raw_observed_kmer_fraction",
            "solid_kmer_fraction", "raw_observed_transition_fraction", "solid_transition_fraction",
            "longest_raw_run_bases", "longest_raw_run_fraction", "longest_solid_run_bases",
            "longest_solid_run_fraction", "raw_path_meets_full_threshold", "solid_path_meets_full_threshold")


def read_rows(path: Path, key: str) -> dict[str, dict[str, str]]:
    with path.open(newline="") as handle:
        rows = {}
        for row in csv.DictReader(handle, delimiter="\t"):
            name = row[key]
            if name in rows:
                raise ValueError(f"duplicate {key} in {path}: {name}")
            rows[name] = row
        return rows


def compare_scopes(mapping: Path, audit: Path, attribution: Path):
    mappings = read_rows(mapping, "audit_id")
    audits = read_rows(audit, "transcript")
    attributes = read_rows(attribution, "transcript")
    if mappings.keys() != audits.keys():
        raise ValueError("audit and scope mapping IDs differ")
    per_target = {}
    for audit_id, mapping_row in mappings.items():
        name, scope = mapping_row["transcript"], mapping_row["sequence_scope"]
        if scope not in SCOPES:
            raise ValueError(f"unknown sequence scope: {scope}")
        if name not in attributes:
            raise ValueError(f"scoped target absent from attribution: {name}")
        if int(audits[audit_id]["length"]) != int(mapping_row["scope_length"]):
            raise ValueError(f"audit and scope mapping lengths differ: {audit_id}")
        scopes = per_target.setdefault(name, {})
        if scope in scopes:
            raise ValueError(f"duplicate scope for {name}: {scope}")
        scopes[scope] = (mapping_row, audits[audit_id])
    if per_target.keys() != attributes.keys():
        raise ValueError("scope mapping and attribution target sets differ")
    details, transitions = [], Counter()
    for name, scopes in sorted(per_target.items()):
        if set(scopes) != set(SCOPES):
            raise ValueError(f"incomplete scopes for {name}")
        mapping_row = scopes["comparator_full"][0]
        identity = float(mapping_row["identity"])
        identity_bin = ("identity_exact" if identity == 1 else
                        "identity_0.99_to_1" if identity >= .99 else "identity_lt_0.99")
        attribute = attributes[name]
        groups = ["all", identity_bin]
        if attribute["stage_failure"] in ("graph_absent", "graph_disconnected"):
            groups.append("graph_blocked")
        detail = {"transcript": name, "comparator_query": mapping_row["comparator_query"],
                  "identity": mapping_row["identity"], "identity_bin": identity_bin,
                  "stage_failure": attribute["stage_failure"],
                  "geometry": attribute.get("geometry", "not_measured"),
                  "hypothesis_semantics": "comparator_not_truth;key_coverage_not_phasing"}
        for scope in SCOPES:
            row = scopes[scope][1]
            for measure in MEASURES:
                detail[f"{scope}_{measure}"] = row[measure]
        for source, destination in COMPARISONS:
            before, after = scopes[source][1], scopes[destination][1]
            for group in groups:
                transitions[(group, source, destination, "classification",
                             before["classification"], after["classification"])] += 1
                for measure in ("raw_path_meets_full_threshold", "solid_path_meets_full_threshold"):
                    transitions[(group, source, destination, measure, before[measure], after[measure])] += 1
        details.append(detail)
    summaries = [
        {"group": group, "source_scope": source, "destination_scope": destination,
         "measure": measure, "source_value": before, "destination_value": after, "transcripts": count}
        for (group, source, destination, measure, before, after), count in sorted(transitions.items())
    ]
    return details, summaries


def write_rows(path: Path, rows):
    if not rows:
        raise ValueError("cannot write empty diagnostic table")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mapping", required=True, type=Path)
    parser.add_argument("--audit", required=True, type=Path)
    parser.add_argument("--attribution", required=True, type=Path)
    parser.add_argument("--out-detail", required=True, type=Path)
    parser.add_argument("--out-transitions", required=True, type=Path)
    args = parser.parse_args(argv)
    inputs = {p.resolve() for p in (args.mapping, args.audit, args.attribution)}
    outputs = tuple(p.resolve() for p in (args.out_detail, args.out_transitions))
    if len(set(outputs)) != len(outputs) or inputs.intersection(outputs) or any(p.exists() for p in outputs):
        parser.error("output destinations must be distinct new files and must not alias inputs")
    details, summaries = compare_scopes(args.mapping, args.audit, args.attribution)
    write_rows(args.out_detail, details)
    write_rows(args.out_transitions, summaries)
    print(f"compared {len(details)} paired targets across {len(SCOPES)} sequence scopes")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
