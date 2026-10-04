#!/usr/bin/env python3
"""Locate weak exact-key runs in the optional native raw position-count export.

An interval is a run of weak k-mer or k+1-mer *start positions*, not a missing
base interval or a proven assembler repair. Projected base spans overlap their
flanks. Counts pool canonical keys across all records and cannot establish read
phasing, repeat placement, independent fragments, or sequence correctness.
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


INTERVAL_FIELDS = (
    "transcript", "sequence_scope", "read_surface", "target_length", "k", "window_kind", "count_threshold",
    "start_position0", "end_position0_exclusive", "weak_window_positions", "projected_base_start0",
    "projected_base_end0_exclusive", "projected_base_span_length", "location", "left_strong_run_windows", "right_strong_run_windows",
    "left_threshold_path_flank_bases", "right_threshold_path_flank_bases", "both_threshold_path_flanks",
    "raw_absent_windows", "subthreshold_observed_windows", "invalid_windows", "minimum_valid_raw_count",
    "maximum_valid_raw_count", "count_zero_windows", "count_one_windows", "count_two_windows",
    "short_internal_observed_weak_hypothesis", "short_internal_observed_weak_with_path_flanks",
    "max_internal_weak_windows", "min_path_flank_bases", "identifiability",
)


def target_profiles(path: Path):
    """Stream one target at a time; reject incomplete or mixed-surface profiles."""
    with path.open(newline="") as handle:
        current, rows, completed = None, [], set()
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["profile_schema_version"] not in ("1", "2") or row["read_surface"] != "raw_uncorrected":
                raise ValueError("only native schema 1/2 raw_uncorrected profiles are supported")
            name = row["transcript"]
            if name != current:
                if rows:
                    yield validate_target(rows)
                    completed.add(current)
                if name in completed:
                    raise ValueError(f"target profile is not contiguous: {name}")
                current, rows = name, []
            if int(row["position0"]) != len(rows):
                raise ValueError(f"target positions are not complete and ordered: {name}")
            rows.append(row)
        if rows:
            yield validate_target(rows)


def validate_target(rows):
    first = rows[0]
    name, length, k = first["transcript"], int(first["target_length"]), int(first["k"])
    if len(rows) != length:
        raise ValueError(f"incomplete target position profile: {name}")
    invalid_prefix = [0]
    for row in rows:
        if row["base_valid"] not in ("0", "1"):
            raise ValueError(f"invalid base validity: {name}")
        invalid_prefix.append(invalid_prefix[-1] + int(row["base_valid"] == "0"))
    for row in rows:
        if any(row[key] != first[key] for key in ("transcript", "sequence_scope", "target_length", "k", "solid_count", "profile_schema_version")):
            raise ValueError(f"inconsistent target metadata: {name}")
        for kind, width in (("kmer", k), ("transition", k + 1)):
            state, count = row[f"{kind}_state"], row[f"{kind}_occurrence_count"]
            inside = int(row["position0"]) + width <= length
            if state not in ("valid", "invalid_bases", "outside_target") or (state == "outside_target") != (not inside):
                raise ValueError(f"invalid {kind} window state: {name}")
            if inside:
                position = int(row["position0"])
                has_invalid = invalid_prefix[position + width] != invalid_prefix[position]
                if (state == "invalid_bases") != has_invalid:
                    raise ValueError(f"{kind} validity conflicts with base positions: {name}")
            if (state == "valid" and (count == "NA" or int(count) < 0)) or (state != "valid" and count != "NA"):
                raise ValueError(f"invalid {kind} count: {name}")
            if row["profile_schema_version"] == "2":
                pairs = row[f"{kind}_distinct_input_pairs"]
                if state == "valid":
                    if (pairs == "NA" or int(pairs) < 0 or int(pairs) > int(count)
                            or (int(pairs) == 0) != (int(count) == 0)):
                        raise ValueError(f"invalid {kind} distinct input-pair count: {name}")
                elif pairs != "NA":
                    raise ValueError(f"invalid {kind} distinct input-pair NA state: {name}")
    return rows


def count_column(kind, count_surface):
    if count_surface == "raw_occurrences":
        return f"{kind}_occurrence_count"
    if count_surface == "distinct_input_pairs":
        return f"{kind}_distinct_input_pairs"
    raise ValueError(f"unsupported count surface: {count_surface}")


def threshold_path_runs(rows, threshold, count_surface="raw_occurrences"):
    """Contiguous supported k AND k+1 runs ending/starting at each node."""
    k, length = int(rows[0]["k"]), int(rows[0]["target_length"])
    node_rows, edge_rows = rows[:max(0, length - k + 1)], rows[:max(0, length - k)]
    nodes = [row["kmer_state"] == "valid" and int(row[count_column("kmer", count_surface)]) >= threshold for row in node_rows]
    edges = [row["transition_state"] == "valid" and int(row[count_column("transition", count_surface)]) >= threshold for row in edge_rows]
    ending, run = [], 0
    for index, supported in enumerate(nodes):
        run = (run + 1 if run and edges[index - 1] else 1) if supported else 0
        ending.append(run + k - 1 if run else 0)
    starting, run = [0] * len(nodes), 0
    for index in range(len(nodes) - 1, -1, -1):
        run = (run + 1 if run and edges[index] else 1) if nodes[index] else 0
        starting[index] = run + k - 1 if run else 0
    return ending, starting


def weak_intervals(rows, thresholds=(1, 2, 3), max_internal_weak_windows=64, min_path_flank_bases=54,
                   count_surface="raw_occurrences"):
    first = rows[0]
    k, length = int(first["k"]), int(first["target_length"])
    result = []
    if count_surface == "distinct_input_pairs" and first["profile_schema_version"] != "2":
        raise ValueError("distinct input-pair counts require native profile schema 2")
    path_runs = {threshold: threshold_path_runs(rows, threshold, count_surface) for threshold in thresholds}
    for kind, width in (("kmer", k), ("transition", k + 1)):
        windows = rows[:max(0, length - width + 1)]
        counts = [int(row[count_column(kind, count_surface)]) if row[f"{kind}_state"] == "valid" else None for row in windows]
        for threshold in thresholds:
            strong = [count is not None and count >= threshold for count in counts]
            left_runs, run = [], 0
            for supported in strong:
                left_runs.append(run)
                run = run + 1 if supported else 0
            right_runs, run = [0] * len(strong), 0
            for index in range(len(strong) - 1, -1, -1):
                right_runs[index] = run
                run = run + 1 if strong[index] else 0
            start = 0
            while start < len(strong):
                if strong[start]:
                    start += 1
                    continue
                end = start + 1
                while end < len(strong) and not strong[end]:
                    end += 1
                values = counts[start:end]
                valid = [count for count in values if count is not None]
                location = ("all_keys_weak" if start == 0 and end == len(strong) else
                            "left_boundary" if start == 0 else
                            "right_boundary" if end == len(strong) else "internal")
                raw_absent = sum(count == 0 for count in valid)
                invalid = len(values) - len(valid)
                ending, starting = path_runs[threshold]
                left_node = start - 1 if kind == "kmer" else start
                right_node = end
                left_path_bases = ending[left_node] if 0 <= left_node < len(ending) else 0
                right_path_bases = starting[right_node] if right_node < len(starting) else 0
                both_path_flanks = left_path_bases >= min_path_flank_bases and right_path_bases >= min_path_flank_bases
                observed_internal = (location == "internal" and threshold > 1
                                     and end - start <= max_internal_weak_windows and raw_absent == 0 and invalid == 0)
                result.append({
                    "transcript": first["transcript"], "sequence_scope": first["sequence_scope"],
                    "read_surface": "raw_uncorrected", "target_length": length, "k": k,
                    "window_kind": kind, "count_threshold": threshold,
                    "start_position0": start, "end_position0_exclusive": end,
                    "weak_window_positions": end - start, "projected_base_start0": start,
                    "projected_base_end0_exclusive": end - 1 + width,
                    "projected_base_span_length": end - start + width - 1,
                    "location": location, "left_strong_run_windows": left_runs[start],
                    "right_strong_run_windows": right_runs[end - 1],
                    "left_threshold_path_flank_bases": left_path_bases,
                    "right_threshold_path_flank_bases": right_path_bases,
                    "both_threshold_path_flanks": int(both_path_flanks),
                    "raw_absent_windows": raw_absent, "subthreshold_observed_windows": len(valid) - raw_absent,
                    "invalid_windows": invalid, "minimum_valid_raw_count": min(valid) if valid else "NA",
                    "maximum_valid_raw_count": max(valid) if valid else "NA",
                    "count_zero_windows": raw_absent, "count_one_windows": valid.count(1),
                    "count_two_windows": valid.count(2),
                    "short_internal_observed_weak_hypothesis": int(observed_internal),
                    "short_internal_observed_weak_with_path_flanks": int(observed_internal and both_path_flanks),
                    "max_internal_weak_windows": max_internal_weak_windows,
                    "min_path_flank_bases": min_path_flank_bases,
                    "identifiability": "not_measured",
                })
                if count_surface != "raw_occurrences":
                    result[-1]["count_surface"] = count_surface
                start = end
    return result


def summarize(path: Path, thresholds=(1, 2, 3), max_internal_weak_windows=64, min_path_flank_bases=54,
              count_surface="raw_occurrences"):
    intervals, target_rows = [], []
    for rows in target_profiles(path):
        target_intervals = weak_intervals(rows, thresholds, max_internal_weak_windows, min_path_flank_bases, count_surface)
        intervals.extend(target_intervals)
        for kind in ("kmer", "transition"):
            for threshold in thresholds:
                chosen = [row for row in target_intervals if row["window_kind"] == kind and row["count_threshold"] == threshold]
                locations = Counter(row["location"] for row in chosen)
                target_rows.append({
                    "transcript": rows[0]["transcript"], "sequence_scope": rows[0]["sequence_scope"],
                    "read_surface": "raw_uncorrected", "target_length": rows[0]["target_length"],
                    "k": rows[0]["k"], "window_kind": kind, "count_threshold": threshold,
                    "weak_runs": len(chosen), "weak_window_positions": sum(row["weak_window_positions"] for row in chosen),
                    "left_boundary_weak": int(bool(locations["left_boundary"] or locations["all_keys_weak"])),
                    "right_boundary_weak": int(bool(locations["right_boundary"] or locations["all_keys_weak"])),
                    "both_boundary_deficits": int(bool(locations["all_keys_weak"] or (locations["left_boundary"] and locations["right_boundary"]))),
                    "internal_weak_runs": locations["internal"],
                    "raw_absent_windows": sum(row["raw_absent_windows"] for row in chosen),
                    "count_one_windows": sum(row["count_one_windows"] for row in chosen),
                    "count_two_windows": sum(row["count_two_windows"] for row in chosen),
                    "short_internal_observed_weak_hypotheses": sum(row["short_internal_observed_weak_hypothesis"] for row in chosen),
                    "short_internal_observed_weak_with_path_flanks": sum(row["short_internal_observed_weak_with_path_flanks"] for row in chosen),
                    "min_path_flank_bases": min_path_flank_bases,
                    "invalid_bases": sum(row["base_valid"] == "0" for row in rows),
                    "identifiability": "not_measured",
                })
                if count_surface != "raw_occurrences":
                    target_rows[-1]["count_surface"] = count_surface
    return intervals, target_rows


def pair_support_summaries(rows, min_path_flank_bases=54):
    """Split raw count-2 window positions and raw count-3 gap runs by pair count.

    The selections use raw occurrence counts. Paired flank fields separately
    require k AND k+1 counts >=3 distinct input pairs. Neither field proves
    that the same pair spans a gap or that input pairs are independent molecules.
    """
    first = rows[0]
    if first["profile_schema_version"] != "2":
        raise ValueError("distinct input-pair support summaries require native profile schema 2")
    raw_intervals = weak_intervals(rows, (3,), 64, min_path_flank_bases)
    ending, starting = threshold_path_runs(rows, 3, "distinct_input_pairs")
    result = []
    for kind in ("kmer", "transition"):
        chosen = [row for row in raw_intervals if row["window_kind"] == kind]
        selections = {
            "all_raw_count3_weak_runs": chosen,
            "raw_internal_weak_runs": [row for row in chosen if row["location"] == "internal"],
            "raw_boundary_weak_runs": [row for row in chosen if row["location"] != "internal"],
        }
        for limit in (32, 64):
            short = [row for row in chosen if row["short_internal_observed_weak_hypothesis"]
                     and row["weak_window_positions"] <= limit]
            selections[f"raw_observed_internal_weak_le{limit}"] = short
            selections[f"raw_observed_internal_weak_le{limit}_raw_flanks"] = [
                row for row in short if row["both_threshold_path_flanks"]]
        for selection, gaps in selections.items():
            pair_one, pair_two, fully_two, paired_flanks, fully_two_flanked = 0, 0, 0, 0, 0
            for gap in gaps:
                start, end = gap["start_position0"], gap["end_position0_exclusive"]
                window_rows = rows[start:end]
                for row in window_rows:
                    if row[f"{kind}_occurrence_count"] == "2":
                        pair_one += row[f"{kind}_distinct_input_pairs"] == "1"
                        pair_two += row[f"{kind}_distinct_input_pairs"] == "2"
                all_two = all(row[f"{kind}_state"] == "valid"
                              and int(row[f"{kind}_distinct_input_pairs"]) >= 2 for row in window_rows)
                left_node, right_node = (start - 1 if kind == "kmer" else start), end
                left_bases = ending[left_node] if 0 <= left_node < len(ending) else 0
                right_bases = starting[right_node] if right_node < len(starting) else 0
                both_flanks = left_bases >= min_path_flank_bases and right_bases >= min_path_flank_bases
                fully_two += all_two
                paired_flanks += both_flanks
                fully_two_flanked += all_two and both_flanks
            result.append({
                "transcript": first["transcript"], "sequence_scope": first["sequence_scope"],
                "read_surface": "raw_uncorrected", "k": first["k"], "window_kind": kind,
                "selection": selection, "raw_occurrence_weak_threshold": 3,
                "min_path_flank_bases": min_path_flank_bases, "weak_runs": len(gaps),
                "raw_count_two_window_positions": pair_one + pair_two,
                "raw_count_two_distinct_pair_one_window_positions": pair_one,
                "raw_count_two_distinct_pair_two_window_positions": pair_two,
                "runs_with_all_weak_keys_in_at_least_two_input_pairs": fully_two,
                "runs_with_both_distinct_pair_count3_path_flanks": paired_flanks,
                "runs_with_both_pair_count3_flanks_and_weak_keys_in_at_least_two_pairs": fully_two_flanked,
                "count_unit": "target_window_start_positions_not_unique_keys",
                "identifiability": "not_measured",
            })
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--positions", required=True, type=Path)
    parser.add_argument("--out-intervals", required=True, type=Path)
    parser.add_argument("--out-targets", required=True, type=Path)
    parser.add_argument("--thresholds", nargs="+", type=int, default=[1, 2, 3])
    parser.add_argument("--max-internal-weak-windows", type=int, default=64)
    parser.add_argument("--min-path-flank-bases", type=int, default=54)
    parser.add_argument("--count-surface", choices=("raw_occurrences", "distinct_input_pairs"), default="raw_occurrences")
    parser.add_argument("--out-pair-support", type=Path,
                        help="Optional schema-2 raw count-2 split and raw count-3 gap/flank support TSV")
    args = parser.parse_args(argv)
    outputs = [args.out_intervals.resolve(), args.out_targets.resolve()]
    if args.out_pair_support is not None:
        outputs.append(args.out_pair_support.resolve())
    if (any(value < 1 for value in args.thresholds) or len(set(args.thresholds)) != len(args.thresholds)
            or args.max_internal_weak_windows < 1 or args.min_path_flank_bases < 1):
        parser.error("thresholds must be distinct positive counts; weak-window limit must be positive")
    if len(set(outputs)) != len(outputs) or args.positions.resolve() in outputs or any(path.exists() for path in outputs):
        parser.error("output destinations must be distinct new files and must not alias the input")
    intervals, targets = summarize(args.positions, args.thresholds, args.max_internal_weak_windows,
                                   args.min_path_flank_bases, args.count_surface)
    if not targets:
        parser.error("position profile contains no targets")
    pair_support = []
    if args.out_pair_support is not None:
        for rows in target_profiles(args.positions):
            pair_support.extend(pair_support_summaries(rows, args.min_path_flank_bases))
    interval_fields = (*INTERVAL_FIELDS, "count_surface") if args.count_surface != "raw_occurrences" else INTERVAL_FIELDS
    tables = [(args.out_intervals, intervals, interval_fields), (args.out_targets, targets, list(targets[0]))]
    if pair_support:
        tables.append((args.out_pair_support, pair_support, list(pair_support[0])))
    for path, rows, fields in tables:
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("x", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(rows)
    print(f"summarized {len(targets)} target/threshold/window-kind profiles and {len(intervals)} weak runs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
