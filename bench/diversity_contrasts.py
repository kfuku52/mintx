"""Predefined paired comparisons and equally weighted, seed-level summaries."""

from collections import Counter, defaultdict
from dataclasses import dataclass
from statistics import fmean

if __package__:
    from .diversity_io import require
    from .diversity_profile import HET, REFERENCES
else:
    from diversity_io import require
    from diversity_profile import HET, REFERENCES


@dataclass(frozen=True)
class Point:
    value: float | None
    n: int
    truth: float | None = None
    truth_n: int | None = None
    missing: str | None = None


def mean(values):
    numbers = [v for v in values if v is not None]
    return fmean(numbers) if numbers else None


def difference(a, b):
    return None if a is None or b is None else b-a


def observations(products, known, assemblies):
    data = {}
    for model, mode in [("blind", "combined"), ("declared", "declared")]:
        if mode not in products:
            continue
        points = {}
        for name, (_, field, denom) in REFERENCES.items():
            metric = products[mode].report["metrics"][name]
            points[name] = Point(metric["value"], metric["denominator"], known[field],
                                 known[denom], metric["missing_reason"])
        data[model] = points
    for model, a in assemblies.items():
        points = {}
        for name, denom in [
            ("exact_records", "outputs"), ("near_records", "outputs"),
            ("exact_one_to_one", "targets"), ("near_one_to_one", "targets"),
            ("exact_f1", None), ("near_f1", None), ("phase_near_one_to_one", "phase_targets"),
            ("assigned", "outputs"), ("chimeras", "outputs"), ("chimera_fraction", "outputs"),
            ("mosaics", "phase_informative"), ("mosaic_fraction", "phase_informative"),
            ("local_switch_rate", "local_pairs"), ("distant_switch_rate", "distant_pairs"),
            ("all_distant_switch_rate", "all_distant_pairs"),
            ("adjacent_switches", "adjacent_pairs"), ("adjacent_switch_rate", "adjacent_pairs"),
            ("adjacent_pairs", "possible_adjacent"), ("nearest_errors", "aligned_bases"),
            ("nearest_error_rate", "aligned_bases"), ("nonallelic_errors", "aligned_bases"),
            ("nonallelic_error_rate", "aligned_bases"), ("low_near_recall", "low_targets"),
            ("minor_near_recall", "minor_targets"),
            ("target_near_recall", "target_targets"), ("isoform_near_recall", "isoform_targets"),
            ("paralog_near_recall", "paralog_targets"),
        ]:
            n = a[denom] if denom else a["targets"] + a["outputs"]
            points[name] = Point(a[name], n, missing="no_" + denom if a[name] is None else None)
        data[model] = points
    for mode in ("combined", "plain", "baseline"):
        if mode in products:
            run = products[mode].run
            data["cost_" + mode] = {k: Point(run[k], 1) for k in ("elapsed_s", "peak_rss_kib")}
    return data


class Contrasts:
    def __init__(self, out, cases, seeds):
        self.out = out
        self.cases = cases
        self.seeds = seeds
        self.groups = defaultdict(list)
        self.profiles = defaultdict(list)

    def compare(self, seed, left_case, left_model, right_case, right_model, left, right):
        require(left and left.keys() == right.keys(), "unmatched endpoint set")
        for name, a in left.items():
            b = right[name]
            labels = (left_case, left_model, right_case, right_model, name)
            pair = dict(zip(("control", "control_model", "case", "model", "metric"), labels))
            delta = difference(a.value, b.value)
            truth_delta = difference(a.truth, b.truth)
            self.groups[labels].append((seed, a, b, delta, truth_delta))
            self.out.add("contrasts.tsv.gz", dict(seed=seed) | pair |
                         dict(control_value=a.value, value=b.value, delta=delta,
                              relative_delta=delta/a.value if a.value and delta is not None else None,
                              control_support=a.n, support=b.n, control_missing=a.missing,
                              missing=b.missing, control_truth=a.truth, truth=b.truth,
                              truth_delta=truth_delta, control_truth_support=a.truth_n,
                              truth_support=b.truth_n))

    def record_seed(self, seed, samples):
        require(set(samples) == {c.name for c in self.cases}, "missing or extra sample")
        for case in self.cases:
            data = samples[case.name]
            for model in ("blind", "declared"):
                if model in data:
                    for name, point in data[model].items():
                        self.profiles[case.name, model, name].append((seed, point))
            pairs = [("primary", "alternate")]
            if "baseline" in data:
                pairs.extend([("baseline", "primary"), ("baseline", "alternate"),
                              ("cost_baseline", "cost_combined")])
            if "cost_plain" in data:
                pairs.append(("cost_plain", "cost_combined"))
            for a, b in pairs:
                self.compare(seed, case.name, a, case.name, b, data[a], data[b])
            if not case.control:
                continue
            control = samples[case.control]
            for model in ["blind", "primary", "alternate"]:
                self.compare(seed, case.control, model, case.name, model, control[model], data[model])
            if case.declare:
                self.compare(seed, case.control, "declared", case.name, "declared",
                             {HET: control["declared"][HET]}, {HET: data["declared"][HET]})

    def finish(self):
        for (case, model, name), points in self.profiles.items():
            require([seed for seed, _ in points] == self.seeds, "unmatched profile seeds")
            rows = [p for _, p in points]
            errors = [p.value-p.truth for p in rows if p.value is not None and p.truth is not None]
            self.out.add("profile_summary.tsv", dict(case=case, model=model, metric=name,
                         group=REFERENCES[name][0], samples=len(rows),
                         estimates=sum(p.value is not None for p in rows),
                         known=sum(p.truth is not None for p in rows), comparable=len(errors),
                         support=sum(p.n for p in rows), truth_support=sum(p.truth_n for p in rows),
                         called_support=sum(p.n for p in rows if p.value is not None),
                         called_truth_support=sum(p.truth_n for p in rows if p.value is not None),
                         mean_truth=mean(p.truth for p in rows), mean_estimate=mean(p.value for p in rows),
                         mean_difference=mean(errors), mean_absolute_difference=mean(map(abs, errors)),
                         missing=Counter(p.missing for p in rows if p.missing)))
        for labels, rows in self.groups.items():
            require([row[0] for row in rows] == self.seeds, f"unmatched contrast {labels}")
            deltas = [row[3] for row in rows if row[3] is not None]
            target = [row[4] for row in rows if row[4] is not None]
            paired = [row[3]-row[4] for row in rows if row[3] is not None and row[4] is not None]
            group = dict(zip(("control", "control_model", "case", "model", "metric"), labels))
            self.out.add("paired_summary.tsv", group |
                         dict(samples=len(rows), complete=len(deltas), missing=len(rows)-len(deltas),
                              control_support=sum(row[1].n for row in rows),
                              support=sum(row[2].n for row in rows),
                              paired_control_support=sum(r[1].n for r in rows if r[3] is not None),
                              paired_support=sum(r[2].n for r in rows if r[3] is not None),
                              control_truth_support=sum(r[1].truth_n for r in rows)
                              if rows[0][1].truth_n is not None else None,
                              truth_support=sum(r[2].truth_n for r in rows)
                              if rows[0][2].truth_n is not None else None,
                              increases=sum(x > 0 for x in deltas), decreases=sum(x < 0 for x in deltas),
                              ties=deltas.count(0), mean_delta=mean(deltas), truth_pairs=len(target),
                              mean_truth_delta=mean(target), comparable=len(paired),
                              mean_delta_minus_truth_delta=mean(paired)))
