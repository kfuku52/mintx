"""Assess conditional RNA dosage on matched, compressed, nonfunctional random reads."""

import argparse
from collections import Counter, defaultdict
from dataclasses import replace
import gzip
import json
from pathlib import Path
import shutil
from statistics import mean, median
from tempfile import TemporaryDirectory

if __package__:
    from . import diversity_panel as panel, diversity_profile as profile, diversity_reads as reads
    from . import diversity_runtime as runtime, diversity_truth as truth
    from .diversity_benchmark import seeds
    from .diversity_io import Tables, digest, fresh, read_fasta, require
else:
    import diversity_panel as panel, diversity_profile as profile, diversity_reads as reads
    import diversity_runtime as runtime, diversity_truth as truth
    from diversity_benchmark import seeds
    from diversity_io import Tables, digest, fresh, read_fasta, require


CASES = {c.name: c for c in panel.FULL}
RATIOS = {"1/2": "1:1", "1/3": "2:1"}
TARGETS = {"fixed", "sparse", "prefix", "background", "prefix_background"}
ALIASES = {"twin_pool": "diploid", "ase_third": "diploid_aab"}
CONTROLS = {
    "same_reads": ("twin_pool",),
    "invariant": ("homo",),
    "extra_paths": ("triploid", "auto4", "allo4", "hexaploid", "multiallelic", "mixed_sixths"),
    "pool": ("pool2", "pool4", "pool8", "pool16", "uneven_pool", "donor_de"),
    "strong_skew": ("imbalance",),
    "variable_ase": ("spread", "overdispersion"),
    "related": ("paralog", "allelic_paralog", "isoform", "allelic_isoform"),
}


def large(case, seed):
    """Keep the usual geometry and SNP process at the profile fragment cap."""
    for i, n in enumerate(panel.allocation(case, seed, 520, 100000)):
        copies = panel.chromosomes(case, seed, i, panel.template(seed, i))
        yield panel.Locus(i, i, copies, panel.rna_weights(case, seed, i), n)


def parental(case, loci, seed, tripled, period=0):
    """One whole A and B or A, A and B per locus. Change only transcript weights."""
    sources = []
    for x in loci:
        a, b = x.copies
        p = 1/3 if tripled else 1/2
        if period and x.index % period == 0:
            p = panel.stream(seed, x.index, "expression").uniform(0.055, 0.49)
        if tripled:
            x = replace(x, copies=(a, a, b), weights=((1-p)/2, (1-p)/2, p))
        else:
            x = replace(x, weights=(1-p, p))
        sources.append(x)
    if tripled:
        case = replace(case, name=case.name + "_aab", ploidy=3)
    return case, sources


def design(seed):
    for name in ("diploid", "noisy", "low", "dynamic", "copies"):
        case = CASES[name]
        loci = panel.population(case, seed, False)
        for tripled in (False, True):
            yield "fixed", *parental(case, loci, seed, tripled)
    for group, names in CONTROLS.items():
        for name in names:
            case = CASES[name]
            yield group, case, panel.population(case, seed, False)
    normal = panel.population(CASES["diploid"], seed, False)
    sparse = [replace(x, fragments=round(0.8*x.fragments)) for x in
              panel.population(panel.Case("sparse", variation=0.003), seed, False)]
    prefix = list(large(panel.Case("prefix", variation=0.0025), seed))
    for group, loci, period in [
        ("sparse", sparse, 0), ("prefix", prefix, 0), ("background", normal, 8),
        ("background", normal, 4), ("prefix_background", prefix, 5),
    ]:
        case = panel.Case(group + (str(period) if period else ""))
        for tripled in (False, True):
            yield group, *parental(case, loci, seed, tripled, period)
    for group, label, p in [
        ("same_reads", "ase_third", 1/3), ("other_ratio", "quarter", 1/4),
        ("other_ratio", "sixth", 1/6), ("near_skew", "minor28", 0.28),
        ("near_skew", "minor40", 0.40), ("near_skew", "minor45", 0.45),
        ("strong_skew", "minor12", 0.12), ("blend", "half_third", None),
    ]:
        for suffix, loci in [("", normal), ("_sparse", sparse)]:
            if label == "ase_third" and suffix:
                continue
            sources = []
            for x in loci:
                b = p if p is not None else (1/3 if x.index % 2 else 1/2)
                sources.append(replace(x, weights=(1-b, b)))
            yield group, panel.Case(label + suffix), sources
    for name in ("pool8", "uneven_pool", "spread"):
        case = replace(CASES[name], name=name + "_prefix", variation=0.0025)
        yield "prefix_null", case, list(large(case, seed))


def reference(group, case, loci):
    """Source probabilities and applicability before sequencing or context selection."""
    mafs = []
    heterozygous = multi = linked = extra = 0
    for x in loci:
        require(len(x.copies) == case.ploidy*case.donors, "wrong number of source copies")
        windows = truth.local_counts(x)
        linked += len(windows)
        extra += sum(k > 2 for k in windows)
        for pos in x.sites:
            h, freqs, _ = truth.population_site(x, pos, case)
            heterozygous += h
            if len(freqs) == 2:
                mafs.append(round(min(freqs.values()), 12))
            else:
                multi += 1
    shape, broad = truth.shape(mafs)
    main, count = Counter(mafs).most_common(1)[0] if mafs else (None, 0)
    expected = None
    if group in TARGETS:
        require(count*2 > len(mafs) and not multi and not extra
                and all(len(x.haplotypes) <= 2 for x in loci), "invalid two-parent trial")
        if "background" not in group:
            require(count == len(mafs), "nonconstant parental fraction")
        expected = {round(1/3, 12): "2:1", 0.5: "1:1"}[main]
        require(case.ploidy == (2 if expected == "1:1" else 3), "incorrect parental dosage")
    return dict(expected=expected, shape=shape, broad=broad, biallelic=len(mafs),
                heterozygous_donor_sites=heterozygous, multiallelic=multi, linked=linked,
                extra=extra, modal_sites=count, modal_maf=main if count*2 > len(mafs) else None)


def observe(binary, case, fragments):
    with TemporaryDirectory(prefix="mintx-dosage-") as tmp:
        root = Path(tmp)
        hashes = reads.write_reads(root, fragments)
        known = runtime.prefix(root, len(fragments))
        for mate in reads.MATES:
            with (root/mate).open("rb") as src, gzip.GzipFile(
                    root/(mate + ".gz"), "xb", compresslevel=1, mtime=0) as dst:
                shutil.copyfileobj(src, dst)
        command = [str(binary), "assemble", "-1", "r1.fq.gz", "-2", "r2.fq.gz", "-t", "1",
                   "-o", "main.fa", "--no-default-outputs", "--profile-out", "raw.json"]
        log, _ = runtime.measure(command, root)
        require("mintx phase: " not in log, "unexpected phase pass")
        doc = profile.load(root/"raw.json")
        profile.validate_prefix(doc, known, read_fasta(root/"main.fa"), profile.supplied(case, False))
        identity = (hashes, digest(root/"main.fa"), digest(root/"raw.json"))
        return doc, identity, [s for s in log.splitlines() if "warning" in s.lower()]


def observation(doc):
    evidence = doc["evidence"]
    old = evidence["spectrum_fit"]
    new = evidence.get("conditional_dosage")
    row = dict(deep=old["multiple_template_windows"], all_sites=old["all_depth_multiple_template_windows"],
               dosage=old["dosage_pattern"], excess=old["heterogeneous_excess"],
               tail_n=old["depth_ge_50"], low=old["low_maf_depth_ge_50"],
               extra_windows=old["multiple_template_excess_haplotype_windows"],
               extra_sites=old["multiple_template_multiallelic"])
    for scope, key in (("deep", "fits"), ("all", "all_depth_fits")):
        for i, noise in enumerate(("binomial", "beta")):
            fit = old[key][i] if old[key] else None
            scores = fit["dosage_mean_log_likelihood"] if fit else None
            suffix = "_" + scope + "_" + noise
            row["winner" + suffix] = max(scores, key=scores.get) if scores else None
            row["free" + suffix] = fit["single_mode_maf"] if fit else None
            if scope == "all":
                # Deliberately unguarded baselines. Count every off-design choice.
                row["forced" + suffix] = max(RATIOS, key=scores.get) if scores else None
                singles = [k for k, ps in truth.MODES.items() if len(ps) == 1]
                row["nearest" + suffix] = min(singles, key=lambda k: abs(
                    truth.MODES[k][0]-fit["single_mode_maf"])) if fit else None
    return row | dict(conditional=new["two_parent_ratio"] if new else None,
                      reason=new["abstention"] if new else "legacy",
                      band=new["minor_fraction_support"] if new else None,
                      compatible=new["compatible_fractions"] if new else None,
                      fits=new["fits"] if new else None)


def summarize(rows):
    target = rows[0]["expected"]

    def old(r):
        return RATIOS.get(r["dosage"])

    result = dict(libraries=len(rows), median_deep=median(r["deep"] for r in rows),
                  median_all=median(r["all_sites"] for r in rows),
                  below_24_deep=sum(r["deep"] < 24 for r in rows),
                  reasons=dict(Counter(r["reason"] for r in rows if r["reason"])),
                  truth_extra=sum(r["extra"] > 0 for r in rows),
                  observed_extra=sum(r["extra_windows"] > 0 for r in rows),
                  excess=sum(r["excess"] is True for r in rows),
                  excess_null=sum(r["excess"] is None for r in rows),
                  tail_supported=sum(r["tail_n"] > 0 for r in rows),
                  tail=sum(r["low"] >= 3 and 10*r["low"] >= r["tail_n"] for r in rows))
    baseline = (k for k in rows[0] if k.startswith(("winner_", "forced_", "nearest_")))
    for name in ("conditional", "dosage", *baseline):
        calls = [r[name] if name == "conditional" else RATIOS.get(r[name]) for r in rows]
        n = sum(c is not None for c in calls)
        correct = calls.count(target) if target else None
        result[name] = dict(calls=n, abstain=len(rows)-n, correct=correct,
                            wrong=n-correct if target else None, off_design=n if not target else None)
    if target:
        result["gained"] = sum(old(r) != target == r["conditional"] for r in rows)
        result["lost"] = sum(old(r) == target != r["conditional"] for r in rows)
    else:
        result["gained"] = result["lost"] = None
    for key in (k for k in rows[0] if k.startswith("free_")):
        errors = [abs(r[key]-r["modal_maf"]) for r in rows
                  if r[key] is not None and r["modal_maf"] is not None]
        result[key] = dict(n=len(errors), mae=mean(errors) if errors else None)
    bands = [r for r in rows if r["band"] is not None and r["modal_maf"] is not None]
    result["modal_n"] = sum(r["modal_maf"] is not None for r in rows)
    result["band_n"] = len(bands)
    result["band_hits"] = sum(r["band"][0]-1e-12 <= r["modal_maf"] <= r["band"][1]+1e-12
                              for r in bands)
    result["mean_width"] = mean(r["band"][1]-r["band"][0] for r in bands) if bands else None
    for name in ("1/4", "1/6"):
        single = [r for r in rows if r["shape"] == name]
        result[name] = dict(n=len(single), dosage=sum(r["dosage"] == name for r in single),
                            supported=sum(name in (r["compatible"] or []) for r in single))
    return result


def run(binary, seed_list, output):
    groups = defaultdict(list)
    available = set()
    expected_names = None
    binary_hash = digest(binary)
    with Tables(output) as out:
        for seed in seed_list:
            originals = {}
            names = set()
            for group, case, loci in design(seed):
                require(case.name not in names, "repeated trial")
                names.add(case.name)
                ref = reference(group, case, loci)
                fragments = reads.generate(case, seed, loci)
                doc, identity, warnings = observe(binary, case, fragments)
                available.add("conditional_dosage" in doc["evidence"])
                require(len(available) == 1, "inconsistent conditional dosage availability")
                if case.name in ALIASES.values():
                    originals[case.name] = identity
                if case.name in ALIASES:
                    require(identity == originals[ALIASES[case.name]], "identical observations differ")
                row = dict(seed=seed, case=case.name, group=group, fragments=len(fragments),
                           hashes=identity, warnings=warnings) | ref | observation(doc)
                groups[group, ref["expected"]].append(row)
                out.add("libraries.tsv", row)
            require(ALIASES.keys() <= names, "missing paired control")
            if expected_names is None:
                expected_names = names
            require(names == expected_names, "inconsistent trial panel")
            print(f"seed {seed} checked {len(names)} libraries", flush=True)
        for (group, target), rows in groups.items():
            out.add("summary.tsv", dict(group=group, expected=target) | summarize(rows))
    require(digest(binary) == binary_hash, "executable changed during assessment")
    with (output/"manifest.json").open("x") as manifest:
        json.dump(dict(seeds=seed_list, binary_sha256=binary_hash, rows=out.counts,
                       conditional=available.pop()), manifest, indent=2)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--mintx", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--seeds", type=seeds, required=True)
    args = parser.parse_args()
    run(runtime.executable(args.mintx), args.seeds, fresh(args.output))


if __name__ == "__main__":
    main()
