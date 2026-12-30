"""Paired known-truth check of the nearby variation evidence in release profiles."""

import argparse
from collections import defaultdict
from dataclasses import replace
from pathlib import Path
from statistics import fmean
from tempfile import TemporaryDirectory

if __package__:
    from . import diversity_panel as panel, diversity_reads as reads, diversity_runtime as runtime
    from .diversity_benchmark import seeds
    from .diversity_io import Tables, digest, fresh, require
    from .diversity_profile import HET
    from .diversity_truth import truth
else:
    import diversity_panel as panel
    import diversity_reads as reads
    import diversity_runtime as runtime
    from diversity_benchmark import seeds
    from diversity_io import Tables, digest, fresh, require
    from diversity_profile import HET
    from diversity_truth import truth


LAYOUTS = ("separated", "uniform", "clustered", "pairs")
TARGETS = (0.002, 0.005, 0.010, 0.020)
ESTIMATES = {"biallelic_site_fraction": "true_h", "biallelic_plus_nearby": "true_h",
             "expressed_pi": "true_pi", "pi_plus_nearby": "true_pi"}


def designs():
    for layout in LAYOUTS:
        for v in TARGETS:
            yield layout, "ordinary", panel.Case(layout, variation=v, declare=True)
    yield "uniform", "ordinary", panel.Case("uniform", variation=0.04, declare=True)
    cases = {case.name: case for case in panel.FULL}
    for name in ("homo", "paralog", "isoform", "repeat"):
        yield name, "ordinary", replace(cases[name], declare=True)
    for name in ("noisy", "clean", "imbalance"):
        yield "uniform", name, replace(cases[name], declare=True)


def population(layout, case, seed):
    if layout == "separated" or case.variation == 0:
        return panel.population(case, seed, False)
    loci = panel.population(replace(case, variation=0), seed, False)
    preceding = 0
    for i, x in enumerate(loci):
        n = round(case.variation * x.length)
        pairs = {"pairs": n//2, "uniform": 0,
                 "clustered": (preceding+n)//4 - preceding//4}[layout]
        preceding += n
        rng = panel.stream(seed, x.index, "paired-layout-v1")
        region = range(35, x.length-35)
        used = set()
        for _ in range(pairs):
            d = rng.choice([1, 3, 6, 12])
            left = rng.choice([p for p in region if p+d in region
                               and p not in used and p+d not in used])
            used.update((left, left+d))
        used.update(rng.sample([p for p in region if p not in used], n-len(used)))
        ref = x.copies[0]
        alt = list(ref)
        for pos in sorted(used):
            draw = panel.stream(seed, x.index, f"base{pos}")
            alt[pos] = draw.sample(panel.DNA.replace(ref[pos], ""), 2)[0]
        loci[i] = replace(x, copies=(ref, "".join(alt)))
    return loci


def sample(options, layout, case, seed):
    loci = population(layout, case, seed)
    fragments = reads.generate(case, seed, loci)
    known, _, _, _ = truth(case, loci, fragments)
    with TemporaryDirectory() as tmp:
        root = Path(tmp)
        hashes = reads.write_reads(root, fragments)
        products = runtime.replay(root, options, case, known, hashes)
    blind, declared = products["combined"], products["declared"]
    metrics = blind.report["metrics"]
    evidence = blind.report["evidence"]
    require("nearby_variation" in evidence, "build lacks nearby variation evidence")
    biallelic = metrics["biallelic_site_fraction"]["value"]
    require(metrics[HET]["value"] is None and declared.report["metrics"][HET]["value"] == biallelic,
            "unexpected individual proxy")
    row = dict(seed=seed, loci=len(loci), pairs=len(fragments), read_length=case.read_length,
               bases=known["bases"], true_h=known["heterozygosity"], true_pi=known["expressed_pi"],
               callable_sites=evidence["sites"]["windows"]["callable"],
               biallelic_site_fraction=biallelic, expressed_pi=metrics["expressed_pi"]["value"],
               **evidence["nearby_variation"])
    for name, target in ESTIMATES.items():
        row[name+"_bias"] = row[name] - row[target] if row[name] is not None else None
    return row | {k: v for k, v in blind.run.items() if k.endswith("_sha256")} | dict(
        declared_profile_sha256=declared.run["profile_sha256"],
        warnings=blind.run["warnings"] + declared.run["warnings"])


def summarize(rows):
    result = dict(samples=len(rows), true_h=fmean(r["true_h"] for r in rows),
                  true_pi=fmean(r["true_pi"] for r in rows))
    for name in ESTIMATES:
        errors = [r[name+"_bias"] for r in rows if r[name] is not None]
        result[name+"_missing"] = len(rows)-len(errors)
        result[name+"_bias"] = fmean(errors) if errors else None
        result[name+"_mae"] = fmean(map(abs, errors)) if errors else None
    return result


def main(args=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--mintx", type=runtime.executable, required=True)
    parser.add_argument("--seeds", type=seeds, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.set_defaults(candidate_arg=[], baseline=None)
    options = parser.parse_args(args)
    binary = digest(options.mintx)
    groups = defaultdict(list)
    with Tables(fresh(options.output)) as out:
        for seed in options.seeds:
            for layout, setting, case in designs():
                key = dict(layout=layout, setting=setting, variation=case.variation)
                row = key | sample(options, layout, case, seed)
                groups[layout, setting, case.variation].append(row)
                out.add("samples.tsv", row | dict(binary_sha256=binary))
            print(f"seed {seed} checked {len(groups)} libraries", flush=True)
        require(digest(options.mintx) == binary, "executable changed during assessment")
        for (layout, setting, v), rows in groups.items():
            key = dict(layout=layout, setting=setting, variation=v)
            out.add("summary.tsv", key | summarize(rows))


if __name__ == "__main__":
    main()
