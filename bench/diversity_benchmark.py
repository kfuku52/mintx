"""Known-truth, paired validation of the MinTx short-read profile and alternative FASTA."""

import argparse
from dataclasses import asdict
import json
import os
from pathlib import Path
import platform
import sys
from tempfile import TemporaryDirectory
import time

if __package__:
    from .diversity_contrasts import Contrasts, observations
    from .diversity_io import Tables, digest, fresh, require
    from .diversity_panel import FULL, SMALL, population
    from .diversity_profile import HET, REFERENCES
    from .diversity_reads import generate, write_reads
    from .diversity_reports import Sources, assemblies, profile, spectrum_summary
    from .diversity_runtime import check_extra, executable, replay
    from .diversity_truth import truth
else:
    from diversity_contrasts import Contrasts, observations
    from diversity_io import Tables, digest, fresh, require
    from diversity_panel import FULL, SMALL, population
    from diversity_profile import HET, REFERENCES
    from diversity_reads import generate, write_reads
    from diversity_reports import Sources, assemblies, profile, spectrum_summary
    from diversity_runtime import check_extra, executable, replay
    from diversity_truth import truth


def seeds(value):
    fields = value.split(",")
    if not all(x.isdecimal() for x in fields):
        raise argparse.ArgumentTypeError("expected comma-separated nonnegative integers")
    values = [int(x) for x in fields]
    if len(set(values)) != len(values):
        raise argparse.ArgumentTypeError("duplicate seeds")
    return values


def parse(args=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--mintx", type=Path, required=True, help="local release binary")
    parser.add_argument("--baseline", type=Path, help="optional plain assemble binary")
    parser.add_argument("--candidate-arg", action="append", default=[], metavar="FLAG",
                        help="one candidate assembly token, e.g. --candidate-arg=--correction=off")
    parser.add_argument("--output", type=Path, required=True, help="must not already exist")
    parser.add_argument("--smoke", action="store_true", help="eight matched, ten-locus libraries per seed")
    parser.add_argument("--seeds", type=seeds, default="31,79")
    options = parser.parse_args(args)
    check_extra(options.candidate_arg)
    options.mintx = executable(options.mintx)
    if options.baseline:
        options.baseline = executable(options.baseline)
    return options


def negative(known, hashes, products):
    main = products["combined"]
    return dict(hashes=hashes, pi=known["expressed_pi"], heterozygosity=known["heterozygosity"],
                blind=main.report, stats=main.phase, primary=main.run["primary_sha256"],
                alternate=main.run["alternate_sha256"],
                declared=products["declared"].report["metrics"][HET],
                baseline=products["baseline"].run["primary_sha256"] if "baseline" in products else None)


def check_negative(one, pool):
    for key in ("hashes", "pi", "blind", "stats", "primary", "alternate", "baseline"):
        require(one[key] == pool[key], f"indistinguishable libraries differ in {key}")
    require(one["heterozygosity"] > pool["heterozygosity"] == 0 and one["pi"] > 0,
            "negative control populations not distinct")
    require(one["declared"]["value"] is not None and pool["declared"]["value"] is None
            and pool["declared"]["missing_reason"] == "pooled_individuals",
            "metadata applicability failed")


def run_sample(out, sources, options, case, seed):
    key = dict(seed=seed, case=case.name)
    loci = population(case, seed, options.smoke)
    fragments = generate(case, seed, loci)
    known, sites, strata, copies = truth(case, loci, fragments)
    with TemporaryDirectory(prefix="mintx-") as temp:
        root = Path(temp)
        hashes = write_reads(root, fragments)
        products = replay(root, options, case, known, hashes)
    sources.record(key, case, loci, known, sites, copies, hashes)
    for product in products.values():
        out.add("runs.tsv", key | product.run)
    main = products["combined"]
    out.add("phase.tsv", key | main.phase)
    spectrum = profile(out, key, main, known, strata, "blind")
    if case.declare:
        profile(out, key, products["declared"], known, strata, "declared")
    result = assemblies(out, key, loci, case.read_length, products)
    points = observations(products, known, result)
    twin = negative(known, hashes, products) if case.name in ("diploid", "twin_pool") else None
    return points, spectrum, twin, result["primary"]["adjacent_pairs"]


def provenance(options):
    binaries = [options.mintx] + ([options.baseline] if options.baseline else [])
    return dict(python=sys.version, interpreter=sys.executable, system=platform.system(),
                release=platform.release(), machine=platform.machine(), cpus=os.cpu_count(), threads=1,
                argv=sys.argv, binaries={str(path): digest(path) for path in binaries},
                scripts={p.name: digest(p) for p in sorted(Path(__file__).parent.glob("diversity*.py"))})


def run(options):
    start = time.perf_counter()
    cases = SMALL if options.smoke else FULL
    root = fresh(options.output)
    manifest = provenance(options)
    spectra = []
    pairs = 0
    with Tables(root) as out:
        sources = Sources(out)
        contrasts = Contrasts(out, cases, options.seeds)
        for seed in options.seeds:
            samples, twins = {}, {}
            for case in cases:
                try:
                    points, row, twin, comparable = run_sample(out, sources, options, case, seed)
                except Exception as exc:
                    raise RuntimeError(f"failed seed {seed}, case {case.name}: {exc}") from exc
                require(case.name not in samples, "repeated sample")
                samples[case.name] = points
                spectra.append(row)
                pairs += comparable
                if twin:
                    twins[case.name] = twin
            check_negative(twins["diploid"], twins["twin_pool"])
            contrasts.record_seed(seed, samples)
        spectrum_summary(out, spectra)
        contrasts.finish()
        samples = len(cases)*len(options.seeds)
        declared = sum(c.declare for c in cases)*len(options.seeds)
        require(len(spectra) == samples and pairs > 0 and
                any(s["multiple_template_windows"] >= 24 for s in spectra),
                "insufficient evidence for a paired assembly and spectrum evaluation")
        expected = {"truth.tsv": samples, "spectrum.tsv": samples, "phase.tsv": samples,
                    "fits.tsv": samples * 4, "depth.tsv": samples * 4,
                    "metrics.tsv": len(REFERENCES)*(samples+declared), "efficacy.tsv": samples,
                    "assemblies.tsv": samples*(2+int(bool(options.baseline))),
                    "runs.tsv": samples*(1+int(bool(options.baseline)))+declared+4*len(options.seeds)}
        for table, rows in expected.items():
            require(out.counts[table] == rows, f"{table} incomplete")
    require(manifest["binaries"] == provenance(options)["binaries"], "binary changed during run")
    manifest.update(smoke=options.smoke, seeds=options.seeds, cases=[asdict(c) for c in cases],
                    candidate_args=options.candidate_arg, samples=samples, metadata_replays=declared,
                    negative_controls=len(options.seeds), primary_adjacent_pairs=pairs,
                    rows=out.counts, unique_sequences=len(sources.seen),
                    results={p.name: digest(p) for p in sorted(root.iterdir())},
                    elapsed_s=time.perf_counter()-start)
    # Completion marker is written only after all paired comparisons and checks succeed.
    with (root / "manifest.json").open("x") as stream:
        json.dump(manifest, stream, indent=2, allow_nan=False)
    print(f"{samples} libraries, {out.counts['runs.tsv']} invocations, "
          f"{pairs} primary adjacent comparisons, {manifest['elapsed_s']:.2f} s")


if __name__ == "__main__":
    run(parse())
