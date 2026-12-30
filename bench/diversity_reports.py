"""Compact, auditable library, profile and assembly tables."""

from collections import Counter
import gzip
import hashlib

if __package__:
    from .diversity_io import require
    from .diversity_profile import REFERENCES
    from .diversity_score import Scorer, trajectory
    from .diversity_truth import BANDS, MODES
else:
    from diversity_io import require
    from diversity_profile import REFERENCES
    from diversity_score import Scorer, trajectory
    from diversity_truth import BANDS, MODES


def identity(sequence):
    return hashlib.sha256(sequence.encode()).hexdigest()


class Sources:
    """One FASTA sequence per digest across all populations and seeds."""

    def __init__(self, out):
        self.out = out
        self.seen = set()
        file = out.enter_context((out.root / "truth.fa.gz").open("xb"))
        self.fa = out.enter_context(gzip.GzipFile(fileobj=file, mode="wb", mtime=0))

    def record(self, key, case, loci, known, sites, copies, hashes):
        self.out.add("truth.tsv", key | dict(r1_sha256=hashes[0], r2_sha256=hashes[1]) | known)
        for x in loci:
            for copy, seq in enumerate(x.copies):
                digest = identity(seq)
                if digest not in self.seen:
                    self.fa.write(f">{digest}\n{seq}\n".encode())
                    self.seen.add(digest)
                donor, homolog = divmod(copy, case.ploidy)
                row = dict(locus=x.index, gene=x.gene, groups=x.groups, donor=donor, homolog=homolog,
                           haplotype=x.haplotypes.index(seq), sha256=digest, length=x.length,
                           rna_weight=x.weights[copy], locus_fragments=x.fragments,
                           sampled_fragments=copies[x.index, copy])
                self.out.add("copies.tsv.gz", key | row)
        for row in sites:
            self.out.add("sites.tsv.gz", key | row)


def spectrum_row(known, fit):
    shape = known["shape"]
    dosage, extra = fit["dosage_pattern"], fit["heterogeneous_excess"]
    broad = known["heterogeneous_reference"]
    return dict(shape=shape, heterogeneous_reference=broad, truth_biallelic=known["biallelic"],
                truth_variable=known["variable"], donors=known["donors"], ploidy=known["ploidy"],
                dosage_reference=shape if shape in MODES else None,
                dosage_agrees=dosage == shape if dosage is not None and shape in MODES else None,
                heterogeneity_agrees=extra == broad if extra is not None and broad is not None else None,
                **{k: v for k, v in fit.items() if k not in ("fits", "all_depth_fits")})


def profile(out, key, product, known, strata, model):
    doc = product.report
    metrics = doc["metrics"]
    for name, (group, field, denom) in REFERENCES.items():
        metric = metrics[name]
        value, truth = metric["value"], known[field]
        error = None if value is None or truth is None else value - truth
        row = dict(model=model, group=group, metric=name, truth_field=field, truth=truth,
                   truth_unit=denom, truth_denominator=known[denom],
                   truth_missing=None if truth is not None else "no_" + denom,
                   estimate_minus_truth=error)
        out.add("metrics.tsv", key | row | metric)
    if model == "declared":
        return None  # identical evidence verified before writing
    evidence = doc["evidence"]
    sites, phase = evidence["sites"], evidence["phase"]
    out.add("evidence.tsv", key | dict(mintx_version=doc["mintx_version"], reads=evidence["reads"],
            site_windows=sites["windows"], monomorphic=sites["monomorphic"],
            biallelic=sites["biallelic"], multiallelic=sites["multiallelic"],
            example_counts=sites["minor_and_total_fragment_counts_first_64"],
            phase_windows=phase["windows"], informative=phase["informative"],
            supported_haplotypes=phase["supported_haplotypes"], catalog=evidence["catalog"]["counts"]))
    for i, band in enumerate(BANDS):
        pi = metrics["expressed_pi_depth_" + band] if i else None
        row = dict(band=band, profile_n=pi["denominator"] if i else None,
                   profile_pi=pi["value"] if i else None,
                   missing=pi["missing_reason"] if i else "below_profile_minimum",
                   profile_maf_bins=sites["maf_histogram_by_depth"][i-1] if i else None)
        out.add("depth.tsv", key | row | strata[band])
    spectrum = evidence["spectrum_fit"]
    row = spectrum_row(known, spectrum)
    out.add("spectrum.tsv", key | row)
    for scope, denominator in [("fits", "multiple_template_windows"),
                               ("all_depth_fits", "all_depth_multiple_template_windows")]:
        by_rho = {fit["rho"]: fit for fit in spectrum[scope]}
        for rho in (0, 0.015):
            fit = by_rho.get(rho, {})
            columns = dict(scope=scope, support=spectrum[denominator], rho=rho,
                           truth_sites=known["biallelic"], shape=known["shape"],
                           unavailable=None if fit else "below_minimum_windows")
            for field in ("dosage_mean_log_likelihood", "diffuse_mean_log_likelihood",
                          "single_mode_maf", "single_mode_mean_log_likelihood",
                          "heterogeneous_mean_log_likelihood", "heterogeneous_diffuse_weight",
                          "heterogeneous_gain_per_window"):
                columns[field] = fit[field] if fit else None
            out.add("fits.tsv", key | columns)
    return row


def spectrum_summary(out, spectra):
    """Keep zero, false, abstention, and a missing reference distinct."""
    for shape in sorted({r["shape"] for r in spectra}):
        rows = [r for r in spectra if r["shape"] == shape]
        for name, expected, reason in [
            ("dosage_pattern", "dosage_reference", "dosage_abstention"),
            ("heterogeneous_excess", "heterogeneous_reference", "heterogeneity_abstention"),
        ]:
            called = [r for r in rows if r[name] is not None]
            scored = [r for r in called if r[expected] is not None]
            matches = sum(r[name] == r[expected] for r in scored)
            out.add("spectrum_summary.tsv", dict(shape=shape, metric=name,
                    expected=rows[0][expected], samples=len(rows), calls=len(called),
                    abstentions=len(rows)-len(called), comparable=len(scored),
                    agree=matches, disagree=len(scored)-matches,
                    call_counts=Counter(str(r[name]) for r in called),
                    reasons=Counter(r[reason] for r in rows if r[name] is None),
                    truth_sites=sum(r["truth_biallelic"] for r in rows),
                    main_fit_sites=sum(r["multiple_template_windows"] for r in rows),
                    all_depth_sites=sum(r["all_depth_multiple_template_windows"] for r in rows),
                    called_truth_sites=sum(r["truth_biallelic"] for r in called),
                    called_main_fit_sites=sum(r["multiple_template_windows"] for r in called)))


def assemblies(out, key, loci, read_length, products):
    scorer = Scorer(loci, read_length)
    main = products["combined"]
    catalogs = {"primary": main.primary, "alternate": main.alternate}
    if "baseline" in products:
        catalogs["baseline"] = products["baseline"].primary
    fixed = scorer.layout(main.primary)
    scores = {}
    for model, sequences in catalogs.items():
        if model == "primary":
            score = scorer.score(sequences, placements=fixed)
        elif model == "alternate":
            score = scorer.score(sequences, fixed=fixed)
        else:
            score = scorer.score(sequences)
        scores[model] = score
        mode = "baseline" if model == "baseline" else "combined"
        stats = score.totals
        require(stats["outputs"] == len(sequences) and stats["targets"] == len(scorer.ref.targets)
                and stats["exact_one_to_one"] <= stats["near_one_to_one"]
                and stats["adjacent_pairs"] <= stats["possible_adjacent"],
                f"inconsistent assembly counts {model}")
        label = key | dict(model=model)
        costs = products[mode].run
        out.add("assemblies.tsv", label | dict(cost_mode=mode, elapsed_s=costs["elapsed_s"],
                peak_rss_kib=costs["peak_rss_kib"]) | stats)
        for name, row in score.records.items():
            out.add("records.tsv.gz", label | dict(record=name, sha256=identity(sequences[name])) | row)
        require(sum(r["output_bases"] for r in score.records.values()) == sum(map(len, sequences.values())),
                f"unreported bases {model}")
        for target in scorer.ref.targets:
            i, h = target
            matches = {k: assignments.get(target) for k, assignments in score.assignments.items()}
            out.add("recovery.tsv.gz", label | dict(locus=i, haplotype=h) | matches)
    before, after = scores["primary"], scores["alternate"]
    moves = trajectory(before, after)
    require(moves["common_pairs"] + moves["lost_pairs"] == before.totals["adjacent_pairs"]
            and moves["common_pairs"] + moves["gained_pairs"] == after.totals["adjacent_pairs"],
            "unpaired adjacent-site counts")
    for metric in ("exact_one_to_one", "near_one_to_one", "near_f1", "mosaics",
                   "nearest_errors", "nonallelic_errors", "adjacent_pairs", "adjacent_switches"):
        moves["delta_" + metric] = after.totals[metric] - before.totals[metric]
    out.add("efficacy.tsv", key | moves)
    return {name: result.totals for name, result in scores.items()}
