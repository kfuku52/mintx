"""Bindings to schema 1 and consistency checks independent of expected efficacy."""

import json
import math

if __package__:
    from .diversity_io import require
    from .diversity_truth import BANDS, MODES
else:
    from diversity_io import require
    from diversity_truth import BANDS, MODES


HET = "expressed_heterozygosity_proxy"
PHRED = "phred_expected_error"
PHRED_Q20 = "phred_expected_error_q20"
# Product metric -> diagnostic group, independent comparison, truth denominator.
# Some comparisons are proxies with different conditioning sets (see documentation).
REFERENCES = {
    HET: ("heterozygosity", "heterozygosity", "donor_bases"),
    "biallelic_site_fraction": ("heterozygosity", "biallelic_fraction", "bases"),
    "snp_density": ("heterozygosity", "snp_density", "bases"),
    "expressed_pi": ("pi", "expressed_pi", "bases"),
    "expressed_pi_before_support_filter": ("pi", "expressed_pi", "bases"),
    "phred_expected_error": ("error", "error_rate", "biological_bases"),
    "mate_error_proxy": ("error", "error_rate", "biological_bases"),
    "mate_center_disagreement": ("error", "disagreement_rate", "overlap_centers"),
    "singleton_disagreement": ("error", "error_rate", "biological_bases"),
    "local_phased_haplotypes": ("linkage", "mean_haplotypes", "windows"),
    "phased_more_than_two_fraction": ("linkage", "more_than_two_fraction", "windows"),
    "callable_fraction": ("coverage", "depth_ge_8_fraction", "bases"),
    "repeat_position_fraction": ("repeat", "repeat_fraction", "word_positions"),
    "paralog_homeolog_shared_fraction": ("sharing", "shared_fraction", "word_positions"),
    "alternative_splicing_gap_fraction": ("splicing", "gap_fraction", "related_pairs"),
    "allelic_imbalance": ("imbalance", "mean_imbalance", "biallelic"),
    "ploidy_multiallelic_fraction": ("dosage", "multiallelic_fraction", "variable"),
    "pooling_low_maf_fraction": ("heterogeneity", "low_maf_fraction", "deep_biallelic"),
    "inferred_ploidy": ("dosage", "ploidy", "libraries"),
    "inferred_pooling": ("heterogeneity", "donors", "libraries"),
    "degradation_3prime_share": ("degradation", "end_share", "end_loci"),
    "adapter_contamination_fraction": ("contamination", "adapter_spike_fraction", "fragments"),
    "duplicate_fragment_fraction": ("duplication", "duplicate_fraction", "fragments"),
    "biallelic_multiple_template_fraction": ("duplication", "replicated_fraction", "biallelic"),
    "strandedness_sense_fraction": ("strand", "sense_fraction", "fragments"),
    "strand_absolute_skew": ("strand", "mean_skew", "loci"),
}
for band in BANDS[1:]:
    REFERENCES["expressed_pi_depth_" + band] = ("pi", "pi_" + band, "centers_" + band)
for key in ("expression_depth_p10", "expression_depth_p90", "expression_dynamic_range"):
    REFERENCES[key] = ("expression", key, "positive_haplotypes")
for suffix in ("p10", "median", "p90"):
    REFERENCES["maf_" + suffix] = ("imbalance", "maf_" + suffix, "biallelic")
    for prefix, denom in [("coverage_", "bases"), ("callable_coverage_", "depth_ge_8")]:
        REFERENCES[prefix + suffix] = ("coverage", prefix + suffix, denom)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), "duplicate JSON field")
    return result


def load(path):
    report = json.loads(path.read_text(), object_pairs_hook=unique)
    json.dumps(report, allow_nan=False)
    return report


def number(n):
    return type(n) in (float, int) and math.isfinite(n)


def check_metric(name, row):
    fields = {"denominator", "numerator", "value", "missing_reason", "unit", "scope",
              "uncertainty", "denominator_unit"}
    require(isinstance(row, dict) and fields <= row.keys(), f"incomplete metric {name}")
    n, count = row["denominator"], row["numerator"]
    value, reason, unit = row["value"], row["missing_reason"], row["unit"]
    require(all(isinstance(row[k], str) and row[k] for k in
                ("unit", "scope", "uncertainty", "denominator_unit")), f"missing units for {name}")
    require(type(n) is int and n >= 0 and (count is None or type(count) is int and 0 <= count <= n),
            f"bad evidence counts for {name}")
    if value is None:
        require(isinstance(reason, str) and reason, f"unexplained null {name}")
        label = "unidentified" if n else "no_evidence"
    else:
        require(n and reason is None and number(value) and value >= 0, f"invalid value {name}")
        if unit in ("fraction", "errors_per_base", "differences_per_site"):
            require(value <= 1, f"invalid fraction {name}")
        if unit == "absolute_deviation_from_half":
            require(value <= 0.5, f"invalid imbalance {name}")
        if count is not None:
            require(math.isclose(value, count/n), f"fraction mismatch {name}")
        label = "limited_support" if n < 30 else "descriptive_only"
    require(label == row["uncertainty"], f"uncertainty mismatch {name}")


def check_metrics(metrics, known):
    for name, row in metrics.items():
        check_metric(name, row)

    def compare(name, support, expectation, empty, maximum):
        row = metrics[name]
        n = known[support]
        require(row["scope"] == "raw_short_read_prefix" and row["unit"] == "errors_per_base"
                and row["numerator"] is None and row["denominator_unit"] == support
                and row["denominator"] == n, f"bad support for {name}")
        if n:
            require(number(row["value"]) and 0 < row["value"] <= maximum
                    and math.isclose(row["value"], known[expectation], rel_tol=1e-12),
                    f"Phred expectation mismatch for {name}")
        else:
            require(row["value"] is None and row["missing_reason"] == empty,
                    f"unexpected missing value for {name}")

    compare(PHRED, "scored_bases", "phred_expectation", "no_usable_base_qualities", 1)
    # Only older schema-1 releases omit this metric. A present null still needs validation.
    if PHRED_Q20 in metrics:
        compare(PHRED_Q20, "retained_scored_bases", "phred_expectation_q20",
                "no_retained_base_qualities", 0.01)


def check_spectrum(spectrum, metrics, histogram):
    n = spectrum["multiple_template_windows"]
    all_n = spectrum["all_depth_multiple_template_windows"]
    depth = spectrum["depth_qualified_biallelic"]
    require(0 <= n <= all_n == metrics["biallelic_multiple_template_fraction"]["numerator"]
            and n <= depth == sum(map(sum, histogram[1:]))
            and sum(spectrum["maf_deciles_folded"]) == n, "inconsistent spectrum support")
    require(0 <= spectrum["low_maf_depth_ge_50"] <= spectrum["depth_ge_50"] <= n,
            "inconsistent deep spectrum")
    for name, size in (("fits", n), ("all_depth_fits", all_n)):
        fits = spectrum[name]
        require([f["rho"] for f in fits] == ([0, 0.015] if size >= 24 else []),
                f"missing or unexpected {name}")
        for f in fits:
            scores = f["dosage_mean_log_likelihood"]
            require(scores.keys() == MODES.keys() and all(map(number, scores.values()))
                    and number(f["heterogeneous_gain_per_window"])
                    and 0 < f["single_mode_maf"] <= 0.5, f"invalid {name}")
    dosage, excess = spectrum["dosage_pattern"], spectrum["heterogeneous_excess"]
    require((dosage is None or dosage in MODES) and (excess is None or type(excess) is bool)
            and not (dosage and excess), "invalid spectrum calls")
    for call, field in ((dosage, "dosage_abstention"), (excess, "heterogeneity_abstention")):
        reason = spectrum[field]
        if call is None:
            require(isinstance(reason, str) and reason, f"missing {field}")
        else:
            require(n >= 24 and reason is None, f"unsupported spectrum call {field}")


def check_conditional(value, spectrum):
    fields = {"replicated_by_depth", "fits", "minor_fraction_support",
              "compatible_fractions", "two_parent_ratio", "abstention"}
    require(isinstance(value, dict) and fields <= value.keys(), "incomplete conditional dosage")
    n = spectrum["all_depth_multiple_template_windows"]
    deep = spectrum["multiple_template_windows"]
    counts = value["replicated_by_depth"]
    require(counts == [n-deep, deep] and all(type(k) is int and k >= 0 for k in counts),
            "conditional dosage support mismatch")
    fits, ratio, reason = value["fits"], value["two_parent_ratio"], value["abstention"]
    enough = n >= 24 and deep >= 12
    require(isinstance(fits, list) and len(fits) == (2 if enough else 0),
            "conditional fit count mismatch")
    for fit, rho in zip(fits, (0, 0.015)):
        require(isinstance(fit, dict) and number(fit.get("rho")) and fit["rho"] == rho
                and all(number(fit.get(k)) for k in ("equal_minus_two_to_one",
                        "mode_minus_mixed_or_uniform", "mode_minus_high_background")),
                "invalid conditional likelihood")
    band, fractions = value["minor_fraction_support"], value["compatible_fractions"]
    if enough and all(f["mode_minus_mixed_or_uniform"] >= 3 and
                      f["mode_minus_high_background"] > 0 for f in fits):
        require(isinstance(band, list) and len(band) == 2 and all(map(number, band))
                and 0.05 <= band[0] <= band[1] <= 0.5, "invalid conditional support band")
        require(isinstance(fractions, list) and fractions == [
            k for k in ("1/2", "1/3", "1/4", "1/6") if k in fractions
            and band[0] <= MODES[k][0] <= band[1]], "invalid compatible fractions")
    else:
        require(band is None and fractions is None, "unsupported conditional frequency")
    require((reason == "too_few_replicated_contexts") == (not enough),
            "inconsistent conditional support reason")
    extra = (spectrum["multiple_template_multiallelic"] > 0 or
             spectrum["multiple_template_excess_haplotype_windows"] > 0)
    require((reason == "extra_alleles_or_haplotypes") == (enough and extra),
            "inconsistent conditional linkage veto")
    if ratio is None:
        require(isinstance(reason, str) and reason, "unexplained conditional abstention")
    else:
        require(ratio in ("1:1", "2:1") and reason is None and enough and
                fractions is not None and not extra, "unsupported parental ratio")
        label, sign = ("1/2", 1) if ratio == "1:1" else ("1/3", -1)
        require(label in fractions and all(sign*f["equal_minus_two_to_one"] >= 3 for f in fits)
                and spectrum["dosage_pattern"] in (None, label)
                and spectrum["heterogeneous_excess"] is not True, "conflicting parental ratio")


def check_nearby(evidence, metrics):
    if "nearby_variation" not in evidence:  # Earlier schema-1 profiles.
        return
    value, phase = evidence["nearby_variation"], evidence["phase"]
    counts = ("window_count", "variable_positions", "central_positions")
    fields = {"pair_difference_sum", "variable_fraction", "pi_contribution",
              "biallelic_plus_nearby", "pi_plus_nearby", *counts}
    require(isinstance(value, dict) and value.keys() == fields
            and all(type(value[k]) is int and value[k] >= 0 for k in counts),
            "invalid nearby fields or counts")
    windows, positions, n = (value[k] for k in counts)
    callable_count = phase["windows"]["callable"]
    extra = metrics["phased_more_than_two_fraction"]["numerator"]
    require(phase["windows"]["interior_bases"] == 31 and n == 7*callable_count
            and type(extra) is int and 0 <= extra <= phase["informative"] <= callable_count
            and windows <= phase["informative"] - extra and windows <= positions <= 7*windows,
            "inconsistent nearby support")
    # At least 5% per word and n >= 8 give 0.095 <= 2ab/(n(n-1)) <= 4/7.
    total = value["pair_difference_sum"]
    require(number(total) and 0.095*positions <= total <= (4/7 + 1e-11)*positions,
            "invalid nearby pair difference sum")

    def match(key, expected):
        x = value[key]
        require(x is None if expected is None else
                number(x) and 0 <= x <= 1 and math.isclose(x, expected, rel_tol=1e-12),
                f"inconsistent nearby {key}")

    for count, rate, original, supplemented in [
        (positions, "variable_fraction", "biallelic_site_fraction", "biallelic_plus_nearby"),
        (total, "pi_contribution", "expressed_pi", "pi_plus_nearby"),
    ]:
        fraction = count/n if n else None
        match(rate, fraction)
        base = metrics[original]["value"]
        match(supplemented, base + fraction if base is not None and n and base + fraction <= 1 else None)


def check_sites(evidence, metrics):
    sites = evidence["sites"]
    n = sites["windows"]["callable"]
    b = sites["biallelic"]
    for portion in ("sites", "phase"):
        windows = evidence[portion]["windows"]
        values = [windows[k] for k in
                  ("repeated", "below_depth", "rejected_after_support_filter", "callable")]
        require(all(type(x) is int and x >= 0 for x in values)
                and sum(values) == windows["contexts"], f"window accounting mismatch {portion}")
    by_depth = sites["callable_by_depth"]
    histogram = sites["maf_histogram_by_depth"]
    require(n == sites["monomorphic"] + b + sites["multiallelic"] == sum(by_depth)
            and sites["depth_lower_bounds"] == [8, 20, 50] and len(by_depth) == 3,
            "callable site count mismatch")
    require(len(histogram) == 3 and sum(map(sum, histogram)) == b and
            all(type(count) is int and count >= 0 for row in histogram for count in row) and
            all(len(row) == 10 and 0 <= sum(row) <= depth for row, depth in zip(histogram, by_depth)),
            "MAF histogram mismatch")
    require(metrics["biallelic_site_fraction"]["numerator"] == b
            and metrics["maf_median"]["denominator"] == b
            and metrics["pooling_low_maf_fraction"]["numerator"] == sum(histogram[2][:4]),
            "biallelic count mismatch")
    for key in ("expressed_pi", "expressed_pi_before_support_filter", HET, "snp_density",
                "biallelic_site_fraction"):
        require(metrics[key]["denominator"] == n, f"bad site support for {key}")
    strata = [metrics["expressed_pi_depth_" + band] for band in BANDS[1:]]
    require([m["denominator"] for m in strata] == by_depth, "depth support mismatch")
    if n:
        pooled = sum(k*(m["value"] or 0) for k, m in zip(by_depth, strata))/n
        require(math.isclose(pooled, metrics["expressed_pi"]["value"], abs_tol=1e-12),
                "depth-weighted pi mismatch")
        require(math.isclose(1000*(b + sites["multiallelic"])/n, metrics["snp_density"]["value"]),
                "SNP density mismatch")
    phase = evidence["phase"]
    linked = metrics["local_phased_haplotypes"]
    require(phase["informative"] == linked["denominator"] ==
            metrics["phased_more_than_two_fraction"]["denominator"] and
            math.isclose((linked["value"] or 0)*linked["denominator"], phase["supported_haplotypes"]),
            "local haplotype count mismatch")
    check_spectrum(evidence["spectrum_fit"], metrics, histogram)
    if "conditional_dosage" in evidence:
        check_conditional(evidence["conditional_dosage"], evidence["spectrum_fit"])
    check_nearby(evidence, metrics)


def check_counts(m, evidence):
    catalog = evidence["catalog"]["counts"]
    sites = evidence["sites"]
    windows = sites["windows"]
    n = evidence["reads"]["fragments"]
    for key, events, denominator in [
        ("callable_fraction", windows["callable"], windows["contexts"] - windows["repeated"]),
        ("singleton_disagreement", windows["singleton_disagreements"],
         windows["depth_qualified_observations"]),
        ("repeat_position_fraction", catalog["within_transcript_repeats"], catalog["retained_positions"]),
        ("paralog_homeolog_shared_fraction", catalog["shared_between_transcripts"],
         catalog["retained_positions"]),
        ("alternative_splicing_gap_fraction", catalog["gap_pairs"], catalog["ordered_pairs"]),
        ("strandedness_sense_fraction", catalog["sense_votes"], catalog["strand_votes"]),
        ("ploidy_multiallelic_fraction", sites["multiallelic"], sites["biallelic"]+sites["multiallelic"]),
        ("adapter_contamination_fraction", evidence["reads"]["adapter_fragments"], n),
    ]:
        require(m[key]["numerator"] == events and m[key]["denominator"] == denominator,
                f"count mismatch {key}")
    require(m["duplicate_fragment_fraction"]["denominator"] == n and
            m["phred_expected_error"]["denominator"] == evidence["reads"]["scored_bases"] and
            m["allelic_imbalance"]["denominator"] == sites["biallelic"], "raw support mismatch")
    mate, error = m["mate_center_disagreement"], m["mate_error_proxy"]
    require(mate["denominator"] == error["denominator"] and
            (mate["value"] is None or math.isclose(mate["value"]/2, error["value"])),
            "mate error mismatch")
    dynamic = m["expression_dynamic_range"]
    if dynamic["value"] is not None:
        require(math.isclose(dynamic["value"] * m["expression_depth_p10"]["value"],
                             m["expression_depth_p90"]["value"]), "expression depth mismatch")


def supplied(case, declare):
    protocol = {0.0: "antisense", 1.0: "sense", 0.5: "unstranded"}[case.sense]
    return dict(individuals=case.donors if declare else None,
                ploidy=case.ploidy if declare else None,
                strand=protocol if declare else None, paired=True)


def check_catalog_prefix(cat, primary):
    """Recount complete records in FASTA order, including exact cap hits."""
    n = bases = 0
    for seq in primary.values():
        if n == 4096 or bases + len(seq) > 1000000:
            break
        n += 1
        bases += len(seq)
    capped = n < len(primary) or n == 4096 or bases == 1000000
    require(cat["limit_reached"] is capped and cat["transcripts"] == n
            and cat["bases"] == bases, "catalog prefix mismatch")


def validate_prefix(report, known, primary, metadata, limit=100000):
    require(type(report["schema"]) is int and report["schema"] == 1
            and report["kind"] == "mintx.short_read_profile"
            and report["mintx_version"], "unsupported profile schema")
    require(report["supplied"] == metadata, "unexpected supplied metadata")
    sampling = report["sampling"]
    require(sampling["max_fragments"] == limit and sampling["assembly_limit"] is None
            and sampling["flank_bases"] == 12 and sampling["min_depth"] == 8
            and sampling["min_phred"] == 20,
            "unexpected sampling")
    m, evidence = report["metrics"], report["evidence"]
    require(REFERENCES.keys() <= m.keys(), f"missing metrics {REFERENCES.keys() - m.keys()}")
    check_metrics(m, known)
    reads = evidence["reads"]
    require(reads["runs_opened"] == 1 and reads["fragment_limit_reached"] == (known["fragments"] == limit)
            and not reads["base_limit_reached"] and not reads["oversized_fragments"],
            "unexpected prefix cap")
    for name, target in [("fragments", "fragments"), ("pairs", "fragments"),
                         ("bases", "read_bases"), ("scored_bases", "scored_bases"),
                         ("low_quality_bases", "low_quality_bases"),
                         ("adapter_fragments", "motif_hits")]:
        require(reads[name] == known[target], f"raw read mismatch {name}")
    require(reads["unscored_bases"] == known["read_bases"] - known["scored_bases"],
            "unscored base count mismatch")
    require(m["duplicate_fragment_fraction"]["numerator"] == known["extra_identical_pairs"]
            and m["adapter_contamination_fraction"]["numerator"] == known["motif_hits"],
            "duplicate or motif mismatch")
    check_catalog_prefix(evidence["catalog"]["counts"], primary)
    check_sites(evidence, m)
    check_counts(m, evidence)
    for name in ("inferred_ploidy", "inferred_pooling"):
        require(m[name]["value"] is None, f"unsupported absolute call {name}")
    donors = metadata["individuals"]
    if donors == 1:
        require(m[HET] == m["biallelic_site_fraction"], "individual proxy mismatch")
    else:
        reason = "unknown_number_of_individuals" if donors is None else "pooled_individuals"
        require(m[HET]["missing_reason"] == reason, f"expected {reason}")


def validate(report, known, primary, metadata, limit=100000):
    validate_prefix(report, known, primary, metadata, limit)
    # The original benchmark additionally requires a completely indexed catalog.
    cat = report["evidence"]["catalog"]["counts"]
    require(not cat["limit_reached"] and cat["transcripts"] == len(primary)
            and cat["bases"] == sum(map(len, primary.values())), "catalog count mismatch")


def compare_metadata(blind, declared):
    def independent(report):
        return report | {"supplied": None, "metrics": report["metrics"] | {HET: None}}
    require(independent(blind) == independent(declared), "metadata changed blind diagnostics")
