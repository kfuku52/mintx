use super::super::Spectrum;
use serde_json::{json, Value};

fn sample(rows: &[(usize, usize, usize)]) -> Spectrum {
    let mut s = Spectrum::default();
    for &(sites, depth, minor) in rows {
        for _ in 0..sites {
            s.biallelic(depth, minor, 3.max(depth.div_ceil(20)), true);
        }
    }
    s
}

fn check_null(report: &Value, reason: &str) {
    assert_eq!(report["two_parent_ratio"], Value::Null);
    assert_eq!(report["abstention"], reason);
}

#[test]
fn both_floors_use_replicated_contexts_and_preserve_the_original_floor() {
    for rows in [
        &[][..],
        &[(100, 18, 9)],
        &[(23, 120, 60)],
        &[(11, 120, 60), (20, 18, 9)],
    ] {
        let mut s = sample(rows);
        for _ in 0..100 {
            s.biallelic(120, 60, 6, false);
        }
        let (old, report) = s.reports();
        assert_eq!(old["fits"], json!([]));
        check_null(&report, "too_few_replicated_contexts");
        assert_eq!(report["fits"], json!([]));
        assert!(report["minor_fraction_support"].is_null());
        assert!(report["compatible_fractions"].is_null());
    }
    let (old, report) = sample(&[(12, 600, 300), (12, 18, 9)]).reports();
    assert_eq!(old["fits"], json!([]));
    assert_eq!(old["dosage_abstention"], "too_few_deep_biallelic_contexts");
    assert_eq!(report["replicated_by_depth"], json!([12, 12]));
    assert_eq!(report["two_parent_ratio"], "1:1");
}

#[test]
fn binomial_contrast_profiles_one_background_weight_over_the_whole_sample() {
    // At n=20, p=1/(1+r), the unfolded masses are proportional to
    // choose(20,k) * r^(20-k). Observe 18 ties and six counts at k=3.
    let likelihood = |r: f64| {
        let mass = |k: i32| {
            let choose = (1..=k).fold(1., |c, i| c * (21 - i) as f64 / i as f64);
            choose * r.powi(20 - k)
        };
        let total: f64 = (3..=17).map(mass).sum();
        let score = |w: f64| {
            let tie = (1. - w) * mass(10) / total + w / 15.;
            let tail = (1. - w) * (mass(3) + mass(17)) / total + 2. * w / 15.;
            18. * tie.ln() + 6. * tail.ln()
        };
        score(0.02).max(score(0.25))
    };
    let a = sample(&[(18, 20, 10), (6, 20, 3)]).reports();
    let b = sample(&[(6, 20, 3), (18, 20, 10)]).reports();
    assert_eq!(a, b);
    let contrast = a.1["fits"][0]["equal_minus_two_to_one"].as_f64().unwrap();
    assert!((contrast - (likelihood(1.) - likelihood(2.))).abs() < 1e-12);
}

#[test]
fn a_dispersed_minority_does_not_require_a_pure_spectrum() {
    for (minor, ratio, name) in [(60, "1:1", "1/2"), (40, "2:1", "1/3")] {
        let (old, r) = sample(&[(72, 120, minor), (12, 120, 10)]).reports();
        assert!(old["dosage_pattern"].is_null(), "{old}");
        assert_eq!(r["two_parent_ratio"], ratio, "{r}");
        assert!(r["abstention"].is_null());
        assert_eq!(r["compatible_fractions"], json!([name]));
        for f in r["fits"].as_array().unwrap() {
            let delta = f["equal_minus_two_to_one"].as_f64().unwrap();
            assert!(if minor == 60 {
                delta >= 3.
            } else {
                delta <= -3.
            });
        }
    }
}

#[test]
fn single_skew_or_other_denominators_are_not_two_parent_choices() {
    // Direct sums of binomial and beta-binomial masses for k=6..114.
    // The grid need not include the observed minor count divided by depth.
    for (minor, names, band) in [
        (30, json!(["1/4"]), [0.24, 0.27]),
        (20, json!(["1/6"]), [0.16, 0.18]),
        (10, json!([]), [0.06, 0.08]),
        (12, json!([]), [0.09, 0.10]),
    ] {
        let r = sample(&[(96, 120, minor)]).reports().1;
        check_null(&r, "off_ratio_or_skew");
        assert_eq!(r["compatible_fractions"], names);
        assert_eq!(r["minor_fraction_support"], json!(band));
    }
}

#[test]
fn extra_paths_veto_even_a_stable_frequency() {
    for (multi, linked) in [(1, 0), (0, 1)] {
        let mut s = sample(&[(96, 120, 40)]);
        s.multi = multi;
        s.excess_haplotypes = linked;
        let (old, r) = s.reports();
        assert_eq!(old["dosage_pattern"], "1/3");
        assert_eq!(r["compatible_fractions"], json!(["1/3"]));
        check_null(&r, "extra_alleles_or_haplotypes");
    }
}

#[test]
fn equal_and_third_blend_and_discordant_depths_do_not_name_a_ratio() {
    let r = sample(&[(60, 120, 60), (60, 120, 40)]).reports().1;
    assert!(r["two_parent_ratio"].is_null());
    assert!(r["minor_fraction_support"].is_null());
    assert!(
        r["fits"][0]["mode_minus_mixed_or_uniform"]
            .as_f64()
            .unwrap()
            < 0.
    );

    // Strong deep evidence cannot override contrary shallow votes.
    let r = sample(&[(120, 120, 60), (20, 18, 5)]).reports().1;
    check_null(&r, "weak_or_conflicting_depth_evidence");
    assert!(r["fits"][0]["equal_minus_two_to_one"].as_f64().unwrap() > 3.);
    assert_eq!(r["compatible_fractions"], json!([]));
}

#[test]
fn dispersion_rivals_and_existing_excess_prevent_a_forced_choice() {
    let r = sample(&[(7, 240, 120), (36, 30, 10)]).reports().1;
    let scores = &r["fits"];
    assert!(scores[0]["equal_minus_two_to_one"].as_f64().unwrap() < -3.);
    assert!(scores[1]["equal_minus_two_to_one"].as_f64().unwrap() > 3.);
    assert!(r["two_parent_ratio"].is_null());
    assert!(r["abstention"].is_string());

    // Both contrasts favor 2:1, but a quarter remains competitive.
    let r = sample(&[(24, 20, 6)]).reports().1;
    check_null(&r, "competing_ratios");
    for f in r["fits"].as_array().unwrap() {
        assert!(f["equal_minus_two_to_one"].as_f64().unwrap() < -3.);
    }

    let (old, r) = sample(&[(72, 120, 60), (8, 120, 8), (8, 120, 17), (8, 120, 34)]).reports();
    assert_eq!(old["heterogeneous_excess"], true);
    check_null(&r, "conflicting_spectrum");
}

#[test]
fn very_deep_sparse_tails_have_finite_log_contrasts() {
    let r = sample(&[(1, 100_000, 5_000), (23, 20, 3)]).reports().1;
    assert!(r["two_parent_ratio"].is_null());
    assert_eq!(r["fits"].as_array().unwrap().len(), 2);
    for f in r["fits"].as_array().unwrap() {
        for key in [
            "equal_minus_two_to_one",
            "mode_minus_mixed_or_uniform",
            "mode_minus_high_background",
        ] {
            assert!(f[key].as_f64().unwrap().is_finite());
        }
    }
}
