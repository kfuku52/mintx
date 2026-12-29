use super::*;
use crate::profile::{GeneticCode, MemoryLimit, OrfStarts, ProfileArgs, Run, Study};
use mintx_kmer::decode_kmer;
use std::io::Write;

#[test]
fn folding_conditions_on_both_retained_counts_and_counts_a_tie_once() {
    let mut pmf = Vec::new();
    // At p=.25 the unfolded weights are choose(10,k) * 3^(10-k).
    // The report observes only k=3..7. Check the entire conditional mass.
    conditional(10, 3, 0.25, 0., &mut pmf);
    let expected = [120. * (2187. + 27.), 210. * (729. + 81.), 252. * 243.];
    let sum: f64 = expected.iter().sum();
    for (i, e) in expected.into_iter().enumerate() {
        assert!((pmf[i + 3] - e / sum).abs() < 1e-12);
    }
    // Beta(2,2) mixing gives weights proportional to (k+1)(n-k+1).
    conditional(11, 3, 0.5, 0.2, &mut pmf);
    for (k, w) in [(3, 36.), (4, 40.), (5, 42.)] {
        assert!((pmf[k] - w / 118.).abs() < 1e-12);
    }
    for rho in [0., 0.015] {
        conditional(100_000, 5300, 0.05, rho, &mut pmf);
        let total: f64 = pmf[5300..=50_000].iter().sum();
        assert!((total - 1.).abs() < 1e-10);
    }
}

fn spectrum(fractions: &[f64], windows: usize) -> Spectrum {
    let mut spectrum = Spectrum::default();
    for i in 0..windows {
        let n: usize = [60, 120, 180][(i / fractions.len()) % 3];
        let minor = (fractions[i % fractions.len()] * n as f64).round() as usize;
        spectrum.biallelic(n, minor, 3.max(n.div_ceil(20)), true);
    }
    spectrum
}

#[test]
fn no_variation_low_depth_few_windows_or_only_copies_do_not_name_a_shape() {
    let mut shallow = Spectrum::default();
    let mut repeated = Spectrum::default();
    for _ in 0..100 {
        shallow.biallelic(10, 4, 3, true);
        repeated.biallelic(60, 30, 3, false);
    }
    for s in [
        Spectrum::default(),
        shallow,
        repeated,
        spectrum(&[0.5], MIN_WINDOWS - 1),
    ] {
        let report = s.report();
        assert!(report["dosage_pattern"].is_null());
        assert!(report["heterogeneous_excess"].is_null());
        assert!(report["dosage_abstention"].is_string());
        assert_eq!(report["fits"], json!([]));
    }
}

#[test]
fn dosage_grids_and_skew_have_distinct_likelihood_evidence() {
    for (modes, label) in [
        (&[0.5][..], "1/2"),
        (&[1. / 3.], "1/3"),
        (&[0.25], "1/4"),
        (&[1. / 6.], "1/6"),
        (&[0.25, 0.5], "quarters"),
        (&[1. / 6., 1. / 3., 0.5], "sixths"),
    ] {
        let report = spectrum(modes, 72).report();
        assert_eq!(report["dosage_pattern"], label, "{report}");
        if label == "sixths" {
            // With 72 windows the dispersed fit is short of three nats.
            assert!(report["heterogeneous_excess"].is_null(), "{report}");
            assert_eq!(
                report["heterogeneity_abstention"],
                "ambiguous_or_inconsistent_fit"
            );
        } else {
            assert_eq!(report["heterogeneous_excess"], false, "{report}");
        }
        let larger = spectrum(modes, 144).report();
        assert_eq!(larger["dosage_pattern"], label, "{larger}");
        assert_eq!(larger["heterogeneous_excess"], false, "{larger}");
        assert_eq!(report["fits"].as_array().unwrap().len(), 2);
    }
    let skew = spectrum(&[0.09], 60).report();
    assert!(skew["dosage_pattern"].is_null(), "{skew}");
    assert!(skew["heterogeneous_excess"].is_null(), "{skew}");
    assert!(skew["fits"][0]["single_mode_maf"].as_f64().unwrap() < 0.12);
}

#[test]
fn a_broad_spectrum_needs_independent_corroboration() {
    let frequencies: Vec<_> = (6..=49).map(|i| i as f64 / 100.).collect();
    let diffuse = spectrum(&frequencies, 132).report();
    assert_eq!(diffuse["heterogeneous_excess"], true, "{diffuse}");
    assert!(diffuse["dosage_pattern"].is_null());
    for fit in diffuse["fits"].as_array().unwrap() {
        assert!(fit["heterogeneous_gain_per_window"].as_f64().unwrap() > 0.);
    }
    // The deep-tail check cannot contribute at depth 48. Vary only
    // the separate multi-allele or long-window co-observation evidence.
    let broad = || {
        let mut s = Spectrum::default();
        for i in 0..132 {
            s.biallelic(48, 3 + i % 22, 3, true);
        }
        s
    };
    let uncorroborated = broad().report();
    assert!(uncorroborated["heterogeneous_excess"].is_null());
    assert_eq!(
        uncorroborated["heterogeneity_abstention"],
        "insufficient_spread_or_corroboration"
    );
    for (multi, phased) in [(4, 0), (0, 4)] {
        let mut linked = broad();
        linked.multi = multi;
        linked.excess_haplotypes = phased;
        let report = linked.report();
        assert_eq!(report["heterogeneous_excess"], true);
        assert_eq!(report["depth_ge_50"], 0);
        assert_eq!(report["multiple_template_multiallelic"], multi);
        assert_eq!(report["multiple_template_excess_haplotype_windows"], phased);
    }
    let mut skew = spectrum(&[0.08], 60);
    skew.multi = 10;
    skew.excess_haplotypes = 10;
    assert!(skew.report()["heterogeneous_excess"].is_null());
}

#[test]
fn variable_depth_binomial_draws_retain_relative_dosage_information() {
    let mut seed = 917u32;
    for (denominator, label) in [(2, "1/2"), (3, "1/3"), (4, "1/4"), (6, "1/6")] {
        let mut s = Spectrum::default();
        for i in 0..288 {
            let n: usize = [12, 25, 50, 70, 127, 180][i % 6];
            let count = (0..n)
                .filter(|_| {
                    seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                    seed <= u32::MAX / denominator
                })
                .count();
            let minor = count.min(n - count);
            let cutoff = 3.max(n.div_ceil(20));
            if minor >= cutoff {
                s.biallelic(n, minor, cutoff, true);
            }
        }
        let report = s.report();
        assert_eq!(report["dosage_pattern"], label, "{report}");
        assert_ne!(report["heterogeneous_excess"], true, "{report}");
    }
}

#[test]
fn the_likelihood_uses_the_original_support_threshold_and_replication() {
    use crate::profile::{windows, Metrics};
    use mintx_io::{reads::Fragment, Record};
    let mut observations = windows::Windows::sites();
    let mut s = Spectrum::default();
    for i in 0..61 {
        // One discarded error. Recomputing the cutoff at retained
        // depth 60 would incorrectly allow a minor count of three.
        let mut seq = b"ACTTGTCGATGCAGCGTAAGGCTAT".to_vec();
        seq[12] = match i {
            0 => b'G',
            1..=4 => b'C',
            _ => b'A',
        };
        observations.observe(
            &Fragment {
                left: Record {
                    seq,
                    ..Default::default()
                },
                right: None,
            },
            true,
        );
    }
    observations.summarize_sites(&mut Metrics::new(), &ProfileArgs::default(), &mut s);
    assert_eq!(s.counts.len(), 1);
    let c = s.counts[0];
    assert_eq!((c.n, c.cutoff, c.minor), (60, 4, 4));
}

#[test]
fn same_observations_from_indistinguishable_sources_have_the_same_fit() {
    let mut reads = tempfile::NamedTempFile::new().unwrap();
    let fasta = tempfile::NamedTempFile::new().unwrap();
    // One isolated context per fragment. Vary the flanks across sites and
    // an unlinked tag across fragments so both alleles have distinct copies.
    let mut seed = 56u64;
    for i in 0..36 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let mut word = decode_kmer(seed as u128 >> 14, 25);
        for j in 0..60 {
            word[12] = if j < 20 { b'A' } else { b'T' };
            writeln!(reads, ">{i}_{j}").unwrap();
            reads.write_all(&word).unwrap();
            reads.write_all(b"N").unwrap();
            reads.write_all(&decode_kmer(j, 5)).unwrap();
            reads.write_all(b"\n").unwrap();
        }
    }
    let measure = |people, ploidy| {
        let args = ProfileArgs {
            profile_individuals: std::num::NonZeroU32::new(people),
            profile_ploidy: std::num::NonZeroU16::new(ploidy),
            ..Default::default()
        };
        let (bytes, _) = args
            .measure(
                [Run {
                    left: reads.path(),
                    right: None,
                    interleaved: false,
                }],
                Study {
                    fasta: fasta.path(),
                    code: GeneticCode::Standard,
                    starts: OrfStarts::Atg,
                    memory: MemoryLimit::default(),
                    assembly_limit: None,
                    paired: Some(false),
                    sample_products: None,
                },
            )
            .unwrap();
        serde_json::from_slice::<Value>(&bytes).unwrap()
    };
    let a = measure(1, 3);
    for b in [measure(3, 2), measure(0, 0)] {
        assert_ne!(a["supplied"], b["supplied"]);
        assert_eq!(a["evidence"], b["evidence"]);
    }
    assert_eq!(a["evidence"]["spectrum_fit"]["dosage_pattern"], "1/3");
    assert!(a["metrics"]["inferred_ploidy"]["value"].is_null());
    assert!(a["metrics"]["inferred_pooling"]["value"].is_null());
}

#[test]
fn shallow_sites_inform_the_comparison_but_cannot_override_disagreement_by_depth() {
    let mut s = Spectrum::default();
    for _ in 0..240 {
        s.biallelic(18, 9, 3, true);
    }
    let shallow = s.report();
    assert_eq!(shallow["all_depth_fits"].as_array().unwrap().len(), 2);
    let scores = &shallow["all_depth_fits"][0]["dosage_mean_log_likelihood"];
    assert!(scores["1/2"].as_f64().unwrap() > scores["1/4"].as_f64().unwrap());
    assert!(shallow["dosage_pattern"].is_null());
    let mut inconsistent = spectrum(&[0.25], 48);
    for _ in 0..240 {
        inconsistent.biallelic(18, 9, 3, true);
    }
    let result = inconsistent.report();
    assert_eq!(result["multiple_template_windows"], 48);
    assert_eq!(result["all_depth_multiple_template_windows"], 288);
    assert!(result["dosage_pattern"].is_null(), "{result}");
    assert!(result["heterogeneous_excess"].is_null());
}
