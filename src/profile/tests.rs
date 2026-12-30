use super::*;
use mintx_io::Record;
use mintx_kmer::reverse_complement_sequence as rc;

#[path = "nearby_tests.rs"]
mod nearby;

// N separators give exactly one unambiguous 25-base window per word.
fn word(center: u8) -> Vec<u8> {
    [b"ACTTGTCGATGC".as_slice(), &[center], b"GCGTAAGGCTAT"].concat()
}

fn pair(seq: Vec<u8>) -> Fragment {
    let record = |seq| Record {
        seq,
        ..Record::default()
    };
    Fragment {
        right: Some(record(rc(&seq))),
        left: record(seq),
    }
}

fn survey() -> Survey {
    Survey {
        prefix: Prefix::default(),
        scores: [0; 94],
        sequences: HashSet::new(),
        sites: windows::Windows::sites(),
        phase: windows::Windows::phase(),
        catalog: catalog::Catalog::default(),
    }
}

fn close(metric: &metrics::Metric, expected: f64) {
    assert!(
        (metric.value.unwrap() - expected).abs() < 1e-12,
        "{:?} != {expected}",
        metric.value
    );
}

#[test]
fn paired_pi_includes_monomorphic_context_and_one_vote_per_fragment() {
    let mut s = survey();
    for i in 0..8 {
        let mut seq = word(if i < 4 { b'A' } else { b'G' });
        seq.extend_from_slice(b"NGCTGGTCATGCAATGCACGAGTTCA");
        // Reverse the entire insert for half of each allele.
        s.observe(
            &mut pair(if i % 2 == 0 { seq } else { rc(&seq) }),
            Some(true),
        )
        .unwrap();
    }
    let mut m = Metrics::new();
    let e = s.sites.summarize_sites(
        &mut m,
        &ProfileArgs {
            profile_individuals: NonZeroU32::new(1),
            ..Default::default()
        },
        &mut spectrum::Spectrum::default(),
    );
    assert_eq!(e["windows"]["supported_observations"], 16);
    assert_eq!(e["monomorphic"], 1);
    assert_eq!(
        e["minor_and_total_fragment_counts_first_64"],
        json!([[4, 8]])
    );
    close(&m["coverage_median"], 8.);
    close(&m["expressed_pi"], 2. / 7.);
    close(&m["expressed_pi_depth_8_19"], 2. / 7.);
    close(&m["biallelic_multiple_template_fraction"], 1.);
    close(&m["expressed_heterozygosity_proxy"], 0.5);
    close(&m["snp_density"], 500.);
    close(&m["maf_median"], 0.5);
    close(&m["allelic_imbalance"], 0.);
    close(&m["mate_center_disagreement"], 0.);
    metrics::validate(&m).unwrap();
}

#[test]
fn discordant_mates_and_poor_bases_do_not_become_snps() {
    let mut s = survey();
    for i in 0..13 {
        let mut f = pair(word(match i {
            0..8 => b'A',
            8 => b'C',
            9 => b'G',
            _ => b'T',
        }));
        if i == 9 {
            f.right.as_mut().unwrap().seq = rc(&word(b'A'));
        }
        for r in std::iter::once(&mut f.left).chain(&mut f.right) {
            let mut q = vec![b'I'; 25];
            if i >= 10 {
                q[12] = b'!';
            }
            r.qual = Some(q);
        }
        s.observe(&mut f, Some(true)).unwrap();
    }
    let mut m = Metrics::new();
    s.raw_metrics(&mut m);
    let e = s.sites.summarize_sites(
        &mut m,
        &ProfileArgs::default(),
        &mut spectrum::Spectrum::default(),
    );
    assert_eq!(s.prefix.low_quality_bases, 6);
    assert_eq!(e["windows"]["supported_observations"], 8);
    close(&m["phred_expected_error"], (6. + 644. * 1e-4) / 650.);
    close(&m["phred_expected_error_q20"], 1e-4);
    assert_eq!(m["phred_expected_error_q20"].denominator, 644);
    close(&m["mate_center_disagreement"], 0.1);
    close(&m["mate_error_proxy"], 0.05);
    close(&m["singleton_disagreement"], 1. / 9.);
    close(&m["expressed_pi_before_support_filter"], 2. / 9.);
    close(&m["expressed_pi"], 0.);
    close(&m["snp_density"], 0.);
    assert!(m["maf_median"].value.is_none());
}

fn scored(qualities: &[u8]) -> Fragment {
    Fragment {
        left: Record {
            seq: vec![b'A'; qualities.len()],
            qual: Some(qualities.to_vec()),
            ..Record::default()
        },
        right: None,
    }
}

#[test]
fn phred_means_count_scored_bases_including_duplicates_on_each_side_of_q20() {
    let mut s = survey();
    for _ in 0..2 {
        // Q19, Q20, Q30, Q93, Q3. Only constant Q30/Q3 reads are unscored.
        let mut f = scored(b"45?~$");
        s.observe_sites(&mut f).unwrap();
        assert_eq!(f.left.seq, b"NAAAN");
    }
    s.observe_sites(&mut scored(b"?????")).unwrap();
    s.observe_sites(&mut scored(b"$$$$$")).unwrap();
    let mut m = Metrics::new();
    s.raw_metrics(&mut m);
    assert_eq!(s.prefix.unscored_bases, 10);
    assert_eq!(s.prefix.low_quality_bases, 4);
    let kept = 0.01 + 0.001 + 10f64.powf(-9.3);
    let raw = &m["phred_expected_error"];
    assert_eq!(raw.denominator, 10);
    close(raw, (kept + 10f64.powf(-1.9) + 10f64.powf(-0.3)) / 5.);
    let q20 = &m["phred_expected_error_q20"];
    close(q20, kept / 3.);
    assert_eq!(
        json!(q20),
        json!({
            "value": q20.value, "unit": "errors_per_base", "scope": "raw_short_read_prefix",
            "numerator": null, "denominator": 6, "denominator_unit": "retained_scored_bases",
            "uncertainty": "limited_support", "missing_reason": null
        })
    );
}

#[test]
fn empty_and_entirely_masked_scores_have_no_retained_mean() {
    let mut s = survey();
    for masked in [false, true] {
        if masked {
            let mut f = scored(b"4444");
            s.observe_sites(&mut f).unwrap();
            assert_eq!(f.left.seq, b"NNNN");
        }
        let mut m = Metrics::new();
        s.raw_metrics(&mut m);
        if masked {
            close(&m["phred_expected_error"], 10f64.powf(-1.9));
        } else {
            assert!(m["phred_expected_error"].value.is_none());
        }
        let retained = &m["phred_expected_error_q20"];
        assert_eq!(retained.value, None);
        assert_eq!(retained.denominator, 0);
        assert_eq!(retained.missing_reason, Some("no_retained_base_qualities"));
        assert_eq!(json!(retained)["uncertainty"], "no_evidence");
        metrics::validate(&m).unwrap();
    }
}

#[test]
fn retained_support_and_rounding_are_independent_of_the_raw_mean() {
    for (retained, masked) in [(29, 1), (30, 1), (52_318, 0)] {
        let mut s = survey();
        let mut scores = vec![b'5'; retained];
        scores.extend(vec![b'!'; masked]);
        for read in scores.chunks(101) {
            s.observe_sites(&mut scored(read)).unwrap();
        }
        let mut m = Metrics::new();
        s.raw_metrics(&mut m);
        let raw = &m["phred_expected_error"];
        let q20 = &m["phred_expected_error_q20"];
        let mean = (masked as f64 + retained as f64 * 0.01) / scores.len() as f64;
        assert_eq!(raw.value, Some(mean));
        assert!(raw.value.unwrap() > 0.01);
        assert_eq!(json!(raw)["uncertainty"], "descriptive_only");
        let label = if retained == 29 {
            "limited_support"
        } else {
            "descriptive_only"
        };
        assert_eq!(json!(q20)["uncertainty"], label);
        assert_eq!(q20.denominator, retained);
        assert!(q20.value.unwrap() <= 0.01);
        close(q20, 0.01);
    }
}

#[test]
fn phasing_counts_only_retained_scores_toward_ten_thousand() {
    // Homopolymers give no usable contexts or empirical error proxies.
    for retained in [9_999, 10_000] {
        let mut survey = PhaseSurvey::default();
        for i in 0..10 {
            let mut f = scored(&[b'I'; 1001]);
            let q = f.left.qual.as_mut().unwrap();
            q[1000] = b'#';
            if i == 0 && retained == 9_999 {
                q[999] = b'4';
            }
            assert!(survey.observe(&mut f, 1001).unwrap());
        }
        assert!(survey.observe(&mut scored(&[b'?'; 100]), 100).unwrap());
        assert_eq!(
            survey.finish().unwrap().error,
            (retained == 10_000).then_some(1e-4)
        );
    }
}

#[test]
fn empirical_error_needs_a_thousand_observations_even_without_scores() {
    for n in [999, 1000] {
        for paired in [false, true] {
            let mut survey = PhaseSurvey::default();
            for i in 0..n {
                let mut f = pair(word(if i == 0 { b'C' } else { b'A' }));
                if paired {
                    if i < 100 {
                        f.right.as_mut().unwrap().seq = rc(&word(b'G'));
                    }
                } else {
                    f.right = None;
                }
                assert!(survey
                    .observe(&mut f, if paired { 50 } else { 25 })
                    .unwrap());
            }
            let proxy = if paired { 0.05 } else { 0.001 };
            assert_eq!(survey.finish().unwrap().error, (n == 1000).then_some(proxy));
        }
    }
}

#[test]
fn skew_and_multiple_alleles_are_evidence_without_a_ploidy_or_pool_call() {
    let mut s = survey();
    for i in 0..50 {
        let mut seq = word(if i < 45 { b'A' } else { b'G' });
        seq.extend_from_slice(b"NGCTGGTCATGCA");
        seq.push(b"ACT"[i / 20]);
        seq.extend_from_slice(b"TGCACGAGTTCA");
        s.observe(&mut pair(seq), Some(true)).unwrap();
    }
    let mut m = Metrics::new();
    let e = s.sites.summarize_sites(
        &mut m,
        &ProfileArgs::default(),
        &mut spectrum::Spectrum::default(),
    );
    assert_eq!(e["maf_histogram_by_depth"][2][2], 1);
    assert_eq!(e["callable_by_depth"], json!([0, 0, 2]));
    close(&m["maf_median"], 0.1);
    close(&m["allelic_imbalance"], 0.4);
    close(&m["expressed_pi"], (450. + 1600.) / (2. * 50. * 49.));
    close(&m["ploidy_multiallelic_fraction"], 0.5);
    close(&m["pooling_low_maf_fraction"], 1.);
    close(&m["biallelic_multiple_template_fraction"], 0.);
    for key in [
        "inferred_ploidy",
        "inferred_pooling",
        "expressed_heterozygosity_proxy",
    ] {
        assert!(m[key].value.is_none());
        assert!(m[key].missing_reason.is_some());
    }
}

#[test]
fn local_phase_distinguishes_two_and_four_combinations_with_identical_marginals() {
    for (alleles, expected) in [
        (b"ACGT".as_slice(), Some(2.)),
        (b"ACGTATGC", Some(4.)),
        (b"ACGCTC", None),
    ] {
        let mut phase = windows::Windows::phase();
        for variant in alleles.as_chunks::<2>().0 {
            let mut seq = [b"ACTTGTCGATGC".as_slice(), &[b'A'; 31], b"GCGTAAGGCTAT"].concat();
            seq[15] = variant[0];
            seq[36] = variant[1];
            for _ in 0..(24 / alleles.len()) {
                phase.observe(&pair(seq.clone()), true);
            }
        }
        let mut m = Metrics::new();
        let (evidence, _) = phase.summarize_phase(&mut m, &mut spectrum::Spectrum::default());
        assert_eq!(evidence["windows"]["callable"], 1);
        assert_eq!(m["local_phased_haplotypes"].value, expected);
        if let Some(n) = expected {
            close(
                &m["phased_more_than_two_fraction"],
                if n > 2. { 1. } else { 0. },
            );
        }
    }
}

#[test]
fn extra_allele_and_linked_haplotype_evidence_requires_multiple_first_copies() {
    for distinct in [false, true] {
        let mut sites = windows::Windows::sites();
        let mut phase = windows::Windows::phase();
        for (i, &base) in b"ACGT".iter().enumerate() {
            let mut seq = [b"ACTTGTCGATGC".as_slice(), &[b'A'; 31], b"GCGTAAGGCTAT"].concat();
            seq[15] = base;
            if i == 3 {
                seq[36] = b'T';
            }
            for j in 0..4 {
                let first = distinct || j == 0;
                if i < 3 {
                    sites.observe(&pair(word(base)), i < 2 || first);
                }
                // A,C,G have multiple copies but differ at a single base.
                // Only the fourth haplotype can establish a second SNP.
                phase.observe(&pair(seq.clone()), i < 3 || first);
            }
        }
        let mut fit = spectrum::Spectrum::default();
        let mut m = Metrics::new();
        sites.summarize_sites(&mut m, &ProfileArgs::default(), &mut fit);
        phase.summarize_phase(&mut m, &mut fit);
        close(&m["ploidy_multiallelic_fraction"], 1.);
        close(&m["local_phased_haplotypes"], 4.);
        assert_eq!(fit.multi, usize::from(distinct));
        assert_eq!(fit.excess_haplotypes, usize::from(distinct));
    }
}

#[test]
fn repeated_and_strand_ambiguous_flanks_are_uncallable() {
    let mut s = survey();
    let flank = b"ACTTGTCGATGC";
    let seq = [
        word(b'A'),
        vec![b'N'],
        word(b'C'),
        vec![b'N'],
        flank.to_vec(),
        vec![b'T'],
        rc(flank),
    ]
    .concat();
    for _ in 0..10 {
        s.observe(&mut pair(seq.clone()), Some(true)).unwrap();
    }
    let mut m = Metrics::new();
    let e = s.sites.summarize_sites(
        &mut m,
        &ProfileArgs::default(),
        &mut spectrum::Spectrum::default(),
    );
    assert_eq!(e["windows"]["contexts"], 1);
    assert_eq!(e["windows"]["repeated"], 1);
    assert!(m["expressed_pi"].value.is_none());
}

fn coding(mut seed: u32) -> Vec<u8> {
    let mut seq = b"ATG".to_vec();
    for _ in 0..360 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        seq.push(b"ACG"[(seed >> 12) as usize % 3]);
    }
    seq.extend_from_slice(b"TAA");
    seq
}

fn catalog(records: &[Vec<u8>]) -> catalog::Catalog {
    let mut fasta = tempfile::NamedTempFile::new().unwrap();
    for (i, seq) in records.iter().enumerate() {
        writeln!(fasta, ">{i}\n{}", std::str::from_utf8(seq).unwrap()).unwrap();
    }
    catalog::Catalog::load(&Study {
        fasta: fasta.path(),
        code: GeneticCode::Standard,
        starts: OrfStarts::Atg,
        assembly_limit: None,
        memory: MemoryLimit::default(),
        paired: Some(true),
        sample_products: None,
    })
    .unwrap()
}

#[test]
fn catalog_orientation_depth_and_terminal_bias_use_fragments() {
    let a = coding(18);
    let b = coding(91);
    let mut c = catalog(&[a.clone(), rc(&b)]);
    for _ in 0..10 {
        c.observe(&pair(a.clone()), true);
        c.observe(&pair(b.clone()), true);
        c.observe(&pair(b.clone()), true);
    }
    let mut m = Metrics::new();
    let e = c.summarize(&mut m, None).unwrap();
    assert_eq!(e["counts"]["strand_votes"], 30);
    close(&m["strandedness_sense_fraction"], 1.);
    close(&m["degradation_3prime_share"], 0.5);
    close(&m["expression_depth_p10"], 10.);
    close(&m["expression_depth_p90"], 20.);
    close(&m["expression_dynamic_range"], 2.);
    close(&m["strand_absolute_skew"], 1.);
    let mut c = catalog(&[rc(&b)]);
    for _ in 0..10 {
        c.observe(&pair(rc(&b[b.len() - 90..])), true);
    }
    c.summarize(&mut m, None).unwrap();
    close(&m["degradation_3prime_share"], 1.);
    close(&m["strandedness_sense_fraction"], 0.);
    assert!(m["expression_dynamic_range"].value.is_none());
}

#[test]
fn shared_ordered_blocks_with_a_gap_differ_from_within_record_repeats() {
    let seq = coding(73);
    let repeat = coding(42);
    let repeated = [repeat.as_slice(), b"N", repeat.as_slice()].concat();
    for extra in [0, 30] {
        let other = [&seq[..140], &seq[140 + extra..]].concat();
        let c = catalog(&[seq.clone(), rc(&other), repeated.clone()]);
        let mut m = Metrics::new();
        let e = c.summarize(&mut m, None).unwrap();
        assert_eq!(e["counts"]["ordered_pairs"], 1);
        assert_eq!(
            e["counts"]["within_transcript_repeats"],
            2 * (repeat.len() - 24)
        );
        assert!(m["paralog_homeolog_shared_fraction"].value.unwrap() > 0.);
        close(
            &m["alternative_splicing_gap_fraction"],
            if extra == 0 { 0. } else { 1. },
        );
    }
}

#[test]
fn thinning_is_bounded_and_preserves_complete_contexts() {
    let mut sample = Subsample::new(32);
    for vote in 0..8 {
        for key in 0..500 {
            sample.push(key, vote);
            assert!(sample.entries.len() <= 32);
        }
    }
    assert!(sample.bits > 0 && !sample.entries.is_empty());
    sample.entries.sort_unstable();
    for chunk in sample.entries.chunk_by(|a, b| a.0 == b.0) {
        assert_eq!(chunk.len(), 8);
    }
    let mut repeat = Subsample::new(16);
    for i in 0..100 {
        repeat.push(17, i);
    }
    assert!(repeat.entries.is_empty());
}

#[test]
fn invalid_values_fail_before_json_serialization() {
    let s = Support {
        scope: "test",
        n: 1,
        unit: "sites",
        empty: "no_sites",
    };
    for bad in [
        s.estimate(f64::NAN, "fraction"),
        s.estimate(f64::INFINITY, "fold"),
        s.fraction(2),
    ] {
        let mut m = Metrics::new();
        m.insert("bad", bad);
        assert!(metrics::validate(&m).is_err());
    }
}

#[test]
fn duplicate_keys_include_the_mate_and_oversize_pairs_contribute_neither_end() {
    let mut s = survey();
    for base in b"ACTA" {
        let mut f = pair(word(b'A'));
        f.right.as_mut().unwrap().seq = word(*base);
        s.observe(&mut f, Some(true)).unwrap();
    }
    let mut oversized = pair(word(b'G'));
    oversized.right.as_mut().unwrap().seq = vec![b'G'; MAX_READ + 1];
    s.observe(&mut oversized, Some(true)).unwrap();
    assert_eq!(s.prefix.oversized_fragments, 1);
    assert_eq!(s.prefix.unscored_bases, 200);
    let mut m = Metrics::new();
    s.raw_metrics(&mut m);
    close(&m["duplicate_fragment_fraction"], 0.25);
    assert!(m["phred_expected_error"].value.is_none());
    assert!(m["phred_expected_error_q20"].value.is_none());
}

#[test]
fn constant_scores_and_low_frequency_support_do_not_create_snps() {
    let mut s = survey();
    for i in 0..110 {
        let mut f = pair(word(if i < 96 { b'A' } else { b'C' }));
        for r in std::iter::once(&mut f.left).chain(&mut f.right) {
            r.qual = Some(vec![if i < 100 { b'?' } else { b'$' }; 25]);
        }
        s.observe(&mut f, Some(true)).unwrap();
    }
    let mut m = Metrics::new();
    s.raw_metrics(&mut m);
    assert_eq!(s.prefix.constant_q3_or_q30_reads, 220);
    assert_eq!(s.prefix.masked_constant_q3_bases, 500);
    assert!(m["phred_expected_error"].value.is_none());
    assert!(m["phred_expected_error_q20"].value.is_none());
    s.sites.summarize_sites(
        &mut m,
        &ProfileArgs::default(),
        &mut spectrum::Spectrum::default(),
    );
    close(&m["coverage_median"], 100.);
    close(&m["callable_coverage_median"], 96.);
    close(&m["snp_density"], 0.);
    close(&m["expressed_pi"], 0.);
}
