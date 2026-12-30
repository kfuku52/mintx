use super::*;

fn insert(changes: &[usize], base: u8) -> Vec<u8> {
    let mut seq = [b"ACTTGTCGATGC".as_slice(), &[b'A'; 31], b"GCGTAAGGCTAT"].concat();
    for &i in changes {
        seq[12 + i] = base;
    }
    seq
}

fn summarize(phase: windows::Windows) -> (Value, Value) {
    phase.summarize_phase(&mut Metrics::new(), &mut spectrum::Spectrum::default())
}

fn oracle(a: &[u8], b: &[u8]) -> usize {
    let differences: Vec<_> = (0usize..31).filter(|&i| a[i] != b[i]).collect();
    differences
        .iter()
        .filter(|&&i| {
            (12..=18).contains(&i)
                && differences
                    .iter()
                    .any(|&j| (1..=12).contains(&i.abs_diff(j)))
        })
        .count()
}

#[test]
fn central_positions_match_nucleotides_in_both_orientations() {
    let check = |a: &[u8], b: &[u8]| {
        let expected = oracle(&a[12..43], &b[12..43]);
        for reverse in [false, true] {
            let mut phase = windows::Windows::phase();
            for seq in [a, b] {
                let f = pair(if reverse { rc(seq) } else { seq.to_vec() });
                for j in 0..4 {
                    phase.observe(&f, j < 2);
                }
            }
            let (old, new) = summarize(phase);
            assert_eq!(old["windows"]["supported_observations"], 8);
            assert_eq!(new["central_positions"], 7);
            assert_eq!(new["window_count"], usize::from(expected > 0));
            assert_eq!(new["variable_positions"], expected, "{b:?}");
            assert_eq!(new["pair_difference_sum"], expected as f64 * 4. / 7.);
        }
    };
    let a = insert(&[], b'A');
    // Includes isolated changes (i == j), both endpoints, distances 1, 12
    // and 13, and all three possible nonzero two-bit differences.
    for i in 0..31 {
        for j in i..31 {
            for &base in b"CGT" {
                check(&a, &insert(&[i, j], base));
            }
        }
    }
    check(&a, &insert(&[0, 3, 12, 15, 18, 30], b'T'));
    check(&a, &insert(&(0..31).collect::<Vec<_>>(), b'G'));
}

#[test]
fn support_and_replication_are_applied_to_whole_words() {
    // (observed, first copies) per distinct word. The third differs only
    // outside the center and still disqualifies a retained three-word key.
    for (votes, callable, m) in [
        ([(4, 4), (3, 3), (0, 0)], 0, 0),
        ([(6, 6), (2, 2), (0, 0)], 0, 0),
        ([(5, 2), (3, 2), (0, 0)], 1, 2),
        ([(5, 1), (3, 3), (0, 0)], 1, 0),
        ([(5, 5), (3, 1), (0, 0)], 1, 0),
        ([(5, 2), (3, 2), (1, 1)], 1, 2),
        ([(5, 5), (3, 3), (2, 2)], 0, 0),
        ([(5, 5), (3, 3), (3, 1)], 1, 0),
        ([(5, 5), (3, 3), (3, 3)], 1, 0),
        ([(58, 2), (3, 2), (0, 0)], 1, 0),
        ([(8, 1), (0, 0), (0, 0)], 1, 0),
    ] {
        let mut phase = windows::Windows::phase();
        let words = [
            insert(&[], b'A'),
            insert(&[12, 18], b'T'),
            insert(&[1], b'C'),
        ];
        for (word, (total, first)) in words.into_iter().zip(votes) {
            let f = pair(word);
            for j in 0..total {
                phase.observe(&f, j < first);
            }
        }
        let (old, new) = summarize(phase);
        assert_eq!(old["windows"]["callable"], callable, "{votes:?}");
        assert_eq!(new["central_positions"], callable * 7);
        assert_eq!(new["variable_positions"], m, "{votes:?}");
        let sum = m as f64 * 30. / 56.;
        assert_eq!(new["pair_difference_sum"], sum);
        assert_eq!(
            new["variable_fraction"],
            json!((callable > 0).then_some(m as f64 / 7.))
        );
        assert_eq!(
            new["pi_contribution"],
            json!((callable > 0).then_some(sum / 7.))
        );
    }
}

#[test]
fn short_discordant_and_masked_pairs_supply_no_phased_centers() {
    let empty = summarize(windows::Windows::phase()).1;
    assert_eq!(
        empty,
        json!({
            "central_positions": 0, "window_count": 0, "variable_positions": 0,
            "pair_difference_sum": 0., "variable_fraction": null, "pi_contribution": null,
            "biallelic_plus_nearby": null, "pi_plus_nearby": null,
        })
    );
    let mut s = survey();
    let a = insert(&[], b'A');
    for _ in 0..8 {
        s.observe(&mut pair(a[..54].to_vec()), Some(true)).unwrap();
        let mut mismatch = pair(a.clone());
        mismatch.right.as_mut().unwrap().seq = rc(&insert(&[12, 15], b'T'));
        s.observe(&mut mismatch, Some(true)).unwrap();
        let mut masked = pair(a.clone());
        for r in std::iter::once(&mut masked.left).chain(&mut masked.right) {
            let mut q = vec![b'I'; 55];
            q[27] = b'!';
            r.qual = Some(q);
        }
        s.observe(&mut masked, Some(true)).unwrap();
    }
    assert_eq!(summarize(s.phase).1, empty);
}

#[test]
fn overlapping_votes_use_real_first_copies_and_all_callable_windows() {
    for replicate in [false, true] {
        let mut s = survey();
        for i in 0..8 {
            let mut seq = insert(&[12, 15], if i < 4 { b'A' } else { b'C' });
            // Add a monomorphic 55-mer with different flanks.
            seq.extend_from_slice(b"NGCTGGTCATGCA");
            seq.extend_from_slice(&[b'G'; 31]);
            seq.extend_from_slice(b"TGCACGAGTTCA");
            if i == 0 || (replicate && i == 4) {
                seq = rc(&seq);
            }
            s.observe(&mut pair(seq), Some(true)).unwrap();
        }
        let (old, new) = summarize(s.phase);
        assert_eq!(old["windows"]["supported_observations"], 16);
        assert_eq!(old["informative"], 1);
        assert_eq!(new["central_positions"], 14);
        assert_eq!(
            new["variable_fraction"],
            if replicate { 2. / 14. } else { 0. }
        );
        assert_eq!(
            new["pi_contribution"],
            if replicate { 8. / 7. / 14. } else { 0. }
        );
        assert!(new["biallelic_plus_nearby"].is_null());
        assert!(new["pi_plus_nearby"].is_null());
    }
}

#[test]
fn full_depth_includes_exactly_five_percent_and_uses_distinct_pairs() {
    let mut phase = windows::Windows::phase();
    for (base, count) in [(b'A', 95_000), (b'G', 5_000)] {
        let f = pair(insert(&[0, 12], base));
        for j in 0..count {
            phase.observe(&f, j < 2);
        }
    }
    let (old, new) = summarize(phase);
    assert_eq!(old["windows"]["supported_observations"], 100_000);
    assert_eq!(new["variable_positions"], 1);
    assert_eq!(new["pair_difference_sum"], 9_500. / 99_999.);
}

#[test]
fn independent_supplement_limits() {
    let support = Support {
        scope: "test",
        n: 8,
        unit: "sites",
        empty: "empty",
    };
    for (h, pi, sum_h, sum_pi) in [
        (0., 0.5, json!(1.), Value::Null),
        (0.1, 0., Value::Null, json!(4. / 7.)),
    ] {
        let mut phase = windows::Windows::phase();
        for &base in b"AAAATTTT" {
            phase.observe(&pair(insert(&[12, 13, 14, 15, 16, 17, 18], base)), true);
        }
        let mut metrics = Metrics::new();
        metrics.insert("biallelic_site_fraction", support.estimate(h, "fraction"));
        metrics.insert("expressed_pi", support.estimate(pi, "differences_per_site"));
        let (_, new) = phase.summarize_phase(&mut metrics, &mut spectrum::Spectrum::default());
        assert_eq!(new["pair_difference_sum"], 4.);
        assert_eq!(new["biallelic_plus_nearby"], sum_h);
        assert_eq!(new["pi_plus_nearby"], sum_pi);
    }
}
