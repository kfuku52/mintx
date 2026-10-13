use super::*;

fn units(n: usize) -> Vec<OrientedUnitig> {
    (0..n)
        .map(|id| OrientedUnitig { id, forward: true })
        .collect()
}

fn evidence(paths: &[(Vec<OrientedUnitig>, u32)]) -> EvidenceHypergraph {
    let mut evidence = EvidenceHypergraph::default();
    for (path, support) in paths {
        for _ in 0..*support {
            evidence.add_read(path.clone());
        }
    }
    // Keep the requested total support while identifying these observations
    // as pair-backed Classes. This helper supplies metadata, not raw FR proof.
    for class in &mut evidence.classes {
        class.pair_support = class.read_support / 2;
        class.read_support %= 2;
    }
    evidence
}

fn degrees(n: usize, merge: OrientedUnitig, fork: OrientedUnitig) -> Vec<(usize, usize)> {
    let mut result = vec![(1, 1); n * 2];
    result[merge.id * 2 + usize::from(merge.forward)].0 = 2;
    result[merge.id * 2 + usize::from(!merge.forward)].1 = 2;
    result[fork.id * 2 + usize::from(fork.forward)].1 = 2;
    result[fork.id * 2 + usize::from(!fork.forward)].0 = 2;
    result
}

fn index_for(
    degrees: Vec<(usize, usize)>,
    evidence: &EvidenceHypergraph,
) -> Result<PhaseOriginIndex> {
    let n = degrees.len() / 2;
    PhaseOriginIndex::from_observations(
        degrees,
        evidence,
        vec![true; n],
        &vec![true; evidence.classes.len()],
        vec![1; n],
        27,
        700,
    )
}

fn phase_with_origins(evidence: &EvidenceHypergraph, degrees: Vec<(usize, usize)>) -> PhaseIndex {
    let mut phase = PhaseIndex::build(evidence, true);
    phase.origins = Some(Arc::new(index_for(degrees, evidence).unwrap()));
    phase
}

#[test]
fn shorter_compatible_witness_is_not_removed_by_read_start_depth() {
    let u = units(10);
    let evidence = evidence(&[
        (vec![u[2], u[3], u[4], u[5], u[7], u[8]], 4),
        (vec![u[1], u[2], u[3], u[4], u[6], u[9]], 4),
    ]);
    let old = PhaseIndex::build(&evidence, true);
    assert_eq!(
        supported_right_choices(&u[..5], &[u[5], u[6]], &old, 2, f64::INFINITY),
        vec![(u[6], 4)]
    );
    let phase = phase_with_origins(&evidence, degrees(u.len(), u[3], u[4]));
    assert_eq!(
        supported_right_choices(&u[..5], &[u[5], u[6]], &phase, 2, f64::INFINITY),
        vec![(u[6], 4), (u[5], 4)]
    );
}

#[test]
fn informative_short_class_survives_nonempty_whole_witness() {
    let u = units(10);
    let evidence = evidence(&[
        (vec![u[2], u[3], u[4], u[5]], 4),
        (vec![u[2], u[3], u[4], u[6], u[8], u[9]], 4),
    ]);
    let phase = phase_with_origins(&evidence, degrees(u.len(), u[3], u[4]));
    assert_eq!(
        supported_right_choices(&u[..5], &[u[5], u[6]], &phase, 2, f64::INFINITY),
        vec![(u[6], 4), (u[5], 4)]
    );
}

#[test]
fn informative_phase_requires_the_actual_incoming_predecessor() {
    let u = units(9);
    let evidence = evidence(&[
        (vec![u[0], u[1], u[2], u[3], u[4], u[5]], 2),
        (vec![u[6], u[1], u[2], u[3], u[4], u[7]], 10),
    ]);
    let phase = phase_with_origins(&evidence, degrees(u.len(), u[1], u[4]));
    assert_eq!(
        supported_right_choices(&u[..5], &[u[5], u[7]], &phase, 2, f64::INFINITY),
        vec![(u[5], 2)]
    );
}

#[test]
fn reverse_complement_phase_has_the_same_supported_choices() {
    let u = units(10);
    let evidence = evidence(&[
        (vec![u[2], u[3], u[4], u[5]], 4),
        (vec![u[2], u[3], u[4], u[6], u[8], u[9]], 4),
    ]);
    let phase = phase_with_origins(&evidence, degrees(u.len(), u[3], u[4]));
    let forward = supported_right_choices(&u[..5], &[u[5], u[6]], &phase, 2, f64::INFINITY);
    assert_eq!(forward.len(), 2);
    let reverse = supported_left_choices(
        &reverse_path(&u[..5]),
        &[u[5].reverse(), u[6].reverse()],
        &phase,
        2,
        f64::INFINITY,
    );
    assert_eq!(
        reverse,
        forward
            .into_iter()
            .map(|(unitig, support)| (unitig.reverse(), support))
            .collect::<Vec<_>>()
    );
}

#[test]
fn phase_longer_than_the_old_local_context_retains_the_chosen_predecessor() {
    let u = units(16);
    let correct = [u[..9].to_vec(), vec![u[9]]].concat();
    let wrong = [vec![u[14]], u[1..9].to_vec(), vec![u[10]]].concat();
    let evidence = evidence(&[(correct, 4), (wrong, 10)]);
    let phase = phase_with_origins(&evidence, degrees(u.len(), u[1], u[8]));
    let index = phase.origins.as_ref().unwrap();
    assert!(index.keys.keys().any(|path| path.len() == 10));
    assert_eq!(
        index.augment_choices(Vec::new(), &u[..9], &[u[9], u[10]], 2, f64::INFINITY),
        vec![(u[9], 4)]
    );
}

#[test]
fn repeated_and_reverse_aliases_do_not_duplicate_class_support() {
    let u = units(4);
    let path = [u.clone(), u.clone()].concat();
    let evidence = evidence(&[(path, 2)]);
    let index = index_for(degrees(u.len(), u[1], u[2]), &evidence).unwrap();
    assert!(index.sources.len() >= 1);
    for key in 0..index.sources.len() {
        assert_eq!(index.sources[key], vec![0]);
        assert_eq!(index.key_support(key), 2);
    }
    assert_eq!(index.path_sources(&[u.clone(), u].concat(), 2), vec![0]);
}

#[test]
fn finite_variant_pool_preserves_best_and_a_different_observed_phase() {
    let u = units(14);
    let evidence = evidence(&[
        (vec![u[2], u[3], u[4], u[5]], 2),
        (vec![u[2], u[3], u[4], u[6]], 8),
    ]);
    let index = index_for(degrees(u.len(), u[3], u[4]), &evidence).unwrap();
    let mut paths = (0..4)
        .map(|i| ScoredPath {
            path: [u[..5].to_vec(), vec![u[6], u[8 + i]]].concat(),
            score: 104 - i as u64,
        })
        .collect::<Vec<_>>();
    paths.push(ScoredPath {
        path: [u[..5].to_vec(), vec![u[5]]].concat(),
        score: 99,
    });
    preserve_phase_variants(&mut paths, &index, 2, 4);
    assert_eq!(paths.len(), 4);
    assert_eq!(paths[0].score, 104);
    assert!(paths
        .iter()
        .any(|path| path.score == 99 && path.path.last() == Some(&u[5])));
    assert!(!paths.iter().any(|path| path.score == 101));
}

#[test]
fn low_support_and_missing_discriminator_do_not_create_a_phase_vote() {
    let u = units(7);
    let evidence = evidence(&[(vec![u[0], u[1], u[2], u[3]], 1)]);
    let index = index_for(degrees(u.len(), u[1], u[2]), &evidence).unwrap();
    assert!(index
        .augment_choices(Vec::new(), &u[..3], &[u[3]], 2, f64::INFINITY)
        .is_empty());
    assert!(index
        .augment_choices(Vec::new(), &u[1..3], &[u[3]], 1, f64::INFINITY)
        .is_empty());
}

#[test]
fn long_context_bound_is_an_exclusion_and_not_a_shortened_certificate() {
    let u = units(70);
    let evidence = evidence(&[(u[..69].to_vec(), 2)]);
    let index = index_for(degrees(u.len(), u[1], u[67]), &evidence).unwrap();
    assert!(index.keys.is_empty());
    assert!(index
        .augment_choices(Vec::new(), &u[..68], &[u[68]], 2, f64::INFINITY)
        .is_empty());
}

#[test]
fn original_ranked_prefix_is_unchanged_when_adding_a_phase_choice() {
    let u = units(9);
    let evidence = evidence(&[(vec![u[2], u[3], u[4], u[7]], 12)]);
    let index = index_for(degrees(u.len(), u[3], u[4]), &evidence).unwrap();
    let old = vec![(u[5], 15), (u[6], 6)];
    let new = index.augment_choices(old.clone(), &u[..5], &[u[5], u[6], u[7]], 2, 1.5);
    assert_eq!(&new[..old.len()], old.as_slice());
    assert_eq!(new, vec![(u[5], 15), (u[6], 6), (u[7], 12)]);
}

#[test]
fn graph_projection_rejects_disconnected_and_unknown_class_tokens() {
    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions};
    let sequences: [&[u8]; 2] = [b"AAACCCGGGAAA", b"AAACCCTTTAAA"];
    let counts = sequences
        .iter()
        .flat_map(|sequence| sequence.windows(5).map(|window| (window, 5)))
        .collect::<Vec<_>>();
    let graph = BidirectedGraph::from_spectrum(
        &spectrum_from_counts(&counts, 5),
        5,
        GraphOptions::default(),
    )
    .unwrap();
    let graph = UnitigGraph::build(&graph).unwrap();
    let edge = (0..graph.store.len())
        .flat_map(|id| [false, true].map(move |forward| OrientedUnitig { id, forward }))
        .find_map(|unitig| {
            graph
                .successors(unitig)
                .first()
                .map(|&next| vec![unitig, next])
        })
        .unwrap();
    assert!(valid_graph_phase_source(&graph, &edge));
    let broken = vec![edge[0], edge[0].reverse(), edge[1]];
    assert!(!valid_graph_phase_source(&graph, &broken));
    let evidence = evidence(&[(broken, 6)]);
    assert!(PhaseOriginIndex::build(&graph, &evidence, 5, 700)
        .unwrap()
        .keys
        .is_empty());
    assert!(!valid_graph_phase_source(
        &graph,
        &[OrientedUnitig {
            id: graph.store.len(),
            forward: true
        }]
    ));
}

#[test]
fn zero_advance_storage_alias_cannot_certify_a_complete_nearest_phase() {
    let u = units(6);
    let evidence = evidence(&[(u[..4].to_vec(), 3)]);
    let mut positive = vec![true; u.len()];
    positive[2] = false;
    let index = PhaseOriginIndex::from_observations(
        degrees(u.len(), u[1], u[2]),
        &evidence,
        positive,
        &[true],
        vec![1; u.len()],
        27,
        700,
    )
    .unwrap();
    assert!(!index.whole_candidate_supported(&u[..4], 2));
    let old = vec![(u[4], 2)];
    assert_eq!(
        index.augment_choices(old.clone(), &u[..3], &[u[3], u[4]], 2, f64::INFINITY),
        old
    );
}

#[test]
fn incomplete_pool_inspection_returns_an_error_without_a_partial_vote() {
    let u = units(5);
    let evidence = evidence(&[([vec![u[4]], u[..4].to_vec()].concat(), 2)]);
    let index = index_for(degrees(u.len(), u[1], u[2]), &evidence).unwrap();
    let mut inspections = 500_000_000;
    assert!(index
        .path_sources_bounded(&u[..4], 2, &mut inspections)
        .is_err());
    assert_eq!(inspections, 500_000_001);
}

#[test]
fn additive_entrypoint_requires_alternatives_and_preserves_unbranched_output() {
    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions};
    let sequence = b"AAACCCGGG";
    let counts = sequence
        .windows(5)
        .map(|window| (window, 5))
        .collect::<Vec<_>>();
    let graph = BidirectedGraph::from_spectrum(
        &spectrum_from_counts(&counts, 5),
        5,
        GraphOptions::default(),
    )
    .unwrap();
    let graph = UnitigGraph::build(&graph).unwrap();
    let evidence = EvidenceHypergraph::default();
    assert!(infer_with_phase_origin_preservation(
        &graph,
        &evidence,
        5,
        InferOptions::default(),
        700
    )
    .is_err());
    let options = InferOptions {
        min_len: 1,
        whole_path_witness: true,
        component_flow: true,
        max_path_variants: 4,
        ..InferOptions::default()
    };
    let original = infer(&graph, &evidence, 5, options).unwrap();
    let refined = infer_with_phase_origin_preservation(&graph, &evidence, 5, options, 700).unwrap();
    let snapshot = |result: &InferenceResult| {
        result
            .transcripts
            .iter()
            .map(|t| {
                (
                    t.sequence.clone(),
                    t.path.clone(),
                    t.tier.as_str(),
                    t.confidence.to_bits(),
                    t.abundance.to_bits(),
                    t.read_support,
                    t.pair_support,
                    t.long_support,
                    t.ambiguous_transitions,
                    t.min_ambiguous_transition_support,
                    t.non_dominant_transitions,
                    t.unsupported_ambiguous_transitions,
                )
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(snapshot(&original), snapshot(&refined));
    assert_eq!(
        original.stats.safe_candidates,
        refined.stats.safe_candidates
    );
    assert_eq!(
        original.stats.flow_candidates,
        refined.stats.flow_candidates
    );
}

#[test]
fn read_only_classes_do_not_supply_new_phase_votes() {
    let u = units(6);
    let mut observed = EvidenceHypergraph::default();
    for _ in 0..12 {
        observed.add_read(u[..4].to_vec());
    }
    let index = index_for(degrees(u.len(), u[1], u[2]), &observed).unwrap();
    assert!(index.keys.is_empty());
    assert!(index.source_paths.is_empty());
    let old = vec![(u[4], 2)];
    assert_eq!(
        index.augment_choices(old.clone(), &u[..3], &[u[3], u[4]], 2, f64::INFINITY),
        old
    );
}

#[test]
fn an_origin_alignment_rejects_other_class_overlap_contradictions_in_both_orientations() {
    let u = units(10);
    // Both sources share the same last pred/merge/fork/next footprint. Source
    // zero disagrees at an earlier token that overlaps the candidate.
    let observed = evidence(&[
        (vec![u[7], u[1], u[2], u[3], u[4], u[5]], 2),
        (vec![u[0], u[1], u[2], u[3], u[4], u[5]], 4),
    ]);
    let index = index_for(degrees(u.len(), u[3], u[4]), &observed).unwrap();
    let path = &u[..6];
    assert_eq!(index.path_sources(path, 2), vec![1]);
    assert_eq!(index.path_sources(&reverse_path(path), 2), vec![1]);
    let key = index.path_keys(path, 2)[0];
    assert_eq!(index.key_support(key), 6);
    let matched = index.matched_origins(path).unwrap().0;
    assert_eq!(matched[0].support, 4);
    // A cached footprint must use compatible support at each caller's floor,
    // rather than its larger pre-filter total or a previous weaker query.
    assert!(index.path_keys(path, 5).is_empty());
    assert!(index.path_sources(&reverse_path(path), 5).is_empty());
    assert_eq!(index.path_sources(&reverse_path(path), 4), vec![1]);
    assert_eq!(
        index.augment_choices(Vec::new(), &u[..5], &[u[5]], 2, f64::INFINITY),
        vec![(u[5], 4)]
    );
}

#[test]
fn class_extension_beyond_a_candidate_boundary_preserves_read_start_invariance() {
    let u = units(9);
    let observed = evidence(&[(u[..8].to_vec(), 4)]);
    let index = index_for(degrees(u.len(), u[3], u[4]), &observed).unwrap();
    assert_eq!(index.path_sources(&u[1..6], 2), vec![0]);
    assert_eq!(index.path_sources(&reverse_path(&u[1..6]), 2), vec![0]);
    assert_eq!(
        index.augment_choices(Vec::new(), &u[1..5], &[u[5]], 2, f64::INFINITY),
        vec![(u[5], 4)]
    );
}

#[test]
fn complete_source_paths_are_retained_sparsely_and_compatible_queries_are_memoized() {
    let u = units(10);
    let observed = evidence(&[(u[..6].to_vec(), 2), (vec![u[8]], 100)]);
    let index = index_for(degrees(u.len(), u[3], u[4]), &observed).unwrap();
    assert_eq!(index.source_paths.len(), 1);
    assert_eq!(index.source_paths[&0].as_ref(), &u[..6]);
    let mut inspections = 0;
    assert_eq!(
        index
            .path_sources_bounded(&u[..6], 2, &mut inspections)
            .unwrap(),
        vec![0]
    );
    assert_eq!(inspections, 1);
    assert_eq!(
        index
            .path_sources_bounded(&reverse_path(&u[..6]), 2, &mut inspections)
            .unwrap(),
        vec![0]
    );
    assert_eq!(inspections, 1);
    let cache = index.cache.lock().unwrap();
    assert_eq!(cache.contexts.len(), 1);
    assert_eq!(index.summary_refs.load(AtomicOrdering::Relaxed), 0);
    assert_eq!(cache.inspections, index.anchor_inspections + 1);
    assert_eq!(cache.overlap_inspections, 1);
    assert_eq!(cache.associations, 1);
}

#[test]
fn a_failed_cached_query_invalidates_the_entire_inference_result() {
    let u = units(5);
    let observed = evidence(&[([vec![u[4]], u[..4].to_vec()].concat(), 2)]);
    let index = index_for(degrees(u.len(), u[1], u[2]), &observed).unwrap();
    index.cache.lock().unwrap().inspections = 500_000_000;
    assert!(index.path_keys(&u[..4], 2).is_empty());
    assert!(index.check_bounds().is_err());
    assert!(index.path_sources_bounded(&u[..4], 2, &mut 0).is_err());
}

fn branched_phase_graph() -> (UnitigGraph, Vec<OrientedUnitig>, usize) {
    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions};
    let mut state = 123456789u64;
    let mut dna = |length| {
        (0..length)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 32) as usize % 4]
            })
            .collect::<Vec<_>>()
    };
    let prefix = dna(60);
    let routes = [dna(20), dna(20)];
    let middle = dna(60);
    let suffixes = [dna(20), dna(20)];
    let end = dna(60);
    let sequences = routes
        .iter()
        .flat_map(|route| {
            suffixes.iter().map(|suffix| {
                [
                    prefix.as_slice(),
                    route,
                    middle.as_slice(),
                    suffix,
                    end.as_slice(),
                ]
                .concat()
            })
        })
        .collect::<Vec<_>>();
    let k = 11;
    let counts = sequences
        .iter()
        .flat_map(|seq| seq.windows(k).map(|w| (w, 5)))
        .collect::<Vec<_>>();
    let graph = UnitigGraph::build(
        &BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, k),
            k,
            GraphOptions::default(),
        )
        .unwrap(),
    )
    .unwrap();
    let path = (0..graph.store.len())
        .flat_map(|id| [false, true].map(move |forward| OrientedUnitig { id, forward }))
        .find_map(|merge| {
            if graph.predecessors(merge).len() < 2 || graph.successors(merge).len() < 2 {
                return None;
            }
            let before = *graph.predecessors(merge).first()?;
            let after = *graph.successors(merge).first()?;
            let entry = *graph.predecessors(before).first()?;
            (graph.successors(entry).len() > 1
                && [entry, before, merge, after]
                    .iter()
                    .all(|u| graph.store.unitigs[u.id].len > k))
            .then_some(vec![entry, before, merge, after])
        })
        .expect("two separated reconvergent forks");
    (graph, path, k)
}

#[test]
fn unsupported_new_phase_nominations_cannot_displace_original_seed_slots() {
    let (graph, path, k) = branched_phase_graph();
    let observed = evidence(&[(path[1..].to_vec(), 4)]);
    let phase = PhaseIndex::build(&observed, true);
    let origins = PhaseOriginIndex::build(&graph, &observed, k, 700).unwrap();
    assert!(!origins.path_keys(&path, 2).is_empty());
    assert!(path_transition_evidence(&path, &graph, &phase, 2, 1.5).unsupported > 0);
    let original = vec![path[1..].to_vec()];
    assert_eq!(
        preserve_original_seed_slots(
            original.clone(),
            vec![path.clone()],
            &graph,
            &phase,
            &origins,
            2,
            1.5,
            4
        ),
        original
    );
    // An original path retains its former acceptance even when unsupported.
    assert_eq!(
        preserve_original_seed_slots(
            vec![path.clone()],
            vec![path.clone()],
            &graph,
            &phase,
            &origins,
            2,
            1.5,
            4
        ),
        vec![path]
    );
}

#[test]
fn a_supported_pair_phase_can_replace_a_redundant_original_slot_within_four_variants() {
    let (graph, path, k) = branched_phase_graph();
    let observed = evidence(&[(path.clone(), 4)]);
    let phase = PhaseIndex::build(&observed, true);
    let origins = PhaseOriginIndex::build(&graph, &observed, k, 700).unwrap();
    assert_eq!(
        path_transition_evidence(&path, &graph, &phase, 2, 1.5).unsupported,
        0
    );
    let original = vec![vec![path[0]], vec![path[1]], vec![path[2]], vec![path[3]]];
    let retained = preserve_original_seed_slots(
        original.clone(),
        vec![path.clone()],
        &graph,
        &phase,
        &origins,
        2,
        1.5,
        4,
    );
    assert_eq!(retained.len(), 4);
    assert_eq!(retained[0], original[0]);
    assert!(retained.contains(&path));
}

#[test]
fn a_local_recovery_unitig_cannot_authorize_unsupported_protected_baseline_joins() {
    let (graph, path, k) = branched_phase_graph();
    let mut observed = EvidenceHypergraph::default();
    observed.add_read(path.clone());
    let options = InferOptions {
        min_len: 1,
        component_flow: true,
        whole_path_witness: true,
        max_path_variants: 4,
        ..InferOptions::default()
    };
    let old = infer(&graph, &observed, k, options).unwrap();
    let strict = HashSet::from([path[2].id]);
    assert!(old
        .transcripts
        .iter()
        .any(|t| t.path.iter().any(|u| strict.contains(&u.id))
            && t.unsupported_ambiguous_transitions > 0));
    let guarded =
        infer_with_recovery_guard(&graph, &observed, k, options, false, &strict, 700).unwrap();
    assert!(guarded
        .transcripts
        .iter()
        .all(|t| !t.path.iter().any(|u| strict.contains(&u.id))
            || t.unsupported_ambiguous_transitions == 0));
    let unguarded = old
        .transcripts
        .iter()
        .filter(|t| !t.path.iter().any(|u| strict.contains(&u.id)))
        .map(|t| &t.sequence)
        .collect::<HashSet<_>>();
    let retained = guarded
        .transcripts
        .iter()
        .map(|t| &t.sequence)
        .collect::<HashSet<_>>();
    assert!(unguarded.is_subset(&retained));
    assert!(guarded
        .transcripts
        .iter()
        .any(|t| t.path.len() == 1 && strict.contains(&t.path[0].id)));
}

#[test]
fn empty_recovery_guards_preserve_metadata_and_unknown_unitigs_are_rejected() {
    let (graph, path, k) = branched_phase_graph();
    let observed = evidence(&[(path, 4)]);
    let options = InferOptions {
        min_len: 1,
        whole_path_witness: true,
        component_flow: true,
        max_path_variants: 4,
        ..InferOptions::default()
    };
    let old = infer(&graph, &observed, k, options).unwrap();
    let empty =
        infer_with_recovery_guard(&graph, &observed, k, options, false, &HashSet::new(), 700)
            .unwrap();
    let fields = |r: &InferenceResult| {
        r.transcripts
            .iter()
            .map(|t| {
                (
                    t.sequence.clone(),
                    t.path.clone(),
                    t.tier.as_str(),
                    t.confidence.to_bits(),
                    t.abundance.to_bits(),
                    t.read_support,
                    t.pair_support,
                    t.long_support,
                    t.unsupported_ambiguous_transitions,
                )
            })
            .collect::<Vec<_>>()
    };
    assert_eq!(fields(&old), fields(&empty));
    for preserve_phase_origins in [false, true] {
        for strict in [
            HashSet::from([graph.store.len()]),
            HashSet::from([0, usize::MAX]),
        ] {
            let error = infer_with_recovery_guard(
                &graph,
                &observed,
                k,
                options,
                preserve_phase_origins,
                &strict,
                700,
            )
            .unwrap_err();
            assert_eq!(
                error.to_string(),
                "recovery guard references an absent unitig"
            );
        }
    }
}

#[test]
fn cached_context_limit_accepts_the_exact_boundary_and_rejects_further_paths() {
    let u = units(6);
    let observed = evidence(&[(u[..4].to_vec(), 2), (vec![u[0], u[1], u[2], u[4]], 2)]);
    let index = index_for(degrees(u.len(), u[1], u[2]), &observed).unwrap();
    index.cache.lock().unwrap().path_tokens = 16_000_000 - 4;
    assert_eq!(
        index.path_sources_bounded(&u[..4], 2, &mut 0).unwrap(),
        vec![0]
    );
    assert_eq!(index.cache.lock().unwrap().path_tokens, 16_000_000);
    // The RC cache hit retains the same bounded storage.
    assert_eq!(
        index
            .path_sources_bounded(&reverse_path(&u[..4]), 2, &mut 0)
            .unwrap(),
        vec![0]
    );
    let another = vec![u[0], u[1], u[2], u[4]];
    let error = index.path_sources_bounded(&another, 2, &mut 0).unwrap_err();
    assert_eq!(
        error.to_string(),
        "phase-origin cached path context bound exceeded"
    );
    assert!(index.check_bounds().is_err());
    // A previously valid cached result cannot be returned as partial success.
    assert!(index.path_sources_bounded(&u[..4], 2, &mut 0).is_err());
}

#[test]
fn cached_association_limit_accepts_the_boundary_and_persists_failure() {
    let u = units(6);
    let observed = evidence(&[(u[..4].to_vec(), 2), (vec![u[0], u[1], u[2], u[4]], 2)]);
    let index = index_for(degrees(u.len(), u[1], u[2]), &observed).unwrap();
    index.cache.lock().unwrap().associations = 128_000_000 - 1;
    assert_eq!(
        index.path_sources_bounded(&u[..4], 2, &mut 0).unwrap(),
        vec![0]
    );
    assert_eq!(index.cache.lock().unwrap().associations, 128_000_000);
    assert_eq!(
        index
            .path_sources_bounded(&reverse_path(&u[..4]), 2, &mut 0)
            .unwrap(),
        vec![0]
    );
    let another = vec![u[0], u[1], u[2], u[4]];
    let error = index.path_sources_bounded(&another, 2, &mut 0).unwrap_err();
    assert_eq!(
        error.to_string(),
        "phase-origin pool compatibility bound exceeded"
    );
    assert!(index.check_bounds().is_err());
    assert!(index.path_sources_bounded(&u[..4], 2, &mut 0).is_err());
}

// These topology controls use explicit Class counts and actual minimum base
// advances. They do not turn repeated Class observations into raw molecules.
fn topology_origin_index(
    lengths: &[usize],
    edges: &[(usize, usize)],
    observations: &[(Vec<OrientedUnitig>, u32, u32, u32)],
    max_fragment: usize,
) -> PhaseOriginIndex {
    let mut degrees = vec![(0, 0); lengths.len() * 2];
    for &(a, b) in edges {
        degrees[a * 2 + 1].1 += 1;
        degrees[b * 2 + 1].0 += 1;
        degrees[b * 2].1 += 1;
        degrees[a * 2].0 += 1;
    }
    let mut observed = EvidenceHypergraph::default();
    for (path, reads, pairs, longs) in observations {
        assert!(path.windows(2).all(|edge| {
            edge[0].forward && edge[1].forward && edges.contains(&(edge[0].id, edge[1].id))
        }));
        observed.add_read(path.clone());
        let class = observed.classes.last_mut().unwrap();
        class.read_support = *reads;
        class.pair_support = *pairs;
        class.long_support = *longs;
    }
    PhaseOriginIndex::from_observations(
        degrees,
        &observed,
        lengths.iter().map(|&len| len > 27).collect(),
        &vec![true; observed.classes.len()],
        lengths.iter().map(|len| len.saturating_sub(27)).collect(),
        27,
        max_fragment,
    )
    .unwrap()
}

#[test]
fn whole_phase_acceptance_uses_pair_class_mass_and_exact_full_overlap_in_both_orientations() {
    let u = units(5);
    let path = vec![u[0], u[1], u[2]];
    let edges = [(0, 1), (3, 1), (1, 2), (1, 4)];
    let index = topology_origin_index(
        &[80, 90, 80, 80, 80],
        &edges,
        &[(path.clone(), 0, 2, 0)],
        700,
    );
    assert!(index.whole_candidate_supported(&path, 2));
    assert!(index.whole_candidate_supported(&reverse_path(&path), 2));
    assert!(!index.whole_candidate_supported(&path, 3));
    let insufficient = topology_origin_index(
        &[80, 90, 80, 80, 80],
        &edges,
        &[(path.clone(), 100, 1, 0)],
        700,
    );
    assert!(!insufficient.path_keys(&path, 2).is_empty());
    assert!(!insufficient.whole_candidate_supported(&path, 2));
    let conflicting = topology_origin_index(
        &[80, 90, 80, 80, 80],
        &edges,
        &[(vec![u[3], u[1], u[2]], 0, 8, 0)],
        700,
    );
    assert!(!conflicting.whole_candidate_supported(&path, 2));
}

#[test]
fn minimum_marker_span_uses_materialized_interior_bases_and_the_explicit_fragment_limit() {
    let u = units(5);
    let path = vec![u[0], u[1], u[2]];
    let edges = [(0, 1), (3, 1), (1, 2), (1, 4)];
    // The endpoints may be long; only the necessary incoming/outgoing marker
    // bases plus the whole intervening context determine this lower bound.
    let exact = topology_origin_index(
        &[2000, 698, 2000, 80, 80],
        &edges,
        &[(path.clone(), 0, 2, 0)],
        700,
    );
    assert_eq!(exact.minimum_marker_span(&path), Some(700));
    assert!(exact.whole_candidate_supported(&path, 2));
    let over = topology_origin_index(
        &[2000, 699, 2000, 80, 80],
        &edges,
        &[(path.clone(), 0, 2, 0)],
        700,
    );
    assert_eq!(over.minimum_marker_span(&path), Some(701));
    assert!(!over.whole_candidate_supported(&path, 2));
    let bridge_limit = topology_origin_index(
        &[2000, 699, 2000, 80, 80],
        &edges,
        &[(path.clone(), 0, 2, 0)],
        1000,
    );
    assert!(bridge_limit.whole_candidate_supported(&path, 2));
    // Long-read support is an observation of the context, not a short-pair span.
    let long = topology_origin_index(
        &[2000, 1100, 2000, 80, 80],
        &edges,
        &[(path.clone(), 0, 0, 1)],
        700,
    );
    assert!(long.whole_candidate_supported(&path, 2));
}

#[test]
fn a_short_footprint_cannot_credit_a_pair_class_whose_full_interior_exceeds_fragment_span() {
    let u = units(7);
    let source = u[..5].to_vec();
    let path = u[2..5].to_vec();
    let edges = [(0, 1), (1, 2), (2, 3), (5, 3), (3, 4), (3, 6)];
    let index = topology_origin_index(
        &[80, 1100, 80, 80, 80, 80, 80],
        &edges,
        &[(source, 0, 8, 0)],
        700,
    );
    assert!(index.minimum_marker_span(&path).unwrap() < 700);
    assert!(!index.whole_candidate_supported(&path, 2));
    assert!(index.source_paths.is_empty());
}

#[test]
fn adjacent_informative_edges_preserve_identity_beyond_the_nearest_merge_context() {
    let u = units(10);
    let path = u[..6].to_vec();
    let edges = [
        (0, 1),
        (6, 1),
        (1, 2),
        (1, 7),
        (2, 3),
        (8, 3),
        (3, 4),
        (9, 4),
        (4, 5),
    ];
    let index = topology_origin_index(
        &[80; 10],
        &edges,
        &[(u[..3].to_vec(), 0, 2, 0), (u[3..6].to_vec(), 0, 2, 0)],
        700,
    );
    // The early merge/fork phase is supported in both orientations; later
    // incoming choices have never co-occurred in a compatible source Class.
    assert!(!index.path_keys(&path, 2).is_empty());
    assert!(!index.whole_candidate_supported(&path, 2));
    let complete = topology_origin_index(&[80; 10], &edges, &[(path.clone(), 0, 2, 0)], 700);
    assert!(complete.whole_candidate_supported(&path, 2));
}

#[test]
fn whole_phase_does_not_skip_missing_boundary_markers_or_over_64_token_windows() {
    let u = units(72);
    let mut edges = (0..69).map(|i| (i, i + 1)).collect::<Vec<_>>();
    edges.extend([(70, 1), (2, 71), (67, 71)]);
    let index = topology_origin_index(
        &[40; 72],
        &edges,
        &[(u[..4].to_vec(), 0, 4, 0), (u[..70].to_vec(), 0, 4, 0)],
        700,
    );
    assert!(!index.path_keys(&u[..70], 2).is_empty());
    assert!(index.required_windows(&u[..70]).contains(&None));
    assert!(!index.whole_candidate_supported(&u[..70], 2));
    let boundary = vec![u[1], u[2], u[3]];
    assert!(index.required_windows(&boundary).contains(&None));
    assert!(!index.whole_candidate_supported(&boundary, 2));
}

#[test]
fn component_admission_keeps_the_old_objective_without_inspecting_phase_sources() {
    let (graph, path, k) = branched_phase_graph();
    let observed = evidence(&[(path.clone(), 4)]);
    let mut phase = PhaseIndex::build(&observed, true);
    let origins = Arc::new(PhaseOriginIndex::build(&graph, &observed, k, 700).unwrap());
    origins.cache.lock().unwrap().inspections = 500_000_000;
    phase.origins = Some(Arc::clone(&origins));
    let original_phase = phase.without_origins();
    let candidate = Candidate {
        path: path.into(),
        safe: false,
        evidence_supported: true,
        confidence_base: 2.0,
        read_support: 0,
        pair_support: 2,
        long_support: 0,
    };
    let options = InferOptions {
        min_len: 1,
        component_flow_max_non_dominant: usize::MAX,
        component_flow_max_unsupported: usize::MAX,
        component_flow_min_coverage: 0.0,
        ..InferOptions::default()
    };
    let old = select_component_flow_candidates(
        vec![candidate.clone()],
        &[],
        &graph,
        &original_phase,
        k,
        options,
    )
    .unwrap();
    let new =
        select_component_flow_candidates(vec![candidate], &[], &graph, &phase, k, options).unwrap();
    assert!(!old.is_empty());
    assert_eq!(
        old.iter().map(|c| &c.path).collect::<Vec<_>>(),
        new.iter().map(|c| &c.path).collect::<Vec<_>>()
    );
    let cache = origins.cache.lock().unwrap();
    assert_eq!(cache.inspections, 500_000_000);
    assert!(cache.contexts.is_empty() && cache.whole_paths.is_empty());
}

#[test]
fn phase_entrypoints_reject_an_unknown_physical_fragment_bound_before_indexing() {
    let (graph, path, k) = branched_phase_graph();
    let observed = evidence(&[(path, 4)]);
    let options = InferOptions {
        whole_path_witness: true,
        component_flow: true,
        max_path_variants: 4,
        ..InferOptions::default()
    };
    let error = infer_with_phase_origin_preservation(&graph, &observed, k, options, 0).unwrap_err();
    assert_eq!(
        error.to_string(),
        "phase-origin fragment limit must be positive"
    );
    let error = infer_with_recovery_guard(&graph, &observed, k, options, true, &HashSet::new(), 0)
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "phase-origin fragment limit must be positive"
    );
    assert!(
        infer_with_recovery_guard(&graph, &observed, k, options, false, &HashSet::new(), 0).is_ok()
    );
}

#[test]
fn short_transition_support_cannot_displace_old_slots_when_whole_phase_is_unresolved() {
    let (graph, path, k) = branched_phase_graph();
    let mut observed = evidence(&[(path[1..].to_vec(), 4)]);
    for _ in 0..4 {
        observed.add_read(path.clone());
    }
    let phase = PhaseIndex::build(&observed, true);
    let origins = PhaseOriginIndex::build(&graph, &observed, k, 700).unwrap();
    assert_eq!(
        path_transition_evidence(&path, &graph, &phase, 2, 1.5).unsupported,
        0
    );
    assert!(!origins.path_keys(&path, 2).is_empty());
    assert!(!origins.whole_candidate_supported(&path, 2));
    let original = path.iter().map(|&u| vec![u]).collect::<Vec<_>>();
    assert_eq!(
        preserve_original_seed_slots(
            original.clone(),
            vec![path],
            &graph,
            &phase,
            &origins,
            2,
            1.5,
            4
        ),
        original
    );
}

#[test]
fn incomplete_whole_candidate_inspection_invalidates_earlier_cached_acceptance() {
    let u = units(5);
    let path = vec![u[0], u[1], u[2]];
    let edges = [(0, 1), (0, 3), (3, 1), (1, 2), (1, 4)];
    let index = topology_origin_index(
        &[80; 5],
        &edges,
        &[
            (path.clone(), 0, 2, 0),
            (vec![u[0], u[3], u[1], u[4]], 0, 2, 0),
        ],
        700,
    );
    assert!(index.whole_candidate_support_result(&path, 2).unwrap());
    index.cache.lock().unwrap().inspections = 500_000_000;
    let error = index
        .whole_candidate_support_result(&[u[3], u[1], u[4]], 2)
        .unwrap_err();
    assert_eq!(
        error.to_string(),
        "phase-origin pool inspection bound exceeded"
    );
    assert!(index.check_bounds().is_err());
    assert!(index
        .whole_candidate_support_result(&reverse_path(&path), 2)
        .is_err());
}

#[test]
fn context_projection_has_exact_original_class_sets_weights_and_occurrence_or_semantics() {
    let u = units(20);
    let observed = evidence(&[
        (u[..6].to_vec(), 4),
        (vec![u[6], u[1], u[2], u[3], u[4], u[7]], 6),
        (vec![u[8], u[9], u[1], u[2], u[3], u[4], u[10], u[11]], 8),
        ([u[..6].to_vec(), vec![u[12]], u[..6].to_vec()].concat(), 4),
    ]);
    let index = index_for(degrees(u.len(), u[2], u[3]), &observed).unwrap();
    let key = index.keys[canonical_path(vec![u[1], u[2], u[3], u[4]]).as_slice()];
    let mut cases = vec![
        vec![u[1], u[2], u[3], u[4]],
        u[..6].to_vec(),
        vec![u[6], u[1], u[2], u[3], u[4], u[7]],
        vec![u[8], u[9], u[1], u[2], u[3], u[4], u[10], u[11]],
        vec![u[19], u[0], u[1], u[2], u[3], u[4], u[5], u[18]],
    ];
    cases.push(
        [
            u[..6].to_vec(),
            vec![u[12], u[6]],
            vec![u[1], u[2], u[3], u[4], u[7]],
        ]
        .concat(),
    );
    for base in cases.clone() {
        for remove_left in 0..=2 {
            for remove_right in 0..=2 {
                if base.len() > remove_left + remove_right + 4 {
                    cases.push(base[remove_left..base.len() - remove_right].to_vec());
                }
            }
        }
    }
    for mut path in cases {
        for reverse in [false, true] {
            if reverse {
                path = reverse_path(&path);
            }
            let expected = index.sources[key]
                .iter()
                .copied()
                .filter(|&source| index.source_matches_origin(&path, source, key))
                .collect::<Vec<_>>();
            let mut cache = index.cache.lock().unwrap();
            let actual = index.match_key(&path, key, &mut cache).unwrap();
            assert_eq!(&*actual.sources, expected.as_slice(), "{path:?}");
            assert_eq!(
                actual.support,
                expected.iter().map(|&id| index.weights[id]).sum::<u32>()
            );
        }
    }
}

#[test]
fn changes_outside_all_observed_class_overlap_reuse_the_same_allocation_and_checks() {
    let u = units(12);
    let observed = evidence(&[(u[..6].to_vec(), 4)]);
    let index = index_for(degrees(u.len(), u[2], u[3]), &observed).unwrap();
    let key = index.keys[canonical_path(u[1..5].to_vec()).as_slice()];
    let a = [vec![u[7]], u[..6].to_vec(), vec![u[8]]].concat();
    let b = [vec![u[9]], u[..6].to_vec(), vec![u[10], u[11]]].concat();
    let mut cache = index.cache.lock().unwrap();
    let first = index.match_key(&a, key, &mut cache).unwrap();
    let tokens = cache.path_tokens;
    let checks = cache.inspections;
    let retained = cache.associations;
    let next = index.match_key(&b, key, &mut cache).unwrap();
    assert!(Arc::ptr_eq(&first, &next));
    assert_eq!(
        (cache.path_tokens, cache.inspections, cache.associations),
        (tokens, checks, retained)
    );
    let rev = index.match_key(&reverse_path(&b), key, &mut cache).unwrap();
    assert!(Arc::ptr_eq(&first, &rev));
    assert_eq!(cache.inspections, checks);
    let changed = [vec![u[9], u[6]], u[1..6].to_vec(), vec![u[11]]].concat();
    let conflicting = index.match_key(&changed, key, &mut cache).unwrap();
    assert!(conflicting.sources.is_empty());
    // A different candidate reuses the exact same already-constructed Class
    // interval. Its numeric root query is distinct; material work is not.
    assert_eq!(cache.inspections, checks);
    assert_eq!(cache.root_equalities, 2);
}

#[test]
fn an_earlier_rc_origin_cannot_vote_for_a_conflicting_new_ending_choice() {
    let u = units(9);
    let seed = vec![
        u[4].reverse(),
        u[3].reverse(),
        u[2].reverse(),
        u[1].reverse(),
        u[0].reverse(),
        u[5],
        u[1],
        u[2],
    ];
    assert!(!seed.contains(&u[3]));
    for compatible in [false, true] {
        let source = vec![if compatible { u[5] } else { u[0] }, u[1], u[2], u[3], u[4]];
        let mut observed = evidence(&[(source, 4)]);
        for _ in 0..8 {
            observed.add_read(vec![u[0].reverse(), u[5], u[1], u[2], u[8]]);
        }
        let phase = phase_with_origins(&observed, degrees(u.len(), u[2], u[2]));
        let origins = phase.origins.as_ref().unwrap();
        let ending = [seed.clone(), vec![u[3]]].concat();
        let start = seed.len() - 2;
        let key = origins.keys[canonical_path(ending[start..].to_vec()).as_slice()];
        assert!(origins
            .required_windows(&ending)
            .contains(&Some((start, ending.len()))));
        // The r3 any-occurrence contract credits the earlier RC origin even
        // in the conflicting case; this is the intentional correction delta.
        assert!(origins.key_support_result(&ending, key).unwrap() >= 2);
        assert_eq!(
            origins
                .ending_support_result(&ending, start, ending.len(), key, 2)
                .unwrap(),
            if compatible { 4 } else { 0 }
        );
        let old = phase.without_origins();
        assert_eq!(
            supported_right_choices(&seed, &[u[3], u[8]], &old, 2, f64::INFINITY),
            vec![(u[8], 8)]
        );
        let expected = if compatible {
            vec![(u[8], 8), (u[3], 4)]
        } else {
            vec![(u[8], 8)]
        };
        assert_eq!(
            supported_right_choices(&seed, &[u[3], u[8]], &phase, 2, f64::INFINITY),
            expected
        );
        assert_eq!(
            supported_left_choices(
                &reverse_path(&seed),
                &[u[3].reverse(), u[8].reverse()],
                &phase,
                2,
                f64::INFINITY
            ),
            expected
                .iter()
                .map(|&(node, count)| (node.reverse(), count))
                .collect::<Vec<_>>()
        );
    }
}

#[test]
fn local_required_phase_can_combine_two_pair_classes_but_not_read_votes_with_one_pair() {
    let u = units(7);
    let seed = u[..3].to_vec();
    let ending = u[..4].to_vec();
    let edge_degrees = degrees(u.len(), u[2], u[2]);
    let observed = evidence(&[(u[..4].to_vec(), 2), (u[1..5].to_vec(), 2)]);
    let index = index_for(edge_degrees.clone(), &observed).unwrap();
    let key = index.keys[canonical_path(u[1..4].to_vec()).as_slice()];
    assert!(index.required_windows(&ending).contains(&Some((1, 4))));
    assert_eq!(
        index.ending_support_result(&ending, 1, 4, key, 2).unwrap(),
        4
    );
    assert_eq!(
        index.augment_choices(vec![(u[6], 8)], &seed, &[u[3], u[6]], 2, f64::INFINITY),
        vec![(u[6], 8), (u[3], 4)]
    );
    let mut one = EvidenceHypergraph::default();
    one.add_read(u[..4].to_vec());
    one.classes[0].pair_support = 1;
    one.classes[0].read_support = 100;
    let one = index_for(edge_degrees, &one).unwrap();
    let key = one.keys[canonical_path(u[1..4].to_vec()).as_slice()];
    assert_eq!(one.key_support_result(&ending, key).unwrap(), 102);
    assert_eq!(one.ending_support_result(&ending, 1, 4, key, 2).unwrap(), 0);
    assert_eq!(
        one.augment_choices(vec![(u[6], 8)], &seed, &[u[3], u[6]], 2, f64::INFINITY),
        vec![(u[6], 8)]
    );
}

#[test]
fn distinct_local_contexts_share_source_sets_and_class_roots_but_charge_each_identity_query() {
    let u = units(20);
    let observed = evidence(&[
        (u[1..5].to_vec(), 4),
        (vec![u[6], u[7], u[1], u[2], u[3], u[4], u[9]], 4),
    ]);
    let index = index_for(degrees(u.len(), u[2], u[3]), &observed).unwrap();
    let key = index.keys[canonical_path(u[1..5].to_vec()).as_slice()];
    let a = vec![u[10], u[11], u[1], u[2], u[3], u[4], u[12]];
    let b = vec![u[13], u[14], u[1], u[2], u[3], u[4], u[15]];
    let mut cache = index.cache.lock().unwrap();
    let first = index.match_key(&a, key, &mut cache).unwrap();
    let second = index.match_key(&b, key, &mut cache).unwrap();
    assert_eq!(&*first.sources, &[0]);
    assert!(Arc::ptr_eq(&first, &second));
    assert_eq!(cache.contexts.len(), 2);
    assert_eq!(cache.source_sets.len(), 1);
    assert_eq!(cache.associations, 1);
    assert_eq!(cache.overlap_inspections, 1);
    assert_eq!(cache.inspections, index.anchor_inspections + 1);
    assert_eq!(cache.root_equalities, 2);
    assert_eq!(cache.source_clip_hits, 1);
}

#[test]
fn live_path_key_reference_limit_releases_summaries_without_resetting_source_work() {
    let u = units(6);
    let observed = evidence(&[(u[..4].to_vec(), 2), (vec![u[0], u[1], u[2], u[4]], 2)]);
    let index = index_for(degrees(u.len(), u[1], u[2]), &observed).unwrap();
    let (held, _) = index.matched_origins(&u[..4]).unwrap();
    assert_eq!(index.summary_refs.load(AtomicOrdering::Relaxed), 1);
    let clone = Arc::clone(&held);
    drop(held);
    assert_eq!(index.summary_refs.load(AtomicOrdering::Relaxed), 1);
    drop(clone);
    assert_eq!(index.summary_refs.load(AtomicOrdering::Relaxed), 0);
    let checks = index.cache.lock().unwrap().inspections;
    let (again, work) = index.matched_origins(&reverse_path(&u[..4])).unwrap();
    assert_eq!(work, 0);
    assert_eq!(index.cache.lock().unwrap().inspections, checks);
    drop(again);
    let memo = index.cache.lock().unwrap().memo_references;
    index
        .summary_refs
        .store(32_000_000 - memo - 1, AtomicOrdering::Relaxed);
    let (held, _) = index.matched_origins(&u[..4]).unwrap();
    assert_eq!(
        index.summary_refs.load(AtomicOrdering::Relaxed) + memo,
        32_000_000
    );
    let err = index
        .matched_origins(&[u[0], u[1], u[2], u[4]])
        .err()
        .unwrap();
    assert_eq!(
        err.to_string(),
        "phase-origin cached path-key reference bound exceeded"
    );
    assert!(index.check_bounds().is_err());
    assert!(index.matched_origins(&u[..4]).is_err());
    drop(held);
    assert_eq!(
        index.summary_refs.load(AtomicOrdering::Relaxed) + memo,
        32_000_000 - 1
    );
}

#[test]
fn repeated_identical_occurrence_sets_share_one_arc_without_union_scratch() {
    let shared = Arc::new(PhaseCompatibleSources {
        sources: vec![1, 3, 5].into(),
        support: 9,
    });
    let union = collect_phase_source_union((0..10000).map(|_| Ok(Arc::clone(&shared)))).unwrap();
    match union {
        PhaseSourceUnion::Shared(actual) => assert!(Arc::ptr_eq(&shared, &actual)),
        PhaseSourceUnion::Sorted(_) => panic!("unnecessary repeated-ID scratch"),
    }
}

#[test]
fn distinct_overlapping_occurrence_sets_union_sorted_ids_once_and_preserve_weights() {
    let a = Arc::new(PhaseCompatibleSources {
        sources: vec![0, 2, 4].into(),
        support: 10,
    });
    let b = Arc::new(PhaseCompatibleSources {
        sources: vec![2, 3, 4].into(),
        support: 20,
    });
    let union = collect_phase_source_union(
        (0..10000).map(|i| Ok(Arc::clone(if i % 2 == 0 { &a } else { &b }))),
    )
    .unwrap();
    match union {
        PhaseSourceUnion::Sorted(ids) => {
            assert_eq!(ids, vec![0, 2, 3, 4]);
            let weights = [1u32, 8, 2, 3, 4];
            assert_eq!(ids.iter().map(|&id| weights[id]).sum::<u32>(), 10);
        }
        PhaseSourceUnion::Shared(_) => panic!("distinct source sets need exact union"),
    }
}

#[test]
fn distinct_origin_keys_and_whole_gate_share_identical_tokens_without_sharing_votes() {
    let u = units(6);
    let observed = evidence(&[(u.to_vec(), 4)]);
    let mut topology = vec![(1, 1); u.len() * 2];
    for id in [1usize, 3] {
        topology[id * 2 + 1] = (2, 2);
        topology[id * 2] = (2, 2);
    }
    let index = index_for(topology, &observed).unwrap();
    let (matches, _) = index.matched_origins(&u).unwrap();
    assert!(matches.len() >= 2);
    assert!(matches
        .iter()
        .all(|m| m.sources.as_ref() == [0] && m.support == 4));
    drop(matches);
    let before = index.cache.lock().unwrap().inspections;
    assert!(index.whole_candidate_support_result(&u, 2).unwrap());
    assert!(index
        .whole_candidate_support_result(&reverse_path(&u), 2)
        .unwrap());
    let cache = index.cache.lock().unwrap();
    assert!(cache.contexts.len() >= 2);
    assert_eq!(cache.token_leaves.len(), u.len());
    assert_eq!(cache.path_tokens, u.len());
    let shared = *cache.token_branches.values().max().unwrap();
    assert!(cache.contexts.keys().all(|key| key.context == shared));
    assert!(cache.whole_paths.keys().all(|(path, _)| *path == shared));
    assert_eq!(cache.inspections, before);
}

#[test]
fn identical_token_interning_at_limit_is_allowed_but_new_tokens_fail_persistently() {
    let u = units(6);
    let index = index_for(
        degrees(u.len(), u[1], u[2]),
        &evidence(&[(u[..4].to_vec(), 2)]),
    )
    .unwrap();
    let mut cache = index.cache.lock().unwrap();
    cache.path_tokens = 16_000_000 - 4;
    let a = index.intern_context(&u[..4], &mut cache).unwrap();
    assert_eq!(cache.path_tokens, 16_000_000);
    let same = index.intern_context(&u[..4], &mut cache).unwrap();
    assert_eq!(a, same);
    assert_eq!(cache.token_leaves.len(), 4);
    let before = cache.path_tokens;
    assert_eq!(
        index
            .intern_context(&u[1..5], &mut cache)
            .unwrap_err()
            .to_string(),
        "phase-origin cached path context bound exceeded"
    );
    assert_eq!(cache.token_leaves.len(), 4);
    assert_eq!(cache.path_tokens, before);
    assert!(index.intern_context(&u[..4], &mut cache).is_err());
    drop(cache);
    assert!(index.check_bounds().is_err());
}

#[test]
fn cached_metadata_and_live_summaries_share_the_reference_limit_before_publication() {
    let u = units(6);
    let index = index_for(
        degrees(u.len(), u[1], u[2]),
        &evidence(&[(u[..4].to_vec(), 2)]),
    )
    .unwrap();
    let key = index.keys[canonical_path(u[..4].to_vec()).as_slice()];
    let mut cache = index.cache.lock().unwrap();
    cache.memo_references = 32_000_000 - 8;
    index
        .match_occurrence(&u[..4], 0, 4, key, &mut cache)
        .unwrap();
    assert_eq!(cache.memo_references, 32_000_000 - 1);
    let checks = cache.inspections;
    drop(cache);
    let (held, _) = index.matched_origins(&u[..4]).unwrap();
    assert_eq!(index.summary_refs.load(AtomicOrdering::Relaxed), 1);
    let mut cache = index.cache.lock().unwrap();
    assert_eq!(
        cache.memo_references + index.summary_refs.load(AtomicOrdering::Relaxed),
        32_000_000
    );
    // An existing concrete match does not allocate another metadata reference.
    index
        .match_occurrence(&u[..4], 0, 4, key, &mut cache)
        .unwrap();
    assert_eq!(cache.inspections, checks);
    let before = (
        cache.contexts.len(),
        cache.whole_paths.len(),
        cache.path_tokens,
        cache.memo_references,
    );
    drop(cache);
    assert_eq!(
        index
            .whole_candidate_support_result(&u[..4], 2)
            .unwrap_err()
            .to_string(),
        "phase-origin cached path-key reference bound exceeded"
    );
    let cache = index.cache.lock().unwrap();
    assert_eq!(
        (
            cache.contexts.len(),
            cache.whole_paths.len(),
            cache.path_tokens,
            cache.memo_references
        ),
        before
    );
    drop(cache);
    drop(held);
    assert_eq!(index.summary_refs.load(AtomicOrdering::Relaxed), 0);
    assert!(index.check_bounds().is_err());
}

#[test]
fn balanced_rope_roots_are_exact_token_strings_across_lengths_and_orientations() {
    let u = units(4);
    let index = index_for(degrees(u.len(), u[1], u[2]), &evidence(&[(u.to_vec(), 2)])).unwrap();
    let initial_refs = index.cache.lock().unwrap().memo_references;
    let alphabet = [u[0], u[1], u[0].reverse()];
    let mut roots = HashMap::<usize, Vec<OrientedUnitig>>::new();
    let mut cache = index.cache.lock().unwrap();
    for length in 0..=8usize {
        for mut number in 0..3usize.pow(length as u32) {
            let path = (0..length)
                .map(|_| {
                    let token = alphabet[number % 3];
                    number /= 3;
                    token
                })
                .collect::<Vec<_>>();
            let root = index.intern_context(&path, &mut cache).unwrap();
            if let Some(previous) = roots.insert(root, path.clone()) {
                assert_eq!(previous, path, "distinct strings must never share a root");
            }
            assert_eq!(index.intern_context(&path, &mut cache).unwrap(), root);
        }
    }
    assert_eq!(roots.len(), (0..=8).map(|n| 3usize.pow(n)).sum::<usize>());
    assert_eq!(cache.path_tokens, alphabet.len());
    assert_eq!(
        cache.memo_references,
        initial_refs + cache.token_branches.len() * 2
    );
    assert_eq!(
        cache.token_nodes,
        cache.token_leaves.len() + cache.token_branches.len()
    );
}

#[test]
fn shared_rope_leaves_cannot_bypass_the_joint_child_reference_bound() {
    let u = units(4);
    let index = index_for(degrees(u.len(), u[1], u[2]), &evidence(&[(u.to_vec(), 2)])).unwrap();
    let mut cache = index.cache.lock().unwrap();
    for token in &u {
        index.intern_context(&[*token], &mut cache).unwrap();
    }
    cache.memo_references = 32_000_000 - 2;
    let root = index.intern_context(&u[..2], &mut cache).unwrap();
    assert_eq!(cache.memo_references, 32_000_000);
    assert_eq!(index.intern_context(&u[..2], &mut cache).unwrap(), root);
    let before = (
        cache.token_branches.len(),
        cache.memo_references,
        cache.path_tokens,
    );
    assert_eq!(
        index
            .intern_context(&u[1..3], &mut cache)
            .unwrap_err()
            .to_string(),
        "phase-origin cached path-key reference bound exceeded"
    );
    assert_eq!(
        (
            cache.token_branches.len(),
            cache.memo_references,
            cache.path_tokens
        ),
        before
    );
    assert!(index.intern_context(&u[..2], &mut cache).is_err());
    drop(cache);
    assert!(index.check_bounds().is_err());
}

#[test]
fn a_source_memo_cannot_consume_the_reserved_projection_publication_slot() {
    let u = units(4);
    let index = index_for(degrees(u.len(), u[1], u[1]), &evidence(&[(u.to_vec(), 2)])).unwrap();
    let key = index.keys[canonical_path(u[..3].to_vec()).as_slice()];
    let mut cache = index.cache.lock().unwrap();
    index.intern_context(&u, &mut cache).unwrap();
    cache.memo_references = 32_000_000 - 1;
    let checks = cache.inspections;
    assert_eq!(
        index
            .match_occurrence(&u, 0, 3, key, &mut cache)
            .err()
            .unwrap()
            .to_string(),
        "phase-origin cached path-key reference bound exceeded"
    );
    assert_eq!(cache.memo_references, 32_000_000);
    assert_eq!(cache.source_clips.len(), 1);
    assert!(cache.contexts.is_empty());
    assert!(cache.source_sets.is_empty());
    assert_eq!(cache.inspections, checks + 1);
    drop(cache);
    assert!(index.check_bounds().is_err());
}

#[test]
fn aligned_overlap_identity_keeps_class_orientation_source_clip_and_exact_length() {
    let u = units(5);
    let pal = vec![u[0], u[1], u[1].reverse(), u[0].reverse()];
    let a = [vec![u[2]], pal.clone(), vec![u[3]]].concat();
    let b = [vec![u[4]], pal.clone(), vec![u[3]]].concat();
    let index = index_for(
        degrees(u.len(), u[1], u[1].reverse()),
        &evidence(&[(a.clone(), 2), (b, 2)]),
    )
    .unwrap();
    let requests = vec![
        (0, false, 0, a[..5].to_vec(), true),
        (0, true, 0, a[..5].to_vec(), false),
        (1, false, 0, a[..5].to_vec(), false),
        (0, false, 1, pal.clone(), true),
        (0, false, 0, pal.clone(), false),
        (0, true, 1, pal.clone(), true),
        (0, false, 0, a[..3].to_vec(), true),
    ];
    let mut cache = index.cache.lock().unwrap();
    let before = cache.inspections;
    for (source, reverse, start, path, expected) in &requests {
        assert_eq!(
            index
                .aligned_overlap_result(*source, *reverse, *start, path, &mut cache)
                .unwrap(),
            *expected
        );
    }
    assert_eq!(cache.source_clips.len(), requests.len());
    assert_eq!(cache.inspections - before, requests.len());
    let checked = cache.inspections;
    for (source, reverse, start, path, expected) in &requests {
        assert_eq!(
            index
                .aligned_overlap_result(*source, *reverse, *start, path, &mut cache)
                .unwrap(),
            *expected
        );
    }
    assert_eq!(cache.inspections, checked);
    cache.inspections = 500_000_000;
    assert_eq!(
        index
            .aligned_overlap_result(0, false, 0, &a[..5], &mut cache)
            .unwrap(),
        true
    );
    assert!(index
        .aligned_overlap_result(0, false, 2, &pal[..2], &mut cache)
        .is_err());
    assert_eq!(cache.source_clips.len(), requests.len());
    assert!(index
        .aligned_overlap_result(0, false, 0, &a[..5], &mut cache)
        .is_err());
}

#[test]
fn repeated_palindromic_source_anchors_and_reverse_clipping_match_the_full_class_oracle() {
    let u = units(5);
    let pal = vec![u[0], u[1], u[1].reverse(), u[0].reverse()];
    let source = [vec![u[2]], pal.clone(), vec![u[3]], pal.clone(), vec![u[4]]].concat();
    let index = index_for(
        degrees(u.len(), u[1], u[1].reverse()),
        &evidence(&[(source.clone(), 4)]),
    )
    .unwrap();
    let key = index.keys[pal.as_slice()];
    let placements = &index.source_placements[key][0];
    assert_eq!(placements.len(), 4);
    let candidates = vec![
        source.clone(),
        source[..5].to_vec(),
        source[5..].to_vec(),
        reverse_path(&source),
        pal.clone(),
    ];
    let mut cache = index.cache.lock().unwrap();
    for candidate in &candidates {
        for (start, window) in candidate
            .windows(pal.len())
            .enumerate()
            .filter(|(_, w)| *w == pal.as_slice())
        {
            let expected = index.source_matches_at(candidate, start, start + window.len(), 0);
            assert_eq!(
                index
                    .source_overlap_result(candidate, start, key, 0, placements, &mut cache)
                    .unwrap(),
                expected
            );
        }
    }
    let checked = cache.inspections;
    for candidate in &candidates {
        for (start, window) in candidate
            .windows(pal.len())
            .enumerate()
            .filter(|(_, w)| *w == pal.as_slice())
        {
            assert_eq!(
                index
                    .source_overlap_result(candidate, start, key, 0, placements, &mut cache)
                    .unwrap(),
                index.source_matches_at(candidate, start, start + window.len(), 0)
            );
        }
    }
    assert_eq!(cache.inspections, checked);
}

#[test]
fn indexed_whole_class_anchor_is_a_cached_equality_and_never_bypasses_persistent_failure() {
    let u = units(4);
    let index = index_for(degrees(u.len(), u[1], u[2]), &evidence(&[(u.to_vec(), 2)])).unwrap();
    let key = index.keys[canonical_path(u.to_vec()).as_slice()];
    let placements = &index.source_placements[key][0];
    let mut cache = index.cache.lock().unwrap();
    let before = cache.inspections;
    assert!(index
        .source_overlap_result(&u, 0, key, 0, placements, &mut cache)
        .unwrap());
    assert_eq!(cache.inspections, before);
    assert!(index.source_matches_at(&u, 0, u.len(), 0));
    assert!(index
        .source_overlap_result(&u, 0, key, 0, &[], &mut cache)
        .is_err());
    cache.failed = Some("phase-origin pool inspection bound exceeded");
    assert!(index
        .source_overlap_result(&u, 0, key, 0, placements, &mut cache)
        .is_err());
}

#[test]
fn length_grouped_source_dictionary_preserves_every_original_posting_occurrence_and_horizon() {
    let u = units(10);
    let paths = vec![
        (u[..8].to_vec(), 4),
        ([u[..5].to_vec(), vec![u[8]], u[..5].to_vec()].concat(), 4),
        ([vec![u[9]], u[..8].to_vec()].concat(), 2),
    ];
    let observed = evidence(&paths);
    let mut topology = vec![(1, 1); u.len() * 2];
    for i in [1usize, 3, 5] {
        topology[i * 2 + 1] = (2, 2);
        topology[i * 2] = (2, 2);
    }
    let index = index_for(topology, &observed).unwrap();
    assert!(index.key_paths.len() > 2);
    for (key, origin) in index.key_paths.iter().enumerate() {
        assert!(index.sources[key].windows(2).all(|pair| pair[0] < pair[1]));
        let mut horizon = (0, 0);
        for (&source, placements) in index.sources[key].iter().zip(&index.source_placements[key]) {
            let path = &index.source_paths[&source];
            let mut expected = Vec::new();
            for (reverse, candidate) in [(false, path.to_vec()), (true, reverse_path(path))] {
                for (start, window) in candidate.windows(origin.len()).enumerate() {
                    if window == origin.as_ref() {
                        expected.push((reverse, start));
                        horizon.0 = horizon.0.max(start);
                        horizon.1 = horizon.1.max(candidate.len() - start - origin.len());
                    }
                }
            }
            assert_eq!(
                placements
                    .iter()
                    .map(|p| (p.reverse, p.start))
                    .collect::<Vec<_>>(),
                expected
            );
        }
        assert_eq!(index.horizons[key], horizon);
    }
    let cache = index.cache.lock().unwrap();
    let unique = index
        .source_placements
        .iter()
        .flat_map(|row| row.iter().map(|p| p.as_ref()))
        .collect::<HashSet<_>>();
    let source_refs = index.key_paths.len()
        + index.sources.iter().map(|row| row.len() * 2).sum::<usize>()
        + unique.iter().map(|p| p.len()).sum::<usize>();
    assert_eq!(cache.memo_references, source_refs);
    assert_eq!(cache.inspections, index.anchor_inspections);
}

#[test]
fn source_position_arrays_share_exact_contents_without_merging_class_key_membership() {
    let u = units(8);
    let observed = evidence(&[(u[..4].to_vec(), 2), (u[4..].to_vec(), 3)]);
    let mut topology = vec![(1, 1); u.len() * 2];
    for offset in [0, 4] {
        topology[(offset + 1) * 2 + 1] = (2, 1);
        topology[(offset + 2) * 2 + 1] = (1, 2);
    }
    let index = index_for(topology, &observed).unwrap();
    assert_eq!(index.key_paths.len(), 2);
    assert_eq!(index.sources.iter().map(|r| r.len()).sum::<usize>(), 2);
    assert!(Arc::ptr_eq(
        &index.source_placements[0][0],
        &index.source_placements[1][0]
    ));
    assert_eq!(index.sources[0], vec![0]);
    assert_eq!(index.sources[1], vec![1]);
    assert_eq!(index.support, vec![2, 3]);
    let cache = index.cache.lock().unwrap();
    assert_eq!(
        cache.memo_references,
        2 + 4 + index.source_placements[0][0].len()
    );
}

#[test]
fn position_interner_keeps_orientation_order_and_checks_live_scratch_before_publication() {
    let a = PhaseSourcePlacement {
        reverse: false,
        start: 4,
    };
    let b = PhaseSourcePlacement {
        reverse: true,
        start: 4,
    };
    let mut sets = HashSet::new();
    let mut retained = 0;
    let first = intern_phase_source_placements(vec![a, b], &mut sets, &mut retained, 2).unwrap();
    assert_eq!(retained, 3);
    assert_eq!(sets.len(), 1);
    let same = intern_phase_source_placements(vec![a, b], &mut sets, &mut retained, 2).unwrap();
    assert!(Arc::ptr_eq(&first, &same));
    assert_eq!(retained, 3);
    let reversed = intern_phase_source_placements(vec![b, a], &mut sets, &mut retained, 2).unwrap();
    assert!(!Arc::ptr_eq(&first, &reversed));
    assert_eq!(retained, 6);
    retained = 32_000_000 - 2;
    let same = intern_phase_source_placements(vec![a, b], &mut sets, &mut retained, 2).unwrap();
    assert!(Arc::ptr_eq(&first, &same));
    let before = retained;
    let before_sets = sets.len();
    assert!(intern_phase_source_placements(vec![a], &mut sets, &mut retained, 2).is_err());
    assert_eq!(retained, before);
    assert_eq!(sets.len(), before_sets);
    assert!(intern_phase_source_placements(vec![a, b], &mut sets, &mut retained, 3).is_err());
    assert_eq!(retained, before);
    assert_eq!(sets.len(), before_sets);
    assert!(phase_source_index_room(usize::MAX, 1, 1).is_err());
}

#[test]
fn source_clip_root_reuses_the_exact_class_interval_for_different_candidates_and_class_ids() {
    let u = units(6);
    let source = u[..5].to_vec();
    let wrong = [vec![u[5]], u[1..5].to_vec()].concat();
    let index = index_for(
        degrees(u.len(), u[2], u[2]),
        &evidence(&[(source.clone(), 2), (u.to_vec(), 3)]),
    )
    .unwrap();
    assert!(index.source_matches_at(&source, 1, 4, 0));
    assert!(!index.source_matches_at(&wrong, 1, 4, 0));
    let mut cache = index.cache.lock().unwrap();
    let before = cache.inspections;
    assert!(index
        .aligned_overlap_result(0, false, 0, &source, &mut cache)
        .unwrap());
    assert!(!index
        .aligned_overlap_result(0, false, 0, &wrong, &mut cache)
        .unwrap());
    assert!(index
        .aligned_overlap_result(1, false, 0, &source, &mut cache)
        .unwrap());
    assert_eq!(cache.source_clips.len(), 2);
    assert_eq!(
        cache
            .source_clips
            .values()
            .copied()
            .collect::<HashSet<_>>()
            .len(),
        1
    );
    assert_eq!(cache.inspections - before, 2);
    assert_eq!(cache.overlap_inspections, 2);
    assert_eq!(cache.root_equalities, 3);
    assert_eq!(cache.source_clip_hits, 1);
    cache.inspections = 500_000_000;
    assert!(!index
        .aligned_overlap_result(0, false, 0, &wrong, &mut cache)
        .unwrap());
    assert_eq!(cache.inspections, 500_000_000);
    assert_eq!(cache.root_equalities, 4);
    let nodes = cache.token_nodes;
    assert!(index
        .aligned_overlap_result(0, true, 0, &source, &mut cache)
        .is_err());
    assert_eq!(cache.source_clips.len(), 2);
    assert_eq!(cache.token_nodes, nodes);
    assert!(index
        .aligned_overlap_result(0, false, 0, &source, &mut cache)
        .is_err());
}

#[test]
fn source_clip_publication_rechecks_joint_room_after_new_rope_branches() {
    let u = units(4);
    let candidate = vec![u[0], u[1], u[3], u[2]];
    let index = index_for(degrees(u.len(), u[1], u[2]), &evidence(&[(u.to_vec(), 2)])).unwrap();
    let mut cache = index.cache.lock().unwrap();
    index.intern_context(&candidate, &mut cache).unwrap();
    index.intern_context(&u[..2], &mut cache).unwrap();
    index.intern_context(&u[2..], &mut cache).unwrap();
    let branches = cache.token_branches.len();
    cache.memo_references = 32_000_000 - 2;
    assert!(index
        .aligned_overlap_result(0, false, 0, &candidate, &mut cache)
        .is_err());
    assert_eq!(cache.memo_references, 32_000_000);
    assert_eq!(cache.token_branches.len(), branches + 1);
    assert!(cache.source_clips.is_empty());
    assert_eq!(cache.overlap_inspections, 1);
    assert_eq!(cache.root_equalities, 0);
    assert!(cache.failed.is_some());
    assert!(index
        .aligned_overlap_result(0, false, 0, &candidate, &mut cache)
        .is_err());
}

#[test]
fn phase_root_and_clip_query_overflow_is_persistent_even_for_previously_proven_strings() {
    let u = units(5);
    for field in ["root", "clip", "source"] {
        let index = index_for(degrees(u.len(), u[1], u[2]), &evidence(&[(u.to_vec(), 2)])).unwrap();
        let key = *index.keys.values().next().unwrap();
        let placements = &index.source_placements[key][0];
        let mut cache = index.cache.lock().unwrap();
        index
            .aligned_overlap_result(0, false, 0, &u, &mut cache)
            .unwrap();
        let old_nodes = cache.token_nodes;
        let result = match field {
            "root" => {
                cache.root_equalities = usize::MAX;
                index.aligned_overlap_result(0, false, 0, &u, &mut cache)
            }
            "clip" => {
                cache.source_clip_hits = usize::MAX;
                index.aligned_overlap_result(0, false, 0, &u, &mut cache)
            }
            _ => {
                cache.source_queries = usize::MAX;
                index.source_overlap_result(&u, 0, key, 0, placements, &mut cache)
            }
        };
        assert!(result.is_err());
        assert!(cache.failed.is_some());
        assert_eq!(cache.token_nodes, old_nodes);
        assert!(index
            .source_overlap_result(&u, 0, key, 0, placements, &mut cache)
            .is_err());
    }
}

#[test]
fn class_key_scratch_is_reserved_before_all_new_vector_and_dictionary_allocations() {
    assert_eq!(phase_source_key_scratch(32_000_000 - 6, 2).unwrap(), 6);
    assert!(phase_source_key_scratch(32_000_000 - 5, 2).is_err());
    assert!(phase_source_key_scratch(0, usize::MAX).is_err());
    assert_eq!(phase_source_key_scratch(32_000_000, 0).unwrap(), 0);
}
