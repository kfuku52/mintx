use super::*;
use crate::tests::low_k_thread_test_config;
use mintx_cdbg::OrientedUnitig;
use std::fs;
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicU64, Ordering};
static NEXT: AtomicU64 = AtomicU64::new(0);

fn truth() -> Vec<u8> {
    let mut state = 654321_u64;
    (0..320)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

fn transcript(sequence: &[u8], id: usize) -> Transcript {
    Transcript {
        path: vec![OrientedUnitig {
            id,
            forward: id % 2 == 0,
        }],
        sequence: sequence.to_vec(),
        tier: ConfidenceTier::Discovery,
        confidence: 0.70,
        read_support: 8,
        pair_support: 4,
        long_support: 3,
        ambiguous_transitions: 2,
        min_ambiguous_transition_support: 3,
        non_dominant_transitions: 1,
        unsupported_ambiguous_transitions: 0,
        abundance: (id + 1) as f64 / 100.0,
    }
}

fn result(transcripts: &[Transcript]) -> InferenceResult {
    InferenceResult {
        transcripts: transcripts.to_vec(),
        ..Default::default()
    }
}

fn metadata(value: &Transcript) -> String {
    format!(
        "{:?}|{:?}|{}|{}|{}|{}|{}|{}|{}|{}|{}|{}",
        value.path,
        value.tier,
        value.confidence.to_bits(),
        value.read_support,
        value.pair_support,
        value.long_support,
        value.ambiguous_transitions,
        value.min_ambiguous_transition_support,
        value.non_dominant_transitions,
        value.unsupported_ambiguous_transitions,
        value.abundance.to_bits(),
        String::from_utf8_lossy(&value.sequence)
    )
}

fn vector_signature(values: &[Transcript]) -> Vec<String> {
    values.iter().map(metadata).collect()
}

fn immutable_signature(value: &Transcript) -> String {
    let mut value = value.clone();
    value.sequence.clear();
    value.confidence = 0.0;
    metadata(&value)
}

fn write_fastq(path: &Path, sequence: &[u8], mate: usize) -> Result<()> {
    let mut output = fs::File::create(path)?;
    for id in 0..3 {
        writeln!(
            output,
            "@p{id}/{mate}\n{}\n+\n{}",
            String::from_utf8_lossy(sequence),
            "I".repeat(sequence.len())
        )?;
    }
    Ok(())
}

fn with_config(action: impl FnOnce(Config, &[u8]) -> Result<()>) -> Result<()> {
    let root = std::env::temp_dir().join(format!(
        "mintx-low-mask-{}-{}",
        std::process::id(),
        NEXT.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&root)?;
    let source = truth();
    let left = root.join("left.fq");
    let right = root.join("right.fq");
    write_fastq(&left, &source[60..120], 1)?;
    write_fastq(&right, &reverse_complement_sequence(&source[100..160]), 2)?;
    let mut config = low_k_thread_test_config(&root);
    config.k = 7;
    config.left = left;
    config.right = Some(right);
    config.primary_min_confidence = 0.65;
    config.discovery_min_read_support = 8;
    config.discovery_min_pair_support = 2;
    config.multi_k_rescue_min_read_support = 4;
    config.multi_k_rescue_min_pair_support = 4;
    let outcome = action(config, &source);
    fs::remove_dir_all(root)?;
    outcome
}

fn fixture_candidates(sequence: &[u8]) -> Vec<Transcript> {
    let mut values = (0..8)
        .map(|id| transcript(sequence, id))
        .collect::<Vec<_>>();
    values[1].unsupported_ambiguous_transitions = 1;
    values[2].read_support = 0;
    values[2].pair_support = 2; // primary passes, low rejects
    values[3].read_support = 6;
    values[3].pair_support = 0; // low passes, discovery rejects
    values[4].confidence = 0.20; // cannot reach0.65 in four changes
    values[5].confidence = 0.60; // can reach0.68; must not prune its current0.60
    values[6].tier = ConfidenceTier::High;
    values[6].read_support = 0;
    values[6].pair_support = 0;
    values[7].read_support = 20;
    values[7].pair_support = 21; // duplicate of eligible0/5
    values
}

#[test]
fn low_mask_preserves_all_eligible_fields_and_merge_counters_order_duplicates() -> Result<()> {
    with_config(|config, source| {
        let original = fixture_candidates(&source[80..140]);
        let mut oracle = result(&original);
        let mut shadow = result(&original);
        let selected = terminal_selection(&shadow, &config, 4, RescueTerminalPolicy::LowKMerge);
        assert_eq!(
            selected,
            [true, false, false, false, false, true, false, true]
        );
        let old_stats = extend_transcript_terminals(&mut oracle, &config, 4, 1, 1.0, 3)?;
        let new_stats =
            extend_selected_transcript_terminals(&mut shadow, &selected, &config, 4, 1, 1.0, 3)?;
        assert!(old_stats.records > new_stats.records); // low helper stats are ignored by production
        assert_eq!(shadow.transcripts.len(), original.len());
        for (index, initial) in original.iter().enumerate() {
            assert_eq!(
                immutable_signature(&oracle.transcripts[index]),
                immutable_signature(initial)
            );
            assert_eq!(
                immutable_signature(&shadow.transcripts[index]),
                immutable_signature(initial)
            );
            if selected[index] {
                assert_eq!(
                    metadata(&oracle.transcripts[index]),
                    metadata(&shadow.transcripts[index])
                );
                assert!(shadow.transcripts[index].sequence.len() > initial.sequence.len());
            } else {
                assert_eq!(metadata(&shadow.transcripts[index]), metadata(initial));
                assert!(
                    !primary_candidate_passes(&oracle.transcripts[index], &config)
                        || oracle.transcripts[index].unsupported_ambiguous_transitions != 0
                        || !((config.multi_k_rescue_min_read_support > 0
                            && oracle.transcripts[index].read_support
                                >= config.multi_k_rescue_min_read_support)
                            || (config.multi_k_rescue_min_pair_support > 0
                                && oracle.transcripts[index].pair_support
                                    >= config.multi_k_rescue_min_pair_support))
                );
            }
        }
        // Duplicate rejection occurs only after the original biological guards.
        let existing = [oracle.transcripts[0].clone()];
        let mut old_primary = result(&existing);
        let mut new_primary = result(&existing);
        let old_merge = merge_low_k_transcripts(&mut old_primary, oracle.transcripts, &config);
        let new_merge = merge_low_k_transcripts(&mut new_primary, shadow.transcripts, &config);
        assert_eq!(format!("{old_merge:?}"), format!("{new_merge:?}"));
        assert_eq!(old_merge.candidates, 3);
        assert_eq!(old_merge.exact_duplicates, 3);
        assert_eq!(
            vector_signature(&old_primary.transcripts),
            vector_signature(&new_primary.transcripts)
        );
        Ok(())
    })
}

#[test]
fn boundary_and_deferred_merges_keep_original_partition_and_output_order() -> Result<()> {
    with_config(|config, source| {
        let initial = fixture_candidates(&source[80..140]);
        let mut oracle = result(&initial);
        let mut shadow = result(&initial);
        let selected = terminal_selection(&shadow, &config, 4, RescueTerminalPolicy::LowKMerge);
        extend_transcript_terminals(&mut oracle, &config, 4, 1, 1.0, 3)?;
        extend_selected_transcript_terminals(&mut shadow, &selected, &config, 4, 1, 1.0, 3)?;
        let (old_boundary, old_deferred) =
            partition_low_k_boundary_candidates(oracle.transcripts, 20);
        let (new_boundary, new_deferred) =
            partition_low_k_boundary_candidates(shadow.transcripts, 20);
        assert_eq!(
            old_boundary
                .iter()
                .map(|v| v.abundance.to_bits())
                .collect::<Vec<_>>(),
            new_boundary
                .iter()
                .map(|v| v.abundance.to_bits())
                .collect::<Vec<_>>()
        );
        assert_eq!(
            old_deferred
                .iter()
                .map(|v| v.abundance.to_bits())
                .collect::<Vec<_>>(),
            new_deferred
                .iter()
                .map(|v| v.abundance.to_bits())
                .collect::<Vec<_>>()
        );
        let mut old = InferenceResult::default();
        let mut new = InferenceResult::default();
        let a = merge_low_k_transcripts(&mut old, old_boundary, &config);
        let b = merge_low_k_transcripts(&mut new, new_boundary, &config);
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        let a = merge_low_k_transcripts(&mut old, old_deferred, &config);
        let b = merge_low_k_transcripts(&mut new, new_deferred, &config);
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert_eq!(
            vector_signature(&old.transcripts),
            vector_signature(&new.transcripts)
        );
        assert_eq!(old.transcripts.len(), 1);
        assert_eq!(
            old.transcripts[0].abundance.to_bits(),
            initial[7].abundance.to_bits()
        );
        assert!(old.transcripts[0].path.is_empty());
        Ok(())
    })
}

#[test]
fn repeated_addition_future_bound_keeps_threshold_crossers_without_multiply_rounding() -> Result<()>
{
    let mut repeated = 0.0_f64;
    for _ in 0..6 {
        repeated = (repeated + 0.02).min(1.0);
    }
    assert!(repeated > 0.02 * 6.0); // multiplication would falsely classify this boundary
    assert_eq!(
        terminal_confidence_upper(0.0, 6).unwrap().to_bits(),
        repeated.to_bits()
    );
    with_config(|mut config, source| {
        config.primary_min_confidence = repeated;
        let mut value = transcript(&source[80..140], 0);
        value.confidence = 0.0;
        let mut oracle = result(&[value.clone()]);
        let mut shadow = result(&[value]);
        let mask = terminal_selection(&shadow, &config, 6, RescueTerminalPolicy::LowKMerge);
        assert_eq!(mask, [true]);
        extend_transcript_terminals(&mut oracle, &config, 6, 1, 1.0, 1)?;
        extend_selected_transcript_terminals(&mut shadow, &mask, &config, 6, 1, 1.0, 1)?;
        assert!(primary_candidate_passes(&oracle.transcripts[0], &config));
        assert_eq!(
            vector_signature(&oracle.transcripts),
            vector_signature(&shadow.transcripts)
        );
        Ok(())
    })
}

#[test]
fn every_admissible_number_of_future_changes_is_bounded_and_unknowns_are_kept() -> Result<()> {
    for start in [0.0, 0.01, 0.2, 0.49, 0.5, 0.79, 0.9, 1.0] {
        for horizon in 0..80 {
            let upper = terminal_confidence_upper(start, horizon).unwrap();
            let mut actual = start;
            for _ in 0..=horizon {
                assert!(actual <= upper);
                actual = (actual + 0.02).min(1.0);
            }
        }
    }
    assert_eq!(terminal_confidence_upper(0.0, usize::MAX), Some(1.0));
    with_config(|config, source| {
        for confidence in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -0.1, 1.1] {
            let mut value = transcript(&source[80..140], 0);
            value.confidence = confidence;
            assert!(terminal_confidence_upper(confidence, 2).is_none());
            assert!(low_k_terminal_may_merge(&value, &config, 2));
        }
        Ok(())
    })
}

#[test]
fn high_k_bypasses_low_gates_for_terminal_swaps_and_one_unsupported_pair_bridges() -> Result<()> {
    with_config(|config, source| {
        let mut swap = transcript(&source[80..140], 0);
        swap.tier = ConfidenceTier::High;
        swap.read_support = 0;
        swap.pair_support = 0;
        let mut bridge = transcript(&source[80..140], 1);
        bridge.unsupported_ambiguous_transitions = 1;
        let initial = [swap, bridge];
        let mut oracle = result(&initial);
        let mut shadow = result(&initial);
        assert_eq!(
            terminal_selection(&shadow, &config, 1, RescueTerminalPolicy::LowKMerge),
            [false, false]
        );
        let high = terminal_selection(&shadow, &config, 1, RescueTerminalPolicy::All);
        assert_eq!(high, [true, true]);
        let a = extend_transcript_terminals(&mut oracle, &config, 1, 1, 1.0, 3)?;
        let b = extend_selected_transcript_terminals(&mut shadow, &high, &config, 1, 1, 1.0, 3)?;
        assert!(a.bases > 0);
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert_eq!(
            vector_signature(&oracle.transcripts),
            vector_signature(&shadow.transcripts)
        );
        Ok(())
    })
}

#[test]
fn both_disabled_low_support_gates_reject_all_but_disabled_discovery_gates_allow_low_support(
) -> Result<()> {
    with_config(|mut config, source| {
        let value = transcript(&source[80..140], 0);
        config.multi_k_rescue_min_read_support = 0;
        config.multi_k_rescue_min_pair_support = 0;
        assert!(!low_k_terminal_may_merge(&value, &config, 1));
        config.multi_k_rescue_min_read_support = 4;
        config.discovery_min_read_support = 0;
        config.discovery_min_pair_support = 0;
        assert!(low_k_terminal_may_merge(&value, &config, 1));
        let mut low_only = value;
        low_only.read_support = 4;
        low_only.pair_support = 0;
        assert!(low_k_terminal_may_merge(&low_only, &config, 1));
        let mut primary = InferenceResult::default();
        assert_eq!(
            merge_low_k_transcripts(&mut primary, vec![low_only], &config).accepted,
            1
        );
        Ok(())
    })
}

#[test]
fn omitted_endpoints_with_shared_keys_do_not_change_surviving_consensus() -> Result<()> {
    with_config(|config, source| {
        let initial = fixture_candidates(&source[80..140]);
        let mut oracle = result(&initial);
        let mut shadow = result(&initial);
        let mask = terminal_selection(&shadow, &config, 4, RescueTerminalPolicy::LowKMerge);
        let full = TerminalEndIndex::build_selected(&oracle, config.k, None);
        let selected = TerminalEndIndex::build_selected(&shadow, config.k, Some(&mask));
        assert_eq!(full.ends.len(), initial.len() * 2);
        assert_eq!(selected.ends.len(), 6);
        assert!(index_payload_bytes(&selected) < index_payload_bytes(&full));
        println!("fixture index payload full={} selected={} targets8->3 ends16->6 cells=0 retained_consensus_headers_unchanged=true", index_payload_bytes(&full), index_payload_bytes(&selected));
        extend_transcript_terminals(&mut oracle, &config, 4, 1, 1.0, 3)?;
        extend_selected_transcript_terminals(&mut shadow, &mask, &config, 4, 1, 1.0, 3)?;
        for (i, &keep) in mask.iter().enumerate() {
            if keep {
                assert_eq!(
                    metadata(&oracle.transcripts[i]),
                    metadata(&shadow.transcripts[i])
                );
            }
        }
        Ok(())
    })
}

#[test]
fn no_eligible_targets_still_preserve_first_scan_errors_and_zero_iterations_skip_io() -> Result<()>
{
    with_config(|mut config, source| {
        config.left = config.left.with_file_name("missing.fq");
        let mut rejected = transcript(&source[80..140], 0);
        rejected.unsupported_ambiguous_transitions = 1;
        let mut oracle = result(&[rejected.clone()]);
        let mut shadow = result(&[rejected]);
        assert_eq!(
            format!(
                "{:#}",
                extend_transcript_terminals(&mut oracle, &config, 1, 1, 1.0, 3).unwrap_err()
            ),
            format!(
                "{:#}",
                extend_selected_transcript_terminals(&mut shadow, &[false], &config, 1, 1, 1.0, 3)
                    .unwrap_err()
            )
        );
        extend_transcript_terminals(&mut oracle, &config, 0, 1, 1.0, 3)?;
        extend_selected_transcript_terminals(&mut shadow, &[false], &config, 0, 1, 1.0, 3)?;
        assert_eq!(
            vector_signature(&oracle.transcripts),
            vector_signature(&shadow.transcripts)
        );
        Ok(())
    })
}

#[test]
fn downstream_paired_overextension_preserves_same_parent_fields_and_counters() -> Result<()> {
    with_config(|mut config, source| {
        config.paired_terminal_extension_rounds = 1;
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        config.terminal_extension_max_bases = 100;
        config.paired_terminal_extension_min_mate_kmers = 1;
        let mut good = transcript(&source[80..140], 0);
        good.pair_support = 20;
        let mut dead = good.clone();
        dead.unsupported_ambiguous_transitions = 1;
        let initial = [dead, good];
        let mut oracle = result(&initial);
        let mut shadow = result(&initial);
        let mask = terminal_selection(&shadow, &config, 1, RescueTerminalPolicy::LowKMerge);
        extend_transcript_terminals(&mut oracle, &config, 1, 1, 1.0, 2)?;
        extend_selected_transcript_terminals(&mut shadow, &mask, &config, 1, 1, 1.0, 2)?;
        let mut a = InferenceResult::default();
        let mut b = InferenceResult::default();
        merge_low_k_transcripts(&mut a, oracle.transcripts, &config);
        merge_low_k_transcripts(&mut b, shadow.transcripts, &config);
        let expected_parent = metadata(&a.transcripts[0]);
        let (sa, alt_a) = extend_transcript_terminals_paired(&mut a, &config, &[])?;
        let (sb, alt_b) = extend_transcript_terminals_paired(&mut b, &config, &[])?;
        assert!(alt_a.is_empty() && alt_b.is_empty());
        assert_eq!(sa.preserved_parents, 1);
        assert_eq!(format!("{sa:?}"), format!("{sb:?}"));
        assert_eq!(metadata(&a.transcripts[0]), expected_parent);
        assert_eq!(
            vector_signature(&a.transcripts),
            vector_signature(&b.transcripts)
        );
        Ok(())
    })
}

#[test]
fn extra_long_read_path_and_reverse_complement_records_keep_the_same_selected_metadata(
) -> Result<()> {
    with_config(|mut config, source| {
        let long = config.left.with_file_name("long.fq");
        write_fastq(&long, &reverse_complement_sequence(&source[40..180]), 3)?;
        config.long_reads.push(long);
        config.revcomp_left = true; // ordinary terminal scan uses both sequence orientations
        let initial = fixture_candidates(&source[80..140]);
        let mut oracle = result(&initial);
        let mut shadow = result(&initial);
        let mask = terminal_selection(&shadow, &config, 4, RescueTerminalPolicy::LowKMerge);
        extend_transcript_terminals(&mut oracle, &config, 4, 1, 1.0, 5)?;
        extend_selected_transcript_terminals(&mut shadow, &mask, &config, 4, 1, 1.0, 5)?;
        for (i, &keep) in mask.iter().enumerate() {
            if keep {
                assert_eq!(
                    metadata(&oracle.transcripts[i]),
                    metadata(&shadow.transcripts[i])
                );
            }
        }
        Ok(())
    })
}

#[test]
fn rejected_only_changes_can_stop_shadow_earlier_without_changing_any_eligible_value() -> Result<()>
{
    with_config(|config, source| {
        let good = transcript(&source[60..160], 0); // already covers the entire two-read extent
        let mut dead = transcript(&source[80..140], 1); // drives original later iterations
        dead.unsupported_ambiguous_transitions = 1;
        let initial = [good, dead];
        let mut oracle = result(&initial);
        let mut shadow = result(&initial);
        let mask = terminal_selection(&shadow, &config, 4, RescueTerminalPolicy::LowKMerge);
        let a = extend_transcript_terminals(&mut oracle, &config, 4, 1, 1.0, 3)?;
        let b = extend_selected_transcript_terminals(&mut shadow, &mask, &config, 4, 1, 1.0, 3)?;
        assert_eq!(a.records, 1);
        assert_eq!(a.bases, 24); // both 3 bp ends changed on all four original scans
        assert_eq!(b.records, 0);
        assert_eq!(b.bases, 0);
        assert_eq!(metadata(&oracle.transcripts[0]), metadata(&initial[0]));
        assert_eq!(metadata(&shadow.transcripts[0]), metadata(&initial[0]));
        let mut old = InferenceResult::default();
        let mut new = InferenceResult::default();
        let a = merge_low_k_transcripts(&mut old, oracle.transcripts, &config);
        let b = merge_low_k_transcripts(&mut new, shadow.transcripts, &config);
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
        assert_eq!(
            vector_signature(&old.transcripts),
            vector_signature(&new.transcripts)
        );
        Ok(())
    })
}

fn terminal_selection(
    inference: &InferenceResult,
    config: &Config,
    iterations: usize,
    policy: RescueTerminalPolicy,
) -> Vec<bool> {
    inference
        .transcripts
        .iter()
        .map(|transcript| match policy {
            RescueTerminalPolicy::LowKMerge => {
                low_k_terminal_may_merge(transcript, config, iterations)
            }
            RescueTerminalPolicy::All => true,
        })
        .collect()
}

fn extend_selected_transcript_terminals(
    inference: &mut InferenceResult,
    selected: &[bool],
    config: &Config,
    iterations: usize,
    min_support: u32,
    min_dominance: f64,
    max_extension: usize,
) -> Result<TerminalExtensionResult> {
    extend_transcript_terminals_selected(
        inference,
        config,
        iterations,
        min_support,
        min_dominance,
        max_extension,
        Some(selected),
    )
}

fn index_payload_bytes(index: &TerminalEndIndex) -> usize {
    let keys_bytes = match &index.keys {
        TerminalEndKeys::Narrow(keys) => keys.capacity() * std::mem::size_of::<u64>(),
        TerminalEndKeys::Wide(keys) => keys.capacity() * std::mem::size_of::<u128>(),
    };
    keys_bytes
        + index.offsets.capacity() * std::mem::size_of::<usize>()
        + index.present.capacity() * std::mem::size_of::<u8>()
        + index.ends.capacity() * std::mem::size_of::<IndexedEnd>()
        + index.slots.capacity() * std::mem::size_of::<u32>()
}
