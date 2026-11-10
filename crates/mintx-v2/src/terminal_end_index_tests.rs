use super::*;
use mintx_cdbg::OrientedUnitig;

fn reference_ends(
    inference: &InferenceResult,
    k: usize,
    selected: Option<&[bool]>,
) -> Vec<(u128, (usize, EndSide, bool))> {
    let mut ends = Vec::new();
    for (transcript, value) in inference.transcripts.iter().enumerate() {
        if selected.is_some_and(|mask| !mask[transcript]) || value.sequence.len() < k {
            continue;
        }
        for (sequence, side) in [
            (&value.sequence[..k], EndSide::Prefix),
            (&value.sequence[value.sequence.len() - k..], EndSide::Suffix),
        ] {
            let direct = mintx_kmer::encode_kmer(sequence).unwrap();
            let reverse = mintx_kmer::encode_kmer(&reverse_complement_sequence(sequence)).unwrap();
            ends.push((direct.min(reverse), (transcript, side, direct <= reverse)));
        }
    }
    // Retain the existing hit order without reproducing the lookup table.
    ends.sort_unstable_by_key(|end| end.0);
    ends
}

fn fixture() -> InferenceResult {
    let mut state = 711093_u64;
    let mut sequences = vec![Vec::new(), b"AC".to_vec(), vec![b'T'; 140]];
    for id in 0..512 {
        let len = if id % 13 == 0 { 27 } else { 145 };
        let sequence = (0..len)
            .map(|_| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                b"ACGT"[(state >> 20) as usize & 3]
            })
            .collect::<Vec<_>>();
        sequences.push(sequence.clone());
        if id % 7 == 0 {
            sequences.push(sequence);
        }
    }
    InferenceResult {
        transcripts: sequences
            .into_iter()
            .enumerate()
            .map(|(id, sequence)| Transcript {
                path: vec![OrientedUnitig { id, forward: true }],
                sequence,
                tier: ConfidenceTier::Discovery,
                confidence: 0.7,
                read_support: 8,
                pair_support: 4,
                long_support: 3,
                ambiguous_transitions: 2,
                min_ambiguous_transition_support: 3,
                non_dominant_transitions: 1,
                unsupported_ambiguous_transitions: 0,
                abundance: id as f64 / 100.0,
            })
            .collect(),
        ..Default::default()
    }
}

fn ends_signature(ends: &[IndexedEnd]) -> Vec<(usize, EndSide, bool)> {
    ends.iter()
        .map(|end| (end.transcript, end.side, end.forward))
        .collect()
}

fn compare(inference: &InferenceResult, k: usize, selected: Option<&[bool]>) {
    let actual = TerminalEndIndex::build_selected(inference, k, selected);
    let expected = reference_ends(inference, k, selected);
    let key_mask = (1_u128 << (2 * k)) - 1;
    let keys = expected.iter().map(|end| end.0).chain([
        0,
        1,
        (u64::MAX as u128) & key_mask,
        (1_u128 << 64) & key_mask,
        key_mask,
    ]);
    for key in keys.collect::<std::collections::BTreeSet<_>>() {
        let expected_hits = expected
            .iter()
            .filter(|end| end.0 == key)
            .map(|end| end.1)
            .collect::<Vec<_>>();
        assert_eq!(
            ends_signature(actual.get(key)),
            expected_hits,
            "k={k}, key={key}"
        );
    }
}

#[test]
fn terminal_queries_match_reference_for_supported_k_and_selection_masks() {
    let inference = fixture();
    let empty = InferenceResult::default();
    for k in [3, 4, 27, 31, 32, 33, 63] {
        compare(&inference, k, None);
        compare(&empty, k, None);
        for mask in [
            vec![false; inference.transcripts.len()],
            vec![true; inference.transcripts.len()],
            (0..inference.transcripts.len())
                .map(|i| i % 2 == 0)
                .collect(),
            (0..inference.transcripts.len())
                .map(|i| i % 3 == 0)
                .collect(),
        ] {
            compare(&inference, k, Some(&mask));
        }
    }
}
