use super::*;
use mintx_cdbg::OrientedUnitig;

// Frozen beee8d98e0fc83807243b20e7345155dbfc2ebc1 implementation.
#[derive(Debug, Default)]
struct FrozenTerminalEndIndex {
    keys: Vec<u128>,
    ranges: Vec<(usize, usize)>,
    ends: Vec<IndexedEnd>,
    slots: Vec<u32>,
    mask: usize,
}

impl FrozenTerminalEndIndex {
    fn build(inference: &InferenceResult, k: usize) -> Self {
        Self::build_selected(inference, k, None)
    }

    fn build_selected(inference: &InferenceResult, k: usize, selected: Option<&[bool]>) -> Self {
        let targets = match selected {
            Some(mask) => {
                assert_eq!(mask.len(), inference.transcripts.len());
                mask.iter().filter(|&&keep| keep).count()
            }
            None => inference.transcripts.len(),
        };
        let mut raw = Vec::<(u128, IndexedEnd)>::with_capacity(targets * 2);
        for (transcript, value) in inference.transcripts.iter().enumerate() {
            if selected.is_some_and(|mask| !mask[transcript]) || value.sequence.len() < k {
                continue;
            }
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[..k]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Prefix,
                },
            ));
            raw.push((
                mintx_kmer::encode_kmer(&value.sequence[value.sequence.len() - k..]).unwrap(),
                IndexedEnd {
                    transcript,
                    side: EndSide::Suffix,
                },
            ));
        }
        raw.sort_unstable_by_key(|value| value.0);
        let mut index = Self::default();
        let mut offset = 0;
        while offset < raw.len() {
            let key = raw[offset].0;
            let start = index.ends.len();
            while offset < raw.len() && raw[offset].0 == key {
                index.ends.push(raw[offset].1);
                offset += 1;
            }
            index.keys.push(key);
            index.ranges.push((start, index.ends.len()));
        }
        assert!(index.keys.len() < u32::MAX as usize);
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < index.keys.len() {
            capacity = capacity
                .checked_mul(2)
                .expect("terminal index is too large");
        }
        index.slots.resize(capacity, 0);
        index.mask = capacity - 1;
        for (key_index, &key) in index.keys.iter().enumerate() {
            let mut slot = hash_terminal_bits(key) & index.mask;
            while index.slots[slot] != 0 {
                slot = (slot + 1) & index.mask;
            }
            index.slots[slot] = u32::try_from(key_index + 1).unwrap();
        }
        index
    }

    fn get(&self, key: u128) -> &[IndexedEnd] {
        let mut slot = hash_terminal_bits(key) & self.mask;
        loop {
            let encoded = self.slots[slot];
            if encoded == 0 {
                return &[];
            }
            let index = encoded as usize - 1;
            if self.keys[index] == key {
                let (start, end) = self.ranges[index];
                return &self.ends[start..end];
            }
            slot = (slot + 1) & self.mask;
        }
    }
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

fn ends_signature(ends: &[IndexedEnd]) -> Vec<(usize, EndSide)> {
    ends.iter().map(|end| (end.transcript, end.side)).collect()
}

fn compare(inference: &InferenceResult, k: usize, selected: Option<&[bool]>) {
    let actual = TerminalEndIndex::build_selected(inference, k, selected);
    let frozen = FrozenTerminalEndIndex::build_selected(inference, k, selected);
    assert_eq!(actual.keys.len(), frozen.keys.len(), "k={k}");
    let actual_keys = (0..actual.keys.len())
        .map(|index| actual.keys.bits(index))
        .collect::<Vec<_>>();
    assert_eq!(actual_keys, frozen.keys, "k={k}");
    assert_eq!(actual.ranges, frozen.ranges, "k={k}");
    assert_eq!(
        ends_signature(&actual.ends),
        ends_signature(&frozen.ends),
        "k={k}"
    );
    assert_eq!(actual.slots, frozen.slots, "k={k}");
    assert_eq!(actual.mask, frozen.mask, "k={k}");
    assert_eq!(matches!(actual.keys, TerminalEndKeys::Narrow(_)), k <= 32);
    for key in actual_keys.into_iter().chain([
        0,
        1,
        u64::MAX as u128,
        1_u128 << 64,
        (1_u128 << 127) | 1,
        u128::MAX,
    ]) {
        assert_eq!(
            ends_signature(actual.get(key)),
            ends_signature(frozen.get(key)),
            "k={k}, key={key}"
        );
        if k <= 32 {
            // A cast would alias this query to the stored low key.
            assert!(actual.get(key | (1_u128 << 96)).is_empty());
        }
    }
}

#[test]
fn narrow_and_wide_tables_match_frozen_keys_ranges_ends_slots_and_queries() {
    let inference = fixture();
    let empty = InferenceResult::default();
    for k in [3, 27, 31, 32, 33, 63] {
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

#[test]
fn private_invalid_k_mask_and_sequence_behavior_matches_frozen() {
    let inference = fixture();
    for k in [0, 1, 2, 64, 65, 200] {
        compare(&inference, k, None);
    }
    for k in [3, 32, 33, 63] {
        let actual =
            std::panic::catch_unwind(|| TerminalEndIndex::build_selected(&inference, k, Some(&[])));
        let frozen = std::panic::catch_unwind(|| {
            FrozenTerminalEndIndex::build_selected(&inference, k, Some(&[]))
        });
        assert_eq!(actual.is_err(), frozen.is_err());
        let mut invalid = fixture();
        invalid.transcripts[2].sequence[0] = b'N';
        let actual = std::panic::catch_unwind(|| TerminalEndIndex::build(&invalid, k));
        let frozen = std::panic::catch_unwind(|| FrozenTerminalEndIndex::build(&invalid, k));
        assert_eq!(actual.is_err(), frozen.is_err());
    }
    let actual = std::panic::catch_unwind(|| TerminalEndIndex::default().get(0).len());
    let frozen = std::panic::catch_unwind(|| FrozenTerminalEndIndex::default().get(0).len());
    assert_eq!(actual.is_err(), frozen.is_err());
}
