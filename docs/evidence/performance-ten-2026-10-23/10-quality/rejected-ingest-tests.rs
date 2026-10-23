use super::*;

fn legacy_minimum_window_qualities(seq: &[u8], qual: Option<&[u8]>, k: usize) -> Result<Vec<u8>> {
    if let Some(qual) = qual {
        if qual.len() != seq.len() {
            bail!(
                "sequence/quality length mismatch: {} != {}",
                seq.len(),
                qual.len()
            );
        }
    }
    if seq.len() < k {
        return Ok(Vec::new());
    }
    let mut output = vec![0_u8; seq.len() - k + 1];
    let mut minima = VecDeque::<(usize, u8)>::with_capacity(k);
    for (index, &base) in seq.iter().enumerate() {
        if encode_base(base).is_none() {
            minima.clear();
            continue;
        }
        let quality = qual
            .map(|values| values[index].saturating_sub(33).min(60))
            .unwrap_or(40);
        while minima.back().is_some_and(|&(_, value)| value >= quality) {
            minima.pop_back();
        }
        minima.push_back((index, quality));
        let start = index.saturating_add(1).saturating_sub(k);
        while minima
            .front()
            .is_some_and(|&(position, _)| position < start)
        {
            minima.pop_front();
        }
        if index + 1 >= k {
            output[start] = minima.front().map(|value| value.1).unwrap_or(0);
        }
    }
    Ok(output)
}

fn random(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn assert_legacy(seq: &[u8], qual: Option<&[u8]>, k: usize) {
    assert_eq!(
        legacy_minimum_window_qualities(seq, qual, k).map_err(|error| error.to_string()),
        minimum_window_qualities(seq, qual, k).map_err(|error| error.to_string()),
        "sequence length {}, k {k}",
        seq.len()
    );
}

#[test]
fn minimum_quality_queue_preserves_legacy_boundaries() {
    let mut state = 72859;
    let alphabet = b"ACGTacgtUuNnX-";
    for n in [0, 1, 2, 3, 26, 27, 31, 62, 63, 64, 65, 127, 150, 300, 10000] {
        for style in 0..8 {
            let seq: Vec<_> = (0..n)
                .map(|i| match style {
                    0 | 4 | 5 => b'A',
                    1 => b'N',
                    2 | 7 => alphabet[i % alphabet.len()],
                    6 => b"ACGT"[(random(&mut state) % 4) as usize],
                    _ => alphabet[(random(&mut state) % alphabet.len() as u64) as usize],
                })
                .collect();
            let qual: Vec<_> = (0..n)
                .map(|i| match style {
                    0 => 73,
                    1 => 0,
                    2 => (i % 256) as u8,
                    3 => 255,
                    4 => 33 + (i % 61) as u8,
                    5 => 93 - (i % 61) as u8,
                    _ => random(&mut state) as u8,
                })
                .collect();
            for k in (0..=65).chain([127, usize::MAX]) {
                assert_legacy(&seq, None, k);
                assert_legacy(&seq, Some(&qual), k);
                let wrong = vec![33; n + 1];
                assert_legacy(&seq, Some(&wrong), k);
            }
        }
    }
    // The public helper intentionally retains suffix minima after an invalid
    // base even before k valid bases have accumulated again.
    assert_eq!(
        minimum_window_qualities(b"ANAAA", Some(b"II5?I"), 3).unwrap(),
        vec![20, 20, 20]
    );
}

#[test]
fn minimum_quality_queue_matches_legacy_randomized() {
    let mut state = 987651;
    let alphabet = b"ACGTacgtUuNnX-";
    for _ in 0..10000 {
        let n = (random(&mut state) % 600) as usize;
        let k = (random(&mut state) % 80) as usize;
        let seq: Vec<_> = (0..n)
            .map(|_| alphabet[(random(&mut state) % alphabet.len() as u64) as usize])
            .collect();
        let qual: Vec<_> = (0..n).map(|_| random(&mut state) as u8).collect();
        assert_legacy(&seq, Some(&qual), k);
    }
}

#[test]
fn ingestion_quality_queue_matches_legacy_window_evidence() {
    let root = std::env::temp_dir().join(format!(
        "mintx-quality-queue-test-{}-{}",
        std::process::id(),
        SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos()
    ));
    let mut state = 128593;
    for k in 3..=63 {
        let options = CountOptions {
            k,
            buckets: 4,
            work_dir: root.clone(),
            keep_temps: true,
            ..CountOptions::default()
        };
        let mut candidate = ExactBucketCounter::new(options.clone()).unwrap();
        let mut oracle = ExactBucketCounter::new(options).unwrap();
        for n in [0, 1, k.saturating_sub(1), k, k + 1, 150, 300] {
            for style in 0..8 {
                let alphabet = b"ACGTacgtUuNnX-";
                let seq: Vec<_> = (0..n)
                    .map(|i| match style {
                        0 | 1 | 2 => b'A',
                        3 => b'N',
                        4 => b"ACGT"[(random(&mut state) % 4) as usize],
                        _ => alphabet[i % alphabet.len()],
                    })
                    .collect();
                let qual: Vec<_> = (0..n)
                    .map(|i| match style {
                        0 => 73,
                        1 => 33 + (i % 61) as u8,
                        2 => 93 - (i % 61) as u8,
                        3 => 0,
                        _ => random(&mut state) as u8,
                    })
                    .collect();
                for quality in [None, Some(&qual[..])] {
                    candidate.ingest(&seq, quality).unwrap();
                    let values = legacy_minimum_window_qualities(&seq, quality, k).unwrap();
                    oracle.ingest_window_qualities(&seq, &values).unwrap();
                }
                let wrong = vec![33; n + 1];
                assert_eq!(
                    candidate
                        .ingest(&seq, Some(&wrong))
                        .unwrap_err()
                        .to_string(),
                    legacy_minimum_window_qualities(&seq, Some(&wrong), k)
                        .unwrap_err()
                        .to_string()
                );
            }
        }
        assert_eq!(candidate.observations, oracle.observations);
        assert_eq!(candidate.invalid_windows, oracle.invalid_windows);
        for index in 0..4 {
            candidate.writers[index].flush().unwrap();
            oracle.writers[index].flush().unwrap();
            let name = format!("bucket-{index:05}.obs");
            assert_eq!(
                std::fs::read(candidate.run_dir.join(&name)).unwrap(),
                std::fs::read(oracle.run_dir.join(name)).unwrap(),
                "k {k}, bucket {index}"
            );
        }
    }
    std::fs::remove_dir_all(root).unwrap();
}
