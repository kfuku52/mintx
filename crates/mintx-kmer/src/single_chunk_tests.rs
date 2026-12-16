use super::*;

#[test]
fn parallel_spectrum_sort_preserves_wide_keys_and_evidence() {
    let n = 3 * 128 * 1024 + 7;
    let entry = |i: u32| KmerCount {
        bits: ((i as u128) << 70) | 17,
        count: i + 1,
        quality_sum: 40 * (i as u64 + 1),
        anchor_count: i % 9,
    };
    let mut entries: Vec<_> = (0..n).map(entry).collect();
    let mut state = 901_u64;
    for i in 1..entries.len() {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        entries.swap(i, (state >> 32) as usize % (i + 1));
    }
    sort_spectrum(&mut entries, 3);
    assert!(entries.into_iter().eq((0..n).map(entry)));
}

fn options(root: &Path, max_records: usize, keep_temps: bool) -> CountOptions {
    CountOptions {
        k: 27,
        buckets: 1,
        max_records_in_memory: max_records,
        min_count: 3,
        rescue_min_count: 2,
        rescue_min_mean_quality: 30,
        rescue_min_anchor_count: 1,
        work_dir: root.to_path_buf(),
        keep_temps,
        threads: 1,
    }
}

fn fixture(root: &Path, name: &str, values: &[u64], tail: &[u8]) -> (PathBuf, PathBuf) {
    let dir = root.join(name);
    create_dir_all(&dir).unwrap();
    let path = dir.join("bucket-00000.obs");
    let mut file = File::create(&path).unwrap();
    for value in values {
        file.write_all(&value.to_le_bytes()).unwrap();
    }
    file.write_all(tail).unwrap();
    (dir, path)
}

fn aggregates(root: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files = std::fs::read_dir(root)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.extension().is_some_and(|ext| ext == "agg"))
        .map(|path| {
            (
                path.file_name().unwrap().to_str().unwrap().to_owned(),
                std::fs::read(path).unwrap(),
            )
        })
        .collect::<Vec<_>>();
    files.sort_unstable();
    files
}

#[test]
fn bucket_visitor_reports_final_counts_and_propagates_late_errors() {
    let root = tempfile::tempdir().unwrap();
    let mut config = options(root.path(), 3, false);
    config.k = 5;
    config.buckets = 5;
    let counter = |threads| {
        let mut config = config.clone();
        config.threads = threads;
        let mut counter = ExactBucketCounter::new(config).unwrap();
        for _ in 0..7 {
            counter.ingest(b"ACGTTANAGCTTGCA", None).unwrap();
        }
        counter
    };
    let full = counter(1).finish().unwrap();
    assert!(!full.entries.is_empty());
    for threads in [1, 3] {
        let stale = full.entries.clone();
        let ptr = stale.as_ptr();
        let reused = counter(threads).finish_reusing(stale).unwrap();
        assert_eq!(reused.entries.as_ptr(), ptr);
        assert_eq!(reused.entries, full.entries);
        assert_eq!(reused.observations, full.observations);
        assert_eq!(reused.invalid_windows, full.invalid_windows);
        assert_eq!(reused.temporary_bytes, full.temporary_bytes);
        let mut visited = Vec::new();
        let mut buckets = 0;
        let totals = counter(threads)
            .finish_buckets(|entries| {
                buckets += 1;
                visited.extend_from_slice(entries);
            })
            .unwrap();
        visited.sort_unstable_by_key(|entry| entry.bits);
        assert_eq!(buckets, config.buckets);
        assert_eq!(visited, full.entries);
        assert_eq!(totals.observations, full.observations);
        assert_eq!(totals.invalid_windows, full.invalid_windows);
        assert_eq!(totals.temporary_bytes, full.temporary_bytes);
    }
    let broken = counter(1);
    let run = broken.run_dir.path().to_owned();
    remove_file(run.join("bucket-00004.obs")).unwrap();
    let mut visits = 0;
    assert!(broken.finish_buckets(|_| visits += 1).is_err());
    assert_eq!(visits, 4);
    assert!(!run.exists());
}

#[test]
fn single_chunk_matches_frozen_spill_path_at_thresholds_and_retains_requested_files() {
    let root = std::env::temp_dir().join(format!(
        "mintx-single-chunk-thresholds-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    let mut scenario = 0;
    for max_records in [1, 2, 3, 7, 31] {
        for size in [
            0,
            max_records - 1,
            max_records,
            max_records + 1,
            max_records * 2 + 1,
        ] {
            for keep_temps in [false, true] {
                for thresholds in [
                    (1, 1, 0, 0),
                    (3, 2, 30, 1),
                    (100, 2, 60, 2),
                    (100, 100, 60, 100),
                ] {
                    scenario += 1;
                    // Exercise both quality clamping and independent anchor bits.
                    let values = (0..size)
                        .map(|index| {
                            let key = (index * 13 % 7) as u64;
                            let raw = ((index * 29 + 3) % 256) as u64;
                            (key << 8) | raw
                        })
                        .collect::<Vec<_>>();
                    let (reference_dir, reference_path) =
                        fixture(&root, &format!("reference-{scenario}"), &values, &[]);
                    let (candidate_dir, candidate_path) =
                        fixture(&root, &format!("candidate-{scenario}"), &values, &[]);
                    let mut config = options(&root, max_records, keep_temps);
                    config.min_count = thresholds.0;
                    config.rescue_min_count = thresholds.1;
                    config.rescue_min_mean_quality = thresholds.2;
                    config.rescue_min_anchor_count = thresholds.3;
                    let expected = finish_compact_narrow_bucket_reference(
                        &config,
                        &reference_dir,
                        &reference_path,
                        0,
                    )
                    .unwrap();
                    let observed =
                        finish_compact_narrow_bucket(&config, &candidate_dir, &candidate_path, 0)
                            .unwrap();
                    assert_eq!(observed, expected, "scenario={scenario}");
                    assert_eq!(
                        aggregates(&candidate_dir),
                        aggregates(&reference_dir),
                        "scenario={scenario}"
                    );
                }
            }
        }
    }
    std::fs::remove_dir_all(root).unwrap();
}

#[test]
fn single_chunk_preserves_anchor_rescue_and_quality_boundaries() {
    let root = std::env::temp_dir().join(format!(
        "mintx-single-chunk-evidence-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    let values = [
        (1 << 8) | 0,
        (1 << 8) | 1,
        (1 << 8) | 2,
        (2 << 8) | 40,
        (2 << 8) | 40 | ANCHOR_EVIDENCE_TAG as u64,
        (3 << 8) | 29,
        (3 << 8) | 30 | ANCHOR_EVIDENCE_TAG as u64,
        (4 << 8) | 30,
        (4 << 8) | 30 | ANCHOR_EVIDENCE_TAG as u64,
        (5 << 8) | 60,
        (5 << 8) | 60,
        (6 << 8) | 255,
    ];
    for max_records in [1, 2, values.len(), values.len() + 1, 64] {
        let (dir, path) = fixture(&root, &format!("records-{max_records}"), &values, &[]);
        let result =
            finish_compact_narrow_bucket(&options(&root, max_records, false), &dir, &path, 0)
                .unwrap();
        assert_eq!(
            result,
            vec![
                KmerCount {
                    bits: 1,
                    count: 3,
                    quality_sum: 3,
                    anchor_count: 0
                },
                KmerCount {
                    bits: 2,
                    count: 2,
                    quality_sum: 80,
                    anchor_count: 1
                },
                KmerCount {
                    bits: 4,
                    count: 2,
                    quality_sum: 60,
                    anchor_count: 1
                },
            ]
        );
    }
    std::fs::remove_dir_all(root).unwrap();
}

#[test]
fn single_chunk_rejects_truncation_at_and_across_chunk_boundary() {
    let root = std::env::temp_dir().join(format!(
        "mintx-single-chunk-truncated-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    for full_records in [0, 2, 3, 4] {
        for tail_len in 1..COMPACT_OBSERVATION_BYTES {
            for keep_temps in [false, true] {
                let scenario = format!("n{full_records}-tail{tail_len}-keep{keep_temps}");
                let values = vec![(42 << 8) | 40; full_records];
                let tail = vec![0; tail_len];
                let (reference_dir, reference_path) =
                    fixture(&root, &format!("reference-{scenario}"), &values, &tail);
                let (candidate_dir, candidate_path) =
                    fixture(&root, &format!("candidate-{scenario}"), &values, &tail);
                let config = options(&root, 3, keep_temps);
                let expected = finish_compact_narrow_bucket_reference(
                    &config,
                    &reference_dir,
                    &reference_path,
                    0,
                )
                .unwrap_err();
                let observed =
                    finish_compact_narrow_bucket(&config, &candidate_dir, &candidate_path, 0)
                        .unwrap_err();
                assert_eq!(observed.to_string(), expected.to_string());
                assert_eq!(
                    observed.to_string(),
                    "truncated compact k-mer observation record"
                );
                assert_eq!(aggregates(&candidate_dir), aggregates(&reference_dir));
            }
        }
    }
    std::fs::remove_dir_all(root).unwrap();
}

fn finish_compact_narrow_bucket_reference(
    options: &CountOptions,
    run_dir: &Path,
    path: &Path,
    bucket: usize,
) -> Result<Vec<KmerCount>> {
    let mut reader = BufReader::new(File::open(path)?);
    let mut chunks = Vec::new();
    loop {
        let mut observations = Vec::<u64>::with_capacity(options.max_records_in_memory);
        for _ in 0..options.max_records_in_memory {
            match read_compact_observation::<COMPACT_OBSERVATION_BYTES>(&mut reader)? {
                Some(value) => observations.push(value),
                None => break,
            }
        }
        if observations.is_empty() {
            break;
        }
        observations.sort_unstable();
        let chunk = run_dir.join(format!("bucket-{bucket:05}-chunk-{:05}.agg", chunks.len()));
        write_aggregated_compact_chunk(&chunk, &observations)?;
        chunks.push(chunk);
    }
    drop(reader);
    finish_chunks(chunks, options)
}

#[test]
fn compact_budget_accepts_only_combined_input_and_output_within_original_chunk_bytes() {
    let root = std::env::temp_dir();
    let mut config = options(&root, 1000, false);
    config.min_count = 1;
    config.rescue_min_count = 1;
    let limit = config.max_records_in_memory * size_of::<u64>()
        / (size_of::<u64>() + size_of::<KmerCount>());
    for size in [0, limit - 1, limit, limit + 1, 999, 1000] {
        let mut values = Vec::with_capacity(size);
        values.extend((0..size).map(|key| ((key as u64) << 8) | 40));
        let output = collect_compact_bucket_within_budget(&values, values.capacity(), &config);
        if size <= limit {
            let output = output.expect("the original chunk byte budget covers exact output");
            assert_eq!(output.len(), size);
            for (key, entry) in output.iter().enumerate() {
                assert_eq!(
                    *entry,
                    KmerCount {
                        bits: key as u128,
                        count: 1,
                        quality_sum: 40,
                        anchor_count: 0
                    }
                );
            }
            assert!(
                values.capacity() * size_of::<u64>() + output.capacity() * size_of::<KmerCount>()
                    <= config.max_records_in_memory * size_of::<u64>()
            );
        } else {
            assert!(
                output.is_none(),
                "cannot add output beyond the configured byte budget"
            );
        }
    }
    // Capacity, not just the initialized input length, consumes the budget.
    let mut spare = Vec::with_capacity(999);
    spare.push(40);
    assert!(collect_compact_bucket_within_budget(&spare, spare.capacity(), &config).is_none());
}

#[test]
fn compact_budget_handles_empty_output_without_extra_allocation() {
    let root = std::env::temp_dir();
    let mut config = options(&root, 1000, false);
    config.min_count = u32::MAX;
    config.rescue_min_count = u32::MAX;
    let mut values = Vec::with_capacity(750);
    values.extend((0..750).map(|key| ((key as u64) << 8) | 40));
    let output = collect_compact_bucket_within_budget(&values, values.capacity(), &config).unwrap();
    assert!(output.is_empty());
    assert_eq!(output.capacity(), 0);
    let full = vec![40; 1000];
    assert!(collect_compact_bucket_within_budget(&full, full.capacity(), &config).is_none());
}

#[test]
fn compact_budget_and_spill_paths_match_public_counter_across_encoded_widths() {
    let root = std::env::temp_dir().join(format!("mintx-budget-widths-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let mut state = 0x1234_5678_u64;
    let sequence = (0..200)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            decode_base(state as u8)
        })
        .collect::<Vec<_>>();
    let quality = vec![b'I'; sequence.len()];
    for k in [3, 24, 25, 27, 28, 29, 32, 33, 63] {
        for threads in [1, 2] {
            let mut expected = None;
            for keep_temps in [true, false] {
                let mut config = options(
                    &root.join(format!("k{k}-t{threads}-keep{keep_temps}")),
                    10000,
                    keep_temps,
                );
                config.k = k;
                config.buckets = 2;
                config.threads = threads;
                let mut counter = ExactBucketCounter::new(config).unwrap();
                for _ in 0..6 {
                    counter.ingest(&sequence, Some(&quality)).unwrap();
                }
                let spectrum = counter.finish().unwrap();
                let bytes_per_record = match k {
                    3..=24 if !keep_temps => 7,
                    3..=28 => 8,
                    29..=32 => 9,
                    _ => 17,
                };
                assert_eq!(
                    spectrum.temporary_bytes,
                    spectrum.observations * bytes_per_record
                );
                let result = (
                    spectrum.entries,
                    spectrum.observations,
                    spectrum.invalid_windows,
                );
                if let Some(expected) = &expected {
                    assert_eq!(&result, expected, "k={k}, threads={threads}");
                } else {
                    expected = Some(result);
                }
            }
        }
    }
    std::fs::remove_dir_all(root).unwrap();
}

#[test]
fn compact_budget_tally_matches_frozen_filter_at_rescue_and_limit_boundaries() {
    let root =
        std::env::temp_dir().join(format!("mintx-single-chunk-tally-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&root);
    let mut values = Vec::new();
    for key in 0..64_u64 {
        for evidence in 0..(key % 5 + 1) {
            values.push((key << 8) | ((key * 29 + evidence * 13) % 256));
        }
    }
    values.sort_unstable();
    for (scenario, thresholds) in [
        (0, 0, 0, 0),
        (1, 2, 30, 1),
        (2, 2, 30, 1),
        (3, 2, 30, 1),
        (u32::MAX, 0, 0, 0),
        (u32::MAX, 2, 30, 1),
        (u32::MAX, 2, 60, 2),
        (u32::MAX, 2, 61, 0),
        (u32::MAX, u32::MAX, 0, 0),
    ]
    .into_iter()
    .enumerate()
    {
        let (dir, path) = fixture(&root, &format!("scenario-{scenario}"), &values, &[]);
        let mut config = options(&root, 1000, false);
        config.min_count = thresholds.0;
        config.rescue_min_count = thresholds.1;
        config.rescue_min_mean_quality = thresholds.2;
        config.rescue_min_anchor_count = thresholds.3;
        let expected = finish_compact_narrow_bucket_reference(&config, &dir, &path, 0)
            .unwrap()
            .len();
        for limit in [0, 1, expected.saturating_sub(1), expected, expected + 1] {
            assert_eq!(
                count_retained_compact_entries(&values, &config, limit),
                (expected <= limit).then_some(expected),
                "scenario={scenario}, limit={limit}"
            );
        }
    }
    std::fs::remove_dir_all(root).unwrap();
}

#[test]
fn short_compact_observations_keep_all_bits_and_reject_truncation() {
    let value = 0x00fe_dcba_9876_54c8_u64;
    let encoded = value.to_le_bytes();
    let mut full = &encoded[..7];
    assert_eq!(
        read_compact_observation::<7>(&mut full).unwrap(),
        Some(value)
    );
    assert_eq!(read_compact_observation::<7>(&mut full).unwrap(), None);
    for tail in 1..7 {
        let mut partial = &encoded[..tail];
        assert!(read_compact_observation::<7>(&mut partial)
            .unwrap_err()
            .to_string()
            .contains("truncated compact"));
    }
}

#[test]
fn short_compact_batch_keeps_boundary_records_and_checks_tail() {
    let values = [0_u64, 0x00fe_dcba_9876_54c8, 0x0012_3456_789a_bc34, 0xff];
    let mut bytes = values
        .iter()
        .flat_map(|value| value.to_le_bytes().into_iter().take(7))
        .collect::<Vec<_>>();
    bytes.extend_from_slice(&[1, 2, 3]);
    let mut input = BufReader::with_capacity(10, bytes.as_slice());
    let mut output = Vec::new();
    read_compact_observation_batch::<7>(&mut input, &mut output, 2).unwrap();
    assert_eq!(output, values[..2]);
    output.clear();
    assert!(
        read_compact_observation_batch::<7>(&mut input, &mut output, 3)
            .unwrap_err()
            .to_string()
            .contains("truncated compact")
    );
    assert_eq!(output, values[2..]);
}
