//! Bounded correction workers; the exact counter remains the single writer.

use std::path::PathBuf;
use std::sync::mpsc;
use std::thread;

use anyhow::Result;
use mintx_io::{Reader, Record};
use mintx_kmer::{
    correct_isolated_substitutions, minimum_window_qualities, two_anchor_window_evidence,
    ExactBucketCounter, ExactKmerSet,
};

const BATCH_READS: usize = 512;

#[derive(Clone, Copy)]
pub(crate) struct CorrectionOptions {
    pub k: usize,
    pub min_gain: usize,
    pub min_solid_windows: usize,
    pub anchor_quality: u8,
    pub max_weak_run: usize,
}

#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct CorrectionStats {
    pub corrected_reads: u64,
    pub corrected_bases: u64,
    pub anchored_reads: u64,
}

struct CorrectedRead {
    sequence: Vec<u8>,
    original_quality: Option<Vec<u8>>,
    window_quality: Vec<u8>,
    anchored_windows: Vec<bool>,
    edits: usize,
    rescued_windows: usize,
}

fn prepare(
    record: Record,
    solid: &ExactKmerSet,
    options: CorrectionOptions,
    keep_original_quality: bool,
) -> Result<CorrectedRead> {
    let (sequence, edits) = correct_isolated_substitutions(
        &record.seq,
        solid,
        options.min_gain,
        options.min_solid_windows,
    );
    let original = minimum_window_qualities(&record.seq, record.qual.as_deref(), options.k)?;
    let (mut window_quality, anchored_windows, rescued_windows) = two_anchor_window_evidence(
        &sequence,
        solid,
        options.anchor_quality,
        options.max_weak_run,
    );
    for (quality, original) in window_quality.iter_mut().zip(original) {
        *quality = (*quality).max(original);
    }
    Ok(CorrectedRead {
        sequence,
        original_quality: if keep_original_quality {
            record.qual
        } else {
            None
        },
        window_quality,
        anchored_windows,
        edits,
        rescued_windows,
    })
}

fn ingest(
    read: CorrectedRead,
    counter: &mut ExactBucketCounter,
    exclude: Option<&ExactKmerSet>,
    adaptive_high_counter: Option<&mut ExactBucketCounter>,
    stats: &mut CorrectionStats,
) -> Result<()> {
    counter.ingest_window_evidence_excluding(
        &read.sequence,
        &read.window_quality,
        Some(&read.anchored_windows),
        exclude,
    )?;
    if let Some(counter) = adaptive_high_counter {
        counter.ingest(&read.sequence, read.original_quality.as_deref())?;
    }
    stats.corrected_reads += u64::from(read.edits > 0);
    stats.corrected_bases += read.edits as u64;
    stats.anchored_reads += u64::from(read.rescued_windows > 0);
    Ok(())
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn ingest_paths(
    paths: &[(PathBuf, bool)],
    threads: usize,
    options: CorrectionOptions,
    solid: &ExactKmerSet,
    counter: &mut ExactBucketCounter,
    exclude: Option<&ExactKmerSet>,
    mut adaptive_high_counter: Option<&mut ExactBucketCounter>,
) -> Result<CorrectionStats> {
    let mut stats = CorrectionStats::default();
    let keep_original_quality = adaptive_high_counter.is_some();
    // Reserve one thread for FASTQ parsing and one for bucket serialization.
    // Small thread caps use exactly the original serial computation.
    if threads <= 2 {
        for (path, reverse) in paths {
            let mut reader = Reader::from_path(path)?;
            while let Some(mut record) = reader.next_record()? {
                if *reverse {
                    record.reverse_complement_in_place();
                }
                ingest(
                    prepare(record, solid, options, keep_original_quality)?,
                    counter,
                    exclude,
                    adaptive_high_counter.as_deref_mut(),
                    &mut stats,
                )?;
            }
        }
        return Ok(stats);
    }
    let worker_count = threads - 2;
    thread::scope(|scope| -> Result<()> {
        let (output_sender, output_receiver) =
            mpsc::sync_channel::<Result<Vec<CorrectedRead>>>(worker_count * 2);
        let mut senders = Vec::with_capacity(worker_count);
        let mut workers = Vec::with_capacity(worker_count);
        for _ in 0..worker_count {
            let (sender, receiver) = mpsc::sync_channel::<Vec<Record>>(2);
            senders.push(sender);
            let output = output_sender.clone();
            workers.push(scope.spawn(move || -> Result<()> {
                for batch in receiver {
                    let prepared = batch
                        .into_iter()
                        .map(|record| prepare(record, solid, options, keep_original_quality))
                        .collect::<Result<Vec<_>>>();
                    let failed = prepared.is_err();
                    output
                        .send(prepared)
                        .map_err(|_| anyhow::anyhow!("v2 correction result consumer stopped"))?;
                    if failed {
                        break;
                    }
                }
                Ok(())
            }));
        }
        drop(output_sender);
        let producer = scope.spawn(move || -> Result<()> {
            let mut target = 0;
            for (path, reverse) in paths {
                let mut reader = Reader::from_path(path)?;
                let mut batch = Vec::with_capacity(BATCH_READS);
                while let Some(mut record) = reader.next_record()? {
                    if *reverse {
                        record.reverse_complement_in_place();
                    }
                    batch.push(record);
                    if batch.len() == BATCH_READS {
                        let full = std::mem::replace(&mut batch, Vec::with_capacity(BATCH_READS));
                        senders[target]
                            .send(full)
                            .map_err(|_| anyhow::anyhow!("v2 correction worker stopped"))?;
                        target = (target + 1) % worker_count;
                    }
                }
                if !batch.is_empty() {
                    senders[target]
                        .send(batch)
                        .map_err(|_| anyhow::anyhow!("v2 correction worker stopped"))?;
                    target = (target + 1) % worker_count;
                }
            }
            Ok(())
        });
        // Completion order does not affect exact integer counts or qualities.
        // finish() sorts keys before graph construction, so outputs stay stable.
        for batch in output_receiver {
            for read in batch? {
                ingest(
                    read,
                    counter,
                    exclude,
                    adaptive_high_counter.as_deref_mut(),
                    &mut stats,
                )?;
            }
        }
        producer
            .join()
            .map_err(|_| anyhow::anyhow!("v2 correction reader panicked"))??;
        for worker in workers {
            worker
                .join()
                .map_err(|_| anyhow::anyhow!("v2 correction worker panicked"))??;
        }
        Ok(())
    })?;
    Ok(stats)
}

#[cfg(test)]
mod tests {
    use std::fs;

    use mintx_cdbg::spectrum_from_counts;
    use mintx_kmer::{CountOptions, Spectrum};

    use super::*;

    fn counter(root: &std::path::Path, k: usize) -> ExactBucketCounter {
        ExactBucketCounter::new(CountOptions {
            k,
            buckets: 4,
            max_records_in_memory: 113,
            min_count: 3,
            rescue_min_count: 2,
            rescue_min_mean_quality: 30,
            rescue_min_anchor_count: 1,
            work_dir: root.to_path_buf(),
            keep_temps: false,
            threads: 2,
        })
        .unwrap()
    }

    fn options() -> CorrectionOptions {
        CorrectionOptions {
            k: 5,
            min_gain: 2,
            min_solid_windows: 2,
            anchor_quality: 60,
            max_weak_run: 8,
        }
    }

    fn same_spectrum(left: &Spectrum, right: &Spectrum) {
        assert_eq!(left.entries, right.entries);
        assert_eq!(left.observations, right.observations);
        assert_eq!(left.invalid_windows, right.invalid_windows);
        assert_eq!(left.temporary_bytes, right.temporary_bytes);
    }

    #[test]
    fn queued_reads_keep_original_quality_only_for_the_high_k_counter() {
        let seq = b"AACCGTTAGGCA";
        let counts = seq.windows(5).map(|word| (word, 5)).collect::<Vec<_>>();
        let solid = ExactKmerSet::from_spectrum(&spectrum_from_counts(&counts, 5), 5).unwrap();
        let record = Record {
            id: "r".into(),
            seq: seq.to_vec(),
            qual: Some(b"!I!I!I!I!I!I".to_vec()),
        };
        let ordinary = prepare(record.clone(), &solid, options(), false).unwrap();
        let high = prepare(record.clone(), &solid, options(), true).unwrap();
        assert!(ordinary.original_quality.is_none());
        assert_eq!(high.original_quality, record.qual);
        assert_eq!(ordinary.window_quality, high.window_quality);
    }

    #[test]
    fn bounded_workers_preserve_correction_counts_quality_anchors_and_high_k() {
        let root =
            std::env::temp_dir().join(format!("mintx-correction-parallel-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let truth = b"AACCGTTAGGCA";
        let counts = truth.windows(5).map(|s| (s, 5)).collect::<Vec<_>>();
        let solid = ExactKmerSet::from_spectrum(&spectrum_from_counts(&counts, 5), 5).unwrap();
        let mut text = String::new();
        for i in 0..1701 {
            let sequence = match i % 6 {
                0 => "AACCGTTAGGCA",
                1 => "AACCGCTAGGCA",
                2 => "AACNNTTAGGCA",
                3 => "AA",
                4 => "AACCGTTACGCA",
                _ => "TGCCTAACGGTT",
            };
            text.push_str(&format!(
                "@r{i}\n{sequence}\n+\n{}\n",
                if i % 3 == 0 { "!" } else { "I" }.repeat(sequence.len())
            ));
        }
        let path = root.join("reads.fq");
        fs::write(&path, text).unwrap();
        for exclude in [None, Some(&solid)] {
            let paths = vec![(path.clone(), false), (path.clone(), true)];
            let mut serial = counter(&root.join("serial"), 5);
            let mut serial_high = counter(&root.join("serial-high"), 7);
            let serial_stats = ingest_paths(
                &paths,
                1,
                options(),
                &solid,
                &mut serial,
                exclude,
                Some(&mut serial_high),
            )
            .unwrap();
            assert!(serial_stats.corrected_reads > 0);
            let serial = serial.finish().unwrap();
            let serial_high = serial_high.finish().unwrap();
            for threads in [3, 6] {
                let mut parallel = counter(&root.join("parallel"), 5);
                let mut parallel_high = counter(&root.join("parallel-high"), 7);
                let stats = ingest_paths(
                    &paths,
                    threads,
                    options(),
                    &solid,
                    &mut parallel,
                    exclude,
                    Some(&mut parallel_high),
                )
                .unwrap();
                assert_eq!(serial_stats, stats);
                same_spectrum(&serial, &parallel.finish().unwrap());
                same_spectrum(&serial_high, &parallel_high.finish().unwrap());
            }
        }
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn parallel_reader_errors_propagate_after_queued_batches() {
        let root =
            std::env::temp_dir().join(format!("mintx-correction-error-{}", std::process::id()));
        fs::create_dir_all(&root).unwrap();
        let path = root.join("broken.fq");
        let mut text = "@r\nAACCGTTAGGCA\n+\nIIIIIIIIIIII\n".repeat(BATCH_READS * 5);
        text.push_str("@broken\nAACCG\n+\nI\n");
        fs::write(&path, text).unwrap();
        let solid = ExactKmerSet::from_spectrum(&Spectrum::default(), 5).unwrap();
        let mut counter = counter(&root, 5);
        let error = ingest_paths(
            &[(path, false)],
            5,
            options(),
            &solid,
            &mut counter,
            None,
            None,
        )
        .unwrap_err();
        assert!(error.to_string().contains("quality"));
        drop(counter);
        fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn parallel_counter_errors_release_backpressured_workers_and_reader() {
        let root = std::env::temp_dir().join(format!(
            "mintx-correction-consumer-error-{}",
            std::process::id()
        ));
        fs::create_dir_all(&root).unwrap();
        let path = root.join("reads.fq");
        fs::write(
            &path,
            "@r\nAACCGTTAGGCA\n+\nIIIIIIIIIIII\n".repeat(BATCH_READS * 40),
        )
        .unwrap();
        let solid = ExactKmerSet::from_spectrum(&Spectrum::default(), 5).unwrap();
        // Preparation produces k=5 window evidence; k=7 ingestion must reject
        // its length, while the producer and workers have bounded queues full.
        let mut counter = counter(&root.join("counter"), 7);
        let error = ingest_paths(
            &[(path, false)],
            5,
            options(),
            &solid,
            &mut counter,
            None,
            None,
        )
        .unwrap_err();
        assert!(error.to_string().contains("window-quality length mismatch"));
        drop(counter);
        fs::remove_dir_all(root).unwrap();
    }
}
