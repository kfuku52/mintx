mod correct;
mod spectrum;

use std::path::Path;
use std::sync::mpsc::sync_channel;

use anyhow::{ensure, Context, Result};
use mintx_io::{normalized_pair_id, Reader, Record};

use crate::graph::{Builder, Fragments, Graph, Prepared};
use crate::overlap::{self, Overlap};
use crate::Correction;
use correct::{Corrector, Sample};
use spectrum::Spectrum;

#[derive(Default)]
pub(crate) struct InputStats {
    pub records: u64,
    pub bases: u64,
    pub merged: u64,
    pub adapter_clipped_pairs: u64,
    pub adapter_clipped_bases: u64,
    pub overlap: overlap::Sample,
    pub sample: Sample,
    pub correction: bool,
    pub corrected_bases: u64,
    pub corrected_reads: u64,
}

struct Fragment {
    left: Record,
    right: Option<Record>,
}

struct Input {
    left: Reader,
    right: Option<Reader>,
    index: u64,
}

impl Input {
    fn next(&mut self) -> Result<Option<Fragment>> {
        let left = self.left.next_record()?;
        let right = match &mut self.right {
            None => None,
            Some(reader) => {
                let mate = reader.next_record()?;
                ensure!(
                    left.is_some() == mate.is_some(),
                    "mate files have different record counts at pair {}",
                    self.index + 1
                );
                mate
            }
        };
        let Some(left) = left else { return Ok(None) };
        self.index += 1;
        if let Some(b) = &right {
            ensure!(
                normalized_pair_id(&left.id) == normalized_pair_id(&b.id),
                "mate ID mismatch at pair {}: {} and {}",
                self.index,
                left.id,
                b.id
            );
        }
        Ok(Some(Fragment { left, right }))
    }

    /// Short reads and single-end libraries can yield too few repeated
    /// contexts in the initial prefix. Grow it only while the estimate is
    /// inconclusive, bounding both the bases and the number of records.
    fn sample(
        &mut self,
        requested_k: usize,
        correction: Correction,
    ) -> Result<(Vec<Fragment>, Sample)> {
        const MAX_BASES: usize = 4_000_000;
        const MAX_READS: usize = 65_536;
        let paired = self.right.is_some();
        let mut limit = if correction == Correction::Auto {
            8192
        } else if paired {
            overlap::SAMPLE_PAIRS
        } else if requested_k == 0 {
            256
        } else {
            1
        };
        let max_fragments = if paired { MAX_READS / 2 } else { MAX_READS };
        let mut fragments = Vec::new();
        let mut bases = 0;
        let mut estimate = Sample::default();
        loop {
            while fragments.len() < limit && (fragments.len() < 256 || bases < MAX_BASES) {
                let Some(fragment) = self.next()? else { break };
                bases +=
                    fragment.left.seq.len() + fragment.right.as_ref().map_or(0, |r| r.seq.len());
                fragments.push(fragment);
            }
            if correction != Correction::Auto || fragments.len() == estimate.fragments {
                break;
            }
            estimate = Sample::measure(&fragments);
            if estimate.sufficient()
                || fragments.len() < limit
                || bases >= MAX_BASES
                || limit >= max_fragments
            {
                break;
            }
            limit *= 2;
        }
        ensure!(!fragments.is_empty(), "input contains no reads");
        Ok((fragments, estimate))
    }
}

fn automatic_k(sample: &[Fragment], correct: bool) -> usize {
    let mut lengths = sample
        .iter()
        .take(256)
        .map(|f| f.left.seq.len())
        .collect::<Vec<_>>();
    let middle = lengths.len() / 2;
    let median = *lengths.select_nth_unstable(middle).1;
    // A quarter of a short read gives too many repeat collisions. Increase
    // the floor gradually from 17 at 40 bases to 23 at 70. Corrected reads
    // can support slightly longer exact matches.
    let cap = if correct { 25 } else { 23 };
    let floor = (median / 5 + 9).min(cap);
    (floor.max(median / 4) | 1).clamp(15, 31)
}

// Terminal poly(A) and reverse-strand poly(T) runs connect otherwise unrelated
// molecules. Keep a short anchor at the start of a tail. Leave internal runs
// untouched, including those spanning the interior of a long fragment.
fn trim_tail(seq: &[u8]) -> &[u8] {
    const RUN: usize = 13;
    const FLANK: usize = 16;
    let head = seq.len().min(RUN + FLANK);
    let tail = seq.len() - head;
    let end = seq[tail..]
        .windows(RUN)
        .position(|w| w == [b'A'; RUN])
        .map_or(seq.len(), |p| tail + p + 3);
    let start = seq[..head.min(end)]
        .windows(RUN)
        .rposition(|w| w == [b'T'; RUN])
        .map_or(0, |p| p + RUN - 3);
    &seq[start..end]
}

pub(crate) fn load(
    left: &Path,
    right: Option<&Path>,
    requested_k: usize,
    threads: usize,
    correction: Correction,
) -> Result<(Graph, Fragments, InputStats)> {
    let mut input = Input {
        left: Reader::from_path(left)?,
        right: right.map(Reader::from_path).transpose()?,
        index: 0,
    };
    let (sample, estimate) = input.sample(requested_k, correction)?;
    let pairs = overlap::Sample::measure(
        sample
            .iter()
            .filter_map(|f| Some((&f.left, f.right.as_ref()?))),
    );
    let mut stats = InputStats {
        correction: match correction {
            Correction::Auto => estimate.noisy(),
            Correction::On => true,
            Correction::Off => false,
        },
        sample: estimate,
        ..InputStats::default()
    };
    let k = if requested_k == 0 {
        automatic_k(&sample, stats.correction)
    } else {
        requested_k
    };
    let mut stream = sample
        .into_iter()
        .map(Ok)
        .chain(std::iter::from_fn(|| input.next().transpose()));
    let batch = || {
        let records = stream
            .by_ref()
            .take(BATCH_SIZE)
            .collect::<Result<Vec<_>>>()
            .context("reading RNA fragments")?;
        Ok((!records.is_empty()).then_some(records))
    };
    let mut builder = Builder::new(k);
    if stats.correction {
        // Keep merged bases and read boundaries only. This avoids reopening
        // the input, decompressing it twice or retaining names and qualities.
        let mut spectrum = Spectrum::new();
        let mut stored = std::collections::VecDeque::new();
        pipeline(
            batch,
            |records, worker| store(records, worker, &pairs),
            |(batch, counts)| {
                stats.add(counts);
                for seq in batch.sequences() {
                    spectrum.observe(seq);
                }
                stored.push_back(batch);
                Ok(())
            },
            threads,
        )?;
        pipeline(
            || Ok(stored.pop_front()),
            |batch, worker| batch.prepare(worker, &spectrum, k),
            |(prepared, counts)| {
                stats.add(counts);
                builder.consume(prepared)
            },
            threads,
        )?;
    } else {
        pipeline(
            batch,
            |records, overlap| {
                let mut prepared = Prepared::default();
                let counts = merge(records, overlap, &pairs, |seq, last| {
                    prepared.push(trim_tail(seq), k, last)
                });
                (prepared, counts)
            },
            |(prepared, counts)| {
                stats.add(counts);
                builder.consume(prepared)
            },
            threads,
        )?;
    }
    stats.overlap = pairs;
    let (graph, fragments) = builder.finish();
    Ok((graph, fragments, stats))
}

impl InputStats {
    fn add(&mut self, input: Self) {
        self.records += input.records;
        self.bases += input.bases;
        self.merged += input.merged;
        self.adapter_clipped_pairs += input.adapter_clipped_pairs;
        self.adapter_clipped_bases += input.adapter_clipped_bases;
        self.corrected_bases += input.corrected_bases;
        self.corrected_reads += input.corrected_reads;
    }
}

#[derive(Default)]
struct Stored {
    bases: Vec<u8>,
    ends: Vec<(usize, bool)>,
}

fn store(
    records: Vec<Fragment>,
    overlap: &mut Overlap,
    pairs: &overlap::Sample,
) -> (Stored, InputStats) {
    let mut batch = Stored::default();
    let counts = merge(records, overlap, pairs, |seq, last| {
        batch.bases.extend_from_slice(seq);
        batch.ends.push((batch.bases.len(), last));
    });
    (batch, counts)
}

impl Stored {
    fn sequences(&self) -> impl Iterator<Item = &[u8]> {
        let mut start = 0;
        self.ends.iter().map(move |&(end, _)| {
            let seq = &self.bases[start..end];
            start = end;
            seq
        })
    }

    fn prepare(
        mut self,
        worker: &mut Corrector,
        spectrum: &Spectrum,
        k: usize,
    ) -> (Prepared, InputStats) {
        let mut prepared = Prepared::default();
        let mut counts = InputStats::default();
        let mut start = 0;
        for (end, last) in self.ends {
            let seq = &mut self.bases[start..end];
            let n = worker.apply(seq, spectrum);
            counts.corrected_bases += n as u64;
            counts.corrected_reads += u64::from(n > 0);
            prepared.push(trim_tail(seq), k, last);
            start = end;
        }
        (prepared, counts)
    }
}

const BATCH_SIZE: usize = 1024;

/// A reader, optional preparation workers and a single ordered graph writer.
/// Each queue holds one batch. Dispatch and collect in the same round-robin
/// order so vertex IDs, tie breaks and output order never depend on timing.
fn pipeline<I: Send, O: Send, State: Default>(
    mut batch: impl FnMut() -> Result<Option<I>>,
    prepare: impl Fn(I, &mut State) -> O + Sync,
    mut consume: impl FnMut(O) -> Result<()> + Send,
    threads: usize,
) -> Result<()> {
    if threads == 1 {
        let mut state = State::default();
        while let Some(records) = batch()? {
            consume(prepare(records, &mut state))?;
        }
        return Ok(());
    }
    let prepare = &prepare;
    std::thread::scope(|scope| {
        let workers = threads - 2;
        let (mut outputs, results): (Vec<_>, Vec<_>) =
            (0..workers.max(1)).map(|_| sync_channel(1)).unzip();
        let writer = std::thread::Builder::new().spawn_scoped(scope, move || -> Result<()> {
            for receiver in results.iter().cycle() {
                let Ok(ready) = receiver.recv() else { break };
                consume(ready)?;
            }
            Ok(())
        })?;

        if workers == 0 {
            // With two threads, prepare on the reader and build on the writer.
            let send = outputs.pop().unwrap();
            let mut state = State::default();
            while let Some(records) = batch()? {
                if send.send(prepare(records, &mut state)).is_err() {
                    break;
                }
            }
        } else {
            let mut jobs = Vec::with_capacity(workers);
            for send in outputs {
                let (job, tasks) = sync_channel(1);
                jobs.push(job);
                std::thread::Builder::new().spawn_scoped(scope, move || {
                    let mut state = State::default();
                    for records in tasks {
                        if send.send(prepare(records, &mut state)).is_err() {
                            break;
                        }
                    }
                })?;
            }
            for send in jobs.iter().cycle() {
                let Some(records) = batch()? else { break };
                if send.send(records).is_err() {
                    break;
                }
            }
        }
        // Dropping the senders lets the writer drain the last partial round.
        // A disconnected consumer reports its original graph error here.
        writer.join().expect("graph writer panicked")
    })
}

fn merge(
    records: Vec<Fragment>,
    overlap: &mut Overlap,
    pairs: &overlap::Sample,
    mut observe: impl FnMut(&[u8], bool),
) -> InputStats {
    let mut stats = InputStats::default();
    let mode = pairs.mode();
    for Fragment {
        mut left,
        mut right,
    } in records
    {
        stats.records += 1;
        stats.bases += left.seq.len() as u64;
        if let Some(b) = &mut right {
            stats.records += 1;
            stats.bases += b.seq.len() as u64;
            b.reverse_complement_in_place();
            if overlap.merge(&mut left, b, mode) {
                stats.merged += 1;
                right = None;
            } else if let Some(n) = pairs.adapter_insert(&left.seq, &b.seq) {
                // The two 5' ends delimit the insert. The right mate is
                // already reversed. Preserve both observations and their
                // common fragment boundary in the absence of a valid merge.
                let end = n.min(left.seq.len());
                let start = b.seq.len().saturating_sub(n);
                stats.adapter_clipped_pairs += 1;
                stats.adapter_clipped_bases += (left.seq.len() - end + start) as u64;
                if n > 0 {
                    observe(&left.seq[..end], false);
                    observe(&b.seq[start..], true);
                }
                continue;
            }
        }
        observe(&left.seq, right.is_none());
        if let Some(b) = right {
            observe(&b.seq, true);
        }
    }
    stats
}

#[cfg(test)]
mod tests {
    use super::*;

    fn reads(n: usize) -> Vec<Fragment> {
        (0..n)
            .map(|_| Fragment {
                left: Record {
                    id: String::from("read"),
                    seq: b"ACGT".to_vec(),
                    qual: None,
                },
                right: None,
            })
            .collect()
    }

    #[test]
    fn automatic_k_uses_the_median_and_scales_down_for_very_short_reads() {
        let mut sample = reads(3);
        sample[2].left.seq.resize(500, b'A');
        for (length, plain, corrected) in [
            (24, 15, 15),
            (40, 17, 17),
            (50, 19, 19),
            (60, 21, 21),
            (75, 23, 25),
            (101, 25, 25),
            (150, 31, 31),
        ] {
            sample[1].left.seq.resize(length, b'A');
            assert_eq!(automatic_k(&sample, false), plain, "length {length}");
            assert_eq!(automatic_k(&sample, true), corrected, "length {length}");
        }
    }

    #[test]
    fn uninformative_noise_samples_have_a_read_limit_and_preserve_the_next_record() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("tiny.fa");
        let mut data = ">tiny\nACGT\n".repeat(32_768);
        data.push_str(">middle\nACGT\n");
        data.push_str(&">tiny\nACGT\n".repeat(32_767));
        data.push_str(">end\nACGT\n");
        std::fs::write(&path, data).unwrap();
        for (paired, n, next) in [(true, 32_768, "middle"), (false, 65_536, "end")] {
            let mut input = Input {
                left: Reader::from_path(&path).unwrap(),
                right: paired.then(|| Reader::from_path(&path).unwrap()),
                index: 0,
            };
            let (prefix, estimate) = input.sample(0, Correction::Auto).unwrap();
            assert_eq!(prefix.len(), n);
            assert_eq!(estimate.fragments, n);
            assert!(!estimate.sufficient());
            assert!(!estimate.noisy());
            assert_eq!(input.next().unwrap().unwrap().left.id, next);
        }
    }

    #[test]
    fn pipeline_preserves_order_including_partial_rounds() {
        for threads in [1, 2, 3, 4, 7] {
            for count in [0, 1, 4, 5, 13] {
                let mut input = (1..=count).map(reads);
                let mut seen = Vec::new();
                pipeline(
                    || Ok(input.next()),
                    |records, worker| store(records, worker, &overlap::Sample::default()),
                    |(_, stats)| {
                        seen.push(stats.records);
                        Ok(())
                    },
                    threads,
                )
                .unwrap();
                assert_eq!(seen, (1..=count as u64).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn pipeline_propagates_read_and_graph_errors_with_batches_in_flight() {
        for threads in [1, 2, 3, 5] {
            let mut left = 20;
            let error = pipeline(
                || {
                    ensure!(left > 0, "malformed record");
                    left -= 1;
                    Ok(Some(reads(3)))
                },
                |records, worker| store(records, worker, &overlap::Sample::default()),
                |_| Ok(()),
                threads,
            )
            .unwrap_err();
            assert_eq!(error.to_string(), "malformed record");
            let error = pipeline(
                || Ok(Some(reads(3))),
                |records, worker| store(records, worker, &overlap::Sample::default()),
                |_| anyhow::bail!("graph error"),
                threads,
            )
            .unwrap_err();
            assert_eq!(error.to_string(), "graph error");
        }
    }

    #[test]
    fn poly_a_clipping_respects_the_fragment_orientation_and_interior() {
        assert_eq!(trim_tail(b"TTTTTTTTTTTTTAGCCGT"), b"TTTAGCCGT");
        assert_eq!(trim_tail(b"AGCCGTAAAAAAAAAAAAAC"), b"AGCCGTAAA");
        let inside = b"CTGACCAACAAAAAAAAAAAAACCTTGTTAACTCCTTTTGATAA";
        assert_eq!(trim_tail(inside), inside);
    }
}
