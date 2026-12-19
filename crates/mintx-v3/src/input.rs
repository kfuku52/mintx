use std::path::Path;
use std::sync::mpsc::sync_channel;

use anyhow::{ensure, Context, Result};
use mintx_io::{normalized_pair_id, Reader, Record};

use crate::graph::{Builder, Fragments, Graph, Prepared};
use crate::overlap::Overlap;

#[derive(Default)]
pub(crate) struct InputStats {
    pub records: u64,
    pub bases: u64,
    pub merged: u64,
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
}

fn automatic_k(sample: &[Fragment]) -> usize {
    let mut lengths = sample.iter().map(|f| f.left.seq.len()).collect::<Vec<_>>();
    let middle = lengths.len() / 2;
    let median = *lengths.select_nth_unstable(middle).1;
    ((median / 4) | 1).clamp(15, 31)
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
) -> Result<(Graph, Fragments, InputStats)> {
    let mut input = Input {
        left: Reader::from_path(left)?,
        right: right.map(Reader::from_path).transpose()?,
        index: 0,
    };
    let mut sample = Vec::new();
    for _ in 0..256 {
        let Some(fragment) = input.next()? else { break };
        sample.push(fragment);
        if requested_k != 0 {
            break;
        }
    }
    ensure!(!sample.is_empty(), "input contains no reads");
    let k = if requested_k == 0 {
        automatic_k(&sample)
    } else {
        requested_k
    };
    let mut stream = sample
        .into_iter()
        .map(Ok)
        .chain(std::iter::from_fn(|| input.next().transpose()));
    let mut batch = || {
        stream
            .by_ref()
            .take(BATCH_SIZE)
            .collect::<Result<Vec<_>>>()
            .context("reading RNA fragments")
    };
    let mut builder = Builder::new(k);
    let mut stats = InputStats::default();
    let mut consume = |(prepared, input): (Prepared, InputStats)| -> Result<()> {
        stats.records += input.records;
        stats.bases += input.bases;
        stats.merged += input.merged;
        builder.consume(prepared)
    };
    if threads == 1 {
        let mut overlap = Overlap::default();
        loop {
            let records = batch()?;
            if records.is_empty() {
                break;
            }
            consume(prepare(records, &mut overlap, k))?;
        }
    } else {
        pipeline(&mut batch, consume, k, threads)?;
    }
    let (graph, fragments) = builder.finish();
    Ok((graph, fragments, stats))
}

const BATCH_SIZE: usize = 1024;

/// A reader, optional preparation workers and a single ordered graph writer.
/// Each queue holds one batch. Dispatch and collect in the same round-robin
/// order so vertex IDs, tie breaks and output order never depend on timing.
fn pipeline(
    batch: &mut impl FnMut() -> Result<Vec<Fragment>>,
    mut consume: impl FnMut((Prepared, InputStats)) -> Result<()> + Send,
    k: usize,
    threads: usize,
) -> Result<()> {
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
            let mut overlap = Overlap::default();
            loop {
                let records = batch()?;
                if records.is_empty() || send.send(prepare(records, &mut overlap, k)).is_err() {
                    break;
                }
            }
        } else {
            let mut jobs = Vec::with_capacity(workers);
            for send in outputs {
                let (job, tasks) = sync_channel(1);
                jobs.push(job);
                std::thread::Builder::new().spawn_scoped(scope, move || {
                    let mut overlap = Overlap::default();
                    for records in tasks {
                        if send.send(prepare(records, &mut overlap, k)).is_err() {
                            break;
                        }
                    }
                })?;
            }
            for send in jobs.iter().cycle() {
                let records = batch()?;
                if records.is_empty() || send.send(records).is_err() {
                    break;
                }
            }
        }
        // Dropping the senders lets the writer drain the last partial round.
        // A disconnected consumer reports its original graph error here.
        writer.join().expect("graph writer panicked")
    })
}

fn prepare(records: Vec<Fragment>, overlap: &mut Overlap, k: usize) -> (Prepared, InputStats) {
    let mut prepared = Prepared::default();
    let mut stats = InputStats::default();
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
            if overlap.merge(&mut left, b) {
                stats.merged += 1;
                right = None;
            }
        }
        prepared.push(trim_tail(&left.seq), k, right.is_none());
        if let Some(b) = right {
            prepared.push(trim_tail(&b.seq), k, true);
        }
    }
    (prepared, stats)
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
    fn pipeline_preserves_order_including_partial_rounds() {
        for threads in [2, 3, 4, 7] {
            for count in [0, 1, 4, 5, 13] {
                let mut input = (1..=count).map(reads);
                let mut seen = Vec::new();
                pipeline(
                    &mut || Ok(input.next().unwrap_or_default()),
                    |(_, stats)| {
                        seen.push(stats.records);
                        Ok(())
                    },
                    25,
                    threads,
                )
                .unwrap();
                assert_eq!(seen, (1..=count as u64).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn pipeline_propagates_read_and_graph_errors_with_batches_in_flight() {
        for threads in [2, 3, 5] {
            let mut left = 20;
            let error = pipeline(
                &mut || {
                    ensure!(left > 0, "malformed record");
                    left -= 1;
                    Ok(reads(3))
                },
                |_| Ok(()),
                25,
                threads,
            )
            .unwrap_err();
            assert_eq!(error.to_string(), "malformed record");
            let error = pipeline(
                &mut || Ok(reads(3)),
                |_| anyhow::bail!("graph error"),
                25,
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
