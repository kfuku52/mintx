//! New edges are numbered in read order. A subsequent read often visits
//! consecutive IDs in the same order, or in reverse on the opposite strand.
//! Keep such runs until compaction assigns the final segment IDs.
use std::io::{Read, Seek, Write};
use std::path::{Path, PathBuf};

use anyhow::{ensure, Context, Result};

use crate::FragmentStorage;

use super::{Handle, Overhang};

const END: u8 = 1 << 7;
const RUN_BYTES: usize = 5;
const BLOCK_RUNS: usize = 1 << 18;
// Count encoded fragment data, independent of FASTA/FASTQ and compression.
const AUTO_RUNS: usize = (32 * 1024 * 1024_usize).div_ceil(RUN_BYTES);

#[derive(Default)]
pub(crate) struct Fragments {
    // Separate vectors avoid padding each length out to four bytes.
    starts: Vec<Handle>,
    lengths: Vec<u8>,
    pub tails: Vec<Overhang>,
    pub ends: Option<crate::scratch::Runs<Overhang>>,
    pub end_scratch_bytes: u64,
    block_runs: Option<usize>,
    spool: Option<Spool>,
    pending: Option<PathBuf>,
}

struct Spool {
    file: std::fs::File,
    blocks: Vec<usize>,
    buffer: Vec<u8>,
    fragments: u32,
}

fn fragment_count(lengths: &[u8]) -> u32 {
    let complete = lengths.iter().filter(|&&n| n & END != 0).count();
    let partial = lengths.last().is_some_and(|n| n & END == 0);
    u32::try_from(complete + usize::from(partial)).unwrap_or(u32::MAX)
}

fn offset(start: Handle, n: u8) -> Handle {
    let distance = 2 * u32::from(n);
    // Probing one past either end of the ID space gives a reserved handle.
    if start.strand() == 0 {
        Handle(start.0.wrapping_add(distance))
    } else {
        Handle(start.0.wrapping_sub(distance))
    }
}

impl Fragments {
    pub fn limit_buffers(&mut self, free: u64) {
        self.block_runs = Some(((free / 64) as usize).clamp(4096, BLOCK_RUNS));
    }

    pub fn spill_ends(&mut self, dir: Option<&Path>) -> Result<()> {
        if self.tails.is_empty() {
            return Ok(());
        }
        if self.ends.is_none() {
            self.ends = Some(crate::scratch::Runs::new(dir)?);
        }
        let ends = self.ends.as_mut().unwrap();
        ends.write(&mut self.tails)?;
        self.end_scratch_bytes = ends.written();
        self.tails = Vec::new();
        Ok(())
    }

    pub fn configure_storage(&mut self, mode: FragmentStorage, dir: Option<&Path>) -> Result<()> {
        match mode {
            FragmentStorage::Memory => {}
            FragmentStorage::Disk => {
                self.use_scratch(&dir.map_or_else(std::env::temp_dir, Path::to_owned))?
            }
            FragmentStorage::Auto => {
                if let Some(path) = dir {
                    ensure!(
                        path.is_dir(),
                        "invalid scratch directory {}",
                        path.display()
                    );
                }
                self.pending = Some(dir.map_or_else(std::env::temp_dir, Path::to_owned));
            }
        }
        Ok(())
    }

    #[cfg(test)]
    pub(crate) fn fail_writes(&mut self, read_only: std::fs::File) {
        self.spool = Some(Spool {
            file: read_only,
            blocks: Vec::new(),
            buffer: Vec::new(),
            fragments: 0,
        });
        self.block_runs = Some(1);
    }

    fn use_scratch(&mut self, dir: &Path) -> Result<()> {
        self.spool = Some(Spool {
            file: tempfile::tempfile_in(dir)
                .with_context(|| format!("creating fragment scratch file in {}", dir.display()))?,
            blocks: Vec::new(),
            buffer: Vec::new(),
            fragments: 0,
        });
        Ok(())
    }

    pub fn scratch_bytes(&self) -> usize {
        self.spool
            .as_ref()
            .map_or(0, |spool| spool.blocks.iter().sum::<usize>() * RUN_BYTES)
    }

    // No fragment can vote twice for the same canonical pair. Counts
    // saturate at u32::MAX, including for input split across many files.
    pub fn vote_bound(&self) -> u32 {
        self.spool
            .as_ref()
            .map_or(0, |s| s.fragments)
            .saturating_add(fragment_count(&self.lengths))
    }

    /// Flush at a complete fragment boundary. Keep the partially filled
    /// last block in memory. No names, bases or qualities enter the spool.
    pub(super) fn flush_batch(&mut self) -> Result<()> {
        self.flush_at(AUTO_RUNS)
    }

    fn flush_at(&mut self, threshold: usize) -> Result<()> {
        if self.starts.len() >= threshold && self.lengths.last().is_some_and(|n| n & END != 0) {
            if let Some(dir) = self.pending.take() {
                // Creation can fail on a node without local temporary storage.
                // All observations still reside in RAM at this point.
                if let Err(e) = self.use_scratch(&dir) {
                    eprintln!("mintx: {e:#}. Keeping fragment data in memory.");
                    return Ok(());
                }
                self.spill()?;
                // Do not keep the entire pre-switch allocation during replay.
                self.starts = Vec::new();
                self.lengths = Vec::new();
                return Ok(());
            }
        }
        if self.spool.is_some() && self.starts.len() >= self.block_runs.unwrap_or(BLOCK_RUNS) {
            self.spill()?;
        }
        Ok(())
    }

    fn spill(&mut self) -> Result<()> {
        let Some(spool) = &mut self.spool else {
            return Ok(());
        };
        if self.lengths.last().is_none_or(|n| n & END == 0) {
            return Ok(());
        }
        // The first automatic spill can contain many blocks. Bound both
        // the encoding buffer and the replay batch without splitting a vote.
        let mut start = 0;
        while start < self.starts.len() {
            let mut end = (start + self.block_runs.unwrap_or(BLOCK_RUNS)).min(self.starts.len());
            while self.lengths[end - 1] & END == 0 {
                end += 1;
            }
            spool.buffer.clear();
            for head in &self.starts[start..end] {
                spool.buffer.extend_from_slice(&head.0.to_le_bytes());
            }
            spool
                .file
                .write_all(&spool.buffer)
                .context("writing fragment starts")?;
            spool
                .file
                .write_all(&self.lengths[start..end])
                .context("writing fragment lengths")?;
            spool.blocks.push(end - start);
            start = end;
        }
        spool.fragments = spool
            .fragments
            .saturating_add(fragment_count(&self.lengths));
        self.starts.clear();
        self.lengths.clear();
        Ok(())
    }

    pub fn visit_batches(mut self, mut visit: impl FnMut(&Self) -> Result<()>) -> Result<()> {
        if let Some(mut spool) = self.spool.take() {
            spool.file.rewind()?;
            let mut batch = Self::default();
            for n in spool.blocks {
                spool.buffer.resize(n * 4, 0);
                spool
                    .file
                    .read_exact(&mut spool.buffer)
                    .context("reading fragment starts")?;
                batch.starts.clear();
                batch.starts.extend(
                    spool
                        .buffer
                        .as_chunks::<4>()
                        .0
                        .iter()
                        .map(|bytes| Handle(u32::from_le_bytes(*bytes))),
                );
                batch.lengths.resize(n, 0);
                spool
                    .file
                    .read_exact(&mut batch.lengths)
                    .context("reading fragment lengths")?;
                visit(&batch)?;
            }
        }
        visit(&self)
    }

    pub(super) fn push(&mut self, edge: Handle) {
        if let Some(n) = self.lengths.last_mut() {
            if *n < END - 1 && offset(*self.starts.last().unwrap(), *n) == edge {
                *n += 1;
                return;
            }
        }
        self.starts.push(edge);
        self.lengths.push(1);
    }

    pub fn finish_fragment(&mut self) {
        // Empty fragments cast no votes. Marking an existing boundary
        // again has no effect and consecutive fragments never share a run.
        if let Some(n) = self.lengths.last_mut() {
            *n |= END;
        }
    }

    pub fn runs(&self) -> impl Iterator<Item = impl Iterator<Item = (Handle, u8)> + '_> {
        let mut start = 0;
        self.lengths
            .split_inclusive(|n| n & END != 0)
            .map(move |lengths| {
                let heads = &self.starts[start..start + lengths.len()];
                start += lengths.len();
                heads
                    .iter()
                    .zip(lengths)
                    .map(|(&head, &n)| (head, n & !END))
            })
    }

    #[cfg(test)]
    fn iter(&self) -> impl Iterator<Item = impl Iterator<Item = Handle> + '_> {
        self.runs()
            .map(|runs| runs.flat_map(|(head, n)| (0..n).map(move |i| offset(head, i))))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn spool_replays_complete_fragments_in_order_including_the_partial_last_block() {
        let dir = tempfile::tempdir().unwrap();
        let mut f = Fragments::default();
        f.use_scratch(dir.path()).unwrap();
        let mut expected = Vec::new();
        for i in 0..5 {
            let edges: Vec<_> = (0..140 + i)
                .map(|j| {
                    if i % 2 == 0 {
                        Handle::new(j)
                    } else {
                        Handle::new(300 - j).rev()
                    }
                })
                .collect();
            for &e in &edges {
                f.push(e);
            }
            f.spill().unwrap(); // unfinished fragment must stay buffered
            assert_eq!(f.vote_bound(), i as u32 + 1);
            f.finish_fragment();
            f.finish_fragment();
            expected.push(edges);
            if i == 0 || i == 3 {
                f.spill().unwrap();
            }
        }
        assert_eq!(f.scratch_bytes(), 40);
        assert_eq!(f.vote_bound(), 5);
        let mut seen = Vec::new();
        f.visit_batches(|batch| {
            assert_eq!(batch.vote_bound() as usize, batch.iter().count());
            seen.extend(batch.iter().map(|r| r.collect::<Vec<_>>()));
            Ok(())
        })
        .unwrap();
        assert_eq!(seen, expected);
        assert_eq!(dir.path().read_dir().unwrap().count(), 0);
    }

    #[test]
    fn auto_waits_for_a_complete_fragment_then_replays_multiple_blocks() {
        let dir = tempfile::tempdir().unwrap();
        let mut f = Fragments::default();
        f.configure_storage(FragmentStorage::Auto, Some(dir.path()))
            .unwrap();
        let n = BLOCK_RUNS + 7;
        for i in 0..n {
            // Repeated handles do not coalesce. One fragment straddles
            // the first block boundary.
            f.push(Handle::new(0));
            if i != BLOCK_RUNS - 1 && i + 1 != n {
                f.finish_fragment();
            }
        }
        f.flush_at(n).unwrap();
        assert!(f.spool.is_none());
        f.finish_fragment();
        f.flush_at(n + 1).unwrap();
        assert!(f.spool.is_none());
        f.flush_at(n).unwrap();
        assert_eq!(f.scratch_bytes(), n * RUN_BYTES);
        assert!(f.pending.is_none());
        assert_eq!(f.starts.capacity(), 0);
        assert_eq!(f.spool.as_ref().unwrap().blocks, [BLOCK_RUNS + 1, 6]);
        assert_eq!(f.vote_bound() as usize, n - 1);
        f.push(Handle::new(9));
        f.finish_fragment();
        assert_eq!(f.vote_bound() as usize, n);
        let mut sizes = Vec::new();
        f.visit_batches(|b| {
            sizes.extend(b.iter().map(Iterator::count));
            Ok(())
        })
        .unwrap();
        assert_eq!(sizes.len(), n);
        assert_eq!(sizes[BLOCK_RUNS - 1], 2);
        assert_eq!(sizes.iter().sum::<usize>(), n + 1);
        assert_eq!(dir.path().read_dir().unwrap().count(), 0);
    }

    #[test]
    fn vote_bound_saturates_across_spilled_and_resident_fragments() {
        let dir = tempfile::tempdir().unwrap();
        let mut f = Fragments::default();
        f.use_scratch(dir.path()).unwrap();
        f.finish_fragment();
        assert_eq!(f.vote_bound(), 0);
        f.spool.as_mut().unwrap().fragments = u32::MAX - 1;
        for i in 0..3 {
            f.push(Handle::new(i));
            f.finish_fragment();
            assert_eq!(f.vote_bound(), u32::MAX);
        }
        f.spill().unwrap();
        assert_eq!(f.vote_bound(), u32::MAX);
    }

    #[test]
    fn unavailable_auto_storage_keeps_the_buffer_in_ram() {
        let dir = tempfile::tempdir().unwrap();
        let mut f = Fragments::default();
        f.configure_storage(FragmentStorage::Auto, Some(dir.path()))
            .unwrap();
        dir.close().unwrap();
        f.push(Handle::new(3));
        f.finish_fragment();
        f.flush_at(1).unwrap();
        assert!(f.spool.is_none() && f.pending.is_none());
        assert_eq!(f.iter().flatten().collect::<Vec<_>>(), [Handle::new(3)]);
    }

    #[test]
    fn truncated_spool_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let mut f = Fragments::default();
        f.use_scratch(dir.path()).unwrap();
        f.push(Handle::new(1));
        f.finish_fragment();
        f.spill().unwrap();
        f.spool.as_mut().unwrap().file.set_len(4).unwrap();
        assert!(f
            .visit_batches(|_| panic!("unexpected incomplete block"))
            .is_err());
    }

    #[test]
    fn runs_preserve_long_reads_repeats_and_fragment_boundaries() {
        let forward: Vec<_> = (0..300).map(Handle::new).collect();
        let reverse: Vec<_> = forward.iter().rev().map(|h| h.rev()).collect();
        let last = Handle::new((u32::MAX / 2 - 1) as usize);
        let first = Handle::new(0);
        let groups = [
            vec![],
            forward,
            vec![Handle::new(300)],
            vec![],
            reverse,
            vec![last, first, first, first.rev(), last.rev(), last],
            vec![],
        ];
        let mut reads = Fragments::default();
        for group in &groups {
            for &edge in group {
                reads.push(edge);
            }
            reads.finish_fragment();
        }
        assert_eq!(reads.starts.len(), 3 + 1 + 3 + 6);
        let decoded: Vec<Vec<_>> = reads.iter().map(Iterator::collect).collect();
        let expected: Vec<_> = groups.into_iter().filter(|g| !g.is_empty()).collect();
        assert_eq!(decoded, expected);
    }

    #[test]
    fn stopping_early_in_one_fragment_does_not_affect_the_next() {
        let mut reads = Fragments::default();
        for i in 0..512 {
            reads.push(Handle::new(i));
            if i % 128 == 127 {
                reads.finish_fragment();
            }
        }
        let first: Vec<_> = reads
            .iter()
            .map(|mut steps| steps.next().unwrap())
            .collect();
        assert_eq!(first, [0, 128, 256, 384].map(Handle::new));
    }
}
