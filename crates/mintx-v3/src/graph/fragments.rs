//! New edges are numbered in read order. A subsequent read often visits
//! consecutive IDs in the same order, or in reverse on the opposite strand.
//! Keep such runs until compaction assigns the final segment IDs.
use std::io::{Read, Seek, Write};
use std::path::Path;

use anyhow::{Context, Result};

use super::{Handle, Overhang};

const END: u8 = 1 << 7;

#[derive(Default)]
pub(crate) struct Fragments {
    // Separate vectors avoid padding each length out to four bytes.
    starts: Vec<Handle>,
    lengths: Vec<u8>,
    pub tails: Vec<Overhang>,
    spool: Option<Spool>,
}

struct Spool {
    file: std::fs::File,
    blocks: Vec<usize>,
    buffer: Vec<u8>,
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
    pub fn use_scratch(&mut self, dir: &Path) -> Result<()> {
        self.spool = Some(Spool {
            file: tempfile::tempfile_in(dir)
                .with_context(|| format!("creating fragment scratch file in {}", dir.display()))?,
            blocks: Vec::new(),
            buffer: Vec::new(),
        });
        Ok(())
    }

    pub fn scratch_bytes(&self) -> usize {
        self.spool
            .as_ref()
            .map_or(0, |spool| spool.blocks.iter().sum::<usize>() * 5)
    }

    /// Flush at a complete fragment boundary. Keep the partially filled
    /// last block in memory. No names, bases or qualities enter the spool.
    pub(super) fn flush_batch(&mut self) -> Result<()> {
        if self.spool.is_some() && self.starts.len() >= 1 << 18 {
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
        spool.buffer.clear();
        for head in &self.starts {
            spool.buffer.extend_from_slice(&head.0.to_le_bytes());
        }
        spool
            .file
            .write_all(&spool.buffer)
            .context("writing fragment starts")?;
        spool
            .file
            .write_all(&self.lengths)
            .context("writing fragment lengths")?;
        spool.blocks.push(self.starts.len());
        self.starts.clear();
        self.lengths.clear();
        Ok(())
    }

    pub fn visit_batches(mut self, mut visit: impl FnMut(&Self)) -> Result<()> {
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
                visit(&batch);
            }
        }
        visit(&self);
        Ok(())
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
            f.finish_fragment();
            expected.push(edges);
            if i == 0 || i == 3 {
                f.spill().unwrap();
            }
        }
        assert_eq!(f.scratch_bytes(), 40);
        let mut seen = Vec::new();
        f.visit_batches(|batch| seen.extend(batch.iter().map(|r| r.collect::<Vec<_>>())))
            .unwrap();
        assert_eq!(seen, expected);
        assert_eq!(dir.path().read_dir().unwrap().count(), 0);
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
