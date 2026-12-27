//! Build capped posting lists in database order, including across chunk boundaries.

use std::thread;

use anyhow::Result;

use super::{key, SPAN, WORDS};

const MAX_POSTINGS: u16 = 1024;

struct Chunk<'a> {
    start: u32,
    residues: &'a [u8],
    counts: Vec<u16>,
}

fn index_words(residues: &[u8]) -> impl Iterator<Item = (u32, usize)> + '_ {
    residues
        .windows(SPAN)
        .enumerate()
        .filter(|(_, w)| w.iter().all(|&a| a < 20))
        .map(|(pos, w)| (pos as u32, key(w)))
}

impl Chunk<'_> {
    // Prefix counts are now cursors relative to the start of each list.
    fn fill(self, offsets: &[u32], mut store: impl FnMut(usize, u32)) {
        let mut next = self.counts;
        for (pos, k) in index_words(self.residues) {
            if next[k] < MAX_POSTINGS {
                let index = offsets[k] + u32::from(next[k]);
                store(index as usize, self.start + pos);
                next[k] += 1;
            }
        }
    }
}

fn fill_positions(chunks: Vec<Chunk<'_>>, offsets: &[u32], positions: &mut [u32]) -> Result<()> {
    // Workers write disjoint ranges of many different lists. Borrow the
    // final allocation as atomics until the scoped threads have joined.
    #[cfg(all(target_has_atomic = "32", target_has_atomic_primitive_alignment = "32"))]
    if chunks.len() > 1 {
        use std::sync::atomic::{AtomicU32, Ordering};

        let output: &[AtomicU32] = AtomicU32::from_mut_slice(positions);
        return thread::scope(|scope| {
            for chunk in chunks {
                thread::Builder::new().spawn_scoped(scope, move || {
                    chunk.fill(offsets, |i, pos| output[i].store(pos, Ordering::Relaxed));
                })?;
            }
            Ok(())
        });
    }

    // A single chunk needs no synchronization. Use the same serial fill
    // when 32-bit atomics are absent or require stricter alignment than u32.
    for chunk in chunks {
        chunk.fill(offsets, |i, pos| positions[i] = pos);
    }
    Ok(())
}

pub(super) fn build_index(residues: &[u8], chunk_size: usize) -> Result<(Vec<u32>, Vec<u32>)> {
    // Partition word starts. Adjacent slices overlap by SPAN - 1 residues
    // so a seed crossing a chunk boundary is still counted exactly once.
    let starts = residues.len().saturating_sub(SPAN - 1);
    let mut chunks: Vec<_> = (0..starts)
        .step_by(chunk_size)
        .map(|start| {
            let end = (start + chunk_size).min(starts) + SPAN - 1;
            Chunk {
                start: start as u32,
                residues: &residues[start..end],
                counts: vec![0; WORDS],
            }
        })
        .collect();
    thread::scope(|scope| -> Result<()> {
        for chunk in &mut chunks {
            thread::Builder::new().spawn_scoped(scope, move || {
                for (_, k) in index_words(chunk.residues) {
                    // Only counts up to MAX_POSTINGS can affect the index.
                    chunk.counts[k] = chunk.counts[k].saturating_add(1);
                }
            })?;
        }
        Ok(())
    })?;

    // In database order, turn each count into the number of postings
    // already reserved for this word in earlier chunks. Cap the combined
    // list so even a very common word keeps its original first positions.
    let mut offsets = vec![0u32; WORDS + 1];
    for chunk in &mut chunks {
        for (total, count) in offsets[1..].iter_mut().zip(&mut chunk.counts) {
            let n = u32::from(*count);
            *count = *total as u16;
            *total = (*total + n).min(u32::from(MAX_POSTINGS));
        }
    }
    for k in 0..WORDS {
        offsets[k + 1] += offsets[k];
    }

    let mut positions = vec![0; offsets[WORDS] as usize];
    fill_positions(chunks, &offsets, &mut positions)?;
    Ok((offsets, positions))
}

#[cfg(test)]
mod tests {
    use super::super::X;
    use super::*;

    #[test]
    fn index_caps_in_database_order_across_overlapping_chunks() {
        let chunk = usize::from(u16::MAX) + 10;
        let start = 2 * chunk - 500;
        let mut residues = vec![X; start + 2000];
        // The first count saturates. The second list fills across the
        // boundary, including all eight words that straddle it.
        residues[..chunk + SPAN - 1].fill(0);
        residues[start..].fill(17);
        // Exercise the serial fill on the same words as the chunked fill.
        for chunk_size in [chunk, residues.len()] {
            let (offsets, positions) = build_index(&residues, chunk_size).unwrap();
            assert_eq!(positions.len(), 2048);
            for (aa, first) in [(0, 0), (17, start)] {
                let k = key(&[aa; SPAN]);
                let range = offsets[k] as usize..offsets[k + 1] as usize;
                assert!(positions[range]
                    .iter()
                    .copied()
                    .eq(first as u32..first as u32 + 1024));
            }
        }
    }
}
