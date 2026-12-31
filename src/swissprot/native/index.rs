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
        .filter(|(_, w)| w.iter().copied().max().unwrap() < 20)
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

    // Use a serial fill when 32-bit atomics are absent or require
    // stricter alignment than u32.
    for chunk in chunks {
        chunk.fill(offsets, |i, pos| positions[i] = pos);
    }
    Ok(())
}

// A single worker can count directly in the final directory. When no
// list overflows, the starts in offsets[1..] double as write cursors:
// after the fill each one is the end of its list.
fn serial_index(residues: &[u8]) -> (Vec<u32>, Vec<u32>) {
    let mut offsets = vec![0u32; WORDS + 1];
    let mut capped = false;
    for (_, k) in index_words(residues) {
        // Database::load bounds the sum of all counts by u32::MAX.
        offsets[k + 1] += 1;
        capped |= offsets[k + 1] > u32::from(MAX_POSTINGS);
    }
    let mut total = 0u32;
    if capped {
        for n in &mut offsets[1..] {
            total += (*n).min(u32::from(MAX_POSTINGS));
            *n = total;
        }
        // Keep immutable list boundaries and count the first positions
        // in input order, just as in a multi-worker fill.
        let mut positions = vec![0; total as usize];
        let chunk = Chunk {
            start: 0,
            residues,
            counts: vec![0; WORDS],
        };
        chunk.fill(&offsets, |i, pos| positions[i] = pos);
        return (offsets, positions);
    }
    for n in &mut offsets[1..] {
        let count = *n;
        *n = total;
        total += count;
    }
    let mut positions = vec![0; total as usize];
    for (pos, k) in index_words(residues) {
        let cursor = &mut offsets[k + 1];
        positions[*cursor as usize] = pos;
        *cursor += 1;
    }
    (offsets, positions)
}

pub(super) fn build_index(residues: &[u8], chunk_size: usize) -> Result<(Vec<u32>, Vec<u32>)> {
    // Partition word starts. Adjacent slices overlap by SPAN - 1 residues
    // so a seed crossing a chunk boundary is still counted exactly once.
    let starts = residues.len().saturating_sub(SPAN - 1);
    if starts <= chunk_size {
        return Ok(serial_index(residues));
    }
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
    fn uncapped_directory_finishes_each_cursor_at_the_next_boundary() {
        let mut residues = vec![X; 3];
        // Exactly the cap at key 0, a singleton in the final slot and
        // overlapping words with gaps in between.
        residues.extend(std::iter::repeat_n(0, usize::from(MAX_POSTINGS) + SPAN - 1));
        residues.push(X);
        residues.extend([17; SPAN]);
        residues.push(X);
        residues.extend([0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]);
        let (offsets, positions) = build_index(&residues, residues.len()).unwrap();
        let mut expected: Vec<_> = residues
            .windows(SPAN)
            .enumerate()
            .filter(|(_, word)| word.iter().all(|&aa| aa < 20))
            .map(|(pos, word)| (key(word), pos as u32))
            .collect();
        expected.sort_unstable();
        assert!(positions
            .iter()
            .copied()
            .eq(expected.iter().map(|&(_, p)| p)));
        assert_eq!(offsets[0], 0);
        assert_eq!(offsets[WORDS], positions.len() as u32);
        assert!(offsets.windows(2).all(|w| w[0] <= w[1]));
        for (i, (k, _)) in expected.into_iter().enumerate() {
            assert!((offsets[k]..offsets[k + 1]).contains(&(i as u32)));
        }
    }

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
