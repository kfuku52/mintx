//! Each edge ID in a read run is consecutive, but compaction often maps
//! dozens of them to the same oriented segment. Mark the last edge of each
//! such group so the fragment vote pass can skip repeated visits.
use super::{Handle, Translation};

pub(crate) struct Runs<'a> {
    ids: &'a [Handle],
    boundaries: Vec<u64>,
}

impl Translation {
    pub fn runs(&self) -> Runs<'_> {
        // On disk, decode the short run directly. This avoids another
        // whole-graph scan and a live bit per original edge.
        if self.disk_bytes() > 0 {
            return Runs {
                ids: &self.0,
                boundaries: Vec::new(),
            };
        }
        let boundaries = self
            .0
            .chunks(64)
            .map(|chunk| {
                // Break at each word boundary as well. The same segment can
                // occur again in the next word, just as in the next read run.
                let mut bits = 1_u64 << 63;
                for (i, pair) in chunk.windows(2).enumerate() {
                    bits |= u64::from(pair[0] != pair[1]) << i;
                }
                bits
            })
            .collect();
        Runs {
            ids: &self.0,
            boundaries,
        }
    }
}

impl Runs<'_> {
    pub fn segments(&self, first: Handle, n: u8) -> impl Iterator<Item = Handle> + '_ {
        let reverse = first.strand() != 0;
        let mut visited = 0;
        std::iter::from_fn(move || {
            while visited < usize::from(n) {
                let index = if reverse {
                    first.index() - visited
                } else {
                    first.index() + visited
                };
                let segment = self.ids[index];
                // Bit 0 now marks the transition after this edge, and
                // bit 63 the transition before it. The fixed boundary
                // prevents either scan from wrapping around the word.
                let bits = if self.boundaries.is_empty() {
                    u64::MAX
                } else {
                    self.boundaries[index / 64].rotate_right(index as u32)
                };
                let extra = if reverse {
                    bits.leading_zeros()
                } else {
                    bits.trailing_zeros()
                };
                visited += 1 + extra as usize;
                if segment != Handle::NONE {
                    return Some(if reverse { segment.rev() } else { segment });
                }
            }
            None
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn oriented_runs_preserve_segment_order_across_words_and_deleted_edges() {
        let a = Handle::new(3);
        let b = Handle::new(5);
        let mut ids = vec![a; 201];
        ids[0] = Handle::NONE;
        ids[11..13].fill(b);
        ids[61..64].fill(a.rev());
        ids[64..66].fill(Handle::NONE);
        ids[67..72].fill(b.rev());
        ids[125..130].fill(Handle::NONE);
        ids[200] = b;
        let translation = Translation(ids.into());
        let runs = translation.runs();
        for i in 0..translation.0.len() {
            for n in 1..=(translation.0.len() - i).min(127) {
                for reverse in [false, true] {
                    let mut expected: Vec<_> = (i..i + n)
                        .filter_map(|j| translation.get(Handle::new(j)))
                        .collect();
                    let first = if reverse {
                        expected.reverse();
                        for id in &mut expected {
                            *id = id.rev();
                        }
                        Handle::new(i + n - 1).rev()
                    } else {
                        Handle::new(i)
                    };
                    let mut actual: Vec<_> = runs.segments(first, n as u8).collect();
                    expected.dedup();
                    actual.dedup();
                    assert_eq!(actual, expected, "{first:?} length {n}");
                }
            }
        }
    }
}
