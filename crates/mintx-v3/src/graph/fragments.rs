//! New edges are numbered in read order. A subsequent read often visits
//! consecutive IDs in the same order, or in reverse on the opposite strand.
//! Keep such runs until compaction assigns the final segment IDs.
use super::{Handle, Overhang};

const END: u8 = 1 << 7;

#[derive(Default)]
pub(crate) struct Fragments {
    // Separate vectors avoid padding each length out to four bytes.
    starts: Vec<Handle>,
    lengths: Vec<u8>,
    pub tails: Vec<Overhang>,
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
