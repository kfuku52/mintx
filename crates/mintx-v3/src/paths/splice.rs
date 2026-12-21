//! Recover a shallow junction only after the ordinary walks have had a
//! chance to cover it. Both arms of the bubble must have fragment support.
use super::{Extender, Handle, Transcript, STEP};

// The retained interval is at least 2k bases. Shared bases at a junction
// can shift its apparent position, so try every exact placement of the gap.
fn canonical_gap(short: &[u8], long: &[u8]) -> bool {
    let gap = long.len() - short.len();
    let prefix = short.iter().zip(long).take_while(|(a, b)| a == b).count();
    let suffix = short
        .iter()
        .rev()
        .zip(long.iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    (short.len() - suffix..=prefix).any(|i| {
        matches!(
            (&long[i..i + 2], &long[i + gap - 2..i + gap]),
            (b"GT", b"AG") | (b"CT", b"AC")
        )
    })
}

impl Extender<'_> {
    fn splice_seed(&self, id: Handle, emitted: &[bool]) -> bool {
        let g = self.graph;
        let n = self.support.fragments(id);
        if n < 2 || n >= self.support.limit() {
            return false;
        }
        let left = g.end(id.rev());
        let right = g.end(id);
        let (&[back], &[b], &[x, y]) =
            (g.outgoing(left), g.outgoing(right), g.outgoing(left.rev()))
        else {
            return false;
        };
        let a = back.rev();
        let other = if x == id { y } else { x };
        if !emitted[other.index()]
            || g.span(other) < g.span(id) + 2 * g.k
            || g.end(other) != right
            || g.outgoing(right.rev()).len() != 2
        {
            return false;
        }

        // Each fragment votes at most once per pair. If the two sets of
        // voters total more than the unsaturated count on id, they overlap.
        if u64::from(self.support.get(a, id)) + u64::from(self.support.get(id, b)) <= u64::from(n)
            || self.support.get(a, b) < 2
            || self.support.get(a, other) == 0
            || self.support.get(other, b) == 0
        {
            return false;
        }
        let mut long = Vec::new();
        g.append(other, 0, &mut long);
        canonical_gap(&g.segment(id).sequence, &long)
    }

    pub(super) fn add_splice_paths(
        &mut self,
        paths: &mut Vec<Transcript>,
        min_len: usize,
        emitted: &mut [bool],
    ) {
        for i in 0..self.graph.segments.len() {
            let id = Handle::new(i);
            if emitted[i]
                || self.graph.span(id) < STEP
                || !self.shallow_seed(id)
                || !self.splice_seed(id, emitted)
            {
                continue;
            }
            let pos = self.walk(&[id]);
            if pos == 0 || pos + 1 == self.path.len() || !self.witnessed() {
                continue;
            }
            if let Some(tx) = self.transcript(min_len) {
                for x in &tx.path {
                    emitted[x.index()] = true;
                }
                paths.push(tx);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn shared_boundary_bases_allow_shifts_but_not_a_second_difference() {
        // The G on either side permits three placements of the gap.
        // Only the middle one has the expected boundaries.
        let long = b"ACCGGTCCCAGGATT";
        assert!(canonical_gap(b"ACCGGATT", long));
        assert!(!canonical_gap(b"ATCGGATT", long));
        assert!(!canonical_gap(b"ACCGGATT", b"ACCGGTCCCAAGATT"));
    }
}
