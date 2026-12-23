//! Only segment endpoints remain after compaction. Renumber these vertices
//! and store both orientations' adjacency lists in one flat array.
use super::{Handle, Segment};
use crate::scratch::Array;

pub(super) struct Adjacency {
    offsets: Vec<u32>,
    edges: Vec<Handle>,
}

fn row(vertex: Handle) -> usize {
    2 * vertex.index() + vertex.strand()
}

fn orient(id: Handle, original: Handle) -> Handle {
    if original.strand() == 0 {
        id
    } else {
        id.rev()
    }
}

impl Adjacency {
    pub fn get(&self, vertex: Handle) -> &[Handle] {
        let i = row(vertex);
        &self.edges[self.offsets[i] as usize..self.offsets[i + 1] as usize]
    }

    pub fn build(
        segments: &mut [Segment],
        remap: &mut Array<Handle>,
        memory: crate::MemoryLimit,
    ) -> anyhow::Result<Self> {
        let mut offsets = Vec::<u32>::new();
        for (i, segment) in segments.iter_mut().enumerate() {
            if i % 4096 == 0 && remap.disk_bytes() > 0 && memory.pressure(1 << 20)? {
                remap.remap()?;
            }
            for end in &mut segment.ends {
                let id = &mut remap[end.index()];
                if *id == Handle::NONE {
                    *id = Handle::new(offsets.len() / 2);
                    offsets.extend_from_slice(&[0, 0]);
                }
                *end = orient(*id, *end);
                offsets[row(end.rev())] += 1;
            }
        }

        // Each segment consumes at least one raw edge, so two incidences
        // per segment fit within the graph's existing 32-bit handle limit.
        offsets.push(0);
        let mut total = 0;
        for count in &mut offsets {
            total += *count;
            *count = total;
        }
        // Fill backwards from each row's end to its start. Preserve
        // insertion order for ties, including both ends of a hairpin.
        let mut edges = vec![Handle::NONE; total as usize];
        for (i, segment) in segments.iter().enumerate().rev() {
            let id = Handle::new(i);
            for (end, edge) in segment.ends.into_iter().zip([id.rev(), id]) {
                let p = &mut offsets[row(end.rev())];
                *p -= 1;
                edges[*p as usize] = edge;
            }
        }
        Ok(Self { offsets, edges })
    }

    pub fn dead_end(&self, remap: &[Handle], v: Handle) -> Option<Handle> {
        let id = remap[v.index()];
        if id == Handle::NONE {
            return None;
        }
        let end = orient(id, v);
        self.get(end).is_empty().then_some(end)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn directed_rows_preserve_ties_including_a_self_mirror() {
        let a = Handle::new(12).rev();
        let b = Handle::new(2);
        let c = Handle::new(10).rev();
        let segment = |start: Handle, end: Handle| Segment {
            block: 0,
            sequence: 0..0,
            mass: 0,
            supported_overlap: false,
            repeated_starts_only: false,
            ends: [end, start.rev()],
            support: [1, 1],
            unconfirmed: [0, 0],
        };
        let mut segments = [segment(a, b), segment(a, a.rev()), segment(c, a.rev())];
        let adj = Adjacency::build(
            &mut segments,
            &mut vec![Handle::NONE; 13].into(),
            crate::MemoryLimit::default(),
        )
        .unwrap();
        let [first, loop_id, last] = [0, 1, 2].map(Handle::new);
        let [b, rev_a] = segments[0].ends;
        let rev_c = segments[2].ends[1];
        assert_eq!(
            adj.get(rev_a.rev()),
            [first, loop_id, loop_id.rev(), last.rev()]
        );
        assert_eq!(adj.get(b.rev()), [first.rev()]);
        assert_eq!(adj.get(rev_c.rev()), [last]);
        for vertex in [rev_a, b, rev_c] {
            assert!(adj.get(vertex).is_empty());
        }
        assert_eq!(adj.offsets.len(), 2 * 3 + 1);
    }
}
