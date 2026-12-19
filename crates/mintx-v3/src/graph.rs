//! The two orientations of a vertex share one exact syncmer key. Each edge
//! records an observed transition and its reverse, never a hypothetical
//! adjacency obtained by enumerating possible next bases.
mod fragments;
mod index;
mod prepare;

pub(crate) use fragments::Fragments;
use index::Index;
pub(crate) use prepare::Prepared;

use anyhow::{ensure, Result};
use mintx_kmer::{decode_base, decode_kmer, reverse_complement_bits};

/// Consecutive closed syncmers in unambiguous sequence are at most k - s
/// bases apart. Set s = k - 8 so either endpoint contains all new bases.
pub(crate) const STEP: usize = 8;
// Two low bits identify read position within the fragment and orientation.
// Larger offsets share the top code and cannot establish repeated starts.
const SATURATED_OFFSET: u16 = u16::MAX >> 2;

#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub(crate) struct Handle(u32);

impl Handle {
    pub const NONE: Self = Self(u32::MAX);

    #[inline]
    pub fn new(index: usize) -> Self {
        debug_assert!(index < (u32::MAX / 2) as usize);
        Self((index as u32) << 1)
    }

    #[inline]
    pub fn index(self) -> usize {
        (self.0 >> 1) as usize
    }

    #[inline]
    pub fn strand(self) -> usize {
        (self.0 & 1) as usize
    }

    #[inline]
    pub fn rev(self) -> Self {
        debug_assert!(self != Self::NONE);
        Self(self.0 ^ 1)
    }
}

#[derive(Debug)]
struct Vertex {
    key: u64,
    first: [Handle; 2],
}

#[derive(Debug)]
struct Link {
    // dest[1] is the reverse of the source of the forward edge.
    dest: [Handle; 2],
    next: [Handle; 2],
    count: u32,
    // Offset of the second syncmer plus the two flags above. Zero means
    // the edge was observed with more than one signature.
    origin: u16,
    gap: u8,
}

#[derive(Debug)]
pub(crate) struct Graph {
    pub k: usize,
    vertices: Vec<Vertex>,
    links: Vec<Link>,
}

/// Sequence beyond the last complete syncmer, recorded outwards at either
/// end of a read. A leading 1 encodes the length, including leading As.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Overhang {
    pub vertex: Handle,
    bases: u16,
}

impl Overhang {
    pub fn codes(&self) -> impl Iterator<Item = usize> + '_ {
        let n = self.bases.ilog2() / 2;
        (0..n)
            .rev()
            .map(move |i| ((self.bases >> (2 * i)) & 3) as usize)
    }
}

pub(crate) struct Builder {
    graph: Graph,
    index: Index,
    pub fragments: Fragments,
}

impl Builder {
    pub fn new(k: usize) -> Self {
        Self {
            graph: Graph {
                k,
                vertices: Vec::new(),
                links: Vec::new(),
            },
            index: Index::new(),
            fragments: Fragments::default(),
        }
    }

    #[cfg(test)]
    pub fn add_read(&mut self, seq: &[u8]) -> Result<()> {
        let mut batch = Prepared::default();
        batch.push(seq, self.graph.k, false);
        self.consume(batch)
    }

    pub fn consume(&mut self, batch: Prepared) -> Result<()> {
        // A seed can add at most one vertex and one link. The final pair of
        // 32-bit handles is reserved for the empty-list sentinel.
        let used = self.graph.vertices.len().max(self.graph.links.len());
        ensure!(
            used.saturating_add(batch.seeds.len()) <= (u32::MAX / 2) as usize,
            "sparse graph exceeds the 32-bit handle limit"
        );
        let mut start = 0;
        for read in batch.reads {
            let mut previous = None;
            for seed in &batch.seeds[start..read.end] {
                let pos = seed.position;
                // A transition always has pos > 0. The low bit is set
                // once the orientation of an existing edge is known.
                let offset = pos.min(usize::from(SATURATED_OFFSET)) as u16;
                let origin = (offset << 2) | (u16::from(read.last) << 1);
                // Most observed transitions follow an existing chain. Check
                // the exact destination, strand and distance before skipping
                // the dictionary lookup.
                if let Some((v, prev)) = previous {
                    let edge = self.graph.first(v);
                    if edge != Handle::NONE && self.graph.gap(edge) == pos - prev {
                        let node = self.graph.end(edge);
                        if node.strand() == seed.strand()
                            && self.graph.vertices[node.index()].key == seed.key()
                        {
                            self.graph.observe(edge, origin);
                            self.fragments.push(edge);
                            previous = Some((node, pos));
                            continue;
                        }
                    }
                }
                let base = self.index.intern(&mut self.graph.vertices, seed.key());
                let node = if seed.strand() == 0 { base } else { base.rev() };
                if let Some((v, prev)) = previous {
                    let gap = pos - prev;
                    // Longer gaps contain an ambiguity. Never spell across it.
                    if gap <= STEP {
                        let edge = self.graph.connect(v, node, gap as u8, origin);
                        self.fragments.push(edge);
                    }
                } else if read.prefix != 1 {
                    self.fragments.tails.push(Overhang {
                        vertex: node.rev(),
                        bases: read.prefix,
                    });
                }
                previous = Some((node, pos));
            }
            if let Some((node, _)) = previous {
                if read.suffix != 1 {
                    self.fragments.tails.push(Overhang {
                        vertex: node,
                        bases: read.suffix,
                    });
                }
            }
            if read.last {
                self.fragments.finish_fragment();
            }
            start = read.end;
        }
        Ok(())
    }

    pub fn finish(mut self) -> (Graph, Fragments) {
        // Reconstruct newest-first incidence lists from the original IDs.
        // Downstream tie breaks must not depend on the last read at a fork.
        for vertex in &mut self.graph.vertices {
            vertex.first = [Handle::NONE; 2];
        }
        for i in 0..self.graph.edges() {
            self.graph.attach(Handle::new(i));
        }
        (self.graph, self.fragments)
    }
}

impl Graph {
    pub fn vertices(&self) -> usize {
        self.vertices.len()
    }

    pub fn edges(&self) -> usize {
        self.links.len()
    }

    pub fn states(&self) -> impl Iterator<Item = Handle> {
        (0..(self.vertices.len() as u32 * 2)).map(Handle)
    }

    #[inline]
    pub fn first(&self, vertex: Handle) -> Handle {
        self.vertices[vertex.index()].first[vertex.strand()]
    }

    #[inline]
    fn next(&self, edge: Handle) -> Handle {
        self.links[edge.index()].next[edge.strand()]
    }

    #[inline]
    pub fn end(&self, edge: Handle) -> Handle {
        self.links[edge.index()].dest[edge.strand()]
    }

    #[inline]
    pub fn count(&self, edge: Handle) -> u32 {
        self.links[edge.index()].count
    }

    pub fn varied_starts(&self, edge: Handle) -> bool {
        self.links[edge.index()].origin == 0
    }

    /// Two or three identical starts are weak evidence for a minor arm
    /// when a stronger competitor has observations at different offsets.
    /// Keep raw depth for simplification and transcript coverage.
    pub fn branch_support(&self, edge: Handle) -> u32 {
        let link = &self.links[edge.index()];
        let offset = link.origin >> 2;
        if (1..SATURATED_OFFSET).contains(&offset) && (2..=3).contains(&link.count) {
            let source = self.end(edge.rev()).rev();
            if self.fork(source)
                && self.outgoing(source).any(|other| {
                    let rival = &self.links[other.index()];
                    rival.count > link.count && rival.origin == 0
                })
            {
                return 1;
            }
        }
        link.count
    }

    #[inline]
    pub fn gap(&self, edge: Handle) -> usize {
        self.links[edge.index()].gap as usize
    }

    #[inline]
    pub fn outgoing(&self, v: Handle) -> impl Iterator<Item = Handle> + '_ {
        let mut edge = self.first(v);
        std::iter::from_fn(move || {
            if edge == Handle::NONE {
                return None;
            }
            let result = edge;
            edge = self.next(edge);
            Some(result)
        })
    }

    pub fn fork(&self, v: Handle) -> bool {
        let e = self.first(v);
        e != Handle::NONE && self.next(e) != Handle::NONE
    }

    pub fn linear(&self, v: Handle) -> bool {
        let a = self.first(v);
        let b = self.first(v.rev());
        a != Handle::NONE
            && b != Handle::NONE
            && self.next(a) == Handle::NONE
            && self.next(b) == Handle::NONE
    }

    fn bits(&self, v: Handle) -> u128 {
        let forward = self.vertices[v.index()].key as u128;
        if v.strand() == 0 {
            forward
        } else {
            reverse_complement_bits(forward, self.k)
        }
    }

    pub fn sequence(&self, v: Handle) -> Vec<u8> {
        decode_kmer(self.bits(v), self.k)
    }

    pub fn append(&self, edge: Handle, seq: &mut Vec<u8>) {
        let bits = self.bits(self.end(edge));
        for i in (0..self.gap(edge)).rev() {
            seq.push(decode_base((bits >> (2 * i)) as u8));
        }
    }

    #[inline]
    fn observe(&mut self, edge: Handle, origin: u16) {
        let link = &mut self.links[edge.index()];
        if link.origin != (origin | edge.strand() as u16) {
            link.origin = 0;
        }
        link.count = link.count.saturating_add(1);
    }

    fn connect(&mut self, from: Handle, to: Handle, gap: u8, origin: u16) -> Handle {
        let first = self.first(from);
        let mut cursor = first;
        let mut prev = Handle::NONE;
        while cursor != Handle::NONE {
            let link = &self.links[cursor.index()];
            let next = link.next[cursor.strand()];
            if link.dest[cursor.strand()] == to && link.gap == gap {
                self.observe(cursor, origin);
                // A rare error can hide a common transition behind dozens
                // of branches. Try the last observed edge first on the next
                // visit. Its incidence at the opposite end stays in place.
                if prev != Handle::NONE {
                    self.links[prev.index()].next[prev.strand()] = next;
                    self.links[cursor.index()].next[cursor.strand()] = first;
                    self.vertices[from.index()].first[from.strand()] = cursor;
                }
                return cursor;
            }
            prev = cursor;
            cursor = next;
        }
        let id = Handle::new(self.links.len());
        self.links.push(Link {
            dest: [to, from.rev()],
            next: [Handle::NONE; 2],
            count: 1,
            origin,
            gap,
        });
        self.attach(id);
        id
    }

    fn attach(&mut self, id: Handle) {
        let [to, back] = self.links[id.index()].dest;
        let from = back.rev();
        let reverse = to.rev();
        self.links[id.index()].next = [self.first(from), self.first(reverse)];
        self.vertices[from.index()].first[from.strand()] = id;
        // A self-mirror transition has just one incidence in this list.
        if from != reverse {
            self.vertices[reverse.index()].first[reverse.strand()] = id.rev();
        }
    }

    fn unlink(&mut self, source: Handle, edge: Handle) {
        let next = self.next(edge);
        let mut cursor = self.first(source);
        if cursor == edge {
            self.vertices[source.index()].first[source.strand()] = next;
        } else {
            while self.next(cursor) != edge {
                cursor = self.next(cursor);
            }
            self.links[cursor.index()].next[cursor.strand()] = next;
        }
    }

    pub fn remove(&mut self, edge: Handle) {
        let from = self.end(edge.rev()).rev();
        let reverse = self.end(edge).rev();
        self.unlink(from, edge);
        if from != reverse {
            self.unlink(reverse, edge.rev());
        }
        self.links[edge.index()].count = 0;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn returning_to_either_side_of_a_fork_preserves_final_edge_order() {
        let mut builder = Builder::new(21);
        let g = &mut builder.graph;
        let [from, a, b, c] = [1, 2, 3, 4].map(|key| builder.index.intern(&mut g.vertices, key));
        let main = g.connect(from, a, 3, 12);
        let alt = g.connect(from, b, 4, 16);
        let other = g.connect(c, a, 3, 12);
        let mirror = g.connect(from, from.rev(), 5, 20);
        assert_eq!(g.first(from), mirror);
        assert_eq!(g.first(a.rev()), other.rev());

        // Finding an older edge can promote either incidence independently.
        assert_eq!(g.connect(from, a, 3, 12), main);
        assert_eq!(g.first(from), main);
        assert_eq!(g.first(a.rev()), other.rev());
        assert_eq!(g.connect(a.rev(), from.rev(), 3, 12), main.rev());
        assert_eq!(g.first(a.rev()), main.rev());
        assert_eq!(g.connect(from, b, 4, 16), alt);

        let (mut g, _) = builder.finish();
        assert_eq!(g.edges(), 4);
        assert_eq!(g.count(main), 3);
        assert_eq!(g.count(alt), 2);
        assert_eq!(g.outgoing(from).collect::<Vec<_>>(), [mirror, alt, main]);
        assert_eq!(
            g.outgoing(a.rev()).collect::<Vec<_>>(),
            [other.rev(), main.rev()]
        );
        g.remove(alt);
        assert_eq!(g.outgoing(from).collect::<Vec<_>>(), [mirror, main]);
        assert_eq!(g.first(b.rev()), Handle::NONE);
        g.remove(mirror);
        assert_eq!(g.outgoing(from).collect::<Vec<_>>(), [main]);
    }
}
