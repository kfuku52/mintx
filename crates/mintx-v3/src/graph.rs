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
use mintx_kmer::{decode_base, reverse_complement_bits};

/// Consecutive closed syncmers in unambiguous sequence are at most k - s
/// bases apart. Set s = k - 8 so either endpoint contains all new bases.
pub(crate) const STEP: usize = 8;
// Two low bits identify read position within the fragment and orientation.
// Larger offsets share the top code and cannot establish repeated starts.
const SATURATED_OFFSET: u16 = u16::MAX >> 2;
// At most one row per edge. A local index fits alongside gap and origin
// without widening Link, even when every edge in the block is at a fork.
const LINKS_PER_BLOCK: usize = 128;
const NO_ROW: u8 = u8::MAX;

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
    count: u32,
    // Offset of the second syncmer plus the two flags above. Zero means
    // the edge was observed with more than one signature.
    origin: u16,
    gap: u8,
    row: u8,
}

#[derive(Debug)]
pub(crate) struct Graph {
    pub k: usize,
    vertices: Vec<Vertex>,
    links: Vec<Link>,
    // Allocate the two next pointers only when an edge has a sibling
    // in an incidence list. Both orientations share the same row.
    siblings: Vec<Vec<[Handle; 2]>>,
}

/// Sequence beyond the last complete syncmer, recorded outwards at either
/// end of a read. A leading 1 encodes the length, including leading As.
/// There can be four observations per pair. Avoid two padding bytes per
/// observation and always copy the vertex by value (it may be unaligned).
#[repr(C, packed(2))]
#[derive(Clone, Copy, Debug)]
pub(crate) struct Overhang {
    vertex: Handle,
    bases: u16,
}

const _: () = assert!(std::mem::size_of::<Overhang>() == 6);

impl Overhang {
    pub fn vertex(&self) -> Handle {
        self.vertex
    }

    pub fn set_vertex(&mut self, vertex: Handle) {
        self.vertex = vertex;
    }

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
                siblings: Vec::new(),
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
        self.fragments.flush_batch()
    }

    pub fn finish(mut self) -> (Graph, Fragments) {
        // No more insertions. Free the lookup table before allocating
        // any remaining branch rows.
        drop(self.index);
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

    /// Each worker scans contiguous vertices. Only the ordered writer
    /// mutates the graph, after all read-only scans have finished.
    pub fn scan(
        &self,
        threads: usize,
        visit: impl Fn(Handle, &mut Vec<Handle>) + Sync,
    ) -> anyhow::Result<Vec<Vec<Handle>>> {
        let n = self.vertices();
        let workers = threads.min(n.div_ceil(128 * 1024)).max(1);
        let width = n.div_ceil(workers);
        let scan = |i: usize| {
            let mut out = Vec::new();
            for j in i * width..((i + 1) * width).min(n) {
                visit(Handle::new(j), &mut out);
            }
            out
        };
        crate::parallel::ordered(workers, scan)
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
        let row = self.links[edge.index()].row;
        if row == NO_ROW {
            Handle::NONE
        } else {
            self.siblings[edge.index() / LINKS_PER_BLOCK][usize::from(row)][edge.strand()]
        }
    }

    #[inline]
    fn next_pair_mut(&mut self, edge: Handle) -> &mut [Handle; 2] {
        let row = &mut self.links[edge.index()].row;
        let block = &mut self.siblings[edge.index() / LINKS_PER_BLOCK];
        if *row == NO_ROW {
            debug_assert!(block.len() < LINKS_PER_BLOCK);
            *row = block.len() as u8;
            block.push([Handle::NONE; 2]);
        }
        &mut block[usize::from(*row)]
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

    pub fn repeated_start(&self, edge: Handle) -> bool {
        let link = &self.links[edge.index()];
        link.count >= 2 && (1..SATURATED_OFFSET).contains(&(link.origin >> 2))
    }

    /// Two or three identical starts are weak evidence for a minor arm
    /// when a stronger competitor has observations at different offsets.
    /// Keep raw depth for simplification and transcript coverage.
    pub fn branch_support(&self, edge: Handle) -> u32 {
        let link = &self.links[edge.index()];
        if link.count <= 3 && self.repeated_start(edge) {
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

    #[inline]
    pub fn fork(&self, v: Handle) -> bool {
        let e = self.first(v);
        e != Handle::NONE && self.next(e) != Handle::NONE
    }

    #[inline]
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

    pub fn append_vertex(&self, v: Handle, seq: &mut Vec<u8>) {
        let bits = self.bits(v);
        seq.extend(
            (0..self.k)
                .rev()
                .map(|i| decode_base((bits >> (2 * i)) as u8)),
        );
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
        // A new vertex cannot already be a destination. For a busy fork
        // search from the other incidence as well. If its list ends first,
        // the transition is absent. A self-mirror has just one incidence.
        let mut back = self.first(to.rev());
        let mut cursor = first;
        let mut prev = Handle::NONE;
        while cursor != Handle::NONE && back != Handle::NONE {
            let link = &self.links[cursor.index()];
            if link.dest[cursor.strand()] == to && link.gap == gap {
                self.observe(cursor, origin);
                // A rare error can hide a common transition behind dozens
                // of branches. Try the last observed edge first on the next
                // visit. Its incidence at the opposite end stays in place.
                if prev != Handle::NONE {
                    self.next_pair_mut(prev)[prev.strand()] = self.next(cursor);
                    self.next_pair_mut(cursor)[cursor.strand()] = first;
                    self.vertices[from.index()].first[from.strand()] = cursor;
                }
                return cursor;
            }
            // Check the opposite list after testing the forward head.
            // Leave short lists on the ordinary promotion path.
            if prev != Handle::NONE && from != to.rev() {
                if self.end(back) == from.rev() && self.gap(back) == usize::from(gap) {
                    self.observe(back.rev(), origin);
                    return back.rev();
                }
                back = self.next(back);
            }
            prev = cursor;
            cursor = self.next(cursor);
        }
        let id = Handle::new(self.links.len());
        if self.links.len().is_multiple_of(LINKS_PER_BLOCK) {
            self.siblings.push(Vec::new());
        }
        self.links.push(Link {
            dest: [to, from.rev()],
            count: 1,
            origin,
            gap,
            row: NO_ROW,
        });
        self.attach(id);
        id
    }

    fn attach(&mut self, id: Handle) {
        let [to, back] = self.links[id.index()].dest;
        let from = back.rev();
        let reverse = to.rev();
        let next = [self.first(from), self.first(reverse)];
        // Restoring insertion order can put a promoted edge back at the
        // tail. Clear both pointers in that case and reuse its row.
        if next != [Handle::NONE; 2] || self.links[id.index()].row != NO_ROW {
            *self.next_pair_mut(id) = next;
        }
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
            self.next_pair_mut(cursor)[cursor.strand()] = next;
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
    fn duplicate_at_a_busy_fork_respects_direction_gap_and_reverse_origin() {
        let mut b = Builder::new(21);
        let g = &mut b.graph;
        let source = b.index.intern(&mut g.vertices, 0);
        let end = b.index.intern(&mut g.vertices, 1);
        let edge = g.connect(source, end, 3, 12);
        for i in 2..35 {
            let v = b.index.intern(&mut g.vertices, i);
            g.connect(source, v, 4, 16);
        }
        assert_eq!(g.connect(source, end, 3, 12), edge);
        assert!(g.repeated_start(edge));
        assert_ne!(g.connect(source, end, 4, 12), edge);
        assert_eq!(g.connect(end.rev(), source.rev(), 3, 12), edge.rev());
        assert_eq!(g.count(edge), 3);
        assert!(g.varied_starts(edge));
        assert_eq!(g.edges(), 35);
    }

    #[test]
    fn dense_forks_keep_both_incidence_lists_across_storage_blocks() {
        let mut builder = Builder::new(21);
        let g = &mut builder.graph;
        let from = builder.index.intern(&mut g.vertices, 0);
        let to = builder.index.intern(&mut g.vertices, 1);
        let mut exits = Vec::new();
        let mut entries = Vec::new();
        for i in 2..302 {
            let via = builder.index.intern(&mut g.vertices, i);
            exits.push(g.connect(from, via, 3, 12));
            entries.push(g.connect(via, to, 4, 16).rev());
        }
        // Even the first edges now have successors. Finishing restores
        // their original positions at the ends of the lists.
        for i in (0..exits.len()).step_by(3) {
            assert_eq!(g.connect(from, g.end(exits[i]), 3, 12), exits[i]);
            assert_eq!(g.connect(to.rev(), g.end(entries[i]), 4, 16), entries[i]);
        }
        let (mut g, _) = builder.finish();
        for (v, edges) in [(from, exits), (to.rev(), entries)] {
            assert!(g.outgoing(v).eq(edges.iter().rev().copied()));
            for &x in edges.iter().step_by(3) {
                g.remove(x);
            }
            let kept = edges
                .into_iter()
                .enumerate()
                .rev()
                .filter_map(|(i, x)| (i % 3 != 0).then_some(x));
            assert!(g.outgoing(v).eq(kept));
        }
        assert_eq!(std::mem::size_of::<Link>(), 16);
    }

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
