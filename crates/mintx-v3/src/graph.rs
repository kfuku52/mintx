//! The two orientations of a vertex share one exact syncmer key. Each edge
//! records an observed transition and its reverse, never a hypothetical
//! adjacency obtained by enumerating possible next bases.
use std::collections::HashMap;

use anyhow::{ensure, Result};
use mintx_kmer::{decode_base, decode_kmer, encode_base, reverse_complement_bits};
use mintx_store::{for_each_closed_syncmer, ClosedSyncmerConfig};

/// Consecutive closed syncmers in unambiguous sequence are at most k - s
/// bases apart. Set s = k - 8 so either endpoint contains all new bases.
pub(crate) const STEP: usize = 8;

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

#[derive(Default)]
pub(crate) struct Fragments {
    steps: Vec<Handle>,
    ends: Vec<usize>,
    pub tails: Vec<Overhang>,
}

impl Fragments {
    pub fn finish_fragment(&mut self) {
        self.ends.push(self.steps.len());
    }

    pub fn iter(&self) -> impl Iterator<Item = &[Handle]> {
        let mut start = 0;
        self.ends.iter().map(move |&end| {
            let path = &self.steps[start..end];
            start = end;
            path
        })
    }

    fn record_tail(&mut self, vertex: Handle, seq: &[u8], reverse: bool) {
        let mut bases = 1_u16;
        for i in 0..seq.len().min(STEP - 1) {
            let idx = if reverse { seq.len() - 1 - i } else { i };
            let Some(code) = encode_base(seq[idx]) else {
                break;
            };
            let oriented = if reverse { code ^ 3 } else { code };
            bases = (bases << 2) | u16::from(oriented);
        }
        if bases != 1 {
            self.tails.push(Overhang { vertex, bases });
        }
    }
}

pub(crate) struct Builder {
    graph: Graph,
    index: HashMap<u64, Handle>,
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
            index: HashMap::new(),
            fragments: Fragments::default(),
        }
    }

    pub fn add_read(&mut self, seq: &[u8]) -> Result<()> {
        let k = self.graph.k;
        if seq.len() < k {
            return Ok(());
        }
        // A base can add at most one vertex and one edge. Reserve the final
        // handle pair for the empty-list sentinel.
        let used = self.graph.vertices.len().max(self.graph.links.len());
        ensure!(
            used.saturating_add(seq.len() - k + 1) <= (u32::MAX / 2) as usize,
            "sparse graph exceeds the 32-bit handle limit"
        );
        let config = ClosedSyncmerConfig { k, s: k - STEP };
        let mut previous = None;
        for_each_closed_syncmer(seq, config, |seed, forward| {
            let key = seed.key.bits() as u64;
            let base = *self.index.entry(key).or_insert_with(|| {
                let id = Handle::new(self.graph.vertices.len());
                self.graph.vertices.push(Vertex {
                    key,
                    first: [Handle::NONE; 2],
                });
                id
            });
            let node = if forward { base } else { base.rev() };
            let pos = seed.position;
            if let Some((v, start)) = previous {
                let gap = pos - start;
                // Longer gaps contain an ambiguity. Do not spell across it.
                if gap <= STEP {
                    let id = self.graph.connect(v, node, gap as u8);
                    self.fragments.steps.push(id);
                }
            } else {
                self.fragments.record_tail(node.rev(), &seq[..pos], true);
            }
            previous = Some((node, pos));
        });
        if let Some((v, pos)) = previous {
            self.fragments.record_tail(v, &seq[pos + k..], false);
        }
        Ok(())
    }

    pub fn finish(self) -> (Graph, Fragments) {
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

    fn connect(&mut self, from: Handle, to: Handle, gap: u8) -> Handle {
        let mut cursor = self.first(from);
        while cursor != Handle::NONE {
            let link = &mut self.links[cursor.index()];
            if link.dest[cursor.strand()] == to && link.gap == gap {
                link.count = link.count.saturating_add(1);
                return cursor;
            }
            cursor = link.next[cursor.strand()];
        }
        let id = Handle::new(self.links.len());
        self.links.push(Link {
            dest: [to, from.rev()],
            next: [self.first(from), self.first(to.rev())],
            count: 1,
            gap,
        });
        self.vertices[from.index()].first[from.strand()] = id;
        // A self-mirror transition has just one incidence in this list.
        let reverse = to.rev();
        if from != reverse {
            self.vertices[reverse.index()].first[reverse.strand()] = id.rev();
        }
        id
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
