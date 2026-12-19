//! Collapse nonbranching runs while retaining a translation from observed
//! edges to oriented segments for the fragment evidence pass.
use std::collections::HashMap;

use mintx_kmer::decode_base;

use crate::graph::{Graph, Handle, Overhang, STEP};

pub(crate) struct Segment {
    pub sequence: Vec<u8>,
    pub mass: u64,
    ends: [Handle; 2],
    support: [u32; 2],
}

pub(crate) struct Compact {
    pub k: usize,
    pub segments: Vec<Segment>,
    outgoing: HashMap<Handle, Vec<Handle>>,
}

pub(crate) struct Translation(Vec<Handle>);

impl Translation {
    pub fn get(&self, edge: Handle) -> Option<Handle> {
        let id = self.0[edge.index()];
        if id == Handle::NONE {
            None
        } else if edge.strand() == 0 {
            Some(id)
        } else {
            Some(id.rev())
        }
    }
}

impl Compact {
    pub fn build(graph: Graph) -> (Self, Translation) {
        let mut compact = Self {
            k: graph.k,
            segments: Vec::new(),
            outgoing: HashMap::new(),
        };
        let mut translation = Translation(vec![Handle::NONE; graph.edges()]);
        // Pure cycles have no boundary vertex. Process them only after the
        // ordinary segments, so a walk never starts halfway along a chain.
        for cycles in [false, true] {
            for v in graph.states() {
                if !cycles && graph.linear(v) {
                    continue;
                }
                for first in graph.outgoing(v) {
                    if translation.get(first).is_some() {
                        continue;
                    }
                    let id = Handle::new(compact.segments.len());
                    let mut sequence = graph.sequence(v);
                    let mut mass = 0;
                    let mut edge = first;
                    loop {
                        translation.0[edge.index()] =
                            if edge.strand() == 0 { id } else { id.rev() };
                        graph.append(edge, &mut sequence);
                        mass += u64::from(graph.count(edge)) * graph.gap(edge) as u64;
                        let end = graph.end(edge);
                        if !graph.linear(end) || translation.get(graph.first(end)).is_some() {
                            break;
                        }
                        edge = graph.first(end);
                    }
                    let end = graph.end(edge);
                    compact.segments.push(Segment {
                        sequence,
                        mass,
                        ends: [end, v.rev()],
                        support: [graph.count(first), graph.count(edge)],
                    });
                    compact.outgoing.entry(v).or_default().push(id);
                    compact
                        .outgoing
                        .entry(end.rev())
                        .or_default()
                        .push(id.rev());
                }
            }
        }
        (compact, translation)
    }

    pub fn outgoing(&self, v: Handle) -> &[Handle] {
        self.outgoing.get(&v).map_or(&[], Vec::as_slice)
    }

    pub fn segment(&self, id: Handle) -> &Segment {
        &self.segments[id.index()]
    }

    pub fn end(&self, id: Handle) -> Handle {
        self.segment(id).ends[id.strand()]
    }

    pub fn span(&self, id: Handle) -> usize {
        self.segment(id).sequence.len() - self.k
    }

    /// Number of observations at the start of this oriented segment.
    pub fn support(&self, id: Handle) -> u32 {
        self.segment(id).support[id.strand()]
    }

    pub fn append(&self, id: Handle, skip: usize, seq: &mut Vec<u8>) {
        let bases = &self.segment(id).sequence;
        if id.strand() == 0 {
            seq.extend_from_slice(&bases[skip..]);
        } else {
            seq.extend(
                bases[..bases.len() - skip]
                    .iter()
                    .rev()
                    .copied()
                    .map(complement),
            );
        }
    }

    /// Complete only dead ends. A sparse seed can leave up to STEP - 1
    /// observed bases beyond the last vertex. Count all witnesses at that
    /// vertex and stop at the first position without a strict majority.
    pub fn complete_ends(&mut self, mut tails: Vec<Overhang>) -> (usize, usize) {
        let mut completed = 0;
        let mut total = 0;
        tails.sort_unstable_by_key(|tail| tail.vertex);
        for group in tails.chunk_by(|a, b| a.vertex == b.vertex) {
            let v = group[0].vertex;
            if !self.outgoing(v).is_empty() {
                continue;
            }
            let Some(incoming) = self.outgoing.get(&v.rev()) else {
                continue;
            };
            let mut counts = [[0_u32; 4]; STEP - 1];
            for obs in group {
                for (row, base) in counts.iter_mut().zip(obs.codes()) {
                    row[base] = row[base].saturating_add(1);
                }
            }
            let mut ext = [0; STEP - 1];
            let mut n = 0;
            for row in counts {
                let sum = row.iter().map(|&x| u64::from(x)).sum::<u64>();
                let Some(i) = row.iter().position(|&x| 2 * u64::from(x) > sum) else {
                    break;
                };
                ext[n] = decode_base(i as u8);
                n += 1;
            }
            if n == 0 {
                continue;
            }
            for &reverse in incoming {
                let seg = &mut self.segments[reverse.index()];
                if reverse.strand() == 0 {
                    let mut seq = Vec::with_capacity(seg.sequence.len() + n);
                    seq.extend(ext[..n].iter().rev().copied().map(complement));
                    seq.extend_from_slice(&seg.sequence);
                    seg.sequence = seq;
                } else {
                    seg.sequence.extend_from_slice(&ext[..n]);
                }
                seg.mass += n as u64;
                completed += 1;
                total += n;
            }
        }
        (completed, total)
    }
}

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => unreachable!("segments contain only exact bases"),
    }
}
