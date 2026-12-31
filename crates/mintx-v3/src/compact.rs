//! Collapse nonbranching runs while retaining a translation from observed
//! edges to oriented segments for the fragment evidence pass.
mod adjacency;
mod runs;

use mintx_kmer::decode_base;

use self::adjacency::Adjacency;
use crate::graph::{Fragments, Graph, Handle, Overhang, STEP};
use crate::scratch::{Array, SortedStream};

pub(crate) struct Segment {
    block: u32,
    sequence: std::ops::Range<usize>,
    pub mass: u64,
    pub supported_overlap: bool,
    // Two bits per orientation for discounted starts (0, 2 or 3).
    // Keep the segment-wide flag in the same byte to avoid growing Segment.
    repeated_starts: u8,
    ends: [Handle; 2],
    support: [u32; 2],
    // Consecutive bases at the start of each orientation observed once.
    unconfirmed: [u8; 2],
}

impl Segment {
    const REPEATED_ONLY: u8 = 1 << 4;

    pub fn repeated_starts_only(&self) -> bool {
        self.repeated_starts & Self::REPEATED_ONLY != 0
    }

    pub fn len(&self) -> usize {
        self.sequence.len()
    }
}

/// A short pileup at one end of an isolated segment does not support
/// its long single-observation tail. Measure support by bases, since
/// consecutive syncmers can be anywhere from one to STEP bases apart.
#[derive(Default)]
struct Coverage {
    mass: u64,
    prefix: usize,
    suffix: usize,
    repeated: usize,
    single_run: usize,
    longest_single: usize,
    // A singleton, distinct offsets or a saturated offset prevents
    // treating the entire segment as repeated copies of one observation.
    has_other_evidence: bool,
}

impl Coverage {
    fn observe(&mut self, graph: &Graph, edge: Handle, span: usize) {
        let gap = graph.gap(edge);
        let count = graph.count(edge);
        self.mass += u64::from(count) * gap as u64;
        self.has_other_evidence |= !graph.repeated_start(edge);
        // A terminal substitution may affect several consecutive syncmers.
        // Repeated observations, even with identical offsets, protect bases
        // from clipping. The varied-start test below has a different purpose.
        if count == 1 {
            if self.prefix == span {
                self.prefix += gap;
            }
            self.suffix += gap;
        } else {
            self.suffix = 0;
        }
        if graph.varied_starts(edge) {
            self.repeated += gap;
            self.single_run = 0;
        } else {
            self.single_run += gap;
            self.longest_single = self.longest_single.max(self.single_run);
        }
    }

    fn supported_overlap(&self, span: usize) -> bool {
        self.repeated >= 2 * STEP && self.longest_single <= span / 2
    }
}

pub(crate) struct Compact {
    pub k: usize,
    pub segments: Vec<Segment>,
    blocks: Vec<Vec<u8>>,
    outgoing: Adjacency,
}

pub(crate) struct Translation(Array<Handle>);

impl Translation {
    pub fn disk_bytes(&self) -> u64 {
        self.0.disk_bytes()
    }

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

    // Only unassigned, live edges can belong to cycles. Each cycle starts
    // at its smallest oriented vertex, just as in a full state scan.
    // Bound the list even on an entirely cyclic input.
    fn cycle_starts(
        &mut self,
        graph: &mut Graph,
        memory: crate::MemoryLimit,
    ) -> anyhow::Result<Option<Vec<Handle>>> {
        let mut starts = Vec::new();
        for i in 0..self.0.len() {
            if i > 0 && i % 262144 == 0 && self.disk_bytes() > 0 {
                if memory.pressure(1 << 20)? {
                    self.0.remap()?;
                }
                graph.checkpoint()?;
            }
            if self.0[i] != Handle::NONE {
                continue;
            }
            let edge = Handle::new(i);
            if graph.count(edge) == 0 {
                continue;
            }
            if starts.len() == 65_536 {
                return Ok(None);
            }
            starts.push(graph.end(edge.rev()).rev().min(graph.end(edge).rev()));
        }
        starts.sort_unstable();
        Ok(Some(starts))
    }
}

impl Compact {
    #[cfg(test)]
    pub fn build(graph: Graph, tails: Vec<Overhang>) -> (Self, Translation, (usize, usize)) {
        let mut fragments = Fragments::default();
        fragments.tails = tails;
        Self::build_with_limit(
            graph,
            &mut fragments,
            crate::MemoryLimit::default(),
            1,
            None,
        )
        .unwrap()
    }

    pub fn build_with_limit(
        mut graph: Graph,
        fragments: &mut Fragments,
        memory: crate::MemoryLimit,
        threads: usize,
        dir: Option<&std::path::Path>,
    ) -> anyhow::Result<(Self, Translation, (usize, usize))> {
        let k = graph.k;
        let mut segments = Vec::new();
        // Keep the sequence storage in small reusable allocations while the
        // original graph is still live. Never split a segment across blocks.
        const BLOCK: usize = 256 * 1024;
        let mut blocks = vec![Vec::new()];
        let disk = graph.disk_bytes() > 0 || memory.pressure(graph.edges() as u64 * 4)?;
        if disk || fragments.ends.is_some() {
            fragments.spill_ends(dir)?;
        }
        let mut translation = Translation(Array::filled(graph.edges(), Handle::NONE, disk, dir)?);
        // Pure cycles have no boundary vertex. Process them only after the
        // ordinary segments, so a walk never starts halfway along a chain.
        let boundaries = graph.scan(threads, |graph, v, out| {
            if !graph.linear(v) {
                for id in [v, v.rev()] {
                    if graph.first(id) != Handle::NONE {
                        out.push(id);
                    }
                }
            }
        })?;
        let mut visited = 0usize;
        for pass in [Some(boundaries), None] {
            let starts: &mut dyn Iterator<Item = Handle> = match pass {
                Some(parts) => &mut parts.into_iter().flatten(),
                None => match translation.cycle_starts(&mut graph, memory)? {
                    Some(ids) => &mut ids.into_iter(),
                    None => &mut graph.states(),
                },
            };
            for (i, v) in starts.enumerate() {
                if disk && i % 16384 == 0 {
                    if memory.pressure(1 << 20)? {
                        translation.0.remap()?;
                    }
                    graph.checkpoint()?;
                }
                // Keep only IDs across a possible remap, not an iterator
                // borrowing the graph's previous mapping.
                let mut cursor = graph.first(v);
                while cursor != Handle::NONE {
                    let first = cursor;
                    cursor = graph.next(first);
                    if translation.get(first).is_some() {
                        continue;
                    }
                    if segments.len() % 4096 == 0 {
                        if memory.pressure(1 << 20)? {
                            graph.remap()?;
                            translation.0.remap()?;
                        }
                        memory.check("compacting segments")?;
                    }
                    let id = Handle::new(segments.len());
                    if blocks.last().unwrap().len() >= BLOCK {
                        // A final segment often straddles the block target.
                        // Give it room without doubling the whole allocation.
                        blocks.push(Vec::with_capacity(BLOCK + 4096));
                    }
                    // At most one block per segment, bounded by the edge count.
                    let block = (blocks.len() - 1) as u32;
                    let bases = &mut blocks[block as usize];
                    // A hairpin can become a dead end only after compaction.
                    // Leave room on both sides for the longest overhang so
                    // consensus never moves this sequence or its neighbors.
                    bases.extend([0; STEP - 1]);
                    let start = bases.len();
                    graph.append_vertex(v, bases);
                    let mut coverage = Coverage::default();
                    let mut edge = first;
                    loop {
                        visited += 1;
                        // A single chain can fault in scattered pages of
                        // every graph array before the next segment starts.
                        if disk && visited.is_multiple_of(8192) && memory.pressure(2 << 20)? {
                            graph.remap()?;
                            translation.0.remap()?;
                        }
                        translation.0[edge.index()] =
                            if edge.strand() == 0 { id } else { id.rev() };
                        // The incoming side is occupied by this live edge.
                        // Read the other head and both fork bits before
                        // spelling the suffix from the same vertex.
                        let end = graph.end(edge);
                        let next = graph.first(end);
                        let terminal = (next == Handle::NONE) | graph.branched(end);
                        coverage.observe(&graph, edge, bases.len() - start - k);
                        graph.append(edge, bases);
                        if terminal || translation.get(next).is_some() {
                            break;
                        }
                        edge = next;
                    }
                    let end = graph.end(edge);
                    let sequence = start..bases.len();
                    bases.extend([0; STEP - 1]);
                    // Overlap searches inspect at most k + 2 * STEP bases.
                    // Keep another step to locate the drop in coverage.
                    let unconfirmed =
                        [coverage.prefix, coverage.suffix].map(|n| n.min(k + 3 * STEP) as u8);
                    let (forward, left) = graph.branch_evidence(first);
                    let (reverse, right) = graph.branch_evidence(edge.rev());
                    let mut repeated_starts = left | (right << 2);
                    if !coverage.has_other_evidence {
                        repeated_starts |= Segment::REPEATED_ONLY;
                    }
                    segments.push(Segment {
                        supported_overlap: coverage.supported_overlap(sequence.len() - k),
                        repeated_starts,
                        block,
                        sequence,
                        mass: coverage.mass,
                        ends: [end, v.rev()],
                        support: [forward, reverse],
                        unconfirmed,
                    });
                }
            }
        }
        let vertices = graph.vertices();
        drop(graph);
        translation.0.remap()?;
        memory.check("compact adjacency")?;
        let mut remap = Array::filled(
            vertices,
            Handle::NONE,
            disk || memory.pressure(vertices as u64 * 4)?,
            dir,
        )?;
        let outgoing = Adjacency::build(&mut segments, &mut remap, memory)?;
        let mut compact = Self {
            k,
            segments,
            blocks,
            outgoing,
        };
        let completed = if let Some(ends) = fragments.ends.take() {
            // Merge by raw oriented vertex. Remapping is one-to-one on
            // retained endpoints. Even one very deep pile needs only 28 counters.
            let mut last = Handle::NONE;
            let mut counts = [[0u32; 4]; STEP - 1];
            let mut totals = (0, 0);
            let mut end = None;
            let mut seen = 0usize;
            ends.visit(dir, |obs| {
                if obs.vertex() != last {
                    seen += 1;
                    if remap.disk_bytes() != 0
                        && seen.is_multiple_of(16384)
                        && memory.pressure(1 << 20)?
                    {
                        remap.remap()?;
                    }
                    if let Some(v) = end {
                        compact.extend_end(v, counts, &mut totals);
                    }
                    counts = [[0; 4]; STEP - 1];
                    last = obs.vertex();
                    end = compact.outgoing.dead_end(&remap, last);
                }
                if end.is_some() {
                    for (row, base) in counts.iter_mut().zip(obs.codes()) {
                        row[base] = row[base].saturating_add(1);
                    }
                }
                Ok(())
            })?;
            if let Some(v) = end {
                compact.extend_end(v, counts, &mut totals);
            }
            totals
        } else {
            let mut tails = std::mem::take(&mut fragments.tails);
            tails.retain_mut(|tail| {
                if let Some(v) = compact.outgoing.dead_end(&remap, tail.vertex()) {
                    tail.set_vertex(v);
                    true
                } else {
                    false
                }
            });
            drop(remap);
            compact.complete_ends(tails)
        };
        Ok((compact, translation, completed))
    }

    pub fn outgoing(&self, v: Handle) -> &[Handle] {
        self.outgoing.get(v)
    }

    pub fn segment(&self, id: Handle) -> &Segment {
        &self.segments[id.index()]
    }

    /// Sequence in storage orientation, independent of the handle strand.
    pub fn bases(&self, segment: &Segment) -> &[u8] {
        &self.blocks[segment.block as usize][segment.sequence.clone()]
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

    /// Raw observations collapsed to one vote at this oriented start.
    pub fn discounted_starts(&self, id: Handle) -> u32 {
        u32::from((self.segment(id).repeated_starts >> (2 * id.strand())) & 3)
    }

    pub fn append(&self, id: Handle, skip: usize, seq: &mut Vec<u8>) {
        self.append_range(id, skip..self.segment(id).sequence.len(), seq);
    }

    pub fn append_range(&self, id: Handle, range: std::ops::Range<usize>, seq: &mut Vec<u8>) {
        let bases = self.bases(self.segment(id));
        if id.strand() == 0 {
            seq.extend_from_slice(&bases[range]);
        } else {
            seq.extend(
                bases[bases.len() - range.end..bases.len() - range.start]
                    .iter()
                    .rev()
                    .copied()
                    .map(complement),
            );
        }
    }

    /// Number of trailing bases with just one observation. Shared ends
    /// cannot be shortened independently of their other incoming segments.
    pub fn unconfirmed_end(&self, id: Handle) -> usize {
        let n = self.segment(id).unconfirmed[id.rev().strand()] as usize;
        if n > 0 && self.outgoing(self.end(id).rev()).len() == 1 {
            n
        } else {
            0
        }
    }

    /// Called once per chosen dead end, after checking both orientations
    /// against the unmodified sequences. Each removed base had depth one.
    pub fn clip_end(&mut self, id: Handle, n: usize) {
        let seg = &mut self.segments[id.index()];
        if id.strand() == 0 {
            seg.sequence.end -= n;
        } else {
            seg.sequence.start += n;
        }
        seg.mass -= n as u64;
        seg.unconfirmed[id.rev().strand()] -= n as u8;
    }

    /// Complete only dead ends. A sparse seed can leave up to STEP - 1
    /// observed bases beyond the last vertex. Count all witnesses at that
    /// vertex and stop at the first position without a strict majority.
    fn complete_ends(&mut self, mut tails: Vec<Overhang>) -> (usize, usize) {
        let mut totals = (0, 0);
        tails.sort_unstable_by_key(|tail| tail.vertex());
        for group in tails.chunk_by(|a, b| a.vertex() == b.vertex()) {
            let v = group[0].vertex();

            let mut counts = [[0_u32; 4]; STEP - 1];
            for obs in group {
                for (row, base) in counts.iter_mut().zip(obs.codes()) {
                    row[base] = row[base].saturating_add(1);
                }
            }
            self.extend_end(v, counts, &mut totals);
        }
        totals
    }

    fn extend_end(&mut self, v: Handle, counts: [[u32; 4]; STEP - 1], totals: &mut (usize, usize)) {
        let incoming = self.outgoing.get(v.rev());
        let mut ext = [0; STEP - 1];
        let mut n = 0;
        let mut confirmed = 0;
        for row in counts {
            let sum = row.iter().map(|&x| u64::from(x)).sum::<u64>();
            let Some(i) = row.iter().position(|&x| 2 * u64::from(x) > sum) else {
                break;
            };
            ext[n] = decode_base(i as u8);
            n += 1;
            if sum > 1 {
                confirmed = n;
            }
        }
        if n == 0 {
            return;
        }
        for &reverse in incoming {
            let seg = &mut self.segments[reverse.index()];
            let weak = &mut seg.unconfirmed[reverse.strand()];
            *weak = if confirmed == 0 {
                *weak + n as u8
            } else {
                (n - confirmed) as u8
            };
            let bases = &mut self.blocks[seg.block as usize];
            if reverse.strand() == 0 {
                for &base in &ext[..n] {
                    seg.sequence.start -= 1;
                    bases[seg.sequence.start] = complement(base);
                }
            } else {
                let start = seg.sequence.end;
                seg.sequence.end += n;
                bases[start..seg.sequence.end].copy_from_slice(&ext[..n]);
            }
            seg.mass += n as u64;
            totals.0 += 1;
            totals.1 += n;
        }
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
