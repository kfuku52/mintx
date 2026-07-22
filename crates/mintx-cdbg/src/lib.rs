use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::mem::{align_of, size_of, ManuallyDrop};
use std::thread;

use anyhow::{bail, Result};
use mintx_kmer::{
    bit_mask, canonical_bits, decode_base, decode_kmer, for_each_canonical_kmer,
    reverse_complement_bits, reverse_complement_sequence, KmerCount, Spectrum,
};

#[derive(Debug, Clone, Copy)]
pub struct GraphOptions {
    pub trusted_count: u32,
    pub low_count_min_mean_quality: u8,
}

impl Default for GraphOptions {
    fn default() -> Self {
        Self {
            trusted_count: 3,
            low_count_min_mean_quality: 25,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Node {
    pub bits: u128,
    pub count: u32,
    pub mean_quality: u8,
    out_mask: [u8; 2],
    in_mask: [u8; 2],
}

#[derive(Debug)]
pub struct BidirectedGraph {
    pub k: usize,
    pub nodes: Vec<Node>,
    lookup_slots: Vec<u32>,
    lookup_mask: usize,
    build_threads: usize,
}

#[derive(Debug, Default, Clone, Copy, Eq, PartialEq)]
pub struct WeakTipPruneStats {
    pub candidate_tips: usize,
    pub removed_nodes: usize,
}

#[derive(Debug, Default, Clone, Copy, Eq, PartialEq)]
pub struct ObservedEdgePruneStats {
    pub inferred_oriented_arcs: usize,
    pub observed_oriented_arcs: usize,
    pub pruned_oriented_arcs: usize,
}

/// Compact k-mer-node index plus two 4-bit outgoing masks per canonical node.
///
/// Slots contain node_index+1 and compare against the graph's sorted node
/// vector, avoiding a second copy of every k-mer key.
pub struct ObservedEdgeIndex<'a> {
    k: usize,
    nodes: &'a [Node],
    slots: Vec<u32>,
    mask: usize,
    edges: Vec<[u8; 2]>,
}

impl<'a> ObservedEdgeIndex<'a> {
    pub fn new(graph: &'a BidirectedGraph) -> Result<Self> {
        if graph.nodes.len() >= u32::MAX as usize {
            bail!("observed-edge index supports fewer than 2^32 graph nodes");
        }
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < graph.nodes.len() {
            capacity = capacity
                .checked_mul(2)
                .ok_or_else(|| anyhow::anyhow!("observed-edge index is too large"))?;
        }
        let mut slots = vec![0_u32; capacity];
        let mask = capacity - 1;
        for (index, node) in graph.nodes.iter().enumerate() {
            let mut slot = hash_node_bits(node.bits) & mask;
            while slots[slot] != 0 {
                slot = (slot + 1) & mask;
            }
            slots[slot] = u32::try_from(index + 1).unwrap();
        }
        Ok(Self {
            k: graph.k,
            nodes: &graph.nodes,
            slots,
            mask,
            edges: vec![[0; 2]; graph.nodes.len()],
        })
    }

    pub fn ingest(&mut self, sequence: &[u8]) {
        let mut previous: Option<(usize, mintx_kmer::Canonical)> = None;
        for_each_canonical_kmer(sequence, self.k, |offset, current| {
            if let Some((previous_offset, previous_kmer)) = previous {
                if offset == previous_offset + 1 {
                    let source = self.lookup(previous_kmer.bits);
                    let target = self.lookup(current.bits);
                    if let (Some(source), Some(target)) = (source, target) {
                        let appended = mintx_kmer::encode_base(sequence[offset + self.k - 1]);
                        let first = mintx_kmer::encode_base(sequence[previous_offset]);
                        if let (Some(appended), Some(first)) = (appended, first) {
                            let source_orientation = usize::from(!previous_kmer.forward);
                            self.edges[source][source_orientation] |= 1 << appended;
                            let reverse_target_orientation = usize::from(current.forward);
                            self.edges[target][reverse_target_orientation] |= 1 << (first ^ 3);
                        }
                    }
                }
            }
            previous = Some((offset, current));
        });
    }

    pub fn memory_bytes(&self) -> usize {
        self.slots.capacity() * std::mem::size_of::<u32>()
            + self.edges.capacity() * std::mem::size_of::<[u8; 2]>()
    }

    pub fn into_masks(self) -> Vec<[u8; 2]> {
        self.edges
    }

    fn lookup(&self, bits: u128) -> Option<usize> {
        let mut slot = hash_node_bits(bits) & self.mask;
        loop {
            let encoded = self.slots[slot];
            if encoded == 0 {
                return None;
            }
            let index = encoded as usize - 1;
            if self.nodes[index].bits == bits {
                return Some(index);
            }
            slot = (slot + 1) & self.mask;
        }
    }
}

fn hash_node_bits(bits: u128) -> usize {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

impl BidirectedGraph {
    pub fn from_spectrum(spectrum: &Spectrum, k: usize, options: GraphOptions) -> Result<Self> {
        Self::from_spectrum_with_threads(spectrum, k, options, 1)
    }

    pub fn from_spectrum_with_threads(
        spectrum: &Spectrum,
        k: usize,
        options: GraphOptions,
        threads: usize,
    ) -> Result<Self> {
        let nodes = spectrum
            .entries
            .iter()
            .copied()
            .map(node_from_kmer_count)
            .collect::<Vec<_>>();
        Self::from_nodes_with_threads(nodes, k, options, threads)
    }

    /// Build a graph while consuming the exact-count entries.
    ///
    /// On targets where [`KmerCount`] and [`Node`] have the same allocation
    /// layout, the count vector's allocation is converted in place instead of
    /// temporarily retaining both large vectors. Other targets transparently
    /// use the ordinary allocating conversion.
    pub fn from_entries_with_threads(
        entries: Vec<KmerCount>,
        k: usize,
        options: GraphOptions,
        threads: usize,
    ) -> Result<Self> {
        let nodes = nodes_from_owned_entries(entries);
        Self::from_nodes_with_threads(nodes, k, options, threads)
    }

    fn from_nodes_with_threads(
        mut nodes: Vec<Node>,
        k: usize,
        options: GraphOptions,
        threads: usize,
    ) -> Result<Self> {
        mintx_kmer::validate_k(k)?;
        if threads == 0 {
            bail!("graph construction thread count must be positive");
        }
        if nodes.windows(2).any(|pair| pair[0].bits > pair[1].bits) {
            nodes.sort_unstable_by_key(|node| node.bits);
        }
        let mut graph = Self {
            k,
            nodes,
            lookup_slots: Vec::new(),
            lookup_mask: 0,
            build_threads: threads,
        };
        graph.rebuild_lookup_index();
        graph.build_edges(options);
        Ok(graph)
    }

    pub fn node_index(&self, bits: u128) -> Option<usize> {
        let mut slot = hash_node_bits(bits) & self.lookup_mask;
        loop {
            let encoded = self.lookup_slots[slot];
            if encoded == 0 {
                return None;
            }
            let index = encoded as usize - 1;
            if self.nodes[index].bits == bits {
                return Some(index);
            }
            slot = (slot + 1) & self.lookup_mask;
        }
    }

    pub fn lookup_index_bytes(&self) -> usize {
        self.lookup_slots.capacity() * std::mem::size_of::<u32>()
    }

    pub fn oriented_bits(&self, state: usize) -> u128 {
        let node = &self.nodes[state / 2];
        if state & 1 == 0 {
            node.bits
        } else {
            reverse_complement_bits(node.bits, self.k)
        }
    }

    pub fn reverse_state(state: usize) -> usize {
        state ^ 1
    }

    pub fn out_degree(&self, state: usize) -> u32 {
        self.nodes[state / 2].out_mask[state & 1].count_ones()
    }

    pub fn in_degree(&self, state: usize) -> u32 {
        self.nodes[state / 2].in_mask[state & 1].count_ones()
    }

    pub fn successors(&self, state: usize) -> impl Iterator<Item = (u8, usize)> + '_ {
        let mask = self.nodes[state / 2].out_mask[state & 1];
        (0_u8..4).filter_map(move |base| {
            if mask & (1 << base) == 0 {
                None
            } else {
                self.successor(state, base).map(|next| (base, next))
            }
        })
    }

    pub fn predecessors(&self, state: usize) -> impl Iterator<Item = (u8, usize)> + '_ {
        let mask = self.nodes[state / 2].in_mask[state & 1];
        (0_u8..4).filter_map(move |base| {
            if mask & (1 << base) == 0 {
                None
            } else {
                self.predecessor(state, base)
                    .map(|previous| (base, previous))
            }
        })
    }

    pub fn successor(&self, state: usize, base: u8) -> Option<usize> {
        let next_bits = ((self.oriented_bits(state) << 2) | base as u128) & bit_mask(self.k);
        let canonical = canonical_bits(next_bits, self.k);
        self.node_index(canonical.bits)
            .map(|index| index * 2 + usize::from(!canonical.forward))
    }

    pub fn predecessor(&self, state: usize, base: u8) -> Option<usize> {
        let shift = 2 * (self.k - 1);
        let previous_bits = ((base as u128) << shift) | (self.oriented_bits(state) >> 2);
        let canonical = canonical_bits(previous_bits, self.k);
        self.node_index(canonical.bits)
            .map(|index| index * 2 + usize::from(!canonical.forward))
    }

    /// Remove short, low-count dead-end paths that attach to the rest of the
    /// graph at exactly one end.
    ///
    /// A path made entirely of nodes below `trusted_count` is removed only
    /// when walking from its dead end reaches a trusted node or a merge. Fully
    /// isolated low-coverage components and low-coverage paths anchored at
    /// both ends are retained. Reverse-complement states mark the same
    /// canonical nodes, so pruning remains bidirected.
    pub fn prune_weak_tips(
        &mut self,
        options: GraphOptions,
        max_tip_kmers: usize,
    ) -> WeakTipPruneStats {
        if max_tip_kmers == 0 || self.nodes.is_empty() {
            return WeakTipPruneStats::default();
        }
        let mut remove = vec![false; self.nodes.len()];
        let mut candidate_tips = 0;
        for state in 0..self.nodes.len() * 2 {
            let path = self.attached_weak_tip(state, options.trusted_count, max_tip_kmers);
            if path.is_empty() {
                continue;
            }
            candidate_tips += 1;
            for index in path {
                remove[index] = true;
            }
        }
        let removed_nodes = remove.iter().filter(|&&value| value).count();
        if removed_nodes > 0 {
            let mut index = 0;
            self.nodes.retain(|_| {
                let keep = !remove[index];
                index += 1;
                keep
            });
            for node in &mut self.nodes {
                node.out_mask = [0; 2];
                node.in_mask = [0; 2];
            }
            self.rebuild_lookup_index();
            self.build_edges(options);
        }
        WeakTipPruneStats {
            candidate_tips,
            removed_nodes,
        }
    }

    pub fn retain_observed_edges(&mut self, masks: &[[u8; 2]]) -> ObservedEdgePruneStats {
        assert_eq!(masks.len(), self.nodes.len());
        let inferred_oriented_arcs = self
            .nodes
            .iter()
            .map(|node| {
                node.out_mask
                    .iter()
                    .map(|mask| mask.count_ones() as usize)
                    .sum::<usize>()
            })
            .sum::<usize>();
        for (node, observed) in self.nodes.iter_mut().zip(masks) {
            node.out_mask[0] &= observed[0];
            node.out_mask[1] &= observed[1];
            node.in_mask = [0; 2];
        }
        let mut observed_oriented_arcs = 0;
        for node_index in 0..self.nodes.len() {
            for orientation in 0..2 {
                let state = node_index * 2 + orientation;
                let mask = self.nodes[node_index].out_mask[orientation];
                for base in 0_u8..4 {
                    if mask & (1 << base) == 0 {
                        continue;
                    }
                    let Some(target) = self.successor(state, base) else {
                        continue;
                    };
                    let first = ((self.oriented_bits(state) >> (2 * (self.k - 1))) & 3) as u8;
                    self.nodes[target / 2].in_mask[target & 1] |= 1 << first;
                    observed_oriented_arcs += 1;
                }
            }
        }
        ObservedEdgePruneStats {
            inferred_oriented_arcs,
            observed_oriented_arcs,
            pruned_oriented_arcs: inferred_oriented_arcs.saturating_sub(observed_oriented_arcs),
        }
    }

    fn attached_weak_tip(
        &self,
        start: usize,
        trusted_count: u32,
        max_tip_kmers: usize,
    ) -> Vec<usize> {
        if self.in_degree(start) != 0 {
            return Vec::new();
        }
        let mut state = start;
        let mut path = Vec::new();
        let mut seen = HashSet::new();
        loop {
            let node = state / 2;
            if self.nodes[node].count >= trusted_count || !seen.insert(node) {
                return Vec::new();
            }
            path.push(node);
            if path.len() > max_tip_kmers {
                return Vec::new();
            }
            let successors = self.successors(state).collect::<Vec<_>>();
            if successors.len() != 1 {
                // Do not discard isolated components or a weak branching hub.
                return Vec::new();
            }
            let next = successors[0].1;
            if self.nodes[next / 2].count >= trusted_count || self.in_degree(next) > 1 {
                return path;
            }
            state = next;
        }
    }

    fn build_edges(&mut self, options: GraphOptions) {
        if self.build_threads > 1 && self.nodes.len() > 1 {
            self.build_edges_parallel(options);
            return;
        }
        for node in &mut self.nodes {
            node.out_mask = [0; 2];
            node.in_mask = [0; 2];
        }
        for node_index in 0..self.nodes.len() {
            for orientation in 0..2 {
                let state = node_index * 2 + orientation;
                let source = self.nodes[node_index];
                let first = ((self.oriented_bits(state) >> (2 * (self.k - 1))) & 3) as u8;
                for base in 0_u8..4 {
                    let Some(next) = self.successor(state, base) else {
                        continue;
                    };
                    if edge_passes(source, self.nodes[next / 2], options) {
                        self.nodes[node_index].out_mask[orientation] |= 1 << base;
                        self.nodes[next / 2].in_mask[next & 1] |= 1 << first;
                    }
                }
            }
        }
    }

    fn build_edges_parallel(&mut self, options: GraphOptions) {
        let workers = self.build_threads.min(self.nodes.len());
        let chunk_size = self.nodes.len().div_ceil(workers);
        let mut out_masks = vec![[0_u8; 2]; self.nodes.len()];
        let graph = &*self;
        thread::scope(|scope| {
            for (chunk_index, chunk) in out_masks.chunks_mut(chunk_size).enumerate() {
                scope.spawn(move || {
                    let start = chunk_index * chunk_size;
                    for (offset, masks) in chunk.iter_mut().enumerate() {
                        let node_index = start + offset;
                        let source = graph.nodes[node_index];
                        for (orientation, mask) in masks.iter_mut().enumerate() {
                            let state = node_index * 2 + orientation;
                            for base in 0_u8..4 {
                                let Some(next) = graph.successor(state, base) else {
                                    continue;
                                };
                                if edge_passes(source, graph.nodes[next / 2], options) {
                                    *mask |= 1 << base;
                                }
                            }
                        }
                    }
                });
            }
        });
        for (node, out_mask) in self.nodes.iter_mut().zip(out_masks) {
            node.out_mask = out_mask;
            node.in_mask = [0; 2];
        }
        for node_index in 0..self.nodes.len() {
            for orientation in 0..2 {
                let state = node_index * 2 + orientation;
                let first = ((self.oriented_bits(state) >> (2 * (self.k - 1))) & 3) as u8;
                let mask = self.nodes[node_index].out_mask[orientation];
                for base in 0_u8..4 {
                    if mask & (1 << base) == 0 {
                        continue;
                    }
                    if let Some(next) = self.successor(state, base) {
                        self.nodes[next / 2].in_mask[next & 1] |= 1 << first;
                    }
                }
            }
        }
    }

    fn rebuild_lookup_index(&mut self) {
        assert!(
            self.nodes.len() < u32::MAX as usize,
            "graph lookup index supports fewer than 2^32 nodes"
        );
        let mut capacity = 8_usize;
        while capacity.saturating_mul(7) / 10 < self.nodes.len() {
            capacity = capacity
                .checked_mul(2)
                .expect("graph lookup index is too large");
        }
        self.lookup_slots.clear();
        self.lookup_slots.resize(capacity, 0);
        self.lookup_mask = capacity - 1;
        for (index, node) in self.nodes.iter().enumerate() {
            let mut slot = hash_node_bits(node.bits) & self.lookup_mask;
            while self.lookup_slots[slot] != 0 {
                slot = (slot + 1) & self.lookup_mask;
            }
            self.lookup_slots[slot] = u32::try_from(index + 1).unwrap();
        }
    }
}

fn node_from_kmer_count(entry: KmerCount) -> Node {
    Node {
        bits: entry.bits,
        count: entry.count,
        mean_quality: entry.mean_quality().round().clamp(0.0, 60.0) as u8,
        out_mask: [0; 2],
        in_mask: [0; 2],
    }
}

fn nodes_from_owned_entries(entries: Vec<KmerCount>) -> Vec<Node> {
    if size_of::<KmerCount>() != size_of::<Node>() || align_of::<KmerCount>() != align_of::<Node>()
    {
        return entries.into_iter().map(node_from_kmer_count).collect();
    }

    let mut entries = ManuallyDrop::new(entries);
    let source = entries.as_mut_ptr();
    let len = entries.len();
    let capacity = entries.capacity();
    let target = source.cast::<Node>();
    // SAFETY: the branch above establishes identical element size and
    // alignment, so the allocation layout and element offsets are valid for
    // `Node`, including the original capacity. `KmerCount` has no destructor.
    // Each initialized source element is read exactly once and immediately
    // replaced by one fully initialized `Node`; `node_from_kmer_count` is a
    // non-allocating, non-panicking scalar conversion. ManuallyDrop prevents
    // the old Vec from freeing the allocation before ownership is transferred.
    unsafe {
        for index in 0..len {
            target
                .add(index)
                .write(node_from_kmer_count(source.add(index).read()));
        }
        Vec::from_raw_parts(target, len, capacity)
    }
}

fn edge_passes(left: Node, right: Node, options: GraphOptions) -> bool {
    left.count.max(right.count) >= options.trusted_count
        || left.mean_quality.min(right.mean_quality) >= options.low_count_min_mean_quality
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct OrientedUnitig {
    pub id: usize,
    pub forward: bool,
}

impl OrientedUnitig {
    pub fn reverse(self) -> Self {
        Self {
            id: self.id,
            forward: !self.forward,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Unitig {
    pub start_base: usize,
    pub len: usize,
    pub start_state: usize,
    pub end_state: usize,
    pub mean_coverage: f32,
    pub mean_quality: f32,
    pub kmer_count: usize,
}

#[derive(Debug, Default)]
pub struct PackedUnitigStore {
    words: Vec<u64>,
    base_len: usize,
    pub unitigs: Vec<Unitig>,
}

impl PackedUnitigStore {
    pub fn push(
        &mut self,
        seq: &[u8],
        start_state: usize,
        end_state: usize,
        mean_coverage: f32,
        mean_quality: f32,
        kmer_count: usize,
    ) -> Result<usize> {
        let start_base = self.base_len;
        for &base in seq {
            let code = mintx_kmer::encode_base(base)
                .ok_or_else(|| anyhow::anyhow!("non-ACGT base in unitig"))?
                as u64;
            let word = self.base_len / 32;
            let shift = (self.base_len % 32) * 2;
            if word == self.words.len() {
                self.words.push(0);
            }
            self.words[word] |= code << shift;
            self.base_len += 1;
        }
        let id = self.unitigs.len();
        self.unitigs.push(Unitig {
            start_base,
            len: seq.len(),
            start_state,
            end_state,
            mean_coverage,
            mean_quality,
            kmer_count,
        });
        Ok(id)
    }

    pub fn len(&self) -> usize {
        self.unitigs.len()
    }

    pub fn is_empty(&self) -> bool {
        self.unitigs.is_empty()
    }

    pub fn sequence(&self, id: usize, forward: bool) -> Vec<u8> {
        let unitig = &self.unitigs[id];
        let mut seq = Vec::with_capacity(unitig.len);
        for offset in 0..unitig.len {
            let position = unitig.start_base + offset;
            let word = self.words[position / 32];
            seq.push(decode_base(((word >> ((position % 32) * 2)) & 3) as u8));
        }
        if forward {
            seq
        } else {
            reverse_complement_sequence(&seq)
        }
    }

    pub fn oriented_start_state(&self, unitig: OrientedUnitig) -> usize {
        if unitig.forward {
            self.unitigs[unitig.id].start_state
        } else {
            BidirectedGraph::reverse_state(self.unitigs[unitig.id].end_state)
        }
    }

    pub fn oriented_end_state(&self, unitig: OrientedUnitig) -> usize {
        if unitig.forward {
            self.unitigs[unitig.id].end_state
        } else {
            BidirectedGraph::reverse_state(self.unitigs[unitig.id].start_state)
        }
    }

    pub fn packed_bytes(&self) -> usize {
        self.words.len() * std::mem::size_of::<u64>()
    }
}

#[derive(Debug)]
pub struct UnitigGraph {
    pub store: PackedUnitigStore,
    successors: Vec<Vec<OrientedUnitig>>,
    predecessors: Vec<Vec<OrientedUnitig>>,
}

impl UnitigGraph {
    pub fn build(graph: &BidirectedGraph) -> Result<Self> {
        let store = compact_unitigs(graph)?;
        let state_count = graph.nodes.len() * 2;
        let mut starts = vec![Vec::<OrientedUnitig>::new(); state_count];
        for id in 0..store.len() {
            for forward in [true, false] {
                let oriented = OrientedUnitig { id, forward };
                starts[store.oriented_start_state(oriented)].push(oriented);
            }
        }
        let mut successors = vec![Vec::new(); store.len() * 2];
        let mut predecessors = vec![Vec::new(); store.len() * 2];
        for id in 0..store.len() {
            for forward in [true, false] {
                let current = OrientedUnitig { id, forward };
                let current_index = oriented_index(current);
                let end = store.oriented_end_state(current);
                for &next in &starts[end] {
                    if next == current.reverse() {
                        continue;
                    }
                    successors[current_index].push(next);
                    predecessors[oriented_index(next)].push(current);
                }
                successors[current_index].sort_unstable();
                successors[current_index].dedup();
            }
        }
        for values in &mut predecessors {
            values.sort_unstable();
            values.dedup();
        }
        Ok(Self {
            store,
            successors,
            predecessors,
        })
    }

    pub fn successors(&self, unitig: OrientedUnitig) -> &[OrientedUnitig] {
        &self.successors[oriented_index(unitig)]
    }

    pub fn predecessors(&self, unitig: OrientedUnitig) -> &[OrientedUnitig] {
        &self.predecessors[oriented_index(unitig)]
    }

    pub fn materialize_path(&self, path: &[OrientedUnitig], k: usize) -> Result<Vec<u8>> {
        let Some(&first) = path.first() else {
            return Ok(Vec::new());
        };
        let mut sequence = self.store.sequence(first.id, first.forward);
        for pair in path.windows(2) {
            if !self.successors(pair[0]).contains(&pair[1]) {
                bail!("unitig path contains a graph-incompatible transition");
            }
            let next = self.store.sequence(pair[1].id, pair[1].forward);
            if sequence.len() < k || next.len() < k || sequence[sequence.len() - k..] != next[..k] {
                bail!("unitig path boundary does not share the expected k-mer");
            }
            sequence.extend_from_slice(&next[k..]);
        }
        Ok(sequence)
    }

    pub fn write_gfa(&self, mut writer: impl Write, k: usize) -> Result<()> {
        writeln!(writer, "H\tVN:Z:1.0")?;
        for id in 0..self.store.len() {
            let seq = self.store.sequence(id, true);
            writeln!(
                writer,
                "S\tu{}\t{}\tKC:i:{}\tRC:f:{:.3}",
                id,
                String::from_utf8_lossy(&seq),
                self.store.unitigs[id].kmer_count,
                self.store.unitigs[id].mean_coverage
            )?;
        }
        let mut seen = HashSet::new();
        for id in 0..self.store.len() {
            for forward in [true, false] {
                let from = OrientedUnitig { id, forward };
                for &to in self.successors(from) {
                    let key = (from, to);
                    let reverse = (to.reverse(), from.reverse());
                    if seen.contains(&reverse) || !seen.insert(key) {
                        continue;
                    }
                    writeln!(
                        writer,
                        "L\tu{}\t{}\tu{}\t{}\t{}M",
                        from.id,
                        if from.forward { '+' } else { '-' },
                        to.id,
                        if to.forward { '+' } else { '-' },
                        k
                    )?;
                }
            }
        }
        Ok(())
    }
}

fn oriented_index(unitig: OrientedUnitig) -> usize {
    unitig.id * 2 + usize::from(!unitig.forward)
}

fn compact_unitigs(graph: &BidirectedGraph) -> Result<PackedUnitigStore> {
    let state_count = graph.nodes.len() * 2;
    let mut used = vec![0_u8; state_count];
    let mut store = PackedUnitigStore::default();
    let mut seen_sequences = HashSet::<Vec<u8>>::new();

    for state in 0..state_count {
        if graph.in_degree(state) == 1 && graph.out_degree(state) == 1 {
            continue;
        }
        for (base, _) in graph.successors(state) {
            if used[state] & (1 << base) != 0 {
                continue;
            }
            let walk = walk_unitig(graph, state, base, &mut used);
            add_walk(graph, walk, &mut store, &mut seen_sequences)?;
        }
    }
    for state in 0..state_count {
        for (base, _) in graph.successors(state) {
            if used[state] & (1 << base) != 0 {
                continue;
            }
            let walk = walk_unitig(graph, state, base, &mut used);
            add_walk(graph, walk, &mut store, &mut seen_sequences)?;
        }
    }
    for node_index in 0..graph.nodes.len() {
        let state = node_index * 2;
        if graph.in_degree(state) == 0 && graph.out_degree(state) == 0 {
            let seq = decode_kmer(graph.nodes[node_index].bits, graph.k);
            if seen_sequences.insert(seq.clone()) {
                store.push(
                    &seq,
                    state,
                    state,
                    graph.nodes[node_index].count as f32,
                    graph.nodes[node_index].mean_quality as f32,
                    1,
                )?;
            }
        }
    }
    Ok(store)
}

struct Walk {
    seq: Vec<u8>,
    start_state: usize,
    end_state: usize,
    nodes: Vec<usize>,
}

fn walk_unitig(graph: &BidirectedGraph, start: usize, first_base: u8, used: &mut [u8]) -> Walk {
    let mut seq = decode_kmer(graph.oriented_bits(start), graph.k);
    let mut nodes = vec![start / 2];
    let mut state = start;
    let mut base = first_base;
    loop {
        if used[state] & (1 << base) != 0 {
            break;
        }
        let Some(next) = graph.successor(state, base) else {
            break;
        };
        mark_arc_and_reverse(graph, used, state, base, next);
        seq.push(decode_base(base));
        nodes.push(next / 2);
        state = next;
        if graph.in_degree(state) != 1 || graph.out_degree(state) != 1 {
            break;
        }
        let Some((next_base, _)) = graph.successors(state).next() else {
            break;
        };
        base = next_base;
    }
    Walk {
        seq,
        start_state: start,
        end_state: state,
        nodes,
    }
}

fn mark_arc_and_reverse(
    graph: &BidirectedGraph,
    used: &mut [u8],
    state: usize,
    base: u8,
    next: usize,
) {
    used[state] |= 1 << base;
    let first = ((graph.oriented_bits(state) >> (2 * (graph.k - 1))) & 3) as u8;
    let reverse_base = first ^ 3;
    used[BidirectedGraph::reverse_state(next)] |= 1 << reverse_base;
}

fn add_walk(
    graph: &BidirectedGraph,
    walk: Walk,
    store: &mut PackedUnitigStore,
    seen: &mut HashSet<Vec<u8>>,
) -> Result<()> {
    let reverse = reverse_complement_sequence(&walk.seq);
    let (seq, start_state, end_state) = if reverse < walk.seq {
        (
            reverse,
            BidirectedGraph::reverse_state(walk.end_state),
            BidirectedGraph::reverse_state(walk.start_state),
        )
    } else {
        (walk.seq, walk.start_state, walk.end_state)
    };
    if !seen.insert(seq.clone()) {
        return Ok(());
    }
    let (coverage_sum, quality_sum) = walk.nodes.iter().fold((0_u64, 0_u64), |acc, &index| {
        (
            acc.0 + graph.nodes[index].count as u64,
            acc.1 + graph.nodes[index].mean_quality as u64,
        )
    });
    let count = walk.nodes.len().max(1);
    store.push(
        &seq,
        start_state,
        end_state,
        coverage_sum as f32 / count as f32,
        quality_sum as f32 / count as f32,
        count,
    )?;
    Ok(())
}

pub fn spectrum_from_counts(counts: &[(&[u8], u32)], k: usize) -> Spectrum {
    let mut combined = HashMap::<u128, (u32, u64)>::new();
    for &(seq, count) in counts {
        let bits = mintx_kmer::encode_kmer(seq).unwrap();
        let bits = canonical_bits(bits, k).bits;
        let entry = combined.entry(bits).or_default();
        entry.0 += count;
        entry.1 += count as u64 * 40;
    }
    let mut entries = combined
        .into_iter()
        .map(|(bits, (count, quality_sum))| KmerCount {
            bits,
            count,
            quality_sum,
            anchor_count: 0,
        })
        .collect::<Vec<_>>();
    entries.sort_unstable_by_key(|entry| entry.bits);
    Spectrum {
        entries,
        ..Spectrum::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn graph_for_sequence(sequence: &[u8], k: usize) -> BidirectedGraph {
        let counts = sequence
            .windows(k)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, k),
            k,
            GraphOptions::default(),
        )
        .unwrap()
    }

    #[test]
    fn owned_entries_build_the_same_graph_without_changing_capacity() {
        let k = 5;
        let counts = b"AACCGTTAGGCATCGA"
            .windows(k)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        let spectrum = spectrum_from_counts(&counts, k);
        let expected =
            BidirectedGraph::from_spectrum(&spectrum, k, GraphOptions::default()).unwrap();
        let source_capacity = spectrum.entries.capacity();
        let actual = BidirectedGraph::from_entries_with_threads(
            spectrum.entries,
            k,
            GraphOptions::default(),
            1,
        )
        .unwrap();

        assert_eq!(actual.nodes.len(), expected.nodes.len());
        assert_eq!(actual.lookup_slots, expected.lookup_slots);
        assert_eq!(actual.lookup_mask, expected.lookup_mask);
        if std::mem::size_of::<KmerCount>() == std::mem::size_of::<Node>()
            && std::mem::align_of::<KmerCount>() == std::mem::align_of::<Node>()
        {
            assert_eq!(actual.nodes.capacity(), source_capacity);
        }
        for (actual, expected) in actual.nodes.iter().zip(&expected.nodes) {
            assert_eq!(actual.bits, expected.bits);
            assert_eq!(actual.count, expected.count);
            assert_eq!(actual.mean_quality, expected.mean_quality);
            assert_eq!(actual.out_mask, expected.out_mask);
            assert_eq!(actual.in_mask, expected.in_mask);
        }
    }

    #[test]
    fn owned_empty_entries_build_an_empty_graph() {
        let graph =
            BidirectedGraph::from_entries_with_threads(Vec::new(), 5, GraphOptions::default(), 1)
                .unwrap();
        assert!(graph.nodes.is_empty());
    }

    #[test]
    fn compacts_linear_bidirected_graph_once() {
        let graph = graph_for_sequence(b"AACCGTTAGGCA", 5);
        let unitigs = UnitigGraph::build(&graph).unwrap();
        assert_eq!(unitigs.store.len(), 1);
        let seq = unitigs.store.sequence(0, true);
        let rc = reverse_complement_sequence(b"AACCGTTAGGCA");
        assert_eq!(seq, b"AACCGTTAGGCA".as_slice().min(rc.as_slice()));
    }

    #[test]
    fn packed_store_roundtrips_both_orientations() {
        let mut store = PackedUnitigStore::default();
        store.push(b"AACCG", 0, 2, 4.0, 40.0, 3).unwrap();
        assert_eq!(store.sequence(0, true), b"AACCG");
        assert_eq!(store.sequence(0, false), b"CGGTT");
    }

    #[test]
    fn branch_graph_exposes_oriented_links() {
        let mut counts = Vec::new();
        for seq in [b"AACCGTTA".as_slice(), b"AACCGCTA".as_slice()] {
            counts.extend(seq.windows(3).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 3),
            3,
            GraphOptions::default(),
        )
        .unwrap();
        let unitigs = UnitigGraph::build(&graph).unwrap();
        assert!(unitigs.store.len() >= 3);
        assert!(unitigs
            .store
            .unitigs
            .iter()
            .enumerate()
            .any(|(id, _)| !unitigs
                .successors(OrientedUnitig { id, forward: true })
                .is_empty()
                || !unitigs
                    .successors(OrientedUnitig { id, forward: false })
                    .is_empty()));
    }

    #[test]
    fn weak_attached_tip_is_pruned_but_isolated_component_is_retained() {
        let k = 5;
        let backbone = b"AACCGTTAGGCA";
        let tip = b"AACCGACCCC";
        let isolated = b"TATATCGCGA";
        let mut counts = backbone
            .windows(k)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        counts.extend(tip.windows(k).map(|window| (window, 2)));
        counts.extend(isolated.windows(k).map(|window| (window, 2)));
        let options = GraphOptions::default();
        let mut graph =
            BidirectedGraph::from_spectrum(&spectrum_from_counts(&counts, k), k, options).unwrap();
        let before = graph.nodes.len();
        let stats = graph.prune_weak_tips(options, 16);
        assert!(stats.removed_nodes > 0);
        assert!(graph.nodes.len() < before);
        for kmer in isolated.windows(k) {
            let bits = canonical_bits(mintx_kmer::encode_kmer(kmer).unwrap(), k).bits;
            assert!(graph.node_index(bits).is_some());
        }
        for kmer in backbone.windows(k) {
            let bits = canonical_bits(mintx_kmer::encode_kmer(kmer).unwrap(), k).bits;
            assert!(graph.node_index(bits).is_some());
        }
    }

    #[test]
    fn observed_edges_remove_unseen_recombinations_and_keep_reverse_arcs() {
        let counts = [b"AACCGTTA".as_slice(), b"AACCATTA".as_slice()]
            .into_iter()
            .flat_map(|sequence| sequence.windows(3).map(|window| (window, 5)))
            .collect::<Vec<_>>();
        let options = GraphOptions::default();
        let mut graph =
            BidirectedGraph::from_spectrum(&spectrum_from_counts(&counts, 3), 3, options).unwrap();
        let mut observed = ObservedEdgeIndex::new(&graph).unwrap();
        observed.ingest(b"AACCGTTA");
        observed.ingest(b"AACCATTA");
        let memory = observed.memory_bytes();
        let stats = graph.retain_observed_edges(&observed.into_masks());
        assert!(memory > 0);
        assert!(stats.observed_oriented_arcs > 0);
        assert!(stats.pruned_oriented_arcs > 0);
        for state in 0..graph.nodes.len() * 2 {
            for (_, next) in graph.successors(state) {
                let reverse = BidirectedGraph::reverse_state(next);
                assert!(graph
                    .successors(reverse)
                    .any(|(_, value)| value == BidirectedGraph::reverse_state(state)));
            }
        }
    }
}
