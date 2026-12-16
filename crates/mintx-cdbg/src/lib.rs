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
    lookup_id_mask: u32,
    build_threads: usize,
}

#[derive(Debug, Default, Clone, Copy, Eq, PartialEq)]
pub struct WeakTipPruneStats {
    pub candidate_tips: usize,
    pub removed_nodes: usize,
}

/// A bounded copy of a weak tip before pruning changes node indices. The
/// sequence runs from the dead end toward the retained attachment k-mer.
#[derive(Debug, Clone)]
pub struct WeakTipSnapshot {
    pub sequence: Vec<u8>,
    pub weak_counts: Vec<u32>,
    pub weak_mean_qualities: Vec<u8>,
    pub attachment_count: u32,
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
            let mut slot = hash_node_bits(node.bits) as usize & mask;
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
        let mut previous: Option<(usize, mintx_kmer::Canonical, Option<usize>)> = None;
        for_each_canonical_kmer(sequence, self.k, |offset, current| {
            let adjacent_previous =
                previous.filter(|(previous_offset, _, _)| offset == previous_offset + 1);
            // Query a run's first window only when another valid window follows.
            // Later windows reuse this result, including a missing graph node.
            let target = if adjacent_previous.is_some()
                || sequence
                    .get(offset + self.k)
                    .and_then(|&base| mintx_kmer::encode_base(base))
                    .is_some()
            {
                self.lookup(current.bits)
            } else {
                None
            };
            if let Some((previous_offset, previous_kmer, source)) = adjacent_previous {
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
            previous = Some((offset, current, target));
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
        let mut slot = hash_node_bits(bits) as usize & self.mask;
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

fn graph_lookup_id_mask(nodes: u32) -> u32 {
    // One-based IDs reserve zero for an empty slot. Keep up to eight tag
    // bits, including when a large graph needs more than 24 ID bits.
    let id_bits = (u32::BITS - nodes.leading_zeros()).max(24);
    u32::MAX >> (u32::BITS - id_bits)
}

fn hash_node_bits(bits: u128) -> u64 {
    let mut value = bits as u64 ^ (bits >> 64) as u64;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value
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

    /// Discard the graph and return an empty buffer for the next count.
    /// Reuse the node allocation only when it has the count entry layout.
    pub fn into_count_buffer(mut self) -> Vec<KmerCount> {
        if !counts_share_node_layout() {
            return Vec::new();
        }
        self.nodes.clear();
        let mut nodes = ManuallyDrop::new(self.nodes);
        // SAFETY: the allocation has the same size and alignment for both
        // element types. No live nodes remain and the new length is zero.
        // ManuallyDrop transfers sole ownership, including for capacity zero.
        unsafe { Vec::from_raw_parts(nodes.as_mut_ptr().cast(), 0, nodes.capacity()) }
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
            lookup_id_mask: u32::MAX,
            build_threads: threads,
        };
        graph.rebuild_lookup_index();
        graph.build_edges(options);
        Ok(graph)
    }

    pub fn node_index(&self, bits: u128) -> Option<usize> {
        let hash = hash_node_bits(bits);
        let tag_mask = !self.lookup_id_mask;
        let tag = (hash >> 32) as u32 & tag_mask;
        let mut slot = hash as usize & self.lookup_mask;
        loop {
            let encoded = self.lookup_slots[slot];
            if encoded == 0 {
                return None;
            }
            if encoded & tag_mask == tag {
                let index = (encoded & self.lookup_id_mask) as usize - 1;
                if self.nodes[index].bits == bits {
                    return Some(index);
                }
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
        self.prune_weak_tips_with_protected_keys(options, max_tip_kmers, &HashSet::new())
    }

    /// Apply the same tip predicate while preserving explicitly certified
    /// canonical nodes. An empty protection set is the original operation.
    /// The caller owns the raw-evidence certificate; counts alone do not
    /// authorize protection and keys outside this graph have no effect.
    pub fn prune_weak_tips_with_protected_keys(
        &mut self,
        options: GraphOptions,
        max_tip_kmers: usize,
        protected_keys: &HashSet<u128>,
    ) -> WeakTipPruneStats {
        self.prune_weak_tips_impl(options, max_tip_kmers, protected_keys, false)
    }

    /// Prune a freshly inferred graph using the same options used to build it.
    /// The graph's keys, counts, qualities and edges must still be unchanged
    /// since construction. Use `prune_weak_tips_with_protected_keys` when
    /// pruning a modified graph or changing its edge options.
    pub fn prune_inferred_weak_tips(
        &mut self,
        options: GraphOptions,
        max_tip_kmers: usize,
        protected_keys: &HashSet<u128>,
    ) -> WeakTipPruneStats {
        self.prune_weak_tips_impl(options, max_tip_kmers, protected_keys, true)
    }

    fn prune_weak_tips_impl(
        &mut self,
        options: GraphOptions,
        max_tip_kmers: usize,
        protected_keys: &HashSet<u128>,
        freshly_inferred: bool,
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
                if !protected_keys.contains(&self.nodes[index].bits) {
                    remove[index] = true;
                }
            }
        }
        let removed_nodes = remove.iter().filter(|&&value| value).count();
        if removed_nodes > 0 {
            let keep_edges = freshly_inferred && self.has_reciprocal_arc_keys();
            if keep_edges {
                self.clear_arcs_to_removed_nodes(&remove);
            }
            let mut index = 0;
            self.nodes.retain(|_| {
                let keep = !remove[index];
                index += 1;
                keep
            });
            self.rebuild_lookup_index();
            if !keep_edges {
                self.build_edges(options);
            }
        }
        WeakTipPruneStats {
            candidate_tips,
            removed_nodes,
        }
    }

    fn clear_arcs_to_removed_nodes(&mut self, remove: &[bool]) {
        let first_shift = 2 * (self.k - 1);
        for (id, &removed) in remove.iter().enumerate() {
            if !removed {
                continue;
            }
            for orientation in 0..2 {
                let state = id * 2 + orientation;
                let outgoing = self.nodes[id].out_mask[orientation];
                if outgoing == 0 {
                    continue;
                }
                let first = ((self.oriented_bits(state) >> first_shift) & 3) as u8;
                for base in 0..4 {
                    if outgoing & (1 << base) == 0 {
                        continue;
                    }
                    let Some(target) = self.successor(state, base) else {
                        continue;
                    };
                    if !remove[target / 2] {
                        // A retained-to-removed arc is the reverse of a
                        // removed-to-retained arc. The exact edge predicate
                        // depends only on its two unchanged endpoints.
                        let node = &mut self.nodes[target / 2];
                        node.in_mask[target & 1] &= !(1 << first);
                        node.out_mask[(target & 1) ^ 1] &= !(1 << (first ^ 3));
                    }
                }
            }
        }
    }

    /// Snapshot the same weak paths considered by `prune_weak_tips` without
    /// mutating the graph. Hitting the bound fails instead of returning a
    /// silently truncated set of competing regions.
    pub fn snapshot_weak_tips(
        &self,
        options: GraphOptions,
        max_tip_kmers: usize,
        max_snapshot_bases: usize,
    ) -> Result<Vec<WeakTipSnapshot>> {
        let mut snapshots = Vec::new();
        let mut total_bases = 0_usize;
        for start in 0..self.nodes.len() * 2 {
            let weak = self.attached_weak_tip(start, options.trusted_count, max_tip_kmers);
            if weak.is_empty() {
                continue;
            }
            let mut sequence = decode_kmer(self.oriented_bits(start), self.k);
            let mut state = start;
            for _ in 0..weak.len() {
                let (base, next) = self
                    .successors(state)
                    .next()
                    .expect("a captured weak tip has exactly one successor");
                sequence.push(decode_base(base));
                state = next;
            }
            total_bases = total_bases.saturating_add(sequence.len());
            if total_bases > max_snapshot_bases {
                bail!("weak-tip snapshot base budget exceeded");
            }
            snapshots.push(WeakTipSnapshot {
                sequence,
                weak_counts: weak.iter().map(|&id| self.nodes[id].count).collect(),
                weak_mean_qualities: weak.iter().map(|&id| self.nodes[id].mean_quality).collect(),
                attachment_count: self.nodes[state / 2].count,
            });
        }
        Ok(snapshots)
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
            // Count resolved successors, not mask bits that may lack a target.
            let mut successors = self.successors(state);
            let Some((_, next)) = successors.next() else {
                // Do not discard isolated components.
                return Vec::new();
            };
            if successors.next().is_some() {
                // Do not discard a weak branching hub.
                return Vec::new();
            }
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
        let mut out_masks = vec![0_u8; self.nodes.len()];
        let graph = &*self;
        let key_mask = bit_mask(graph.k);
        let high_base_shift = 2 * (graph.k - 1);
        thread::scope(|scope| {
            for (chunk_index, chunk) in out_masks.chunks_mut(chunk_size).enumerate() {
                scope.spawn(move || {
                    let start = chunk_index * chunk_size;
                    for (offset, packed) in chunk.iter_mut().enumerate() {
                        let node_index = start + offset;
                        let source = graph.nodes[node_index];
                        let forward = source.bits & key_mask;
                        let reverse = reverse_complement_bits(forward, graph.k);
                        // All four extensions share the same oriented
                        // (k-1)-mer and reverse complement. Only the incoming
                        // base and its complement change between lookups.
                        let mut masks = [0_u8; 2];
                        for ((bits, reverse_bits), mask) in [(forward, reverse), (reverse, forward)]
                            .into_iter()
                            .zip(&mut masks)
                        {
                            let left = (bits << 2) & key_mask;
                            let right = reverse_bits >> 2;
                            for base in 0_u128..4 {
                                let appended = left | base;
                                let complemented = right | ((base ^ 3) << high_base_shift);
                                let Some(target) = graph.node_index(appended.min(complemented))
                                else {
                                    continue;
                                };
                                if edge_passes(source, graph.nodes[target], options) {
                                    *mask |= 1 << base;
                                }
                            }
                        }
                        *packed = masks[0] | (masks[1] << 4);
                    }
                });
            }
        });
        // With distinct canonical keys and odd k, every arc has an
        // unambiguous reverse-complement arc. Its outgoing base is the
        // complement of our incoming base. This also holds after tip
        // pruning, without another lookup of every retained arc.
        if self.has_reciprocal_arc_keys() {
            for (node, packed) in self.nodes.iter_mut().zip(out_masks) {
                let outgoing = [packed & 0x0f, packed >> 4];
                node.out_mask = outgoing;
                node.in_mask = [
                    outgoing[1].reverse_bits() >> 4,
                    outgoing[0].reverse_bits() >> 4,
                ];
            }
            return;
        }
        for (node, packed) in self.nodes.iter_mut().zip(out_masks) {
            node.out_mask = [packed & 0x0f, packed >> 4];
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

    fn has_reciprocal_arc_keys(&self) -> bool {
        let mask = bit_mask(self.k);
        self.k % 2 == 1
            && self.nodes.iter().enumerate().all(|(index, node)| {
                node.bits <= mask
                    && node.bits < reverse_complement_bits(node.bits, self.k)
                    && (index == 0 || self.nodes[index - 1].bits < node.bits)
            })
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
        self.lookup_id_mask = graph_lookup_id_mask(self.nodes.len() as u32);
        for (index, node) in self.nodes.iter().enumerate() {
            let hash = hash_node_bits(node.bits);
            let mut slot = hash as usize & self.lookup_mask;
            while self.lookup_slots[slot] != 0 {
                slot = (slot + 1) & self.lookup_mask;
            }
            let tag = (hash >> 32) as u32 & !self.lookup_id_mask;
            self.lookup_slots[slot] = tag | u32::try_from(index + 1).unwrap();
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

fn counts_share_node_layout() -> bool {
    size_of::<KmerCount>() == size_of::<Node>() && align_of::<KmerCount>() == align_of::<Node>()
}

fn nodes_from_owned_entries(entries: Vec<KmerCount>) -> Vec<Node> {
    if !counts_share_node_layout() {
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
        self.decode_range(unitig, forward, 0..unitig.len)
    }

    /// Decode only an oriented sequence interval without materializing the
    /// complete unitig. This keeps bounded read walks proportional to the
    /// number of read bases inspected, including on very long unitigs.
    pub fn sequence_range(
        &self,
        id: usize,
        forward: bool,
        range: std::ops::Range<usize>,
    ) -> Result<Vec<u8>> {
        let unitig = self
            .unitigs
            .get(id)
            .ok_or_else(|| anyhow::anyhow!("invalid unitig for sequence interval"))?;
        if range.start > range.end || range.end > unitig.len {
            bail!("invalid oriented unitig sequence interval");
        }
        Ok(self.decode_range(unitig, forward, range))
    }

    fn decode_range(
        &self,
        unitig: &Unitig,
        forward: bool,
        range: std::ops::Range<usize>,
    ) -> Vec<u8> {
        if forward {
            (unitig.start_base + range.start..unitig.start_base + range.end)
                .map(|position| self.decoded_base(position, 0))
                .collect()
        } else {
            let end = unitig.start_base + unitig.len;
            (end - range.end..end - range.start)
                .rev()
                .map(|position| self.decoded_base(position, 3))
                .collect()
        }
    }

    fn decoded_base(&self, position: usize, complement: u8) -> u8 {
        let code = ((self.words[position / 32] >> ((position % 32) * 2)) & 3) as u8;
        decode_base(code ^ complement)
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
struct UnitigAdjacency {
    offsets: Vec<usize>,
    edges: Vec<OrientedUnitig>,
    // Graph repair appends a small number of edges. Copy only the rows it
    // touches, so the read-only representation stays compact.
    updated: HashMap<usize, Vec<OrientedUnitig>>,
}

impl UnitigAdjacency {
    fn new(offsets: Vec<usize>, edges: Vec<OrientedUnitig>) -> Self {
        Self {
            offsets,
            edges,
            updated: HashMap::new(),
        }
    }

    fn row(&self, index: usize) -> &[OrientedUnitig] {
        if !self.updated.is_empty() {
            if let Some(edges) = self.updated.get(&index) {
                return edges;
            }
        }
        &self.edges[self.offsets[index]..self.offsets[index + 1]]
    }

    fn resize(&mut self, rows: usize) {
        self.offsets.resize(rows + 1, self.edges.len());
    }

    fn push(&mut self, index: usize, unitig: OrientedUnitig) {
        let original = &self.edges[self.offsets[index]..self.offsets[index + 1]];
        self.updated
            .entry(index)
            .or_insert_with(|| original.to_vec())
            .push(unitig);
    }
}

#[derive(Debug)]
pub struct UnitigGraph {
    pub store: PackedUnitigStore,
    successors: UnitigAdjacency,
    predecessors: UnitigAdjacency,
}

/// A certified terminal connection supplied to graph-native batch insertion.
/// The sequence includes both shared endpoint k-mers.
#[derive(Debug, Clone, Copy)]
pub struct TerminalBridgeSpec<'a> {
    pub from: OrientedUnitig,
    pub to: OrientedUnitig,
    pub sequence: &'a [u8],
    pub mean_coverage: f32,
    pub mean_quality: f32,
}

struct ComponentSets {
    parent: Vec<usize>,
    sizes: Vec<usize>,
}

impl ComponentSets {
    fn new(count: usize) -> Self {
        Self {
            parent: (0..count).collect(),
            sizes: vec![1; count],
        }
    }

    fn root(&mut self, mut node: usize) -> usize {
        while self.parent[node] != node {
            self.parent[node] = self.parent[self.parent[node]];
            node = self.parent[node];
        }
        node
    }

    fn join(&mut self, left: usize, right: usize) -> bool {
        let mut left = self.root(left);
        let mut right = self.root(right);
        if left == right {
            return false;
        }
        if self.sizes[left] < self.sizes[right] {
            std::mem::swap(&mut left, &mut right);
        }
        self.parent[right] = left;
        self.sizes[left] += self.sizes[right];
        true
    }
}

impl UnitigGraph {
    pub fn build(graph: &BidirectedGraph) -> Result<Self> {
        let store = compact_unitigs(graph)?;
        // Only unitig boundaries need a start index. An empty Vec header for
        // every oriented k-mer previously dominated compaction's peak memory.
        let mut starts = Vec::with_capacity(store.len() * 2);
        for id in 0..store.len() {
            for forward in [true, false] {
                let oriented = OrientedUnitig { id, forward };
                starts.push((store.oriented_start_state(oriented), oriented));
            }
        }
        starts.sort_unstable();
        let rows = starts.len();
        // Reversing a start gives an end on the opposite state of the same
        // k-mer node. Every start owns exactly one outgoing row after reversal.
        let groups = || {
            starts
                .chunk_by(|left, right| left.0 / 2 == right.0 / 2)
                .map(|group| {
                    let split = group.partition_point(|&(state, _)| state & 1 == 0);
                    group.split_at(split)
                })
        };
        let mut out_offsets = vec![0; rows + 1];
        for (even, odd) in groups() {
            for (sources, targets) in [(even, odd), (odd, even)] {
                for &(_, start) in sources {
                    out_offsets[oriented_index(start.reverse()) + 1] = targets.len();
                }
            }
        }
        for row in 0..rows {
            out_offsets[row + 1] += out_offsets[row];
        }
        let edges = out_offsets[rows];
        let placeholder = OrientedUnitig {
            id: 0,
            forward: false,
        };
        let mut outgoing = vec![placeholder; edges];
        for (even, odd) in groups() {
            for (sources, targets) in [(even, odd), (odd, even)] {
                for &(_, start) in sources {
                    let row = oriented_index(start.reverse());
                    let neighbors = &mut outgoing[out_offsets[row]..out_offsets[row + 1]];
                    for (slot, &(_, next)) in neighbors.iter_mut().zip(targets) {
                        *slot = next;
                    }
                }
            }
        }
        drop(starts);
        let mut incoming = Vec::with_capacity(edges);
        let mut in_offsets = Vec::with_capacity(rows + 1);
        in_offsets.push(0);
        for row in 0..rows {
            // The predecessors are reversed successors of the opposite row.
            // Sorting restores the (ID, orientation) order even when both
            // orientations of one unitig share a boundary.
            let reverse = row ^ 1;
            let start = incoming.len();
            incoming.extend(
                outgoing[out_offsets[reverse]..out_offsets[reverse + 1]]
                    .iter()
                    .map(|next| next.reverse()),
            );
            incoming[start..].sort_unstable();
            in_offsets.push(incoming.len());
        }
        Ok(Self {
            store,
            successors: UnitigAdjacency::new(out_offsets, outgoing),
            predecessors: UnitigAdjacency::new(in_offsets, incoming),
        })
    }

    pub fn successors(&self, unitig: OrientedUnitig) -> &[OrientedUnitig] {
        self.successors.row(oriented_index(unitig))
    }

    pub fn predecessors(&self, unitig: OrientedUnitig) -> &[OrientedUnitig] {
        self.predecessors.row(oriented_index(unitig))
    }

    /// Identify weak components while treating reverse views as the same
    /// unitig. This linear pass avoids per-candidate whole-component searches.
    pub fn weak_component_ids(&self) -> Vec<usize> {
        let mut sets = self.component_sets();
        (0..self.store.len()).map(|id| sets.root(id)).collect()
    }

    fn component_sets(&self) -> ComponentSets {
        let mut sets = ComponentSets::new(self.store.len());
        for id in 0..self.store.len() {
            for forward in [true, false] {
                for successor in self.successors(OrientedUnitig { id, forward }) {
                    sets.join(id, successor.id);
                }
            }
        }
        sets
    }

    /// Insert an already certified missing connection between two terminals.
    /// The bridge includes the source's last and destination's first k-mer;
    /// therefore normal placement, threading, inference and GFA output can
    /// consume it. All validation precedes mutation. Certification belongs to
    /// the caller; this method enforces graph topology and sequence overlap.
    pub fn append_terminal_bridge(
        &mut self,
        from: OrientedUnitig,
        to: OrientedUnitig,
        sequence: &[u8],
        k: usize,
        mean_coverage: f32,
        mean_quality: f32,
    ) -> Result<OrientedUnitig> {
        Ok(self
            .append_terminal_bridges(
                &[TerminalBridgeSpec {
                    from,
                    to,
                    sequence,
                    mean_coverage,
                    mean_quality,
                }],
                k,
            )?
            .remove(0))
    }

    /// Validate the complete batch before changing any sequence or edge.
    /// The first repair stage connects different weak components and requires
    /// the new component connections to form a forest. Same-component bubbles
    /// and cyclic component phasing require a separate inference method.
    pub fn append_terminal_bridges(
        &mut self,
        bridges: &[TerminalBridgeSpec<'_>],
        k: usize,
    ) -> Result<Vec<OrientedUnitig>> {
        mintx_kmer::validate_k(k)?;
        let mut sets = self.component_sets();
        let mut endpoints = HashSet::new();
        for bridge in bridges {
            let TerminalBridgeSpec {
                from,
                to,
                sequence,
                mean_coverage,
                mean_quality,
            } = *bridge;
            if from.id >= self.store.len() || to.id >= self.store.len() || from.id == to.id {
                bail!("terminal bridge requires two distinct valid unitigs");
            }
            if !self.successors(from).is_empty()
                || !self.predecessors(to).is_empty()
                || !endpoints.insert(from)
                || !endpoints.insert(to.reverse())
            {
                bail!("terminal bridge endpoints are no longer free or claimed twice");
            }
            if sequence.len() <= k
                || sequence
                    .iter()
                    .any(|&base| mintx_kmer::encode_base(base).is_none())
            {
                bail!("terminal bridge must contain more than k ACGT bases");
            }
            if !mean_coverage.is_finite()
                || mean_coverage <= 0.0
                || !mean_quality.is_finite()
                || !(0.0..=60.0).contains(&mean_quality)
            {
                bail!("terminal bridge coverage or quality is invalid");
            }
            let source = self.store.sequence(from.id, from.forward);
            let target = self.store.sequence(to.id, to.forward);
            if source.len() < k
                || target.len() < k
                || sequence[..k] != source[source.len() - k..]
                || sequence[sequence.len() - k..] != target[..k]
            {
                bail!("terminal bridge does not share both endpoint k-mers");
            }
            if !sets.join(from.id, to.id) {
                bail!("terminal bridge would create a component cycle or same-component repair");
            }
        }
        let mut inserted = Vec::with_capacity(bridges.len());
        for bridge in bridges {
            let id = self.store.push(
                bridge.sequence,
                self.store.oriented_end_state(bridge.from),
                self.store.oriented_start_state(bridge.to),
                bridge.mean_coverage,
                bridge.mean_quality,
                bridge.sequence.len() - k + 1,
            )?;
            self.successors.resize(self.store.len() * 2);
            self.predecessors.resize(self.store.len() * 2);
            let inserted_bridge = OrientedUnitig { id, forward: true };
            for (left, right) in [
                (bridge.from, inserted_bridge),
                (inserted_bridge, bridge.to),
                (bridge.to.reverse(), inserted_bridge.reverse()),
                (inserted_bridge.reverse(), bridge.from.reverse()),
            ] {
                self.successors.push(oriented_index(left), right);
                self.predecessors.push(oriented_index(right), left);
            }
            inserted.push(inserted_bridge);
        }
        Ok(inserted)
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
            let unitig = &self.store.unitigs[pair[1].id];
            let positions = unitig.start_base..unitig.start_base + unitig.len;
            if pair[1].forward {
                append_overlapping_bases(
                    &mut sequence,
                    positions.map(|position| self.store.decoded_base(position, 0)),
                    k,
                )?;
            } else {
                append_overlapping_bases(
                    &mut sequence,
                    positions
                        .rev()
                        .map(|position| self.store.decoded_base(position, 3)),
                    k,
                )?;
            }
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

fn append_overlapping_bases(
    sequence: &mut Vec<u8>,
    mut next: impl ExactSizeIterator<Item = u8>,
    k: usize,
) -> Result<()> {
    if sequence.len() < k
        || next.len() < k
        || !next
            .by_ref()
            .take(k)
            .eq(sequence[sequence.len() - k..].iter().copied())
    {
        bail!("unitig path boundary does not share the expected k-mer");
    }
    sequence.extend(next);
    Ok(())
}

fn oriented_index(unitig: OrientedUnitig) -> usize {
    unitig.id * 2 + usize::from(!unitig.forward)
}

fn compact_unitigs(graph: &BidirectedGraph) -> Result<PackedUnitigStore> {
    let state_count = graph.nodes.len() * 2;
    let mut used = vec![0_u8; state_count];
    let mut store = PackedUnitigStore::default();
    let mut seen_sequences = HashSet::<Vec<u8>>::new();

    // Resolve independent starts concurrently, but commit both orientations
    // in the same state/base order as the serial traversal. Pure cycles have
    // no boundary and are handled by the second pass.
    let mut batch = Vec::new();
    for state in 0..state_count {
        if graph.in_degree(state) == 1 && graph.out_degree(state) == 1 {
            continue;
        }
        let mut pending = graph.nodes[state / 2].out_mask[state & 1] & !used[state];
        while pending != 0 {
            let base = pending.trailing_zeros() as u8;
            pending &= pending - 1;
            batch.push(PendingWalk {
                start: state,
                base,
                steps: Vec::new(),
            });
            if batch.len() == WALK_BATCH {
                commit_walks(
                    graph,
                    &mut batch,
                    &mut used,
                    &mut store,
                    &mut seen_sequences,
                )?;
                batch.clear();
            }
        }
    }
    commit_walks(
        graph,
        &mut batch,
        &mut used,
        &mut store,
        &mut seen_sequences,
    )?;
    for state in 0..state_count {
        let mut pending = graph.nodes[state / 2].out_mask[state & 1] & !used[state];
        while pending != 0 {
            let base = pending.trailing_zeros() as u8;
            pending &= pending - 1;
            let walk = walk_unitig(graph, state, base, &mut used, &[]);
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

// At most 16 MiB of steps per batch on a 64-bit target. The serial
// traversal continues beyond the prefix, so these are not path limits.
const WALK_BATCH: usize = 4096;
const WALK_PREFIX: usize = 256;

struct PendingWalk {
    start: usize,
    base: u8,
    steps: Vec<WalkStep>,
}

#[derive(Clone, Copy)]
struct WalkStep {
    next: usize,
    count: u32,
    quality: u8,
    reverse_base: u8,
    next_base: Option<u8>,
}

fn walk_step(graph: &BidirectedGraph, state: usize, base: u8) -> Option<WalkStep> {
    let next = graph.successor(state, base)?;
    let node = &graph.nodes[next / 2];
    let outgoing = node.out_mask[next & 1];
    let linear = outgoing.is_power_of_two() && node.in_mask[next & 1].is_power_of_two();
    // In the reverse orientation, complementing the first base gives
    // the last base of the stored forward k-mer.
    let bits = graph.nodes[state / 2].bits;
    let reverse_base = if state & 1 == 0 {
        ((bits >> (2 * (graph.k - 1))) as u8 & 3) ^ 3
    } else {
        bits as u8 & 3
    };
    Some(WalkStep {
        next,
        count: node.count,
        quality: node.mean_quality,
        reverse_base,
        next_base: linear.then(|| outgoing.trailing_zeros() as u8),
    })
}

fn commit_walks(
    graph: &BidirectedGraph,
    batch: &mut [PendingWalk],
    used: &mut [u8],
    store: &mut PackedUnitigStore,
    seen: &mut HashSet<Vec<u8>>,
) -> Result<()> {
    if graph.build_threads > 1 && batch.len() >= 128 {
        let chunk_size = batch.len().div_ceil(graph.build_threads).max(64);
        thread::scope(|scope| {
            for chunk in batch.chunks_mut(chunk_size) {
                scope.spawn(move || {
                    for walk in chunk {
                        let mut state = walk.start;
                        let mut base = walk.base;
                        while walk.steps.len() < WALK_PREFIX {
                            let Some(step) = walk_step(graph, state, base) else {
                                break;
                            };
                            walk.steps.push(step);
                            let Some(b) = step.next_base else { break };
                            state = step.next;
                            base = b;
                        }
                    }
                });
            }
        });
    }
    for pending in batch {
        if used[pending.start] & (1 << pending.base) != 0 {
            continue;
        }
        let walk = walk_unitig(graph, pending.start, pending.base, used, &pending.steps);
        add_walk(graph, walk, store, seen)?;
    }
    Ok(())
}

struct Walk {
    seq: Vec<u8>,
    start_state: usize,
    end_state: usize,
    coverage_sum: u64,
    quality_sum: u64,
}

fn walk_unitig(
    graph: &BidirectedGraph,
    start: usize,
    mut base: u8,
    used: &mut [u8],
    prefetched: &[WalkStep],
) -> Walk {
    let mut remaining = prefetched.iter().copied();
    let mut seq = decode_kmer(graph.oriented_bits(start), graph.k);
    let mut coverage_sum = graph.nodes[start / 2].count as u64;
    let mut quality_sum = graph.nodes[start / 2].mean_quality as u64;
    let mut state = start;
    // The live mask always wins over speculation, including when a walk
    // meets its own reverse strand in the middle of a prefetched prefix.
    while used[state] & (1 << base) == 0 {
        let Some(step) = remaining.next().or_else(|| walk_step(graph, state, base)) else {
            break;
        };
        used[state] |= 1 << base;
        used[BidirectedGraph::reverse_state(step.next)] |= 1 << step.reverse_base;
        seq.push(decode_base(base));
        coverage_sum += step.count as u64;
        quality_sum += step.quality as u64;
        state = step.next;
        let Some(b) = step.next_base else { break };
        base = b;
    }
    Walk {
        seq,
        start_state: start,
        end_state: state,
        coverage_sum,
        quality_sum,
    }
}

fn add_walk(
    graph: &BidirectedGraph,
    walk: Walk,
    store: &mut PackedUnitigStore,
    seen: &mut HashSet<Vec<u8>>,
) -> Result<()> {
    // Another walk may already have consumed the first arc in reverse.
    if walk.seq.len() == graph.k {
        return Ok(());
    }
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
    let count = seq.len() - graph.k + 1;
    store.push(
        &seq,
        start_state,
        end_state,
        walk.coverage_sum as f32 / count as f32,
        walk.quality_sum as f32 / count as f32,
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

    #[test]
    fn sparse_boundary_index_matches_dense_adjacency_on_branch_cycle_and_isolated_graphs() {
        for k in [3, 5, 7] {
            let sequences: &[&[u8]] = &[
                b"AACGCTAGGCTATGCCA",
                b"AACGCTAACCTATGCCA",
                b"AAAAAAA",
                b"TCTCTCTCTCT",
                b"GGTACACGTTCA",
            ];
            let counts = sequences
                .iter()
                .flat_map(|sequence| sequence.windows(k))
                .map(|window| (window, 5))
                .collect::<Vec<_>>();
            let dbg = BidirectedGraph::from_spectrum(
                &spectrum_from_counts(&counts, k),
                k,
                GraphOptions::default(),
            )
            .unwrap();
            let graph = UnitigGraph::build(&dbg).unwrap();
            // Independent dense representation used by the previous build.
            let mut dense = vec![Vec::new(); dbg.nodes.len() * 2];
            for id in 0..graph.store.len() {
                for forward in [true, false] {
                    let unitig = OrientedUnitig { id, forward };
                    dense[graph.store.oriented_start_state(unitig)].push(unitig);
                }
            }
            let mut incoming = vec![Vec::new(); graph.store.len() * 2];
            for id in 0..graph.store.len() {
                for forward in [true, false] {
                    let current = OrientedUnitig { id, forward };
                    let mut expected = dense[graph.store.oriented_end_state(current)]
                        .iter()
                        .copied()
                        .filter(|next| *next != current.reverse())
                        .collect::<Vec<_>>();
                    expected.sort_unstable();
                    expected.dedup();
                    assert_eq!(graph.successors(current), expected);
                    for next in expected {
                        incoming[oriented_index(next)].push(current);
                    }
                }
            }
            for id in 0..graph.store.len() {
                for forward in [true, false] {
                    let current = OrientedUnitig { id, forward };
                    let expected = &mut incoming[oriented_index(current)];
                    expected.sort_unstable();
                    expected.dedup();
                    assert_eq!(graph.predecessors(current), expected);
                }
            }
        }
    }

    fn disconnected_bridge_fixture() -> (UnitigGraph, Vec<u8>, OrientedUnitig, OrientedUnitig) {
        let k = 5;
        let left = b"AACGCTAGGCTA";
        let right = b"TGTCCAGTACGA";
        let mut store = PackedUnitigStore::default();
        store
            .push(left, 0, 2, 5.0, 40.0, left.len() - k + 1)
            .unwrap();
        store
            .push(right, 4, 6, 5.0, 40.0, right.len() - k + 1)
            .unwrap();
        let graph = UnitigGraph {
            store,
            successors: UnitigAdjacency::new(vec![0; 5], Vec::new()),
            predecessors: UnitigAdjacency::new(vec![0; 5], Vec::new()),
        };
        let from = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let to = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let mut sequence = left[left.len() - k..].to_vec();
        sequence.extend_from_slice(b"AAG");
        sequence.extend_from_slice(&right[..k]);
        (graph, sequence, from, to)
    }

    #[test]
    fn appended_terminal_bridge_has_both_orientations_and_normal_path_semantics() {
        let (mut graph, sequence, from, to) = disconnected_bridge_fixture();
        let bridge = graph
            .append_terminal_bridge(from, to, &sequence, 5, 3.0, 40.0)
            .unwrap();
        assert_eq!(graph.successors(from), &[bridge]);
        assert_eq!(graph.successors(bridge), &[to]);
        assert_eq!(graph.successors(to.reverse()), &[bridge.reverse()]);
        assert_eq!(graph.successors(bridge.reverse()), &[from.reverse()]);
        let forward = graph.materialize_path(&[from, bridge, to], 5).unwrap();
        let backward = graph
            .materialize_path(&[to.reverse(), bridge.reverse(), from.reverse()], 5)
            .unwrap();
        assert_eq!(backward, reverse_complement_sequence(&forward));
        assert_eq!(
            graph.store.oriented_start_state(bridge),
            graph.store.oriented_end_state(from)
        );
        assert_eq!(
            graph.store.oriented_end_state(bridge),
            graph.store.oriented_start_state(to)
        );
    }

    #[test]
    fn invalid_terminal_bridge_does_not_mutate_graph() {
        let (mut graph, mut sequence, from, to) = disconnected_bridge_fixture();
        sequence[0] = b'T';
        assert!(graph
            .append_terminal_bridge(from, to, &sequence, 5, 3.0, 40.0)
            .is_err());
        assert_eq!(graph.store.len(), 2);
        assert!(graph.successors(from).is_empty());
        assert!(graph.predecessors(to).is_empty());
        let (mut graph, sequence, from, to) = disconnected_bridge_fixture();
        graph
            .append_terminal_bridge(from, to, &sequence, 5, 3.0, 40.0)
            .unwrap();
        assert!(graph
            .append_terminal_bridge(from, to, &sequence, 5, 3.0, 40.0)
            .is_err());
        assert_eq!(graph.store.len(), 3);
    }

    #[test]
    fn terminal_bridge_cycle_is_rejected_before_mutation() {
        let k = 5;
        let left = b"AACCGTTAGGCA";
        let right = b"GGCATTAACCG";
        let mut store = PackedUnitigStore::default();
        store
            .push(left, 0, 2, 5.0, 40.0, left.len() - k + 1)
            .unwrap();
        store
            .push(right, 4, 0, 5.0, 40.0, right.len() - k + 1)
            .unwrap();
        let from = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let to = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let mut graph = UnitigGraph {
            store,
            successors: UnitigAdjacency::new(vec![0; 5], Vec::new()),
            predecessors: UnitigAdjacency::new(vec![0; 5], Vec::new()),
        };
        graph.successors.push(oriented_index(to), from);
        graph.predecessors.push(oriented_index(from), to);
        graph
            .successors
            .push(oriented_index(from.reverse()), to.reverse());
        graph
            .predecessors
            .push(oriented_index(to.reverse()), from.reverse());
        let mut sequence = left[left.len() - k..].to_vec();
        sequence.extend_from_slice(b"TT");
        sequence.extend_from_slice(&right[..k]);
        assert!(graph
            .append_terminal_bridge(from, to, &sequence, k, 3.0, 40.0)
            .unwrap_err()
            .to_string()
            .contains("cycle"));
        assert_eq!(graph.store.len(), 2);
        assert!(graph.successors(from).is_empty());
    }

    #[test]
    fn terminal_bridge_batch_rejects_late_conflict_without_partial_mutation() {
        let (mut graph, sequence, from, to) = disconnected_bridge_fixture();
        let mut second = graph.store.sequence(to.id, to.forward);
        second = second[second.len() - 5..].to_vec();
        second.extend_from_slice(b"CC");
        second.extend_from_slice(&graph.store.sequence(from.id, from.forward)[..5]);
        let specs = [
            TerminalBridgeSpec {
                from,
                to,
                sequence: &sequence,
                mean_coverage: 3.0,
                mean_quality: 40.0,
            },
            TerminalBridgeSpec {
                from: to,
                to: from,
                sequence: &second,
                mean_coverage: 3.0,
                mean_quality: 40.0,
            },
        ];
        assert!(graph
            .append_terminal_bridges(&specs, 5)
            .unwrap_err()
            .to_string()
            .contains("component cycle"));
        assert_eq!(graph.store.len(), 2);
        assert!(graph.successors(from).is_empty());
        assert!(graph.successors(to).is_empty());
    }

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
        let ptr = actual.nodes.as_ptr().cast::<KmerCount>();
        let mut buffer = actual.into_count_buffer();
        assert!(buffer.is_empty());
        if counts_share_node_layout() {
            assert_eq!(buffer.as_ptr(), ptr);
            assert_eq!(buffer.capacity(), source_capacity);
        }
        buffer.extend_from_slice(&spectrum_from_counts(&counts, k).entries);
        assert_eq!(buffer.len(), expected.nodes.len());
    }

    #[test]
    fn owned_empty_entries_build_an_empty_graph() {
        let graph =
            BidirectedGraph::from_entries_with_threads(Vec::new(), 5, GraphOptions::default(), 1)
                .unwrap();
        assert!(graph.nodes.is_empty());
        assert!(graph.into_count_buffer().is_empty());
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
    fn oriented_sequence_intervals_match_full_decode_and_validate_bounds() {
        let mut store = PackedUnitigStore::default();
        store.push(b"AACCG", 0, 2, 4.0, 40.0, 3).unwrap();
        let sequence = (0..71)
            .map(|offset| decode_base(((offset * 17 + offset / 5) % 4) as u8))
            .collect::<Vec<_>>();
        store.push(&sequence, 4, 6, 4.0, 40.0, 67).unwrap();
        for id in 0..store.len() {
            for forward in [true, false] {
                let expected = store.sequence(id, forward);
                for range in [
                    0..0,
                    0..expected.len(),
                    expected.len() - 3..expected.len(),
                    2..5,
                ] {
                    assert_eq!(
                        store.sequence_range(id, forward, range.clone()).unwrap(),
                        expected[range]
                    );
                }
            }
        }
        assert_eq!(
            store.sequence_range(1, false, 27..39).unwrap(),
            store.sequence(1, false)[27..39]
        );
        assert!(store.sequence_range(2, true, 0..1).is_err());
        assert!(store.sequence_range(0, true, 0..6).is_err());
        assert!(store
            .sequence_range(0, true, std::ops::Range { start: 4, end: 3 })
            .is_err());
    }

    #[test]
    fn graph_slot_tags_keep_the_remaining_bits_at_large_id_boundaries() {
        for (nodes, tag_bits) in [
            (0, 8),
            (0x00ff_ffff, 8),
            (0x0100_0000, 7),
            (0x01ff_ffff, 7),
            (0x0200_0000, 6),
            (0x3fff_ffff, 2),
            (0x4000_0000, 1),
            (0x8000_0000, 0),
            (u32::MAX - 1, 0),
        ] {
            let mask = graph_lookup_id_mask(nodes);
            assert_eq!((!mask).count_ones(), tag_bits);
            assert_eq!(nodes & mask, nodes);
        }
    }

    #[test]
    fn tagged_graph_lookup_checks_the_full_key_after_a_probe_match() {
        let spectrum = Spectrum {
            entries: (0_u128..64)
                .step_by(3)
                .map(|bits| KmerCount {
                    bits,
                    count: 5,
                    quality_sum: 200,
                    anchor_count: 0,
                })
                .collect(),
            ..Spectrum::default()
        };
        let graph = BidirectedGraph::from_spectrum(&spectrum, 3, GraphOptions::default()).unwrap();
        // Key 332 shares the lookup slot and fingerprint of present key 21.
        for key in (0_u128..128).chain([332]) {
            assert_eq!(
                graph.node_index(key),
                graph.nodes.iter().position(|node| node.bits == key),
                "key={key}"
            );
        }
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
        let snapshots = graph.snapshot_weak_tips(options, 16, 1_000).unwrap();
        assert!(!snapshots.is_empty());
        assert_eq!(graph.nodes.len(), before);
        assert!(graph.snapshot_weak_tips(options, 16, 0).is_err());
        for snapshot in &snapshots {
            assert_eq!(snapshot.sequence.len(), k + snapshot.weak_counts.len());
            assert_eq!(
                snapshot.weak_counts.len(),
                snapshot.weak_mean_qualities.len()
            );
            assert!(snapshot
                .weak_counts
                .iter()
                .all(|&count| count < options.trusted_count));
            assert!(snapshot.sequence.windows(k).all(|window| {
                let bits = canonical_bits(mintx_kmer::encode_kmer(window).unwrap(), k).bits;
                graph.node_index(bits).is_some()
            }));
        }
        let stats = graph.prune_weak_tips(options, 16);
        assert!(stats.removed_nodes > 0);
        assert_eq!(stats.candidate_tips, snapshots.len());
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
    fn explicit_weak_tip_protection_preserves_canonical_nodes_and_empty_set_is_identical() {
        let k = 5;
        let backbone = b"AACCGTTAGGCA";
        let tip = b"AACCGACCCC";
        let mut counts = backbone
            .windows(k)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        counts.extend(tip.windows(k).map(|window| (window, 2)));
        let options = GraphOptions::default();
        let make = || {
            BidirectedGraph::from_spectrum(&spectrum_from_counts(&counts, k), k, options).unwrap()
        };
        let mut original = make();
        let mut empty = make();
        let a = original.prune_weak_tips(options, 16);
        let b = empty.prune_weak_tips_with_protected_keys(options, 16, &HashSet::new());
        assert_eq!(a, b);
        assert_eq!(
            original
                .nodes
                .iter()
                .map(|n| (n.bits, n.count, n.out_mask, n.in_mask))
                .collect::<Vec<_>>(),
            empty
                .nodes
                .iter()
                .map(|n| (n.bits, n.count, n.out_mask, n.in_mask))
                .collect::<Vec<_>>()
        );
        let mut protected = make();
        let snapshots = protected.snapshot_weak_tips(options, 16, 1000).unwrap();
        let keys = snapshots
            .iter()
            .flat_map(|s| s.sequence[..k + s.weak_counts.len() - 1].windows(k))
            .map(|word| canonical_bits(mintx_kmer::encode_kmer(word).unwrap(), k).bits)
            .collect::<HashSet<_>>();
        let before = protected.nodes.len();
        protected.prune_weak_tips_with_protected_keys(options, 16, &keys);
        assert_eq!(protected.nodes.len(), before);
        for key in keys {
            assert!(protected
                .node_index(canonical_bits(reverse_complement_bits(key, k), k).bits)
                .is_some());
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

#[cfg(test)]
mod lookup_refinement_tests;

#[cfg(test)]
mod observed_lookup_reuse_tests;
