use std::collections::{HashMap, HashSet};

use mintx_cdbg::{OrientedUnitig, UnitigGraph};
use mintx_kmer::for_each_canonical_kmer;

#[derive(Debug, Clone, Copy)]
struct Placement {
    unitig: usize,
    offset: usize,
    canonical_forward: bool,
}

#[derive(Debug, Clone, Default)]
pub struct ThreadedRead {
    pub path: Vec<OrientedUnitig>,
    pub first_unitig_offset: usize,
    pub last_unitig_offset: usize,
    pub first_read_offset: usize,
    pub last_read_offset: usize,
    pub read_len: usize,
}

#[derive(Debug, Clone, Copy)]
struct PlacementHit {
    unitig: OrientedUnitig,
    first_unitig_offset: usize,
    last_unitig_offset: usize,
    first_read_offset: usize,
    last_read_offset: usize,
}

const AMBIGUOUS_PLACEMENT: u64 = 1_u64 << 63;
const ORIENTATION_BIT: u64 = 1_u64 << 31;
const UNITIG_MASK: u64 = ORIENTATION_BIT - 1;
const OFFSET_MASK: u64 = UNITIG_MASK;

#[derive(Debug)]
enum PlacementTable {
    Narrow(Vec<(u64, u64)>),
    Wide(Vec<(u128, u64)>),
}

#[derive(Debug)]
pub struct PlacementIndex {
    k: usize,
    placements: PlacementTable,
    narrow_slots: Vec<u32>,
    narrow_mask: usize,
}

impl PlacementIndex {
    pub fn build(graph: &UnitigGraph, k: usize) -> Self {
        assert!(
            graph.store.len() <= UNITIG_MASK as usize,
            "placement index supports at most 2^31-1 unitigs"
        );
        let (placements, narrow_slots, narrow_mask) = if k <= 32 {
            let mut entries = Vec::new();
            for unitig in 0..graph.store.len() {
                let sequence = graph.store.sequence(unitig, true);
                for_each_canonical_kmer(&sequence, k, |offset, canonical| {
                    entries.push((
                        canonical.bits as u64,
                        encode_placement(unitig, offset, canonical.forward),
                    ));
                });
            }
            entries.sort_unstable_by_key(|entry| entry.0);
            collapse_narrow_placements(&mut entries);
            let (slots, mask) = build_narrow_slots(&entries);
            (PlacementTable::Narrow(entries), slots, mask)
        } else {
            let mut entries = Vec::new();
            for unitig in 0..graph.store.len() {
                let sequence = graph.store.sequence(unitig, true);
                for_each_canonical_kmer(&sequence, k, |offset, canonical| {
                    entries.push((
                        canonical.bits,
                        encode_placement(unitig, offset, canonical.forward),
                    ));
                });
            }
            entries.sort_unstable_by_key(|entry| entry.0);
            collapse_wide_placements(&mut entries);
            (PlacementTable::Wide(entries), Vec::new(), 0)
        };
        Self {
            k,
            placements,
            narrow_slots,
            narrow_mask,
        }
    }

    pub fn thread(&self, seq: &[u8], graph: &UnitigGraph) -> Vec<OrientedUnitig> {
        self.thread_with_offsets(seq, graph).path
    }

    pub fn thread_with_offsets(&self, seq: &[u8], graph: &UnitigGraph) -> ThreadedRead {
        let mut hits = Vec::<PlacementHit>::new();
        for_each_canonical_kmer(seq, self.k, |read_offset, canonical| {
            let Some(metadata) = self.lookup(canonical.bits) else {
                return;
            };
            let placement = decode_placement(metadata);
            let unitig = OrientedUnitig {
                id: placement.unitig,
                forward: canonical.forward == placement.canonical_forward,
            };
            let unitig_len = graph.store.unitigs[unitig.id].len;
            let unitig_offset = if unitig.forward {
                placement.offset
            } else {
                unitig_len.saturating_sub(self.k + placement.offset)
            };
            if let Some(last) = hits.last_mut().filter(|hit| hit.unitig == unitig) {
                last.last_unitig_offset = unitig_offset;
                last.last_read_offset = read_offset;
            } else {
                hits.push(PlacementHit {
                    unitig,
                    first_unitig_offset: unitig_offset,
                    last_unitig_offset: unitig_offset,
                    first_read_offset: read_offset,
                    last_read_offset: read_offset,
                });
            }
        });
        let selected = longest_graph_compatible_segment(&hits, graph);
        let Some(first) = selected.first() else {
            return ThreadedRead {
                read_len: seq.len(),
                ..ThreadedRead::default()
            };
        };
        let last = selected.last().unwrap();
        let mut path = Vec::new();
        for hit in selected {
            if path.last() != Some(&hit.unitig) {
                path.push(hit.unitig);
            }
        }
        ThreadedRead {
            path,
            first_unitig_offset: first.first_unitig_offset,
            last_unitig_offset: last.last_unitig_offset,
            first_read_offset: first.first_read_offset,
            last_read_offset: last.last_read_offset,
            read_len: seq.len(),
        }
    }

    pub fn unique_kmers(&self) -> usize {
        match &self.placements {
            PlacementTable::Narrow(entries) => entries
                .iter()
                .filter(|entry| entry.1 != AMBIGUOUS_PLACEMENT)
                .count(),
            PlacementTable::Wide(entries) => entries
                .iter()
                .filter(|entry| entry.1 != AMBIGUOUS_PLACEMENT)
                .count(),
        }
    }

    pub fn memory_bytes(&self) -> usize {
        let placements = match &self.placements {
            PlacementTable::Narrow(entries) => entries.capacity() * size_of::<(u64, u64)>(),
            PlacementTable::Wide(entries) => entries.capacity() * size_of::<(u128, u64)>(),
        };
        placements + self.narrow_slots.capacity() * size_of::<u32>()
    }

    fn lookup(&self, bits: u128) -> Option<u64> {
        let metadata = match &self.placements {
            PlacementTable::Narrow(entries) => {
                let bits = u64::try_from(bits).ok()?;
                let mut slot = hash_narrow_bits(bits) & self.narrow_mask;
                loop {
                    let encoded = self.narrow_slots[slot];
                    if encoded == 0 {
                        break None;
                    }
                    let index = encoded as usize - 1;
                    if entries[index].0 == bits {
                        break Some(entries[index].1);
                    }
                    slot = (slot + 1) & self.narrow_mask;
                }
            }
            PlacementTable::Wide(entries) => entries
                .binary_search_by_key(&bits, |entry| entry.0)
                .ok()
                .map(|index| entries[index].1),
        }?;
        (metadata != AMBIGUOUS_PLACEMENT).then_some(metadata)
    }
}

fn build_narrow_slots(entries: &[(u64, u64)]) -> (Vec<u32>, usize) {
    assert!(
        entries.len() < u32::MAX as usize,
        "placement index supports fewer than 2^32 distinct k-mers"
    );
    let mut capacity = 8_usize;
    while capacity.saturating_mul(7) / 10 < entries.len() {
        capacity = capacity
            .checked_mul(2)
            .expect("placement lookup table is too large");
    }
    let mut slots = vec![0_u32; capacity];
    let mask = capacity - 1;
    for (index, &(bits, _)) in entries.iter().enumerate() {
        let mut slot = hash_narrow_bits(bits) & mask;
        while slots[slot] != 0 {
            slot = (slot + 1) & mask;
        }
        slots[slot] = u32::try_from(index + 1).unwrap();
    }
    (slots, mask)
}

fn hash_narrow_bits(bits: u64) -> usize {
    let mut value = bits;
    value ^= value >> 30;
    value = value.wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value ^= value >> 27;
    value = value.wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^= value >> 31;
    value as usize
}

fn encode_placement(unitig: usize, offset: usize, canonical_forward: bool) -> u64 {
    assert!(
        offset <= OFFSET_MASK as usize,
        "unitig is too long for the compact placement index"
    );
    unitig as u64 | ((canonical_forward as u64) * ORIENTATION_BIT) | ((offset as u64) << 32)
}

fn decode_placement(metadata: u64) -> Placement {
    Placement {
        unitig: (metadata & UNITIG_MASK) as usize,
        offset: (metadata >> 32) as usize,
        canonical_forward: metadata & ORIENTATION_BIT != 0,
    }
}

fn collapse_narrow_placements(entries: &mut Vec<(u64, u64)>) {
    let mut read = 0;
    let mut write = 0;
    while read < entries.len() {
        let key = entries[read].0;
        let start = read;
        while read < entries.len() && entries[read].0 == key {
            read += 1;
        }
        entries[write] = if read - start == 1 {
            entries[start]
        } else {
            (key, AMBIGUOUS_PLACEMENT)
        };
        write += 1;
    }
    entries.truncate(write);
    entries.shrink_to_fit();
}

fn collapse_wide_placements(entries: &mut Vec<(u128, u64)>) {
    let mut read = 0;
    let mut write = 0;
    while read < entries.len() {
        let key = entries[read].0;
        let start = read;
        while read < entries.len() && entries[read].0 == key {
            read += 1;
        }
        entries[write] = if read - start == 1 {
            entries[start]
        } else {
            (key, AMBIGUOUS_PLACEMENT)
        };
        write += 1;
    }
    entries.truncate(write);
    entries.shrink_to_fit();
}

fn longest_graph_compatible_segment<'a>(
    hits: &'a [PlacementHit],
    graph: &UnitigGraph,
) -> &'a [PlacementHit] {
    if hits.len() <= 1 {
        return hits;
    }
    let mut best = (0, 1);
    let mut start = 0;
    for index in 1..hits.len() {
        if hits[index].unitig != hits[index - 1].unitig
            && !graph
                .successors(hits[index - 1].unitig)
                .contains(&hits[index].unitig)
        {
            if index - start > best.1 - best.0 {
                best = (start, index);
            }
            start = index;
        }
    }
    if hits.len() - start > best.1 - best.0 {
        best = (start, hits.len());
    }
    &hits[best.0..best.1]
}

#[derive(Debug, Clone, Default)]
pub struct EvidenceClass {
    pub path: Vec<OrientedUnitig>,
    pub read_support: u32,
    pub pair_support: u32,
    pub long_support: u32,
}

impl EvidenceClass {
    pub fn total_support(&self) -> u32 {
        self.read_support
            .saturating_add(self.pair_support.saturating_mul(2))
            .saturating_add(self.long_support.saturating_mul(4))
    }
}

#[derive(Debug, Default, Clone, Copy, Eq, PartialEq)]
pub struct EvidenceStats {
    pub threaded_reads: u64,
    pub unthreaded_reads: u64,
    pub threaded_pairs: u64,
    pub uniquely_bridged_pairs: u64,
    pub ambiguous_pairs: u64,
    pub bridged_internal_bases: u64,
    pub max_bridged_internal_bases: usize,
    pub rejected_fragment_geometry_pairs: u64,
    pub rejected_overlength_fragment_pairs: u64,
    pub max_estimated_fragment_span: usize,
    pub threaded_long_reads: u64,
}

#[derive(Debug, Default)]
pub struct EvidenceHypergraph {
    pub classes: Vec<EvidenceClass>,
    pub pair_links: HashMap<(OrientedUnitig, OrientedUnitig), u32>,
    pub ambiguous_pair_links: HashMap<(OrientedUnitig, OrientedUnitig), u32>,
    pub capture_ambiguous_pair_links: bool,
    pub stats: EvidenceStats,
    class_index: HashMap<Vec<OrientedUnitig>, usize>,
}

impl EvidenceHypergraph {
    pub fn merge(&mut self, other: Self) {
        self.capture_ambiguous_pair_links |= other.capture_ambiguous_pair_links;
        for class in other.classes {
            let target = self.class_mut(class.path);
            target.read_support = target.read_support.saturating_add(class.read_support);
            target.pair_support = target.pair_support.saturating_add(class.pair_support);
            target.long_support = target.long_support.saturating_add(class.long_support);
        }
        for (link, count) in other.pair_links {
            let target = self.pair_links.entry(link).or_default();
            *target = target.saturating_add(count);
        }
        for (link, count) in other.ambiguous_pair_links {
            let target = self.ambiguous_pair_links.entry(link).or_default();
            *target = target.saturating_add(count);
        }
        self.stats.threaded_reads = self
            .stats
            .threaded_reads
            .saturating_add(other.stats.threaded_reads);
        self.stats.unthreaded_reads = self
            .stats
            .unthreaded_reads
            .saturating_add(other.stats.unthreaded_reads);
        self.stats.threaded_pairs = self
            .stats
            .threaded_pairs
            .saturating_add(other.stats.threaded_pairs);
        self.stats.uniquely_bridged_pairs = self
            .stats
            .uniquely_bridged_pairs
            .saturating_add(other.stats.uniquely_bridged_pairs);
        self.stats.ambiguous_pairs = self
            .stats
            .ambiguous_pairs
            .saturating_add(other.stats.ambiguous_pairs);
        self.stats.bridged_internal_bases = self
            .stats
            .bridged_internal_bases
            .saturating_add(other.stats.bridged_internal_bases);
        self.stats.max_bridged_internal_bases = self
            .stats
            .max_bridged_internal_bases
            .max(other.stats.max_bridged_internal_bases);
        self.stats.rejected_fragment_geometry_pairs = self
            .stats
            .rejected_fragment_geometry_pairs
            .saturating_add(other.stats.rejected_fragment_geometry_pairs);
        self.stats.rejected_overlength_fragment_pairs = self
            .stats
            .rejected_overlength_fragment_pairs
            .saturating_add(other.stats.rejected_overlength_fragment_pairs);
        self.stats.max_estimated_fragment_span = self
            .stats
            .max_estimated_fragment_span
            .max(other.stats.max_estimated_fragment_span);
        self.stats.threaded_long_reads = self
            .stats
            .threaded_long_reads
            .saturating_add(other.stats.threaded_long_reads);
    }

    pub fn add_read(&mut self, path: Vec<OrientedUnitig>) {
        if path.is_empty() {
            self.stats.unthreaded_reads += 1;
            return;
        }
        self.stats.threaded_reads += 1;
        let class = self.class_mut(path);
        class.read_support = class.read_support.saturating_add(1);
    }

    pub fn add_long_read(&mut self, path: Vec<OrientedUnitig>) {
        if path.is_empty() {
            return;
        }
        self.stats.threaded_long_reads += 1;
        let class = self.class_mut(path);
        class.long_support = class.long_support.saturating_add(1);
    }

    pub fn add_pair(
        &mut self,
        left: ThreadedRead,
        right: ThreadedRead,
        graph: &UnitigGraph,
        k: usize,
        max_bridge_hops: usize,
        max_bridge_bases: usize,
        max_fragment_bases: usize,
    ) {
        if left.path.is_empty() && right.path.is_empty() {
            self.stats.unthreaded_reads += 2;
            return;
        }
        self.stats.threaded_pairs += 1;
        if left.path.is_empty() {
            self.add_read(right.path);
            return;
        }
        if right.path.is_empty() {
            self.add_read(left.path);
            return;
        }
        let anchors = (*left.path.last().unwrap(), right.path[0]);
        match combine_pair_paths(
            &left,
            &right,
            graph,
            k,
            max_bridge_hops,
            max_bridge_bases,
            max_fragment_bases,
        ) {
            PairCombination::Accepted {
                path,
                internal_bases,
                estimated_fragment_span,
            } => {
                self.stats.uniquely_bridged_pairs += 1;
                // Only a unique, offset-compatible fragment may phase a graph
                // transition. Ambiguous, impossible, and overlength pairs are
                // still retained as separate read evidence below, but their
                // endpoint anchors must not vote for a branch.
                *self.pair_links.entry(anchors).or_default() += 1;
                self.stats.bridged_internal_bases = self
                    .stats
                    .bridged_internal_bases
                    .saturating_add(internal_bases as u64);
                self.stats.max_bridged_internal_bases =
                    self.stats.max_bridged_internal_bases.max(internal_bases);
                self.stats.max_estimated_fragment_span = self
                    .stats
                    .max_estimated_fragment_span
                    .max(estimated_fragment_span);
                let class = self.class_mut(path);
                class.pair_support = class.pair_support.saturating_add(1);
            }
            PairCombination::RejectedGeometry => {
                self.stats.rejected_fragment_geometry_pairs += 1;
                self.stats.ambiguous_pairs += 1;
                self.add_read(left.path);
                self.add_read(right.path);
            }
            PairCombination::RejectedOverlength => {
                self.stats.rejected_overlength_fragment_pairs += 1;
                self.stats.ambiguous_pairs += 1;
                self.add_read(left.path);
                self.add_read(right.path);
            }
            PairCombination::Ambiguous => {
                self.stats.ambiguous_pairs += 1;
                if self.capture_ambiguous_pair_links {
                    *self.ambiguous_pair_links.entry(anchors).or_default() += 1;
                }
                self.add_read(left.path);
                self.add_read(right.path);
            }
        }
    }

    fn class_mut(&mut self, path: Vec<OrientedUnitig>) -> &mut EvidenceClass {
        let canonical = canonical_path(path);
        let index = if let Some(&index) = self.class_index.get(&canonical) {
            index
        } else {
            let index = self.classes.len();
            self.class_index.insert(canonical.clone(), index);
            self.classes.push(EvidenceClass {
                path: canonical,
                ..EvidenceClass::default()
            });
            index
        };
        &mut self.classes[index]
    }
}

fn canonical_path(path: Vec<OrientedUnitig>) -> Vec<OrientedUnitig> {
    let reverse = path
        .iter()
        .rev()
        .map(|unitig| unitig.reverse())
        .collect::<Vec<_>>();
    if reverse < path {
        reverse
    } else {
        path
    }
}

fn combine_pair_paths(
    left: &ThreadedRead,
    right: &ThreadedRead,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
) -> PairCombination {
    let max_overlap = left.path.len().min(right.path.len());
    for overlap in (1..=max_overlap).rev() {
        if left.path[left.path.len() - overlap..] == right.path[..overlap] {
            let mut combined = left.path.clone();
            combined.extend_from_slice(&right.path[overlap..]);
            let Some(estimated_fragment_span) = estimated_fragment_span_on_path(
                left,
                right,
                &combined,
                left.path.len() - 1,
                left.path.len() - overlap,
                graph,
                k,
            ) else {
                return PairCombination::RejectedGeometry;
            };
            if estimated_fragment_span > max_fragment_bases {
                return PairCombination::RejectedOverlength;
            }
            return PairCombination::Accepted {
                path: combined,
                internal_bases: 0,
                estimated_fragment_span,
            };
        }
    }
    let Some(&left_anchor) = left.path.last() else {
        return PairCombination::Ambiguous;
    };
    let Some(&right_anchor) = right.path.first() else {
        return PairCombination::Ambiguous;
    };
    let Some(bridge) = unique_bridge(
        left_anchor,
        right_anchor,
        graph,
        k,
        max_bridge_hops,
        max_bridge_bases,
    ) else {
        return PairCombination::Ambiguous;
    };
    let mut combined = left.path.clone();
    combined.extend_from_slice(&bridge[1..bridge.len().saturating_sub(1)]);
    let right_anchor_index = combined.len();
    combined.extend_from_slice(&right.path);
    let Some(estimated_fragment_span) = estimated_fragment_span_on_path(
        left,
        right,
        &combined,
        left.path.len() - 1,
        right_anchor_index,
        graph,
        k,
    ) else {
        return PairCombination::RejectedGeometry;
    };
    if estimated_fragment_span > max_fragment_bases {
        return PairCombination::RejectedOverlength;
    }
    let internal_bases = bridge[1..bridge.len().saturating_sub(1)]
        .iter()
        .map(|unitig| graph.store.unitigs[unitig.id].len.saturating_sub(k))
        .sum();
    PairCombination::Accepted {
        path: combined,
        internal_bases,
        estimated_fragment_span,
    }
}

enum PairCombination {
    Accepted {
        path: Vec<OrientedUnitig>,
        internal_bases: usize,
        estimated_fragment_span: usize,
    },
    RejectedGeometry,
    RejectedOverlength,
    Ambiguous,
}

fn estimated_fragment_span_on_path(
    left: &ThreadedRead,
    right: &ThreadedRead,
    path: &[OrientedUnitig],
    left_anchor_index: usize,
    right_anchor_index: usize,
    graph: &UnitigGraph,
    k: usize,
) -> Option<usize> {
    if left_anchor_index >= path.len() || right_anchor_index >= path.len() {
        return None;
    }
    let left_coordinate =
        path_coordinate(path, left_anchor_index, left.last_unitig_offset, graph, k)?;
    let right_coordinate = path_coordinate(
        path,
        right_anchor_index,
        right.first_unitig_offset,
        graph,
        k,
    )?;
    let span = right_coordinate as i128 - left_coordinate as i128
        + left.last_read_offset as i128
        + right.read_len as i128
        - right.first_read_offset as i128;
    usize::try_from(span).ok().filter(|&value| value > 0)
}

fn path_coordinate(
    path: &[OrientedUnitig],
    index: usize,
    unitig_offset: usize,
    graph: &UnitigGraph,
    k: usize,
) -> Option<usize> {
    let mut coordinate = 0_usize;
    for unitig in &path[..index] {
        coordinate = coordinate.checked_add(graph.store.unitigs[unitig.id].len.checked_sub(k)?)?;
    }
    coordinate.checked_add(unitig_offset)
}

fn unique_bridge(
    start: OrientedUnitig,
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
) -> Option<Vec<OrientedUnitig>> {
    if start == target {
        return Some(vec![start]);
    }
    let mut solutions = Vec::new();
    let mut path = vec![start];
    let mut seen = HashSet::from([start]);
    enumerate_bridges(
        target,
        graph,
        k,
        max_hops,
        max_bases,
        0,
        &mut path,
        &mut seen,
        &mut solutions,
    );
    (solutions.len() == 1).then(|| solutions.pop().unwrap())
}

fn enumerate_bridges(
    target: OrientedUnitig,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
    internal_bases: usize,
    path: &mut Vec<OrientedUnitig>,
    seen: &mut HashSet<OrientedUnitig>,
    solutions: &mut Vec<Vec<OrientedUnitig>>,
) {
    if solutions.len() > 1 || path.len().saturating_sub(1) >= max_hops {
        return;
    }
    let current = *path.last().unwrap();
    for &next in graph.successors(current) {
        if next == target {
            let mut solution = path.clone();
            solution.push(next);
            solutions.push(solution);
            if solutions.len() > 1 {
                return;
            }
            continue;
        }
        if !seen.insert(next) {
            continue;
        }
        let next_internal_bases =
            internal_bases.saturating_add(graph.store.unitigs[next.id].len.saturating_sub(k));
        if next_internal_bases > max_bases {
            seen.remove(&next);
            continue;
        }
        path.push(next);
        enumerate_bridges(
            target,
            graph,
            k,
            max_hops,
            max_bases,
            next_internal_bases,
            path,
            seen,
            solutions,
        );
        path.pop();
        seen.remove(&next);
    }
}

#[cfg(test)]
mod tests {
    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions, UnitigGraph};
    use mintx_kmer::reverse_complement_sequence;

    use super::*;

    fn linear_graph() -> UnitigGraph {
        let sequence = b"AACCGTTAGGCA";
        let counts = sequence
            .windows(5)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 5),
            5,
            GraphOptions::default(),
        )
        .unwrap();
        UnitigGraph::build(&graph).unwrap()
    }

    #[test]
    fn threads_unique_unitig_kmers() {
        let graph = linear_graph();
        let index = PlacementIndex::build(&graph, 5);
        let path = index.thread(b"AACCGTTA", &graph);
        assert_eq!(path.len(), 1);
    }

    #[test]
    fn threaded_offsets_are_reverse_complement_symmetric() {
        let graph = linear_graph();
        let index = PlacementIndex::build(&graph, 5);
        let sequence = b"AACCGTTA";
        let forward = index.thread_with_offsets(sequence, &graph);
        let reverse_sequence = reverse_complement_sequence(sequence);
        let reverse = index.thread_with_offsets(&reverse_sequence, &graph);
        let reverse_path = reverse
            .path
            .iter()
            .rev()
            .map(|unitig| unitig.reverse())
            .collect::<Vec<_>>();
        assert_eq!(forward.path, reverse_path);
        let last_len = graph.store.unitigs[reverse.path.last().unwrap().id].len;
        assert_eq!(
            forward.first_unitig_offset,
            last_len - 5 - reverse.last_unitig_offset
        );
        assert_eq!(
            forward.first_read_offset,
            sequence.len() - 5 - reverse.last_read_offset
        );
    }

    #[test]
    fn estimated_fragment_span_uses_read_and_unitig_offsets() {
        let graph = linear_graph();
        let unitig = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let left = ThreadedRead {
            path: vec![unitig],
            last_unitig_offset: 0,
            last_read_offset: 0,
            read_len: 5,
            ..ThreadedRead::default()
        };
        let right = ThreadedRead {
            path: vec![unitig],
            first_unitig_offset: 5,
            first_read_offset: 0,
            read_len: 5,
            ..ThreadedRead::default()
        };
        assert_eq!(
            estimated_fragment_span_on_path(&left, &right, &[unitig], 0, 0, &graph, 5),
            Some(10)
        );
    }

    #[test]
    fn overlapping_pair_span_uses_offsets_and_obeys_geometry() {
        let graph = linear_graph();
        let unitig = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let left = ThreadedRead {
            path: vec![unitig],
            last_unitig_offset: 5,
            last_read_offset: 5,
            read_len: 10,
            ..ThreadedRead::default()
        };
        let right = ThreadedRead {
            path: vec![unitig],
            first_unitig_offset: 2,
            first_read_offset: 0,
            read_len: 10,
            ..ThreadedRead::default()
        };
        assert_eq!(
            estimated_fragment_span_on_path(&left, &right, &[unitig], 0, 0, &graph, 5),
            Some(12)
        );
        assert!(matches!(
            combine_pair_paths(&left, &right, &graph, 5, 4, 1000, 11),
            PairCombination::RejectedOverlength
        ));
    }

    #[test]
    fn repeated_kmer_positions_are_ambiguous() {
        let mut entries = vec![
            (17, encode_placement(2, 3, true)),
            (17, encode_placement(2, 9, true)),
            (23, encode_placement(4, 1, false)),
        ];
        collapse_narrow_placements(&mut entries);
        let (narrow_slots, narrow_mask) = build_narrow_slots(&entries);
        let index = PlacementIndex {
            k: 5,
            placements: PlacementTable::Narrow(entries),
            narrow_slots,
            narrow_mask,
        };
        assert_eq!(index.lookup(17), None);
        assert_eq!(decode_placement(index.lookup(23).unwrap()).unitig, 4);
    }

    #[test]
    fn canonical_classes_merge_reverse_paths() {
        let mut evidence = EvidenceHypergraph::default();
        let path = vec![OrientedUnitig {
            id: 1,
            forward: true,
        }];
        evidence.add_read(path.clone());
        evidence.add_read(vec![path[0].reverse()]);
        assert_eq!(evidence.classes.len(), 1);
        assert_eq!(evidence.classes[0].read_support, 2);
    }

    #[test]
    fn shard_merge_preserves_support_links_and_maxima() {
        let a = OrientedUnitig {
            id: 1,
            forward: true,
        };
        let b = OrientedUnitig {
            id: 2,
            forward: true,
        };
        let mut left = EvidenceHypergraph::default();
        left.add_read(vec![a, b]);
        left.pair_links.insert((a, b), 2);
        left.ambiguous_pair_links.insert((a, b), 4);
        left.stats.max_estimated_fragment_span = 100;
        let mut right = EvidenceHypergraph::default();
        right.add_read(vec![a, b]);
        right.pair_links.insert((a, b), 3);
        right.ambiguous_pair_links.insert((a, b), 5);
        right.stats.max_estimated_fragment_span = 90;
        left.merge(right);
        assert_eq!(left.classes.len(), 1);
        assert_eq!(left.classes[0].read_support, 2);
        assert_eq!(left.pair_links[&(a, b)], 5);
        assert_eq!(left.ambiguous_pair_links[&(a, b)], 9);
        assert_eq!(left.stats.threaded_reads, 2);
        assert_eq!(left.stats.max_estimated_fragment_span, 100);
    }

    #[test]
    fn unique_pair_bridge_obeys_internal_base_limit() {
        let mut counts = Vec::new();
        for sequence in [
            b"AAACCCGGGTTT".as_slice(),
            b"AAACCAGGGTTT".as_slice(),
            b"AAACCCGAGTTT".as_slice(),
        ] {
            counts.extend(sequence.windows(3).map(|window| (window, 5)));
        }
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 3),
            3,
            GraphOptions::default(),
        )
        .unwrap();
        let graph = UnitigGraph::build(&graph).unwrap();
        let oriented = (0..graph.store.len())
            .flat_map(|id| {
                [
                    OrientedUnitig { id, forward: true },
                    OrientedUnitig { id, forward: false },
                ]
            })
            .collect::<Vec<_>>();
        let (start, target, bridge) = oriented
            .iter()
            .flat_map(|&start| oriented.iter().map(move |&target| (start, target)))
            .find_map(|(start, target)| {
                let bridge = unique_bridge(start, target, &graph, 3, 8, usize::MAX)?;
                (bridge.len() >= 3).then_some((start, target, bridge))
            })
            .expect("test graph must contain a unique bridge with an internal unitig");
        assert!(bridge.len() >= 3);
        assert!(unique_bridge(start, target, &graph, 3, 8, 0).is_none());

        let left = ThreadedRead {
            path: vec![start],
            read_len: 3,
            ..ThreadedRead::default()
        };
        let right = ThreadedRead {
            path: vec![target],
            read_len: 3,
            ..ThreadedRead::default()
        };
        let mut rejected = EvidenceHypergraph::default();
        rejected.add_pair(left.clone(), right.clone(), &graph, 3, 8, usize::MAX, 1);
        assert!(rejected.pair_links.is_empty());

        let mut accepted = EvidenceHypergraph::default();
        accepted.add_pair(left, right, &graph, 3, 8, usize::MAX, 10_000);
        assert_eq!(accepted.pair_links.get(&(start, target)), Some(&1));
    }
}
