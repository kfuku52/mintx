use std::collections::{HashMap, HashSet};
use std::time::Instant;

use mintx_cdbg::{OrientedUnitig, UnitigGraph};
use mintx_kmer::for_each_canonical_kmer;

#[cfg(test)]
mod canonical_path_tests;
mod fragment_spans;
mod thread_gaps;
pub use fragment_spans::{FragmentSpanAudit, CALIBRATION_WINDOWS};
pub use thread_gaps::{ThreadGapOptions, ThreadGapResult, ThreadGapStats};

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

pub const BCEC_ENDPOINT_BIN_WIDTHS: [usize; 3] = [8, 16, 32];

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub struct BcecAuditConfig {
    pub insert_bin_width: usize,
}

impl Default for BcecAuditConfig {
    fn default() -> Self {
        Self {
            insert_bin_width: 16,
        }
    }
}

#[derive(Debug, Clone, Copy, Default, Eq, PartialEq)]
pub struct BcecClassStats {
    pub classes: usize,
    pub fragments: u64,
    pub singleton_classes: usize,
    pub multiplicity_p50: u64,
    pub multiplicity_p90: u64,
    pub multiplicity_p99: u64,
    pub max_multiplicity: u64,
    /// Deterministic lower-bound codec estimate. Hash-table allocation and
    /// allocator overhead are deliberately excluded.
    pub wire_bytes_estimate: u64,
}

#[derive(Debug, Clone, Copy, Default, Eq, PartialEq)]
pub struct BcecBinStats {
    pub endpoint_bin_width: usize,
    pub classes: BcecClassStats,
    pub merged_exact_classes: usize,
    pub collision_classes: usize,
    pub max_exact_classes_per_class: usize,
}

#[derive(Debug, Clone, Default, Eq, PartialEq)]
pub struct BcecAuditSummary {
    pub insert_bin_width: usize,
    pub input_pairs: u64,
    pub input_sequence_bases: u64,
    pub accepted_pairs: u64,
    pub required_reservoir_pairs: u64,
    pub required_reservoir_sequence_bases: u64,
    pub both_unthreaded_pairs: u64,
    pub one_threaded_pairs: u64,
    pub ambiguous_bridge_pairs: u64,
    pub rejected_geometry_pairs: u64,
    pub rejected_overlength_pairs: u64,
    pub branchless_pairs: u64,
    pub exact_fragments: BcecClassStats,
    pub full_paths: BcecClassStats,
    pub branch_signatures: BcecClassStats,
    pub binned: Vec<BcecBinStats>,
}

#[derive(Debug, Clone, Eq, PartialEq, Hash, Ord, PartialOrd)]
struct ExactFragmentKey {
    path: Box<[OrientedUnitig]>,
    anchors: (OrientedUnitig, OrientedUnitig),
    start: i64,
    end_exclusive: i64,
    span: u64,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Hash, Ord, PartialOrd)]
struct BranchArc {
    from: OrientedUnitig,
    to: OrientedUnitig,
}

#[derive(Debug, Clone, Eq, PartialEq, Hash, Ord, PartialOrd)]
struct BinnedBcecKey {
    entry: OrientedUnitig,
    exit: OrientedUnitig,
    anchors: (OrientedUnitig, OrientedUnitig),
    branch_arcs: Box<[BranchArc]>,
    start_bin: i64,
    end_bin: i64,
    insert_bin: u64,
}

#[derive(Debug, Default)]
struct BcecProjectionValue {
    fragments: u64,
    exact_classes: usize,
}

#[derive(Debug)]
pub struct BcecAudit {
    config: BcecAuditConfig,
    exact_fragments: HashMap<ExactFragmentKey, u64>,
    input_pairs: u64,
    input_sequence_bases: u64,
    accepted_pairs: u64,
    required_reservoir_pairs: u64,
    required_reservoir_sequence_bases: u64,
    both_unthreaded_pairs: u64,
    one_threaded_pairs: u64,
    ambiguous_bridge_pairs: u64,
    rejected_geometry_pairs: u64,
    rejected_overlength_pairs: u64,
    observation_ns: u128,
}

impl BcecAudit {
    pub fn new(config: BcecAuditConfig) -> Self {
        assert!(
            config.insert_bin_width > 0,
            "BCEC insert bin width must be positive"
        );
        Self {
            config,
            exact_fragments: HashMap::new(),
            input_pairs: 0,
            input_sequence_bases: 0,
            accepted_pairs: 0,
            required_reservoir_pairs: 0,
            required_reservoir_sequence_bases: 0,
            both_unthreaded_pairs: 0,
            one_threaded_pairs: 0,
            ambiguous_bridge_pairs: 0,
            rejected_geometry_pairs: 0,
            rejected_overlength_pairs: 0,
            observation_ns: 0,
        }
    }

    pub fn config(&self) -> BcecAuditConfig {
        self.config
    }

    fn observe(&mut self, decision: &PairDecision, graph: &UnitigGraph, _k: usize) {
        let started = Instant::now();
        self.input_pairs = self.input_pairs.saturating_add(1);
        let sequence_bases = decision
            .left()
            .read_len
            .saturating_add(decision.right().read_len) as u64;
        self.input_sequence_bases = self.input_sequence_bases.saturating_add(sequence_bases);
        match decision {
            PairDecision::Accepted {
                left,
                right,
                path,
                estimated_fragment_span,
                ..
            } => {
                self.accepted_pairs = self.accepted_pairs.saturating_add(1);
                let key = canonical_exact_fragment_key(
                    left,
                    right,
                    path,
                    *estimated_fragment_span,
                    graph,
                );
                let count = self.exact_fragments.entry(key).or_default();
                *count = count.saturating_add(1);
            }
            PairDecision::BothUnthreaded { .. } => {
                self.both_unthreaded_pairs = self.both_unthreaded_pairs.saturating_add(1);
                self.observe_reservoir(sequence_bases);
            }
            PairDecision::LeftOnly { .. } | PairDecision::RightOnly { .. } => {
                self.one_threaded_pairs = self.one_threaded_pairs.saturating_add(1);
                self.observe_reservoir(sequence_bases);
            }
            PairDecision::Ambiguous { .. } => {
                self.ambiguous_bridge_pairs = self.ambiguous_bridge_pairs.saturating_add(1);
                self.observe_reservoir(sequence_bases);
            }
            PairDecision::RejectedGeometry { .. } => {
                self.rejected_geometry_pairs = self.rejected_geometry_pairs.saturating_add(1);
                self.observe_reservoir(sequence_bases);
            }
            PairDecision::RejectedOverlength { .. } => {
                self.rejected_overlength_pairs = self.rejected_overlength_pairs.saturating_add(1);
                self.observe_reservoir(sequence_bases);
            }
        }
        self.observation_ns = self
            .observation_ns
            .saturating_add(started.elapsed().as_nanos());
    }

    fn observe_reservoir(&mut self, sequence_bases: u64) {
        self.required_reservoir_pairs = self.required_reservoir_pairs.saturating_add(1);
        self.required_reservoir_sequence_bases = self
            .required_reservoir_sequence_bases
            .saturating_add(sequence_bases);
    }

    fn merge(&mut self, other: Self) {
        assert_eq!(
            self.config, other.config,
            "cannot merge BCEC audits with different bin settings"
        );
        for (key, count) in other.exact_fragments {
            let target = self.exact_fragments.entry(key).or_default();
            *target = target.saturating_add(count);
        }
        self.input_pairs = self.input_pairs.saturating_add(other.input_pairs);
        self.input_sequence_bases = self
            .input_sequence_bases
            .saturating_add(other.input_sequence_bases);
        self.accepted_pairs = self.accepted_pairs.saturating_add(other.accepted_pairs);
        self.required_reservoir_pairs = self
            .required_reservoir_pairs
            .saturating_add(other.required_reservoir_pairs);
        self.required_reservoir_sequence_bases = self
            .required_reservoir_sequence_bases
            .saturating_add(other.required_reservoir_sequence_bases);
        self.both_unthreaded_pairs = self
            .both_unthreaded_pairs
            .saturating_add(other.both_unthreaded_pairs);
        self.one_threaded_pairs = self
            .one_threaded_pairs
            .saturating_add(other.one_threaded_pairs);
        self.ambiguous_bridge_pairs = self
            .ambiguous_bridge_pairs
            .saturating_add(other.ambiguous_bridge_pairs);
        self.rejected_geometry_pairs = self
            .rejected_geometry_pairs
            .saturating_add(other.rejected_geometry_pairs);
        self.rejected_overlength_pairs = self
            .rejected_overlength_pairs
            .saturating_add(other.rejected_overlength_pairs);
        self.observation_ns = self.observation_ns.saturating_add(other.observation_ns);
    }

    pub fn observation_ns(&self) -> u128 {
        self.observation_ns
    }

    pub fn summary(&self, graph: &UnitigGraph) -> BcecAuditSummary {
        let exact_fragments = class_stats(
            self.exact_fragments.values().copied(),
            self.exact_fragments
                .iter()
                .map(|(key, count)| exact_fragment_wire_bytes(key, *count)),
        );

        let mut full_paths = HashMap::<Box<[OrientedUnitig]>, u64>::new();
        let mut branch_signatures = HashMap::<Box<[BranchArc]>, u64>::new();
        let mut branchless_pairs = 0_u64;
        for (key, count) in &self.exact_fragments {
            let full_count = full_paths.entry(key.path.clone()).or_default();
            *full_count = full_count.saturating_add(*count);
            let signature = branch_signature(&key.path, graph).into_boxed_slice();
            if signature.is_empty() {
                branchless_pairs = branchless_pairs.saturating_add(*count);
            }
            let branch_count = branch_signatures.entry(signature).or_default();
            *branch_count = branch_count.saturating_add(*count);
        }
        let full_paths = class_stats(
            full_paths.values().copied(),
            full_paths
                .iter()
                .map(|(key, count)| path_wire_bytes(key, *count)),
        );
        let branch_signatures = class_stats(
            branch_signatures.values().copied(),
            branch_signatures
                .iter()
                .map(|(key, count)| branch_wire_bytes(key, *count)),
        );

        let binned = BCEC_ENDPOINT_BIN_WIDTHS
            .into_iter()
            .map(|endpoint_bin_width| {
                let mut projection = HashMap::<BinnedBcecKey, BcecProjectionValue>::new();
                for (exact, count) in &self.exact_fragments {
                    let key = binned_bcec_key(
                        exact,
                        graph,
                        endpoint_bin_width,
                        self.config.insert_bin_width,
                    );
                    let value = projection.entry(key).or_default();
                    value.fragments = value.fragments.saturating_add(*count);
                    value.exact_classes = value.exact_classes.saturating_add(1);
                }
                let classes = class_stats(
                    projection.values().map(|value| value.fragments),
                    projection
                        .iter()
                        .map(|(key, value)| bcec_wire_bytes(key, value.fragments)),
                );
                let collision_classes = projection
                    .values()
                    .filter(|value| value.exact_classes > 1)
                    .count();
                let max_exact_classes_per_class = projection
                    .values()
                    .map(|value| value.exact_classes)
                    .max()
                    .unwrap_or(0);
                BcecBinStats {
                    endpoint_bin_width,
                    classes,
                    merged_exact_classes: self
                        .exact_fragments
                        .len()
                        .saturating_sub(projection.len()),
                    collision_classes,
                    max_exact_classes_per_class,
                }
            })
            .collect();

        BcecAuditSummary {
            insert_bin_width: self.config.insert_bin_width,
            input_pairs: self.input_pairs,
            input_sequence_bases: self.input_sequence_bases,
            accepted_pairs: self.accepted_pairs,
            required_reservoir_pairs: self.required_reservoir_pairs,
            required_reservoir_sequence_bases: self.required_reservoir_sequence_bases,
            both_unthreaded_pairs: self.both_unthreaded_pairs,
            one_threaded_pairs: self.one_threaded_pairs,
            ambiguous_bridge_pairs: self.ambiguous_bridge_pairs,
            rejected_geometry_pairs: self.rejected_geometry_pairs,
            rejected_overlength_pairs: self.rejected_overlength_pairs,
            branchless_pairs,
            exact_fragments,
            full_paths,
            branch_signatures,
            binned,
        }
    }

    pub fn into_summary(self, graph: &UnitigGraph) -> BcecAuditSummary {
        self.summary(graph)
    }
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
}

impl PlacementIndex {
    pub fn build(graph: &UnitigGraph, k: usize) -> Self {
        assert!(
            graph.store.len() <= UNITIG_MASK as usize,
            "placement index supports at most 2^31-1 unitigs"
        );
        // Packed graph unitigs contain only valid bases. Reserve every emitted
        // window once, avoiding geometric growth before duplicate collapse.
        let occurrence_capacity = if !(1..=mintx_kmer::MAX_K).contains(&k) {
            0
        } else {
            graph
                .store
                .unitigs
                .iter()
                .filter(|unitig| unitig.len >= k)
                .try_fold(0_usize, |total, unitig| {
                    total.checked_add(unitig.len - k + 1)
                })
                .expect("placement occurrence count is too large")
        };
        let (placements, narrow_slots) = if k <= 32 {
            let mut entries = Vec::with_capacity(occurrence_capacity);
            for unitig in 0..graph.store.len() {
                let sequence = graph.store.sequence(unitig, true);
                for_each_canonical_kmer(&sequence, k, |offset, canonical| {
                    entries.push((
                        canonical.bits as u64,
                        encode_placement(unitig, offset, canonical.forward),
                    ));
                });
            }
            let slots = build_narrow_slots(&mut entries);
            (PlacementTable::Narrow(entries), slots)
        } else {
            let mut entries = Vec::with_capacity(occurrence_capacity);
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
            (PlacementTable::Wide(entries), Vec::new())
        };
        Self {
            k,
            placements,
            narrow_slots,
        }
    }

    pub fn thread(&self, seq: &[u8], graph: &UnitigGraph) -> Vec<OrientedUnitig> {
        self.thread_with_offsets(seq, graph).path
    }

    pub fn thread_with_offsets(&self, seq: &[u8], graph: &UnitigGraph) -> ThreadedRead {
        let mut hits = Vec::<PlacementHit>::new();
        let mut hint = usize::MAX;
        for_each_canonical_kmer(seq, self.k, |read_offset, canonical| {
            let Some(metadata) = self.lookup(canonical, &mut hint) else {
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

    /// Return whether a canonical k-mer occurs anywhere in the compacted
    /// graph, including keys whose placement is ambiguous. This read-only
    /// membership check is useful for rejecting local patches that merely
    /// copy sequence already represented elsewhere.
    pub fn contains_canonical_kmer(&self, bits: u128) -> bool {
        self.placement_entry(bits, usize::MAX).is_some()
    }

    fn lookup(&self, key: mintx_kmer::Canonical, hint: &mut usize) -> Option<u64> {
        let (index, metadata) = self.placement_entry(key.bits, *hint)?;
        if metadata == AMBIGUOUS_PLACEMENT {
            return None;
        }
        // Consecutive windows on a unitig usually follow the original insertion
        // order (or its reverse). The hint never bypasses full-key comparison.
        *hint = if key.forward == (metadata & ORIENTATION_BIT != 0) {
            index + 1
        } else {
            index.wrapping_sub(1)
        };
        Some(metadata)
    }

    #[inline]
    fn placement_entry(&self, bits: u128, hint: usize) -> Option<(usize, u64)> {
        match &self.placements {
            PlacementTable::Narrow(entries) => {
                let bits = u64::try_from(bits).ok()?;
                if let Some(&(key, metadata)) = entries.get(hint) {
                    if key == bits {
                        return Some((hint, metadata));
                    }
                }
                let index = probe_narrow(entries, &self.narrow_slots, bits).ok()?;
                Some((index, entries[index].1))
            }
            PlacementTable::Wide(entries) => entries
                .binary_search_by_key(&bits, |entry| entry.0)
                .ok()
                .map(|index| (index, entries[index].1)),
        }
    }
}

/// Return the entry index or the vacant slot and its tag. One-based
/// indices fit in the slot mask because the table is never full.
#[inline]
fn probe_narrow(entries: &[(u64, u64)], slots: &[u32], bits: u64) -> Result<usize, (usize, u32)> {
    let mask = slots.len() - 1;
    let hash = hash_narrow_bits(bits);
    let tag_mask = !(mask as u32);
    let tag = hash as u32 & tag_mask;
    let mut slot = hash & mask;
    loop {
        let encoded = slots[slot];
        if encoded == 0 {
            return Err((slot, tag));
        }
        if encoded & tag_mask == tag {
            let index = (encoded as usize & mask) - 1;
            if entries[index].0 == bits {
                return Ok(index);
            }
        }
        slot = (slot + 1) & mask;
    }
}

fn narrow_slot_count(keys: usize) -> usize {
    let mut capacity = 8_usize;
    while capacity.saturating_mul(7) / 10 < keys {
        capacity = capacity
            .checked_mul(2)
            .expect("placement lookup table is too large");
    }
    capacity
}

fn build_narrow_slots(entries: &mut Vec<(u64, u64)>) -> Vec<u32> {
    // Compact in first occurrence order while building the table. A key
    // seen twice remains present for membership but can never place a read.
    let capacity = narrow_slot_count(entries.len().min(u32::MAX as usize));
    let mut slots = vec![0_u32; capacity];
    let mut write = 0;
    for read in 0..entries.len() {
        let entry = entries[read];
        match probe_narrow(&entries[..write], &slots, entry.0) {
            Ok(index) => entries[index].1 = AMBIGUOUS_PLACEMENT,
            Err((slot, tag)) => {
                assert!(
                    write < u32::MAX as usize - 1,
                    "placement index supports fewer than 2^32 distinct k-mers"
                );
                entries[write] = entry;
                write += 1;
                slots[slot] = tag | write as u32;
            }
        }
    }
    entries.truncate(write);
    entries.shrink_to_fit();
    if narrow_slot_count(write) < capacity {
        // At most one rebuild, since each remaining entry is distinct.
        drop(slots);
        return build_narrow_slots(entries);
    }
    slots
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
    pub bcec_audit: Option<BcecAudit>,
    fragment_span_audit: Option<FragmentSpanAudit>,
    class_index: HashMap<Vec<OrientedUnitig>, usize>,
}

impl EvidenceHypergraph {
    pub fn enable_bcec_audit(&mut self, config: BcecAuditConfig) {
        self.bcec_audit = Some(BcecAudit::new(config));
    }

    pub fn bcec_audit_config(&self) -> Option<BcecAuditConfig> {
        self.bcec_audit.as_ref().map(BcecAudit::config)
    }

    pub fn take_bcec_audit(&mut self) -> Option<BcecAudit> {
        self.bcec_audit.take()
    }

    pub fn enable_fragment_span_audit(&mut self) {
        self.fragment_span_audit = Some(FragmentSpanAudit::default());
    }

    pub fn fragment_span_audit_mut(&mut self) -> Option<&mut FragmentSpanAudit> {
        self.fragment_span_audit.as_mut()
    }

    pub fn take_fragment_span_audit(&mut self) -> Option<FragmentSpanAudit> {
        self.fragment_span_audit.take()
    }

    pub fn merge(&mut self, mut other: Self) {
        if let Some(source) = other.fragment_span_audit.take() {
            self.fragment_span_audit
                .get_or_insert_with(FragmentSpanAudit::default)
                .merge(source);
        }
        assert_eq!(
            self.bcec_audit.is_some(),
            other.bcec_audit.is_some(),
            "cannot merge audited and unaudited evidence hypergraphs"
        );
        if let (Some(target), Some(source)) = (&self.bcec_audit, &other.bcec_audit) {
            assert_eq!(
                target.config(),
                source.config(),
                "cannot merge BCEC audits with different bin settings"
            );
        }
        let other_audit = other.bcec_audit.take();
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
        match (&mut self.bcec_audit, other_audit) {
            (Some(target), Some(source)) => target.merge(source),
            (None, Some(source)) => self.bcec_audit = Some(source),
            _ => {}
        }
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
        let decision = decide_pair(
            left,
            right,
            graph,
            k,
            max_bridge_hops,
            max_bridge_bases,
            max_fragment_bases,
        );
        if let Some(audit) = &mut self.bcec_audit {
            audit.observe(&decision, graph, k);
        }
        if let Some(audit) = &mut self.fragment_span_audit {
            if let PairDecision::Accepted {
                estimated_fragment_span,
                ..
            }
            | PairDecision::RejectedOverlength {
                estimated_fragment_span,
                ..
            } = &decision
            {
                audit.observe_bridge(*estimated_fragment_span);
            }
        }
        self.apply_pair(decision);
    }

    fn apply_pair(&mut self, decision: PairDecision) {
        match decision {
            PairDecision::BothUnthreaded { .. } => {
                self.stats.unthreaded_reads += 2;
            }
            PairDecision::LeftOnly { left, .. } => {
                self.stats.threaded_pairs += 1;
                self.add_read(left.path);
            }
            PairDecision::RightOnly { right, .. } => {
                self.stats.threaded_pairs += 1;
                self.add_read(right.path);
            }
            PairDecision::Accepted {
                path,
                anchors,
                internal_bases,
                estimated_fragment_span,
                ..
            } => {
                self.stats.threaded_pairs += 1;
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
            PairDecision::RejectedGeometry { left, right, .. } => {
                self.stats.threaded_pairs += 1;
                self.stats.rejected_fragment_geometry_pairs += 1;
                self.stats.ambiguous_pairs += 1;
                self.add_read(left.path);
                self.add_read(right.path);
            }
            PairDecision::RejectedOverlength { left, right, .. } => {
                self.stats.threaded_pairs += 1;
                self.stats.rejected_overlength_fragment_pairs += 1;
                self.stats.ambiguous_pairs += 1;
                self.add_read(left.path);
                self.add_read(right.path);
            }
            PairDecision::Ambiguous {
                left,
                right,
                anchors,
            } => {
                self.stats.threaded_pairs += 1;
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
        let mut canonical = canonical_path(path);
        let index = if let Some(&index) = self.class_index.get(&canonical) {
            index
        } else {
            let index = self.classes.len();
            // Paths are often grown from a short read. Compact only new classes
            // so reversing in place does not retain their spare capacity.
            canonical.shrink_to_fit();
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

fn canonical_path(mut path: Vec<OrientedUnitig>) -> Vec<OrientedUnitig> {
    if path
        .iter()
        .rev()
        .map(|unitig| unitig.reverse())
        .cmp(path.iter().copied())
        .is_lt()
    {
        path.reverse();
        for unitig in &mut path {
            *unitig = unitig.reverse();
        }
    }
    path
}

#[derive(Debug)]
enum PairDecision {
    BothUnthreaded {
        left: ThreadedRead,
        right: ThreadedRead,
    },
    LeftOnly {
        left: ThreadedRead,
        right: ThreadedRead,
    },
    RightOnly {
        left: ThreadedRead,
        right: ThreadedRead,
    },
    Accepted {
        left: ThreadedRead,
        right: ThreadedRead,
        path: Vec<OrientedUnitig>,
        anchors: (OrientedUnitig, OrientedUnitig),
        internal_bases: usize,
        estimated_fragment_span: usize,
    },
    Ambiguous {
        left: ThreadedRead,
        right: ThreadedRead,
        anchors: (OrientedUnitig, OrientedUnitig),
    },
    RejectedGeometry {
        left: ThreadedRead,
        right: ThreadedRead,
    },
    RejectedOverlength {
        left: ThreadedRead,
        right: ThreadedRead,
        estimated_fragment_span: usize,
    },
}

impl PairDecision {
    fn left(&self) -> &ThreadedRead {
        match self {
            Self::BothUnthreaded { left, .. }
            | Self::LeftOnly { left, .. }
            | Self::RightOnly { left, .. }
            | Self::Accepted { left, .. }
            | Self::Ambiguous { left, .. }
            | Self::RejectedGeometry { left, .. }
            | Self::RejectedOverlength { left, .. } => left,
        }
    }

    fn right(&self) -> &ThreadedRead {
        match self {
            Self::BothUnthreaded { right, .. }
            | Self::LeftOnly { right, .. }
            | Self::RightOnly { right, .. }
            | Self::Accepted { right, .. }
            | Self::Ambiguous { right, .. }
            | Self::RejectedGeometry { right, .. }
            | Self::RejectedOverlength { right, .. } => right,
        }
    }
}

fn decide_pair(
    left: ThreadedRead,
    right: ThreadedRead,
    graph: &UnitigGraph,
    k: usize,
    max_bridge_hops: usize,
    max_bridge_bases: usize,
    max_fragment_bases: usize,
) -> PairDecision {
    if left.path.is_empty() && right.path.is_empty() {
        return PairDecision::BothUnthreaded { left, right };
    }
    if right.path.is_empty() {
        return PairDecision::LeftOnly { left, right };
    }
    if left.path.is_empty() {
        return PairDecision::RightOnly { left, right };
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
        } => PairDecision::Accepted {
            left,
            right,
            path,
            anchors,
            internal_bases,
            estimated_fragment_span,
        },
        PairCombination::RejectedGeometry => PairDecision::RejectedGeometry { left, right },
        PairCombination::RejectedOverlength(estimated_fragment_span) => {
            PairDecision::RejectedOverlength {
                left,
                right,
                estimated_fragment_span,
            }
        }
        PairCombination::Ambiguous => PairDecision::Ambiguous {
            left,
            right,
            anchors,
        },
    }
}

fn canonical_exact_fragment_key(
    left: &ThreadedRead,
    right: &ThreadedRead,
    path: &[OrientedUnitig],
    estimated_fragment_span: usize,
    graph: &UnitigGraph,
) -> ExactFragmentKey {
    let anchors = (*left.path.last().unwrap(), right.path[0]);
    let start = signed_difference(left.first_unitig_offset, left.first_read_offset);
    let end_exclusive = signed_sum_difference(
        right.last_unitig_offset,
        right.read_len,
        right.last_read_offset,
    );
    let forward = ExactFragmentKey {
        path: path.to_vec().into_boxed_slice(),
        anchors,
        start,
        end_exclusive,
        span: estimated_fragment_span as u64,
    };

    let first = *path.first().expect("accepted pair path is nonempty");
    let last = *path.last().expect("accepted pair path is nonempty");
    let first_len = usize_to_i64(graph.store.unitigs[first.id].len);
    let last_len = usize_to_i64(graph.store.unitigs[last.id].len);
    let reverse = ExactFragmentKey {
        path: path
            .iter()
            .rev()
            .map(|unitig| unitig.reverse())
            .collect::<Vec<_>>()
            .into_boxed_slice(),
        anchors: (anchors.1.reverse(), anchors.0.reverse()),
        start: last_len.saturating_sub(end_exclusive),
        end_exclusive: first_len.saturating_sub(start),
        span: estimated_fragment_span as u64,
    };
    if reverse < forward {
        reverse
    } else {
        forward
    }
}

fn signed_difference(left: usize, right: usize) -> i64 {
    (left as i128 - right as i128).clamp(i64::MIN as i128, i64::MAX as i128) as i64
}

fn signed_sum_difference(left: usize, add: usize, subtract: usize) -> i64 {
    (left as i128 + add as i128 - subtract as i128).clamp(i64::MIN as i128, i64::MAX as i128) as i64
}

fn usize_to_i64(value: usize) -> i64 {
    i64::try_from(value).unwrap_or(i64::MAX)
}

fn branch_signature(path: &[OrientedUnitig], graph: &UnitigGraph) -> Vec<BranchArc> {
    path.windows(2)
        .filter_map(|edge| {
            let from = edge[0];
            let to = edge[1];
            (graph.successors(from).len() > 1 || graph.predecessors(to).len() > 1)
                .then_some(BranchArc { from, to })
        })
        .collect()
}

fn binned_bcec_key(
    exact: &ExactFragmentKey,
    graph: &UnitigGraph,
    endpoint_bin_width: usize,
    insert_bin_width: usize,
) -> BinnedBcecKey {
    let entry = *exact.path.first().expect("accepted pair path is nonempty");
    let exit = *exact.path.last().expect("accepted pair path is nonempty");
    BinnedBcecKey {
        entry,
        exit,
        anchors: exact.anchors,
        branch_arcs: branch_signature(&exact.path, graph).into_boxed_slice(),
        start_bin: exact.start.div_euclid(endpoint_bin_width as i64),
        end_bin: exact.end_exclusive.div_euclid(endpoint_bin_width as i64),
        insert_bin: exact.span / insert_bin_width as u64,
    }
}

fn class_stats(
    multiplicities: impl IntoIterator<Item = u64>,
    wire_bytes: impl IntoIterator<Item = u64>,
) -> BcecClassStats {
    let mut multiplicities = multiplicities.into_iter().collect::<Vec<_>>();
    multiplicities.sort_unstable();
    let fragments = multiplicities
        .iter()
        .copied()
        .fold(0_u64, u64::saturating_add);
    BcecClassStats {
        classes: multiplicities.len(),
        fragments,
        singleton_classes: multiplicities.iter().filter(|&&count| count == 1).count(),
        multiplicity_p50: nearest_rank(&multiplicities, 50),
        multiplicity_p90: nearest_rank(&multiplicities, 90),
        multiplicity_p99: nearest_rank(&multiplicities, 99),
        max_multiplicity: multiplicities.last().copied().unwrap_or(0),
        wire_bytes_estimate: wire_bytes.into_iter().fold(0_u64, u64::saturating_add),
    }
}

fn nearest_rank(sorted: &[u64], percentile: usize) -> u64 {
    if sorted.is_empty() {
        return 0;
    }
    let rank = sorted.len().saturating_mul(percentile).saturating_add(99) / 100;
    sorted[rank.saturating_sub(1).min(sorted.len() - 1)]
}

fn exact_fragment_wire_bytes(key: &ExactFragmentKey, count: u64) -> u64 {
    path_wire_bytes(&key.path, count)
        .saturating_add(oriented_wire_bytes(key.anchors.0))
        .saturating_add(oriented_wire_bytes(key.anchors.1))
        .saturating_add(signed_wire_bytes(key.start))
        .saturating_add(signed_wire_bytes(key.end_exclusive))
        .saturating_add(uleb128_bytes(key.span))
        .saturating_add(1)
}

fn path_wire_bytes(path: &[OrientedUnitig], count: u64) -> u64 {
    uleb128_bytes(path.len() as u64)
        .saturating_add(
            path.iter()
                .copied()
                .map(oriented_wire_bytes)
                .fold(0_u64, u64::saturating_add),
        )
        .saturating_add(uleb128_bytes(count))
}

fn branch_wire_bytes(branches: &[BranchArc], count: u64) -> u64 {
    uleb128_bytes(branches.len() as u64)
        .saturating_add(
            branches
                .iter()
                .map(|arc| {
                    oriented_wire_bytes(arc.from).saturating_add(oriented_wire_bytes(arc.to))
                })
                .fold(0_u64, u64::saturating_add),
        )
        .saturating_add(uleb128_bytes(count))
}

fn bcec_wire_bytes(key: &BinnedBcecKey, count: u64) -> u64 {
    oriented_wire_bytes(key.entry)
        .saturating_add(oriented_wire_bytes(key.exit))
        .saturating_add(oriented_wire_bytes(key.anchors.0))
        .saturating_add(oriented_wire_bytes(key.anchors.1))
        .saturating_add(branch_wire_bytes(&key.branch_arcs, count))
        .saturating_add(signed_wire_bytes(key.start_bin))
        .saturating_add(signed_wire_bytes(key.end_bin))
        .saturating_add(uleb128_bytes(key.insert_bin))
        .saturating_add(1)
}

fn oriented_wire_bytes(unitig: OrientedUnitig) -> u64 {
    uleb128_bytes(((unitig.id as u64) << 1) | u64::from(unitig.forward))
}

fn signed_wire_bytes(value: i64) -> u64 {
    let zigzag = ((value << 1) ^ (value >> 63)) as u64;
    uleb128_bytes(zigzag)
}

fn uleb128_bytes(mut value: u64) -> u64 {
    let mut bytes = 1_u64;
    while value >= 0x80 {
        value >>= 7;
        bytes += 1;
    }
    bytes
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
                return PairCombination::RejectedOverlength(estimated_fragment_span);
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
        return PairCombination::RejectedOverlength(estimated_fragment_span);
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
    RejectedOverlength(usize),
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

// A bounded reverse breadth-first search gives lower bounds for the
// remaining hops. Hash collisions only underestimate the distance, and
// incomplete levels cannot exclude a path.
struct BridgeBounds {
    target: OrientedUnitig,
    hops: [u8; 128],
    complete: usize,
}

impl BridgeBounds {
    fn slot(node: OrientedUnitig) -> usize {
        (node.id ^ ((node.forward as usize) << 6)) & 127
    }

    fn new(target: OrientedUnitig, graph: &UnitigGraph, max_hops: usize) -> Self {
        let mut bounds = Self {
            target,
            hops: [u8::MAX; 128],
            complete: 0,
        };
        let mut queue = [target; 32];
        let mut end = 1;
        let mut begin = 0;
        bounds.hops[Self::slot(target)] = 0;
        for depth in 1..=max_hops.min(queue.len()) {
            let next = end;
            for index in begin..next {
                for &node in graph.predecessors(queue[index]) {
                    let slot = Self::slot(node);
                    if bounds.hops[slot] != u8::MAX && queue[..end].contains(&node) {
                        continue;
                    }
                    if end == queue.len() {
                        return bounds;
                    }
                    bounds.hops[slot] = bounds.hops[slot].min(depth as u8);
                    queue[end] = node;
                    end += 1;
                }
            }
            bounds.complete = depth;
            if next == end {
                bounds.complete = max_hops;
                break;
            }
            begin = next;
        }
        bounds
    }

    fn possible(&self, node: OrientedUnitig, remaining: usize) -> bool {
        remaining > self.complete || self.hops[Self::slot(node)] as usize <= remaining
    }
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
    if max_hops == 0 || graph.successors(start).is_empty() || graph.predecessors(target).is_empty()
    {
        return None;
    }
    let bounds = BridgeBounds::new(target, graph, max_hops);
    if !bounds.possible(start, max_hops) {
        return None;
    }
    let mut solutions = Vec::new();
    let mut path = vec![start];
    // Short searches already keep every visited node in path. Avoid allocating
    // and hashing a second copy, while retaining constant-time lookup for long paths.
    let mut seen = (max_hops > 32).then(|| HashSet::from([start]));
    enumerate_bridges(
        &bounds,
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
    bounds: &BridgeBounds,
    graph: &UnitigGraph,
    k: usize,
    max_hops: usize,
    max_bases: usize,
    internal_bases: usize,
    path: &mut Vec<OrientedUnitig>,
    seen: &mut Option<HashSet<OrientedUnitig>>,
    solutions: &mut Vec<Vec<OrientedUnitig>>,
) {
    // A non-target may be visited only if another hop remains.
    let remaining = max_hops - path.len();
    let current = *path.last().unwrap();
    for &next in graph.successors(current) {
        if next == bounds.target {
            let mut solution = path.clone();
            solution.push(next);
            solutions.push(solution);
            if solutions.len() > 1 {
                return;
            }
            continue;
        }
        if remaining == 0 || !bounds.possible(next, remaining) {
            continue;
        }
        let already_seen = match seen {
            Some(seen) => !seen.insert(next),
            None => path.contains(&next),
        };
        if already_seen {
            continue;
        }
        let next_internal_bases =
            internal_bases.saturating_add(graph.store.unitigs[next.id].len.saturating_sub(k));
        if next_internal_bases > max_bases {
            if let Some(seen) = seen {
                seen.remove(&next);
            }
            continue;
        }
        path.push(next);
        enumerate_bridges(
            bounds,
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
        if solutions.len() > 1 {
            return;
        }
        if let Some(seen) = seen {
            seen.remove(&next);
        }
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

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

    fn reference_placements(graph: &UnitigGraph, k: usize) -> BTreeMap<u128, u64> {
        let mut entries = BTreeMap::new();
        for unitig in 0..graph.store.len() {
            let sequence = graph.store.sequence(unitig, true);
            for (offset, window) in sequence.windows(k).enumerate() {
                let canonical =
                    mintx_kmer::canonical_bits(mintx_kmer::encode_kmer(window).unwrap(), k);
                entries
                    .entry(canonical.bits)
                    .and_modify(|value| *value = AMBIGUOUS_PLACEMENT)
                    .or_insert_with(|| encode_placement(unitig, offset, canonical.forward));
            }
        }
        entries
    }

    #[test]
    fn placements_match_reference_for_empty_short_ambiguous_and_wide_sequences() {
        let empty = BidirectedGraph::from_spectrum(
            &mintx_kmer::Spectrum::default(),
            27,
            GraphOptions::default(),
        )
        .unwrap();
        for k in [3, 5, 27, 32, 33, 63] {
            let mut graph = UnitigGraph::build(&empty).unwrap();
            for sequence in [
                b"".as_slice(),
                b"AC",
                b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG",
                b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG",
                b"GTTTACCGTACCGATGTTAGCCATGTTACCGATGTCCTAGACTGATCCCGATTCGATACGTCGTACCGATCGTACGATCG",
            ] {
                graph.store.push(sequence, 0, 0, 5.0, 40.0, 0).unwrap();
            }
            let actual = PlacementIndex::build(&graph, k);
            let expected = reference_placements(&graph, k);
            let actual_len = match &actual.placements {
                PlacementTable::Narrow(entries) => entries.len(),
                PlacementTable::Wide(entries) => entries.len(),
            };
            assert_eq!(actual_len, expected.len());
            for (&key, &metadata) in &expected {
                assert_eq!(
                    actual
                        .placement_entry(key, usize::MAX)
                        .map(|(_, meta)| meta),
                    Some(metadata),
                    "k={k}, key={key}"
                );
            }
            assert_eq!(
                actual.unique_kmers(),
                expected
                    .values()
                    .filter(|&&value| value != AMBIGUOUS_PLACEMENT)
                    .count()
            );
        }
    }

    #[test]
    fn threads_unique_unitig_kmers() {
        let graph = linear_graph();
        let index = PlacementIndex::build(&graph, 5);
        let path = index.thread(b"AACCGTTA", &graph);
        assert_eq!(path.len(), 1);
        let present = mintx_kmer::canonical_bits(mintx_kmer::encode_kmer(b"AACCG").unwrap(), 5);
        let absent = mintx_kmer::canonical_bits(mintx_kmer::encode_kmer(b"AAAAA").unwrap(), 5);
        assert!(index.contains_canonical_kmer(present.bits));
        assert!(!index.contains_canonical_kmer(absent.bits));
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
            PairCombination::RejectedOverlength(12)
        ));
        let mut evidence = EvidenceHypergraph::default();
        evidence.enable_fragment_span_audit();
        evidence.add_pair(left, right, &graph, 5, 4, 1000, 11);
        assert_eq!(evidence.stats.rejected_overlength_fragment_pairs, 1);
        let audit = evidence.take_fragment_span_audit().unwrap();
        assert_eq!(audit.bridges_within(11), Some(0));
        assert_eq!(audit.bridges_within(12), Some(1));
    }

    #[test]
    fn placement_tags_and_adjacent_hints_never_replace_key_comparison() {
        // Same tag and same final slot in an eight-slot table. The second
        // probe wraps around. Repeated keys also force a smaller final table.
        let (a, b) = (375_590, 122_825);
        assert_eq!(hash_narrow_bits(a) as u32, hash_narrow_bits(b) as u32);
        assert_eq!(hash_narrow_bits(a) & 7, 7);
        let mut entries = vec![(a, 0), (b, 1), (17, 2), (23, 3)];
        entries.extend([(17, 4); 100]);
        let narrow_slots = build_narrow_slots(&mut entries);
        assert_eq!(narrow_slots.len(), 8);
        assert_eq!(
            entries,
            [(a, 0), (b, 1), (17, AMBIGUOUS_PLACEMENT), (23, 3)]
        );
        let index = PlacementIndex {
            k: 10,
            placements: PlacementTable::Narrow(entries),
            narrow_slots,
        };
        let key = |bits: u64, forward| mintx_kmer::Canonical {
            bits: bits.into(),
            forward,
        };
        let mut hint = 1;
        assert_eq!(index.lookup(key(a, false), &mut hint), Some(0));
        assert_eq!(hint, 1);
        assert_eq!(index.lookup(key(b, true), &mut hint), Some(1));
        assert_eq!(hint, 0);
        assert_eq!(index.lookup(key(a, true), &mut hint), Some(0));
        assert_eq!(hint, usize::MAX);
        assert_eq!(index.lookup(key(23, false), &mut hint), Some(3));
        assert_eq!(index.lookup(key(42, false), &mut hint), None);
        assert!(!index.contains_canonical_kmer((1_u128 << 64) | a as u128));
    }

    #[test]
    fn repeated_kmer_positions_are_ambiguous() {
        let mut entries = vec![
            (17, encode_placement(2, 3, true)),
            (17, encode_placement(2, 9, true)),
            (23, encode_placement(4, 1, false)),
        ];
        let narrow_slots = build_narrow_slots(&mut entries);
        let index = PlacementIndex {
            k: 5,
            placements: PlacementTable::Narrow(entries),
            narrow_slots,
        };
        let key = |bits| mintx_kmer::Canonical {
            bits,
            forward: true,
        };
        let mut hint = usize::MAX;
        assert!(index.contains_canonical_kmer(17));
        assert_eq!(index.lookup(key(17), &mut hint), None);
        assert_eq!(
            decode_placement(index.lookup(key(23), &mut hint).unwrap()).unitig,
            4
        );
        assert_eq!(hint, 0);
        assert_eq!(index.lookup(key(17), &mut hint), None);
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
    fn bcec_audit_is_observational_and_partitions_input_pairs() {
        let graph = linear_graph();
        let unitig = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let left = ThreadedRead {
            path: vec![unitig],
            first_unitig_offset: 0,
            last_unitig_offset: 0,
            first_read_offset: 0,
            last_read_offset: 0,
            read_len: 5,
        };
        let right = ThreadedRead {
            path: vec![unitig],
            first_unitig_offset: 5,
            last_unitig_offset: 5,
            first_read_offset: 0,
            last_read_offset: 0,
            read_len: 5,
        };
        let mut baseline = EvidenceHypergraph::default();
        baseline.add_pair(left.clone(), right.clone(), &graph, 5, 4, 1000, 100);

        let mut audited = EvidenceHypergraph::default();
        audited.enable_bcec_audit(BcecAuditConfig::default());
        audited.add_pair(left, right, &graph, 5, 4, 1000, 100);
        audited.add_pair(
            ThreadedRead {
                read_len: 5,
                ..ThreadedRead::default()
            },
            ThreadedRead {
                read_len: 5,
                ..ThreadedRead::default()
            },
            &graph,
            5,
            4,
            1000,
            100,
        );

        assert_eq!(audited.classes[0].path, baseline.classes[0].path);
        assert_eq!(
            audited.classes[0].pair_support,
            baseline.classes[0].pair_support
        );
        assert_eq!(audited.pair_links, baseline.pair_links);
        assert_eq!(audited.stats.uniquely_bridged_pairs, 1);
        assert_eq!(audited.stats.unthreaded_reads, 2);

        let audit = audited.take_bcec_audit().unwrap();
        assert!(audited.bcec_audit.is_none());
        let summary = audit.into_summary(&graph);
        assert_eq!(summary.input_pairs, 2);
        assert_eq!(summary.accepted_pairs, 1);
        assert_eq!(summary.required_reservoir_pairs, 1);
        assert_eq!(
            summary.accepted_pairs + summary.required_reservoir_pairs,
            summary.input_pairs
        );
        assert_eq!(summary.exact_fragments.fragments, 1);
        assert_eq!(summary.full_paths.fragments, 1);
        assert_eq!(summary.binned.len(), 3);
        assert!(summary
            .binned
            .iter()
            .all(|bin| bin.classes.fragments == summary.accepted_pairs));
    }

    #[test]
    fn bcec_bins_merge_nearby_geometry_but_exact_fragments_remain_distinct() {
        let graph = linear_graph();
        let unitig = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let pair = |left_offset, right_offset| {
            (
                ThreadedRead {
                    path: vec![unitig],
                    first_unitig_offset: left_offset,
                    last_unitig_offset: left_offset,
                    first_read_offset: 0,
                    last_read_offset: 0,
                    read_len: 5,
                },
                ThreadedRead {
                    path: vec![unitig],
                    first_unitig_offset: right_offset,
                    last_unitig_offset: right_offset,
                    first_read_offset: 0,
                    last_read_offset: 0,
                    read_len: 5,
                },
            )
        };
        let mut evidence = EvidenceHypergraph::default();
        evidence.enable_bcec_audit(BcecAuditConfig::default());
        for (left, right) in [pair(0, 5), pair(1, 6)] {
            evidence.add_pair(left, right, &graph, 5, 4, 1000, 100);
        }
        let summary = evidence.bcec_audit.as_ref().unwrap().summary(&graph);
        assert_eq!(summary.exact_fragments.classes, 2);
        assert_eq!(summary.full_paths.classes, 1);
        assert_eq!(summary.binned[0].endpoint_bin_width, 8);
        assert_eq!(summary.binned[0].classes.classes, 1);
        assert_eq!(summary.binned[0].merged_exact_classes, 1);
        assert_eq!(summary.binned[0].collision_classes, 1);
        assert_eq!(summary.binned[0].max_exact_classes_per_class, 2);
    }

    #[test]
    fn bcec_bins_preserve_pair_link_anchors() {
        let graph = linear_graph();
        let unitig = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let base = ExactFragmentKey {
            path: vec![unitig].into_boxed_slice(),
            anchors: (unitig, unitig),
            start: 0,
            end_exclusive: 10,
            span: 10,
        };
        let mut different_anchors = base.clone();
        different_anchors.anchors = (unitig.reverse(), unitig);

        let base_binned = binned_bcec_key(&base, &graph, 8, 16);
        let different_binned = binned_bcec_key(&different_anchors, &graph, 8, 16);
        assert_ne!(base_binned, different_binned);
        assert!(
            bcec_wire_bytes(&base_binned, 1)
                >= oriented_wire_bytes(base.anchors.0) + oriented_wire_bytes(base.anchors.1)
        );
    }

    #[test]
    #[should_panic(expected = "cannot merge audited and unaudited evidence hypergraphs")]
    fn merge_rejects_audit_presence_mismatch() {
        let mut audited = EvidenceHypergraph::default();
        audited.enable_bcec_audit(BcecAuditConfig::default());
        audited.merge(EvidenceHypergraph::default());
    }

    #[test]
    fn exact_fragment_key_is_reverse_complement_canonical() {
        let graph = linear_graph();
        let unitig = OrientedUnitig {
            id: 0,
            forward: true,
        };
        let left = ThreadedRead {
            path: vec![unitig],
            first_unitig_offset: 0,
            last_unitig_offset: 0,
            first_read_offset: 0,
            last_read_offset: 0,
            read_len: 5,
        };
        let right = ThreadedRead {
            path: vec![unitig],
            first_unitig_offset: 5,
            last_unitig_offset: 5,
            first_read_offset: 0,
            last_read_offset: 0,
            read_len: 5,
        };
        let forward = canonical_exact_fragment_key(&left, &right, &[unitig], 10, &graph);

        let reverse = unitig.reverse();
        let reverse_left = ThreadedRead {
            path: vec![reverse],
            first_unitig_offset: 2,
            last_unitig_offset: 2,
            first_read_offset: 0,
            last_read_offset: 0,
            read_len: 5,
        };
        let reverse_right = ThreadedRead {
            path: vec![reverse],
            first_unitig_offset: 7,
            last_unitig_offset: 7,
            first_read_offset: 0,
            last_read_offset: 0,
            read_len: 5,
        };
        let reversed =
            canonical_exact_fragment_key(&reverse_left, &reverse_right, &[reverse], 10, &graph);
        assert_eq!(forward, reversed);
    }

    #[test]
    fn bounded_bridge_search_matches_simple_paths_when_reverse_queue_fills() {
        let words: Vec<_> = (0..64)
            .map(|bits| mintx_kmer::decode_kmer(bits, 3))
            .collect();
        let counts: Vec<_> = words.iter().map(|word| (word.as_slice(), 5)).collect();
        let graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, 3),
            3,
            GraphOptions::default(),
        )
        .unwrap();
        let graph = UnitigGraph::build(&graph).unwrap();
        let nodes: Vec<_> = (0..graph.store.len())
            .flat_map(|id| [true, false].map(move |forward| OrientedUnitig { id, forward }))
            .collect();
        assert!(nodes.len() > 128);
        assert!(nodes
            .iter()
            .any(|&target| BridgeBounds::new(target, &graph, 4).complete < 4));

        // Enumerate every simple path from a source without a target or a
        // reverse bound. Retain a destination only if its path is unique.
        for &start in nodes.iter().step_by(47) {
            for limit in [0, 1, 2, 3, 4] {
                let mut expected = BTreeMap::new();
                let mut pending = vec![vec![start]];
                while let Some(path) = pending.pop() {
                    let last = *path.last().unwrap();
                    if path.len() <= limit {
                        for &next in graph.successors(last) {
                            if !path.contains(&next) {
                                let mut longer = path.clone();
                                longer.push(next);
                                pending.push(longer);
                            }
                        }
                    }
                    expected
                        .entry(last)
                        .and_modify(|v| *v = None)
                        .or_insert(Some(path));
                }
                for &target in &nodes {
                    let actual = unique_bridge(start, target, &graph, 3, limit, usize::MAX);
                    assert_eq!(
                        actual,
                        expected.remove(&target).flatten(),
                        "{start:?} to {target:?}, {limit} hops"
                    );
                }
            }
        }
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
        for max_hops in [8, 32, 33] {
            assert_eq!(
                unique_bridge(start, target, &graph, 3, max_hops, usize::MAX),
                Some(bridge.clone())
            );
            assert!(unique_bridge(start, target, &graph, 3, max_hops, 0).is_none());
        }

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
