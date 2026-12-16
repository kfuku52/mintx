//! Experimental two-sided repair of short missing graph connections.
//!
//! Raw reads propose local paths; two unique graph flanks, independent inward
//! fragments and read-observed transitions certify them. Reference sequences
//! and output transcripts are never used. The caller must rebuild placement
//! and evidence after applying a bridge, before running inference.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;

use anyhow::{bail, Result};
use mintx_cdbg::{OrientedUnitig, TerminalBridgeSpec, UnitigGraph, WeakTipSnapshot};
use mintx_evidence::PlacementIndex;
use mintx_io::Record;
use mintx_kmer::{
    bit_mask, decode_base, encode_kmer, for_each_canonical_kmer, reverse_complement_bits,
    reverse_complement_sequence,
};
use mintx_store::{
    closed_syncmer_seeds, MatchMode, PairId, PairStore, QueryOutcome, ReadPair, SeedKey,
};

pub(crate) const LOCAL_REPAIR_SCHEMA_VERSION: u32 = 2;

#[derive(Debug, Clone, Copy)]
pub(crate) struct LocalRepairOptions {
    pub primary_k: usize,
    pub local_k: usize,
    pub max_context_bases: usize,
    pub max_bridge_bases: usize,
    pub max_fragment_bases: usize,
    pub max_candidate_pairs: usize,
    pub max_candidate_pages: usize,
    pub max_total_candidate_pair_refs: usize,
    pub max_total_candidate_bytes: usize,
    pub max_seed_posting_scan_entries: usize,
    pub max_local_nodes: usize,
    pub max_local_walk_states: usize,
    pub max_targets: usize,
    pub min_pair_support: usize,
    pub min_transition_support: usize,
    pub min_start_bins: usize,
    pub start_bin_width: usize,
    pub min_mean_quality: u8,
    pub revcomp_left: bool,
    pub revcomp_right: bool,
}

impl LocalRepairOptions {
    fn validate(self) -> Result<()> {
        mintx_kmer::validate_k(self.primary_k)?;
        mintx_kmer::validate_k(self.local_k)?;
        if self.local_k > self.primary_k
            || self.max_context_bases < 2 * self.primary_k
            || self.max_bridge_bases <= self.primary_k
            || self.max_fragment_bases == 0
            || self.max_candidate_pairs == 0
            || self.max_candidate_pages == 0
            || self.max_total_candidate_pair_refs == 0
            || self.max_total_candidate_bytes == 0
            || self.max_seed_posting_scan_entries == 0
            || self.max_local_nodes == 0
            || self.max_local_walk_states == 0
            || self.max_targets == 0
            || self.min_pair_support < 3
            || self.min_transition_support < 2
            || self.min_start_bins < 2
            || self.start_bin_width == 0
        {
            bail!("invalid two-sided local-repair bounds or support thresholds");
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub(crate) struct LocalRepairRow {
    pub region_id: usize,
    pub from: OrientedUnitig,
    pub to: Option<OrientedUnitig>,
    pub candidate_pairs: usize,
    pub candidate_pages: usize,
    pub local_candidate_pairs: usize,
    pub local_nodes: usize,
    pub low_quality_windows: usize,
    pub paths: usize,
    pub pair_support: usize,
    pub start_bins: usize,
    pub carrier_anchor_rejections: usize,
    pub fully_placed_pairs: usize,
    pub geometry_fragments: usize,
    pub graph_extended_fragments: usize,
    pub graph_placement_states: usize,
    pub min_transition_support: usize,
    pub bridge_bases: usize,
    pub status: &'static str,
    pub reason: &'static str,
}

#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct LocalRepairStats {
    pub terminal_regions: usize,
    pub unique_context_regions: usize,
    pub queried_regions: usize,
    pub candidate_pair_refs: usize,
    pub retained_candidate_bytes: usize,
    pub seed_posting_scan_upper_bound: usize,
    pub decoded_pages: usize,
    pub local_paths: usize,
    pub certified_bridges: usize,
    pub budget_exceeded_regions: usize,
    pub ambiguous_regions: usize,
}

#[derive(Debug, Clone)]
pub(crate) struct LocalBridge {
    pub from: OrientedUnitig,
    pub to: OrientedUnitig,
    pub sequence: Vec<u8>,
    pub pair_support: usize,
    pub min_transition_support: usize,
    pub mean_quality: f32,
}

#[derive(Debug)]
struct Context {
    end: OrientedUnitig,
    sequence: Vec<u8>,
    path: Vec<OrientedUnitig>,
    first_offset: usize,
    unique: bool,
    seeds: Vec<SeedKey>,
}

#[derive(Debug, Default)]
struct LocalGraph {
    // Directed exact keys retain strand and observed transitions. Every edge
    // records pair IDs once even if both mates contain it repeatedly.
    edges: HashMap<u128, BTreeMap<u8, BTreeSet<PairId>>>,
    nodes: HashSet<u128>,
    low_quality_windows: usize,
}

#[derive(Debug)]
struct Certificate {
    pair_ids: BTreeSet<PairId>,
    pair_support: usize,
    start_bins: usize,
    min_transition_support: usize,
    mean_quality: f32,
    reason: &'static str,
    carrier_anchor_rejections: usize,
    fully_placed_pairs: usize,
    geometry_fragments: usize,
    graph_extended_fragments: usize,
    graph_placement_states: usize,
}

#[derive(Debug, Clone, Copy)]
struct GraphBoundary {
    unitig: OrientedUnitig,
    offset: usize,
}

struct GraphPlacementContext<'a> {
    graph: &'a UnitigGraph,
    left_before: GraphBoundary,
    right_after: GraphBoundary,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct ReadPlacement {
    start: i64,
    extended: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PlacementOutcome {
    Missing,
    Unique(ReadPlacement),
    Ambiguous,
    BudgetExceeded,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum WalkOutcome {
    Missing,
    Unique,
    Ambiguous,
    BudgetExceeded,
}

pub(crate) fn audit_terminal_bridges(
    graph: &UnitigGraph,
    placements: &PlacementIndex,
    store: &mut PairStore,
    options: LocalRepairOptions,
) -> Result<(Vec<LocalRepairRow>, Vec<LocalBridge>, LocalRepairStats)> {
    options.validate()?;
    let contexts = terminal_contexts(graph, placements, store, options)?;
    let mut stats = LocalRepairStats {
        terminal_regions: contexts.len(),
        unique_context_regions: contexts.iter().filter(|context| context.unique).count(),
        ..LocalRepairStats::default()
    };
    let all_seeds = contexts
        .iter()
        .filter(|context| context.unique)
        .flat_map(|context| context.seeds.iter().copied())
        .collect::<Vec<_>>();
    store.prefetch_seed_entries(&all_seeds)?;
    let mut rows = Vec::with_capacity(contexts.len());
    let mut region_pairs = vec![Vec::<PairId>::new(); contexts.len()];
    let mut page_requests = BTreeMap::new();
    for (region_id, context) in contexts.iter().enumerate() {
        let mut row = LocalRepairRow {
            region_id,
            from: context.end,
            to: None,
            candidate_pairs: 0,
            candidate_pages: 0,
            local_candidate_pairs: 0,
            local_nodes: 0,
            low_quality_windows: 0,
            paths: 0,
            pair_support: 0,
            start_bins: 0,
            carrier_anchor_rejections: 0,
            fully_placed_pairs: 0,
            geometry_fragments: 0,
            graph_extended_fragments: 0,
            graph_placement_states: 0,
            min_transition_support: 0,
            bridge_bases: 0,
            status: "unresolved",
            reason: "non_unique_or_short_context",
        };
        if !context.unique || context.seeds.len() < 2 {
            rows.push(row);
            continue;
        }
        stats.queried_regions += 1;
        let mut posting_upper_bound = 0_usize;
        let mut posting_budget_exceeded = false;
        for &seed in &context.seeds {
            let count = store.seed_posting_count(seed)?.unwrap_or(0);
            if count > options.max_seed_posting_scan_entries as u64 {
                posting_budget_exceeded = true;
                break;
            }
            posting_upper_bound = posting_upper_bound.saturating_add(count as usize);
        }
        if posting_budget_exceeded {
            row.reason = "anchor_posting_scan_budget_exceeded";
            stats.budget_exceeded_regions += 1;
            rows.push(row);
            continue;
        }
        stats.seed_posting_scan_upper_bound = stats
            .seed_posting_scan_upper_bound
            .saturating_add(posting_upper_bound);
        // Repeated common postings must not multiply work without a global
        // bound even when all intersections themselves remain tiny.
        if stats.seed_posting_scan_upper_bound
            > options.max_total_candidate_pair_refs.saturating_mul(64)
        {
            bail!("local-repair global posting scan budget exceeded");
        }
        let query = match store.query_seeds_limited(
            &context.seeds,
            MatchMode::All,
            options.max_candidate_pairs,
            options.max_candidate_pages,
        )? {
            QueryOutcome::Complete(query) => query,
            QueryOutcome::LimitExceeded => {
                row.reason = "anchor_query_budget_exceeded";
                stats.budget_exceeded_regions += 1;
                rows.push(row);
                continue;
            }
        };
        stats.candidate_pair_refs = stats
            .candidate_pair_refs
            .saturating_add(query.pair_ids.len());
        if stats.candidate_pair_refs > options.max_total_candidate_pair_refs {
            bail!("local-repair candidate association budget exceeded");
        }
        row.candidate_pairs = query.pair_ids.len();
        row.candidate_pages = query.pages.len();
        row.reason = "no_two_sided_local_path";
        region_pairs[region_id] = query.pair_ids;
        for page in query.pages {
            page_requests
                .entry(page.page_id)
                .or_insert_with(BTreeSet::new)
                .extend(page.pair_ids);
        }
        rows.push(row);
    }
    // Invert requests across regions. Each raw page is decoded once; keeping
    // only requested pairs also bounds memory by the explicit association cap.
    let mut pairs = HashMap::<PairId, ReadPair>::new();
    for (page_id, requested) in page_requests {
        if store.page_payload_bytes(page_id)? > options.max_total_candidate_bytes {
            bail!("local-repair raw page payload byte budget exceeded");
        }
        stats.decoded_pages += 1;
        for pair in store.read_page(page_id)?.pairs {
            if requested.contains(&pair.pair_id) {
                stats.retained_candidate_bytes = stats
                    .retained_candidate_bytes
                    .saturating_add(pair_memory_bytes(&pair));
                if stats.retained_candidate_bytes > options.max_total_candidate_bytes {
                    bail!("local-repair retained candidate byte budget exceeded");
                }
                pairs.insert(pair.pair_id, pair);
            }
        }
    }
    let mut target_keys = HashMap::<u128, Vec<usize>>::new();
    for (region_id, context) in contexts
        .iter()
        .enumerate()
        .filter(|(_, context)| context.unique)
    {
        let incoming = reverse_complement_sequence(&context.sequence);
        let key = encode_kmer(&incoming[..options.local_k]).expect("graph sequence is ACGT");
        target_keys.entry(key).or_default().push(region_id);
    }

    let component_ids = graph.weak_component_ids();
    let mut proposed = Vec::<(usize, LocalBridge, Certificate)>::new();
    let mut proposal_index = HashMap::new();
    let mut equivalent_rows = Vec::new();
    for region_id in 0..contexts.len() {
        if region_pairs[region_id].is_empty() {
            continue;
        }
        let context = &contexts[region_id];
        let mut targets = BTreeSet::new();
        'find_targets: for pair_id in &region_pairs[region_id] {
            let pair = &pairs[pair_id];
            for read in [&pair.left.seq, &pair.right.seq] {
                for_each_canonical_kmer(read, options.local_k, |_, canonical| {
                    if targets.len() > options.max_targets {
                        return;
                    }
                    for key in [
                        canonical.bits,
                        reverse_complement_bits(canonical.bits, options.local_k),
                    ] {
                        if let Some(regions) = target_keys.get(&key) {
                            for &target in regions {
                                if contexts[target].end.id != context.end.id {
                                    targets.insert(target);
                                }
                                if targets.len() > options.max_targets {
                                    break;
                                }
                            }
                        }
                        if targets.len() > options.max_targets {
                            break;
                        }
                    }
                });
                if targets.len() > options.max_targets {
                    break 'find_targets;
                }
            }
        }
        if targets.len() > options.max_targets {
            rows[region_id].reason = "target_budget_exceeded";
            stats.budget_exceeded_regions += 1;
            continue;
        }
        let mut paths = Vec::new();
        let mut budget_exceeded = false;
        for target_id in targets {
            // Union the two anchor neighborhoods. Long missing intervals do
            // not need both flanks to occur in the same physical pair.
            let pair_ids = region_pairs[region_id]
                .iter()
                .chain(&region_pairs[target_id])
                .copied()
                .collect::<BTreeSet<_>>();
            let local = match build_local_graph(&pair_ids, &pairs, options) {
                Ok(local) => local,
                Err(_) => {
                    budget_exceeded = true;
                    break;
                }
            };
            rows[region_id].local_nodes = rows[region_id].local_nodes.max(local.nodes.len());
            rows[region_id].low_quality_windows = rows[region_id]
                .low_quality_windows
                .max(local.low_quality_windows);
            let right = reverse_complement_sequence(&contexts[target_id].sequence);
            let bridges = match enumerate_bridges(&local, &context.sequence, &right, options) {
                Ok(bridges) => bridges,
                Err(_) => {
                    budget_exceeded = true;
                    break;
                }
            };
            for bridge in bridges {
                paths.push((target_id, bridge, pair_ids.clone()));
            }
            if paths.len() >= 2 {
                // Two distinct supported paths already prove ambiguity. Do
                // not clone candidate-pair sets for an exponential path set.
                paths.truncate(2);
                break;
            }
        }
        rows[region_id].paths = paths.len();
        stats.local_paths += paths.len();
        if budget_exceeded {
            rows[region_id].reason = "local_graph_or_walk_budget_exceeded";
            stats.budget_exceeded_regions += 1;
            continue;
        }
        // Never hide a competing observed local path behind greedy consensus.
        if paths.len() > 1 {
            rows[region_id].status = "ambiguous";
            rows[region_id].reason = "competing_two_sided_paths";
            stats.ambiguous_regions += 1;
            continue;
        }
        let Some((target_id, bridge, pair_ids)) = paths.pop() else {
            continue;
        };
        let right = reverse_complement_sequence(&contexts[target_id].sequence);
        rows[region_id].to = Some(contexts[target_id].end.reverse());
        rows[region_id].bridge_bases = bridge.len();
        rows[region_id].local_candidate_pairs = pair_ids.len();
        let right_context = &contexts[target_id];
        let graph_placement = GraphPlacementContext {
            graph,
            left_before: GraphBoundary {
                unitig: context.path[0],
                offset: context.first_offset,
            },
            right_after: GraphBoundary {
                unitig: right_context.path[0].reverse(),
                offset: graph.store.unitigs[right_context.path[0].id].len
                    - right_context.first_offset,
            },
        };
        let certificate = certify_bridge_with_graph(
            &context.sequence,
            &right,
            &bridge,
            &pair_ids,
            &pairs,
            options,
            Some(&graph_placement),
        );
        rows[region_id].pair_support = certificate.pair_support;
        rows[region_id].start_bins = certificate.start_bins;
        rows[region_id].min_transition_support = certificate.min_transition_support;
        rows[region_id].carrier_anchor_rejections = certificate.carrier_anchor_rejections;
        rows[region_id].fully_placed_pairs = certificate.fully_placed_pairs;
        rows[region_id].geometry_fragments = certificate.geometry_fragments;
        rows[region_id].graph_extended_fragments = certificate.graph_extended_fragments;
        rows[region_id].graph_placement_states = certificate.graph_placement_states;
        if certificate.reason != "certified" {
            rows[region_id].reason = certificate.reason;
            if certificate.reason == "read_graph_placement_budget_exceeded" {
                stats.budget_exceeded_regions += 1;
            } else if certificate.reason == "ambiguous_read_graph_placement" {
                rows[region_id].status = "ambiguous";
                stats.ambiguous_regions += 1;
            }
            continue;
        }
        let patch = LocalBridge {
            from: context.end,
            to: contexts[target_id].end.reverse(),
            sequence: bridge,
            pair_support: certificate.pair_support,
            min_transition_support: certificate.min_transition_support,
            mean_quality: certificate.mean_quality,
        };
        if component_ids[patch.from.id] == component_ids[patch.to.id] {
            rows[region_id].reason = match graph_reaches_limited(
                graph,
                patch.to,
                patch.from,
                options.max_local_walk_states,
            ) {
                Some(true) => "would_create_directed_cycle",
                Some(false) => "acyclic_same_component_scope_excluded",
                None => {
                    stats.budget_exceeded_regions += 1;
                    "same_component_cycle_check_budget_exceeded"
                }
            };
            continue;
        }
        // The same bidirected repair appears from both ends. Retain one row
        // for application and mark the other as the equivalent reverse view.
        let key = canonical_bridge_key(&patch);
        if let Some(&previous_region) = proposal_index.get(&key) {
            rows[region_id].status = "equivalent";
            rows[region_id].reason = "reverse_view_of_certified_bridge";
            equivalent_rows.push((region_id, previous_region));
            continue;
        }
        rows[region_id].status = "certified";
        rows[region_id].reason = "unique_two_sided_fragment_supported_path";
        proposal_index.insert(key, region_id);
        proposed.push((region_id, patch, certificate));
    }
    let mut pair_owners = HashMap::<PairId, Vec<usize>>::new();
    let mut endpoint_owners = HashMap::<OrientedUnitig, Vec<usize>>::new();
    for (index, (_, _, certificate)) in proposed.iter().enumerate() {
        for &id in &certificate.pair_ids {
            pair_owners.entry(id).or_default().push(index);
        }
    }
    for (index, (_, patch, _)) in proposed.iter().enumerate() {
        for endpoint in [patch.from, patch.to.reverse()] {
            endpoint_owners.entry(endpoint).or_default().push(index);
        }
    }
    let conflicts = pair_owners
        .values()
        .filter(|owners| owners.len() > 1)
        .flatten()
        .copied()
        .collect::<HashSet<_>>();
    let endpoint_conflicts = endpoint_owners
        .values()
        .filter(|owners| owners.len() > 1)
        .flatten()
        .copied()
        .collect::<HashSet<_>>();
    let component_conflicts =
        component_cycle_conflicts(&proposed, &component_ids, &conflicts, &endpoint_conflicts);
    let mut patches = Vec::new();
    for (index, (region_id, patch, _)) in proposed.into_iter().enumerate() {
        if conflicts.contains(&index)
            || endpoint_conflicts.contains(&index)
            || component_conflicts.contains(&index)
        {
            rows[region_id].status = "ambiguous";
            rows[region_id].reason = if component_conflicts.contains(&index) {
                "cyclic_component_repair_group"
            } else if endpoint_conflicts.contains(&index) {
                "terminal_endpoint_supports_multiple_repairs"
            } else {
                "physical_pair_supports_multiple_repairs"
            };
            stats.ambiguous_regions += 1;
        } else {
            patches.push(patch);
        }
    }
    for (region_id, previous_region) in equivalent_rows {
        if rows[previous_region].status == "ambiguous" {
            rows[region_id].status = "ambiguous";
            rows[region_id].reason = rows[previous_region].reason;
            stats.ambiguous_regions += 1;
        }
    }
    stats.certified_bridges = patches.len();
    Ok((rows, patches, stats))
}

pub(crate) fn apply_terminal_bridges(
    graph: &mut UnitigGraph,
    k: usize,
    patches: &[LocalBridge],
) -> Result<usize> {
    if patches
        .iter()
        .any(|patch| patch.pair_support < 3 || patch.min_transition_support < 2)
    {
        bail!(
            "local bridge application requires certified independent pair and transition support"
        );
    }
    let specs = patches
        .iter()
        .map(|patch| TerminalBridgeSpec {
            from: patch.from,
            to: patch.to,
            sequence: &patch.sequence,
            mean_coverage: patch.min_transition_support as f32,
            mean_quality: patch.mean_quality,
        })
        .collect::<Vec<_>>();
    graph.append_terminal_bridges(&specs, k)?;
    Ok(patches.len())
}

pub(crate) fn write_local_repair_rows(
    mut writer: impl Write,
    rows: &[LocalRepairRow],
    application_enabled: bool,
) -> Result<()> {
    writeln!(writer, "# schema_version={LOCAL_REPAIR_SCHEMA_VERSION}")?;
    writeln!(writer, "# scope=two_sided_raw_read_primary_graph_gap")?;
    writeln!(
        writer,
        "# topology_scope=separate_weak_components_component_forest"
    )?;
    writeln!(writer, "# local_paths=2_means_at_least_two")?;
    writeln!(
        writer,
        "# read_placement=exact_local_context_with_bounded_existing_graph_extensions"
    )?;
    writeln!(writer, "# graph_application_enabled={application_enabled}")?;
    writeln!(writer, "region_id\tfrom_unitig\tfrom_orientation\tto_unitig\tto_orientation\tcandidate_pairs\tcandidate_pages\tlocal_nodes\tlow_quality_windows\tlocal_paths\tpair_support\tstart_bins\tcarrier_anchor_rejections\tmin_transition_support\tbridge_bases\tstatus\treason\tlocal_candidate_pairs\tfully_placed_pairs\tgeometry_fragments\tgraph_extended_fragments\tgraph_placement_states")?;
    for row in rows {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.region_id,
            row.from.id,
            orientation(row.from),
            row.to.map(|to| to.id.to_string()).unwrap_or_default(),
            row.to.map(orientation).unwrap_or(""),
            row.candidate_pairs,
            row.candidate_pages,
            row.local_nodes,
            row.low_quality_windows,
            row.paths,
            row.pair_support,
            row.start_bins,
            row.carrier_anchor_rejections,
            row.min_transition_support,
            row.bridge_bases,
            row.status,
            row.reason,
            row.local_candidate_pairs,
            row.fully_placed_pairs,
            row.geometry_fragments,
            row.graph_extended_fragments,
            row.graph_placement_states
        )?;
    }
    Ok(())
}

pub(crate) fn write_weak_tip_snapshots(
    mut writer: impl Write,
    snapshots: &[WeakTipSnapshot],
) -> Result<()> {
    writeln!(writer, "# schema_version=1")?;
    writeln!(writer, "# scope=pre_weak_tip_pruning")?;
    writeln!(
        writer,
        "region_id\tsequence\tweak_counts\tweak_mean_qualities\tattachment_count"
    )?;
    for (index, snapshot) in snapshots.iter().enumerate() {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}",
            index,
            String::from_utf8_lossy(&snapshot.sequence),
            snapshot
                .weak_counts
                .iter()
                .map(u32::to_string)
                .collect::<Vec<_>>()
                .join(","),
            snapshot
                .weak_mean_qualities
                .iter()
                .map(u8::to_string)
                .collect::<Vec<_>>()
                .join(","),
            snapshot.attachment_count
        )?;
    }
    Ok(())
}

fn orientation(unitig: OrientedUnitig) -> &'static str {
    if unitig.forward {
        "+"
    } else {
        "-"
    }
}

pub(super) fn graph_reaches_limited(
    graph: &UnitigGraph,
    from: OrientedUnitig,
    to: OrientedUnitig,
    max_states: usize,
) -> Option<bool> {
    let mut seen = HashSet::new();
    let mut stack = vec![from];
    while let Some(current) = stack.pop() {
        if current == to {
            return Some(true);
        }
        if seen.insert(current) {
            if seen.len() > max_states {
                return None;
            }
            stack.extend_from_slice(graph.successors(current));
        }
    }
    Some(false)
}

fn pair_memory_bytes(pair: &ReadPair) -> usize {
    [&pair.left, &pair.right]
        .into_iter()
        .fold(std::mem::size_of::<ReadPair>(), |sum, record| {
            sum.saturating_add(record.id.len())
                .saturating_add(record.seq.len())
                .saturating_add(record.qual.as_ref().map_or(0, Vec::len))
        })
}

fn canonical_bridge_key(patch: &LocalBridge) -> (OrientedUnitig, OrientedUnitig, Vec<u8>) {
    let forward = (patch.from, patch.to);
    let reverse = (patch.to.reverse(), patch.from.reverse());
    if forward <= reverse {
        (forward.0, forward.1, patch.sequence.clone())
    } else {
        (
            reverse.0,
            reverse.1,
            reverse_complement_sequence(&patch.sequence),
        )
    }
}

struct RepairComponents {
    parent: Vec<usize>,
    sizes: Vec<usize>,
}

impl RepairComponents {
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

fn component_cycle_conflicts(
    proposed: &[(usize, LocalBridge, Certificate)],
    component_ids: &[usize],
    pair_conflicts: &HashSet<usize>,
    endpoint_conflicts: &HashSet<usize>,
) -> HashSet<usize> {
    if proposed.is_empty() {
        return HashSet::new();
    }
    let mut sets = RepairComponents::new(component_ids.len());
    let mut cyclic_nodes = Vec::new();
    for (index, (_, patch, _)) in proposed.iter().enumerate() {
        if pair_conflicts.contains(&index) || endpoint_conflicts.contains(&index) {
            continue;
        }
        let from = component_ids[patch.from.id];
        let to = component_ids[patch.to.id];
        if !sets.join(from, to) {
            cyclic_nodes.push(from);
        }
    }
    // Reject the entire repair group if its undirected component links are
    // cyclic. This is a conservative scope restriction, not a directed-cycle
    // theorem; trees attached to a cyclic group are deliberately unresolved.
    let cyclic_roots = cyclic_nodes
        .into_iter()
        .map(|node| sets.root(node))
        .collect::<HashSet<_>>();
    proposed
        .iter()
        .enumerate()
        .filter_map(|(index, (_, patch, _))| {
            (!pair_conflicts.contains(&index)
                && !endpoint_conflicts.contains(&index)
                && cyclic_roots.contains(&sets.root(component_ids[patch.from.id])))
            .then_some(index)
        })
        .collect()
}

fn terminal_contexts(
    graph: &UnitigGraph,
    placements: &PlacementIndex,
    store: &PairStore,
    options: LocalRepairOptions,
) -> Result<Vec<Context>> {
    let mut contexts = Vec::new();
    let anchor_bases = 2 * options.primary_k;
    for id in 0..graph.store.len() {
        for forward in [true, false] {
            let end = OrientedUnitig { id, forward };
            if !graph.successors(end).is_empty() {
                continue;
            }
            let mut path = vec![end];
            let mut seen = HashSet::from([end]);
            let mut current = end;
            let mut bases = graph.store.unitigs[id].len;
            while bases < options.max_context_bases {
                let [previous] = graph.predecessors(current) else {
                    break;
                };
                if graph.successors(*previous) != [current] || !seen.insert(*previous) {
                    break;
                }
                bases += graph.store.unitigs[previous.id]
                    .len
                    .saturating_sub(options.primary_k);
                path.insert(0, *previous);
                current = *previous;
            }
            // Keep graph coordinates for exact placement beyond a context
            // boundary. Decode only the bounded retained suffix, even when
            // the first unitig itself is much longer than the context cap.
            let mut first_offset = bases.saturating_sub(options.max_context_bases);
            while path.len() > 1 {
                let advance = graph.store.unitigs[path[0].id]
                    .len
                    .saturating_sub(options.primary_k);
                if first_offset < advance {
                    break;
                }
                first_offset -= advance;
                path.remove(0);
            }
            let first = path[0];
            let mut sequence = graph.store.sequence_range(
                first.id,
                first.forward,
                first_offset..graph.store.unitigs[first.id].len,
            )?;
            for unitig in &path[1..] {
                sequence.extend(graph.store.sequence_range(
                    unitig.id,
                    unitig.forward,
                    options.primary_k..graph.store.unitigs[unitig.id].len,
                )?);
            }
            let mut unique = false;
            let mut seeds = Vec::new();
            if sequence.len() >= anchor_bases {
                let anchor = &sequence[sequence.len() - anchor_bases..];
                let threaded = placements.thread_with_offsets(anchor, graph);
                unique = threaded.first_read_offset == 0
                    && threaded.last_read_offset + options.primary_k == anchor.len()
                    && threaded.path.last() == Some(&end)
                    && threaded.last_unitig_offset + options.primary_k
                        == graph.store.unitigs[id].len;
                let ordered = closed_syncmer_seeds(anchor, store.seed_config())
                    .into_iter()
                    .map(|occurrence| occurrence.key)
                    .collect::<Vec<_>>();
                if let Some(&first) = ordered.first() {
                    seeds.push(first);
                    if let Some(&last) = ordered.iter().rev().find(|&&key| key != first) {
                        seeds.push(last);
                    }
                }
                unique &= seeds.len() == 2;
            }
            contexts.push(Context {
                end,
                sequence,
                path,
                first_offset,
                unique,
                seeds,
            });
        }
    }
    Ok(contexts)
}

fn build_local_graph(
    pair_ids: &BTreeSet<PairId>,
    pairs: &HashMap<PairId, ReadPair>,
    options: LocalRepairOptions,
) -> Result<LocalGraph> {
    let mut graph = LocalGraph::default();
    for id in pair_ids {
        let pair = &pairs[id];
        for record in [&pair.left, &pair.right] {
            let Some(quality) = &record.qual else {
                continue;
            };
            if quality.len() != record.seq.len() {
                continue;
            }
            let mut low_quality_prefix = Vec::with_capacity(quality.len() + 1);
            low_quality_prefix.push(0_usize);
            for value in quality {
                low_quality_prefix.push(
                    low_quality_prefix.last().unwrap()
                        + usize::from(phred(*value) < options.min_mean_quality),
                );
            }
            let mut previous = None;
            let mut node_budget_exceeded = false;
            for_each_canonical_kmer(&record.seq, options.local_k, |offset, canonical| {
                if node_budget_exceeded {
                    return;
                }
                let current = if canonical.forward {
                    canonical.bits
                } else {
                    reverse_complement_bits(canonical.bits, options.local_k)
                };
                if let Some((previous_offset, from)) = previous {
                    if previous_offset + 1 == offset {
                        let first = offset - 1;
                        let end = offset + options.local_k;
                        // Every raw base in the complete local k+1 word must
                        // pass. This is strand-invariant; a high window mean
                        // or appended-base quality cannot hide an internal Q0.
                        let word_passes = low_quality_prefix[end] == low_quality_prefix[first];
                        let forward_passes = word_passes;
                        let reverse_passes = word_passes;
                        graph.low_quality_windows +=
                            usize::from(!forward_passes) + usize::from(!reverse_passes);
                        if forward_passes || reverse_passes {
                            graph.nodes.extend([
                                from,
                                current,
                                reverse_complement_bits(from, options.local_k),
                                reverse_complement_bits(current, options.local_k),
                            ]);
                            if graph.nodes.len() > options.max_local_nodes {
                                node_budget_exceeded = true;
                                return;
                            }
                        }
                        if forward_passes {
                            insert_local_edge(
                                &mut graph,
                                from,
                                mintx_kmer::encode_base(record.seq[end - 1]).unwrap(),
                                *id,
                                options.min_transition_support,
                            );
                        }
                        if reverse_passes {
                            insert_local_edge(
                                &mut graph,
                                reverse_complement_bits(current, options.local_k),
                                mintx_kmer::encode_base(record.seq[first]).unwrap() ^ 3,
                                *id,
                                options.min_transition_support,
                            );
                        }
                    }
                }
                previous = Some((offset, current));
            });
            if node_budget_exceeded {
                bail!("local graph node budget exceeded");
            }
        }
    }
    Ok(graph)
}

fn insert_local_edge(graph: &mut LocalGraph, from: u128, base: u8, id: PairId, threshold: usize) {
    let support = graph
        .edges
        .entry(from)
        .or_default()
        .entry(base)
        .or_default();
    // Enumeration only needs to know whether the threshold is reached. Full
    // physical-fragment evidence is independently recomputed at certification.
    if support.len() < threshold {
        support.insert(id);
    }
}

fn enumerate_bridges(
    graph: &LocalGraph,
    left: &[u8],
    right: &[u8],
    options: LocalRepairOptions,
) -> Result<Vec<Vec<u8>>> {
    let start = encode_kmer(&left[left.len() - options.local_k..]).unwrap();
    let target = encode_kmer(&right[..options.local_k]).unwrap();
    let mut initial = left[left.len() - options.primary_k..].to_vec();
    let mut stack = vec![(start, std::mem::take(&mut initial), HashSet::from([start]))];
    let mut visited = 0_usize;
    let mut bridges = BTreeSet::new();
    while let Some((state, sequence, seen)) = stack.pop() {
        visited += 1;
        if visited > options.max_local_walk_states {
            bail!("local graph walk budget exceeded");
        }
        if state == target && sequence.len() > options.primary_k {
            let mut bridge = sequence;
            bridge.extend_from_slice(&right[options.local_k..options.primary_k]);
            if bridge.len() <= options.max_bridge_bases {
                bridges.insert(bridge);
                if bridges.len() == 2 {
                    break;
                }
            }
            continue;
        }
        if sequence.len() + options.primary_k - options.local_k >= options.max_bridge_bases {
            continue;
        }
        if let Some(edges) = graph.edges.get(&state) {
            for (&base, support) in edges {
                if support.len() < options.min_transition_support {
                    continue;
                }
                let next = ((state << 2) | base as u128) & bit_mask(options.local_k);
                if seen.contains(&next) {
                    continue;
                }
                let mut next_sequence = sequence.clone();
                next_sequence.push(decode_base(base));
                let mut next_seen = seen.clone();
                next_seen.insert(next);
                stack.push((next, next_sequence, next_seen));
            }
        }
    }
    Ok(bridges.into_iter().collect())
}

#[cfg(test)]
fn certify_bridge(
    left: &[u8],
    right: &[u8],
    bridge: &[u8],
    pair_ids: &BTreeSet<PairId>,
    pairs: &HashMap<PairId, ReadPair>,
    options: LocalRepairOptions,
) -> Certificate {
    certify_bridge_with_graph(left, right, bridge, pair_ids, pairs, options, None)
}

fn certify_bridge_with_graph(
    left: &[u8],
    right: &[u8],
    bridge: &[u8],
    pair_ids: &BTreeSet<PairId>,
    pairs: &HashMap<PairId, ReadPair>,
    options: LocalRepairOptions,
    graph_placement: Option<&GraphPlacementContext<'_>>,
) -> Certificate {
    let k = options.primary_k;
    let mut assembled = left.to_vec();
    assembled.extend_from_slice(&bridge[k..]);
    let right_start = assembled.len() - k;
    assembled.extend_from_slice(&right[k..]);
    let bridge_start = left.len() - k;
    let transition_count = bridge.len() - k;
    let mut transition_support = vec![BTreeSet::new(); transition_count];
    let mut physical_fragments = BTreeSet::new();
    let mut geometry_fragments = BTreeSet::new();
    let mut fully_placed_pairs = BTreeSet::new();
    let mut graph_extended_fragments = 0;
    let mut graph_placement_states = 0;
    let mut accepted_ids = BTreeSet::new();
    let mut start_bins = BTreeSet::new();
    let mut quality_sum = 0_u64;
    let mut quality_bases = 0_usize;
    let mut ambiguous_fragment = false;
    let mut ambiguous_read_placement = false;
    let mut placement_budget_exceeded = false;
    let mut carrier_anchor_rejections = 0_usize;
    for &id in pair_ids {
        let pair = &pairs[&id];
        let mut placements = Vec::new();
        for (upstream, downstream) in
            normalized_views(pair, options.revcomp_left, options.revcomp_right)
        {
            let up_placement = place_read_against_patch(
                &assembled,
                &upstream.seq,
                (left.len() - 2 * k, left.len()),
                (right_start, right_start + 2 * k),
                graph_placement,
                options,
                &mut graph_placement_states,
            );
            let down_placement = place_read_against_patch(
                &assembled,
                &downstream.seq,
                (left.len() - 2 * k, left.len()),
                (right_start, right_start + 2 * k),
                graph_placement,
                options,
                &mut graph_placement_states,
            );
            ambiguous_read_placement |= matches!(up_placement, PlacementOutcome::Ambiguous)
                || matches!(down_placement, PlacementOutcome::Ambiguous);
            placement_budget_exceeded |= matches!(up_placement, PlacementOutcome::BudgetExceeded)
                || matches!(down_placement, PlacementOutcome::BudgetExceeded);
            let (PlacementOutcome::Unique(up_placement), PlacementOutcome::Unique(down_placement)) =
                (up_placement, down_placement)
            else {
                continue;
            };
            fully_placed_pairs.insert(id);
            let up_start = up_placement.start;
            let down_start = down_placement.start;
            let up_end = up_start + upstream.seq.len() as i64;
            let down_end = down_start + downstream.seq.len() as i64;
            if up_start >= down_start
                || up_end > down_end
                || down_end - up_start > options.max_fragment_bases as i64
                || up_start + k as i64 > left.len() as i64
                || down_end < (right_start + k) as i64
            {
                continue;
            }
            geometry_fragments.insert((up_start, down_end));
            let (Some(up_quality), Some(down_quality)) = (&upstream.qual, &downstream.qual) else {
                continue;
            };
            if !quality_passes(up_quality, options.min_mean_quality)
                || !quality_passes(down_quality, options.min_mean_quality)
                || up_quality.len() != upstream.seq.len()
                || down_quality.len() != downstream.seq.len()
            {
                continue;
            }
            let left_anchor = (left.len() - 2 * k, left.len());
            let right_anchor = (right_start, right_start + 2 * k);
            if ![(&upstream, up_start), (&downstream, down_start)]
                .iter()
                .any(|(read, start)| {
                    covers_anchor_with_quality(read, *start, left_anchor, options.min_mean_quality)
                })
                || ![(&upstream, up_start), (&downstream, down_start)]
                    .iter()
                    .any(|(read, start)| {
                        covers_anchor_with_quality(
                            read,
                            *start,
                            right_anchor,
                            options.min_mean_quality,
                        )
                    })
            {
                carrier_anchor_rejections += 1;
                continue;
            }
            placements.push((
                up_start,
                down_start,
                upstream,
                downstream,
                up_placement.extended || down_placement.extended,
            ));
        }
        if placements.len() > 1 {
            ambiguous_fragment = true;
            continue;
        }
        let Some((up_start, down_start, upstream, downstream, graph_extended)) = placements.pop()
        else {
            continue;
        };
        // PCR/optical duplicates with different pair IDs do not add evidence.
        let fragment = (up_start, down_start + downstream.seq.len() as i64);
        if !physical_fragments.insert(fragment) {
            continue;
        }
        accepted_ids.insert(id);
        graph_extended_fragments += usize::from(graph_extended);
        start_bins.insert(up_start.div_euclid(options.start_bin_width as i64));
        for (start, read) in [(up_start, upstream), (down_start, downstream)] {
            let quality = read.qual.unwrap();
            for offset in 0..read.seq.len().saturating_sub(k) {
                let position = start + offset as i64;
                if position >= bridge_start as i64
                    && position < (bridge_start + transition_count) as i64
                    && transition_quality_passes(
                        &quality[offset..offset + k + 1],
                        options.min_mean_quality,
                    )
                {
                    transition_support[position as usize - bridge_start].insert(fragment);
                }
            }
            quality_sum += quality
                .iter()
                .map(|value| value.saturating_sub(33).min(60) as u64)
                .sum::<u64>();
            quality_bases += quality.len();
        }
    }
    let pair_support = physical_fragments.len();
    let min_transition_support = transition_support
        .iter()
        .map(BTreeSet::len)
        .min()
        .unwrap_or(0);
    let reason = if placement_budget_exceeded {
        "read_graph_placement_budget_exceeded"
    } else if ambiguous_read_placement {
        "ambiguous_read_graph_placement"
    } else if ambiguous_fragment {
        "ambiguous_fragment_orientation"
    } else if pair_support < options.min_pair_support
        && geometry_fragments.len() >= options.min_pair_support
        && carrier_anchor_rejections > 0
    {
        "insufficient_unique_flank_fragment_support"
    } else if pair_support < options.min_pair_support {
        "insufficient_independent_spanning_fragments"
    } else if start_bins.len() < options.min_start_bins {
        "insufficient_independent_start_bins"
    } else if min_transition_support < options.min_transition_support {
        "unsupported_or_low_quality_novel_transition"
    } else {
        "certified"
    };
    Certificate {
        pair_ids: accepted_ids,
        pair_support,
        start_bins: start_bins.len(),
        min_transition_support,
        mean_quality: quality_sum as f32 / quality_bases.max(1) as f32,
        reason,
        carrier_anchor_rejections,
        fully_placed_pairs: fully_placed_pairs.len(),
        geometry_fragments: geometry_fragments.len(),
        graph_extended_fragments,
        graph_placement_states,
    }
}

fn normalized_views(
    pair: &ReadPair,
    revcomp_left: bool,
    _revcomp_right: bool,
) -> [(Record, Record); 2] {
    let left = directed_record(&pair.left, revcomp_left);
    // Match primary paired threading and the established FR fragment contract:
    // right is the raw reverse-strand mate. The count/correction right flag
    // must not reverse it a second time when forming a physical fragment view.
    let right = directed_record(&pair.right, false);
    [
        (left.clone(), directed_record(&right, true)),
        (right, directed_record(&left, true)),
    ]
}

fn directed_record(record: &Record, reverse: bool) -> Record {
    let mut result = record.clone();
    if reverse {
        result.seq = reverse_complement_sequence(&result.seq);
        if let Some(quality) = &mut result.qual {
            quality.reverse();
        }
    }
    result
}

fn place_read_against_patch(
    sequence: &[u8],
    read: &[u8],
    left_anchor: (usize, usize),
    right_anchor: (usize, usize),
    graph_placement: Option<&GraphPlacementContext<'_>>,
    options: LocalRepairOptions,
    graph_states: &mut usize,
) -> PlacementOutcome {
    // Inward fragment geometry already makes such a mate impossible. Check
    // it before scanning anchors or walking an unusually large raw record.
    if read.is_empty() || read.len() > options.max_fragment_bases {
        return PlacementOutcome::Missing;
    }
    let mut position = None;
    for (start, window) in sequence.windows(read.len()).enumerate() {
        if window == read {
            if position.is_some() {
                return PlacementOutcome::Ambiguous;
            }
            position = Some(ReadPlacement {
                start: start as i64,
                extended: false,
            });
        }
    }
    let Some(graph_context) = graph_placement else {
        return position.map_or(PlacementOutcome::Missing, PlacementOutcome::Unique);
    };
    // A full actual unique flank fixes the signed read coordinate. A mate
    // extending outside the bounded linear context must still explain every
    // outside base by an exact, unique existing-graph walk. No mismatches or
    // hypothetical extension bases can supply a fragment vote.
    let mut candidate_starts = BTreeSet::new();
    for (start, end) in [left_anchor, right_anchor] {
        let anchor = &sequence[start..end];
        for (offset, window) in read.windows(anchor.len()).enumerate() {
            if window == anchor {
                candidate_starts.insert(start as i64 - offset as i64);
            }
        }
    }
    for start in candidate_starts {
        let end = start + read.len() as i64;
        if start >= 0 && end <= sequence.len() as i64 {
            continue; // Already checked all completely contained positions.
        }
        let overlap_start = start.max(0) as usize;
        let overlap_end = end.min(sequence.len() as i64) as usize;
        if overlap_start >= overlap_end {
            continue;
        }
        let read_overlap_start = (overlap_start as i64 - start) as usize;
        if read[read_overlap_start..read_overlap_start + overlap_end - overlap_start]
            != sequence[overlap_start..overlap_end]
        {
            continue;
        }
        let prefix_outcome = if start < 0 {
            exact_graph_extension(
                graph_context.graph,
                graph_context.left_before,
                &read[..(-start) as usize],
                true,
                options,
                graph_states,
            )
        } else {
            WalkOutcome::Unique
        };
        if prefix_outcome == WalkOutcome::Missing {
            continue;
        }
        if prefix_outcome == WalkOutcome::BudgetExceeded {
            return PlacementOutcome::BudgetExceeded;
        }
        let suffix_outcome = if end > sequence.len() as i64 {
            exact_graph_extension(
                graph_context.graph,
                graph_context.right_after,
                &read[(sequence.len() as i64 - start) as usize..],
                false,
                options,
                graph_states,
            )
        } else {
            WalkOutcome::Unique
        };
        if suffix_outcome == WalkOutcome::Missing {
            continue;
        }
        if suffix_outcome == WalkOutcome::BudgetExceeded {
            return PlacementOutcome::BudgetExceeded;
        }
        if prefix_outcome == WalkOutcome::Ambiguous || suffix_outcome == WalkOutcome::Ambiguous {
            return PlacementOutcome::Ambiguous;
        }
        if position.is_some() {
            return PlacementOutcome::Ambiguous;
        }
        position = Some(ReadPlacement {
            start,
            extended: true,
        });
    }
    position.map_or(PlacementOutcome::Missing, PlacementOutcome::Unique)
}

fn exact_graph_extension(
    graph: &UnitigGraph,
    boundary: GraphBoundary,
    read: &[u8],
    backward: bool,
    options: LocalRepairOptions,
    states: &mut usize,
) -> WalkOutcome {
    if read.is_empty() {
        return WalkOutcome::Unique;
    }
    if *states >= options.max_local_walk_states {
        return WalkOutcome::BudgetExceeded;
    }
    *states += 1;
    let mut stack = vec![(boundary.unitig, boundary.offset, 0_usize)];
    let mut complete_paths = 0;
    while let Some((unitig, cursor, consumed)) = stack.pop() {
        let len = graph.store.unitigs[unitig.id].len;
        let remaining = read.len() - consumed;
        let available = if backward { cursor } else { len - cursor };
        let take = remaining.min(available);
        let interval = if backward {
            cursor - take..cursor
        } else {
            cursor..cursor + take
        };
        let sequence = graph
            .store
            .sequence_range(unitig.id, unitig.forward, interval)
            .expect("existing graph read interval must fit its unitig");
        let expected = if backward {
            &read[remaining - take..remaining]
        } else {
            &read[consumed..consumed + take]
        };
        if sequence != expected {
            continue;
        }
        let consumed = consumed + take;
        if consumed == read.len() {
            complete_paths += 1;
            if complete_paths == 2 {
                return WalkOutcome::Ambiguous;
            }
            continue;
        }
        let adjacent = if backward {
            graph.predecessors(unitig)
        } else {
            graph.successors(unitig)
        };
        for &next in adjacent {
            // Count states before scheduling them, so an enormous fan-out
            // cannot grow the pending stack past the shared certificate cap.
            if *states >= options.max_local_walk_states {
                return WalkOutcome::BudgetExceeded;
            }
            *states += 1;
            let cursor = if backward {
                graph.store.unitigs[next.id]
                    .len
                    .saturating_sub(options.primary_k)
            } else {
                options.primary_k
            };
            stack.push((next, cursor, consumed));
        }
    }
    if complete_paths == 1 {
        WalkOutcome::Unique
    } else {
        WalkOutcome::Missing
    }
}

fn quality_passes(quality: &[u8], minimum: u8) -> bool {
    !quality.is_empty()
        && quality
            .iter()
            .map(|value| value.saturating_sub(33).min(60) as u64)
            .sum::<u64>()
            >= minimum as u64 * quality.len() as u64
}

fn transition_quality_passes(quality: &[u8], minimum: u8) -> bool {
    !quality.is_empty() && quality.iter().all(|&value| phred(value) >= minimum)
}

fn phred(value: u8) -> u8 {
    value.saturating_sub(33).min(60)
}

fn covers_anchor_with_quality(
    read: &Record,
    start: i64,
    anchor: (usize, usize),
    minimum: u8,
) -> bool {
    if start > anchor.0 as i64 || start + (read.seq.len() as i64) < anchor.1 as i64 {
        return false;
    }
    read.qual.as_ref().is_some_and(|quality| {
        quality
            .get((anchor.0 as i64 - start) as usize..(anchor.1 as i64 - start) as usize)
            .is_some_and(|values| values.iter().all(|&value| phred(value) >= minimum))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use mintx_cdbg::{spectrum_from_counts, BidirectedGraph, GraphOptions, ObservedEdgeIndex};
    use mintx_store::{ClosedSyncmerConfig, StoreBuilder, StoreConfig};
    use std::path::PathBuf;

    fn options() -> LocalRepairOptions {
        LocalRepairOptions {
            primary_k: 11,
            local_k: 9,
            max_context_bases: 250,
            max_bridge_bases: 80,
            max_fragment_bases: 250,
            max_candidate_pairs: 100,
            max_candidate_pages: 100,
            max_total_candidate_pair_refs: 1_000,
            max_total_candidate_bytes: 128 * 1024 * 1024,
            max_seed_posting_scan_entries: 64_000,
            max_local_nodes: 10_000,
            max_local_walk_states: 10_000,
            max_targets: 8,
            min_pair_support: 3,
            min_transition_support: 2,
            min_start_bins: 2,
            start_bin_width: 16,
            min_mean_quality: 30,
            revcomp_left: false,
            revcomp_right: false,
        }
    }

    fn sequence() -> Vec<u8> {
        let mut state = 27_u64;
        (0..250)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                decode_base((state >> 62) as u8)
            })
            .collect()
    }

    fn graph_for_flanks(full: &[u8]) -> UnitigGraph {
        graph_for_sequences(&[&full[..100], &full[120..]])
    }

    fn graph_for_sequences(sequences: &[&[u8]]) -> UnitigGraph {
        let k = options().primary_k;
        let counts = sequences
            .iter()
            .flat_map(|sequence| sequence.windows(k).map(|window| (window, 5)))
            .collect::<Vec<_>>();
        let mut graph = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, k),
            k,
            GraphOptions::default(),
        )
        .unwrap();
        let mut observed = ObservedEdgeIndex::new(&graph).unwrap();
        for sequence in sequences {
            observed.ingest(sequence);
        }
        graph.retain_observed_edges(&observed.into_masks());
        UnitigGraph::build(&graph).unwrap()
    }

    fn branched_graph_for_flanks(full: &[u8]) -> UnitigGraph {
        let k = options().primary_k;
        let mut forbidden = full
            .windows(k)
            .map(|window| mintx_kmer::canonical_bits(encode_kmer(window).unwrap(), k).bits)
            .collect::<HashSet<_>>();
        let mut state = 93_u64;
        let mut branch = |prefix: &[u8], suffix: &[u8]| {
            (0..10_000)
                .find_map(|_| {
                    let mut sequence = prefix.to_vec();
                    sequence.extend((0..40).map(|_| {
                        state = state
                            .wrapping_mul(6_364_136_223_846_793_005)
                            .wrapping_add(1);
                        decode_base((state >> 62) as u8)
                    }));
                    sequence.extend_from_slice(suffix);
                    let mut seen = HashSet::new();
                    let last = sequence.len() - k;
                    let valid = sequence.windows(k).enumerate().all(|(offset, window)| {
                        let key = mintx_kmer::canonical_bits(encode_kmer(window).unwrap(), k).bits;
                        let intended_endpoint = (offset == 0 && !prefix.is_empty())
                            || (offset == last && !suffix.is_empty());
                        seen.insert(key) && (intended_endpoint || !forbidden.contains(&key))
                    });
                    if valid {
                        forbidden.extend(seen);
                        Some(sequence)
                    } else {
                        None
                    }
                })
                .expect("fixture should find a noncolliding graph branch")
        };
        // The fork shortens the left context to 50..100. The merge shortens
        // the incoming right context to 120..181; ordinary mates extend
        // through the retained graph on both sides of this bounded core.
        let left_branch = branch(&full[50..50 + k], &[]);
        let right_branch = branch(&[], &full[170..170 + k]);
        graph_for_sequences(&[&full[..100], &full[120..], &left_branch, &right_branch])
    }

    fn unitig_for_sequence(graph: &UnitigGraph, sequence: &[u8]) -> OrientedUnitig {
        (0..graph.store.len())
            .flat_map(|id| [true, false].map(move |forward| OrientedUnitig { id, forward }))
            .find(|unitig| graph.store.sequence(unitig.id, unitig.forward) == sequence)
            .unwrap_or_else(|| {
                panic!(
                    "fixture unitig is missing: {}",
                    String::from_utf8_lossy(sequence)
                )
            })
    }

    fn pair(full: &[u8], id: u64, start: usize) -> ReadPair {
        ReadPair {
            pair_id: PairId(id),
            left: Record {
                id: format!("pair{id}/1"),
                seq: full[start..start + 100].to_vec(),
                qual: Some(vec![b'I'; 100]),
            },
            right: Record {
                id: format!("pair{id}/2"),
                seq: reverse_complement_sequence(&full[start + 70..start + 170]),
                qual: Some(vec![b'I'; 100]),
            },
        }
    }

    fn store_for_pairs(name: &str, pairs: &[ReadPair]) -> (PathBuf, PairStore) {
        let root =
            std::env::temp_dir().join(format!("mintx-local-repair-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&root);
        let mut builder = StoreBuilder::create(
            &root,
            StoreConfig {
                seeds: ClosedSyncmerConfig { k: 7, s: 3 },
                page_target_bytes: 4096,
                max_read_len: 250,
                max_record_id_len: 64,
                max_sort_records: 16,
                merge_fan_in: 2,
                io_buffer_bytes: 4096,
            },
        )
        .unwrap();
        for pair in pairs {
            builder.push_records(&pair.left, &pair.right).unwrap();
        }
        builder.finish().unwrap();
        let store = PairStore::open(&root).unwrap();
        (root, store)
    }

    #[test]
    fn missing_internal_interval_is_repaired_in_graph_and_read_threading() {
        let full = sequence();
        let mut graph = graph_for_flanks(&full);
        let placements = PlacementIndex::build(&graph, options().primary_k);
        let raw_pairs = [pair(&full, 0, 8), pair(&full, 1, 24), pair(&full, 2, 40)];
        let (root, mut store) = store_for_pairs("positive", &raw_pairs);
        let (rows, patches, stats) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        assert_eq!(patches.len(), 1, "{rows:?}");
        assert_eq!(stats.certified_bridges, 1);
        assert_eq!(patches[0].pair_support, 3);
        assert!(patches[0].min_transition_support >= 2);
        let (_, right_flag_patches, _) = audit_terminal_bridges(
            &graph,
            &placements,
            &mut store,
            LocalRepairOptions {
                revcomp_right: true,
                ..options()
            },
        )
        .unwrap();
        assert_eq!(right_flag_patches.len(), patches.len());
        assert_eq!(right_flag_patches[0].from, patches[0].from);
        assert_eq!(right_flag_patches[0].to, patches[0].to);
        assert_eq!(right_flag_patches[0].sequence, patches[0].sequence);
        assert_eq!(right_flag_patches[0].pair_support, patches[0].pair_support);
        let original_count = graph.store.len();
        let mut uncertified = patches.clone();
        uncertified[0].pair_support = 2;
        assert!(apply_terminal_bridges(&mut graph, options().primary_k, &uncertified).is_err());
        assert_eq!(graph.store.len(), original_count);
        assert_eq!(
            apply_terminal_bridges(&mut graph, options().primary_k, &patches).unwrap(),
            1
        );
        assert_eq!(graph.store.len(), original_count + 1);
        let bridge = OrientedUnitig {
            id: original_count,
            forward: true,
        };
        let reconstructed = graph
            .materialize_path(
                &[patches[0].from, bridge, patches[0].to],
                options().primary_k,
            )
            .unwrap();
        assert!(reconstructed == full || reconstructed == reverse_complement_sequence(&full));
        let updated = PlacementIndex::build(&graph, options().primary_k);
        let threaded = updated.thread(&full[70..170], &graph);
        assert!(threaded.iter().any(|unitig| unitig.id == bridge.id));
        assert!(threaded.len() >= 3);
        assert!(stats.decoded_pages <= store.page_count() as usize);
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn mates_extending_beyond_linear_context_use_exact_existing_graph_paths() {
        let full = sequence();
        let mut graph = branched_graph_for_flanks(&full);
        let placements = PlacementIndex::build(&graph, options().primary_k);
        let raw_pairs = [pair(&full, 0, 8), pair(&full, 1, 24), pair(&full, 2, 40)];
        let pairs = raw_pairs
            .iter()
            .cloned()
            .map(|pair| (pair.pair_id, pair))
            .collect::<HashMap<_, _>>();
        let ids = pairs.keys().copied().collect();
        let linear = certify_bridge(
            &full[50..100],
            &full[120..181],
            &full[89..131],
            &ids,
            &pairs,
            options(),
        );
        assert_eq!(linear.pair_support, 0);
        assert_eq!(linear.fully_placed_pairs, 0);
        let (root, mut store) = store_for_pairs("graph-extension-positive", &raw_pairs);
        let (rows, patches, _) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        assert_eq!(patches.len(), 1, "{rows:?}");
        let certified = rows.iter().find(|row| row.status == "certified").unwrap();
        assert_eq!(certified.local_candidate_pairs, 3);
        assert_eq!(certified.fully_placed_pairs, 3);
        assert_eq!(certified.geometry_fragments, 3);
        assert_eq!(certified.graph_extended_fragments, 3);
        assert_eq!(certified.pair_support, 3);
        assert!(certified.min_transition_support >= 2);
        assert!(certified.start_bins >= 2);
        assert!(certified.graph_placement_states > 0);
        assert!(certified.graph_placement_states <= options().max_local_walk_states);
        // A context cap may begin inside a unitig. Its retained coordinates
        // must still extend reads through exact forward and reverse paths.
        let (trimmed_rows, trimmed_patches, _) = audit_terminal_bridges(
            &graph,
            &placements,
            &mut store,
            LocalRepairOptions {
                max_context_bases: 2 * options().primary_k,
                ..options()
            },
        )
        .unwrap();
        assert_eq!(trimmed_patches.len(), 1, "{trimmed_rows:?}");
        assert_eq!(trimmed_patches[0].pair_support, 3);
        assert_eq!(trimmed_patches[0].sequence, patches[0].sequence);
        let old_len = graph.store.len();
        assert_eq!(
            apply_terminal_bridges(&mut graph, options().primary_k, &patches).unwrap(),
            1
        );
        let updated = PlacementIndex::build(&graph, options().primary_k);
        for raw_pair in raw_pairs {
            let threaded = updated.thread(&raw_pair.left.seq, &graph);
            assert!(threaded.iter().any(|unitig| unitig.id == old_len));
        }
        let mut tsv = Vec::new();
        write_local_repair_rows(&mut tsv, &rows, true).unwrap();
        let tsv = String::from_utf8(tsv).unwrap();
        assert!(tsv.contains("# schema_version=2"));
        assert!(tsv.contains("local_candidate_pairs\tfully_placed_pairs\tgeometry_fragments"));
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn graph_extensions_reject_unexplained_raw_bases_and_deduplicate_signed_endpoints() {
        let full = sequence();
        let graph = branched_graph_for_flanks(&full);
        let placements = PlacementIndex::build(&graph, options().primary_k);
        let mut raw_pairs = [pair(&full, 0, 8), pair(&full, 1, 24), pair(&full, 2, 40)];
        // The anchor and gap remain exact. The first base is outside the
        // bounded context and must be explained by the existing graph too.
        raw_pairs[0].left.seq[0] = if raw_pairs[0].left.seq[0] == b'A' {
            b'C'
        } else {
            b'A'
        };
        let (root, mut store) = store_for_pairs("graph-extension-mismatch", &raw_pairs);
        let (rows, patches, _) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        assert!(patches.is_empty(), "{rows:?}");
        assert!(
            rows.iter().any(|row| {
                row.local_candidate_pairs == 3
                    && row.fully_placed_pairs == 2
                    && row.pair_support == 2
                    && row.graph_extended_fragments == 2
                    && row.reason == "insufficient_independent_spanning_fragments"
            }),
            "{rows:?}"
        );
        std::fs::remove_dir_all(root).unwrap();

        let mut duplicates = [pair(&full, 0, 8), pair(&full, 1, 8), pair(&full, 2, 8)];
        duplicates[2].left.seq.truncate(95);
        duplicates[2].left.qual.as_mut().unwrap().truncate(95);
        duplicates[2].right.seq.truncate(90);
        duplicates[2].right.qual.as_mut().unwrap().truncate(90);
        let (root, mut store) = store_for_pairs("graph-extension-duplicates", &duplicates);
        let (rows, patches, _) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        assert!(patches.is_empty(), "{rows:?}");
        assert!(
            rows.iter().any(|row| {
                row.local_candidate_pairs == 3
                    && row.fully_placed_pairs == 3
                    && row.geometry_fragments == 1
                    && row.pair_support == 1
                    && row.graph_extended_fragments == 1
            }),
            "{rows:?}"
        );
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn graph_read_walk_budget_is_shared_and_cannot_certify_a_partial_search() {
        let full = sequence();
        let graph = branched_graph_for_flanks(&full);
        let graph_context = GraphPlacementContext {
            graph: &graph,
            left_before: GraphBoundary {
                unitig: unitig_for_sequence(&graph, &full[50..100]),
                offset: 0,
            },
            right_after: GraphBoundary {
                unitig: unitig_for_sequence(&graph, &full[120..181]),
                offset: 61,
            },
        };
        let pairs = [pair(&full, 0, 8), pair(&full, 1, 24), pair(&full, 2, 40)]
            .into_iter()
            .map(|pair| (pair.pair_id, pair))
            .collect::<HashMap<_, _>>();
        let ids = pairs.keys().copied().collect();
        let certificate = certify_bridge_with_graph(
            &full[50..100],
            &full[120..181],
            &full[89..131],
            &ids,
            &pairs,
            LocalRepairOptions {
                max_local_walk_states: 1,
                ..options()
            },
            Some(&graph_context),
        );
        assert_eq!(certificate.reason, "read_graph_placement_budget_exceeded");
        assert_eq!(certificate.graph_placement_states, 1);
        assert_eq!(certificate.pair_support, 0);
    }

    #[test]
    fn duplicate_fragment_ids_do_not_certify_missing_connection() {
        let full = sequence();
        let graph = graph_for_flanks(&full);
        let placements = PlacementIndex::build(&graph, options().primary_k);
        let mut raw_pairs = [
            pair(&full, 0, 8),
            pair(&full, 1, 8),
            pair(&full, 2, 8),
            pair(&full, 3, 8),
        ];
        // Trimming one duplicate changes read lengths but preserves both
        // physical fragment endpoints, so it still contributes no new vote.
        raw_pairs[3].left.seq.truncate(80);
        raw_pairs[3].left.qual.as_mut().unwrap().truncate(80);
        raw_pairs[3].right.seq.truncate(90);
        raw_pairs[3].right.qual.as_mut().unwrap().truncate(90);
        let (root, mut store) = store_for_pairs("duplicates", &raw_pairs);
        let (rows, patches, _) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        assert!(patches.is_empty());
        assert!(
            rows.iter()
                .any(|row| row.reason == "insufficient_independent_spanning_fragments"),
            "{rows:?}"
        );
        assert!(rows.iter().any(|row| row.pair_support == 1), "{rows:?}");
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn competing_paralog_path_is_explicitly_ambiguous() {
        let full = sequence();
        let mut alternate = full.clone();
        alternate[108] = if alternate[108] == b'A' { b'C' } else { b'A' };
        let graph = graph_for_flanks(&full);
        let placements = PlacementIndex::build(&graph, options().primary_k);
        let raw_pairs = [
            pair(&full, 0, 8),
            pair(&full, 1, 24),
            pair(&full, 2, 40),
            pair(&alternate, 3, 8),
            pair(&alternate, 4, 24),
            pair(&alternate, 5, 40),
        ];
        let (root, mut store) = store_for_pairs("paralog", &raw_pairs);
        let (rows, patches, stats) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        assert!(patches.is_empty());
        assert!(stats.ambiguous_regions > 0);
        assert!(
            rows.iter()
                .any(|row| row.reason == "competing_two_sided_paths"),
            "{rows:?}"
        );
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn query_budget_failures_and_missing_quality_remain_unresolved() {
        let full = sequence();
        let graph = graph_for_flanks(&full);
        let placements = PlacementIndex::build(&graph, options().primary_k);
        let mut raw_pairs = [pair(&full, 0, 8), pair(&full, 1, 24), pair(&full, 2, 40)];
        for pair in &mut raw_pairs {
            pair.left.qual = None;
            pair.right.qual = None;
        }
        let (root, mut store) = store_for_pairs("quality", &raw_pairs);
        let (_, patches, _) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        assert!(patches.is_empty());
        let (rows, patches, stats) = audit_terminal_bridges(
            &graph,
            &placements,
            &mut store,
            LocalRepairOptions {
                max_candidate_pairs: 1,
                ..options()
            },
        )
        .unwrap();
        assert!(patches.is_empty());
        assert!(stats.budget_exceeded_regions > 0);
        assert!(rows
            .iter()
            .any(|row| row.reason == "anchor_query_budget_exceeded"));
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn rotating_internal_low_quality_bases_cannot_certify_a_primary_transition() {
        let full = sequence();
        let starts = [(0, 8, 101), (1, 24, 105), (2, 40, 109)];
        for revcomp_left in [false, true] {
            for revcomp_right in [false, true] {
                let mut pairs = starts
                    .iter()
                    .map(|&(id, start, _)| {
                        let mut value = pair(&full, id, start);
                        if revcomp_left {
                            value.left.reverse_complement_in_place();
                        }
                        (value.pair_id, value)
                    })
                    .collect::<HashMap<_, _>>();
                let ids = pairs.keys().copied().collect::<BTreeSet<_>>();
                let options = LocalRepairOptions {
                    revcomp_left,
                    revcomp_right,
                    ..options()
                };
                let baseline = certify_bridge(
                    &full[..100],
                    &full[120..],
                    &full[89..131],
                    &ids,
                    &pairs,
                    options,
                );
                assert_eq!(baseline.reason, "certified");
                assert_eq!(baseline.pair_support, 3);
                assert_eq!(baseline.min_transition_support, 3);
                for &(id, start, bad) in &starts {
                    let value = pairs.get_mut(&PairId(id)).unwrap();
                    if (start..start + 100).contains(&bad) {
                        let offset = if revcomp_left {
                            99 - (bad - start)
                        } else {
                            bad - start
                        };
                        value.left.qual.as_mut().unwrap()[offset] = b'!';
                    }
                    let down_start = start + 70;
                    if (down_start..down_start + 100).contains(&bad) {
                        value.right.qual.as_mut().unwrap()[99 - (bad - down_start)] = b'!';
                    }
                }
                let certificate = certify_bridge(
                    &full[..100],
                    &full[120..],
                    &full[89..131],
                    &ids,
                    &pairs,
                    options,
                );
                // Both actual flanks retain Q40 and every read mean exceeds
                // Q30. All three independent FRs still span the bridge. In
                // primary word [99,111), however, each physical fragment has
                // a different internal Q0 base and no all-high-quality mate.
                assert_eq!(certificate.pair_support, 3);
                assert_eq!(certificate.start_bins, 3);
                assert_eq!(certificate.min_transition_support, 0);
                assert_eq!(
                    certificate.reason,
                    "unsupported_or_low_quality_novel_transition"
                );
                let local = build_local_graph(&ids, &pairs, options).unwrap();
                let from = encode_kmer(&full[101..110]).unwrap();
                let base = mintx_kmer::encode_base(full[110]).unwrap();
                assert_eq!(
                    local
                        .edges
                        .get(&from)
                        .and_then(|outgoing| outgoing.get(&base))
                        .map_or(0, BTreeSet::len),
                    0
                );
            }
        }
    }

    #[test]
    fn local_transition_requires_all_base_qualities_in_both_raw_directions() {
        let full = sequence();
        let word = &full[101..111];
        for kind in ["internal_low", "missing", "short", "threshold"] {
            let mut quality = vec![b'?'; word.len()]; // exactly Q30
            if kind == "internal_low" {
                quality[4] = b'!';
            }
            if kind == "short" {
                quality.pop();
            }
            let mut reversed = quality.clone();
            reversed.reverse();
            let value = ReadPair {
                pair_id: PairId(0),
                left: Record {
                    id: "q/1".into(),
                    seq: word.to_vec(),
                    qual: (kind != "missing").then_some(quality),
                },
                right: Record {
                    id: "q/2".into(),
                    seq: reverse_complement_sequence(word),
                    qual: (kind != "missing").then_some(reversed),
                },
            };
            let ids = BTreeSet::from([value.pair_id]);
            let pairs = HashMap::from([(value.pair_id, value)]);
            let local = build_local_graph(&ids, &pairs, options()).unwrap();
            if kind == "threshold" {
                assert_eq!(local.edges.len(), 2);
                assert!(local
                    .edges
                    .values()
                    .all(|outgoing| { outgoing.values().all(|support| support.len() == 1) }));
            // overlapping mates still own one physical pair ID
            } else {
                assert!(
                    local.edges.is_empty(),
                    "{kind} must not propose a directed edge"
                );
            }
        }
    }

    #[test]
    fn low_quality_critical_bridge_base_cannot_borrow_high_read_mean_quality() {
        let full = sequence();
        let raw_pairs = [pair(&full, 0, 8), pair(&full, 1, 24), pair(&full, 2, 40)];
        let mut pairs = raw_pairs
            .into_iter()
            .map(|pair| (pair.pair_id, pair))
            .collect::<HashMap<_, _>>();
        for (id, start) in [(PairId(0), 8), (PairId(1), 24), (PairId(2), 40)] {
            let pair = pairs.get_mut(&id).unwrap();
            if (start..start + 100).contains(&108) {
                pair.left.qual.as_mut().unwrap()[108 - start] = b'!';
            }
            let down_start = start + 70;
            if (down_start..down_start + 100).contains(&108) {
                pair.right.qual.as_mut().unwrap()[99 - (108 - down_start)] = b'!';
            }
        }
        let ids = pairs.keys().copied().collect::<BTreeSet<_>>();
        let certificate = certify_bridge(
            &full[..100],
            &full[120..],
            &full[89..131],
            &ids,
            &pairs,
            options(),
        );
        assert_eq!(certificate.pair_support, 3);
        assert_eq!(certificate.min_transition_support, 0);
        assert_eq!(
            certificate.reason,
            "unsupported_or_low_quality_novel_transition"
        );
        let local = build_local_graph(&ids, &pairs, options()).unwrap();
        assert!(local.low_quality_windows > 0);
        assert!(
            enumerate_bridges(&local, &full[..100], &full[120..], options())
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn exact_local_mates_must_directly_cover_both_unique_flanks() {
        let full = sequence();
        let mut pairs = HashMap::new();
        for (id, start, down_start) in [(0, 4, 90), (1, 20, 106), (2, 36, 122)] {
            let mut pair = pair(&full, id, start);
            pair.left.seq = full[start..start + 70].to_vec();
            pair.left.qual = Some(vec![b'I'; 70]);
            pair.right.seq = reverse_complement_sequence(&full[down_start..down_start + 70]);
            pair.right.qual = Some(vec![b'I'; 70]);
            pairs.insert(pair.pair_id, pair);
        }
        let ids = pairs.keys().copied().collect();
        let certificate = certify_bridge(
            &full[..100],
            &full[120..],
            &full[89..131],
            &ids,
            &pairs,
            options(),
        );
        assert_eq!(certificate.pair_support, 0);
        assert_eq!(certificate.carrier_anchor_rejections, 3);
        assert_eq!(
            certificate.reason,
            "insufficient_unique_flank_fragment_support"
        );
    }

    #[test]
    fn byte_and_posting_budgets_fail_explicitly_before_large_decode() {
        let full = sequence();
        let graph = graph_for_flanks(&full);
        let placements = PlacementIndex::build(&graph, options().primary_k);
        let raw_pairs = [pair(&full, 0, 8), pair(&full, 1, 24), pair(&full, 2, 40)];
        let (root, mut store) = store_for_pairs("budgets", &raw_pairs);
        let (rows, patches, stats) = audit_terminal_bridges(
            &graph,
            &placements,
            &mut store,
            LocalRepairOptions {
                max_seed_posting_scan_entries: 1,
                ..options()
            },
        )
        .unwrap();
        assert!(patches.is_empty());
        assert!(stats.budget_exceeded_regions > 0);
        assert!(rows
            .iter()
            .any(|row| row.reason == "anchor_posting_scan_budget_exceeded"));
        let error = audit_terminal_bridges(
            &graph,
            &placements,
            &mut store,
            LocalRepairOptions {
                max_total_candidate_bytes: 1,
                ..options()
            },
        )
        .unwrap_err();
        assert!(error
            .to_string()
            .contains("raw page payload byte budget exceeded"));
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn acyclic_same_component_shortcut_is_labeled_as_scope_exclusion() {
        let full = sequence();
        let k = options().primary_k;
        let flank_keys = [&full[..100], &full[120..]]
            .iter()
            .flat_map(|sequence| sequence.windows(k))
            .map(|window| mintx_kmer::canonical_bits(encode_kmer(window).unwrap(), k).bits)
            .collect::<HashSet<_>>();
        let mut state = 91_u64;
        // Keep only the intended fork and merge. Accidental shared internal
        // k-mers would shorten the contexts and test a different topology.
        let connector = (0..10_000)
            .find_map(|_| {
                let mut sequence = full[50..50 + k].to_vec();
                sequence.extend((0..40).map(|_| {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1);
                    decode_base((state >> 62) as u8)
                }));
                sequence.extend_from_slice(&full[200..200 + k]);
                let mut seen = HashSet::new();
                let last = sequence.len() - k;
                sequence
                    .windows(k)
                    .enumerate()
                    .all(|(offset, window)| {
                        let key = mintx_kmer::canonical_bits(encode_kmer(window).unwrap(), k).bits;
                        seen.insert(key)
                            && (offset == 0 || offset == last || !flank_keys.contains(&key))
                    })
                    .then_some(sequence)
            })
            .expect("fixture search should find a nonrepetitive connector");
        let sequences = [&full[..100], &full[120..], connector.as_slice()];
        let counts = sequences
            .iter()
            .flat_map(|sequence| sequence.windows(k).map(|window| (window, 5)))
            .collect::<Vec<_>>();
        let mut dbg = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, k),
            k,
            GraphOptions::default(),
        )
        .unwrap();
        let mut observed = ObservedEdgeIndex::new(&dbg).unwrap();
        for sequence in sequences {
            observed.ingest(sequence);
        }
        dbg.retain_observed_edges(&observed.into_masks());
        let graph = UnitigGraph::build(&dbg).unwrap();
        let placements = PlacementIndex::build(&graph, k);
        let mut raw_pairs = Vec::new();
        for (id, start) in [(0, 52), (1, 60), (2, 68)] {
            raw_pairs.push(ReadPair {
                pair_id: PairId(id),
                left: Record {
                    id: format!("pair{id}/1"),
                    seq: full[start..start + 80].to_vec(),
                    qual: Some(vec![b'I'; 80]),
                },
                right: Record {
                    id: format!("pair{id}/2"),
                    seq: reverse_complement_sequence(&full[start + 50..start + 130]),
                    qual: Some(vec![b'I'; 80]),
                },
            });
        }
        let (root, mut store) = store_for_pairs("shortcut", &raw_pairs);
        let (rows, patches, _) =
            audit_terminal_bridges(&graph, &placements, &mut store, options()).unwrap();
        let row = rows
            .iter()
            .find(|row| row.reason == "acyclic_same_component_scope_excluded")
            .unwrap_or_else(|| panic!("true shortcut must be distinguished from a directed cycle: rows={rows:?}; graph={:?}",
                (0..graph.store.len()).map(|id| (id, String::from_utf8_lossy(&graph.store.sequence(id, true)).into_owned(),
                    graph.successors(OrientedUnitig { id, forward: true }).to_vec(),
                    graph.successors(OrientedUnitig { id, forward: false }).to_vec())).collect::<Vec<_>>()));
        assert!(row.pair_support >= 3, "{rows:?}");
        assert_eq!(
            graph_reaches_limited(&graph, row.to.unwrap(), row.from, 10_000),
            Some(false)
        );
        assert!(patches.is_empty(), "{rows:?}");
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn multiple_supported_alleles_stop_at_two_paths_without_pair_set_expansion() {
        let full = sequence();
        let alternatives = b"ACGT"
            .iter()
            .copied()
            .filter(|&base| base != full[108])
            .take(2)
            .collect::<Vec<_>>();
        let mut pairs = HashMap::new();
        for (allele, base) in [full[108], alternatives[0], alternatives[1]]
            .into_iter()
            .enumerate()
        {
            let mut sequence = full.clone();
            sequence[108] = base;
            for (fragment, start) in [8, 24, 40].into_iter().enumerate() {
                let id = (allele * 3 + fragment) as u64;
                pairs.insert(PairId(id), pair(&sequence, id, start));
            }
        }
        let ids = pairs.keys().copied().collect();
        let graph = build_local_graph(&ids, &pairs, options()).unwrap();
        let paths = enumerate_bridges(&graph, &full[..100], &full[120..], options()).unwrap();
        assert_eq!(paths.len(), 2);
        assert_ne!(paths[0], paths[1]);
    }
}
