use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;

use anyhow::{bail, Result};
use mintx_cdbg::{OrientedUnitig, UnitigGraph};
use mintx_evidence::PlacementIndex;
use mintx_io::Record;
use mintx_kmer::{for_each_canonical_kmer, reverse_complement_sequence};
use mintx_store::{
    closed_syncmer_seeds, ClosedSyncmerConfig, MatchMode, PairId, PairStore, QueryOutcome,
    ReadPair, SeedKey,
};

pub(crate) const ACTIVE_REGION_SCHEMA_VERSION: u32 = 1;

#[derive(Debug, Clone, Copy)]
pub(crate) struct ActiveRegionOptions {
    pub primary_k: usize,
    pub seed_config: ClosedSyncmerConfig,
    pub max_context_bases: usize,
    pub max_fragment_bases: usize,
    pub max_extension_bases: usize,
    pub max_candidate_pairs: usize,
    pub max_candidate_pages: usize,
    pub max_total_candidate_pair_refs: usize,
    pub min_pair_support: usize,
    pub min_start_bins: usize,
    pub start_bin_width: usize,
    pub min_dominance: f64,
    pub min_mean_quality: u8,
    pub revcomp_left: bool,
    pub revcomp_right: bool,
}

#[derive(Debug, Default, Clone, Copy)]
pub(crate) struct ActiveRegionStats {
    pub terminal_regions: usize,
    pub queried_regions: usize,
    pub candidate_pairs: usize,
    pub candidate_pages: usize,
    pub exact_outward_pairs: usize,
    pub proper_mate_pairs: usize,
    pub ambiguous_pairs: usize,
    pub witnessed_regions: usize,
    pub certified_regions: usize,
}

#[derive(Debug, Clone)]
pub(crate) struct ActiveRegionRow {
    region_id: usize,
    unitig: OrientedUnitig,
    context_bases: usize,
    anchor_bases: usize,
    query_seed_count: usize,
    candidate_pairs: usize,
    candidate_pages: usize,
    exact_outward_pairs: usize,
    proper_mate_pairs: usize,
    ambiguous_pairs: usize,
    distinct_start_bins: usize,
    best_patch_support: usize,
    second_patch_support: usize,
    consensus: Vec<u8>,
    graph_mappable_extension_kmers: usize,
    quality_tested: bool,
    status: &'static str,
    reason: String,
}

#[derive(Debug, Clone)]
pub(crate) struct ActiveRegionPatch {
    pub unitig: OrientedUnitig,
    pub extension: Vec<u8>,
    pub pair_support: usize,
}

#[derive(Debug)]
struct TerminalContext {
    region_id: usize,
    end: OrientedUnitig,
    path: Vec<OrientedUnitig>,
    sequence: Vec<u8>,
}

#[derive(Debug, Clone)]
struct DirectedRead {
    seq: Vec<u8>,
    qual: Option<Vec<u8>>,
}

#[derive(Debug)]
struct DirectedPair {
    upstream: DirectedRead,
    downstream: DirectedRead,
}

#[derive(Debug, Clone)]
struct RegionWitness {
    region_id: usize,
    pair_id: PairId,
    start_bin: usize,
    extension: Vec<u8>,
    quality_tested: bool,
}

#[derive(Debug, Default)]
struct PairInspection {
    exact_outward: bool,
    ambiguous: bool,
    witness: Option<RegionWitness>,
}

#[derive(Debug)]
struct ViewInspection {
    exact_outward: bool,
    witness: Option<RegionWitness>,
}

pub(crate) fn audit_terminal_regions(
    graph: &UnitigGraph,
    placements: &PlacementIndex,
    store: &mut PairStore,
    options: ActiveRegionOptions,
) -> Result<(
    Vec<ActiveRegionRow>,
    Vec<ActiveRegionPatch>,
    ActiveRegionStats,
)> {
    let contexts = oriented_terminal_contexts(
        graph,
        options.primary_k,
        options.max_context_bases.max(options.max_fragment_bases),
    )?;
    let anchor_bases = (2 * options.primary_k)
        .max(2 * options.seed_config.k)
        .min(options.max_context_bases.max(options.max_fragment_bases));
    let mut rows = Vec::with_capacity(contexts.len());
    let mut witnesses = Vec::<RegionWitness>::new();
    let mut stats = ActiveRegionStats {
        terminal_regions: contexts.len(),
        ..ActiveRegionStats::default()
    };
    let region_query_seeds = contexts
        .iter()
        .map(|context| {
            if context.sequence.len() < anchor_bases {
                Vec::new()
            } else {
                terminal_query_seeds(
                    &context.sequence[context.sequence.len() - anchor_bases..],
                    options.seed_config,
                )
            }
        })
        .collect::<Vec<_>>();
    let all_query_seeds = region_query_seeds
        .iter()
        .flatten()
        .copied()
        .collect::<Vec<_>>();
    store.prefetch_seed_entries(&all_query_seeds)?;

    // First resolve all bounded postings, then invert the relation so each raw
    // read page is decoded only once across the complete terminal audit.
    let mut page_requests = BTreeMap::new();
    let mut queued_candidate_pairs = 0_usize;

    for (context, query_seeds) in contexts.iter().zip(&region_query_seeds) {
        let row_index = rows.len();
        debug_assert_eq!(context.region_id, row_index);
        let mut row = ActiveRegionRow {
            region_id: context.region_id,
            unitig: context.end,
            context_bases: context.sequence.len(),
            anchor_bases,
            query_seed_count: 0,
            candidate_pairs: 0,
            candidate_pages: 0,
            exact_outward_pairs: 0,
            proper_mate_pairs: 0,
            ambiguous_pairs: 0,
            distinct_start_bins: 0,
            best_patch_support: 0,
            second_patch_support: 0,
            consensus: Vec::new(),
            graph_mappable_extension_kmers: 0,
            quality_tested: false,
            status: "unresolved",
            reason: String::new(),
        };
        if context.sequence.len() < anchor_bases {
            row.reason = "insufficient_terminal_context".to_string();
            rows.push(row);
            continue;
        }
        row.query_seed_count = query_seeds.len();
        if query_seeds.len() < 2 {
            row.reason = "insufficient_distinct_syncmers".to_string();
            rows.push(row);
            continue;
        }

        stats.queried_regions += 1;
        let query = match store.query_seeds_limited(
            query_seeds,
            MatchMode::All,
            options.max_candidate_pairs,
            options.max_candidate_pages,
        )? {
            QueryOutcome::Complete(query) => query,
            QueryOutcome::LimitExceeded => {
                row.reason = "query_budget_exceeded".to_string();
                rows.push(row);
                continue;
            }
        };
        row.candidate_pairs = query.pair_ids.len();
        row.candidate_pages = query.pages.len();
        stats.candidate_pairs = stats.candidate_pairs.saturating_add(row.candidate_pairs);
        stats.candidate_pages = stats.candidate_pages.saturating_add(row.candidate_pages);
        let next_queued = queued_candidate_pairs
            .checked_add(query.pair_ids.len())
            .ok_or_else(|| {
                anyhow::anyhow!("active-region candidate association count overflows")
            })?;
        if next_queued > options.max_total_candidate_pair_refs {
            bail!(
                "active-region candidate association budget exceeded: {next_queued} > {}",
                options.max_total_candidate_pair_refs
            );
        }
        queued_candidate_pairs = next_queued;
        for page_hit in query.pages {
            page_requests
                .entry(page_hit.page_id)
                .or_insert_with(Vec::new)
                .extend(
                    page_hit
                        .pair_ids
                        .into_iter()
                        .map(|pair_id| (row_index, pair_id)),
                );
        }
        rows.push(row);
    }

    // Page IDs are traversed in ascending order and every page is released
    // before the next is read. Peak raw-read memory therefore remains one page.
    for (page_id, requests) in page_requests {
        let page = store.read_page(page_id)?;
        for (region_index, pair_id) in requests {
            let context = &contexts[region_index];
            let anchor = &context.sequence[context.sequence.len() - anchor_bases..];
            let offset = usize::try_from(pair_id.get() - page.first_pair_id.get())
                .expect("validated store page offset must fit usize");
            let pair = page
                .pairs
                .get(offset)
                .expect("validated query pair must be present in its page");
            let inspection = inspect_pair(pair, context, graph, placements, anchor, options);
            let row = &mut rows[region_index];
            if inspection.exact_outward {
                row.exact_outward_pairs += 1;
            }
            if inspection.ambiguous {
                row.ambiguous_pairs += 1;
            }
            if let Some(witness) = inspection.witness {
                witnesses.push(witness);
            }
        }
    }

    // A fragment that appears to continue multiple graph termini cannot vote
    // for any of them. This catches repeats and orientation-symmetric traps.
    let mut pair_regions = HashMap::<PairId, BTreeSet<usize>>::new();
    for witness in &witnesses {
        pair_regions
            .entry(witness.pair_id)
            .or_default()
            .insert(witness.region_id);
    }
    let cross_region_ambiguous = pair_regions
        .iter()
        .filter_map(|(&pair, regions)| (regions.len() > 1).then_some(pair))
        .collect::<HashSet<_>>();
    for witness in &witnesses {
        if cross_region_ambiguous.contains(&witness.pair_id) {
            rows[witness.region_id].ambiguous_pairs += 1;
        }
    }
    witnesses.retain(|witness| !cross_region_ambiguous.contains(&witness.pair_id));

    let mut by_region = vec![Vec::<RegionWitness>::new(); rows.len()];
    for witness in witnesses {
        by_region[witness.region_id].push(witness);
    }
    for (row, region_witnesses) in rows.iter_mut().zip(by_region.iter()) {
        row.proper_mate_pairs = region_witnesses.len();
        finalize_row(row, region_witnesses, placements, options);
    }

    stats.exact_outward_pairs = rows.iter().map(|row| row.exact_outward_pairs).sum();
    stats.proper_mate_pairs = rows.iter().map(|row| row.proper_mate_pairs).sum();
    stats.ambiguous_pairs = rows.iter().map(|row| row.ambiguous_pairs).sum();
    stats.witnessed_regions = rows.iter().filter(|row| row.proper_mate_pairs > 0).count();
    stats.certified_regions = rows
        .iter()
        .filter(|row| row.status == "certified_active")
        .count();
    let patches = rows
        .iter()
        .filter(|row| row.status == "certified_active")
        .map(|row| ActiveRegionPatch {
            unitig: row.unitig,
            extension: row.consensus.clone(),
            pair_support: row.best_patch_support,
        })
        .collect();
    Ok((rows, patches, stats))
}

pub(crate) fn write_active_region_rows(
    mut writer: impl Write,
    rows: &[ActiveRegionRow],
    patch_application_enabled: bool,
) -> Result<()> {
    writeln!(writer, "# schema_version={ACTIVE_REGION_SCHEMA_VERSION}")?;
    writeln!(writer, "# audit_mode=observational")?;
    writeln!(
        writer,
        "# patch_application_enabled={patch_application_enabled}"
    )?;
    writeln!(
        writer,
        "# assembly_semantics_changed={}",
        if patch_application_enabled {
            "see_run_report"
        } else {
            "false"
        }
    )?;
    writeln!(
        writer,
        "# scope=post_weak_tip_post_observed_edge_primary_unitig_graph"
    )?;
    writeln!(
        writer,
        "region_id\tunitig_id\torientation\tcontext_bases\tanchor_bases\tquery_seed_count\tcandidate_pairs\tcandidate_pages\texact_outward_pairs\tproper_mate_pairs\tambiguous_pairs\tdistinct_start_bins\tbest_patch_support\tsecond_patch_support\tconsensus_bases\tconsensus_sequence\tgraph_mappable_extension_kmers\tquality_tested\tstatus\treason"
    )?;
    for row in rows {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.region_id,
            row.unitig.id,
            if row.unitig.forward { "+" } else { "-" },
            row.context_bases,
            row.anchor_bases,
            row.query_seed_count,
            row.candidate_pairs,
            row.candidate_pages,
            row.exact_outward_pairs,
            row.proper_mate_pairs,
            row.ambiguous_pairs,
            row.distinct_start_bins,
            row.best_patch_support,
            row.second_patch_support,
            row.consensus.len(),
            String::from_utf8_lossy(&row.consensus),
            row.graph_mappable_extension_kmers,
            row.quality_tested,
            row.status,
            row.reason,
        )?;
    }
    Ok(())
}

fn oriented_terminal_contexts(
    graph: &UnitigGraph,
    k: usize,
    max_bases: usize,
) -> Result<Vec<TerminalContext>> {
    let mut contexts = Vec::new();
    for id in 0..graph.store.len() {
        for forward in [true, false] {
            let end = OrientedUnitig { id, forward };
            if !graph.successors(end).is_empty() {
                continue;
            }
            let mut path = vec![end];
            let mut seen = HashSet::from([end]);
            let mut current = end;
            let mut sequence_bases = graph.store.unitigs[id].len;
            while sequence_bases < max_bases {
                let [predecessor] = graph.predecessors(current) else {
                    break;
                };
                if graph.successors(*predecessor) != [current] || !seen.insert(*predecessor) {
                    break;
                }
                path.insert(0, *predecessor);
                sequence_bases = sequence_bases
                    .saturating_add(graph.store.unitigs[predecessor.id].len.saturating_sub(k));
                current = *predecessor;
            }
            let mut sequence = graph.materialize_path(&path, k)?;
            if sequence.len() > max_bases {
                sequence.drain(..sequence.len() - max_bases);
            }
            contexts.push(TerminalContext {
                region_id: 0,
                end,
                path,
                sequence,
            });
        }
    }
    contexts.sort_unstable_by_key(|context| (context.end.id, !context.end.forward));
    for (region_id, context) in contexts.iter_mut().enumerate() {
        context.region_id = region_id;
    }
    Ok(contexts)
}

fn terminal_query_seeds(anchor: &[u8], config: ClosedSyncmerConfig) -> Vec<SeedKey> {
    let mut ordered = Vec::new();
    let mut seen = HashSet::new();
    for occurrence in closed_syncmer_seeds(anchor, config) {
        if seen.insert(occurrence.key) {
            ordered.push(occurrence.key);
        }
    }
    match ordered.len() {
        0 | 1 => ordered,
        _ => {
            let last = *ordered.last().unwrap();
            vec![ordered[0], last]
        }
    }
}

fn inspect_pair(
    pair: &ReadPair,
    context: &TerminalContext,
    graph: &UnitigGraph,
    placements: &PlacementIndex,
    anchor: &[u8],
    options: ActiveRegionOptions,
) -> PairInspection {
    let mut exact_outward = false;
    let mut witnesses = Vec::new();
    for directed in normalized_pair_views(pair, options.revcomp_left, options.revcomp_right) {
        let observation = inspect_view(
            pair.pair_id,
            directed,
            context,
            graph,
            placements,
            anchor,
            options,
        );
        exact_outward |= observation.exact_outward;
        if let Some(witness) = observation.witness {
            witnesses.push(witness);
        }
    }
    match witnesses.len() {
        0 => PairInspection {
            exact_outward,
            ..PairInspection::default()
        },
        1 => PairInspection {
            exact_outward,
            witness: witnesses.pop(),
            ..PairInspection::default()
        },
        _ => PairInspection {
            exact_outward,
            ambiguous: true,
            witness: None,
        },
    }
}

fn inspect_view(
    pair_id: PairId,
    directed: DirectedPair,
    context: &TerminalContext,
    graph: &UnitigGraph,
    placements: &PlacementIndex,
    anchor: &[u8],
    options: ActiveRegionOptions,
) -> ViewInspection {
    let Some(anchor_position) = unique_outward_anchor(&directed.downstream.seq, anchor) else {
        return ViewInspection {
            exact_outward: false,
            witness: None,
        };
    };
    let boundary = anchor_position + anchor.len();
    let full_extension = &directed.downstream.seq[boundary..];
    if full_extension.len() < options.primary_k
        || full_extension.iter().any(|base| !b"ACGT".contains(base))
    {
        return ViewInspection {
            exact_outward: false,
            witness: None,
        };
    }

    let threaded = placements.thread_with_offsets(&directed.downstream.seq, graph);
    let terminal_len = graph.store.unitigs[context.end.id].len;
    if threaded.path.last() != Some(&context.end)
        || threaded.last_unitig_offset + options.primary_k != terminal_len
        || threaded.last_read_offset + options.primary_k != boundary
    {
        return ViewInspection {
            exact_outward: false,
            witness: None,
        };
    }
    let exact_outward = true;

    let mate_anchor_bases = (2 * options.primary_k).min(directed.upstream.seq.len());
    let Some(upstream_position) =
        anchored_read_start(&context.sequence, &directed.upstream.seq, mate_anchor_bases)
    else {
        return ViewInspection {
            exact_outward,
            witness: None,
        };
    };
    let anchor_start = context.sequence.len() - anchor.len();
    if upstream_position + directed.upstream.seq.len() > anchor_start {
        return ViewInspection {
            exact_outward,
            witness: None,
        };
    }
    let upstream_path = placements.thread(&directed.upstream.seq, graph);
    if upstream_path.is_empty() || !is_contiguous_subpath(&context.path, &upstream_path) {
        return ViewInspection {
            exact_outward,
            witness: None,
        };
    }

    let fragment_span = context
        .sequence
        .len()
        .saturating_sub(upstream_position)
        .saturating_add(full_extension.len());
    let minimum_span = directed
        .upstream
        .seq
        .len()
        .max(directed.downstream.seq.len())
        .saturating_add(options.primary_k);
    if fragment_span < minimum_span || fragment_span > options.max_fragment_bases {
        return ViewInspection {
            exact_outward,
            witness: None,
        };
    }

    let extension_len = full_extension.len().min(options.max_extension_bases);
    let extension = full_extension[..extension_len].to_vec();
    let quality_tested = if let Some(quality) = &directed.downstream.qual {
        let quality = &quality[boundary..boundary + extension_len];
        let mean = quality
            .iter()
            .map(|value| value.saturating_sub(33).min(60) as u64)
            .sum::<u64>() as f64
            / quality.len().max(1) as f64;
        if mean < options.min_mean_quality as f64 {
            return ViewInspection {
                exact_outward,
                witness: None,
            };
        }
        true
    } else {
        false
    };
    ViewInspection {
        exact_outward,
        witness: Some(RegionWitness {
            region_id: context.region_id,
            pair_id,
            start_bin: upstream_position / options.start_bin_width.max(1),
            extension,
            quality_tested,
        }),
    }
}

fn normalized_pair_views(
    pair: &ReadPair,
    revcomp_left: bool,
    _revcomp_right: bool,
) -> [DirectedPair; 2] {
    let left = directed_record(&pair.left, revcomp_left);
    // Match primary paired evidence: raw mate 2 is normalized to inward-facing
    // fragment orientation here, independently of its counting/correction flag.
    // Applying that flag first would reverse-complement raw FR mate 2 twice.
    let right = directed_record(&pair.right, false);
    let reverse_left = reverse_directed_read(&left);
    let reverse_right = reverse_directed_read(&right);
    [
        DirectedPair {
            upstream: left.clone(),
            downstream: reverse_right,
        },
        DirectedPair {
            upstream: right,
            downstream: reverse_left,
        },
    ]
}

fn directed_record(record: &Record, reverse: bool) -> DirectedRead {
    let read = DirectedRead {
        seq: record.seq.clone(),
        qual: record.qual.clone(),
    };
    if reverse {
        reverse_directed_read(&read)
    } else {
        read
    }
}

fn reverse_directed_read(read: &DirectedRead) -> DirectedRead {
    let mut qual = read.qual.clone();
    if let Some(quality) = &mut qual {
        quality.reverse();
    }
    DirectedRead {
        seq: reverse_complement_sequence(&read.seq),
        qual,
    }
}

fn unique_outward_anchor(read: &[u8], anchor: &[u8]) -> Option<usize> {
    if anchor.is_empty() || read.len() <= anchor.len() {
        return None;
    }
    let mut found = None;
    for (position, window) in read.windows(anchor.len()).enumerate() {
        if window == anchor && position + anchor.len() < read.len() {
            if found.is_some() {
                return None;
            }
            found = Some(position);
        }
    }
    found
}

fn unique_subslice(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || haystack.len() < needle.len() {
        return None;
    }
    let mut found = None;
    for (position, window) in haystack.windows(needle.len()).enumerate() {
        if window == needle {
            if found.is_some() {
                return None;
            }
            found = Some(position);
        }
    }
    found
}

/// Place an error-bearing read from any exact anchor while requiring every
/// independently observed anchor to agree on one read-to-context diagonal.
fn anchored_read_start(context: &[u8], read: &[u8], anchor_bases: usize) -> Option<usize> {
    if anchor_bases == 0 || read.len() < anchor_bases || context.len() < anchor_bases {
        return None;
    }
    let step = (anchor_bases / 2).max(1);
    let mut start = None;
    let mut read_offset = 0_usize;
    loop {
        let anchor = &read[read_offset..read_offset + anchor_bases];
        if let Some(context_offset) = unique_subslice(context, anchor) {
            let candidate = context_offset.checked_sub(read_offset)?;
            if start.is_some_and(|observed| observed != candidate) {
                return None;
            }
            start = Some(candidate);
        }
        if read_offset + anchor_bases == read.len() {
            break;
        }
        read_offset = (read_offset + step).min(read.len() - anchor_bases);
    }
    start
}

fn is_contiguous_subpath(path: &[OrientedUnitig], candidate: &[OrientedUnitig]) -> bool {
    !candidate.is_empty()
        && path
            .windows(candidate.len())
            .any(|window| window == candidate)
}

fn finalize_row(
    row: &mut ActiveRegionRow,
    witnesses: &[RegionWitness],
    placements: &PlacementIndex,
    options: ActiveRegionOptions,
) {
    if witnesses.is_empty() {
        if row.reason.is_empty() {
            row.reason = if row.exact_outward_pairs > 0 {
                "outward_reads_lack_certified_mate_geometry_or_quality"
            } else {
                "no_exact_outward_read"
            }
            .to_string();
        }
        return;
    }

    let mut patches = BTreeMap::<Vec<u8>, Vec<&RegionWitness>>::new();
    for witness in witnesses {
        let prefix = witness.extension[..options.primary_k].to_vec();
        patches.entry(prefix).or_default().push(witness);
    }
    let mut ranked = patches.into_iter().collect::<Vec<_>>();
    ranked.sort_by(|left, right| {
        right
            .1
            .len()
            .cmp(&left.1.len())
            .then_with(|| left.0.cmp(&right.0))
    });
    let Some((_, best)) = ranked.first() else {
        return;
    };
    row.best_patch_support = best.len();
    row.second_patch_support = ranked.get(1).map(|entry| entry.1.len()).unwrap_or(0);
    row.distinct_start_bins = best
        .iter()
        .map(|witness| witness.start_bin)
        .collect::<BTreeSet<_>>()
        .len();
    row.consensus = consensus_extension(best, options);
    row.quality_tested = best.iter().all(|witness| witness.quality_tested);
    row.graph_mappable_extension_kmers =
        graph_mappable_kmers(&row.consensus, placements, options.primary_k);

    let mut reasons = Vec::new();
    if row.best_patch_support < options.min_pair_support {
        reasons.push("insufficient_pair_support");
    }
    if row.distinct_start_bins < options.min_start_bins {
        reasons.push("insufficient_independent_start_bins");
    }
    if row.consensus.len() < options.primary_k {
        reasons.push("short_or_ambiguous_consensus");
    }
    if row.second_patch_support > 1
        || (row.second_patch_support > 0
            && row.best_patch_support as f64 / (row.second_patch_support as f64)
                < options.min_dominance)
    {
        reasons.push("competing_patch");
    }
    if row.graph_mappable_extension_kmers > 0 {
        reasons.push("extension_maps_to_existing_graph");
    }
    if low_complexity(&row.consensus, options.primary_k) {
        reasons.push("low_complexity_extension");
    }
    if !row.quality_tested {
        reasons.push("quality_unavailable");
    }
    if reasons.is_empty() {
        row.status = "certified_active";
        row.reason = "unique_exact_pair_supported_continuation".to_string();
    } else {
        row.status = "witnessed_uncertified";
        row.reason = reasons.join(",");
    }
}

fn consensus_extension(witnesses: &[&RegionWitness], options: ActiveRegionOptions) -> Vec<u8> {
    let mut active = witnesses.to_vec();
    let mut consensus = Vec::new();
    for position in 0..options.max_extension_bases {
        let mut counts = [0_usize; 4];
        for witness in &active {
            if let Some(&base) = witness.extension.get(position) {
                if let Some(index) = base_index(base) {
                    counts[index] += 1;
                }
            }
        }
        let mut ranked = (0..4).collect::<Vec<_>>();
        ranked.sort_unstable_by_key(|&index| (std::cmp::Reverse(counts[index]), index));
        let best = ranked[0];
        let second = counts[ranked[1]];
        if counts[best] < options.min_pair_support
            || (second > 0 && counts[best] as f64 / (second as f64) < options.min_dominance)
        {
            break;
        }
        let base = b"ACGT"[best];
        consensus.push(base);
        active.retain(|witness| witness.extension.get(position) == Some(&base));
    }
    consensus
}

fn graph_mappable_kmers(sequence: &[u8], placements: &PlacementIndex, k: usize) -> usize {
    let mut keys = HashSet::new();
    for_each_canonical_kmer(sequence, k, |_, canonical| {
        if placements.contains_canonical_kmer(canonical.bits) {
            keys.insert(canonical.bits);
        }
    });
    keys.len()
}

fn low_complexity(sequence: &[u8], k: usize) -> bool {
    let prefix = &sequence[..sequence.len().min(k)];
    if prefix.is_empty() {
        return true;
    }
    let mut counts = [0_usize; 4];
    let mut longest_run = 1_usize;
    let mut run = 1_usize;
    for (index, &base) in prefix.iter().enumerate() {
        let Some(base_index) = base_index(base) else {
            return true;
        };
        counts[base_index] += 1;
        if index > 0 && prefix[index - 1] == base {
            run += 1;
            longest_run = longest_run.max(run);
        } else {
            run = 1;
        }
    }
    counts.into_iter().max().unwrap_or(0) * 5 >= prefix.len() * 4 || longest_run * 2 >= prefix.len()
}

fn base_index(base: u8) -> Option<usize> {
    match base {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mintx_cdbg::{
        spectrum_from_counts, BidirectedGraph, GraphOptions, ObservedEdgeIndex, UnitigGraph,
    };
    use mintx_store::{StoreBuilder, StoreConfig};

    fn record(id: &str, seq: &[u8], qual: &[u8]) -> Record {
        Record {
            id: id.to_string(),
            seq: seq.to_vec(),
            qual: Some(qual.to_vec()),
        }
    }

    #[test]
    fn pair_normalization_reverses_sequence_and_quality_together() {
        let pair = ReadPair {
            pair_id: PairId(7),
            left: record("p/1", b"AACG", &[1, 2, 3, 4]),
            right: record("p/2", b"TTGC", &[5, 6, 7, 8]),
        };
        for revcomp_right in [false, true] {
            let views = normalized_pair_views(&pair, false, revcomp_right);
            assert_eq!(views[0].upstream.seq, b"AACG");
            assert_eq!(views[0].upstream.qual.as_deref(), Some(&[1, 2, 3, 4][..]));
            assert_eq!(views[0].downstream.seq, b"GCAA");
            assert_eq!(views[0].downstream.qual.as_deref(), Some(&[8, 7, 6, 5][..]));
            assert_eq!(views[1].upstream.seq, b"TTGC");
            assert_eq!(views[1].upstream.qual.as_deref(), Some(&[5, 6, 7, 8][..]));
            assert_eq!(views[1].downstream.seq, b"CGTT");
            assert_eq!(views[1].downstream.qual.as_deref(), Some(&[4, 3, 2, 1][..]));
        }
    }

    #[test]
    fn explicit_left_reverse_complement_is_applied_once() {
        let pair = ReadPair {
            pair_id: PairId(0),
            left: record("p/1", b"CGTT", &[4, 3, 2, 1]),
            right: record("p/2", b"TTGC", &[5, 6, 7, 8]),
        };
        for revcomp_right in [false, true] {
            let views = normalized_pair_views(&pair, true, revcomp_right);
            assert_eq!(views[0].upstream.seq, b"AACG");
            assert_eq!(views[0].upstream.qual.as_deref(), Some(&[1, 2, 3, 4][..]));
            assert_eq!(views[0].downstream.seq, b"GCAA");
            assert_eq!(views[0].downstream.qual.as_deref(), Some(&[8, 7, 6, 5][..]));
            assert_eq!(views[1].upstream.seq, b"TTGC");
            assert_eq!(views[1].upstream.qual.as_deref(), Some(&[5, 6, 7, 8][..]));
            assert_eq!(views[1].downstream.seq, b"CGTT");
            assert_eq!(views[1].downstream.qual.as_deref(), Some(&[4, 3, 2, 1][..]));
        }
    }

    #[test]
    fn outward_anchor_must_be_unique_and_have_an_overhang() {
        assert_eq!(unique_outward_anchor(b"TTTAACCGGG", b"AACC"), Some(3));
        assert_eq!(unique_outward_anchor(b"TTTAACC", b"AACC"), None);
        assert_eq!(unique_outward_anchor(b"AACCGGGAACCT", b"AACC"), None);
    }

    #[test]
    fn upstream_anchor_tolerates_errors_outside_one_exact_diagonal() {
        let context = b"TTTACGTCAGGATCCGTAACCGGTTAAA";
        let mut read = context[3..23].to_vec();
        read[5] = b'T';
        assert_eq!(anchored_read_start(context, &read, 8), Some(3));
        assert_eq!(anchored_read_start(context, b"CCCCCCCCCCCC", 8), None);
    }

    #[test]
    fn low_complexity_rejects_poly_and_long_homopolymers() {
        assert!(low_complexity(b"AAAAAAAAAA", 10));
        assert!(low_complexity(b"AAAAAACGTA", 10));
        assert!(!low_complexity(b"ACGTTGCAAC", 10));
    }

    #[test]
    fn exact_fr_fragments_certify_a_missing_terminal_extension() {
        let root = std::env::temp_dir().join(format!(
            "mintx-active-region-positive-{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();

        let k = 7;
        let seed_config = ClosedSyncmerConfig { k: 7, s: 3 };
        let mut state = 19_u64;
        let full = (0..10_000)
            .find_map(|_| {
                let mut sequence = Vec::with_capacity(104);
                for _ in 0..104 {
                    state = state
                        .wrapping_mul(6_364_136_223_846_793_005)
                        .wrapping_add(1);
                    sequence.push(b"ACGT"[((state >> 62) & 3) as usize]);
                }
                let prefix = &sequence[..90];
                let extension = &sequence[90..104];
                let canonical = |window: &[u8]| {
                    let bits = mintx_kmer::encode_kmer(window).unwrap();
                    mintx_kmer::canonical_bits(bits, window.len()).bits
                };
                let primary = prefix.windows(k).map(canonical).collect::<HashSet<_>>();
                let predecessor_unique = prefix
                    .windows(k - 1)
                    .map(canonical)
                    .collect::<HashSet<_>>()
                    .len()
                    == prefix.len() - (k - 1) + 1;
                let extension_is_novel = extension
                    .windows(k)
                    .map(canonical)
                    .all(|key| !primary.contains(&key));
                let anchor_has_two_seeds =
                    terminal_query_seeds(&prefix[prefix.len() - 2 * k..], seed_config).len() == 2;
                (primary.len() == prefix.len() - k + 1
                    && predecessor_unique
                    && extension_is_novel
                    && anchor_has_two_seeds
                    && !low_complexity(extension, k))
                .then_some(sequence)
            })
            .expect("deterministic search should find a nonrepetitive fixture");
        let prefix = &full[..90];
        let extension = &full[90..104];
        let counts = prefix
            .windows(k)
            .map(|window| (window, 5))
            .collect::<Vec<_>>();
        let mut dbg = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, k),
            k,
            GraphOptions::default(),
        )
        .unwrap();
        let mut observed = ObservedEdgeIndex::new(&dbg).unwrap();
        observed.ingest(prefix);
        dbg.retain_observed_edges(&observed.into_masks());
        let graph = UnitigGraph::build(&dbg).unwrap();
        let placements = PlacementIndex::build(&graph, k);

        let store_path = root.join("store");
        let mut builder = StoreBuilder::create(
            &store_path,
            StoreConfig {
                seeds: seed_config,
                page_target_bytes: 32 * 1024,
                max_read_len: 128,
                max_record_id_len: 64,
                max_sort_records: 2,
                merge_fan_in: 2,
                io_buffer_bytes: 4096,
            },
        )
        .unwrap();
        let left_revcomp_store_path = root.join("left-revcomp-store");
        let mut left_revcomp_builder =
            StoreBuilder::create(&left_revcomp_store_path, builder.config().clone()).unwrap();
        let mut downstream = prefix[prefix.len() - 2 * k..].to_vec();
        downstream.extend_from_slice(extension);
        let raw_right = reverse_complement_sequence(&downstream);
        for (pair_index, start) in [8_usize, 32, 56].into_iter().enumerate() {
            let left = Record {
                id: format!("pair{pair_index}/1"),
                seq: prefix[start..start + 20].to_vec(),
                qual: Some((0..20).map(|offset| b'I' + (offset % 5) as u8).collect()),
            };
            let right = Record {
                id: format!("pair{pair_index}/2"),
                seq: raw_right.clone(),
                qual: Some(
                    (0..raw_right.len())
                        .map(|offset| b'I' + (offset % 5) as u8)
                        .collect(),
                ),
            };
            builder.push_records(&left, &right).unwrap();
            let mut left_revcomp = left.clone();
            left_revcomp.reverse_complement_in_place();
            left_revcomp_builder
                .push_records(&left_revcomp, &right)
                .unwrap();
        }
        builder.finish().unwrap();
        left_revcomp_builder.finish().unwrap();
        let mut store = PairStore::open(&store_path).unwrap();
        let options = ActiveRegionOptions {
            primary_k: k,
            seed_config,
            max_context_bases: 140,
            max_fragment_bases: 140,
            max_extension_bases: extension.len(),
            max_candidate_pairs: 100,
            max_candidate_pages: 100,
            max_total_candidate_pair_refs: 1_000,
            min_pair_support: 3,
            min_start_bins: 2,
            start_bin_width: 16,
            min_dominance: 3.0,
            min_mean_quality: 30,
            revcomp_left: false,
            revcomp_right: false,
        };
        let (rows, patches, stats) =
            audit_terminal_regions(&graph, &placements, &mut store, options).unwrap();
        let certified = rows
            .iter()
            .find(|row| row.status == "certified_active")
            .expect("missing terminal extension should be certified");
        assert_eq!(certified.consensus, extension);
        assert_eq!(certified.best_patch_support, 3);
        assert_eq!(certified.distinct_start_bins, 3);
        assert_eq!(stats.certified_regions, 1);
        assert_eq!(patches.len(), 1);
        assert_eq!(patches[0].unitig, certified.unitig);
        assert_eq!(patches[0].extension, extension);
        let mut expected_rows = Vec::new();
        write_active_region_rows(&mut expected_rows, &rows, false).unwrap();
        let patch_values = |patches: &[ActiveRegionPatch]| {
            patches
                .iter()
                .map(|patch| (patch.unitig, patch.extension.clone(), patch.pair_support))
                .collect::<Vec<_>>()
        };
        let stats_values = |stats: ActiveRegionStats| {
            (
                stats.terminal_regions,
                stats.queried_regions,
                stats.candidate_pairs,
                stats.candidate_pages,
                stats.exact_outward_pairs,
                stats.proper_mate_pairs,
                stats.ambiguous_pairs,
                stats.witnessed_regions,
                stats.certified_regions,
            )
        };
        for (path, revcomp_left, revcomp_right) in [
            (&store_path, false, true),
            (&left_revcomp_store_path, true, false),
            (&left_revcomp_store_path, true, true),
        ] {
            let mut store = PairStore::open(path).unwrap();
            let (actual_rows, actual_patches, actual_stats) = audit_terminal_regions(
                &graph,
                &placements,
                &mut store,
                ActiveRegionOptions {
                    revcomp_left,
                    revcomp_right,
                    ..options
                },
            )
            .unwrap();
            let mut actual_tsv = Vec::new();
            write_active_region_rows(&mut actual_tsv, &actual_rows, false).unwrap();
            assert_eq!(actual_tsv, expected_rows);
            assert_eq!(patch_values(&actual_patches), patch_values(&patches));
            assert_eq!(stats_values(actual_stats), stats_values(stats));
        }
        let mut tsv = Vec::new();
        write_active_region_rows(&mut tsv, &rows, true).unwrap();
        let tsv = String::from_utf8(tsv).unwrap();
        assert!(tsv.contains("# patch_application_enabled=true"));
        assert!(tsv.contains("# assembly_semantics_changed=see_run_report"));

        let mut capped_store = PairStore::open(&store_path).unwrap();
        let error = audit_terminal_regions(
            &graph,
            &placements,
            &mut capped_store,
            ActiveRegionOptions {
                max_total_candidate_pair_refs: 2,
                ..options
            },
        )
        .unwrap_err();
        assert!(error
            .to_string()
            .contains("candidate association budget exceeded"));
        let _ = std::fs::remove_dir_all(root);
    }
}
