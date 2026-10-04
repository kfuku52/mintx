//! Observational validation of nominated sites in final candidate sequences.
//!
//! No references or competitor assemblies enter this module. A certificate is
//! local to the nominated interval, retrieved pairs, and bounded alignment
//! model; it is not a certificate for an entire transcript or transcriptome.
//! Missing support, repetitive placements and exhausted budgets never authorize
//! removing a candidate. This module does not mutate transcripts or the graph.

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::ops::Range;
use std::sync::Arc;

use anyhow::{bail, Result};
use mintx_cdbg::UnitigGraph;
use mintx_evidence::PlacementIndex;
use mintx_infer::Transcript;
use mintx_io::Record;
use mintx_kmer::for_each_canonical_kmer;
use mintx_store::{
    closed_syncmer_seeds, ClosedSyncmerConfig, MatchMode, PairStore, QueryOutcome, ReadPair,
    SeedKey,
};

pub(crate) const FRAGMENT_VALIDATION_SCHEMA_VERSION: u32 = 2;

#[derive(Debug, Clone, Copy)]
pub(crate) struct FragmentValidationOptions {
    pub primary_k: usize,
    pub flank_bases: usize,
    pub nomination_stride: usize,
    pub max_context_bases: usize,
    pub max_site_bases: usize,
    pub max_fragment_bases: usize,
    pub max_sites: usize,
    pub max_candidate_pairs: usize,
    pub max_candidate_pages: usize,
    pub max_total_candidate_pair_refs: usize,
    pub max_total_decoded_bytes: usize,
    pub max_total_context_index_bytes: usize,
    pub max_total_seed_posting_entries: usize,
    pub max_total_alignment_cells: usize,
    pub max_read_bases: usize,
    pub max_placements: usize,
    pub max_trace_alternatives: usize,
    pub max_joint_alternatives: usize,
    pub max_edit_distance: usize,
    pub min_pair_support: usize,
    pub min_transition_support: usize,
    pub min_start_bins: usize,
    pub start_bin_width: usize,
    pub min_mean_quality: u8,
    pub revcomp_left: bool,
    pub revcomp_right: bool,
}

impl Default for FragmentValidationOptions {
    fn default() -> Self {
        Self {
            primary_k: 27,
            flank_bases: 54,
            nomination_stride: 27,
            max_context_bases: 2048,
            max_site_bases: 256,
            max_fragment_bases: 700,
            max_sites: 100_000,
            max_candidate_pairs: 4096,
            max_candidate_pages: 128,
            max_total_candidate_pair_refs: 1_000_000,
            max_total_decoded_bytes: 256 * 1024 * 1024,
            max_total_context_index_bytes: 64 * 1024 * 1024,
            max_total_seed_posting_entries: 64_000_000,
            max_total_alignment_cells: 100_000_000,
            max_read_bases: 512,
            max_placements: 16,
            max_trace_alternatives: 64,
            max_joint_alternatives: 4096,
            max_edit_distance: 2,
            min_pair_support: 3,
            min_transition_support: 2,
            min_start_bins: 2,
            start_bin_width: 16,
            min_mean_quality: 30,
            revcomp_left: false,
            revcomp_right: false,
        }
    }
}

impl FragmentValidationOptions {
    fn validate(self) -> Result<()> {
        mintx_kmer::validate_k(self.primary_k)?;
        if self.flank_bases < self.primary_k
            || self.nomination_stride == 0
            || self.max_context_bases < 2 * self.flank_bases
            || self.max_site_bases == 0
            || self.max_fragment_bases == 0
            || self.max_sites == 0
            || self.max_candidate_pairs == 0
            || self.max_candidate_pages == 0
            || self.max_total_candidate_pair_refs == 0
            || self.max_total_decoded_bytes == 0
            || self.max_total_context_index_bytes == 0
            || self.max_total_seed_posting_entries == 0
            || self.max_total_alignment_cells == 0
            || self.max_read_bases == 0
            || self.max_placements == 0
            || self.max_trace_alternatives == 0
            || self.max_joint_alternatives == 0
            || self.max_edit_distance > 8
            || self.min_pair_support < 3
            || self.min_transition_support < 2
            || self.min_start_bins < 2
            || self.start_bin_width == 0
        {
            bail!("invalid final-fragment validation bounds or support thresholds");
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub(crate) struct FragmentValidationRow {
    pub site_id: usize,
    pub candidate_index: usize,
    pub start: usize,
    pub end: usize,
    pub critical_start: Option<usize>,
    pub critical_end: Option<usize>,
    pub left_flank_start: Option<usize>,
    pub right_flank_end: Option<usize>,
    pub origin: &'static str,
    pub candidate_pairs: usize,
    pub candidate_pages: usize,
    pub compatible_fragments: usize,
    pub start_bins: usize,
    pub min_transition_support: usize,
    pub ambiguous_pairs: usize,
    pub ambiguous_outside_site_pairs: usize,
    pub ambiguous_same_critical_pairs: usize,
    pub ambiguous_conflicting_pairs: usize,
    pub ambiguous_limited_pairs: usize,
    pub endpoint_ambiguous_pairs: usize,
    pub trace_ambiguous_pairs: usize,
    pub cooptimal_joint_alternatives: usize,
    pub joint_minimum_changed_pairs: usize,
    pub ambiguity_veto_resolved: bool,
    pub contradictory_fragments: usize,
    pub low_quality_pairs: usize,
    pub error_tolerant_fragments: usize,
    pub mapping_limited_pairs: usize,
    pub status: &'static str,
    pub reason: &'static str,
}

impl FragmentValidationRow {
    fn for_site(site_id: usize, site: &Site) -> Self {
        Self {
            site_id,
            candidate_index: site.candidate_index,
            start: site.start,
            end: site.end,
            critical_start: None,
            critical_end: None,
            left_flank_start: None,
            right_flank_end: None,
            origin: site.origin,
            candidate_pairs: 0,
            candidate_pages: 0,
            compatible_fragments: 0,
            start_bins: 0,
            min_transition_support: 0,
            ambiguous_pairs: 0,
            ambiguous_outside_site_pairs: 0,
            ambiguous_same_critical_pairs: 0,
            ambiguous_conflicting_pairs: 0,
            ambiguous_limited_pairs: 0,
            endpoint_ambiguous_pairs: 0,
            trace_ambiguous_pairs: 0,
            cooptimal_joint_alternatives: 0,
            joint_minimum_changed_pairs: 0,
            ambiguity_veto_resolved: false,
            contradictory_fragments: 0,
            low_quality_pairs: 0,
            error_tolerant_fragments: 0,
            mapping_limited_pairs: 0,
            status: "unresolved",
            reason: "unqueried",
        }
    }
}

#[derive(Debug, Default, Clone)]
pub(crate) struct FragmentValidationStats {
    pub effective_options: Option<FragmentValidationOptions>,
    pub candidates: usize,
    pub nominated_candidates: usize,
    pub nominated_sites: usize,
    pub queried_sites: usize,
    pub candidate_pair_refs: usize,
    pub decoded_pages: usize,
    pub decoded_bytes: usize,
    pub context_index_bytes: usize,
    pub context_index_candidates: usize,
    pub context_indexed_bases: usize,
    pub context_seed_entries: usize,
    pub context_seed_capacity_bytes: usize,
    pub seed_posting_scan_upper_bound: usize,
    pub alignment_cells: usize,
    pub traceback_steps: usize,
    pub cooptimal_joint_alternatives: usize,
    pub joint_minimum_changed_pairs: usize,
    pub ambiguous_pairs: usize,
    pub ambiguous_outside_site_pairs: usize,
    pub ambiguous_same_critical_pairs: usize,
    pub ambiguous_conflicting_pairs: usize,
    pub ambiguous_limited_pairs: usize,
    pub endpoint_ambiguous_pairs: usize,
    pub trace_ambiguous_pairs: usize,
    pub ambiguity_veto_resolved_sites: usize,
    pub compatible_sites: usize,
    pub contradictory_sites: usize,
    pub unresolved_sites: usize,
    pub reason_counts: BTreeMap<&'static str, usize>,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd)]
struct Site {
    candidate_index: usize,
    start: usize,
    end: usize,
    origin: &'static str,
}

struct PreparedSite {
    seed_config: ClosedSyncmerConfig,
    context: Range<usize>,
    left_flank: Range<usize>,
    right_flank: Range<usize>,
    transitions: Range<usize>,
    // Shared sorted keys with absolute candidate positions. Every consumer
    // still restricts seeds to this site's original complete-k-mer context.
    context_seeds: Option<Arc<Vec<(SeedKey, usize)>>>,
}

enum ContextIndexMode {
    Shared,
    #[cfg(test)]
    PerSiteOracle,
}

#[derive(Default)]
struct SiteEvidence {
    fragments: BTreeSet<(usize, usize)>,
    contradictory: BTreeSet<(usize, usize)>,
    start_bins: BTreeSet<usize>,
    transitions: Vec<usize>,
    ambiguous_pairs: usize,
    ambiguous_outside_site_pairs: usize,
    ambiguous_same_critical_pairs: usize,
    ambiguous_conflicting_pairs: usize,
    ambiguous_limited_pairs: usize,
    endpoint_ambiguous_pairs: usize,
    trace_ambiguous_pairs: usize,
    cooptimal_joint_alternatives: usize,
    joint_minimum_changed_pairs: usize,
    low_quality_pairs: usize,
    error_tolerant_fragments: usize,
    mapping_limited_pairs: usize,
}

pub(crate) fn audit_candidate_fragments(
    graph: &UnitigGraph,
    placements: &PlacementIndex,
    store: &mut PairStore,
    transcripts: &[Transcript],
    options: FragmentValidationOptions,
) -> Result<(Vec<FragmentValidationRow>, FragmentValidationStats)> {
    options.validate()?;
    let sites = nominate_sites(graph, placements, transcripts, options)?;
    audit_sites(store, transcripts, &sites, options)
}

fn nominate_sites(
    graph: &UnitigGraph,
    placements: &PlacementIndex,
    transcripts: &[Transcript],
    options: FragmentValidationOptions,
) -> Result<Vec<Site>> {
    // Adjacent UnitigGraph sequences share exactly k bases, as required by
    // materialize_path. Their offsets therefore advance by next.len - k.
    let mut sites = BTreeSet::new();
    for (candidate_index, transcript) in transcripts.iter().enumerate() {
        let sequence = &transcript.sequence;
        let mut proposed = Vec::new();
        if transcript.path.is_empty() {
            let mut missing = None;
            for_each_canonical_kmer(sequence, options.primary_k, |position, canonical| {
                if !placements.contains_canonical_kmer(canonical.bits) {
                    missing.get_or_insert(position);
                } else if let Some(start) = missing.take() {
                    proposed.push((
                        start,
                        position + options.primary_k - 1,
                        "pathless_novel_run",
                    ));
                }
            });
            if let Some(start) = missing {
                proposed.push((start, sequence.len(), "pathless_novel_run"));
            }
            // The public primary threader retains only its longest compatible
            // segment. Tiling prevents one long arm from hiding a second arm.
            let width = 2 * options.primary_k;
            if sequence.len() >= width {
                for start in (0..=sequence.len() - width).step_by(options.nomination_stride) {
                    let window = &sequence[start..start + width];
                    let threaded = placements.thread_with_offsets(window, graph);
                    if threaded.first_read_offset != 0
                        || threaded.last_read_offset + options.primary_k != width
                    {
                        proposed.push((start, start + width, "pathless_placement_break"));
                    } else {
                        let mut end = graph.store.unitigs[threaded.path[0].id].len;
                        for pair in threaded.path.windows(2) {
                            if graph.successors(pair[0]).len() > 1
                                || graph.predecessors(pair[1]).len() > 1
                            {
                                let boundary =
                                    start + end.saturating_sub(threaded.first_unitig_offset);
                                if boundary >= start + options.primary_k
                                    && boundary <= start + width
                                {
                                    proposed.push((
                                        boundary - options.primary_k,
                                        boundary,
                                        "pathless_primary_branch",
                                    ));
                                }
                            }
                            end += graph.store.unitigs[pair[1].id].len - options.primary_k;
                        }
                    }
                }
            }
            if proposed.is_empty() && sequence.len() >= 2 * options.flank_bases {
                let middle = sequence.len() / 2;
                proposed.push((middle, middle, "pathless_checkpoint"));
            }
        } else {
            let core = graph.materialize_path(&transcript.path, options.primary_k)?;
            if let Some(offset) = unique_position(sequence, &core) {
                if offset > 0 {
                    proposed.push((offset, offset, "core_prefix_boundary"));
                }
                let core_end = offset + core.len();
                if core_end < sequence.len() {
                    proposed.push((core_end, core_end, "core_suffix_boundary"));
                }
                let mut end = graph.store.unitigs[transcript.path[0].id].len;
                for pair in transcript.path.windows(2) {
                    if graph.successors(pair[0]).len() > 1 || graph.predecessors(pair[1]).len() > 1
                    {
                        proposed.push((
                            offset + end - options.primary_k,
                            offset + end,
                            "nominated_primary_branch",
                        ));
                    }
                    end += graph.store.unitigs[pair[1].id].len - options.primary_k;
                }
                if transcript.read_support == 0
                    && transcript.pair_support == 0
                    && proposed.is_empty()
                {
                    let middle = offset + core.len() / 2;
                    proposed.push((middle, middle, "unwitnessed_core_checkpoint"));
                }
            } else {
                proposed.push((0, sequence.len(), "primary_core_unlocated"));
            }
        }
        // Merge overlapping windows of the same nomination class; do not turn
        // dozens of adjacent missing placements into dozens of raw-page scans.
        proposed.sort_unstable_by_key(|&(start, end, origin)| (origin, start, end));
        let mut merged: Vec<(usize, usize, &'static str)> = Vec::new();
        for (start, end, origin) in proposed {
            if let Some(last) = merged
                .last_mut()
                .filter(|last| last.2 == origin && start <= last.1)
            {
                last.1 = last.1.max(end);
            } else {
                merged.push((start, end, origin));
            }
        }
        for (start, end, origin) in merged {
            sites.insert(Site {
                candidate_index,
                start,
                end,
                origin,
            });
            if sites.len() > options.max_sites {
                bail!(
                    "final-fragment nomination site budget exceeded: attempted={} limit={}",
                    sites.len(),
                    options.max_sites
                );
            }
        }
    }
    Ok(sites.into_iter().collect())
}

fn audit_sites(
    store: &mut PairStore,
    transcripts: &[Transcript],
    sites: &[Site],
    options: FragmentValidationOptions,
) -> Result<(Vec<FragmentValidationRow>, FragmentValidationStats)> {
    audit_sites_with_indexes(store, transcripts, sites, options, ContextIndexMode::Shared)
}

fn audit_sites_with_indexes(
    store: &mut PairStore,
    transcripts: &[Transcript],
    sites: &[Site],
    options: FragmentValidationOptions,
    index_mode: ContextIndexMode,
) -> Result<(Vec<FragmentValidationRow>, FragmentValidationStats)> {
    let mut stats = FragmentValidationStats {
        effective_options: Some(options),
        candidates: transcripts.len(),
        nominated_candidates: sites
            .iter()
            .map(|site| site.candidate_index)
            .collect::<BTreeSet<_>>()
            .len(),
        nominated_sites: sites.len(),
        ..FragmentValidationStats::default()
    };
    add_budget(
        &mut stats.context_index_bytes,
        sites.len() * std::mem::size_of::<Option<PreparedSite>>(),
        options.max_total_context_index_bytes,
        "context index bytes",
    )?;
    let mut rows = Vec::with_capacity(sites.len());
    let mut prepared = Vec::with_capacity(sites.len());
    let mut evidence = Vec::with_capacity(sites.len());
    let mut queries = Vec::with_capacity(sites.len());
    let mut all_seeds = Vec::new();
    for (site_id, site) in sites.iter().enumerate() {
        let sequence = &transcripts[site.candidate_index].sequence;
        let mut row = FragmentValidationRow::for_site(site_id, site);
        let model = prepare_site(store, sequence, site, options, &mut row, &mut stats)?;
        let mut seeds = Vec::new();
        if let Some(model) = &model {
            for flank in [&model.left_flank, &model.right_flank] {
                seeds.extend(
                    closed_syncmer_seeds(&sequence[flank.clone()], store.seed_config())
                        .into_iter()
                        .map(|seed| seed.key),
                );
            }
            seeds.sort_unstable();
            seeds.dedup();
            if seeds.len() < 2 {
                row.reason = "insufficient_flank_syncmers";
            }
        }
        all_seeds.extend(&seeds);
        evidence.push(SiteEvidence {
            transitions: model
                .as_ref()
                .map(|model| vec![0; model.transitions.len()])
                .unwrap_or_default(),
            ..SiteEvidence::default()
        });
        prepared.push(model);
        queries.push(seeds);
        rows.push(row);
    }
    match index_mode {
        ContextIndexMode::Shared => {
            attach_shared_context_indexes(transcripts, sites, &mut prepared, options, &mut stats)?
        }
        #[cfg(test)]
        ContextIndexMode::PerSiteOracle => {
            attach_per_site_oracle_indexes(transcripts, sites, &mut prepared, options, &mut stats)?
        }
    }
    store.prefetch_seed_entries(&all_seeds)?;
    // Invert all query plans. Each referenced raw page is decoded exactly once,
    // with its metadata byte bound checked before decoding or cloning records.
    let mut pages = BTreeMap::new();
    for (site_id, seeds) in queries.iter().enumerate() {
        if prepared[site_id].is_none() || seeds.len() < 2 {
            continue;
        }
        let mut cardinalities = Vec::new();
        for &seed in seeds {
            let count = store.seed_posting_count(seed)?.unwrap_or(0);
            cardinalities.push((count, seed));
        }
        cardinalities.sort_unstable();
        // Two rare distinct seeds from each flank are ideal; selecting from the
        // union is intentionally broad and tolerates an error in one flank.
        let query_seeds = cardinalities
            .iter()
            .filter(|entry| entry.0 > 0)
            .take(4)
            .map(|entry| entry.1)
            .collect::<Vec<_>>();
        let scan_entries = cardinalities
            .iter()
            .filter(|entry| query_seeds.contains(&entry.1))
            .try_fold(0_usize, |sum, entry| {
                Ok::<_, anyhow::Error>(
                    sum.checked_add(usize::try_from(entry.0)?)
                        .ok_or_else(|| anyhow::anyhow!("posting count overflow"))?,
                )
            })?;
        add_budget(
            &mut stats.seed_posting_scan_upper_bound,
            scan_entries,
            options.max_total_seed_posting_entries,
            "seed posting scan",
        )?;
        let query = match store.query_seeds_limited(
            &query_seeds,
            MatchMode::Any,
            options.max_candidate_pairs,
            options.max_candidate_pages,
        )? {
            QueryOutcome::Complete(query) => query,
            QueryOutcome::LimitExceeded => {
                rows[site_id].reason = "local_query_budget_exceeded";
                continue;
            }
        };
        stats.queried_sites += 1;
        rows[site_id].candidate_pairs = query.pair_ids.len();
        rows[site_id].candidate_pages = query.pages.len();
        rows[site_id].reason = "insufficient_independent_fragments";
        add_budget(
            &mut stats.candidate_pair_refs,
            query.pair_ids.len(),
            options.max_total_candidate_pair_refs,
            "candidate pair association",
        )?;
        for page in query.pages {
            pages
                .entry(page.page_id)
                .or_insert_with(Vec::new)
                .push((site_id, page.pair_ids));
        }
    }
    for (page_id, requests) in pages {
        add_budget(
            &mut stats.decoded_bytes,
            store.page_payload_bytes(page_id)?,
            options.max_total_decoded_bytes,
            "decoded raw page bytes",
        )?;
        let page = store.read_page(page_id)?;
        stats.decoded_pages += 1;
        for (site_id, pair_ids) in requests {
            let model = prepared[site_id].as_ref().unwrap();
            let sequence = &transcripts[sites[site_id].candidate_index].sequence;
            for pair_id in pair_ids {
                let index = usize::try_from(
                    pair_id
                        .get()
                        .checked_sub(page.first_pair_id.get())
                        .ok_or_else(|| anyhow::anyhow!("query pair precedes page"))?,
                )?;
                let pair = page
                    .pairs
                    .get(index)
                    .ok_or_else(|| anyhow::anyhow!("query pair absent from page"))?;
                if pair.pair_id != pair_id {
                    bail!("query pair/page ID mismatch");
                }
                inspect_pair(
                    pair,
                    sequence,
                    model,
                    &mut evidence[site_id],
                    options,
                    &mut stats,
                )?;
            }
        }
    }
    for (site_id, row) in rows.iter_mut().enumerate() {
        let value = &evidence[site_id];
        row.compatible_fragments = value.fragments.len();
        row.start_bins = value.start_bins.len();
        row.min_transition_support = value.transitions.iter().copied().min().unwrap_or(0);
        row.ambiguous_pairs = value.ambiguous_pairs;
        row.ambiguous_outside_site_pairs = value.ambiguous_outside_site_pairs;
        row.ambiguous_same_critical_pairs = value.ambiguous_same_critical_pairs;
        row.ambiguous_conflicting_pairs = value.ambiguous_conflicting_pairs;
        row.ambiguous_limited_pairs = value.ambiguous_limited_pairs;
        row.endpoint_ambiguous_pairs = value.endpoint_ambiguous_pairs;
        row.trace_ambiguous_pairs = value.trace_ambiguous_pairs;
        row.cooptimal_joint_alternatives = value.cooptimal_joint_alternatives;
        row.joint_minimum_changed_pairs = value.joint_minimum_changed_pairs;
        row.contradictory_fragments = value.contradictory.len();
        row.low_quality_pairs = value.low_quality_pairs;
        row.error_tolerant_fragments = value.error_tolerant_fragments;
        row.mapping_limited_pairs = value.mapping_limited_pairs;
        if row.reason == "insufficient_independent_fragments" {
            if value.ambiguous_limited_pairs > 0 {
                row.reason = "cooptimal_alternative_enumeration_limit";
            } else if value.mapping_limited_pairs > 0 {
                row.reason = "mapping_model_or_placement_limit";
            } else if value.ambiguous_conflicting_pairs > 0 {
                row.reason = "ambiguous_joint_fragment_placement";
            } else if value.fragments.len() < options.min_pair_support {
                if value.contradictory.len() >= options.min_pair_support
                    && value.fragments.is_empty()
                {
                    row.status = "local_contradiction";
                    row.reason = "contradictory_local_fragment_geometry";
                }
            } else if value.start_bins.len() < options.min_start_bins {
                row.reason = "insufficient_independent_start_bins";
            } else if row.min_transition_support < options.min_transition_support {
                row.reason = "unsupported_or_low_quality_site_transition";
            } else {
                row.status = "compatible";
                row.reason = "compatible_local_fragment_certificate";
            }
        }
        row.ambiguity_veto_resolved = row.status == "compatible" && row.ambiguous_pairs > 0;
        stats.ambiguous_pairs += row.ambiguous_pairs;
        stats.ambiguous_outside_site_pairs += row.ambiguous_outside_site_pairs;
        stats.ambiguous_same_critical_pairs += row.ambiguous_same_critical_pairs;
        stats.ambiguous_conflicting_pairs += row.ambiguous_conflicting_pairs;
        stats.ambiguous_limited_pairs += row.ambiguous_limited_pairs;
        stats.endpoint_ambiguous_pairs += row.endpoint_ambiguous_pairs;
        stats.trace_ambiguous_pairs += row.trace_ambiguous_pairs;
        stats.cooptimal_joint_alternatives += row.cooptimal_joint_alternatives;
        stats.joint_minimum_changed_pairs += row.joint_minimum_changed_pairs;
        stats.ambiguity_veto_resolved_sites += usize::from(row.ambiguity_veto_resolved);
        match row.status {
            "compatible" => stats.compatible_sites += 1,
            "local_contradiction" => stats.contradictory_sites += 1,
            _ => stats.unresolved_sites += 1,
        }
        *stats.reason_counts.entry(row.reason).or_default() += 1;
    }
    Ok((rows, stats))
}

fn prepare_site(
    store: &PairStore,
    sequence: &[u8],
    site: &Site,
    options: FragmentValidationOptions,
    row: &mut FragmentValidationRow,
    stats: &mut FragmentValidationStats,
) -> Result<Option<PreparedSite>> {
    if site.start > site.end || site.end > sequence.len() {
        bail!(
            "invalid nominated candidate interval: candidate={} origin={} range={}..{} sequence_len={}",
            site.candidate_index, site.origin, site.start, site.end, sequence.len()
        );
    }
    row.critical_start = Some(site.start.saturating_sub(options.primary_k));
    row.critical_end = Some(
        (site
            .end
            .min(sequence.len().saturating_sub(options.primary_k))
            + options.primary_k)
            .min(sequence.len()),
    );
    row.left_flank_start = site.start.checked_sub(options.flank_bases);
    row.right_flank_end = site
        .end
        .checked_add(options.flank_bases)
        .filter(|end| *end <= sequence.len());
    if site.end - site.start > options.max_site_bases {
        row.reason = "site_span_limit";
        return Ok(None);
    }
    if site.start < options.flank_bases || sequence.len() - site.end < options.flank_bases {
        row.reason = "insufficient_two_sided_context";
        return Ok(None);
    }
    let left_flank = site.start - options.flank_bases..site.start;
    let right_flank = site.end..site.end + options.flank_bases;
    if unique_position(sequence, &sequence[left_flank.clone()]) != Some(left_flank.start)
        || unique_position(sequence, &sequence[right_flank.clone()]) != Some(right_flank.start)
    {
        row.reason = "non_unique_candidate_flanks";
        return Ok(None);
    }
    let context = site.start.saturating_sub(options.max_fragment_bases)
        ..site
            .end
            .saturating_add(options.max_fragment_bases)
            .min(sequence.len());
    if context.len() > options.max_context_bases {
        row.reason = "context_span_limit";
        return Ok(None);
    }
    let transitions = site.start.saturating_sub(options.primary_k)
        ..site
            .end
            .min(sequence.len().saturating_sub(options.primary_k));
    add_budget(
        &mut stats.context_index_bytes,
        transitions.len() * std::mem::size_of::<usize>(),
        options.max_total_context_index_bytes,
        "context index bytes",
    )?;
    Ok(Some(PreparedSite {
        seed_config: store.seed_config(),
        context,
        left_flank,
        right_flank,
        transitions,
        context_seeds: None,
    }))
}

fn for_each_context_seed(
    sequence: &[u8],
    ranges: &[Range<usize>],
    config: ClosedSyncmerConfig,
    max_chunk_bases: usize,
    mut emit: impl FnMut(SeedKey, usize) -> Result<()>,
) -> Result<()> {
    // Selection depends only on bases inside the selected k-mer. Chunks overlap
    // by k-1 bases, so every possible seed start belongs to exactly one chunk.
    let width = max_chunk_bases.max(config.k);
    for range in ranges {
        let mut start = range.start;
        while range.end.saturating_sub(start) >= config.k {
            let end = start.saturating_add(width).min(range.end);
            for seed in closed_syncmer_seeds(&sequence[start..end], config) {
                emit(seed.key, start + seed.position)?;
            }
            if end == range.end {
                break;
            }
            start = end - config.k + 1;
        }
    }
    Ok(())
}

fn attach_shared_context_indexes(
    transcripts: &[Transcript],
    sites: &[Site],
    models: &mut [Option<PreparedSite>],
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
) -> Result<()> {
    let mut candidate_sites: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (site_id, model) in models.iter().enumerate() {
        if model.is_some() {
            candidate_sites
                .entry(sites[site_id].candidate_index)
                .or_default()
                .push(site_id);
        }
    }
    for (candidate_index, site_ids) in candidate_sites {
        let sequence = &transcripts[candidate_index].sequence;
        let config = models[site_ids[0]].as_ref().unwrap().seed_config;
        let mut contexts = site_ids
            .iter()
            .map(|&site_id| models[site_id].as_ref().unwrap().context.clone())
            .collect::<Vec<_>>();
        contexts.sort_unstable_by_key(|range| (range.start, range.end));
        let mut ranges: Vec<Range<usize>> = Vec::new();
        for context in contexts {
            if let Some(last) = ranges.last_mut().filter(|last| context.start <= last.end) {
                last.end = last.end.max(context.end);
            } else {
                ranges.push(context);
            }
        }
        let mut count = 0_usize;
        for_each_context_seed(
            sequence,
            &ranges,
            config,
            options.max_context_bases,
            |_, _| {
                count = count
                    .checked_add(1)
                    .ok_or_else(|| anyhow::anyhow!("context seed count overflow"))?;
                Ok(())
            },
        )?;
        let seed_bytes = count
            .checked_mul(std::mem::size_of::<(SeedKey, usize)>())
            .ok_or_else(|| anyhow::anyhow!("context seed byte count overflow"))?;
        // Charge one retained vector/control block and actual seed capacity per
        // candidate. Check the hard cap before allocating a long union index.
        let header_bytes =
            std::mem::size_of::<Vec<(SeedKey, usize)>>() + 2 * std::mem::size_of::<usize>();
        add_budget(
            &mut stats.context_index_bytes,
            seed_bytes
                .checked_add(header_bytes)
                .ok_or_else(|| anyhow::anyhow!("context index byte count overflow"))?,
            options.max_total_context_index_bytes,
            "context index bytes",
        )?;
        let mut entries = Vec::with_capacity(count);
        if entries.capacity() > count {
            add_budget(
                &mut stats.context_index_bytes,
                (entries.capacity() - count) * std::mem::size_of::<(SeedKey, usize)>(),
                options.max_total_context_index_bytes,
                "context index bytes",
            )?;
        }
        for_each_context_seed(
            sequence,
            &ranges,
            config,
            options.max_context_bases,
            |key, position| {
                entries.push((key, position));
                Ok(())
            },
        )?;
        if entries.len() != count {
            bail!("context seed count changed during deterministic index construction");
        }
        entries.sort_unstable();
        stats.context_index_candidates += 1;
        stats.context_indexed_bases += ranges.iter().map(|range| range.len()).sum::<usize>();
        stats.context_seed_entries += entries.len();
        stats.context_seed_capacity_bytes +=
            entries.capacity() * std::mem::size_of::<(SeedKey, usize)>();
        let entries = Arc::new(entries);
        for site_id in site_ids {
            models[site_id].as_mut().unwrap().context_seeds = Some(Arc::clone(&entries));
        }
    }
    Ok(())
}

#[cfg(test)]
fn attach_per_site_oracle_indexes(
    transcripts: &[Transcript],
    sites: &[Site],
    models: &mut [Option<PreparedSite>],
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
) -> Result<()> {
    for (site_id, model) in models.iter_mut().enumerate() {
        let Some(model) = model else { continue };
        let sequence = &transcripts[sites[site_id].candidate_index].sequence;
        // The former implementation indexed every context independently. Only
        // its coordinate representation changes here to permit the same mapper.
        let mut entries = closed_syncmer_seeds(&sequence[model.context.clone()], model.seed_config)
            .into_iter()
            .map(|seed| (seed.key, seed.position + model.context.start))
            .collect::<Vec<_>>();
        entries.sort_unstable();
        let seed_bytes = entries.capacity() * std::mem::size_of::<(SeedKey, usize)>();
        add_budget(
            &mut stats.context_index_bytes,
            seed_bytes
                + std::mem::size_of::<Vec<(SeedKey, usize)>>()
                + 2 * std::mem::size_of::<usize>(),
            options.max_total_context_index_bytes,
            "context index bytes",
        )?;
        stats.context_index_candidates += 1;
        stats.context_indexed_bases += model.context.len();
        stats.context_seed_entries += entries.len();
        stats.context_seed_capacity_bytes += seed_bytes;
        model.context_seeds = Some(Arc::new(entries));
    }
    Ok(())
}

fn unique_position(haystack: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || needle.len() > haystack.len() {
        return None;
    }
    let mut positions = haystack
        .windows(needle.len())
        .enumerate()
        .filter_map(|(position, window)| (window == needle).then_some(position));
    let first = positions.next()?;
    positions.next().is_none().then_some(first)
}

fn add_budget(total: &mut usize, amount: usize, limit: usize, name: &str) -> Result<()> {
    let next = total
        .checked_add(amount)
        .ok_or_else(|| anyhow::anyhow!("final-fragment {name} budget overflow"))?;
    if next > limit {
        bail!(
            "final-fragment {name} budget exceeded: used={} amount={} attempted={next} limit={limit}",
            *total, amount
        );
    }
    *total = next;
    Ok(())
}

fn phred(value: u8) -> u8 {
    value.saturating_sub(33).min(60)
}

fn quality_passes(read: &Record, minimum: u8) -> bool {
    let Some(quality) = &read.qual else {
        return false;
    };
    quality.len() == read.seq.len()
        && !quality.is_empty()
        && quality
            .iter()
            .map(|&value| u64::from(phred(value)))
            .sum::<u64>()
            >= u64::from(minimum) * quality.len() as u64
}

fn normalized_views(
    pair: &ReadPair,
    reverse_left: bool,
    _reverse_right: bool,
) -> [(Record, Record); 2] {
    let mut left = pair.left.clone();
    if reverse_left {
        left.reverse_complement_in_place();
    }
    let right = pair.right.clone();
    let mut reverse_left = left.clone();
    reverse_left.reverse_complement_in_place();
    let mut reverse_right = right.clone();
    reverse_right.reverse_complement_in_place();
    [(left, reverse_right), (right, reverse_left)]
}

#[derive(Clone, Debug)]
struct Mapping {
    start: usize,
    end: usize,
    edits: usize,
    // The preferred traceback is initially retained with a DAG for any tie.
    // Relevant DAGs are completely expanded before classifying or voting;
    // a truncated alternative set can never supply a positive vote.
    traces: Vec<MappingTrace>,
    traceback: Option<TracebackPlan>,
}

#[derive(Clone, Debug)]
struct TracebackPlan {
    cells: Arc<Vec<Cell>>,
}

struct MappedView {
    upstream: Record,
    downstream: Record,
    up: Vec<Mapping>,
    down: Vec<Mapping>,
}

#[derive(Clone, Debug)]
struct MappingTrace {
    observed_transitions: Vec<usize>,
    flank_support: u8,
    critical_path: Vec<CriticalToken>,
    critical_bases: Vec<(usize, u8, u8, bool)>,
    critical_transitions: Vec<usize>,
}

// kind: 0 = aligned raw base, 1 = inserted raw base, 2 = deleted target base.
// Read offset distinguishes a different trace from an equivalent local raw
// explanation; base/quality/target coordinates alone define the latter.
#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct CriticalToken {
    position: usize,
    kind: u8,
    base: u8,
    high_quality: bool,
    read_offset: usize,
}

#[derive(Clone, Copy)]
enum MappingLimit {
    Placement,
    TraceAlternatives,
}

enum MappingOutcome {
    Complete(Vec<Mapping>),
    Limited(MappingLimit),
}

#[derive(Clone, Copy)]
struct JointEndpoint {
    view: usize,
    upstream: usize,
    downstream: usize,
    start: usize,
    end: usize,
    edits: usize,
    compatible_geometry: bool,
}

struct JointAlternative<'a> {
    endpoint: &'a JointEndpoint,
    upstream: &'a MappingTrace,
    downstream: &'a MappingTrace,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum AmbiguityScope {
    OutsideSite,
    SameCriticalExplanation,
    ConflictingCriticalExplanation,
}

fn classify_ambiguity(alternatives: &[JointAlternative<'_>]) -> AmbiguityScope {
    if alternatives.iter().all(|alternative| {
        alternative.upstream.critical_bases.is_empty()
            && alternative.downstream.critical_bases.is_empty()
    }) {
        // A fully enumerated background pair cannot explain this site. Its
        // endpoint/phase/geometry competition supplies neither votes nor veto.
        return AmbiguityScope::OutsideSite;
    }
    let first = &alternatives[0];
    let mut same_path = true;
    for alternative in alternatives {
        if !alternative.endpoint.compatible_geometry
            || alternative.endpoint.view != first.endpoint.view
            || alternative.upstream.flank_support | alternative.downstream.flank_support != 3
            || alternative.upstream.critical_bases != first.upstream.critical_bases
            || alternative.downstream.critical_bases != first.downstream.critical_bases
            || alternative.upstream.critical_transitions != first.upstream.critical_transitions
            || alternative.downstream.critical_transitions != first.downstream.critical_transitions
        {
            return AmbiguityScope::ConflictingCriticalExplanation;
        }
        same_path &= alternative.upstream.critical_path == first.upstream.critical_path
            && alternative.downstream.critical_path == first.downstream.critical_path;
    }
    if same_path {
        AmbiguityScope::OutsideSite
    } else {
        AmbiguityScope::SameCriticalExplanation
    }
}

fn record_alternative_limit(evidence: &mut SiteEvidence, trace: bool) {
    evidence.mapping_limited_pairs += 1;
    evidence.ambiguous_pairs += 1;
    evidence.ambiguous_limited_pairs += 1;
    evidence.trace_ambiguous_pairs += usize::from(trace);
}

fn complete_mapping_traces(
    mapping: &mut Mapping,
    read: &Record,
    context: &[u8],
    model: &PreparedSite,
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
) -> Result<bool> {
    let Some(plan) = mapping.traceback.take() else {
        return Ok(true);
    };
    let Some(traces) = traceback_alternatives(
        read,
        context,
        &plan.cells,
        mapping.start,
        mapping.end - mapping.start,
        model,
        options,
        stats,
        true,
    )?
    else {
        return Ok(false);
    };
    mapping.traces = traces;
    Ok(true)
}

fn complete_endpoint_traces(
    endpoint: &JointEndpoint,
    views: &mut [MappedView],
    context: &[u8],
    model: &PreparedSite,
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
) -> Result<bool> {
    let view = &mut views[endpoint.view];
    Ok(complete_mapping_traces(
        &mut view.up[endpoint.upstream],
        &view.upstream,
        context,
        model,
        options,
        stats,
    )? && complete_mapping_traces(
        &mut view.down[endpoint.downstream],
        &view.downstream,
        context,
        model,
        options,
        stats,
    )?)
}

fn endpoint_has_anchors(endpoint: &JointEndpoint, views: &[MappedView]) -> bool {
    let view = &views[endpoint.view];
    view.up[endpoint.upstream].traces.iter().any(|upstream| {
        view.down[endpoint.downstream]
            .traces
            .iter()
            .any(|downstream| upstream.flank_support | downstream.flank_support == 3)
    })
}

fn inspect_pair(
    pair: &ReadPair,
    sequence: &[u8],
    model: &PreparedSite,
    evidence: &mut SiteEvidence,
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
) -> Result<()> {
    if pair.left.seq.len() > options.max_read_bases || pair.right.seq.len() > options.max_read_bases
    {
        evidence.mapping_limited_pairs += 1;
        return Ok(());
    }
    if !quality_passes(&pair.left, options.min_mean_quality)
        || !quality_passes(&pair.right, options.min_mean_quality)
    {
        evidence.low_quality_pairs += 1;
        return Ok(());
    }
    let context = &sequence[model.context.clone()];
    let mut views = Vec::with_capacity(2);
    for (upstream, downstream) in
        normalized_views(pair, options.revcomp_left, options.revcomp_right)
    {
        let mut mapped = Vec::with_capacity(2);
        for read in [&upstream, &downstream] {
            match map_read(read, sequence, model, options, stats)? {
                MappingOutcome::Complete(mappings) => mapped.push(mappings),
                MappingOutcome::Limited(MappingLimit::Placement) => {
                    evidence.mapping_limited_pairs += 1;
                    return Ok(());
                }
                MappingOutcome::Limited(MappingLimit::TraceAlternatives) => {
                    record_alternative_limit(evidence, true);
                    return Ok(());
                }
            }
        }
        let down = mapped.pop().unwrap();
        let up = mapped.pop().unwrap();
        views.push(MappedView {
            upstream,
            downstream,
            up,
            down,
        });
    }
    let span_support = |mapping: &Mapping| {
        let start = mapping.start + model.context.start;
        let end = mapping.end + model.context.start;
        u8::from(start <= model.left_flank.start && model.left_flank.end <= end)
            | (u8::from(start <= model.right_flank.start && model.right_flank.end <= end) << 1)
    };
    let mut possible = Vec::new();
    let mut background = Vec::new();
    for (view, mapped) in views.iter().enumerate() {
        for (upstream, left) in mapped.up.iter().enumerate() {
            for (downstream, right) in mapped.down.iter().enumerate() {
                let endpoint = JointEndpoint {
                    view,
                    upstream,
                    downstream,
                    start: left.start.min(right.start) + model.context.start,
                    end: left.end.max(right.end) + model.context.start,
                    edits: left.edits + right.edits,
                    compatible_geometry: left.start < right.start
                        && left.end <= right.end
                        && right.end - left.start <= options.max_fragment_bases,
                };
                background.push(endpoint);
                if span_support(left) | span_support(right) == 3 {
                    possible.push(endpoint);
                }
            }
        }
    }
    // First use the unchanged minimum endpoint scores. Enumerate only score
    // levels that could explain both flanks, stopping at the first anchored
    // level. Non-optimal edit=2 traces cannot exhaust a trace budget before
    // an unambiguous edit=0 fragment is considered. Seed and DP-cell order stay
    // unchanged; no DP is repeated when expanding an already computed DAG.
    possible.sort_by_key(|endpoint| endpoint.edits);
    let preferred_minimum = possible
        .iter()
        .filter(|endpoint| endpoint_has_anchors(endpoint, &views))
        .map(|endpoint| endpoint.edits)
        .min();
    let mut joint = Vec::new();
    let mut index = 0;
    while index < possible.len() {
        let score = possible[index].edits;
        let end = possible[index..].partition_point(|endpoint| endpoint.edits == score) + index;
        for endpoint in &possible[index..end] {
            if !complete_endpoint_traces(endpoint, &mut views, context, model, options, stats)? {
                record_alternative_limit(evidence, true);
                return Ok(());
            }
            if endpoint_has_anchors(endpoint, &views) {
                joint.push(*endpoint);
            }
        }
        if !joint.is_empty() {
            break;
        }
        index = end;
    }
    let critical = model.transitions.start - model.context.start
        ..model.transitions.end + options.primary_k - model.context.start;
    let complete_minimum = joint.first().map(|endpoint| endpoint.edits);
    evidence.joint_minimum_changed_pairs += usize::from(complete_minimum != preferred_minimum);
    let wholly_background = joint.is_empty()
        && views.iter().all(|view| {
            view.up
                .iter()
                .chain(&view.down)
                .all(|mapping| mapping.end <= critical.start || critical.end <= mapping.start)
        });
    if wholly_background {
        let best = background.iter().map(|endpoint| endpoint.edits).min();
        background.retain(|endpoint| Some(endpoint.edits) == best);
        for endpoint in &background {
            if !complete_endpoint_traces(endpoint, &mut views, context, model, options, stats)? {
                record_alternative_limit(evidence, true);
                return Ok(());
            }
        }
        joint = background;
    }
    let endpoint_ambiguous = joint.len() > 1;
    let trace_ambiguous = joint.iter().any(|endpoint| {
        let view = &views[endpoint.view];
        view.up[endpoint.upstream].traces.len() > 1
            || view.down[endpoint.downstream].traces.len() > 1
    });
    let mut alternatives = Vec::new();
    for endpoint in &joint {
        let view = &views[endpoint.view];
        for upstream in &view.up[endpoint.upstream].traces {
            for downstream in &view.down[endpoint.downstream].traces {
                if alternatives.len() == options.max_joint_alternatives {
                    record_alternative_limit(evidence, trace_ambiguous);
                    evidence.endpoint_ambiguous_pairs += usize::from(endpoint_ambiguous);
                    return Ok(());
                }
                alternatives.push(JointAlternative {
                    endpoint,
                    upstream,
                    downstream,
                });
            }
        }
    }
    evidence.cooptimal_joint_alternatives += alternatives.len();
    if endpoint_ambiguous || trace_ambiguous {
        evidence.ambiguous_pairs += 1;
        evidence.endpoint_ambiguous_pairs += usize::from(endpoint_ambiguous);
        evidence.trace_ambiguous_pairs += usize::from(trace_ambiguous);
        match classify_ambiguity(&alternatives) {
            AmbiguityScope::OutsideSite => evidence.ambiguous_outside_site_pairs += 1,
            AmbiguityScope::SameCriticalExplanation => evidence.ambiguous_same_critical_pairs += 1,
            AmbiguityScope::ConflictingCriticalExplanation => {
                evidence.ambiguous_conflicting_pairs += 1
            }
        }
        // Never turn uncertain endpoints or traces into positive fragment,
        // PCR/start-bin or raw-transition votes, even for equivalent explanations.
        return Ok(());
    }
    if wholly_background {
        return Ok(());
    }
    let Some(placement) = alternatives.pop() else {
        return Ok(());
    };
    let fragment = (placement.endpoint.start, placement.endpoint.end);
    if !placement.endpoint.compatible_geometry {
        evidence.contradictory.insert(fragment);
        return Ok(());
    }
    if !evidence.fragments.insert(fragment) {
        return Ok(());
    }
    evidence.error_tolerant_fragments += usize::from(placement.endpoint.edits > 0);
    evidence
        .start_bins
        .insert(placement.endpoint.start / options.start_bin_width);
    let transitions: BTreeSet<_> = placement
        .upstream
        .observed_transitions
        .iter()
        .chain(&placement.downstream.observed_transitions)
        .copied()
        .collect();
    for position in transitions {
        let absolute = position + model.context.start;
        if model.transitions.contains(&absolute) {
            evidence.transitions[absolute - model.transitions.start] += 1;
        }
    }
    Ok(())
}

fn map_read(
    read: &Record,
    sequence: &[u8],
    model: &PreparedSite,
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
) -> Result<MappingOutcome> {
    let context = &sequence[model.context.clone()];
    let Some(starts) = read_candidate_starts(read, sequence, model, options) else {
        return Ok(MappingOutcome::Limited(MappingLimit::Placement));
    };
    let mut mappings = Vec::new();
    for start in starts {
        match banded_align(read, context, start, model, options, stats)? {
            MappingOutcome::Complete(output) => mappings.extend(output),
            limited => return Ok(limited),
        }
        if mappings.len() > options.max_placements {
            return Ok(MappingOutcome::Limited(MappingLimit::Placement));
        }
    }
    Ok(MappingOutcome::Complete(mappings))
}

fn read_candidate_starts(
    read: &Record,
    sequence: &[u8],
    model: &PreparedSite,
    options: FragmentValidationOptions,
) -> Option<BTreeSet<usize>> {
    let context = &sequence[model.context.clone()];
    let context_seeds = model
        .context_seeds
        .as_ref()
        .expect("prepared context seed index");
    let mut starts = BTreeSet::new();
    let k = model.seed_config.k;
    if model.context.len() < k {
        return Some(starts);
    }
    for seed in closed_syncmer_seeds(&read.seq, model.seed_config) {
        let first = context_seeds.partition_point(|entry| *entry < (seed.key, model.context.start));
        let last =
            context_seeds.partition_point(|entry| *entry <= (seed.key, model.context.end - k));
        for &(_, absolute_target) in &context_seeds[first..last] {
            if absolute_target < model.context.start || absolute_target + k > model.context.end {
                continue;
            }
            let target = absolute_target - model.context.start;
            if context[target..target + k] != read.seq[seed.position..seed.position + k] {
                continue;
            }
            let diagonal = target as i64 - seed.position as i64;
            for shift in -(options.max_edit_distance as i64)..=options.max_edit_distance as i64 {
                if let Ok(start) = usize::try_from(diagonal + shift) {
                    if start < context.len() {
                        starts.insert(start);
                    }
                }
                if starts.len() > options.max_placements {
                    return None;
                }
            }
        }
    }
    Some(starts)
}

#[derive(Clone, Copy, Debug)]
struct Cell {
    cost: u16,
    ways: u8,
    previous: u8,
}

const EMPTY_CELL: Cell = Cell {
    cost: u16::MAX,
    ways: 0,
    previous: 0,
};

fn band_index(i: usize, j: usize, distance: usize) -> Option<usize> {
    if i.abs_diff(j) > distance {
        return None;
    }
    Some(i * (2 * distance + 1) + (j + distance - i))
}

#[derive(Clone)]
struct TracebackState {
    i: usize,
    j: usize,
    positions: Vec<Option<usize>>,
    insertions: Vec<(usize, usize)>,
    deletions: Vec<usize>,
}

fn mapping_trace(
    read: &Record,
    context: &[u8],
    state: &TracebackState,
    model: &PreparedSite,
    options: FragmentValidationOptions,
) -> MappingTrace {
    let high_quality = |offset: usize| {
        state.positions[offset].is_some_and(|position| {
            read.seq[offset] == context[position]
                && read
                    .qual
                    .as_ref()
                    .is_some_and(|quality| phred(quality[offset]) >= options.min_mean_quality)
        })
    };
    let high_quality_positions: Vec<_> = (0..read.seq.len())
        .filter(|&offset| high_quality(offset))
        .filter_map(|offset| state.positions[offset])
        .collect();
    let mut observed_transitions = Vec::new();
    for offset in 0..read.seq.len().saturating_sub(options.primary_k) {
        let Some(position) = state.positions[offset] else {
            continue;
        };
        if (0..=options.primary_k).all(|step| {
            high_quality(offset + step) && state.positions[offset + step] == Some(position + step)
        }) {
            observed_transitions.push(position);
        }
    }
    let covers = |range: &Range<usize>| {
        range.clone().all(|position| {
            high_quality_positions
                .binary_search(&(position - model.context.start))
                .is_ok()
        })
    };
    let flank_support =
        u8::from(covers(&model.left_flank)) | (u8::from(covers(&model.right_flank)) << 1);
    // Every base participating in a required k+1 transition is critical.
    // This also covers the nominated bases and their k-base boundary overlap.
    let critical = model.transitions.start - model.context.start
        ..model.transitions.end + options.primary_k - model.context.start;
    let quality = read.qual.as_ref().expect("quality checked before mapping");
    let mut critical_path = Vec::new();
    for (read_offset, &position) in state.positions.iter().enumerate() {
        if let Some(position) = position.filter(|position| critical.contains(position)) {
            critical_path.push(CriticalToken {
                position,
                kind: 0,
                base: read.seq[read_offset],
                high_quality: phred(quality[read_offset]) >= options.min_mean_quality,
                read_offset,
            });
        }
    }
    for &(position, read_offset) in &state.insertions {
        if critical.start < position && position < critical.end {
            critical_path.push(CriticalToken {
                position,
                kind: 1,
                base: read.seq[read_offset],
                high_quality: phred(quality[read_offset]) >= options.min_mean_quality,
                read_offset,
            });
        }
    }
    for &position in &state.deletions {
        if critical.contains(&position) {
            critical_path.push(CriticalToken {
                position,
                kind: 2,
                base: 0,
                high_quality: false,
                read_offset: usize::MAX,
            });
        }
    }
    critical_path.sort_unstable();
    let critical_bases = critical_path
        .iter()
        .map(|token| (token.position, token.kind, token.base, token.high_quality))
        .collect();
    let critical_transitions = observed_transitions
        .iter()
        .copied()
        .filter(|position| {
            model
                .transitions
                .contains(&(position + model.context.start))
        })
        .collect();
    MappingTrace {
        observed_transitions,
        flank_support,
        critical_path,
        critical_bases,
        critical_transitions,
    }
}

fn traceback_alternatives(
    read: &Record,
    context: &[u8],
    cells: &[Cell],
    start: usize,
    end: usize,
    model: &PreparedSite,
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
    all_alternatives: bool,
) -> Result<Option<Vec<MappingTrace>>> {
    let n = read.seq.len();
    let mut positions = vec![None; n];
    positions[n - 1] = Some(start + end - 1);
    let mut pending = vec![TracebackState {
        i: n - 1,
        j: end - 1,
        positions,
        insertions: Vec::new(),
        deletions: Vec::new(),
    }];
    let mut traces = Vec::new();
    while let Some(mut state) = pending.pop() {
        loop {
            add_budget(&mut stats.traceback_steps, 1, usize::MAX, "traceback step")?;
            if state.i == 0 && state.j == 0 {
                if traces.len() == options.max_trace_alternatives {
                    return Ok(None);
                }
                traces.push(mapping_trace(read, context, &state, model, options));
                if !all_alternatives {
                    return Ok(Some(traces));
                }
                break;
            }
            let mask = cells[band_index(state.i, state.j, options.max_edit_distance)
                .ok_or_else(|| anyhow::anyhow!("invalid final-fragment traceback band"))?]
            .previous;
            if mask == 0 {
                bail!("invalid final-fragment alignment traceback");
            }
            // Keep the original diagonal/insertion/deletion preferred trace
            // first. Every equal-cost predecessor remains in the stack.
            let operations = [1_u8, 2, 4];
            let chosen = *operations
                .iter()
                .find(|operation| mask & **operation != 0)
                .unwrap();
            for operation in operations
                .into_iter()
                .rev()
                .filter(|operation| *operation != chosen && mask & *operation != 0)
                .filter(|_| all_alternatives)
            {
                let mut alternative = state.clone();
                advance_traceback(&mut alternative, operation, start)?;
                pending.push(alternative);
            }
            if traces.len() + pending.len() + 1 > options.max_trace_alternatives {
                // Each pending branch has at least one minimum-cost complete
                // trace. Do not retain a convenient prefix of an oversized set.
                return Ok(None);
            }
            advance_traceback(&mut state, chosen, start)?;
        }
    }
    Ok(Some(traces))
}

fn advance_traceback(state: &mut TracebackState, operation: u8, start: usize) -> Result<()> {
    match operation {
        1 if state.i > 0 && state.j > 0 => {
            state.positions[state.i - 1] = Some(start + state.j - 1);
            state.i -= 1;
            state.j -= 1;
        }
        2 if state.i > 0 => {
            state.insertions.push((start + state.j, state.i - 1));
            state.i -= 1;
        }
        4 if state.j > 0 => {
            state.deletions.push(start + state.j - 1);
            state.j -= 1;
        }
        _ => bail!("invalid final-fragment alignment traceback operation"),
    }
    Ok(())
}

fn banded_align(
    read: &Record,
    context: &[u8],
    start: usize,
    model: &PreparedSite,
    options: FragmentValidationOptions,
    stats: &mut FragmentValidationStats,
) -> Result<MappingOutcome> {
    let n = read.seq.len();
    let distance = options.max_edit_distance;
    let m = context.len().saturating_sub(start).min(n + distance);
    if n == 0 || m < n.saturating_sub(distance) {
        return Ok(MappingOutcome::Complete(Vec::new()));
    }
    let target = &context[start..start + m];
    let mut cells = vec![EMPTY_CELL; (n + 1) * (2 * distance + 1)];
    cells[band_index(0, 0, distance).unwrap()] = Cell {
        cost: 0,
        ways: 1,
        previous: 0,
    };
    // No soft clipping or free terminal gaps: the complete physical read must
    // align. Banded internal substitutions and short indels remain possible.
    for i in 1..=n {
        for j in i.saturating_sub(distance).max(1)..=(i + distance).min(m) {
            add_budget(
                &mut stats.alignment_cells,
                1,
                options.max_total_alignment_cells,
                "alignment cell",
            )?;
            let mut best = EMPTY_CELL;
            for (pi, pj, extra, operation) in [
                (
                    i - 1,
                    j - 1,
                    u16::from(read.seq[i - 1] != target[j - 1]),
                    1_u8,
                ),
                (i - 1, j, 1, 2),
                (i, j - 1, 1, 4),
            ] {
                let Some(index) = band_index(pi, pj, distance) else {
                    continue;
                };
                let previous = cells[index];
                let cost = previous.cost.saturating_add(extra);
                if previous.ways == 0 || cost > distance as u16 {
                    continue;
                }
                if cost < best.cost {
                    best = Cell {
                        cost,
                        ways: previous.ways,
                        previous: operation,
                    };
                } else if cost == best.cost {
                    best.ways = best.ways.saturating_add(previous.ways).min(2);
                    best.previous |= operation;
                }
            }
            cells[band_index(i, j, distance).unwrap()] = best;
        }
    }
    let cells = Arc::new(cells);
    let mut output = Vec::new();
    for end in n.saturating_sub(distance).max(1)..=(n + distance).min(m) {
        let Some(index) = band_index(n - 1, end - 1, distance) else {
            continue;
        };
        let previous = cells[index];
        let cost = previous
            .cost
            .saturating_add(u16::from(read.seq[n - 1] != target[end - 1]));
        if previous.ways == 0 || cost > distance as u16 {
            continue;
        }
        let Some(traces) = traceback_alternatives(
            read, context, &cells, start, end, model, options, stats, false,
        )?
        else {
            return Ok(MappingOutcome::Limited(MappingLimit::TraceAlternatives));
        };
        output.push(Mapping {
            start,
            end: start + end,
            edits: cost as usize,
            traces,
            traceback: (previous.ways > 1).then(|| TracebackPlan {
                cells: Arc::clone(&cells),
            }),
        });
    }
    Ok(MappingOutcome::Complete(output))
}

pub(crate) fn write_fragment_validation_rows(
    mut writer: impl Write,
    rows: &[FragmentValidationRow],
) -> Result<()> {
    writeln!(
        writer,
        "# fragment_validation_schema_version={FRAGMENT_VALIDATION_SCHEMA_VERSION}"
    )?;
    writeln!(writer, "# audit_mode=observational")?;
    writeln!(writer, "# validation_scope=nominated_sites_only")?;
    writeln!(writer, "# assembly_semantics_changed=false")?;
    writeln!(
        writer,
        "# placement_uniqueness_scope=candidate_local_context"
    )?;
    writeln!(
        writer,
        "# missing_or_contradictory_support_does_not_authorize_filtering=true"
    )?;
    writeln!(
        writer,
        "# critical_scope=required_k_plus_one_transition_base_footprint_and_unique_flank_anchors"
    )?;
    writeln!(writer, "# ambiguous_pair_positive_votes=false")?;
    writeln!(writer, "# complete_cooptimal_alternatives_required=true")?;
    writeln!(writer, "site_id\tcandidate_index\tstart\tend\torigin\tcandidate_pairs\tcandidate_pages\tcompatible_fragments\tstart_bins\tmin_transition_support\tambiguous_pairs\tcontradictory_fragments\tlow_quality_pairs\terror_tolerant_fragments\tmapping_limited_pairs\tstatus\treason\tambiguous_outside_site_pairs\tambiguous_same_critical_pairs\tambiguous_conflicting_pairs\tambiguous_limited_pairs\tendpoint_ambiguous_pairs\ttrace_ambiguous_pairs\tcooptimal_joint_alternatives\tambiguity_veto_resolved\tcritical_start\tcritical_end\tleft_flank_start\tright_flank_end\tjoint_minimum_changed_pairs")?;
    for row in rows {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.site_id,
            row.candidate_index,
            row.start,
            row.end,
            row.origin,
            row.candidate_pairs,
            row.candidate_pages,
            row.compatible_fragments,
            row.start_bins,
            row.min_transition_support,
            row.ambiguous_pairs,
            row.contradictory_fragments,
            row.low_quality_pairs,
            row.error_tolerant_fragments,
            row.mapping_limited_pairs,
            row.status,
            row.reason,
            row.ambiguous_outside_site_pairs,
            row.ambiguous_same_critical_pairs,
            row.ambiguous_conflicting_pairs,
            row.ambiguous_limited_pairs,
            row.endpoint_ambiguous_pairs,
            row.trace_ambiguous_pairs,
            row.cooptimal_joint_alternatives,
            row.ambiguity_veto_resolved,
            row.critical_start.map_or_else(String::new, |value| value.to_string()),
            row.critical_end.map_or_else(String::new, |value| value.to_string()),
            row.left_flank_start.map_or_else(String::new, |value| value.to_string()),
            row.right_flank_end.map_or_else(String::new, |value| value.to_string()),
            row.joint_minimum_changed_pairs
        )?;
    }
    Ok(())
}

pub(crate) fn write_fragment_validation_summary(
    mut writer: impl Write,
    stats: &FragmentValidationStats,
) -> Result<()> {
    writeln!(
        writer,
        "fragment_validation_schema_version\t{FRAGMENT_VALIDATION_SCHEMA_VERSION}"
    )?;
    writeln!(writer, "fragment_validation_audit_mode\tobservational")?;
    writeln!(writer, "fragment_validation_scope\tnominated_sites_only")?;
    writeln!(
        writer,
        "fragment_validation_assembly_semantics_changed\tfalse"
    )?;
    writeln!(writer, "fragment_validation_critical_scope\trequired_k_plus_one_transition_base_footprint_and_unique_flank_anchors")?;
    writeln!(
        writer,
        "fragment_validation_ambiguous_pair_positive_votes\tfalse"
    )?;
    writeln!(
        writer,
        "fragment_validation_complete_cooptimal_alternatives_required\ttrue"
    )?;
    writeln!(
        writer,
        "fragment_validation_pair_count_scope\tretrieved_pair_site_associations"
    )?;
    for (name, value) in [
        ("candidates", stats.candidates),
        ("nominated_candidates", stats.nominated_candidates),
        ("nominated_sites", stats.nominated_sites),
        ("queried_sites", stats.queried_sites),
        ("candidate_pair_refs", stats.candidate_pair_refs),
        ("decoded_pages", stats.decoded_pages),
        ("decoded_bytes", stats.decoded_bytes),
        ("context_index_bytes", stats.context_index_bytes),
        ("context_index_candidates", stats.context_index_candidates),
        ("context_indexed_bases", stats.context_indexed_bases),
        ("context_seed_entries", stats.context_seed_entries),
        (
            "context_seed_capacity_bytes",
            stats.context_seed_capacity_bytes,
        ),
        (
            "seed_posting_scan_upper_bound",
            stats.seed_posting_scan_upper_bound,
        ),
        ("alignment_cells", stats.alignment_cells),
        ("traceback_steps", stats.traceback_steps),
        (
            "joint_minimum_changed_pairs",
            stats.joint_minimum_changed_pairs,
        ),
        (
            "cooptimal_joint_alternatives",
            stats.cooptimal_joint_alternatives,
        ),
        ("ambiguous_pairs", stats.ambiguous_pairs),
        (
            "ambiguous_outside_site_pairs",
            stats.ambiguous_outside_site_pairs,
        ),
        (
            "ambiguous_same_critical_pairs",
            stats.ambiguous_same_critical_pairs,
        ),
        (
            "ambiguous_conflicting_pairs",
            stats.ambiguous_conflicting_pairs,
        ),
        ("ambiguous_limited_pairs", stats.ambiguous_limited_pairs),
        ("endpoint_ambiguous_pairs", stats.endpoint_ambiguous_pairs),
        ("trace_ambiguous_pairs", stats.trace_ambiguous_pairs),
        (
            "ambiguity_veto_resolved_sites",
            stats.ambiguity_veto_resolved_sites,
        ),
        ("compatible_sites", stats.compatible_sites),
        ("contradictory_sites", stats.contradictory_sites),
        ("unresolved_sites", stats.unresolved_sites),
    ] {
        writeln!(writer, "fragment_validation_{name}\t{value}")?;
    }
    writeln!(
        writer,
        "fragment_validation_context_index_scope\tunion_of_required_candidate_contexts"
    )?;
    writeln!(writer, "fragment_validation_context_index_byte_semantics\tunique_retained_seed_capacity_shared_headers_site_model_slots_and_transition_counters")?;
    if let Some(options) = stats.effective_options {
        for (name, value) in [
            ("primary_k", options.primary_k),
            ("flank_bases", options.flank_bases),
            ("nomination_stride", options.nomination_stride),
            ("max_sites", options.max_sites),
            ("max_context_bases", options.max_context_bases),
            ("max_site_bases", options.max_site_bases),
            ("max_fragment_bases", options.max_fragment_bases),
            ("max_candidate_pairs", options.max_candidate_pairs),
            ("max_candidate_pages", options.max_candidate_pages),
            (
                "max_total_candidate_pair_refs",
                options.max_total_candidate_pair_refs,
            ),
            ("max_total_decoded_bytes", options.max_total_decoded_bytes),
            (
                "max_total_context_index_bytes",
                options.max_total_context_index_bytes,
            ),
            (
                "max_total_seed_posting_entries",
                options.max_total_seed_posting_entries,
            ),
            (
                "max_total_alignment_cells",
                options.max_total_alignment_cells,
            ),
            ("max_read_bases", options.max_read_bases),
            ("max_placements", options.max_placements),
            ("max_trace_alternatives", options.max_trace_alternatives),
            ("max_joint_alternatives", options.max_joint_alternatives),
            ("max_edit_distance", options.max_edit_distance),
            ("min_pair_support", options.min_pair_support),
            ("min_transition_support", options.min_transition_support),
            ("min_start_bins", options.min_start_bins),
            ("start_bin_width", options.start_bin_width),
            ("min_mean_quality", options.min_mean_quality as usize),
        ] {
            writeln!(writer, "fragment_validation_{name}\t{value}")?;
        }
        writeln!(
            writer,
            "fragment_validation_revcomp_left\t{}",
            options.revcomp_left
        )?;
        writeln!(
            writer,
            "fragment_validation_revcomp_right\t{}",
            options.revcomp_right
        )?;
        writeln!(
            writer,
            "fragment_validation_revcomp_right_affects_paired_views\tfalse"
        )?;
    }
    for (reason, count) in &stats.reason_counts {
        writeln!(writer, "fragment_validation_reason_{reason}\t{count}")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use mintx_cdbg::{
        spectrum_from_counts, BidirectedGraph, GraphOptions, ObservedEdgeIndex, OrientedUnitig,
    };
    use mintx_infer::ConfidenceTier;
    use mintx_kmer::reverse_complement_sequence;
    use mintx_store::{StoreBuilder, StoreConfig};
    use std::sync::atomic::{AtomicU64, Ordering};

    static FIXTURE_COUNTER: AtomicU64 = AtomicU64::new(0);

    fn sequence() -> Vec<u8> {
        sequence_of_len(300)
    }

    fn sequence_of_len(len: usize) -> Vec<u8> {
        let mut state = 271_u64;
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6_364_136_223_846_793_005)
                    .wrapping_add(1);
                b"ACGT"[((state >> 62) & 3) as usize]
            })
            .collect()
    }

    fn transcript(sequence: Vec<u8>) -> Transcript {
        Transcript {
            path: Vec::new(),
            sequence,
            tier: ConfidenceTier::Discovery,
            confidence: 1.0,
            read_support: 12,
            pair_support: 12,
            long_support: 0,
            ambiguous_transitions: 1,
            min_ambiguous_transition_support: 3,
            non_dominant_transitions: 0,
            unsupported_ambiguous_transitions: 0,
            abundance: 0.001,
        }
    }

    fn options() -> FragmentValidationOptions {
        FragmentValidationOptions {
            primary_k: 27,
            flank_bases: 54,
            nomination_stride: 27,
            max_context_bases: 512,
            max_fragment_bases: 240,
            ..FragmentValidationOptions::default()
        }
    }

    fn site() -> Site {
        Site {
            candidate_index: 0,
            start: 140,
            end: 150,
            origin: "truth_known_test_join",
        }
    }

    fn records(sequence: &[u8], starts: &[(usize, usize)]) -> Vec<(Record, Record)> {
        starts
            .iter()
            .enumerate()
            .map(|(index, &(up, down))| {
                let left = Record {
                    id: format!("p{index}/1"),
                    seq: sequence[up..up + 101].to_vec(),
                    qual: Some(vec![b'I'; 101]),
                };
                let right = Record {
                    id: format!("p{index}/2"),
                    seq: reverse_complement_sequence(&sequence[down..down + 101]),
                    qual: Some(vec![b'I'; 101]),
                };
                (left, right)
            })
            .collect()
    }

    fn run(
        sequence: Vec<u8>,
        records: Vec<(Record, Record)>,
        options: FragmentValidationOptions,
    ) -> Result<(Vec<FragmentValidationRow>, FragmentValidationStats)> {
        options.validate()?;
        with_store(&records, |store| {
            audit_sites(store, &[transcript(sequence)], &[site()], options)
        })
    }

    fn with_store<T>(
        records: &[(Record, Record)],
        action: impl FnOnce(&mut PairStore) -> Result<T>,
    ) -> Result<T> {
        let root = std::env::temp_dir().join(format!(
            "mintx-fragment-validation-{}-{}",
            std::process::id(),
            FIXTURE_COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        let mut builder = StoreBuilder::create(
            &root,
            StoreConfig {
                seeds: ClosedSyncmerConfig { k: 21, s: 11 },
                page_target_bytes: 4096,
                max_read_len: 128,
                max_record_id_len: 64,
                max_sort_records: 16,
                merge_fan_in: 2,
                io_buffer_bytes: 4096,
            },
        )?;
        for (left, right) in records {
            builder.push_records(left, right)?;
        }
        builder.finish()?;
        let result = (|| {
            let mut store = PairStore::open(&root)?;
            action(&mut store)
        })();
        std::fs::remove_dir_all(root)?;
        result
    }

    #[test]
    fn true_physical_fr_fragments_preserve_both_flags_sequence_and_quality() {
        let sequence = sequence();
        let original = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        let mut expected = None;
        for revcomp_left in [false, true] {
            for revcomp_right in [false, true] {
                let mut records = original.clone();
                if revcomp_left {
                    for (left, _) in &mut records {
                        left.reverse_complement_in_place();
                    }
                }
                let (rows, stats) = run(
                    sequence.clone(),
                    records,
                    FragmentValidationOptions {
                        revcomp_left,
                        revcomp_right,
                        ..options()
                    },
                )
                .unwrap();
                assert_eq!(rows[0].status, "compatible");
                assert_eq!(rows[0].compatible_fragments, 3);
                assert_eq!(rows[0].start_bins, 3);
                assert_eq!(rows[0].min_transition_support, 3);
                assert_eq!(stats.decoded_pages, 1);
                let mut tsv = Vec::new();
                write_fragment_validation_rows(&mut tsv, &rows).unwrap();
                if let Some(expected) = &expected {
                    assert_eq!(&tsv, expected);
                } else {
                    expected = Some(tsv);
                }
            }
        }
    }

    #[test]
    fn pcr_duplicates_do_not_create_independent_fragment_support() {
        let sequence = sequence();
        let (rows, _) = run(
            sequence.clone(),
            records(&sequence, &[(48, 112); 3]),
            options(),
        )
        .unwrap();
        assert_eq!(rows[0].compatible_fragments, 1);
        assert_eq!(rows[0].status, "unresolved");
        assert_eq!(rows[0].reason, "insufficient_independent_fragments");
    }

    #[test]
    fn complete_read_alignment_rejects_a_clipped_anchor_impostor() {
        let sequence = sequence();
        let mut records = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        for (left, _) in &mut records {
            for offset in [2, 6, 10, 14, 18, 22] {
                left.seq[offset] = if left.seq[offset] == b'A' { b'C' } else { b'A' };
            }
        }
        let (rows, _) = run(sequence, records, options()).unwrap();
        assert_eq!(rows[0].compatible_fragments, 0);
        assert_ne!(rows[0].status, "compatible");
    }

    #[test]
    fn individually_unique_mates_cannot_override_wrong_fr_geometry() {
        let sequence = sequence();
        let (rows, _) = run(
            sequence.clone(),
            records(&sequence, &[(112, 48), (128, 64), (144, 80)]),
            options(),
        )
        .unwrap();
        assert_eq!(rows[0].compatible_fragments, 0);
        assert_eq!(rows[0].contradictory_fragments, 3);
        assert_eq!(rows[0].status, "local_contradiction");
    }

    #[test]
    fn isolated_substitution_outside_flanks_and_site_is_tolerated() {
        let sequence = sequence();
        let mut records = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        for (left, _) in &mut records {
            left.seq[2] = if left.seq[2] == b'A' { b'C' } else { b'A' };
        }
        let (rows, _) = run(sequence, records, options()).unwrap();
        assert_eq!(rows[0].status, "compatible");
        assert_eq!(rows[0].error_tolerant_fragments, 3);
    }

    #[test]
    fn short_internal_indel_outside_flanks_preserves_target_coordinates() {
        let sequence = sequence();
        let mut records = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        for (left, _) in &mut records {
            let base = *b"ACGT"
                .iter()
                .find(|&&base| base != left.seq[1] && base != left.seq[2])
                .unwrap();
            left.seq.insert(2, base);
            left.qual.as_mut().unwrap().insert(2, b'I');
        }
        let (rows, _) = run(sequence, records, options()).unwrap();
        assert_eq!(rows[0].status, "compatible");
        assert_eq!(rows[0].compatible_fragments, 3);
        assert_eq!(rows[0].error_tolerant_fragments, 3);
    }

    #[test]
    fn critical_low_quality_base_cannot_borrow_read_mean_quality() {
        let sequence = sequence();
        let starts = [(48, 112), (64, 128), (80, 144)];
        let mut records = records(&sequence, &starts);
        for ((left, right), &(up, down)) in records.iter_mut().zip(&starts) {
            if (up..up + 101).contains(&145) {
                left.qual.as_mut().unwrap()[145 - up] = b'!';
            }
            if (down..down + 101).contains(&145) {
                right.qual.as_mut().unwrap()[100 - (145 - down)] = b'!';
            }
        }
        for revcomp_left in [false, true] {
            for revcomp_right in [false, true] {
                let mut records = records.clone();
                if revcomp_left {
                    for (left, _) in &mut records {
                        left.reverse_complement_in_place();
                    }
                }
                let (rows, _) = run(
                    sequence.clone(),
                    records,
                    FragmentValidationOptions {
                        revcomp_left,
                        revcomp_right,
                        ..options()
                    },
                )
                .unwrap();
                assert_eq!(rows[0].compatible_fragments, 3);
                assert_eq!(rows[0].min_transition_support, 0);
                assert_eq!(rows[0].reason, "unsupported_or_low_quality_site_transition");
            }
        }
    }

    #[test]
    fn aligned_mismatch_cannot_supply_an_observed_site_transition() {
        let sequence = sequence();
        let starts = [(48, 112), (64, 128), (80, 144)];
        let mut records = records(&sequence, &starts);
        let alternate = if sequence[145] == b'A' { b'C' } else { b'A' };
        for ((left, right), &(up, down)) in records.iter_mut().zip(&starts) {
            if (up..up + 101).contains(&145) {
                left.seq[145 - up] = alternate;
            }
            if (down..down + 101).contains(&145) {
                right.seq[100 - (145 - down)] = reverse_complement_sequence(&[alternate])[0];
            }
        }
        let (rows, _) = run(sequence, records, options()).unwrap();
        assert_eq!(rows[0].compatible_fragments, 3);
        assert_eq!(rows[0].min_transition_support, 0);
        assert_eq!(rows[0].reason, "unsupported_or_low_quality_site_transition");
    }

    fn endpoint_ambiguity_fixture(critical: bool) -> (Vec<u8>, Vec<(Record, Record)>) {
        let mut sequence = sequence();
        let position = if critical { 146 } else { 210 };
        sequence[position..position + 6].copy_from_slice(b"ACGCCC");
        let mut pairs = records(&sequence, &[(48, 112), (64, 128), (80, 144), (48, 112)]);
        if critical {
            pairs[3].0.seq[100] = b'C';
        } else {
            // A final normalized C can be substituted for G, or aligned by a
            // one-base internal gap on either side. All three scores are one.
            pairs[3].1.seq[0] = b'G';
        }
        (sequence, pairs)
    }

    fn indel_ambiguity_fixture(critical: bool) -> (Vec<u8>, Vec<(Record, Record)>) {
        let mut sequence = sequence();
        let position = if critical { 143 } else { 51 };
        sequence[position - 1] = b'C';
        sequence[position..position + 5].fill(b'A');
        sequence[position + 5] = b'C';
        let mut pairs = records(&sequence, &[(48, 112), (64, 128), (80, 144), (48, 112)]);
        pairs[3].0.seq.insert(position - 48 + 2, b'A');
        pairs[3]
            .0
            .qual
            .as_mut()
            .unwrap()
            .insert(position - 48 + 2, b'I');
        (sequence, pairs)
    }

    #[test]
    fn uncertain_endpoints_outside_critical_scope_do_not_veto_or_vote() {
        let (sequence, pairs) = endpoint_ambiguity_fixture(false);
        let (rows, stats) = run(sequence, pairs, options()).unwrap();
        let row = &rows[0];
        assert_eq!(row.compatible_fragments, 3);
        assert_eq!(row.start_bins, 3);
        assert_eq!(row.min_transition_support, 3);
        assert_eq!(row.endpoint_ambiguous_pairs, 1);
        assert_eq!(row.ambiguous_outside_site_pairs, 1);
        assert_eq!(row.ambiguous_conflicting_pairs, 0);
        assert_eq!(row.status, "compatible");
        assert!(row.ambiguity_veto_resolved);
        assert_eq!(stats.ambiguity_veto_resolved_sites, 1);
    }

    #[test]
    fn cooptimal_critical_endpoint_interpretations_still_veto() {
        let (sequence, pairs) = endpoint_ambiguity_fixture(true);
        let (rows, _) = run(sequence, pairs, options()).unwrap();
        let row = &rows[0];
        assert_eq!(row.compatible_fragments, 3);
        assert_eq!(row.min_transition_support, 3);
        assert_eq!(row.endpoint_ambiguous_pairs, 1);
        assert_eq!(row.ambiguous_conflicting_pairs, 1);
        assert_eq!(row.ambiguous_outside_site_pairs, 0);
        assert_eq!(row.reason, "ambiguous_joint_fragment_placement");
        assert!(!row.ambiguity_veto_resolved);
    }

    #[test]
    fn indel_traces_outside_and_inside_critical_scope_are_distinguished() {
        for critical in [false, true] {
            let (sequence, pairs) = indel_ambiguity_fixture(critical);
            let (rows, _) = run(sequence, pairs, options()).unwrap();
            let row = &rows[0];
            assert_eq!(row.compatible_fragments, 3);
            assert_eq!(row.trace_ambiguous_pairs, 1);
            assert!(row.cooptimal_joint_alternatives >= 9); // three single + six tied traces
            assert_eq!(row.ambiguous_outside_site_pairs, usize::from(!critical));
            assert_eq!(row.ambiguous_conflicting_pairs, usize::from(critical));
            assert_eq!(
                row.status,
                if critical { "unresolved" } else { "compatible" }
            );
        }
    }

    #[test]
    fn ambiguity_enumeration_limits_remain_unresolved_with_three_good_fragments() {
        for trace_limit in [true, false] {
            let (sequence, pairs) = if trace_limit {
                indel_ambiguity_fixture(false)
            } else {
                endpoint_ambiguity_fixture(false)
            };
            let options = FragmentValidationOptions {
                max_trace_alternatives: if trace_limit { 1 } else { 64 },
                max_joint_alternatives: if trace_limit { 4096 } else { 1 },
                ..options()
            };
            let (rows, _) = run(sequence, pairs, options).unwrap();
            let row = &rows[0];
            assert_eq!(row.compatible_fragments, 3);
            assert_eq!(row.ambiguous_limited_pairs, 1);
            assert_eq!(row.reason, "cooptimal_alternative_enumeration_limit");
            assert_eq!(row.status, "unresolved");
            assert!(!row.ambiguity_veto_resolved);
        }
    }

    #[test]
    fn repeated_locally_irrelevant_ambiguous_pairs_cannot_replace_a_third_fragment() {
        let (sequence, pairs) = endpoint_ambiguity_fixture(false);
        let mut duplicates = vec![pairs[1].clone(), pairs[2].clone()];
        duplicates.extend(std::iter::repeat_n(pairs[3].clone(), 7));
        let (rows, _) = run(sequence, duplicates, options()).unwrap();
        let row = &rows[0];
        assert_eq!(row.compatible_fragments, 2);
        assert_eq!(row.start_bins, 2);
        assert_eq!(row.min_transition_support, 2);
        assert_eq!(row.ambiguous_outside_site_pairs, 7);
        assert_eq!(row.reason, "insufficient_independent_fragments");
        assert_eq!(row.status, "unresolved");
    }

    #[test]
    fn traceback_retains_every_homopolymer_optimum_without_repeating_dp_cells() {
        let (sequence, pairs) = indel_ambiguity_fixture(false);
        with_store(&pairs, |store| {
            let mut row = FragmentValidationRow::for_site(0, &site());
            let mut stats = FragmentValidationStats::default();
            let model =
                prepare_site(store, &sequence, &site(), options(), &mut row, &mut stats)?.unwrap();
            let read = &pairs[3].0;
            let MappingOutcome::Complete(mut mappings) =
                banded_align(read, &sequence, 48, &model, options(), &mut stats)?
            else {
                panic!("complete six-trace oracle must fit bounds")
            };
            let indices = mappings
                .iter()
                .enumerate()
                .filter_map(|(index, mapping)| (mapping.edits == 1).then_some(index))
                .collect::<Vec<_>>();
            assert_eq!(indices.len(), 1);
            assert!(complete_mapping_traces(
                &mut mappings[indices[0]],
                read,
                &sequence,
                &model,
                options(),
                &mut stats
            )?);
            let best = [&mappings[indices[0]]];
            assert_eq!(best[0].end, 149);
            // Five target A bases versus six raw A bases admit exactly six
            // distinct choices of the inserted raw A. Terminal bases differ.
            assert_eq!(best[0].traces.len(), 6);
            assert!(best[0]
                .traces
                .iter()
                .all(|trace| { trace.critical_path == best[0].traces[0].critical_path }));
            let n = read.seq.len();
            let d = options().max_edit_distance;
            let m = sequence.len().saturating_sub(48).min(n + d);
            let original_cell_work: usize = (1..=n)
                .map(|i| (i + d).min(m) - i.saturating_sub(d).max(1) + 1)
                .sum();
            assert_eq!(stats.alignment_cells, original_cell_work);
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn critical_raw_explanation_and_fr_phase_are_compared_across_all_alternatives() {
        let (sequence, pairs) = indel_ambiguity_fixture(false);
        with_store(&pairs, |store| {
            let mut row = FragmentValidationRow::for_site(0, &site());
            let mut stats = FragmentValidationStats::default();
            let model =
                prepare_site(store, &sequence, &site(), options(), &mut row, &mut stats)?.unwrap();
            let pair = store.fetch_pairs(&[mintx_store::PairId(0)])?;
            let views = normalized_views(&pair[0], false, false);
            let MappingOutcome::Complete(up) =
                banded_align(&views[0].0, &sequence, 48, &model, options(), &mut stats)?
            else {
                panic!("fixture mapping")
            };
            let MappingOutcome::Complete(down) =
                banded_align(&views[0].1, &sequence, 112, &model, options(), &mut stats)?
            else {
                panic!("fixture mapping")
            };
            let up = &up.iter().find(|mapping| mapping.edits == 0).unwrap().traces[0];
            let down = &down
                .iter()
                .find(|mapping| mapping.edits == 0)
                .unwrap()
                .traces[0];
            let endpoint = JointEndpoint {
                view: 0,
                upstream: 0,
                downstream: 0,
                start: 48,
                end: 213,
                edits: 0,
                compatible_geometry: true,
            };
            let alternate_phase = JointEndpoint {
                view: 1,
                ..endpoint
            };
            let mut equivalent = up.clone();
            // Same physical-target raw-base/Q and k+1 explanation, a different
            // raw offset in an indistinguishable repeated base.
            equivalent.critical_path[0].read_offset += 1;
            let original = JointAlternative {
                endpoint: &endpoint,
                upstream: up,
                downstream: down,
            };
            let same = JointAlternative {
                endpoint: &endpoint,
                upstream: &equivalent,
                downstream: down,
            };
            assert_eq!(
                classify_ambiguity(&[original, same]),
                AmbiguityScope::SameCriticalExplanation
            );
            let original = JointAlternative {
                endpoint: &endpoint,
                upstream: up,
                downstream: down,
            };
            let opposite = JointAlternative {
                endpoint: &alternate_phase,
                upstream: up,
                downstream: down,
            };
            assert_eq!(
                classify_ambiguity(&[original, opposite]),
                AmbiguityScope::ConflictingCriticalExplanation
            );
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn fully_enumerated_background_pair_has_no_votes_or_site_veto() {
        let mut sequence = sequence();
        sequence[87..93].copy_from_slice(b"ACGCCC");
        let mut pairs = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        let left = Record {
            id: "background/1".into(),
            seq: sequence[0..40].to_vec(),
            qual: Some(vec![b'I'; 40]),
        };
        let mut right = Record {
            id: "background/2".into(),
            seq: reverse_complement_sequence(&sequence[50..90]),
            qual: Some(vec![b'I'; 40]),
        };
        right.seq[0] = b'G';
        pairs.push((left, right));
        with_store(&pairs, |store| {
            let mut row = FragmentValidationRow::for_site(0, &site());
            let mut stats = FragmentValidationStats::default();
            let mut model =
                prepare_site(store, &sequence, &site(), options(), &mut row, &mut stats)?.unwrap();
            let mut seeds = closed_syncmer_seeds(&sequence, model.seed_config)
                .into_iter()
                .map(|seed| (seed.key, seed.position))
                .collect::<Vec<_>>();
            seeds.sort_unstable();
            model.context_seeds = Some(Arc::new(seeds));
            let mut evidence = SiteEvidence {
                transitions: vec![0; model.transitions.len()],
                ..SiteEvidence::default()
            };
            for pair in store.fetch_pairs(&[
                mintx_store::PairId(0),
                mintx_store::PairId(1),
                mintx_store::PairId(2),
                mintx_store::PairId(3),
            ])? {
                inspect_pair(
                    &pair,
                    &sequence,
                    &model,
                    &mut evidence,
                    options(),
                    &mut stats,
                )?;
            }
            assert_eq!(evidence.fragments.len(), 3);
            assert_eq!(evidence.start_bins.len(), 3);
            assert_eq!(evidence.transitions.iter().copied().min(), Some(3));
            assert_eq!(evidence.ambiguous_outside_site_pairs, 1);
            assert_eq!(evidence.ambiguous_conflicting_pairs, 0);
            assert_eq!(evidence.endpoint_ambiguous_pairs, 1);
            assert_eq!(evidence.mapping_limited_pairs, 0);
            Ok(())
        })
        .unwrap();
    }

    #[test]
    fn background_phase_differences_are_irrelevant_but_one_sided_intersection_conflicts() {
        let background = MappingTrace {
            observed_transitions: vec![10, 11],
            flank_support: 0,
            critical_path: Vec::new(),
            critical_bases: Vec::new(),
            critical_transitions: Vec::new(),
        };
        let endpoint = JointEndpoint {
            view: 0,
            upstream: 0,
            downstream: 0,
            start: 0,
            end: 90,
            edits: 1,
            compatible_geometry: true,
        };
        let alternate = JointEndpoint {
            view: 1,
            end: 89,
            compatible_geometry: false,
            ..endpoint
        };
        let make = |endpoint| JointAlternative {
            endpoint,
            upstream: &background,
            downstream: &background,
        };
        assert_eq!(
            classify_ambiguity(&[make(&endpoint), make(&alternate)]),
            AmbiguityScope::OutsideSite
        );
        let mut crossing = background.clone();
        crossing.critical_bases.push((145, 0, b'A', true));
        crossing.critical_path.push(CriticalToken {
            position: 145,
            kind: 0,
            base: b'A',
            high_quality: true,
            read_offset: 23,
        });
        let crossing = JointAlternative {
            endpoint: &endpoint,
            upstream: &crossing,
            downstream: &background,
        };
        assert_eq!(
            classify_ambiguity(&[make(&endpoint), crossing]),
            AmbiguityScope::ConflictingCriticalExplanation
        );
    }

    #[test]
    fn schema_two_declares_critical_coordinates_ambiguity_partition_and_non_voting_scope() {
        let (sequence, pairs) = endpoint_ambiguity_fixture(false);
        let (rows, stats) = run(sequence, pairs, options()).unwrap();
        let row = &rows[0];
        assert_eq!(row.critical_start, Some(113));
        assert_eq!(row.critical_end, Some(177));
        assert_eq!(row.left_flank_start, Some(86));
        assert_eq!(row.right_flank_end, Some(204));
        assert_eq!(row.joint_minimum_changed_pairs, 0);
        assert_eq!(
            row.ambiguous_pairs,
            row.ambiguous_outside_site_pairs
                + row.ambiguous_same_critical_pairs
                + row.ambiguous_conflicting_pairs
                + row.ambiguous_limited_pairs
        );
        let mut writer = Vec::new();
        write_fragment_validation_rows(&mut writer, &rows).unwrap();
        let text = String::from_utf8(writer).unwrap();
        assert!(text.contains("# fragment_validation_schema_version=2\n"));
        assert!(text.contains("# ambiguous_pair_positive_votes=false\n"));
        let data = text
            .lines()
            .filter(|line| !line.starts_with('#'))
            .collect::<Vec<_>>();
        assert_eq!(data.len(), 2);
        let names = data[0].split('\t').collect::<Vec<_>>();
        let values = data[1].split('\t').collect::<Vec<_>>();
        assert_eq!(names.len(), 30);
        assert_eq!(names.len(), values.len());
        assert_eq!(
            values[names
                .iter()
                .position(|name| *name == "critical_start")
                .unwrap()],
            "113"
        );
        assert_eq!(
            values[names
                .iter()
                .position(|name| *name == "ambiguity_veto_resolved")
                .unwrap()],
            "true"
        );
        let mut writer = Vec::new();
        write_fragment_validation_summary(&mut writer, &stats).unwrap();
        let text = String::from_utf8(writer).unwrap();
        assert!(text.contains("fragment_validation_ambiguous_outside_site_pairs\t1\n"));
        assert!(text.contains("fragment_validation_ambiguity_veto_resolved_sites\t1\n"));
        assert!(text.contains("fragment_validation_joint_minimum_changed_pairs\t0\n"));
        assert!(text.contains("fragment_validation_max_trace_alternatives\t64\n"));
        assert!(text.contains("fragment_validation_max_joint_alternatives\t4096\n"));
    }

    #[test]
    fn repetitive_flanks_and_placement_caps_remain_unresolved() {
        let sequence = sequence();
        let records = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        let repeated = [sequence.clone(), sequence.clone()].concat();
        let (rows, _) = run(repeated, records.clone(), options()).unwrap();
        assert_eq!(rows[0].reason, "non_unique_candidate_flanks");
        let (rows, _) = run(
            sequence,
            records,
            FragmentValidationOptions {
                max_placements: 1,
                ..options()
            },
        )
        .unwrap();
        assert_eq!(rows[0].reason, "mapping_model_or_placement_limit");
        assert_eq!(rows[0].status, "unresolved");
    }

    #[test]
    fn local_query_and_global_payload_or_alignment_budgets_never_pass() {
        let sequence = sequence();
        let records = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        let (rows, _) = run(
            sequence.clone(),
            records.clone(),
            FragmentValidationOptions {
                max_candidate_pairs: 2,
                ..options()
            },
        )
        .unwrap();
        assert_eq!(rows[0].reason, "local_query_budget_exceeded");
        for options in [
            FragmentValidationOptions {
                max_total_decoded_bytes: 1,
                ..options()
            },
            FragmentValidationOptions {
                max_total_alignment_cells: 1,
                ..options()
            },
        ] {
            let error = run(sequence.clone(), records.clone(), options).unwrap_err();
            assert!(error.to_string().contains("budget exceeded"));
        }
    }

    #[test]
    fn nomination_finds_appended_core_boundaries_without_reference_sequences() {
        let sequence = sequence();
        let k = 11;
        let core = &sequence[64..200];
        let counts = core
            .windows(k)
            .map(|window| (window, 8))
            .collect::<Vec<_>>();
        let mut dbg = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, k),
            k,
            GraphOptions::default(),
        )
        .unwrap();
        let mut observed = ObservedEdgeIndex::new(&dbg).unwrap();
        observed.ingest(core);
        dbg.retain_observed_edges(&observed.into_masks());
        let graph = UnitigGraph::build(&dbg).unwrap();
        let mut candidate = transcript(
            [
                sequence[..17].to_vec(),
                core.to_vec(),
                sequence[250..263].to_vec(),
            ]
            .concat(),
        );
        candidate.path = (0..graph.store.len())
            .flat_map(|id| [true, false].map(|forward| OrientedUnitig { id, forward }))
            .find(|unitig| graph.store.sequence(unitig.id, unitig.forward) == core)
            .map(|unitig| vec![unitig])
            .unwrap();
        let placements = PlacementIndex::build(&graph, k);
        let sites = nominate_sites(
            &graph,
            &placements,
            &[candidate],
            FragmentValidationOptions {
                primary_k: k,
                flank_bases: 22,
                nomination_stride: k,
                ..options()
            },
        )
        .unwrap();
        assert!(sites.iter().any(|site| site.start == 17
            && site.end == 17
            && site.origin == "core_prefix_boundary"));
        assert!(sites
            .iter()
            .any(|site| site.start == 17 + core.len() && site.origin == "core_suffix_boundary"));
    }

    #[test]
    fn multi_edge_nomination_uses_materialized_k_overlap_coordinates() {
        let sequence = sequence();
        let k = 11;
        let mut molecules = vec![sequence.clone()];
        for position in (40..270).step_by(24) {
            let mut alternate = sequence.clone();
            alternate[position] = if alternate[position] == b'A' {
                b'C'
            } else {
                b'A'
            };
            molecules.push(alternate);
        }
        let counts = molecules
            .iter()
            .flat_map(|sequence| sequence.windows(k).map(|window| (window, 8)))
            .collect::<Vec<_>>();
        let mut dbg = BidirectedGraph::from_spectrum(
            &spectrum_from_counts(&counts, k),
            k,
            GraphOptions::default(),
        )
        .unwrap();
        let mut observed = ObservedEdgeIndex::new(&dbg).unwrap();
        for molecule in &molecules {
            observed.ingest(molecule);
        }
        dbg.retain_observed_edges(&observed.into_masks());
        let graph = UnitigGraph::build(&dbg).unwrap();
        let placements = PlacementIndex::build(&graph, k);
        let path = placements.thread(&sequence, &graph);
        assert!(
            path.len() > 6,
            "fixture must cross multiple actual branch edges"
        );
        assert_eq!(graph.materialize_path(&path, k).unwrap(), sequence);
        let mut retained = transcript(sequence.clone());
        retained.path = path.clone();
        let candidates = [retained, transcript(sequence.clone())];
        let settings = FragmentValidationOptions {
            primary_k: k,
            flank_bases: 22,
            nomination_stride: k,
            ..options()
        };
        let sites = nominate_sites(&graph, &placements, &candidates, settings).unwrap();
        let mut expected: Vec<(usize, usize)> = Vec::new();
        for (index, pair) in path.windows(2).enumerate() {
            if graph.successors(pair[0]).len() > 1 || graph.predecessors(pair[1]).len() > 1 {
                // Use graph materialization itself, independently of nomination's
                // incremental cursor, to determine the shared boundary interval.
                let end = graph.materialize_path(&path[..index + 1], k).unwrap().len();
                let start = end - k;
                if let Some(last) = expected.last_mut().filter(|last| start <= last.1) {
                    last.1 = last.1.max(end);
                } else {
                    expected.push((start, end));
                }
            }
        }
        assert!(expected.len() > 3);
        let actual = sites
            .iter()
            .filter(|site| site.candidate_index == 0)
            .map(|site| {
                assert_eq!(site.origin, "nominated_primary_branch");
                (site.start, site.end)
            })
            .collect::<Vec<_>>();
        assert_eq!(actual, expected);
        assert!(sites
            .iter()
            .all(|site| site.start <= site.end && site.end <= sequence.len()));
        assert!(sites.iter().any(|site| site.candidate_index == 1));
        // With only single-edge fixtures, a k-1 cursor can appear plausible;
        // this fixture also checks the final branch against the actual sequence.
        assert!(actual.last().unwrap().1 <= sequence.len());
    }

    #[test]
    fn chunked_union_seeds_equal_independent_context_selection_at_every_boundary() {
        let mut sequence = sequence_of_len(2500);
        sequence[910] = b'N';
        let config = ClosedSyncmerConfig { k: 21, s: 11 };
        let ranges = [100..990, 1600..2000];
        let mut oracle = ranges
            .iter()
            .flat_map(|range| {
                closed_syncmer_seeds(&sequence[range.clone()], config)
                    .into_iter()
                    .map(|seed| (seed.key, seed.position + range.start))
            })
            .collect::<Vec<_>>();
        oracle.sort_unstable();
        for width in [21, 22, 43, 512, 2048] {
            let mut actual = Vec::new();
            for_each_context_seed(&sequence, &ranges, config, width, |key, position| {
                actual.push((key, position));
                Ok(())
            })
            .unwrap();
            actual.sort_unstable();
            assert_eq!(actual, oracle, "chunk width {width}");
        }
    }

    #[test]
    fn shared_candidate_indexes_preserve_legacy_retrieval_diagonals_and_site_results() {
        let mut sequence = sequence_of_len(2500);
        // A remote exact seed block is indexed for another valid context. It
        // must never contribute a diagonal outside the current site's range.
        let remote_seed_block = sequence[48..85].to_vec();
        sequence[1980..2017].copy_from_slice(&remote_seed_block);
        let sites = [
            Site {
                start: 138,
                end: 148,
                ..site()
            },
            site(),
            Site {
                start: 142,
                end: 152,
                ..site()
            },
            Site {
                start: 1800,
                end: 1810,
                ..site()
            },
        ];
        let mut pairs = records(&sequence, &[(48, 112), (64, 128), (80, 144)]);
        pairs.extend(records(
            &sequence,
            &[(1708, 1772), (1724, 1788), (1740, 1804)],
        ));
        pairs[0].0.seq[2] = if pairs[0].0.seq[2] == b'A' {
            b'C'
        } else {
            b'A'
        };
        let candidates = [transcript(sequence.clone())];
        let settings = options();
        with_store(&pairs, |store| {
            let (shared_rows, shared_stats) = audit_sites_with_indexes(
                store,
                &candidates,
                &sites,
                settings,
                ContextIndexMode::Shared,
            )?;
            let (oracle_rows, oracle_stats) = audit_sites_with_indexes(
                store,
                &candidates,
                &sites,
                settings,
                ContextIndexMode::PerSiteOracle,
            )?;
            let serialize = |rows: &[FragmentValidationRow]| {
                let mut output = Vec::new();
                write_fragment_validation_rows(&mut output, rows).unwrap();
                output
            };
            assert_eq!(serialize(&shared_rows), serialize(&oracle_rows));
            assert!(shared_rows.iter().all(|row| row.status == "compatible"));
            assert!(shared_rows.iter().all(|row| row.compatible_fragments == 3));
            assert_eq!(
                shared_stats.candidate_pair_refs,
                oracle_stats.candidate_pair_refs
            );
            assert_eq!(shared_stats.decoded_bytes, oracle_stats.decoded_bytes);
            assert_eq!(shared_stats.alignment_cells, oracle_stats.alignment_cells);
            assert_eq!(
                shared_stats.seed_posting_scan_upper_bound,
                oracle_stats.seed_posting_scan_upper_bound
            );
            assert_eq!(shared_stats.context_index_candidates, 1);
            assert_eq!(shared_stats.context_indexed_bases, 882);
            assert!(shared_stats.context_indexed_bases < sequence.len());
            assert!(shared_stats.context_index_bytes < oracle_stats.context_index_bytes);
            let make_models = || -> Result<Vec<Option<PreparedSite>>> {
                let mut scratch_stats = FragmentValidationStats::default();
                sites
                    .iter()
                    .enumerate()
                    .map(|(id, site)| {
                        let mut row = FragmentValidationRow::for_site(id, site);
                        prepare_site(
                            store,
                            &sequence,
                            site,
                            settings,
                            &mut row,
                            &mut scratch_stats,
                        )
                    })
                    .collect()
            };
            let mut shared_models = make_models()?;
            let mut oracle_models = make_models()?;
            attach_shared_context_indexes(
                &candidates,
                &sites,
                &mut shared_models,
                settings,
                &mut FragmentValidationStats::default(),
            )?;
            attach_per_site_oracle_indexes(
                &candidates,
                &sites,
                &mut oracle_models,
                settings,
                &mut FragmentValidationStats::default(),
            )?;
            assert!(Arc::ptr_eq(
                shared_models[0]
                    .as_ref()
                    .unwrap()
                    .context_seeds
                    .as_ref()
                    .unwrap(),
                shared_models[3]
                    .as_ref()
                    .unwrap()
                    .context_seeds
                    .as_ref()
                    .unwrap(),
            ));
            for (shared, oracle) in shared_models.iter().zip(&oracle_models) {
                for (left, right) in &pairs {
                    let pair = ReadPair {
                        pair_id: mintx_store::PairId(0),
                        left: left.clone(),
                        right: right.clone(),
                    };
                    for (up, down) in normalized_views(&pair, false, true) {
                        for read in [&up, &down] {
                            assert_eq!(
                                read_candidate_starts(
                                    read,
                                    &sequence,
                                    shared.as_ref().unwrap(),
                                    settings
                                ),
                                read_candidate_starts(
                                    read,
                                    &sequence,
                                    oracle.as_ref().unwrap(),
                                    settings
                                ),
                            );
                        }
                    }
                }
            }
            let tight = FragmentValidationOptions {
                max_total_context_index_bytes: shared_stats.context_index_bytes,
                ..settings
            };
            let (tight_rows, _) = audit_sites_with_indexes(
                store,
                &candidates,
                &sites,
                tight,
                ContextIndexMode::Shared,
            )?;
            assert_eq!(serialize(&tight_rows), serialize(&shared_rows));
            let error = audit_sites_with_indexes(
                store,
                &candidates,
                &sites,
                tight,
                ContextIndexMode::PerSiteOracle,
            )
            .unwrap_err();
            assert!(error
                .to_string()
                .contains("context index bytes budget exceeded"));
            Ok(())
        })
        .unwrap();
    }
}
