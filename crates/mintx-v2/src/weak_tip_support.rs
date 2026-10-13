//! Opt-in local retention evidence for existing count-two/Q30 graph tips.
//!
//! Two distinct input pairs are not a biological molecule-independence or
//! full-path certificate. This preserves existing nodes, adds no sequence,
//! does not lower counting thresholds, and leaves the three-fragment patch
//! certificate unchanged. Unrepresented carrier tails never receive votes.

use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;

use anyhow::{bail, Result};
use mintx_cdbg::{BidirectedGraph, GraphOptions, WeakTipSnapshot};
use mintx_io::Record;
use mintx_kmer::{
    canonical_bits, decode_base, encode_kmer, for_each_canonical_kmer, reverse_complement_bits,
    reverse_complement_sequence,
};
use mintx_store::{
    closed_syncmer_seeds, MatchMode, PairId, PairStore, QueryOutcome, ReadPair, SeedKey,
};

#[derive(Debug, Clone, Copy)]
pub(crate) struct WeakTipSupportOptions {
    pub max_context_bases: usize,
    pub max_fragment_bases: usize,
    pub max_snapshot_bases: usize,
    pub max_total_context_bases: usize,
    pub max_candidate_pairs: usize,
    pub max_candidate_pages: usize,
    pub max_total_candidate_pair_refs: usize,
    pub min_base_quality: u8,
    pub revcomp_left: bool,
}

impl Default for WeakTipSupportOptions {
    fn default() -> Self {
        Self {
            max_context_bases: 600,
            max_fragment_bases: 600,
            max_snapshot_bases: 8 * 1024 * 1024,
            max_total_context_bases: 64 * 1024 * 1024,
            max_candidate_pairs: 1000,
            max_candidate_pages: 256,
            max_total_candidate_pair_refs: 1_000_000,
            min_base_quality: 30,
            revcomp_left: false,
        }
    }
}

#[derive(Debug, Default)]
pub(crate) struct WeakTipSupportStats {
    pub snapshot_regions: usize,
    pub queried_regions: usize,
    pub candidate_pair_refs: usize,
    pub decoded_pages: usize,
    pub context_bases: usize,
    pub protected_regions: usize,
    pub protected_keys: usize,
}

pub(crate) struct WeakTipSupportAudit {
    pub protected_keys: HashSet<u128>,
    pub rows: Vec<WeakTipSupportRow>,
    pub stats: WeakTipSupportStats,
}

pub(crate) struct WeakTipSupportRow {
    pub region_id: usize,
    pub weak_nodes: usize,
    pub context_bases: usize,
    pub candidate_pairs: usize,
    pub exact_carriers: usize,
    pub proper_pair_witnesses: usize,
    pub distinct_start_bins: usize,
    pub distinct_endpoints: usize,
    pub carrier_full_context_pairs: usize,
    pub competing_pairs: usize,
    pub competing_tips: usize,
    pub status: &'static str,
}

struct Region {
    tip: WeakTipSnapshot,
    context: Vec<u8>,
    attachment: u128,
    witnesses: Vec<Witness>,
    row: WeakTipSupportRow,
}

#[derive(Debug, Clone)]
struct Witness {
    pair: PairId,
    start: usize,
    end: usize,
    unrepresented_tail: usize,
}

fn occurrences(sequence: &[u8], query: &[u8]) -> Vec<usize> {
    if query.is_empty() {
        return Vec::new();
    }
    sequence
        .windows(query.len())
        .enumerate()
        .filter_map(|(i, word)| (word == query).then_some(i))
        .collect()
}

fn low_complexity(sequence: &[u8]) -> bool {
    if sequence.is_empty() {
        return true;
    }
    let counts =
        [b'A', b'C', b'G', b'T'].map(|base| sequence.iter().filter(|&&x| x == base).count());
    *counts.iter().max().unwrap() * 5 >= sequence.len() * 4
        || (1..=3).any(|period| {
            sequence
                .iter()
                .enumerate()
                .all(|(i, base)| *base == sequence[i % period])
        })
}

fn quality_at(record: &Record, start: usize, end: usize, floor: u8) -> bool {
    record.qual.as_ref().is_some_and(|q| {
        q.len() == record.seq.len()
            && q[start..end]
                .iter()
                .all(|&value| value >= 33 + floor && value <= b'~')
    })
}

fn inspect(
    pair: &ReadPair,
    region: &Region,
    k: usize,
    options: WeakTipSupportOptions,
) -> (usize, Option<Witness>) {
    let mut left = pair.left.clone();
    if options.revcomp_left {
        left.reverse_complement_in_place();
    }
    let mut reverse_right = pair.right.clone();
    reverse_right.reverse_complement_in_place();
    let mut reverse_left = left.clone();
    reverse_left.reverse_complement_in_place();
    let views = [(left, reverse_right), (pair.right.clone(), reverse_left)];
    let weak = region.tip.weak_counts.len();
    let anchor = 2 * k;
    let pattern = &region.context[region.context.len() - anchor - weak..];
    let strong_end = region.context.len() - weak;
    let mut carriers = 0;
    let mut found = Vec::new();
    for (mate, carrier) in views {
        let positions = occurrences(&carrier.seq, pattern);
        if positions.len() != 1 {
            continue;
        }
        carriers += 1;
        let offset = positions[0];
        if !quality_at(
            &carrier,
            offset,
            offset + pattern.len(),
            options.min_base_quality,
        ) {
            continue;
        }
        let Some(carrier_start) = (region.context.len() - pattern.len()).checked_sub(offset) else {
            continue;
        };
        let represented = carrier.seq.len().min(region.context.len() - carrier_start);
        if region.context[carrier_start..carrier_start + represented] != carrier.seq[..represented]
        {
            continue;
        }
        let positions = occurrences(&region.context[..strong_end], &mate.seq);
        if positions.len() != 1
            || mate.seq.len() < anchor
            || !quality_at(&mate, 0, mate.seq.len(), options.min_base_quality)
        {
            continue;
        }
        let start = positions[0];
        let end = carrier_start + carrier.seq.len();
        if start >= carrier_start
            || start + mate.seq.len() > end
            || end - start > options.max_fragment_bases
        {
            continue;
        }
        found.push(Witness {
            pair: pair.pair_id,
            start,
            end,
            unrepresented_tail: carrier.seq.len() - represented,
        });
    }
    // One input pair may vote once, even if both mates/orientations match.
    (carriers, (found.len() == 1).then(|| found.remove(0)))
}

fn strong_context(
    graph: &BidirectedGraph,
    snapshot: &WeakTipSnapshot,
    options: GraphOptions,
    max_bases: usize,
) -> Vec<u8> {
    let weak = snapshot.weak_counts.len();
    let attachment = &snapshot.sequence[weak..];
    let Some(bits) = encode_kmer(attachment) else {
        return Vec::new();
    };
    if bits == reverse_complement_bits(bits, graph.k) {
        return Vec::new();
    }
    let canonical = canonical_bits(bits, graph.k);
    let Some(id) = graph.node_index(canonical.bits) else {
        return Vec::new();
    };
    if graph.nodes[id].count < options.trusted_count {
        return Vec::new();
    }
    let mut state = id * 2 + usize::from(!canonical.forward);
    if graph
        .predecessors(state)
        .filter(|&(_, previous)| graph.nodes[previous / 2].count >= options.trusted_count)
        .count()
        > 1
    {
        return Vec::new();
    }
    let mut sequence = attachment.to_vec();
    let mut visited = HashSet::from([id]);
    while sequence.len() < max_bases {
        // Ignore removable low-count side tips, but never choose between
        // competing trusted contexts. No unpruned unitig/placement index.
        let next = graph
            .successors(state)
            .filter(|&(_, next)| graph.nodes[next / 2].count >= options.trusted_count)
            .collect::<Vec<_>>();
        if next.len() != 1 || !visited.insert(next[0].1 / 2) {
            break;
        }
        let incoming = graph
            .predecessors(next[0].1)
            .filter(|&(_, previous)| graph.nodes[previous / 2].count >= options.trusted_count)
            .collect::<Vec<_>>();
        if incoming.len() != 1 || incoming[0].1 != state {
            break;
        }
        sequence.push(decode_base(next[0].0));
        state = next[0].1;
    }
    if sequence.len() < 2 * graph.k
        || low_complexity(&sequence[..2 * graph.k])
        || low_complexity(&snapshot.sequence)
    {
        return Vec::new();
    }
    let mut context = reverse_complement_sequence(&sequence);
    context.extend(reverse_complement_sequence(&snapshot.sequence[..weak]));
    context
}

pub(crate) fn audit_weak_tip_support(
    graph: &BidirectedGraph,
    graph_options: GraphOptions,
    max_tip_kmers: usize,
    store: &mut PairStore,
    options: WeakTipSupportOptions,
) -> Result<WeakTipSupportAudit> {
    if options.max_context_bases < 2 * graph.k || !(30..=60).contains(&options.min_base_quality) {
        bail!("weak-tip support needs bounded two-k context and a valid Phred floor");
    }
    let snapshots =
        graph.snapshot_weak_tips(graph_options, max_tip_kmers, options.max_snapshot_bases)?;
    let mut regions = Vec::new();
    let mut stats = WeakTipSupportStats {
        snapshot_regions: snapshots.len(),
        ..Default::default()
    };
    for (region_id, tip) in snapshots.into_iter().enumerate() {
        let weak_nodes = tip.weak_counts.len();
        let eligible = tip.weak_counts.iter().all(|&count| count == 2)
            && tip
                .weak_mean_qualities
                .iter()
                .all(|&q| q >= options.min_base_quality);
        let context = if eligible {
            strong_context(graph, &tip, graph_options, options.max_context_bases)
        } else {
            Vec::new()
        };
        stats.context_bases = stats
            .context_bases
            .checked_add(context.len())
            .ok_or_else(|| anyhow::anyhow!("context size overflow"))?;
        if stats.context_bases > options.max_total_context_bases {
            bail!("complete weak-tip context budget exceeded");
        }
        let attachment = canonical_bits(
            encode_kmer(&tip.sequence[weak_nodes..]).expect("graph snapshot contains ACGT"),
            graph.k,
        )
        .bits;
        let row = WeakTipSupportRow {
            region_id,
            weak_nodes,
            context_bases: context.len(),
            candidate_pairs: 0,
            exact_carriers: 0,
            proper_pair_witnesses: 0,
            distinct_start_bins: 0,
            distinct_endpoints: 0,
            carrier_full_context_pairs: 0,
            competing_pairs: 0,
            competing_tips: 0,
            status: if !eligible {
                "count_or_quality_ineligible"
            } else if context.is_empty() {
                "insufficient_unique_trusted_context"
            } else {
                "insufficient_raw_pair_support"
            },
        };
        regions.push(Region {
            tip,
            context,
            attachment,
            witnesses: Vec::new(),
            row,
        });
    }
    let seed_config = store.seed_config();
    let mut region_seeds = Vec::<Vec<SeedKey>>::new();
    for region in &mut regions {
        let seeds = if region.context.is_empty() {
            Vec::new()
        } else {
            let weak = region.tip.weak_counts.len();
            let pattern = &region.context[region.context.len() - 2 * graph.k - weak..];
            let seeds = closed_syncmer_seeds(pattern, seed_config);
            if !seeds
                .iter()
                .any(|seed| seed.position + seed_config.k > 2 * graph.k)
            {
                region.row.status = "no_weak_overlapping_query_syncmer";
                region_seeds.push(Vec::new());
                continue;
            }
            let mut keys = seeds.into_iter().map(|seed| seed.key).collect::<Vec<_>>();
            keys.sort_unstable();
            keys.dedup();
            keys
        };
        region_seeds.push(seeds);
    }
    store.prefetch_seed_entries(&region_seeds.iter().flatten().copied().collect::<Vec<_>>())?;
    let mut page_requests = BTreeMap::new();
    for (i, region) in regions.iter_mut().enumerate() {
        if region.context.is_empty() || region.row.status == "no_weak_overlapping_query_syncmer" {
            continue;
        }
        if region_seeds[i].len() < 2 {
            region.row.status = "insufficient_query_syncmers";
            continue;
        }
        match store.query_seeds_limited(
            &region_seeds[i],
            MatchMode::All,
            options.max_candidate_pairs,
            options.max_candidate_pages,
        )? {
            QueryOutcome::LimitExceeded => region.row.status = "query_budget_exceeded",
            QueryOutcome::Complete(query) => {
                stats.queried_regions += 1;
                region.row.candidate_pairs = query.pair_ids.len();
                stats.candidate_pair_refs = stats
                    .candidate_pair_refs
                    .checked_add(query.pair_ids.len())
                    .ok_or_else(|| anyhow::anyhow!("pair association size overflow"))?;
                if stats.candidate_pair_refs > options.max_total_candidate_pair_refs {
                    bail!("complete weak-tip pair association budget exceeded");
                }
                for page in query.pages {
                    page_requests
                        .entry(page.page_id)
                        .or_insert_with(Vec::new)
                        .extend(page.pair_ids.into_iter().map(|pair| (i, pair)));
                }
            }
        }
    }
    for (page_id, requests) in page_requests {
        let page = store.read_page(page_id)?;
        stats.decoded_pages += 1;
        for (i, pair_id) in requests {
            let pair = &page.pairs[(pair_id.get() - page.first_pair_id.get()) as usize];
            let (carriers, witness) = inspect(pair, &regions[i], graph.k, options);
            regions[i].row.exact_carriers += carriers;
            if let Some(witness) = witness {
                regions[i].witnesses.push(witness);
            }
        }
    }
    let mut pair_regions = HashMap::<PairId, BTreeSet<usize>>::new();
    let mut attachment_regions = HashMap::<u128, Vec<usize>>::new();
    for (i, region) in regions.iter().enumerate() {
        attachment_regions
            .entry(region.attachment)
            .or_default()
            .push(i);
        for witness in &region.witnesses {
            pair_regions.entry(witness.pair).or_default().insert(i);
        }
    }
    let mut protected_keys = HashSet::new();
    let competing_sources = regions
        .iter()
        .map(|region| !region.witnesses.is_empty() || region.row.status == "query_budget_exceeded")
        .collect::<Vec<_>>();
    for i in 0..regions.len() {
        let competing_tips = attachment_regions[&regions[i].attachment]
            .iter()
            .filter(|&&other| other != i && competing_sources[other])
            .count();
        let region = &mut regions[i];
        region.row.competing_tips = competing_tips;
        region.row.competing_pairs = region
            .witnesses
            .iter()
            .filter(|w| pair_regions[&w.pair].len() > 1)
            .count();
        region
            .witnesses
            .retain(|w| pair_regions[&w.pair].len() == 1);
        let pair_ids = region
            .witnesses
            .iter()
            .map(|w| w.pair)
            .collect::<HashSet<_>>();
        let endpoints = region
            .witnesses
            .iter()
            .map(|w| (w.start, w.end))
            .collect::<HashSet<_>>();
        let starts = region
            .witnesses
            .iter()
            .map(|w| w.start / 16)
            .collect::<HashSet<_>>();
        region.row.proper_pair_witnesses = pair_ids.len();
        region.row.distinct_endpoints = endpoints.len();
        region.row.distinct_start_bins = starts.len();
        region.row.carrier_full_context_pairs = region
            .witnesses
            .iter()
            .filter(|w| w.unrepresented_tail == 0)
            .count();
        if pair_ids.len() >= 2 {
            region.row.status = if competing_tips > 0 || region.row.competing_pairs > 0 {
                "competing_tip_or_pair_context"
            } else if endpoints.len() != pair_ids.len() || starts.len() < 2 {
                "duplicate_or_concentrated_fragment_endpoints"
            } else {
                "protected_by_two_distinct_raw_pair_endpoints"
            };
        }
        if region.row.status == "protected_by_two_distinct_raw_pair_endpoints" {
            stats.protected_regions += 1;
            for_each_canonical_kmer(
                &region.tip.sequence[..graph.k + region.tip.weak_counts.len() - 1],
                graph.k,
                |_, key| {
                    protected_keys.insert(key.bits);
                },
            );
        }
    }
    stats.protected_keys = protected_keys.len();
    Ok(WeakTipSupportAudit {
        protected_keys,
        rows: regions.into_iter().map(|region| region.row).collect(),
        stats,
    })
}

pub(crate) fn write_weak_tip_support_audit(
    mut writer: impl Write,
    audit: &WeakTipSupportAudit,
) -> Result<()> {
    writeln!(writer, "# schema_version=1\n# scope=primary_pre_weak_tip_prune\n# mode=count_two_local_raw_retention_not_full_path_certificate\n# biological_molecule_independence=not_measured\n# carrier_unrepresented_tail_is_not_certified=true\n# protected_status=raw_support_eligible_not_application_result\n# actual_node_preservation=see_run_report")?;
    writeln!(writer, "region_id\tweak_nodes\tcontext_bases\tcandidate_pairs\texact_carriers\tproper_pair_witnesses\tstart_bins\tendpoints\tcarrier_full_context_pairs\tcompeting_pairs\tcompeting_tips\tstatus")?;
    for row in &audit.rows {
        writeln!(
            writer,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.region_id,
            row.weak_nodes,
            row.context_bases,
            row.candidate_pairs,
            row.exact_carriers,
            row.proper_pair_witnesses,
            row.distinct_start_bins,
            row.distinct_endpoints,
            row.carrier_full_context_pairs,
            row.competing_pairs,
            row.competing_tips,
            row.status
        )?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use mintx_kmer::KmerCount;
    use mintx_store::{StoreBuilder, StoreConfig};
    use std::path::PathBuf;
    use std::sync::atomic::{AtomicU64, Ordering};
    static NEXT: AtomicU64 = AtomicU64::new(0);

    fn sequence(seed: u64, len: usize) -> Vec<u8> {
        let mut state = seed;
        (0..len)
            .map(|_| {
                state = state
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    fn fixture() -> (BidirectedGraph, Vec<u8>) {
        let k = 27;
        let bases = (1..10_000)
            .map(|seed| sequence(seed, 400))
            .find(|seq| {
                let seeds = closed_syncmer_seeds(
                    &seq[340..],
                    mintx_store::ClosedSyncmerConfig { k: 21, s: 11 },
                );
                seeds.len() >= 2 && seeds.iter().any(|seed| seed.position + 21 > 54)
            })
            .unwrap();
        (graph_for(&[bases.clone()], k), bases)
    }

    fn graph_for(sequences: &[Vec<u8>], k: usize) -> BidirectedGraph {
        let mut counts = BTreeMap::new();
        for sequence in sequences {
            for_each_canonical_kmer(sequence, k, |offset, key| {
                let count = if offset + k >= sequence.len() - 5 {
                    2
                } else {
                    5
                };
                let entry = counts.entry(key.bits).or_insert(0u32);
                *entry = (*entry).max(count);
            });
        }
        let entries = counts
            .into_iter()
            .map(|(bits, count)| KmerCount {
                bits,
                count,
                quality_sum: count as u64 * 30,
                anchor_count: 0,
            })
            .collect();
        BidirectedGraph::from_entries_with_threads(entries, k, GraphOptions::default(), 1).unwrap()
    }

    fn record(sequence: Vec<u8>, id: &str) -> Record {
        Record {
            qual: Some(vec![b'?'; sequence.len()]),
            seq: sequence,
            id: id.to_string(),
        }
    }

    fn pair(context: &[u8], id: u64, start: usize, carrier_start: usize) -> ReadPair {
        let mut carrier = context[carrier_start..].to_vec();
        carrier.extend(sequence(id + 500, 100));
        carrier.truncate(100);
        ReadPair {
            pair_id: PairId(id),
            left: record(
                context[start..start + 100].to_vec(),
                &format!("pair-{id}/1"),
            ),
            right: record(
                reverse_complement_sequence(&carrier),
                &format!("pair-{id}/2"),
            ),
        }
    }

    fn store(pairs: &[ReadPair]) -> (PathBuf, PairStore) {
        let path = std::env::temp_dir().join(format!(
            "mintx-weak-tip-support-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        let mut builder = StoreBuilder::create(
            &path,
            StoreConfig {
                seeds: mintx_store::ClosedSyncmerConfig { k: 21, s: 11 },
                ..StoreConfig::default()
            },
        )
        .unwrap();
        for pair in pairs {
            builder.push_records(&pair.left, &pair.right).unwrap();
        }
        builder.finish().unwrap();
        let store = PairStore::open(&path).unwrap();
        (path, store)
    }

    fn audit(graph: &BidirectedGraph, pairs: &[ReadPair]) -> WeakTipSupportAudit {
        let (path, mut store) = store(pairs);
        let result = audit_weak_tip_support(
            graph,
            GraphOptions::default(),
            16,
            &mut store,
            WeakTipSupportOptions::default(),
        )
        .unwrap();
        drop(store);
        std::fs::remove_dir_all(path).unwrap();
        result
    }

    #[test]
    fn two_distinct_raw_pairs_protect_existing_nodes_without_certifying_unknown_tails() {
        let (mut graph, context) = fixture();
        let result = audit(
            &graph,
            &[pair(&context, 0, 100, 310), pair(&context, 1, 122, 308)],
        );
        assert_eq!(result.stats.protected_regions, 1);
        assert_eq!(result.stats.protected_keys, 6);
        assert_eq!(
            result
                .rows
                .iter()
                .find(|r| r.status.starts_with("protected"))
                .unwrap()
                .carrier_full_context_pairs,
            0
        );
        let before = graph.nodes.len();
        graph.prune_weak_tips_with_protected_keys(
            GraphOptions::default(),
            16,
            &result.protected_keys,
        );
        assert_eq!(graph.nodes.len(), before);
    }

    #[test]
    fn one_pair_and_duplicate_fragment_endpoints_do_not_protect_tips() {
        let (graph, context) = fixture();
        let original = pair(&context, 0, 100, 310);
        assert!(audit(&graph, std::slice::from_ref(&original))
            .protected_keys
            .is_empty());
        let mut duplicate = original.clone();
        duplicate.pair_id = PairId(1);
        duplicate.left.id = "duplicate/1".to_string();
        duplicate.right.id = "duplicate/2".to_string();
        let result = audit(&graph, &[original, duplicate]);
        assert!(result.protected_keys.is_empty());
        assert!(result
            .rows
            .iter()
            .any(|r| r.status == "duplicate_or_concentrated_fragment_endpoints"));
    }

    #[test]
    fn raw_quality_and_mate_geometry_are_required() {
        let (graph, context) = fixture();
        let original = pair(&context, 0, 100, 310);
        let mut bad = pair(&context, 1, 122, 308);
        bad.right.qual.as_mut().unwrap()[20] = b'!';
        assert!(audit(&graph, &[original.clone(), bad])
            .protected_keys
            .is_empty());
        let mut bad = pair(&context, 1, 122, 308);
        bad.left.seq = sequence(777, 100);
        assert!(audit(&graph, &[original, bad]).protected_keys.is_empty());
    }

    #[test]
    fn both_directed_fragment_views_and_explicit_left_rc_are_supported() {
        let (graph, context) = fixture();
        let first = pair(&context, 0, 100, 310);
        let mut second = pair(&context, 1, 122, 308);
        std::mem::swap(&mut second.left, &mut second.right);
        assert_eq!(
            audit(&graph, &[first.clone(), second.clone()])
                .stats
                .protected_regions,
            1
        );
        let (path, mut store) = {
            let mut pairs = [first, second];
            for pair in &mut pairs {
                pair.left.reverse_complement_in_place();
            }
            store(&pairs)
        };
        let result = audit_weak_tip_support(
            &graph,
            GraphOptions::default(),
            16,
            &mut store,
            WeakTipSupportOptions {
                revcomp_left: true,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(result.stats.protected_regions, 1);
        drop(store);
        std::fs::remove_dir_all(path).unwrap();
    }

    #[test]
    fn competing_weak_tips_sharing_one_trusted_attachment_are_unresolved() {
        let (_, context) = fixture();
        let mut alternative = context.clone();
        for base in &mut alternative[394..] {
            *base = if *base == b'A' { b'C' } else { b'A' };
        }
        let graph = graph_for(&[context.clone(), alternative.clone()], 27);
        let result = audit(
            &graph,
            &[
                pair(&context, 0, 100, 310),
                pair(&context, 1, 122, 308),
                pair(&alternative, 2, 100, 310),
                pair(&alternative, 3, 122, 308),
            ],
        );
        assert!(result.protected_keys.is_empty());
        assert!(result.rows.iter().any(|r| r.competing_tips > 0));
    }

    #[test]
    fn palindromic_context_cannot_turn_both_mates_into_two_votes() {
        let (graph, _) = fixture();
        let mut context = sequence(81, 200);
        context.extend(reverse_complement_sequence(&context.clone()));
        let tip = WeakTipSnapshot {
            sequence: reverse_complement_sequence(&context[367..]),
            weak_counts: vec![2; 6],
            weak_mean_qualities: vec![30; 6],
            attachment_count: 5,
        };
        let row = WeakTipSupportRow {
            region_id: 0,
            weak_nodes: 6,
            context_bases: 400,
            candidate_pairs: 0,
            exact_carriers: 0,
            proper_pair_witnesses: 0,
            distinct_start_bins: 0,
            distinct_endpoints: 0,
            carrier_full_context_pairs: 0,
            competing_pairs: 0,
            competing_tips: 0,
            status: "test",
        };
        let region = Region {
            tip,
            context: context.clone(),
            attachment: 0,
            witnesses: Vec::new(),
            row,
        };
        let pair = ReadPair {
            pair_id: PairId(0),
            left: record(context[..100].to_vec(), "left"),
            right: record(context[..100].to_vec(), "right"),
        };
        let (carriers, witness) =
            inspect(&pair, &region, graph.k, WeakTipSupportOptions::default());
        assert_eq!(carriers, 2);
        assert!(witness.is_none());
    }

    #[test]
    fn exceeded_global_budget_fails_without_partial_protection() {
        let (graph, context) = fixture();
        let (path, mut store) = store(&[pair(&context, 0, 100, 310), pair(&context, 1, 122, 308)]);
        let error = audit_weak_tip_support(
            &graph,
            GraphOptions::default(),
            16,
            &mut store,
            WeakTipSupportOptions {
                max_total_candidate_pair_refs: 0,
                ..Default::default()
            },
        )
        .err()
        .unwrap();
        assert!(error.to_string().contains("association budget"));
        drop(store);
        std::fs::remove_dir_all(path).unwrap();
    }

    #[test]
    fn merging_trusted_context_before_two_k_anchor_is_rejected() {
        let (_, context) = fixture();
        let mut branch = context[..375].to_vec();
        branch.push(if context[375] == b'A' { b'C' } else { b'A' });
        branch.extend(sequence(9901, 50));
        let graph = graph_for(&[context.clone(), branch], 27);
        let result = audit(
            &graph,
            &[pair(&context, 0, 100, 310), pair(&context, 1, 122, 308)],
        );
        assert!(result.protected_keys.is_empty());
    }

    #[test]
    fn palindromic_attachment_does_not_choose_an_unobserved_direction() {
        let counts = [
            (&b"AACG"[..], 2),
            (&b"ACGT"[..], 5),
            (&b"CGTC"[..], 5),
            (&b"GTCA"[..], 5),
        ];
        let graph = BidirectedGraph::from_spectrum(
            &mintx_cdbg::spectrum_from_counts(&counts, 4),
            4,
            GraphOptions::default(),
        )
        .unwrap();
        let snapshot = WeakTipSnapshot {
            sequence: b"AACGT".to_vec(),
            weak_counts: vec![2],
            weak_mean_qualities: vec![30],
            attachment_count: 5,
        };
        assert!(strong_context(&graph, &snapshot, GraphOptions::default(), 600).is_empty());
    }

    #[test]
    fn per_region_query_limit_rejects_without_using_partial_pairs() {
        let (graph, context) = fixture();
        let (path, mut store) = store(&[pair(&context, 0, 100, 310), pair(&context, 1, 122, 308)]);
        let result = audit_weak_tip_support(
            &graph,
            GraphOptions::default(),
            16,
            &mut store,
            WeakTipSupportOptions {
                max_candidate_pairs: 1,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(result.protected_keys.is_empty());
        assert!(result
            .rows
            .iter()
            .any(|r| r.status == "query_budget_exceeded"));
        assert_eq!(result.stats.candidate_pair_refs, 0);
        assert!(result.rows.iter().all(|r| r.proper_pair_witnesses == 0));
        drop(store);
        std::fs::remove_dir_all(path).unwrap();
    }

    #[test]
    fn a_solid_only_query_does_not_hide_missing_weak_seed_evidence() {
        let context = (1..10_000)
            .map(|seed| sequence(seed, 400))
            .find(|seq| {
                let seeds = closed_syncmer_seeds(
                    &seq[340..],
                    mintx_store::ClosedSyncmerConfig { k: 21, s: 11 },
                );
                seeds.len() >= 2 && !seeds.iter().any(|seed| seed.position + 21 > 54)
            })
            .unwrap();
        let graph = graph_for(&[context.clone()], 27);
        let result = audit(
            &graph,
            &[pair(&context, 0, 100, 310), pair(&context, 1, 122, 308)],
        );
        assert!(result.protected_keys.is_empty());
        assert!(result
            .rows
            .iter()
            .any(|r| r.status == "no_weak_overlapping_query_syncmer"));
        assert_eq!(result.stats.candidate_pair_refs, 0);
    }
}
