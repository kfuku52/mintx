//! Validate terminal disagreements and short overlaps in a single pair scan.
//! Only candidate sites that survived reciprocal competition reach this pass.
use super::{
    collect_observations_bounded, hash_terminal_bits, read_paired_terminal_records, Config,
};
use crate::paired_bridge;
use anyhow::Result;
use mintx_kmer::{
    canonical_bits, encode_kmer, for_each_canonical_kmer, reverse_complement_sequence,
};
use std::collections::HashMap;

struct Site<'a> {
    index: usize,
    forward: bool,
    tail: &'a [u8],
    reverse: Vec<u8>,
}

// Only short repairs may use a first-cycle control. Keep the parent
// slices out of the marker table, which mostly contains flank anchors.
struct RepairChecks<'a> {
    seqs: &'a [&'a [u8]],
    candidates: &'a [(usize, usize, usize)],
    first_site: usize,
    noisy_mate: usize,
}

impl RepairChecks<'_> {
    fn full_read(&self, site: usize, seq: &[u8], p: usize, k: usize) -> bool {
        let (_, j, n) = self.candidates[site - self.first_site];
        // The read begins in the overlap and extends at least 2k bases
        // into the continuation, including the proposed replacement.
        p + k <= n && seq.len() - p >= 3 * k && self.seqs[j][n - (p + k)..].starts_with(seq)
    }

    fn matches_stop(&self, site: usize, seq: &[u8]) -> bool {
        let (i, _, _) = self.candidates[site - self.first_site];
        // The reverse complement of the source starts at the old base.
        self.seqs[i ^ 1].starts_with(seq)
    }
}

#[derive(Clone, Copy, PartialEq)]
enum Vote {
    Spans(usize, bool, usize, bool),
    Opposes(bool),
    Partial,
    Ambiguous,
}

#[derive(Default)]
struct Evidence {
    agreeing: u64,
    spanning: u64,
    opposing: u64,
    noisy_stop: bool,
    full_read: bool,
    starts: Vec<(usize, bool, usize)>,
}

impl Evidence {
    fn add(&mut self, vote: Vote) {
        match vote {
            Vote::Spans(mate, reverse, pos, full) => {
                self.full_read |= full;
                self.agreeing += 1;
                self.spanning += 1;
                let start = (mate, reverse, pos);
                if self.starts.len() < 3 && !self.starts.contains(&start) {
                    self.starts.push(start);
                }
            }
            Vote::Partial => self.agreeing += 1,
            Vote::Opposes(noisy) => {
                self.opposing += 1;
                self.noisy_stop |= noisy;
            }
            Vote::Ambiguous => {}
        }
    }

    // Only short repairs with independent links on both novel flanks
    // may use this exception. Keep stricter caller settings intact.
    fn accepts_repair(&self, config: &Config) -> bool {
        self.accepts(config)
            || (config.terminal_extension_min_support == 1
                && config.terminal_extension_dominance <= 1.0
                && self.opposing == 1
                && self.noisy_stop
                && self.full_read)
    }

    fn accepts(&self, config: &Config) -> bool {
        self.starts.len() >= 3
            && self.spanning >= u64::from(config.terminal_extension_min_support)
            && self.agreeing as f64
                >= self.opposing as f64 * config.terminal_extension_dominance.max(3.0)
    }
}

enum Marker<'a> {
    Disputed(Site<'a>),
    Flank(paired_bridge::Anchor),
    RepairFlank(paired_bridge::Anchor),
    PrefixFlank(paired_bridge::Anchor),
}

enum Observation {
    Base(usize, Vote),
    Bridge(usize, [usize; 2]),
    Repair(usize, [usize; 2]),
    Prefix(usize, [usize; 2]),
}

struct Index<'a> {
    sites: HashMap<u128, Option<Marker<'a>>>,
    present: Vec<u64>,
    k: usize,
}

impl<'a> Index<'a> {
    fn new(k: usize) -> Self {
        Self {
            k,
            sites: HashMap::new(),
            present: Vec::new(),
        }
    }

    fn add(&mut self, index: usize, right: &'a [u8], n: usize) {
        self.add_site(index, &right[n - self.k..n], &right[n..n + self.k]);
    }

    fn add_site(&mut self, index: usize, prefix: &[u8], tail: &'a [u8]) {
        let Some(marker) = encode_kmer(prefix) else {
            return;
        };
        let key = canonical_bits(marker, self.k);
        if marker == mintx_kmer::reverse_complement_bits(marker, self.k) {
            return;
        }

        let site = Site {
            index,
            forward: key.forward,
            tail,
            reverse: reverse_complement_sequence(tail),
        };
        // A repeated marker is insufficient to distinguish competing sites.
        self.sites
            .entry(key.bits)
            .and_modify(|s| *s = None)
            .or_insert(Some(Marker::Disputed(site)));
    }

    fn add_repairs(
        &mut self,
        seqs: &[&'a [u8]],
        repairs: &[(usize, usize, usize)],
        first_site: usize,
        config: &Config,
    ) {
        // First resolve collisions among repairs. They can never take an
        // existing marker or disturb a previously valid pair placement.
        let mut extra = Index::new(self.k);
        let mut spans = Vec::with_capacity(repairs.len());
        for (id, &(i, j, n)) in repairs.iter().enumerate() {
            // The intact prefix on the left supplies a full k-mer even
            // when the exact overlap is shorter than k.
            let end = seqs[i].len() - 1;
            extra.add_site(
                first_site + id,
                &seqs[i][end - self.k..end],
                &seqs[j][n..n + self.k],
            );
            // The disputed base belongs to the shared span. Neither
            // flanking anchor may use it.
            spans.push((i, j, n + 1));
        }
        extra.add_bridges(seqs, &spans, config);
        for (key, marker) in extra.sites {
            self.sites.entry(key).or_insert_with(|| match marker {
                Some(Marker::Flank(anchor)) => Some(Marker::RepairFlank(anchor)),
                other => other,
            });
        }
    }

    fn add_bridges(&mut self, seqs: &[&[u8]], bridges: &[(usize, usize, usize)], config: &Config) {
        paired_bridge::anchors(
            seqs,
            bridges,
            self.k,
            config.max_pair_fragment_bases,
            |key, anchor| {
                // A shared marker cannot identify a novel flank. Preserve
                // existing disputed sites and their evidence unmodified.
                self.sites
                    .entry(key)
                    .and_modify(|s| {
                        if matches!(s, Some(Marker::Flank(_))) {
                            *s = None;
                        }
                    })
                    .or_insert(Some(Marker::Flank(anchor)));
            },
        );
    }

    fn prepare_filter(&mut self) {
        self.present = vec![0; self.sites.len().next_power_of_two().max(1024)];
        let mask = self.present.len() - 1;
        for &key in self.sites.keys() {
            let h = hash_terminal_bits(key);
            self.present[(h >> 6) & mask] |= 1 << (h & 63);
        }
    }

    fn observe(
        &self,
        pair: [&[u8]; 2],
        min_hits: usize,
        checks: Option<&RepairChecks>,
    ) -> Vec<Observation> {
        let mut placement = paired_bridge::Pair::default();
        let mut repair = paired_bridge::Pair::default();
        let mut prefix = paired_bridge::Pair::default();
        let mut votes = Vec::new();
        for (mate, seq) in pair.into_iter().enumerate() {
            for_each_canonical_kmer(seq, self.k, |p, key| {
                let h = hash_terminal_bits(key.bits);
                if self.present[(h >> 6) & (self.present.len() - 1)] & (1 << (h & 63)) == 0 {
                    return;
                }
                let site = match self.sites.get(&key.bits) {
                    Some(Some(Marker::Disputed(site))) => site,
                    Some(Some(Marker::Flank(marker))) => {
                        placement.observe(mate, p, key, *marker);
                        return;
                    }
                    Some(Some(Marker::RepairFlank(marker))) => {
                        repair.observe(mate, p, key, *marker);
                        return;
                    }
                    Some(Some(Marker::PrefixFlank(marker))) => {
                        prefix.observe(mate, p, key, *marker);
                        return;
                    }
                    _ => return,
                };
                let reverse = key.forward != site.forward;
                let (base, expected, span) = if reverse {
                    let Some(&b) = seq[..p].last() else { return };
                    (
                        b,
                        site.reverse[self.k - 1],
                        seq[..p].ends_with(&site.reverse),
                    )
                } else {
                    let rest = &seq[p + self.k..];
                    let Some(&b) = rest.first() else { return };
                    (b, site.tail[0], rest.starts_with(site.tail))
                };
                let check = checks.filter(|r| site.index >= r.first_site);
                let vote = if span {
                    let full = !reverse
                        && check.is_some_and(|r| {
                            mate != r.noisy_mate && r.full_read(site.index, seq, p, self.k)
                        });
                    Vote::Spans(mate, reverse, p, full)
                } else if base == expected {
                    Vote::Partial
                } else if mintx_kmer::encode_base(base).is_some() {
                    // p == 1 places the disagreement at cycle one.
                    Vote::Opposes(
                        reverse
                            && p == 1
                            && seq.len() >= 2 * self.k
                            && check.is_some_and(|r| {
                                mate == r.noisy_mate && r.matches_stop(site.index, seq)
                            }),
                    )
                } else {
                    return;
                };
                if let Some(existing) = votes.iter_mut().find_map(|v| match v {
                    Observation::Base(i, x) if *i == site.index => Some(x),
                    _ => None,
                }) {
                    if *existing != vote {
                        *existing = match (*existing, vote) {
                            // Conflicting placements are never a unique stop.
                            (Vote::Opposes(_), Vote::Opposes(_)) => Vote::Opposes(false),
                            _ => Vote::Ambiguous,
                        };
                    }
                } else {
                    votes.push(Observation::Base(site.index, vote));
                }
            });
        }
        if placement.is_empty() && repair.is_empty() && votes.is_empty() {
            if let Some((id, reach)) = prefix.placement(min_hits) {
                votes.push(Observation::Prefix(id, reach));
            }
        } else if placement.is_empty() {
            if let Some((id, reach)) = repair.placement(min_hits) {
                // A repeat could make a full read appear on a flank as
                // well. Never reuse a supporting pair for the exception.
                for v in &mut votes {
                    if let Observation::Base(_, Vote::Spans(_, _, _, full) | Vote::Opposes(full)) =
                        v
                    {
                        *full = false;
                    }
                }
                votes.push(Observation::Repair(id, reach));
            }
        } else if let Some((id, reach)) = placement.placement(min_hits) {
            votes.push(Observation::Bridge(id, reach));
        }
        votes
    }
}

#[derive(Default)]
pub(super) struct Supported {
    pub disputed: Vec<(usize, usize, usize)>,
    pub bridges: Vec<(usize, usize, usize)>,
    pub repaired: usize,
}

pub(super) fn supported(
    seqs: &[&[u8]],
    mut joins: Vec<(usize, usize, usize)>,
    mut nested: Vec<(usize, usize, usize)>,
    short: super::overlap::Matches,
    noisy_mate: Option<usize>,
    config: &Config,
) -> Result<Supported> {
    let Some(right) = &config.right else {
        return Ok(Supported::default());
    };
    if config.paired_terminal_extension_rounds == 0
        || !config.fragment_competitive_prune
        || config.discovery_min_pair_support == 0
    {
        return Ok(Supported::default());
    }
    let super::overlap::Matches {
        exact: mut bridges,
        prefixes,
        disputed: repairs,
        blocked,
        ..
    } = short;
    drop(blocked);
    let spans_site =
        |&(_, j, n): &(usize, usize, usize)| n >= config.k && seqs[j].len() - n >= config.k;
    joins.retain(spans_site);
    nested.retain(spans_site);
    if joins.is_empty()
        && nested.is_empty()
        && bridges.is_empty()
        && repairs.is_empty()
        && prefixes.is_empty()
    {
        return Ok(Supported::default());
    }
    let mut index = Index::new(config.k);
    for (id, &(_, j, n)) in joins.iter().enumerate() {
        index.add(id, seqs[j], n);
    }
    index.add_bridges(seqs, &bridges, config);
    let first_site = joins.len() + nested.len();
    index.add_repairs(seqs, &repairs, first_site, config);
    let checks = noisy_mate.map(|noisy_mate| RepairChecks {
        seqs,
        candidates: &repairs,
        first_site,
        noisy_mate,
    });
    if !nested.is_empty() {
        // Resolve repeated markers within the new sites first. They cannot
        // displace an existing vote, flank placement or ambiguous marker.
        let mut extra = Index::new(config.k);
        for (id, &(_, j, n)) in nested.iter().enumerate() {
            extra.add(joins.len() + id, seqs[j], n);
        }
        for (key, marker) in extra.sites {
            index.sites.entry(key).or_insert(marker);
        }
        joins.append(&mut nested);
    }
    // A prefix group may reuse sequence from an established bridge.
    // Resolve collisions within the groups, then use only unclaimed
    // markers. The same priority applies to whole pairs in observe().
    if !prefixes.is_empty() {
        let mut extra = Index::new(config.k);
        extra.add_bridges(seqs, &prefixes, config);
        for (key, marker) in extra.sites {
            if let Some(Marker::Flank(anchor)) = marker {
                index
                    .sites
                    .entry(key)
                    .or_insert(Some(Marker::PrefixFlank(anchor)));
            }
        }
    }
    index.prepare_filter();
    let mut support: Vec<_> = (0..bridges.len() + prefixes.len())
        .map(|_| paired_bridge::Support::default())
        .collect();
    let mut repair_support: Vec<_> = (0..repairs.len())
        .map(|_| paired_bridge::Support::default())
        .collect();
    if index.sites.values().all(Option::is_none) {
        return Ok(Supported::default());
    }
    let mut evidence: Vec<_> = (0..joins.len() + repairs.len())
        .map(|_| Evidence::default())
        .collect();
    collect_observations_bounded(
        config.threads,
        |sink| read_paired_terminal_records(&config.left, right, |a, b| sink((a.seq, b.seq))),
        |(a, b): &(Vec<u8>, Vec<u8>)| a.len().saturating_add(b.len()),
        |(a, b)| {
            index.observe(
                [&a, &b],
                config.paired_terminal_extension_min_mate_kmers,
                checks.as_ref(),
            )
        },
        std::mem::size_of_val,
        |observation| match observation {
            Observation::Base(id, vote) => evidence[id].add(vote),
            Observation::Bridge(id, reach) => {
                support[id].add(reach, bridges[id].2, config.max_pair_fragment_bases)
            }
            Observation::Prefix(id, reach) => support[bridges.len() + id].add(
                reach,
                prefixes[id].2,
                config.max_pair_fragment_bases,
            ),
            Observation::Repair(id, reach) => {
                repair_support[id].add(reach, repairs[id].2 + 1, config.max_pair_fragment_bases)
            }
        },
    )?;
    let mut evidence = evidence.into_iter();
    joins.retain(|_| evidence.next().unwrap().accepts(config));
    let mut support = support.into_iter();
    let min = config
        .discovery_min_pair_support
        .max(config.terminal_extension_min_support);
    bridges.extend(prefixes);
    bridges.retain(|_| support.next().unwrap().accepts(min));
    let ordinary = joins.len();
    for ((candidate, placement), votes) in repairs.into_iter().zip(repair_support).zip(evidence) {
        if placement.accepts(min) && votes.accepts_repair(config) {
            joins.push(candidate);
        }
    }
    Ok(Supported {
        repaired: joins.len() - ordinary,
        disputed: joins,
        bridges,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::low_k_thread_test_config;

    #[test]
    fn a_pair_only_votes_once_and_ambiguous_or_short_hits_do_not_span() {
        let mut index = Index::new(5);
        let target = b"CTAGCGTTAC";
        index.add(0, target, 5);
        index.prepare_filter();
        let reverse = reverse_complement_sequence(target);
        for (reads, expected) in [
            ([&target[..], &[][..]], Vote::Spans(0, false, 0, false)),
            ([&[][..], &reverse[..]], Vote::Spans(1, true, 5, false)),
            ([&target[..6], &[][..]], Vote::Partial),
            ([b"CTAGCA", &[][..]], Vote::Opposes(false)),
            ([&target[..], b"CTAGCA"], Vote::Ambiguous),
            ([&target[..], &target[..]], Vote::Ambiguous),
        ] {
            let hits = index.observe(reads, 2, None);
            assert_eq!(hits.len(), 1);
            assert!(matches!(hits[0],Observation::Base(0,v) if v==expected));
        }
        assert!(index.observe([b"CTAGCN", b"CTAGC"], 2, None).is_empty());
        index.add(1, target, 5);
        assert!(index.observe([target, b""], 2, None).is_empty());
    }

    #[test]
    fn support_requires_three_distinct_placements_and_dominance() {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        let mut evidence = Evidence::default();
        for _ in 0..3 {
            evidence.add(Vote::Spans(0, false, 0, false));
        }
        evidence.add(Vote::Spans(0, false, 1, false));
        assert!(!evidence.accepts(&config));
        evidence.add(Vote::Spans(1, true, 2, false));
        evidence.add(Vote::Opposes(false));
        assert!(evidence.accepts(&config));
        evidence.add(Vote::Opposes(false));
        assert!(!evidence.accepts(&config));
        evidence.add(Vote::Partial);
        assert!(evidence.accepts(&config));
        config.terminal_extension_min_support = 6;
        assert!(!evidence.accepts(&config));
        evidence.add(Vote::Spans(0, false, 0, false));
        assert!(evidence.accepts(&config));
        config.terminal_extension_dominance = 4.0;
        assert!(!evidence.accepts(&config));
    }

    #[test]
    fn unusable_markers_need_no_read_scan_and_input_errors_propagate() {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.k = 4;
        config.discovery_min_pair_support = 2;
        config.paired_terminal_extension_rounds = 1;
        config.fragment_competitive_prune = true;
        config.left = Default::default();
        config.right = Some(Default::default());
        let seqs: &[&[u8]] = &[b"ACGTACGT", b"TTNGATGC", b"ATCCAAGA"];
        let invalid = vec![(0, 0, 4), (0, 1, 4)];
        assert!(
            supported(seqs, invalid, vec![], Default::default(), None, &config)
                .unwrap()
                .disputed
                .is_empty()
        );
        let repeated = vec![(0, 2, 4), (1, 2, 4)];
        assert!(
            supported(seqs, repeated, vec![], Default::default(), None, &config)
                .unwrap()
                .disputed
                .is_empty()
        );
        assert!(supported(
            seqs,
            vec![(0, 2, 4)],
            vec![],
            Default::default(),
            None,
            &config
        )
        .is_err());
    }
}
