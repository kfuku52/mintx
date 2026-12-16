//! Check the single conflicting terminal base against distinct input pairs.
//! Only candidate sites that survived reciprocal competition reach this pass.
use super::{
    collect_observations_bounded, hash_terminal_bits, read_paired_terminal_records, Config,
};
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

#[derive(Clone, Copy, PartialEq)]
enum Vote {
    Spans(usize, bool, usize),
    Opposes,
    Partial,
    Ambiguous,
}

#[derive(Default)]
struct Evidence {
    agreeing: u64,
    spanning: u64,
    opposing: u64,
    starts: Vec<(usize, bool, usize)>,
}

impl Evidence {
    fn add(&mut self, vote: Vote) {
        match vote {
            Vote::Spans(mate, reverse, pos) => {
                self.agreeing += 1;
                self.spanning += 1;
                let start = (mate, reverse, pos);
                if self.starts.len() < 3 && !self.starts.contains(&start) {
                    self.starts.push(start);
                }
            }
            Vote::Partial => self.agreeing += 1,
            Vote::Opposes => self.opposing += 1,
            Vote::Ambiguous => {}
        }
    }

    fn accepts(&self, config: &Config) -> bool {
        self.starts.len() >= 3
            && self.spanning >= u64::from(config.terminal_extension_min_support)
            && self.agreeing as f64
                >= self.opposing as f64 * config.terminal_extension_dominance.max(3.0)
    }
}

struct Index<'a> {
    sites: HashMap<u128, Option<Site<'a>>>,
    present: Vec<u64>,
    k: usize,
}

impl<'a> Index<'a> {
    fn new(k: usize) -> Self {
        Self {
            k,
            sites: HashMap::new(),
            present: vec![0; 1024],
        }
    }

    fn add(&mut self, index: usize, right: &'a [u8], n: usize) {
        let Some(marker) = encode_kmer(&right[n - self.k..n]) else {
            return;
        };
        let key = canonical_bits(marker, self.k);
        if marker == mintx_kmer::reverse_complement_bits(marker, self.k) {
            return;
        }
        let h = hash_terminal_bits(key.bits);
        self.present[(h >> 6) & 1023] |= 1 << (h & 63);
        let tail = &right[n..n + self.k];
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
            .or_insert(Some(site));
    }

    fn observe(&self, pair: [&[u8]; 2]) -> Vec<(usize, Vote)> {
        let mut votes = Vec::new();
        for (mate, seq) in pair.into_iter().enumerate() {
            for_each_canonical_kmer(seq, self.k, |p, key| {
                let h = hash_terminal_bits(key.bits);
                if self.present[(h >> 6) & 1023] & (1 << (h & 63)) == 0 {
                    return;
                }
                let Some(Some(site)) = self.sites.get(&key.bits) else {
                    return;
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
                let vote = if span {
                    Vote::Spans(mate, reverse, p)
                } else if base == expected {
                    Vote::Partial
                } else if mintx_kmer::encode_base(base).is_some() {
                    Vote::Opposes
                } else {
                    return;
                };
                if let Some((_, existing)) = votes.iter_mut().find(|(i, _)| *i == site.index) {
                    if *existing != vote {
                        *existing = Vote::Ambiguous;
                    }
                } else {
                    votes.push((site.index, vote));
                }
            });
        }
        votes
    }
}

pub(super) fn supported(
    seqs: &[&[u8]],
    mut joins: Vec<(usize, usize, usize)>,
    config: &Config,
) -> Result<Vec<(usize, usize, usize)>> {
    let Some(right) = &config.right else {
        return Ok(Vec::new());
    };
    if config.paired_terminal_extension_rounds == 0
        || !config.fragment_competitive_prune
        || config.discovery_min_pair_support == 0
    {
        return Ok(Vec::new());
    }
    joins.retain(|&(_, j, n)| n >= config.k && seqs[j].len() - n >= config.k);
    if joins.is_empty() {
        return Ok(joins);
    }
    let mut index = Index::new(config.k);
    for (id, &(_, j, n)) in joins.iter().enumerate() {
        index.add(id, seqs[j], n);
    }
    if index.sites.values().all(Option::is_none) {
        return Ok(Vec::new());
    }
    let mut evidence: Vec<_> = (0..joins.len()).map(|_| Evidence::default()).collect();
    collect_observations_bounded(
        config.threads,
        |sink| read_paired_terminal_records(&config.left, right, |a, b| sink((a.seq, b.seq))),
        |(a, b): &(Vec<u8>, Vec<u8>)| a.len().saturating_add(b.len()),
        |(a, b)| index.observe([&a, &b]),
        std::mem::size_of_val,
        |(id, vote)| evidence[id].add(vote),
    )?;
    let mut evidence = evidence.into_iter();
    joins.retain(|_| evidence.next().unwrap().accepts(config));
    Ok(joins)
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
        let reverse = reverse_complement_sequence(target);
        for (reads, expected) in [
            ([&target[..], &[][..]], Vote::Spans(0, false, 0)),
            ([&[][..], &reverse[..]], Vote::Spans(1, true, 5)),
            ([&target[..6], &[][..]], Vote::Partial),
            ([b"CTAGCA", &[][..]], Vote::Opposes),
            ([&target[..], b"CTAGCA"], Vote::Ambiguous),
            ([&target[..], &target[..]], Vote::Ambiguous),
        ] {
            let hits = index.observe(reads);
            assert_eq!(hits.len(), 1);
            assert!(hits[0] == (0, expected));
        }
        assert!(index.observe([b"CTAGCN", b"CTAGC"]).is_empty());
        index.add(1, target, 5);
        assert!(index.observe([target, b""]).is_empty());
    }

    #[test]
    fn support_requires_three_distinct_placements_and_dominance() {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        let mut evidence = Evidence::default();
        for _ in 0..3 {
            evidence.add(Vote::Spans(0, false, 0));
        }
        evidence.add(Vote::Spans(0, false, 1));
        assert!(!evidence.accepts(&config));
        evidence.add(Vote::Spans(1, true, 2));
        evidence.add(Vote::Opposes);
        assert!(evidence.accepts(&config));
        evidence.add(Vote::Opposes);
        assert!(!evidence.accepts(&config));
        evidence.add(Vote::Partial);
        assert!(evidence.accepts(&config));
        config.terminal_extension_min_support = 6;
        assert!(!evidence.accepts(&config));
        evidence.add(Vote::Spans(0, false, 0));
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
        assert!(supported(seqs, invalid, &config).unwrap().is_empty());
        let repeated = vec![(0, 2, 4), (1, 2, 4)];
        assert!(supported(seqs, repeated, &config).unwrap().is_empty());
        assert!(supported(seqs, vec![(0, 2, 4)], &config).is_err());
    }
}
