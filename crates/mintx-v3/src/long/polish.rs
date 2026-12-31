//! Revisit direct RNA reads against a fixed catalog. Local corrections never
//! join clusters and do not change the original cluster membership evidence.
mod index;
mod paths;

use index::Index;
use paths::{Spectrum, Windows};
use std::cmp::Reverse;
use std::collections::HashMap;

use anyhow::{ensure, Result};
use mintx_io::reads::Reads;

use super::align::{Aligner, Edit, Overlap, MAX_RUN};
use super::denovo::{seed_length, sketch_into, trim_tail, Catalog, Seed, MAX_POSTINGS, MAX_VOTERS};
use super::{batches, ConsensusStats, EndOptions, LongReads};
use crate::MemoryLimit;

// Only uppercase DNA contributes insertion votes. A zero represents
// a deletion in a base call. All other symbols abstain.
const ALLELES: &[u8; 5] = b"ACGT\0";
const ALLELE_INDEX: [u8; 256] = {
    let mut table = [u8::MAX; 256];
    let mut i = 0;
    while i < ALLELES.len() {
        table[ALLELES[i] as usize] = i as u8;
        i += 1;
    }
    table
};

// Five bits per allele and a final five bits for depth. An accepted
// overlap has at most one base call per site, so no count exceeds depth.
#[derive(Clone, Copy, Default)]
struct Site(u32);

impl Site {
    const BITS: usize = 5;
    const MASK: u32 = (1 << Self::BITS) - 1;
    const DEPTH_SHIFT: usize = Self::BITS * ALLELES.len();
    const FULL: u32 = {
        assert!(Self::DEPTH_SHIFT + Self::BITS <= u32::BITS as usize);
        assert!(MAX_VOTERS <= Self::MASK as usize);
        (MAX_VOTERS as u32) << Self::DEPTH_SHIFT
    };

    fn depth(self) -> u32 {
        self.0 >> Self::DEPTH_SHIFT
    }

    fn accepts(self) -> bool {
        self.0 < Self::FULL
    }

    fn cover(&mut self) {
        self.0 += u32::from(self.accepts()) << Self::DEPTH_SHIFT;
    }

    fn count(self, i: usize) -> u32 {
        (self.0 >> (Self::BITS * i)) & Self::MASK
    }

    fn vote(&mut self, b: u8) {
        let i = ALLELE_INDEX[b as usize] as usize;
        if i < ALLELES.len() {
            debug_assert!(self.count(i) < Self::MASK);
            self.0 += 1 << (i * Self::BITS);
        }
    }

    fn supports(self, count: usize) -> bool {
        self.depth() >= 3 && count > self.depth() as usize / 2
    }

    fn call(self, base: u8) -> u8 {
        // Evaluate all five counts in a fixed order. As before, the
        // first supported allele in ALLELES takes precedence.
        let mut call = base;
        for (i, &allele) in ALLELES.iter().enumerate().rev() {
            if self.supports(self.count(i) as usize) {
                call = allele;
            }
        }
        call
    }
}

#[derive(Default)]
struct Pile {
    sites: Vec<Site>,
    // Store the bases in the high bytes. Sorting the word preserves
    // lexicographic order, with zero padding after the last base.
    inserted: Vec<(usize, u64)>,
    windows: Windows,
}

impl Pile {
    fn new(length: usize) -> Self {
        Self {
            sites: vec![Site::default(); length],
            inserted: Vec::new(),
            windows: Windows::default(),
        }
    }

    fn add(&mut self, block: Overlap) {
        // Both ends are exact anchors, so even insertions have an observed
        // following base. Missing flanks never enter the denominator.
        for edit in block.edits {
            match edit.view() {
                Edit::Base(i, b) if self.sites[i].accepts() => self.sites[i].vote(b),
                Edit::Insert(i, seq)
                    if self.sites[i].accepts()
                        && seq.iter().all(|&b| ALLELE_INDEX[b as usize] < 4) =>
                {
                    const { assert!(MAX_RUN <= 8) };
                    let mut bases = [0; 8];
                    bases[..seq.len()].copy_from_slice(seq);
                    self.inserted.push((i, u64::from_be_bytes(bases)));
                }
                _ => {}
            }
        }
        for site in &mut self.sites[block.range] {
            site.cover();
        }
    }

    fn finish(mut self, template: &[u8]) -> Vec<u8> {
        self.inserted.sort_unstable();
        // Test support once per distinct insertion so the per-base loop
        // only has to handle accepted groups.
        let mut insertions = self
            .inserted
            .chunk_by(|a, b| a == b)
            .filter_map(|g| {
                let (i, word) = g[0];
                self.sites[i].supports(g.len()).then_some((i, word))
            })
            .peekable();
        let mut result = Vec::with_capacity(template.len());
        for (i, (&base, &site)) in template.iter().zip(&self.sites).enumerate() {
            while let Some((_, word)) = insertions.next_if(|&(pos, _)| pos == i) {
                result.extend(word.to_be_bytes().into_iter().take_while(|&b| b != 0));
            }
            let call = site.call(base);
            if call != 0 {
                result.push(call);
            }
        }
        result
    }
}

struct Match<'a> {
    id: usize,
    blocks: Vec<Overlap>,
    window: &'a [u8],
}

// The index is shared, but each worker only needs scratch for one read.
// Bound the direct directory independently of catalog size. Colliding ids
// use a sparse map, so a large catalog never needs a full copy per worker.
const DIRECT: usize = 4096;

struct Votes {
    id: usize,
    count: usize,
    last: usize,
}

#[derive(Default)]
struct Recruiter {
    directory: Vec<usize>,
    collisions: HashMap<usize, usize>,
    votes: Vec<Votes>,
    supported: Vec<usize>,
    // (draft offset, read offset, previous hit for this draft). Keeping
    // the hits together avoids one allocation per weak candidate and
    // bounds retained storage by the largest read in this worker's batch.
    hits: Vec<(usize, usize, usize)>,
    anchors: Vec<(usize, usize)>,
    aligner: Aligner,
}

impl Recruiter {
    fn reset(&mut self, drafts: usize) {
        self.directory.clear();
        self.directory.resize(drafts.min(DIRECT), usize::MAX);
        self.collisions.clear();
        self.votes.clear();
        self.supported.clear();
        self.hits.clear();
    }

    fn vote(&mut self, id: usize, pos: usize, offset: usize) {
        let next = self.votes.len();
        let slot = &mut self.directory[id % DIRECT];
        let i = if *slot == usize::MAX {
            *slot = next;
            next
        } else if self.votes[*slot].id == id {
            *slot
        } else {
            *self.collisions.entry(id).or_insert(next)
        };
        if i == next {
            self.votes.push(Votes {
                id,
                count: 0,
                last: 0,
            });
        }
        let votes = &mut self.votes[i];
        self.hits.push((pos, offset, votes.last));
        votes.last = self.hits.len() - 1;
        votes.count += 1;
        if votes.count == 3 {
            self.supported.push(i);
        }
    }

    fn rank(&mut self) {
        self.supported.sort_unstable_by_key(|&i| {
            let v = &self.votes[i];
            (Reverse(v.count), v.id)
        });
        self.supported.truncate(4);
    }

    fn collect_anchors(&mut self, i: usize) {
        self.anchors.clear();
        let votes = &self.votes[i];
        let mut hit = votes.last;
        // The first hit's predecessor is never read as a hit.
        for _ in 0..votes.count {
            let (a, b, previous) = self.hits[hit];
            self.anchors.push((a, b));
            hit = previous;
        }
        self.anchors.sort_unstable();
    }

    // Unlike clustering, a forward read can cover an internal interval of
    // several drafts. Repeated seeds and high multiplicity postings abstain.
    fn recruit<'a>(
        &mut self,
        index: &Index,
        catalog: &Catalog,
        seq: &'a [u8],
        k: usize,
        seeds: &mut Vec<Seed>,
        result: &mut Vec<Match<'a>>,
    ) {
        self.reset(catalog.len());
        for &seed in sketch_into(seq, k, seeds) {
            for (id, pos) in index.get(seed.oriented_key()) {
                self.vote(id, pos, seed.offset);
            }
        }
        self.rank();
        for j in 0..self.supported.len() {
            let i = self.supported[j];
            let id = self.votes[i].id;
            self.collect_anchors(i);
            if let Some((blocks, span)) = self.aligner.blocks(&catalog[id].0, seq, &self.anchors, k)
            {
                // Retain a little context on each side. Only exact words on
                // both sides of an internal patch can authorize a correction.
                let window = &seq[span.start.saturating_sub(90)..(span.end + 90).min(seq.len())];
                result.push(Match { id, blocks, window });
            }
        }
    }
}

// Each draft has its own evidence. Hand out small groups so long or
// deep piles in one part of the catalog do not serialize the round.
fn finish(
    catalog: &mut Catalog,
    mut piles: Vec<Pile>,
    min_len: usize,
    workers: usize,
) -> Result<usize> {
    const CHUNK: usize = 8;
    let workers = workers.min(piles.len().div_ceil(CHUNK)).max(1);
    let width = if workers == 1 {
        piles.len().max(1)
    } else {
        CHUNK
    };
    let jobs = std::sync::Mutex::new(catalog.chunks_mut(width).zip(piles.chunks_mut(width)));
    // Drop the lock before examining any bases. Each worker reuses one
    // table and writes back only to its disjoint slice of the catalog.
    let next = || jobs.lock().expect("polishing queue poisoned").next();
    let counts = crate::parallel::ordered(workers, |_| {
        let mut changed = 0;
        let mut table = Spectrum::new();
        while let Some((drafts, piles)) = next() {
            for ((seq, _), pile) in drafts.iter_mut().zip(piles) {
                let mut pile = std::mem::take(pile);
                let windows = std::mem::take(&mut pile.windows);
                let polished = table.revise(pile.finish(seq), windows);
                if polished.len() >= min_len && polished != *seq {
                    *seq = polished;
                    changed += 1;
                }
            }
        }
        changed
    })?;
    Ok(counts.into_iter().sum())
}

pub(super) fn round(
    input: &LongReads,
    catalog: &mut Catalog,
    stats: &ConsensusStats,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
    ends: EndOptions,
) -> Result<usize> {
    if catalog.is_empty() {
        return Ok(0);
    }
    let k = seed_length(input.platform);
    let mut index = Index::new(stats.output_bases);
    let mut piles = Vec::with_capacity(catalog.len());
    // A new link goes at the head. Insert drafts backwards to visit
    // each seed's postings in catalog order. Restore pile order too.
    let mut seeds = Vec::new();
    for (id, (seq, _)) in catalog.iter().enumerate().rev() {
        if piles.len() % 128 == 0 {
            memory.check("long-read polishing index")?;
        }
        piles.push(Pile::new(seq.len()));
        index.add(id, sketch_into(seq, k, &mut seeds))?;
    }
    drop(seeds);
    piles.reverse();

    let mut reader = Reads::long(&input.path)?;
    let totals = batches(&mut reader, memory, |mut batch| {
        if ends.trim_polya {
            for seq in &mut batch {
                trim_tail(seq);
            }
        }
        let workers = threads.min(batch.len());
        let width = batch.len().div_ceil(workers);
        let parts = crate::parallel::ordered(workers, |i| {
            let mut result = Vec::new();
            let mut worker = Recruiter::default();
            let mut seeds = Vec::new();
            for seq in batch.iter().skip(i * width).take(width) {
                worker.recruit(&index, catalog, seq, k, &mut seeds, &mut result);
            }
            result
        })?;
        for Match { id, blocks, window } in parts.into_iter().flatten() {
            let pile = &mut piles[id];
            pile.windows.add(window, pile.sites.len());
            for block in blocks {
                pile.add(block);
            }
        }
        memory.check("long-read polishing votes")
    })?;
    ensure!(
        totals == (stats.input_records, stats.input_bases),
        "long-read input changed while polishing"
    );
    drop(index);
    // Each worker needs its own 2 MiB word table and a clearing log.
    // Keep one table for bounded runs and amortize each extra table
    // over at least four million bases of accepted evidence.
    let workers = if threads == 1 || memory.bytes().is_some() {
        1
    } else {
        let bases = piles
            .iter()
            .fold(0usize, |n, p| n.saturating_add(p.windows.bases));
        threads.min(bases / (4 << 20)).max(1)
    };
    let changed = finish(catalog, piles, min_len, workers)?;
    memory.check("long-read polishing")?;
    Ok(changed)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::long::align::Change;

    #[test]
    fn reused_recruiter_matches_per_read_groups_including_collisions_and_ties() {
        let mut worker = Recruiter::default();
        let ids = [DIRECT, 5, 0, DIRECT * 2, 3, 5 + DIRECT, 2, DIRECT * 3];
        for round in 0..24 {
            let drafts = if round % 5 == 0 { 6 } else { DIRECT * 3 + 1 };
            worker.reset(drafts);
            let mut groups = HashMap::<usize, Vec<_>>::new();
            for step in 0..8 {
                for j in 0..ids.len() {
                    let id = ids[(j + round) % ids.len()];
                    let n = match round % 4 {
                        0 => 2,
                        1 => 3,
                        _ => (round + id) % 9,
                    };
                    if id < drafts && step < n {
                        let (pos, offset) = (100 - step, step * 2 + id);
                        worker.vote(id, pos, offset);
                        groups.entry(id).or_default().push((pos, offset));
                    }
                }
            }
            let mut expected: Vec<_> = groups.into_iter().filter(|(_, a)| a.len() >= 3).collect();
            expected.sort_unstable_by_key(|(id, a)| (Reverse(a.len()), *id));
            expected.truncate(4);
            worker.rank();
            assert_eq!(worker.supported.len(), expected.len());
            for (j, (id, mut anchors)) in expected.into_iter().enumerate() {
                let i = worker.supported[j];
                assert_eq!(worker.votes[i].id, id);
                worker.collect_anchors(i);
                anchors.sort_unstable();
                assert_eq!(worker.anchors, anchors);
            }
        }
    }

    #[test]
    fn finishing_disjoint_drafts_preserves_order_counts_and_minimum_length() {
        let template = b"ACTAGGTCAATGCGTACTTCAGTTCGACTCTCAATAGACGGTAGATACC";
        let mut alt = template.to_vec();
        alt[24] = b'T';
        for workers in [1, 2, 4, 32] {
            let mut catalog = Vec::new();
            let mut piles = Vec::new();
            let mut expected = Vec::new();
            // An uneven last group, repairs from both kinds of evidence,
            // and deletions that would make a draft too short.
            for i in 0..67 {
                let mut pile = Pile::new(template.len());
                for _ in 0..3 {
                    match i % 4 {
                        1 => pile.windows.add(&alt, template.len()),
                        2 | 3 => pile.add(Overlap {
                            range: 0..template.len(),
                            score: 1,
                            edits: vec![Change::Base(24, if i % 4 == 2 { b'T' } else { 0 })],
                        }),
                        _ => {}
                    }
                }
                catalog.push((template.to_vec(), i));
                piles.push(pile);
                let seq = if matches!(i % 4, 1 | 2) {
                    alt.clone()
                } else {
                    template.to_vec()
                };
                expected.push((seq, i));
            }
            assert_eq!(
                finish(&mut catalog, piles, template.len(), workers).unwrap(),
                34
            );
            assert_eq!(catalog, expected);
        }
    }

    #[test]
    fn every_majority_and_tie_preserves_its_allele() {
        for depth in 0..=MAX_VOTERS {
            for n in 0..=depth {
                let mut pile = Pile::new(ALLELES.len());
                for read in 0..depth {
                    let edits = (0..ALLELES.len())
                        .map(|i| {
                            let j = (i + usize::from(read >= n)) % ALLELES.len();
                            Change::Base(i, ALLELES[j])
                        })
                        .collect();
                    pile.add(Overlap {
                        range: 0..ALLELES.len(),
                        score: 0,
                        edits,
                    });
                }
                let expected: Vec<_> = (0..ALLELES.len())
                    .map(|i| {
                        if depth >= 3 && 2 * n > depth {
                            ALLELES[i]
                        } else if depth >= 3 && 2 * (depth - n) > depth {
                            ALLELES[(i + 1) % ALLELES.len()]
                        } else {
                            b'N'
                        }
                    })
                    .filter(|&b| b != 0)
                    .collect();
                assert_eq!(pile.finish(b"NNNNN"), expected, "depth {depth}, votes {n}");
            }
        }
    }

    #[test]
    fn local_votes_accept_only_uppercase_dna_and_base_deletions() {
        let mut pile = Pile::new(256);
        for _ in 0..3 {
            let edits = (0..=u8::MAX)
                .flat_map(|base| {
                    let i = base as usize;
                    [Change::insert(i, &[base]), Change::Base(i, base)]
                })
                .collect();
            pile.add(Overlap {
                range: 0..256,
                score: 0,
                edits,
            });
        }
        let mut expected = Vec::new();
        for b in 0..=u8::MAX {
            match b {
                b'A' | b'C' | b'G' | b'T' => expected.extend([b, b]),
                0 => {}
                _ => expected.push(b'N'),
            }
        }
        assert_eq!(pile.finish(&[b'N'; 256]), expected);
    }

    #[test]
    fn insertions_distinguish_lengths_and_skip_unsupported_positions() {
        let mut pile = Pile::new(5);
        for i in 0..7 {
            let mut edits = vec![
                Change::insert(0, if i < 4 { b"AC" } else { b"ACG" }),
                Change::insert(2, if i < 4 { b"AN" } else { b"AG" }),
                Change::insert(4, if i < 4 { b"TGCATG" } else { b"TGCAT" }),
            ];
            if i < 3 {
                edits.push(Change::insert(1, b"A"));
            }
            pile.add(Overlap {
                range: 0..5,
                score: 0,
                edits,
            });
        }
        assert_eq!(pile.finish(b"GGGGG"), b"ACGGGGTGCATGG");
    }

    #[test]
    fn local_votes_require_depth_and_strict_majorities_even_at_the_cap() {
        let mut pile = Pile::new(8);
        for n in 0..(MAX_VOTERS + 20) {
            let mut edits = Vec::new();
            if n < 2 {
                edits.push(Change::Base(0, b'G'));
            }
            if !(15..MAX_VOTERS).contains(&n) {
                edits.push(Change::Base(2, b'T'));
                edits.push(Change::insert(3, b"AG"));
            }
            if n < 16 {
                edits.push(Change::Base(4, 0));
                edits.push(Change::insert(5, b"TC"));
                edits.push(Change::Base(5, b'G'));
                edits.push(Change::Base(6, b'N'));
            }
            pile.add(Overlap {
                range: if n < 2 { 0..8 } else { 1..8 },
                score: 0,
                edits,
            });
        }
        assert_eq!(pile.finish(b"ACGTACGT"), b"ACGTTCGGT");
    }

    #[test]
    fn unsupported_gap_breaks_local_coverage_and_discards_failed_traceback() {
        let mut aligner = Aligner::default();
        let seq = vec![b'A'; 330];
        let mut read = seq.clone();
        read[118..128].fill(b'G');
        read[50] = b'C';
        let anchors = [
            (2, 2),
            (30, 30),
            (93, 93),
            (150, 150),
            (200, 200),
            (248, 248),
        ];
        let (blocks, span) = aligner.blocks(&seq, &read, &anchors, 11).unwrap();
        assert_eq!(span, 2..259);
        assert_eq!(blocks.len(), 2);
        assert_eq!(blocks[0].range, 2..104);
        assert_eq!(blocks[0].edits, vec![Change::Base(50, b'C')]);
        assert_eq!(blocks[1].range, 150..259);
        assert!(blocks[1].edits.is_empty());
        assert!(aligner.blocks(&seq, &read, &anchors[..2], 11).is_none());
    }
}
