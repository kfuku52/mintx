//! Revisit direct RNA reads against a fixed catalog. Local corrections never
//! join clusters and do not change the original cluster membership evidence.
mod paths;

use paths::{Spectrum, Windows};
use std::cmp::Reverse;
use std::collections::HashMap;

use anyhow::{ensure, Result};
use mintx_io::reads::Reads;

use super::align::{Aligner, Edit, Overlap, MAX_RUN};
use super::denovo::{seed_length, sketch, trim_tail, Catalog, MAX_POSTINGS, MAX_VOTERS};
use super::{batches, ConsensusStats, EndOptions, LongReads};
use crate::MemoryLimit;

type Index = HashMap<u64, Vec<(usize, usize)>>;

// Count substitutions and deletions in place. The gap aligner bounds an
// insertion by MAX_RUN so the rarer inserted strings can be stored inline.
const ALLELES: &[u8; 5] = b"ACGT\0";
#[derive(Default)]
struct Site {
    depth: u8,
    alt: [u8; 5],
}

impl Site {
    fn supports(&self, count: usize) -> bool {
        self.depth >= 3 && count > usize::from(self.depth) / 2
    }
}

struct Pile {
    sites: Vec<Site>,
    inserted: Vec<(usize, [u8; MAX_RUN])>,
    windows: Windows,
}

impl Pile {
    fn new(length: usize) -> Self {
        Self {
            sites: (0..length).map(|_| Site::default()).collect(),
            inserted: Vec::new(),
            windows: Windows::default(),
        }
    }

    fn add(&mut self, block: Overlap) {
        // Both ends are exact anchors, so even insertions have an observed
        // following base. Missing flanks never enter the denominator.
        for edit in block.edits {
            match edit.view() {
                Edit::Base(i, b) if self.sites[i].depth < MAX_VOTERS as u8 => {
                    if let Some(a) = ALLELES.iter().position(|&x| x == b) {
                        self.sites[i].alt[a] += 1;
                    }
                }
                Edit::Insert(i, seq)
                    if self.sites[i].depth < MAX_VOTERS as u8
                        && seq.iter().all(|b| b"ACGT".contains(b)) =>
                {
                    let mut bases = [0; MAX_RUN];
                    bases[..seq.len()].copy_from_slice(seq);
                    self.inserted.push((i, bases));
                }
                _ => {}
            }
        }
        for site in &mut self.sites[block.range] {
            site.depth = (site.depth + 1).min(MAX_VOTERS as u8);
        }
    }

    fn finish(mut self, template: &[u8]) -> Vec<u8> {
        self.inserted.sort_unstable();
        let mut insertions = self.inserted.chunk_by(|a, b| a == b).peekable();
        let mut result = Vec::with_capacity(template.len());
        for (i, (&base, site)) in template.iter().zip(self.sites).enumerate() {
            while let Some(group) = insertions.next_if(|g| g[0].0 == i) {
                if site.supports(group.len()) {
                    result.extend(group[0].1.iter().take_while(|&&b| b != 0));
                }
            }
            let call = site
                .alt
                .iter()
                .position(|&n| site.supports(n.into()))
                .map_or(base, |a| ALLELES[a]);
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
        result: &mut Vec<Match<'a>>,
    ) {
        self.reset(catalog.len());
        for s in sketch(seq, k) {
            let key = s.oriented_key();
            if let Some(postings) = index.get(&key).filter(|xs| xs.len() <= MAX_POSTINGS) {
                for &(id, pos) in postings {
                    self.vote(id, pos, s.offset);
                }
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
    let mut index = Index::new();
    let mut piles = Vec::with_capacity(catalog.len());
    for (id, (seq, _)) in catalog.iter().enumerate() {
        if id % 128 == 0 {
            memory.check("long-read polishing index")?;
        }
        piles.push(Pile::new(seq.len()));
        for s in sketch(seq, k) {
            let key = s.oriented_key();
            let hits = index.entry(key).or_default();
            if hits.len() <= MAX_POSTINGS {
                hits.push((id, s.offset));
            }
        }
    }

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
            for seq in batch.iter().skip(i * width).take(width) {
                worker.recruit(&index, catalog, seq, k, &mut result);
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
    let mut changed = 0;
    let mut table = Spectrum::new();
    for ((seq, _), mut pile) in catalog.iter_mut().zip(piles) {
        let windows = std::mem::take(&mut pile.windows);
        let polished = pile.finish(seq);
        let polished = table.revise(polished, windows);
        if polished.len() >= min_len && polished != *seq {
            *seq = polished;
            changed += 1;
        }
    }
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
