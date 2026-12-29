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

// Unlike clustering, a forward read can cover an internal interval of
// several drafts. Repeated seeds and high multiplicity postings abstain.
fn recruit<'a>(
    index: &Index,
    catalog: &Catalog,
    seq: &'a [u8],
    k: usize,
    aligner: &mut Aligner,
    result: &mut Vec<Match<'a>>,
) {
    let mut candidates = HashMap::<usize, Vec<(usize, usize)>>::new();
    for s in sketch(seq, k) {
        let key = (s.key << 1) | u64::from(s.forward);
        if let Some(postings) = index.get(&key).filter(|xs| xs.len() <= MAX_POSTINGS) {
            for &(id, pos) in postings {
                candidates.entry(id).or_default().push((pos, s.offset));
            }
        }
    }
    let mut best: Vec<_> = candidates
        .into_iter()
        .filter(|(_, a)| a.len() >= 3)
        .collect();
    best.sort_unstable_by_key(|(id, anchors)| (Reverse(anchors.len()), *id));
    for (id, mut anchors) in best.into_iter().take(4) {
        anchors.sort_unstable();
        if let Some((blocks, span)) = aligner.blocks(&catalog[id].0, seq, &anchors, k) {
            // Retain a little context on each side. Only exact words on
            // both sides of an internal patch can authorize a correction.
            let window = &seq[span.start.saturating_sub(90)..(span.end + 90).min(seq.len())];
            result.push(Match { id, blocks, window });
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
            let key = (s.key << 1) | u64::from(s.forward);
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
            let mut aligner = Aligner::default();
            for seq in batch.iter().skip(i * width).take(width) {
                recruit(&index, catalog, seq, k, &mut aligner, &mut result);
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
