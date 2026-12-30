//! Sparse, strand-invariant anchors for ungapped raw-fragment placement.
//! A read must have one offset on a target. Do not elect the best matching
//! transcript, which would favor the assembled allele before testing it.
use anyhow::{ensure, Context, Result};
use mintx_io::{reads::Fragment, Record};
use mintx_kmer::{complement_base, encode_base, visit_closed_syncmers_until, ClosedSyncmerConfig};
use mintx_v3::MemoryLimit;

const K: usize = 19;
const CONFIG: ClosedSyncmerConfig = ClosedSyncmerConfig { k: K, s: K - 8 };
const MAX_TARGETS: usize = 8;
const MAX_HITS: usize = 512;
const MAX_SEEDS: usize = 1 << 23;
const MAX_INSERT: usize = 600;
const BUCKET_BITS: usize = 16;

#[derive(Clone, Copy, Ord, PartialOrd, Eq, PartialEq)]
struct Seed {
    key: u64,
    tx: u32,
    // The low bit carries the strand of this exact catalog word.
    position: u32,
}

pub(super) struct Index {
    seeds: Vec<Seed>,
    buckets: Vec<u32>,
    pub repeated: Vec<Vec<bool>>,
}

fn bucket(key: u64) -> usize {
    (key >> (2 * K - BUCKET_BITS)) as usize
}

impl Index {
    pub fn build(records: &[Record], memory: MemoryLimit) -> Result<Self> {
        let mut seeds = Vec::new();
        let mut repeated = Vec::new();
        let mut indexed = 0;
        for (tx, r) in records.iter().enumerate() {
            if tx % 128 == 0 || seeds.len() - indexed >= 1 << 18 {
                memory.check("indexing --phased-out anchors")?;
                indexed = seeds.len();
            }
            let mut overflow = false;
            visit_closed_syncmers_until(&r.seq, CONFIG, |seed, forward| {
                if seeds.len() == MAX_SEEDS {
                    overflow = true;
                    return true;
                }
                seeds.push(Seed {
                    key: seed.key.bits() as u64,
                    tx: tx as u32,
                    position: (seed.position as u32) << 1 | u32::from(forward),
                });
                false
            });
            ensure!(
                !overflow,
                "--phased-out exceeds {MAX_SEEDS} catalog anchors"
            );
            repeated.push(vec![false; r.seq.len()]);
        }
        memory.check("sorting --phased-out anchors")?;
        seeds.sort_unstable();
        let mut buckets = vec![0; (1 << BUCKET_BITS) + 1];
        let mut kept = 0;
        let mut i = 0;
        while i < seeds.len() {
            let key = seeds[i].key;
            let begin = i;
            while i < seeds.len() && seeds[i].key == key {
                i += 1;
            }
            let group = &seeds[begin..i];
            if group.len() > MAX_TARGETS || group.windows(2).any(|w| w[0].tx == w[1].tx) {
                // Neither a within-record repeat nor a high-copy word can
                // locate evidence. Protect its neighborhood as well.
                for seed in group {
                    let start = (seed.position >> 1) as usize;
                    repeated[seed.tx as usize][start..start + K].fill(true);
                }
            } else {
                buckets[bucket(key) + 1] += group.len() as u32;
                seeds.copy_within(begin..i, kept);
                kept += i - begin;
            }
        }
        for i in 1..buckets.len() {
            buckets[i] += buckets[i - 1];
        }
        seeds.truncate(kept);
        memory.check("finishing --phased-out anchor index")?;
        Ok(Self {
            seeds,
            buckets,
            repeated,
        })
    }

    fn get(&self, key: u64) -> &[Seed] {
        let b = bucket(key);
        let seeds = &self.seeds[self.buckets[b] as usize..self.buckets[b + 1] as usize];
        let start = seeds.partition_point(|s| s.key < key);
        let mut end = start;
        while end < seeds.len() && seeds[end].key == key {
            end += 1;
        }
        &seeds[start..end]
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Offset {
    tx: u32,
    start: i32,
    reverse: bool,
}

#[derive(Default)]
struct End {
    hits: Vec<(Offset, usize)>,
    offsets: Vec<Offset>,
    reverse: Vec<u8>,
}

impl End {
    fn locate(&mut self, index: &Index, records: &[Record], read: &[u8]) -> bool {
        self.hits.clear();
        self.offsets.clear();
        visit_closed_syncmers_until(read, CONFIG, |seed, forward| {
            for hit in index.get(seed.key.bits() as u64) {
                let reverse = forward != (hit.position & 1 == 1);
                let pos = if reverse {
                    read.len() - K - seed.position
                } else {
                    seed.position
                };
                let start = (hit.position >> 1) as i32 - pos as i32;
                let stop =
                    (start + read.len() as i32).min(records[hit.tx as usize].seq.len() as i32);
                let aligned = (stop - start.max(0)) as usize;
                // Keep two genuine internal anchors, even when a read
                // extends outside this partial transcript. No extrapolation.
                if aligned == read.len() || aligned >= 40 && aligned * 2 >= read.len() {
                    self.hits.push((
                        Offset {
                            tx: hit.tx,
                            start,
                            reverse,
                        },
                        pos,
                    ));
                    if self.hits.len() > MAX_HITS {
                        return true;
                    }
                }
            }
            false
        });
        if self.hits.len() > MAX_HITS {
            return false;
        }
        self.hits.sort_unstable();
        for target in self.hits.chunk_by(|a, b| a.0.tx == b.0.tx) {
            let mut placements = target
                .chunk_by(|a, b| a.0 == b.0)
                .filter(|g| g.last().unwrap().1 - g[0].1 >= 4);
            if let (Some(group), None) = (placements.next(), placements.next()) {
                self.offsets.push(group[0].0);
            }
        }
        if self.offsets.is_empty() || self.offsets.len() > MAX_TARGETS {
            return false;
        }
        if self.offsets.iter().any(|o| o.reverse) {
            self.orient(read);
        }
        true
    }

    fn orient(&mut self, read: &[u8]) {
        self.reverse.clear();
        self.reverse
            .extend(read.iter().rev().map(|&b| complement_base(b)));
    }

    fn placed<'a>(&'a self, read: &'a [u8], offset: Offset, len: usize) -> Mate<'a> {
        let seq = if offset.reverse { &self.reverse } else { read };
        Mate::clip(seq, offset.start, len).expect("anchor overlaps target")
    }
}

#[derive(Clone, Copy)]
struct Mate<'a> {
    start: usize,
    seq: &'a [u8],
    origin: i32,
    stop: i32,
}

impl<'a> Mate<'a> {
    fn clip(seq: &'a [u8], origin: i32, len: usize) -> Option<Self> {
        let from = (-origin).max(0) as usize;
        let to = seq.len().min(len.checked_add_signed(-(origin as isize))?);
        (from < to).then(|| Self {
            start: origin.max(0) as usize,
            seq: &seq[from..to],
            origin,
            stop: origin + seq.len() as i32,
        })
    }

    fn end(self) -> usize {
        self.start + self.seq.len()
    }

    fn base(self, pos: usize) -> Option<u8> {
        self.seq
            .get(pos.checked_sub(self.start)?)
            .copied()
            .and_then(encode_base)
    }

    fn agrees(self, target: &[u8]) -> bool {
        let (mut missing, mut different) = (0, 0);
        for (&base, &reference) in self.seq.iter().zip(&target[self.start..]) {
            if encode_base(base).is_none() {
                missing += 1;
            } else if base != reference {
                different += 1;
            }
        }
        missing * 5 <= self.seq.len() && different * 100 <= 6 * self.seq.len()
    }
}

// Both ends are now on the FASTA strand. Coordinates always increase,
// including when the library's R2 supplies the leftmost end.
#[derive(Clone, Copy)]
pub(super) struct Placement<'a> {
    left: Mate<'a>,
    right: Option<Mate<'a>>,
    first_reverse: bool,
}

// Inward-facing mates have one forward and one reverse end. The outer
// (unclipped) endpoints and R1 strand recover both offsets, even for R2
// on the left, unequal read lengths or a negative origin. Zero span is SE.
// Keep the signed origin intact. The other word holds the strand in bit
// zero, the span in the next ten bits and the target in the upper bits.
const SPAN_BITS: u32 = 10;
const _: () =
    assert!(MAX_INSERT < 1 << SPAN_BITS && super::MAX_RECORDS <= 1 << (u32::BITS - SPAN_BITS - 1));

#[derive(Clone, Copy)]
pub(super) struct Location {
    origin: i32,
    code: u32,
}

impl Location {
    fn first_reverse(self) -> bool {
        self.code & 1 != 0
    }

    fn span(self) -> i32 {
        ((self.code >> 1) & ((1 << SPAN_BITS) - 1)) as i32
    }

    fn tx(self) -> usize {
        (self.code >> (SPAN_BITS + 1)) as usize
    }
}

impl Placement<'_> {
    pub fn location(self, tx: usize) -> Location {
        let origin = self.left.origin;
        let span = self.right.map_or(0, |r| (r.stop - origin) as u32);
        let code = ((tx as u32) << SPAN_BITS) | span;
        Location {
            origin,
            code: (code << 1) | u32::from(self.first_reverse),
        }
    }

    pub fn start(self) -> usize {
        self.left.start
    }

    pub fn end(self) -> usize {
        self.right.unwrap_or(self.left).end()
    }

    pub fn endpoints(self) -> [i32; 2] {
        [self.left.origin, self.right.unwrap_or(self.left).stop]
    }

    pub fn base(self, pos: usize) -> Option<u8> {
        match (self.left.base(pos), self.right.and_then(|r| r.base(pos))) {
            (Some(a), Some(b)) if a != b => None,
            (a, b) => a.or(b),
        }
    }

    // A hole in one mate may be covered by the other for a pileup
    // vote, but may not complete a contiguous witness in the first.
    pub fn flanks(self, pos: usize, limit: usize) -> [(usize, usize); 2] {
        [Some(self.left), self.right].map(|end| match end {
            Some(r) if r.base(pos).is_some() => {
                let i = pos - r.start;
                let called = |&&b: &&u8| encode_base(b).is_some();
                let l = r.seq[..i]
                    .iter()
                    .rev()
                    .take(limit)
                    .take_while(called)
                    .count();
                let h = r.seq[i + 1..].iter().take(limit).take_while(called).count();
                (l, h)
            }
            _ => (0, 0),
        })
    }

    pub fn pileup(self, counts: &mut [[u16; 4]]) {
        let first = self.left.start..self.left.end();
        let tail = self.right.map_or(0..0, |r| r.start.max(first.end)..r.end());
        // Every position in the union of the two ends exactly once.
        for pos in first.chain(tail) {
            if let Some(code) = self.base(pos) {
                let n = &mut counts[pos][code as usize];
                *n = n.saturating_add(1);
            }
        }
    }
}

#[derive(Default)]
pub(super) struct Mapper {
    first: End,
    second: End,
}

impl Mapper {
    pub fn visit(
        &mut self,
        index: &Index,
        records: &[Record],
        f: &Fragment,
        mut visit: impl FnMut(usize, Placement<'_>),
    ) -> usize {
        let left = &f.left.seq;
        if !self.first.locate(index, records, left) {
            return 0;
        }
        if let Some(second) = &f.right {
            if !self.second.locate(index, records, &second.seq) {
                return 0;
            }
        }
        let mut matches = [None; MAX_TARGETS];
        let mut n = 0;
        let mut span = None;
        for &a in &self.first.offsets {
            let tx = a.tx as usize;
            let target = &records[tx].seq;
            let first = self.first.placed(left, a, target.len());
            let placed = if let Some(r) = &f.right {
                let Some(&b) = self.second.offsets.iter().find(|b| b.tx == a.tx) else {
                    continue;
                };
                if a.reverse == b.reverse {
                    continue;
                }
                let second = self.second.placed(&r.seq, b, target.len());
                let (left, right) = if a.reverse {
                    (second, first)
                } else {
                    (first, second)
                };
                if left.origin > right.origin
                    || left.stop > right.stop
                    || right.stop - left.origin > MAX_INSERT as i32
                {
                    continue;
                }
                Placement {
                    left,
                    right: Some(right),
                    first_reverse: a.reverse,
                }
            } else {
                Placement {
                    left: first,
                    right: None,
                    first_reverse: a.reverse,
                }
            };
            if placed.left.agrees(target) && placed.right.is_none_or(|r| r.agrees(target)) {
                // Do not phase across competing insert geometries, for
                // instance when a pair also maps across an exon skip.
                let [start, stop] = placed.endpoints();
                if span
                    .replace(stop - start)
                    .is_some_and(|d| d != stop - start)
                {
                    return 0;
                }
                matches[n] = Some((tx, placed));
                n += 1;
            }
        }
        for (tx, p) in matches.into_iter().take(n).flatten() {
            visit(tx, p);
        }
        n
    }

    // Only called for the original fragment or after its complete raw
    // prefix has been verified. Never carry borrowed bases between passes.
    pub fn revisit(
        &mut self,
        records: &[Record],
        f: &Fragment,
        hits: &[Location],
        mut visit: impl FnMut(usize, Placement<'_>),
    ) -> Result<()> {
        if hits.iter().any(|h| h.first_reverse()) {
            self.first.orient(&f.left.seq);
        }
        if let Some(r) = &f.right {
            if hits.iter().any(|h| !h.first_reverse()) {
                self.second.orient(&r.seq);
            }
        }
        for &hit in hits {
            let tx = hit.tx();
            let origin = hit.origin;
            let span = hit.span();
            let first_reverse = hit.first_reverse();
            let len = records[tx].seq.len();
            let first = if first_reverse {
                &self.first.reverse
            } else {
                &f.left.seq
            };
            let (left, right) = match &f.right {
                Some(r) if span != 0 => {
                    let (a, b) = if first_reverse {
                        (&r.seq, first)
                    } else {
                        (first, &self.second.reverse)
                    };
                    let stop = origin + span;
                    let start = stop - b.len() as i32;
                    ensure!(
                        origin <= start && origin + a.len() as i32 <= stop,
                        "invalid phased mate span"
                    );
                    (
                        a,
                        Some(Mate::clip(b, start, len).context("invalid phased right overlap")?),
                    )
                }
                None if span == 0 => (first, None),
                _ => anyhow::bail!("invalid phased mate layout"),
            };
            let left = Mate::clip(left, origin, len).context("invalid phased left overlap")?;
            visit(
                tx,
                Placement {
                    left,
                    right,
                    first_reverse,
                },
            );
        }
        Ok(())
    }
}

#[test]
fn packed_location_preserves_catalog_and_insert_extremes() {
    let bases = [b'A'; 100];
    for first_reverse in [false, true] {
        let p = Placement {
            left: Mate::clip(&bases, -50, 550).unwrap(),
            right: Some(Mate::clip(&bases, 450, 550).unwrap()),
            first_reverse,
        };
        let tx = super::MAX_RECORDS - 1;
        let hit = p.location(tx);
        assert_eq!(
            (hit.tx(), hit.origin, hit.span(), hit.first_reverse()),
            (tx, -50, 600, first_reverse)
        );
    }
}
