//! Physical end 2*i is the right end of record i, 2*i+1 its left.
//! A read always points out of the end it anchors.
use super::{rev, words, Dna};
use anyhow::{ensure, Result};
use mintx_io::{normalized_pair_id, Reader, Record};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;

const SEED: usize = 21;
const WINDOW: usize = 320;
const STEP: usize = 8;
pub const CAP: usize = 256;
pub const FLANK: usize = 28;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Anchor {
    pub end: usize,
    pub distance: usize, // outer coordinate to parent tip
}

#[derive(Default)]
struct Seed {
    count: u8,
    tx: usize,
    pos: usize,
    forward: bool,
}

pub struct Index {
    seeds: HashMap<u64, Seed>,
    pub eligible: Vec<bool>,
}

fn complex(s: &[u8]) -> bool {
    let mut n = [0; 4];
    for &b in s {
        n[((b >> 1) & 3) as usize] += 1;
    }
    n.iter().filter(|&&x| x >= 3).count() >= 3
}

impl Index {
    pub fn new(base: &[Dna]) -> Self {
        let mut seeds = HashMap::new();
        for s in base {
            words(s, SEED, |i, f, r| {
                let from_right = s.len() - i - SEED;
                if ((i <= WINDOW - SEED && i % STEP == 0)
                    || (from_right <= WINDOW - SEED && from_right % STEP == 0))
                    && complex(&s[i..i + SEED])
                {
                    seeds.insert(f.min(r), Seed::default());
                }
            });
        }
        // Count *all* positions, including unsampled interiors and opposite strands.
        for (tx, s) in base.iter().enumerate() {
            words(s, SEED, |pos, f, r| {
                if let Some(seed) = seeds.get_mut(&f.min(r)) {
                    *seed = Seed {
                        count: seed.count.saturating_add(1),
                        tx,
                        pos,
                        forward: f < r,
                    };
                }
            });
        }
        let mut eligible = vec![false; base.len() * 2];
        seeds.retain(|_, s| {
            if s.count != 1 {
                return false;
            }
            for (side, d) in [base[s.tx].len() - s.pos, s.pos + SEED]
                .into_iter()
                .enumerate()
            {
                if d <= WINDOW {
                    eligible[2 * s.tx + side] = true;
                }
            }
            true
        });
        Self { seeds, eligible }
    }

    pub fn place(&self, base: &[Dna], read: &[u8]) -> Option<Anchor> {
        if read.len() < FLANK {
            return None;
        }
        let (mut anchor, mut conflict) = (None, false);
        words(&read[..FLANK], SEED, |i, f, r| {
            if let Some(seed) = self.seeds.get(&f.min(r)) {
                let backward = (f < r) != seed.forward;
                let distance = i + if backward {
                    seed.pos + SEED
                } else {
                    base[seed.tx].len() - seed.pos
                };
                let hit = Anchor {
                    end: 2 * seed.tx + backward as usize,
                    distance,
                };
                conflict |= anchor.replace(hit).is_some_and(|old| old != hit);
            }
        });
        let a = anchor?;
        let s = &base[a.end / 2];
        let d = a.distance;
        if conflict || d > s.len().min(WINDOW) || d < FLANK {
            return None;
        }
        let n = d.min(read.len());
        let agree = if a.end % 2 == 0 {
            s[s.len() - d..][..n] == read[..n]
        } else {
            s[d - n..d]
                .iter()
                .rev()
                .map(|&b| super::complement(b))
                .eq(read[..n].iter().copied())
        };
        agree.then_some(a)
    }
}

pub struct Pair {
    pub reads: [Dna; 2],
    pub hits: [Option<Anchor>; 2],
}

#[derive(Default)]
pub struct Bin {
    pub ids: Vec<usize>,
    pub count: usize,
    pub degree: usize,
}

pub type Link = (usize, usize);

pub struct Pool {
    pub bins: Vec<Bin>,
    pub pairs: Vec<Pair>,
    pub links: BTreeMap<Link, usize>,
    pub scanned: usize,
    pub recruited: usize,
    pub two: usize,
    pub same: usize,
    pub far: usize,
}

impl Pool {
    pub fn new(n: usize) -> Self {
        Self {
            bins: (0..2 * n).map(|_| Bin::default()).collect(),
            pairs: vec![],
            links: BTreeMap::new(),
            scanned: 0,
            recruited: 0,
            two: 0,
            same: 0,
            far: 0,
        }
    }

    pub fn recruit(&mut self, pair: Pair) {
        self.scanned += 1;
        if pair.hits == [None, None] {
            return;
        }
        self.recruited += 1;
        let mut keep = false;
        for (i, hit) in pair.hits.iter().enumerate() {
            let Some(a) = hit else { continue };
            if i == 1 && pair.hits[0].is_some_and(|h| h.end == a.end) {
                continue;
            }
            let bin = &mut self.bins[a.end];
            bin.count += 1;
            if bin.count <= CAP {
                bin.ids.push(self.pairs.len());
                keep = true;
            }
        }
        if let [Some(a), Some(b)] = pair.hits {
            self.two += 1;
            if a.end / 2 == b.end / 2 {
                self.same += 1;
            } else if a.distance + b.distance > 600 + super::RIM {
                self.far += 1;
            } else {
                let key = (a.end.min(b.end), a.end.max(b.end));
                let v = self.links.entry(key).or_default();
                if *v == 0 {
                    self.bins[a.end].degree += 1;
                    self.bins[b.end].degree += 1;
                }
                *v += 1;
            }
        }
        if keep {
            self.pairs.push(pair);
        }
    }
}

fn mask(mut record: Record) -> Result<Dna> {
    let q = record
        .qual
        .as_ref()
        .ok_or_else(|| anyhow::anyhow!("expected FASTQ"))?;
    ensure!(
        (1..=512).contains(&record.seq.len()) && q.len() == record.seq.len(),
        "read length"
    );
    for (b, &quality) in record.seq.iter_mut().zip(q) {
        ensure!(
            b"ACGTN".contains(b) && (33..=126).contains(&quality),
            "invalid FASTQ"
        );
        if quality < 43 {
            *b = b'N';
        }
    }
    Ok(record.seq)
}

pub fn scan(base: &[Dna], index: &Index, paths: &[String]) -> Result<Pool> {
    let mut left = Reader::from_path(Path::new(&paths[0]))?;
    let mut right = Reader::from_path(Path::new(&paths[1]))?;
    let mut pool = Pool::new(base.len());
    loop {
        let pair = match (left.next_record()?, right.next_record()?) {
            (Some(a), Some(b)) => [a, b],
            (None, None) => break,
            _ => anyhow::bail!("unequal mate counts"),
        };
        let name = normalized_pair_id(&pair[0].id);
        ensure!(
            !name.is_empty()
                && name == normalized_pair_id(&pair[1].id)
                && !pair[0].id.ends_with("/2")
                && !pair[1].id.ends_with("/1"),
            "mate ID mismatch"
        );
        let [a, b] = pair;
        let reads = [mask(a)?, mask(b)?];
        let hits = reads.each_ref().map(|r| index.place(base, r));
        pool.recruit(Pair { reads, hits });
    }
    ensure!(pool.scanned > 0, "empty input");
    Ok(pool)
}

pub fn oriented(base: &[Dna], end: usize) -> Dna {
    let s = &base[end / 2];
    if end % 2 == 0 {
        s.clone()
    } else {
        rev(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::random;

    #[test]
    fn repeats_interior_reverse_or_same_record_disable_seed() {
        let x = random(240);
        let read = &x[184..];
        let mut other = vec![b'A'; 401];
        other.extend(rev(read));
        other.extend(vec![b'T'; 400]);
        for base in [vec![x.clone(), other], vec![[read, &x].concat()]] {
            let index = Index::new(&base);
            assert_eq!(index.place(&base, read), None);
        }
        assert!(!complex(&[b'A'; SEED]));
    }

    #[test]
    fn strand_offset_and_exact_flank() {
        let base = vec![random(900)];
        let ix = Index::new(&base);
        for d in 28..=320 {
            for end in [0, 1] {
                let seq = oriented(&base, end);
                let r = &seq[900 - d..];
                let offset = (d - 21) % 8;
                let seed = &r[offset..offset + 21];
                let diverse = b"ACGT"
                    .iter()
                    .filter(|&b| seed.iter().filter(|&c| c == b).count() >= 3)
                    .count()
                    >= 3;
                assert_eq!(
                    ix.place(&base, r),
                    diverse.then_some(Anchor { end, distance: d })
                );
                let mut bad = r.to_vec();
                bad[d - 1] = b'N';
                assert_eq!(ix.place(&base, &bad), None);
            }
        }
    }

    #[test]
    fn low_quality_breaks_words() {
        let q = Record {
            id: "x".into(),
            seq: b"TCAG".to_vec(),
            qual: Some(b"I*+I".to_vec()),
        };
        assert_eq!(mask(q).unwrap(), b"TNAG");
    }
}
