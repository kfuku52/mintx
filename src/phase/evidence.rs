//! Screen substitutions on the uncorrected pileup, then count physical
//! co-observations. Missing evidence never votes for a transition.
use super::anchors::Placement;
use crate::profile::{canonical_flanks, Signals, FLANK};
use anyhow::{ensure, Result};
use mintx_kmer::{bit_mask, encode_base, for_each_canonical_kmer};
use mintx_v3::MemoryLimit;
use std::collections::HashMap;

pub(super) const MAX_SPAN: usize = u32::BITS as usize;
const CONTEXT: usize = 2 * FLANK + 1;

#[derive(Clone, Copy)]
pub(super) struct Policy {
    pub starts: usize,
    error: f64,
}

impl Policy {
    pub fn from_raw(raw: &Signals) -> Self {
        // Only relax from three to two distinct starts for a well sampled,
        // replicated, low-noise spectrum. Never interpret absence as purity.
        let replicated = raw.replicated >= 12 && raw.replicated * 4 >= raw.biallelic * 3;
        let sampled = raw.unflagged_min >= 512 && raw.unflagged_min * 2 >= raw.fragments;
        let diverse = raw.pi.is_some_and(|pi| pi >= 0.0005);
        let clean = raw.error.is_some_and(|e| e <= 0.01);
        Self {
            starts: if sampled && replicated && diverse && clean {
                2
            } else {
                3
            },
            error: raw.error.unwrap_or(0.),
        }
    }

    fn enough(self, minor: usize, n: usize) -> bool {
        // Treat the worst usable error proxy as if all errors produced
        // this allele. This is a guard against noise, not a test of ASE.
        let noise = self.error * n as f64;
        n >= 2 * self.starts + 2
            && minor >= self.starts
            && 20 * minor >= n
            && minor as f64 >= noise + 3. * noise.sqrt()
    }
}

#[derive(Default)]
struct Support {
    // Independent outer coordinates on *both* sides. A different read
    // length, orientation, sequencing error or ID alone cannot add a start.
    endpoints: [[u32; 3]; 2],
}

impl Support {
    fn see(&mut self, p: Placement<'_>) {
        for (distinct, coordinate) in self.endpoints.iter_mut().zip(p.endpoints()) {
            let code = (coordinate + crate::profile::MAX_READ as i32 + 1) as u32;
            for s in distinct {
                if *s == code {
                    break;
                }
                if *s == 0 {
                    *s = code;
                    break;
                }
            }
        }
    }

    fn independent(&self, n: usize) -> bool {
        self.endpoints.iter().all(|x| x[n - 1] != 0)
    }
}

pub(super) struct Site {
    pub pos: usize,
    reference: u8,
    pub alternate: Option<u8>,
    pub key: u64,
    canonical: u8,
    pub unique_allele: bool,
    dense: bool,
    core: [Support; 2],
    // 00, 01, 10, 11 relative to the original FASTA. Each bit in seen
    // records a later marker in the same fragment, even over an insert gap.
    adjacent: [Support; 4],
    pub seen: [u32; 4],
    // Secondary veto only. These bits can never support a replacement.
    pub recurrent: [u32; 4],
    // Longest consecutive run witnessed from this site on each allele.
    pub run: [usize; 2],
    unseen: u32,
    // At the first or last marker, even a singleton further out can be
    // the only observation of a real neighbor. Track that projection
    // on the proposed allele without requiring a call at the neighbor.
    tail_agrees: u128,
    tail_differs: u128,
}

impl Site {
    fn allele(&self, base: u8) -> Option<usize> {
        if base == self.reference {
            Some(0)
        } else if Some(base) == self.alternate {
            Some(1)
        } else {
            None
        }
    }

    pub fn witnessed(&self) -> bool {
        self.unseen == 0 && self.tail_differs & !self.tail_agrees == 0
    }

    fn observe_tail(&mut self, target: &[u8], p: Placement<'_>, left: bool) {
        for bit in 0..u128::BITS {
            let d = CONTEXT + 1 + bit as usize;
            let pos = if left {
                let Some(pos) = self.pos.checked_sub(d) else {
                    break;
                };
                if pos < p.start() {
                    break;
                }
                pos
            } else {
                let pos = self.pos + d;
                if pos >= p.end() {
                    break;
                }
                pos
            };
            if let Some(base) = p.base(pos) {
                if Some(base) == encode_base(target[pos]) {
                    self.tail_agrees |= 1 << bit;
                } else {
                    self.tail_differs |= 1 << bit;
                }
            }
        }
    }

    pub fn eligible(&self, policy: Policy) -> bool {
        !self.dense
            && self.alternate.is_some()
            && self.core.iter().all(|s| s.independent(policy.starts))
    }

    // An edge must have both combinations and no third. A weaker
    // complementary observation may corroborate a block, never elect
    // one or serve as the replacement.
    pub fn link(&self, policy: Policy) -> Option<(bool, bool)> {
        for (crossed, a, b, c, d) in [(false, 0, 3, 1, 2), (true, 1, 2, 0, 3)] {
            if (self.seen[c] | self.seen[d]) & 1 != 0 || self.seen[a] & self.seen[b] & 1 == 0 {
                continue;
            }
            let u = self.supports(a, policy);
            let v = self.supports(b, policy);
            if u || v {
                return Some((crossed, u && v));
            }
        }
        None
    }

    pub fn supports(&self, combination: usize, policy: Policy) -> bool {
        self.adjacent[combination].independent(policy.starts)
    }
}

pub(super) fn sites(
    seq: &[u8],
    counts: &[[u16; 4]],
    repeated: &[bool],
    policy: Policy,
    remaining: usize,
    memory: MemoryLimit,
) -> Result<Vec<Site>> {
    let mut sites = Vec::new();
    for (pos, row) in counts.iter().enumerate() {
        let Some(reference) = encode_base(seq[pos]) else {
            continue;
        };
        let n: usize = row.iter().map(|&x| usize::from(x)).sum();
        let mut others = *row;
        others[reference as usize] = 0;
        let alt = (0..4).max_by_key(|&j| others[j]).unwrap();
        let support = usize::from(others[alt]);
        if support < 2 || support == 2 && n > 40 && policy.starts == 2 {
            continue;
        }
        // Keep weak, complex and saturated sites as barriers rather than
        // silently connecting the next two callable neighbors across them.
        let third = n - support - row[reference as usize] as usize;
        let minor = support.min(row[reference as usize] as usize);
        let callable = policy.enough(minor, n)
            && third <= 1
            && !row.contains(&u16::MAX)
            && pos >= FLANK
            && pos + FLANK < seq.len()
            && !repeated[pos - FLANK..=pos + FLANK].contains(&true);
        ensure!(
            sites.len() < remaining,
            "--phased-out exceeds {} candidate positions",
            super::MAX_SITES
        );
        if sites.len().is_multiple_of(8192) && !sites.is_empty() {
            memory.check("allocating --phased-out sites")?;
        }
        sites.push(Site {
            pos,
            reference,
            key: 0,
            canonical: 0,
            unique_allele: false,
            dense: false,
            alternate: callable.then_some(alt as u8),
            core: Default::default(),
            adjacent: Default::default(),
            seen: [0; 4],
            recurrent: [0; 4],
            run: [0; 2],
            unseen: windows(pos, seq.len() - 1 - pos),
            tail_agrees: 0,
            tail_differs: 0,
        });
    }
    if sites.is_empty() {
        return Ok(sites);
    }
    // A masked center must not hide a second occurrence on either strand.
    // Count all catalog contexts on this record, including invariant ones.
    let mut keys = HashMap::new();
    let mut i = 0;
    for_each_canonical_kmer(seq, 2 * FLANK + 1, |offset, word| {
        let flanks =
            (word.bits >> (2 * (FLANK + 1)) << (2 * FLANK)) | (word.bits & bit_mask(FLANK));
        let Some((key, flip)) = canonical_flanks(flanks) else {
            return;
        };
        keys.entry(key)
            .and_modify(|unique| *unique = false)
            .or_insert(true);
        let pos = offset + FLANK;
        while i < sites.len() && sites[i].pos < pos {
            i += 1;
        }
        if i < sites.len() && sites[i].pos == pos {
            sites[i].key = key;
            sites[i].canonical = sites[i].reference ^ if word.forward == flip { 3 } else { 0 };
        }
    });
    if seq.len() >= 16384 {
        memory.check("indexing --phased-out flanks")?;
    }
    for s in &mut sites {
        if keys.get(&s.key) != Some(&true) {
            s.alternate = None;
        }
    }
    Ok(sites)
}

// Only a tie-break between independently qualified paths. Favor keeping
// an allele represented just once among matching assembled contexts.
// The final catalog-wide check also includes uncalled and invariant loci.
pub(super) fn mark_unique(markers: &mut [Vec<Site>], memory: MemoryLimit) -> Result<()> {
    let mut counts: HashMap<u64, [u8; 4]> = HashMap::new();
    for s in markers.iter().flatten() {
        let count = &mut counts.entry(s.key).or_default()[s.canonical as usize];
        *count = count.saturating_add(1);
    }
    memory.check("grouping --phased-out sites")?;
    for s in markers.iter_mut().flatten() {
        let by_base = counts[&s.key];
        s.unique_allele =
            by_base[s.canonical as usize] == 1 && by_base.iter().filter(|&&x| x > 0).count() == 2;
    }
    Ok(())
}

// One bit per possible start of a window spanning 25 bases of
// separation (26 bases including both endpoints). At a transcript end
// only complete windows exist. Subsets observed on different fragments
// may cover the set, but no individual window may be synthesized.
fn windows(left: usize, right: usize) -> u32 {
    let last = left.min(CONTEXT);
    let first = CONTEXT.saturating_sub(right);
    ((1u32 << (last + 1)) - 1) & (u32::MAX << first)
}

fn compatible_span(
    p: Placement<'_>,
    target: &[u8],
    sites: &[Site],
    center: usize,
    left: usize,
    right: usize,
) -> (usize, usize) {
    let matches = |pos| {
        let Some(base) = p.base(pos) else {
            return false;
        };
        Some(base) == encode_base(target[pos])
            || sites
                .binary_search_by_key(&pos, |s| s.pos)
                .is_ok_and(|i| sites[i].alternate == Some(base))
    };
    let left = (1..=left).take_while(|d| matches(center - d)).count();
    let right = (1..=right).take_while(|d| matches(center + d)).count();
    (left, right)
}

pub(super) fn observe(target: &[u8], sites: &mut [Site], p: Placement<'_>) {
    let begin = sites.partition_point(|s| s.pos < p.start());
    let end = sites.partition_point(|s| s.pos < p.end());
    let n_sites = sites.len();
    let sites = &mut sites[begin..end];
    if sites.len() > MAX_SPAN {
        // Keep the original allele definitions for all other fragments.
        // Deleting an allele here would make earlier and later evidence
        // depend on when the first dense span was encountered.
        for s in sites {
            s.dense = true;
        }
        return;
    }
    let mut observed = [0u32; 2];
    let mut usable = 0u32;
    for i in 0..sites.len() {
        let s = &sites[i];
        if s.alternate.is_none() {
            continue;
        }
        let Some(allele) = p.base(s.pos).and_then(|code| s.allele(code)) else {
            continue;
        };
        // Separate site qualification (complete flanks) from linking
        // already qualified sites close to the ends of a read.
        let pos = s.pos;
        let mut full = false;
        let mut covered = 0;
        let limit = if allele == 1 && s.unseen != 0 {
            CONTEXT
        } else {
            FLANK
        };
        for (l, r) in p.flanks(pos, limit) {
            if l.min(r) < 3 {
                continue;
            }
            let (l, r) = compatible_span(p, target, sites, pos, l, r);
            if l.min(r) >= 3 {
                usable |= 1 << i;
                full |= l.min(r) >= FLANK;
                covered |= windows(l, r);
            }
        }
        if allele == 1 {
            sites[i].unseen &= !covered;
            if usable & (1 << i) != 0 && (begin + i == 0 || begin + i + 1 == n_sites) {
                sites[i].observe_tail(target, p, begin + i == 0);
            }
        }
        observed[allele] |= 1 << i;
        if full {
            sites[i].core[allele].see(p);
        }
    }
    for (i, s) in sites.iter_mut().enumerate() {
        let Some(a) = observed.iter().position(|bits| bits & (1 << i) != 0) else {
            continue;
        };
        let continuous = ((observed[0] | observed[1]) >> i).trailing_ones();
        s.run[a] = s.run[a].max(continuous as usize);
        for (b, bits) in observed.iter().enumerate() {
            let later = (bits >> i) >> 1;
            let pattern = a * 2 + b;
            s.recurrent[pattern] |= s.seen[pattern] & later;
            s.seen[pattern] |= later;
            if later & 1 != 0 && (usable >> i) & 3 == 3 {
                s.adjacent[pattern].see(p);
            }
        }
    }
}

#[test]
fn dense_span_veto_keeps_other_fragment_evidence_independent_of_order() {
    use super::{tests::sequence, Index, Mapper};
    use mintx_io::{reads::Fragment, Record};

    let seq = sequence(905, 450);
    let record = |s: &[u8]| Record {
        seq: s.to_vec(),
        ..Default::default()
    };
    let catalog = [record(&seq)];
    let memory = MemoryLimit::default();
    let index = Index::build(&catalog, memory).unwrap();
    let policy = Policy::from_raw(&Signals::default());
    let mut rows = vec![[0; 4]; seq.len()];
    for pos in (50..=370).step_by(10) {
        let base = encode_base(seq[pos]).unwrap() as usize;
        rows[pos][base] = 15;
        rows[pos][base ^ 1] = 15;
    }
    let select = |cap| sites(&seq, &rows, &index.repeated[0], policy, cap, memory);
    assert!(select(32).is_err());
    let collect = |lengths: [usize; 2]| {
        let mut markers = select(33).unwrap();
        for len in lengths {
            let f = Fragment {
                left: record(&seq[..len]),
                right: None,
            };
            let hits = Mapper::default()
                .visit(&index, &catalog, &f, |_, p| observe(&seq, &mut markers, p));
            assert_eq!(hits, 1);
        }
        assert!(markers.iter().all(|s| s.dense && !s.eligible(policy)));
        assert_ne!(markers[0].seen[0], 0);
        markers[0].seen
    };
    assert_eq!(collect([130, 450]), collect([450, 130]));
    assert_ne!(windows(25, 3) | windows(3, 25), windows(25, 25));
}
