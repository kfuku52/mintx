//! Experimental, unstranded quantification against a fixed transcript catalog.
//! Exact seeds propose ungapped placements. Count a pair once, splitting tied
//! best transcripts with EM rather than counting all alignments as fragments.
mod groups;

pub(crate) use groups::Membership;
use std::collections::{hash_map::Entry, BTreeMap, HashMap, HashSet};
use std::io::Write;
use std::path::Path;

use anyhow::{ensure, Result};
use mintx_io::{paths::validate_paths, Reader};
use mintx_kmer::{
    complement_base, for_each_closed_syncmer, visit_closed_syncmers_until, ClosedSyncmerConfig,
};

use crate::abundance::Classes;
use crate::{input::Input, output::atomic};
use crate::{Library, MemoryLimit};

pub(crate) const QUANT_HEADER: &str =
    "Name\tLength\tEffectiveLength\tTPM\tNumReads\tUniqueFragments\tAmbiguousFragments";

const SEEDS: ClosedSyncmerConfig = ClosedSyncmerConfig { k: 25, s: 11 };
const MAX_OCCURRENCES: usize = 64;
const MAX_INSERT: usize = 2000;

#[derive(Clone, Copy)]
struct Site {
    target: u32,
    position: u32,
    forward: bool,
}

// Most keys occur once. A single probe also identifies repeats and seeds
// above the occurrence limit, without another lookup for unique seeds.
enum Sites {
    One(Site),
    Repeated(usize),
    Ignored,
}

#[derive(Default)]
struct Bucket {
    keys: HashMap<u64, Sites>,
    repeats: Vec<Vec<Site>>,
}

impl Bucket {
    fn add(&mut self, key: u64, site: Site) {
        match self.keys.entry(key) {
            Entry::Vacant(entry) => {
                entry.insert(Sites::One(site));
            }
            Entry::Occupied(mut entry) => match *entry.get() {
                Sites::One(first) => {
                    entry.insert(Sites::Repeated(self.repeats.len()));
                    self.repeats.push(vec![first, site]);
                }
                Sites::Repeated(i) => {
                    let sites = &mut self.repeats[i];
                    if sites.len() == MAX_OCCURRENCES {
                        *sites = Vec::new();
                        entry.insert(Sites::Ignored);
                    } else {
                        sites.push(site);
                    }
                }
                Sites::Ignored => {}
            },
        }
    }

    fn get(&self, key: u64) -> Option<&[Site]> {
        match self.keys.get(&key)? {
            Sites::One(site) => Some(std::slice::from_ref(site)),
            Sites::Repeated(i) => Some(&self.repeats[*i]),
            Sites::Ignored => None,
        }
    }
}

// Each table can grow independently. Only a fraction of the catalog is
// duplicated during resizing. Full keys are checked within each table.
const BUCKETS: usize = 256;

fn bucket(key: u64) -> usize {
    key as usize % BUCKETS
}

struct Index<'a> {
    targets: &'a [Vec<u8>],
    catalog: Box<[Bucket]>,
}

#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
struct Placement {
    target: usize,
    reverse: bool,
    start: usize,
    errors: usize,
}

impl<'a> Index<'a> {
    fn new(targets: &'a [Vec<u8>], memory: MemoryLimit) -> Result<Self> {
        ensure!(targets.len() <= u32::MAX as usize, "too many transcripts");
        let mut index = Self {
            targets,
            catalog: (0..BUCKETS).map(|_| Bucket::default()).collect(),
        };
        for (target, seq) in targets.iter().enumerate() {
            if target % 128 == 0 {
                memory.check("quantification index")?;
            }
            ensure!(
                seq.len() <= u32::MAX as usize,
                "transcript exceeds 32-bit positions"
            );
            for_each_closed_syncmer(seq, SEEDS, |seed, forward| {
                let key = seed.key.bits() as u64;
                let site = Site {
                    target: target as u32,
                    position: seed.position as u32,
                    forward,
                };
                index.catalog[bucket(key)].add(key, site);
            });
        }
        Ok(index)
    }

    fn place(&self, read: &[u8], hits: &mut Vec<Placement>) {
        hits.clear();
        // Use a rare anchor from each half. A variant near one end should
        // not prevent the other end from proposing the correct placement.
        type Anchor<'a> = (usize, bool, &'a [Site]);
        let mut anchors: [Option<Anchor>; 2] = [None; 2];
        visit_closed_syncmers_until(read, SEEDS, |seed, forward| {
            let side = usize::from(seed.position * 2 + SEEDS.k >= read.len());
            // Ties keep the first anchor. A unique hit cannot be improved.
            let best = anchors[side].map_or(usize::MAX, |(_, _, sites)| sites.len());
            if best == 1 {
                return false;
            }
            let key = seed.key.bits() as u64;
            if let Some(sites) = self.catalog[bucket(key)].get(key) {
                if sites.len() < best {
                    anchors[side] = Some((seed.position, forward, sites));
                    // Once in the second half, no further seed can change
                    // the first half's choice either.
                    return side == 1 && sites.len() == 1;
                }
            }
            false
        });
        for (pos, forward, sites) in anchors.into_iter().flatten() {
            for site in sites {
                let reverse = site.forward != forward;
                let offset = if reverse {
                    read.len() - SEEDS.k - pos
                } else {
                    pos
                };
                let Some(start) = (site.position as usize).checked_sub(offset) else {
                    continue;
                };
                let target = site.target as usize;
                hits.push(Placement {
                    target,
                    reverse,
                    start,
                    errors: 0,
                });
            }
        }
        // Both halves often nominate the same alignment. Verify it once.
        hits.sort_unstable();
        hits.dedup();
        hits.retain_mut(|hit| {
            let Some(seq) = self.targets[hit.target].get(hit.start..hit.start + read.len()) else {
                return false;
            };
            hit.errors = if hit.reverse {
                seq.iter()
                    .zip(read.iter().rev())
                    .map(|(&base, &call)| {
                        let call = complement_base(call);
                        usize::from(base != call || call == b'N')
                    })
                    .sum()
            } else {
                seq.iter()
                    .zip(read)
                    .map(|(&base, &call)| usize::from(base != call || call == b'N'))
                    .sum()
            };
            hit.errors <= read.len() / 20
        });
    }
}

#[derive(Default)]
struct Matches {
    left: Vec<Placement>,
    right: Vec<Placement>,
    targets: Vec<usize>,
    placements: Vec<(usize, usize)>,
}

impl Matches {
    /// Return a length observation only when all best placements agree.
    fn assign(&mut self, index: &Index<'_>, left: &[u8], right: Option<&[u8]>) -> Option<usize> {
        index.place(left, &mut self.left);
        self.targets.clear();
        self.placements.clear();
        if self.left.is_empty() {
            return None;
        }
        if let Some(mate) = right {
            index.place(mate, &mut self.right);
        }
        let mut best = usize::MAX;
        let mut length = None;
        let mut vote = |target, errors, span| {
            if errors < best {
                best = errors;
                self.targets.clear();
                self.placements.clear();
                length = Some(span);
            }
            if errors == best {
                self.placements.push((target, span));
                if self.targets.last() != Some(&target) {
                    self.targets.push(target);
                }
                if length != Some(span) {
                    length = None;
                }
            }
        };
        for a in &self.left {
            if let Some(mate) = right {
                let first = self.right.partition_point(|b| b.target < a.target);
                for b in self.right[first..]
                    .iter()
                    .take_while(|b| a.target == b.target)
                {
                    if a.reverse != b.reverse {
                        continue;
                    }
                    let (start, end) = if a.reverse {
                        (b.start, a.start + left.len())
                    } else {
                        (a.start, b.start + mate.len())
                    };
                    let span = end.saturating_sub(start);
                    if (left.len().max(mate.len())..=MAX_INSERT).contains(&span) {
                        vote(a.target, a.errors + b.errors, span);
                    }
                }
            } else {
                vote(a.target, a.errors, left.len());
            }
        }
        length
    }
}

/// Learn insert probabilities only from pairs with an unambiguous span.
/// Use the most likely placement for a repeated hit to the same transcript.
fn span_weights(placements: &[(usize, usize)], hist: &[u64]) -> Vec<(usize, f64)> {
    let mut weights: Vec<(usize, f64)> = Vec::new();
    for &(target, span) in placements {
        let bin = &hist[span.saturating_sub(5)..(span + 6).min(hist.len())];
        let w = 1.0 + bin.iter().sum::<u64>() as f64;
        if let Some((prev, weight)) = weights.last_mut() {
            if *prev == target {
                *weight = weight.max(w);
                continue;
            }
        }
        weights.push((target, w));
    }
    weights
}

/// Mean number of legal start positions over the observed fragment lengths
/// that fit a transcript. Never give a zero denominator to an unsupported row.
fn effective_lengths(targets: &[Vec<u8>], histogram: &[u64]) -> Vec<f64> {
    let mut total = 0.0;
    let mut bases = 0.0;
    let prefix: Vec<_> = histogram
        .iter()
        .enumerate()
        .map(|(span, &n)| {
            total += n as f64;
            bases += span as f64 * n as f64;
            if total > 0.0 {
                bases / total
            } else {
                0.0
            }
        })
        .collect();
    targets
        .iter()
        .map(|seq| {
            let avg = prefix[seq.len().min(prefix.len() - 1)];
            if avg > 0.0 {
                (seq.len() as f64 + 1.0 - avg).max(1.0)
            } else {
                seq.len() as f64
            }
        })
        .collect()
}

/// Per-library accounting. Unassigned fragments are included in `fragments`.
pub struct QuantStats {
    pub fragments: u64,
    pub assigned: u64,
    pub iterations: usize,
    pub converged: bool,
}

/// Quantify one library against a fixed FASTA, accepting either transcript orientation.
pub fn quantify(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    threads: usize,
) -> Result<QuantStats> {
    quantify_with_map(fasta, left, right, out, threads, None)
}

/// Quantify a library and optionally also aggregate by a saved assembly map.
/// The pair contains the membership TSV input and group abundance TSV output.
pub fn quantify_with_map(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    threads: usize,
    groups: Option<(&Path, &Path)>,
) -> Result<QuantStats> {
    quantify_with_options(
        fasta,
        left,
        right,
        out,
        Options {
            threads,
            trim_quality: false,
        },
        groups,
    )
}

/// Read preparation for standalone quantification.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub threads: usize,
    pub trim_quality: bool,
}

/// Quantify with the same optional quality policy used to build the catalog.
pub fn quantify_with_options(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    options: Options,
    groups: Option<(&Path, &Path)>,
) -> Result<QuantStats> {
    quantify_with_limit(
        fasta,
        left,
        right,
        out,
        options,
        groups,
        MemoryLimit::default(),
    )
}

/// Quantify with a process RSS budget.
pub fn quantify_with_limit(
    fasta: &Path,
    left: &Path,
    right: Option<&Path>,
    out: &Path,
    options: Options,
    groups: Option<(&Path, &Path)>,
    memory: MemoryLimit,
) -> Result<QuantStats> {
    quantify_library(
        fasta,
        Library::new(left, right),
        out,
        options,
        groups,
        memory,
    )
}

/// Quantify a library, including a single interleaved FASTX stream.
pub fn quantify_library(
    fasta: &Path,
    library: Library<'_>,
    out: &Path,
    options: Options,
    groups: Option<(&Path, &Path)>,
    memory: MemoryLimit,
) -> Result<QuantStats> {
    run(
        fasta,
        library,
        Some(out),
        options,
        groups.map(|(path, out)| (Membership::File(path), out)),
        memory,
    )
}

pub(crate) fn run(
    fasta: &Path,
    library: Library<'_>,
    out: Option<&Path>,
    options: Options,
    groups: Option<(Membership<'_>, &Path)>,
    memory: MemoryLimit,
) -> Result<QuantStats> {
    let Options {
        threads,
        trim_quality,
    } = options;
    let map = match &groups {
        Some((Membership::File(path), _)) => Some(*path),
        _ => None,
    };
    ensure!(threads > 0, "thread count must be positive");
    let threads = threads.min(std::thread::available_parallelism().map_or(1, usize::from));
    validate_paths(
        &[
            ("transcripts", Some(fasta)),
            ("left", Some(library.left)),
            ("right", library.right),
            ("representative-map", map),
        ],
        &[
            ("quant-out", out),
            ("representative-quant", groups.as_ref().map(|g| g.1)),
        ],
        None,
    )?;
    memory.check("quantification startup")?;
    let mut reader = Reader::from_path(fasta)?;
    let mut ids = Vec::new();
    let mut targets = Vec::new();
    while let Some(rec) = reader.next_record()? {
        ensure!(
            !rec.id.is_empty() && !rec.seq.is_empty() && rec.qual.is_none(),
            "expected nonempty transcript FASTA records"
        );
        if ids.len() % 256 == 0 {
            memory.check("reading transcripts")?;
        }
        ids.push(rec.id);
        targets.push(rec.seq);
    }
    ensure!(
        ids.iter().collect::<HashSet<_>>().len() == ids.len(),
        "duplicate transcript ID"
    );
    let aggregation = match groups {
        Some((members, path)) => Some((members.resolve(&ids, &targets)?, path)),
        None => None,
    };
    let index = Index::new(&targets, memory)?;
    memory.check("quantification index")?;
    let input = Input::open(library, trim_quality)?;
    let mut classes = Classes::new(ids.len());
    let mut hist = vec![0; MAX_INSERT + 1];
    let mut deferred = BTreeMap::new();
    let mut assigned = 0;
    // Most fragments have just one target. Batch only a compact assignment,
    // never the reads, placements or transcript sequences.
    enum Assignment {
        None,
        One(usize, Option<usize>),
        Shared(Vec<usize>, usize),
        Variable(Vec<(usize, usize)>),
    }
    let fragments = input.map_fragments(
        threads,
        memory,
        |matches: &mut Matches, left, right| {
            let span = matches.assign(&index, left, right);
            match matches.targets.as_slice() {
                [] => Assignment::None,
                &[id] => Assignment::One(id, span),
                ids => match span {
                    Some(n) => Assignment::Shared(ids.to_vec(), n),
                    None => Assignment::Variable(matches.placements.clone()),
                },
            }
        },
        |item| {
            let span = match item {
                Assignment::None => return,
                Assignment::One(id, span) => {
                    classes.add(&[id], 1);
                    span
                }
                Assignment::Shared(ids, span) => {
                    classes.add(&ids, 1);
                    Some(span)
                }
                Assignment::Variable(placements) => {
                    *deferred.entry(placements).or_insert(0u64) += 1;
                    None
                }
            };
            assigned += 1;
            if let Some(span) = span {
                if span >= hist.len() {
                    hist.resize(span + 1, 0);
                }
                hist[span] += 1;
            }
        },
    )?;
    drop(index);
    memory.check("read placement")?;
    for (placements, count) in deferred {
        classes.add_weighted(span_weights(&placements, &hist), count);
    }
    let effective = effective_lengths(&targets, &hist);
    let est = classes.fit(&effective);
    memory.check("abundance estimation")?;
    let total: f64 = est.counts.iter().zip(&effective).map(|(n, l)| n / l).sum();
    let tpm = |i: usize| {
        let rate = est.counts[i] / effective[i];
        if total > 0.0 {
            1e6 * rate / total
        } else {
            0.0
        }
    };
    if let Some(out) = out {
        atomic(out, |w| {
            writeln!(w, "{QUANT_HEADER}")?;
            for (i, name) in ids.iter().enumerate() {
                writeln!(
                    w,
                    "{}\t{}\t{:.6}\t{:.6}\t{:.6}\t{}\t{}",
                    name,
                    targets[i].len(),
                    effective[i],
                    tpm(i),
                    est.counts[i],
                    est.unique[i],
                    est.ambiguous[i]
                )?;
            }
            Ok(())
        })?;
    }
    if let Some((members, path)) = aggregation {
        groups::write(path, &members, &ids, &targets, &est.counts, tpm)?;
    }
    Ok(QuantStats {
        fragments,
        assigned,
        iterations: est.iterations,
        converged: est.converged,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn catalog_keeps_all_sites_through_the_limit_then_ignores_the_key() {
        let mut table = Bucket::default();
        for i in 0..MAX_OCCURRENCES + 2 {
            table.add(
                0,
                Site {
                    target: i as u32,
                    position: 99,
                    forward: i % 2 == 0,
                },
            );
            if i < MAX_OCCURRENCES {
                let sites = table.get(0).unwrap();
                assert_eq!(sites.len(), i + 1);
                assert!(sites
                    .iter()
                    .enumerate()
                    .all(|(j, s)| s.target as usize == j && s.forward == (j % 2 == 0)));
            } else {
                assert!(table.get(0).is_none());
            }
        }
        assert!(table.get(1).is_none());
    }

    #[test]
    fn overlapping_anchor_hits_are_scored_once_per_orientation_and_locus() {
        let read =
            b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGTCGGTAGTTGAGCACTATCGTCAGTTAGTC";
        let rc = mintx_kmer::reverse_complement_sequence(read);
        let mut targets = vec![[read.as_slice(), b"NNN", read.as_slice()].concat(), rc];
        // A target at the threshold is retained, one above it is rejected.
        targets[0][..4].fill(b'N');
        targets[0][read.len() + 3..read.len() + 8].fill(b'N');
        let index = Index::new(&targets, MemoryLimit::default()).unwrap();
        let mut hits = Vec::new();
        index.place(read, &mut hits);
        assert_eq!(
            hits.iter()
                .map(|h| (h.target, h.reverse, h.start, h.errors))
                .collect::<Vec<_>>(),
            [(0, false, 0, 4), (1, true, 0, 0)]
        );
        index.place(&read[..20], &mut hits);
        assert!(hits.is_empty());
    }

    #[test]
    fn repeated_placements_are_not_extra_votes() {
        let mut hist = vec![0; MAX_INSERT + 1];
        hist[230] = 100;
        let weights = span_weights(&[(0, 400), (0, 230), (1, 450)], &hist);
        assert_eq!(weights, [(0, 101.0), (1, 1.0)]);
        let mut c = Classes::new(2);
        c.add_weighted(weights, 100);
        let est = c.fit(&[500.0; 2]);
        assert!(est.converged && est.counts[0] > 99.99);
        assert_eq!(est.unique, [0, 0]);
        assert_eq!(est.ambiguous, [100, 100]);
    }

    #[test]
    fn conditional_length_ignores_fragments_longer_than_the_target() {
        let targets = [vec![0; 250], vec![0; 300]];
        let mut hist = vec![0; 301];
        hist[200] = 10;
        hist[300] = 10;
        assert_eq!(effective_lengths(&targets, &hist), [51., 51.]);
    }
}
