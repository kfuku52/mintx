//! Count nearly coextensive long inserts on a fixed catalog. Do not turn
//! coverage of an internal exon into expression of a shorter transcript.
mod groups;
pub use groups::Representatives;
use std::cmp::Reverse;
use std::collections::{HashMap, HashSet};
use std::io::Write;
use std::path::Path;

use anyhow::{ensure, Result};
use mintx_io::{paths::validate_paths, reads::Reads, Reader, Record};
use mintx_kmer::reverse_complement_sequence;

use super::align::Aligner;
use super::denovo::{seed_length, sketch, MAX_POSTINGS};
use super::{batches, Platform};
use crate::output::{atomic, fasta_record};
use crate::representatives::{orf_aa, GeneticCode, OrfStarts};
use crate::MemoryLimit;

pub(crate) const LONG_HEADER: &str =
    "Name\tLength\tCPM\tNumReads\tUniqueReads\tAmbiguousReads\tOverhangReads";

pub struct Options<'a> {
    pub platform: Platform,
    pub threads: usize,
    pub memory: MemoryLimit,
    pub supported: Option<&'a Path>,
    pub retained: Option<&'a Path>,
    pub coding_rescue: Option<&'a Path>,
    pub code: GeneticCode,
    pub starts: OrfStarts,
    pub representatives: Option<Representatives<'a>>,
}

#[derive(Default)]
pub struct Stats {
    pub reads: usize,
    pub assigned: usize,
    pub ambiguous: usize,
    pub supported: usize,
    pub representatives: Option<usize>,
}

#[derive(Clone, Copy, Default)]
struct Count {
    reads: f64,
    unique: usize,
    ambiguous: usize,
    overhang: usize,
    orf: usize,
}

#[derive(Default)]
struct Matches {
    best: Vec<usize>,
    overhang: Vec<usize>,
}

struct Index<'a> {
    targets: &'a [Record],
    platform: Platform,
    k: usize,
    postings: HashMap<u64, Vec<(u32, u32)>>,
}

impl<'a> Index<'a> {
    fn new(targets: &'a [Record], platform: Platform, memory: MemoryLimit) -> Result<Self> {
        let k = seed_length(platform);
        let mut postings = HashMap::<_, Vec<_>>::new();
        for (i, record) in targets.iter().enumerate() {
            if i % 256 == 0 {
                memory.check("long quantification index")?;
            }
            let id = u32::try_from(i)?;
            ensure!(
                record.seq.len() <= u32::MAX as usize / 2,
                "transcript too long"
            );
            for s in sketch(&record.seq, k) {
                let list = postings.entry(s.key()).or_default();
                if list.len() <= MAX_POSTINGS {
                    list.push((id, 2 * s.offset as u32 + u32::from(s.forward())));
                }
            }
        }
        postings.retain(|_, v| v.len() <= MAX_POSTINGS);
        memory.check("long quantification index")?;
        Ok(Self {
            targets,
            platform,
            k,
            postings,
        })
    }

    fn assign(&self, seq: &[u8], aligner: &mut Aligner) -> Matches {
        let mut result = Matches::default();
        let mut fragments = HashMap::<(usize, bool), Vec<(usize, usize)>>::new();
        let mut candidates = HashMap::<(usize, bool), Vec<(usize, usize)>>::new();
        let k = self.k;
        for s in sketch(seq, k) {
            let Some(hits) = self.postings.get(&s.key()) else {
                continue;
            };
            for &(id, position) in hits {
                let id = id as usize;
                let len = self.targets[id].seq.len();
                let limit = seq.len().max(len) / 10;
                if len > seq.len() + limit {
                    continue;
                }
                let reverse = (position & 1 != 0) != s.forward();
                let a = (position >> 1) as usize;
                let b = if reverse {
                    seq.len() - k - s.offset
                } else {
                    s.offset
                };
                if seq.len() >= len + len.div_ceil(4) {
                    fragments.entry((id, reverse)).or_default().push((a, b));
                } else if seq.len().abs_diff(len) <= limit
                    && a.abs_diff(b) <= limit
                    && (len - a).abs_diff(seq.len() - b) <= limit
                {
                    candidates.entry((id, reverse)).or_default().push((a, b));
                }
            }
        }
        let mut rc = None;
        for ((id, reverse), mut anchors) in fragments {
            if anchors.len() < 3 || result.overhang.contains(&id) {
                continue;
            }
            let target = &self.targets[id].seq;
            anchors.sort_unstable();
            let (a, b) = anchors[0];
            let (x, y) = anchors[anchors.len() - 1];
            if x < a + target.len() / 2 || y < b + target.len() / 2 {
                continue;
            }
            let query = if reverse {
                rc.get_or_insert_with(|| reverse_complement_sequence(seq))
                    .as_slice()
            } else {
                seq
            };
            let limit = target.len() / 10;
            if aligner
                .overlap(
                    target,
                    query,
                    &anchors,
                    k,
                    self.platform,
                    (limit, seq.len() - target.len() + limit),
                )
                .is_some()
            {
                result.overhang.push(id);
            }
        }
        let mut ranked: Vec<_> = candidates
            .into_iter()
            .filter(|(_, h)| h.len() >= 2)
            .collect();
        ranked.sort_unstable_by_key(|(key, h)| (Reverse(h.len()), *key));
        // Never break an unresolved tied shortlist by FASTA order.
        if ranked.len() > MAX_POSTINGS
            && ranked[MAX_POSTINGS].1.len() == ranked[MAX_POSTINGS - 1].1.len()
        {
            return result;
        }
        let mut best = usize::MAX;
        let ids = &mut result.best;
        for ((id, reverse), mut anchors) in ranked.into_iter().take(MAX_POSTINGS) {
            let query = if reverse {
                rc.get_or_insert_with(|| reverse_complement_sequence(seq))
                    .as_slice()
            } else {
                seq
            };
            let target = &self.targets[id].seq;
            anchors.sort_unstable();
            let Some(hit) = aligner.overlap(
                target,
                query,
                &anchors,
                k,
                self.platform,
                (target.len() / 10, seq.len() / 10),
            ) else {
                continue;
            };
            let score = hit.score;
            if score < best {
                ids.clear();
                best = score;
            }
            if score == best && !ids.contains(&id) {
                ids.push(id);
            }
        }
        result
    }
}

/// A read contributes one count split over its best-scoring targets.
/// CPM uses assigned reads as denominator. No effective-length correction.
pub fn quantify(
    transcripts: &Path,
    reads: &Path,
    output: &Path,
    opt: Options<'_>,
) -> Result<Stats> {
    ensure!(opt.threads > 0, "thread count must be positive");
    let reps = opt.representatives.as_ref();
    validate_paths(
        &[("transcripts", Some(transcripts)), ("long", Some(reads))],
        &[
            ("output", Some(output)),
            ("supported", opt.supported),
            ("retained", opt.retained),
            ("coding-rescue", opt.coding_rescue),
            ("representatives", reps.map(|r| r.fasta)),
            ("representative-map", reps.and_then(|r| r.map)),
            ("representative-quant", reps.and_then(|r| r.quant)),
        ],
        None,
    )?;
    let mut targets = Vec::new();
    let mut names = HashSet::new();
    let mut reader = Reader::from_path(transcripts)?;
    while let Some(r) = reader.next_record()? {
        ensure!(
            !r.id.is_empty() && !r.seq.is_empty() && r.qual.is_none(),
            "expected nonempty transcript FASTA records"
        );
        ensure!(
            names.insert(r.id.clone()),
            "duplicate transcript ID {}",
            r.id
        );
        targets.push(r);
        if targets.len() % 512 == 0 {
            opt.memory.check("long quantification catalog")?;
        }
    }
    ensure!(!targets.is_empty(), "empty transcript FASTA");
    drop(names);
    let threads = opt
        .threads
        .min(std::thread::available_parallelism().map_or(1, usize::from));
    let index = Index::new(&targets, opt.platform, opt.memory)?;
    let mut counts = vec![Count::default(); targets.len()];
    let mut stats = Stats::default();
    let mut input = Reads::long(reads)?;
    (stats.reads, _) = batches(&mut input, opt.memory, |batch| {
        let workers = threads.min(batch.len());
        let width = batch.len().div_ceil(workers);
        let assignments = crate::parallel::ordered(workers, |i| {
            let mut aligner = Aligner::default();
            batch
                .iter()
                .skip(i * width)
                .take(width)
                .map(|seq| index.assign(seq, &mut aligner))
                .collect::<Vec<_>>()
        })?;
        for m in assignments.into_iter().flatten() {
            for id in m.overhang {
                counts[id].overhang += 1;
            }
            let ids = m.best;
            if ids.is_empty() {
                continue;
            }
            stats.assigned += 1;
            stats.ambiguous += usize::from(ids.len() > 1);
            let weight = 1.0 / ids.len() as f64;
            for &id in &ids {
                let c = &mut counts[id];
                c.reads += weight;
                if ids.len() == 1 {
                    c.unique += 1;
                } else {
                    c.ambiguous += 1;
                }
            }
        }
        opt.memory.check("long quantification")
    })?;
    drop(index);
    if opt.coding_rescue.is_some() || reps.is_some() {
        for (target, count) in targets.iter().zip(&mut counts) {
            count.orf = orf_aa(&target.seq, opt.code, opt.starts);
        }
        opt.memory.check("long coding potential")?;
    }
    if let Some(spec) = reps {
        stats.representatives = Some(groups::write(
            spec,
            &targets,
            &counts,
            stats.assigned,
            opt.memory,
        )?);
    }
    stats.supported = counts.iter().filter(|c| c.reads > 0.0).count();
    enum Filter {
        Best,
        Retained,
        Coding,
    }
    for (path, filter) in [
        (opt.supported, Filter::Best),
        (opt.retained, Filter::Retained),
        (opt.coding_rescue, Filter::Coding),
    ] {
        let Some(path) = path else { continue };
        atomic(path, |out| {
            for (r, c) in targets.iter().zip(&counts) {
                let rescue = match filter {
                    Filter::Best => false,
                    Filter::Retained => c.overhang < 2,
                    Filter::Coding => c.overhang < 2 && c.orf >= 100,
                };
                if c.reads > 0.0 || rescue {
                    fasta_record(out, format_args!("{}", r.id), &r.seq)?;
                }
            }
            Ok(())
        })?;
    }
    atomic(output, |out| {
        writeln!(out, "{LONG_HEADER}")?;
        for (r, c) in targets.iter().zip(&counts) {
            writeln!(
                out,
                "{}\t{}\t{:.6}\t{:.6}\t{}\t{}\t{}",
                r.id,
                r.seq.len(),
                c.reads * 1e6 / stats.assigned.max(1) as f64,
                c.reads,
                c.unique,
                c.ambiguous,
                c.overhang
            )?;
        }
        Ok(())
    })?;
    Ok(stats)
}
