//! Reference-free consensus of nearly coextensive long inserts. A fixed
//! template per cluster prevents merging two isoforms by a chain of partial
//! overlaps. Sequence for a singleton stays private until another read agrees.
use std::cmp::Reverse;
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use anyhow::{ensure, Result};
use mintx_io::{paths::validate_paths, Reader};
use mintx_kmer::reverse_complement_sequence;

use super::align::{consensus, Aligner, Change};
use super::{seeds, LongReads, Platform};
use crate::output::{atomic, fasta_record};
use crate::MemoryLimit;

const MAX_VOTERS: usize = 31;
const MAX_POSTINGS: usize = 24;

struct Cluster {
    template: Vec<u8>,
    count: usize,
    changes: Vec<Change>,
}

#[derive(Clone, Copy)]
struct Seed {
    key: u64,
    offset: usize,
    forward: bool,
}

fn sketch(seq: &[u8], k: usize) -> Vec<Seed> {
    let mut result = Vec::new();
    seeds(seq, k, |key, offset, forward| {
        // Deterministic strand-invariant thinning. Keep more seeds for
        // noisy molecules where fewer exact anchors are expected to survive.
        let shift = if k >= 19 { 61 } else { 63 };
        if key.wrapping_mul(0x9e3779b97f4a7c15) >> shift == 0 {
            result.push(Seed {
                key,
                offset,
                forward,
            });
        }
    });
    result.sort_unstable_by_key(|s| s.key);
    // Exclude keys occurring at multiple positions in this read.
    let mut write = 0;
    for i in 0..result.len() {
        if (i == 0 || result[i - 1].key != result[i].key)
            && (i + 1 == result.len() || result[i + 1].key != result[i].key)
        {
            result[write] = result[i];
            write += 1;
        }
    }
    result.truncate(write);
    result
}

#[derive(Clone, Copy)]
struct Posting {
    cluster: u32,
    /// Low bit is the orientation of the seed in the template.
    position: u32,
}

#[derive(Default)]
struct Groups {
    index: HashMap<u64, Vec<Posting>>,
    clusters: Vec<Cluster>,
    aligner: Aligner,
}

impl Groups {
    fn push(
        &mut self,
        seq: Vec<u8>,
        sketch: Vec<Seed>,
        k: usize,
        platform: Platform,
    ) -> Result<()> {
        if sketch.len() < 2 {
            return Ok(());
        }
        let mut candidates = HashMap::<(usize, bool), Vec<(usize, usize)>>::new();
        for seed in &sketch {
            let Some(list) = self.index.get(&seed.key) else {
                continue;
            };
            if list.len() > MAX_POSTINGS {
                continue;
            }
            for hit in list {
                let id = hit.cluster as usize;
                let reverse = seed.forward != (hit.position & 1 != 0);
                if reverse && platform == Platform::OntDrna {
                    continue;
                }
                let a = (hit.position >> 1) as usize;
                let b = if reverse {
                    seq.len() - k - seed.offset
                } else {
                    seed.offset
                };
                let length = self.clusters[id].template.len();
                let tolerance = (length / 20).clamp(10, 80);
                if a.abs_diff(b) <= tolerance && length.abs_diff(seq.len()) <= tolerance {
                    candidates.entry((id, reverse)).or_default().push((a, b));
                }
            }
        }
        let mut ranked: Vec<_> = candidates
            .into_iter()
            .filter(|(_, anchors)| anchors.len() >= 2)
            .collect();
        ranked.sort_unstable_by_key(|(key, anchors)| (Reverse(anchors.len()), *key));
        let mut best = None;
        let mut rc = None;
        for ((id, reverse), mut anchors) in ranked.into_iter().take(4) {
            anchors.sort_unstable();
            let oriented = if reverse {
                rc.get_or_insert_with(|| reverse_complement_sequence(&seq))
                    .as_slice()
            } else {
                &seq
            };
            let template = &self.clusters[id].template;
            if let Some((score, edits)) = self
                .aligner
                .align(template, oriented, &anchors, k, platform)
            {
                if best.as_ref().is_none_or(|(min, _, _)| score < *min) {
                    best = Some((score, id, edits));
                }
                if score == 0 {
                    break;
                }
            }
        }
        if let Some((_, id, edits)) = best {
            let c = &mut self.clusters[id];
            if c.count < MAX_VOTERS {
                c.changes.extend(edits);
            }
            c.count += 1;
        } else {
            let cluster = u32::try_from(self.clusters.len())?;
            ensure!(
                seq.len() <= u32::MAX as usize / 2,
                "long read exceeds positional range"
            );
            for s in sketch {
                let postings = self.index.entry(s.key).or_default();
                if postings.len() <= MAX_POSTINGS {
                    postings.push(Posting {
                        cluster,
                        position: 2 * s.offset as u32 + u32::from(s.forward),
                    });
                }
            }
            self.clusters.push(Cluster {
                template: seq,
                count: 1,
                changes: Vec::new(),
            });
        }
        Ok(())
    }
}

#[derive(Default)]
pub struct ConsensusStats {
    pub input_records: usize,
    pub input_bases: usize,
    pub output_records: usize,
    pub output_bases: usize,
    pub supported_reads: usize,
}

/// Construct multi-read consensus transcripts without a short-read graph.
/// Input must already be split and adapter trimmed. Cluster sizes are
/// counts of compatible records, without library-size normalization.
pub fn assemble(
    input: &LongReads,
    output: &Path,
    report: Option<&Path>,
    min_len: usize,
    threads: usize,
    memory: MemoryLimit,
) -> Result<ConsensusStats> {
    ensure!(
        input.resolved.is_none(),
        "--long-resolved requires short reads"
    );
    ensure!(!input.map_only, "--long-map-only requires short reads");
    ensure!(
        min_len > 0 && threads > 0,
        "minimum length and thread count must be positive"
    );
    validate_paths(
        &[("long", Some(&input.path))],
        &[
            ("output", Some(output)),
            ("report", report),
            ("long-evidence", input.evidence.as_deref()),
        ],
        None,
    )?;
    memory.check("long-read startup")?;
    let threads = threads.min(std::thread::available_parallelism().map_or(1, usize::from));
    let k = match input.platform {
        Platform::PacBio => 21,
        Platform::Auto => 17,
        Platform::OntCdna => 13,
        Platform::OntDrna => 11,
    };
    let mut stats = ConsensusStats::default();
    let mut reader = Reader::from_path(&input.path)?;
    let mut groups = Groups::default();
    (stats.input_records, stats.input_bases) = super::batches(&mut reader, memory, |batch| {
        let workers = threads.min(batch.len());
        let width = batch.len().div_ceil(workers);
        let sketches = crate::parallel::ordered(workers, |i| {
            batch
                .iter()
                .skip(i * width)
                .take(width)
                .map(|seq| sketch(seq, k))
                .collect::<Vec<_>>()
        })?;
        for (i, (seq, seeds)) in batch
            .into_iter()
            .zip(sketches.into_iter().flatten())
            .enumerate()
        {
            if i % 128 == 0 {
                memory.check("long-read clustering")?;
            }
            groups.push(seq, seeds, k, input.platform)?;
        }
        memory.check("long-read clustering")
    })?;
    drop(groups.index);
    let mut catalog = Vec::new();
    for c in groups.clusters.into_iter().filter(|c| c.count >= 2) {
        let seq = consensus(&c.template, c.changes, c.count.min(MAX_VOTERS));
        if seq.len() >= min_len {
            stats.output_bases += seq.len();
            stats.supported_reads += c.count;
            catalog.push((seq, c.count));
        }
    }
    stats.output_records = catalog.len();
    memory.check("long-read consensus")?;
    if let Some(file) = &input.evidence {
        atomic(file, |out| {
            writeln!(out, "transcript\tcluster_reads\tconsensus_reads")?;
            for (i, (_, count)) in catalog.iter().enumerate() {
                writeln!(out, "tx{}\t{count}\t{}", i + 1, (*count).min(MAX_VOTERS))?;
            }
            Ok(())
        })?;
    }
    if let Some(path) = report {
        atomic(path, |out| {
            writeln!(out, "engine\tlong-consensus")?;
            writeln!(out, "threads\t{threads}")?;
            writeln!(out, "long_platform\t{}", input.platform.name())?;
            writeln!(out, "long_seed_k\t{k}")?;
            writeln!(out, "long_records\t{}", stats.input_records)?;
            writeln!(out, "long_bases\t{}", stats.input_bases)?;
            writeln!(out, "long_supported_reads\t{}", stats.supported_reads)?;
            writeln!(out, "output_records\t{}", stats.output_records)?;
            writeln!(out, "output_bases\t{}", stats.output_bases)?;
            if let Some(limit) = memory.bytes() {
                writeln!(out, "max_memory_bytes\t{limit}")?;
                writeln!(
                    out,
                    "assembly_peak_rss_bytes\t{}",
                    crate::memory::peak_rss()?
                )?;
            }
            Ok(())
        })?;
    }
    atomic(output, |out| {
        for (i, (seq, _)) in catalog.iter().enumerate() {
            fasta_record(out, format_args!("tx{}", i + 1), seq)?;
        }
        Ok(())
    })?;
    Ok(stats)
}
