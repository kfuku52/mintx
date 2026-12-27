//! Native transcriptome marker estimates. No assembly state is needed:
//! feed borrowed sequences in batches and reclassify any labeled subset.
#[path = "completeness_index.rs"]
mod index;
#[path = "completeness_profile.rs"]
mod profile;
#[path = "completeness_scan.rs"]
mod scan;

use crate::representatives::Choice;
use crate::{genetic_code::GeneticCode, parallel, MemoryLimit};
use anyhow::{ensure, Result};
use std::collections::{BTreeMap, HashMap};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};

/// Additional files and analysis for the final in-memory assembly. The caller
/// can defer loading a lineage until after graph inference and release it
/// before quantification. Sequences are in FASTA order (tx1, tx2, ...).
pub trait Assessment {
    fn inputs(&self) -> [(&str, Option<&Path>); 3];
    fn outputs(&self) -> [(&str, Option<&Path>); 2];
    fn evaluate(
        &self,
        sequences: &mut dyn Iterator<Item = &[u8]>,
        choices: Option<&mut [Choice]>,
    ) -> Result<()>;
}

pub(crate) fn validate_paths(
    inputs: &[(&str, Option<&Path>)],
    outputs: &[(&str, Option<&Path>)],
    assessment: Option<&dyn Assessment>,
) -> Result<()> {
    let Some(assessment) = assessment else {
        return mintx_io::paths::validate_paths(inputs, outputs, None);
    };
    let mut inputs = inputs.to_vec();
    let mut outputs = outputs.to_vec();
    inputs.extend(assessment.inputs());
    outputs.extend(assessment.outputs());
    mintx_io::paths::validate_paths(&inputs, &outputs, None)
}

pub use index::{CACHE_BUFFER_BYTES, FORMAT};
pub use profile::{valid_date, valid_name, Builder};

const ALPHABET: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";
fn amino(c: u8) -> u8 {
    const MAP: [u8; 256] = {
        let mut map = [20; 256];
        let mut i = 0;
        while i < 20 {
            map[ALPHABET[i] as usize] = i as u8;
            i += 1;
        }
        map
    };
    MAP[c as usize]
}

struct Marker {
    id: String,
    matrix: Vec<[i8; 20]>,
    minimum: usize,
    /// Sum over the entire profile, including rows outside an alignment's band.
    maximum: i32,
    /// Minimum score for a final incomplete hit, in eighths of a log2 unit.
    fragment_floor: i32,
}

impl Marker {
    fn new(id: String, matrix: Vec<[i8; 20]>, minimum: usize, fragment_floor: i32) -> Self {
        let maximum = matrix
            .iter()
            .map(|row| i32::from(*row.iter().max().unwrap()))
            .sum();
        Self {
            id,
            matrix,
            minimum,
            maximum,
            fragment_floor,
        }
    }
}

/// Immutable, shareable profile matrices and seed lookup table.
pub struct Index {
    name: String,
    date: String,
    markers: Vec<Marker>,
    seeds: Vec<index::Seed>,
    alternatives: Vec<index::Seed>,
    exact: Vec<index::Bucket>,
    alt_offsets: Vec<u32>,
    shift: u32,
    alternative_shift: u32,
}

impl Index {
    pub fn name(&self) -> &str {
        &self.name
    }
    pub fn creation_date(&self) -> &str {
        &self.date
    }
    pub fn marker_count(&self) -> usize {
        self.markers.len()
    }
    pub fn marker_id(&self, i: usize) -> &str {
        &self.markers[i].id
    }
}

pub struct Transcript<'a> {
    pub id: &'a str,
    pub sequence: &'a [u8],
    pub representative: bool,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Hit {
    pub marker: usize,
    pub complete: bool,
    /// Fixed-point native alignment score in units of 1/8 log2 odds.
    pub score: i32,
    pub aligned: usize,
    /// Fraction of HMM match columns paired to a known amino acid.
    pub coverage: f64,
}

impl Hit {
    fn competitive(&self, best_score: i32, marker: &Marker) -> bool {
        // Compare complete copies on the score above a common local hit.
        // Cap that allowance at the marker floor for short profiles. An
        // equal score always qualifies, including in a one-ID subset.
        let base = if self.complete {
            marker.fragment_floor.min(scan::MIN_SCORE)
        } else {
            0
        };
        self.score * 5 >= best_score * 4 + base
    }
}

pub struct Record {
    pub representative: bool,
    /// One best hit per supported marker, before relative copy filtering.
    pub hits: Vec<Hit>,
}

pub struct Evidence<'a> {
    index: &'a Index,
    code: GeneticCode,
    codon_rescue: bool,
    records: HashMap<String, Record>,
}

pub struct Call<'a> {
    pub status: char,
    pub hits: Vec<(&'a str, &'a Hit)>,
}

impl<'a> Evidence<'a> {
    pub fn new(index: &'a Index, code: GeneticCode) -> Self {
        Self::with_codon_rescue(index, code, true)
    }

    /// Choose once for all batches whether to retry partial ORF hits
    /// with an alignment across overlapping codons.
    pub fn with_codon_rescue(index: &'a Index, code: GeneticCode, codon_rescue: bool) -> Self {
        Self {
            index,
            code,
            codon_rescue,
            records: HashMap::new(),
        }
    }

    /// Identify the scan used for these calls independently of the cached index format.
    pub fn estimator(&self) -> &'static str {
        if self.codon_rescue {
            "mintx-completeness-v4-estimate"
        } else {
            "mintx-completeness-v4-orf-estimate"
        }
    }

    /// Count all scored transcripts or only those with the final label.
    pub fn transcript_count(&self, representatives_only: bool) -> usize {
        if representatives_only {
            self.records.values().filter(|r| r.representative).count()
        } else {
            self.records.len()
        }
    }

    pub fn record(&self, id: &str) -> Option<&Record> {
        self.records.get(id)
    }
    pub fn label(&mut self, id: &str, representative: bool) -> Result<()> {
        let Some(record) = self.records.get_mut(id) else {
            anyhow::bail!("unknown transcript {id}");
        };
        record.representative = representative;
        Ok(())
    }

    /// Scan independently per ID. Parallel workers have private scratch
    /// space, and only the filtered per-transcript evidence survives.
    pub fn extend(
        &mut self,
        transcripts: &[Transcript<'_>],
        threads: usize,
        memory: MemoryLimit,
    ) -> Result<()> {
        // Dispatch once per batch, outside the worker and candidate loops.
        if self.codon_rescue {
            self.extend_inner::<true>(transcripts, threads, memory)
        } else {
            self.extend_inner::<false>(transcripts, threads, memory)
        }
    }

    fn extend_inner<const CODON_RESCUE: bool>(
        &mut self,
        transcripts: &[Transcript<'_>],
        threads: usize,
        memory: MemoryLimit,
    ) -> Result<()> {
        ensure!(threads > 0, "--threads must be positive");
        memory.check("completeness scan")?;
        let (workers, batch) = memory.plan(threads.min(256))?;
        let index = self.index;
        let code = self.code;
        for chunk in transcripts.chunks(batch) {
            for tx in chunk {
                ensure!(
                    !tx.id.is_empty()
                        && !tx.id.chars().any(|c| c.is_control() || c.is_whitespace()),
                    "invalid transcript ID"
                );
                ensure!(
                    !tx.sequence.is_empty() && tx.sequence.len() <= (i32::MAX as usize) / 2,
                    "invalid sequence length for {}",
                    tx.id
                );
            }
            let n = workers.min(chunk.len());
            // A codon rescue can cost much more than other transcripts
            // of the same length. Claim work as each worker becomes free.
            let next = AtomicUsize::new(0);
            let mut results: Vec<_> = parallel::ordered(n, |_| {
                let mut scratch = scan::Scratch::new(code);
                let mut part = Vec::with_capacity(chunk.len().div_ceil(n));
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(tx) = chunk.get(i) else { break };
                    part.push((i, scratch.scan::<CODON_RESCUE>(index, tx.sequence)));
                }
                part
            })?
            .into_iter()
            .flatten()
            .collect();
            // Keep the original round-robin merge order even for duplicate-ID errors.
            results.sort_unstable_by_key(|&(i, _)| (i % n, i));
            for (i, hits) in results {
                let id = chunk[i].id;
                match self.records.entry(id.to_owned()) {
                    std::collections::hash_map::Entry::Vacant(entry) => {
                        entry.insert(Record {
                            representative: chunk[i].representative,
                            hits,
                        });
                    }
                    std::collections::hash_map::Entry::Occupied(_) => {
                        anyhow::bail!("duplicate transcript ID {id}")
                    }
                }
            }
            memory.check("completeness evidence")?;
        }
        Ok(())
    }

    /// Apply the relative copy filter *inside* the selected set. Never
    /// carry a full-catalog best score or status across a subset boundary.
    pub fn calls(&self, representatives_only: bool) -> Vec<Call<'_>> {
        let mut calls: Vec<_> = (0..self.index.marker_count())
            .map(|_| Call {
                status: 'M',
                hits: Vec::new(),
            })
            .collect();
        for (id, record) in &self.records {
            if representatives_only && !record.representative {
                continue;
            }
            for hit in &record.hits {
                calls[hit.marker].hits.push((id.as_str(), hit));
            }
        }
        for call in &mut calls {
            call.hits
                .sort_unstable_by_key(|(id, h)| (!h.complete, -h.score, *id));
            if let Some(&(_, best)) = call.hits.first() {
                let marker = &self.index.markers[best.marker];
                call.hits.retain(|(_, h)| {
                    h.complete == best.complete && h.competitive(best.score, marker)
                });
                call.status = if !best.complete {
                    'F'
                } else if call.hits.len() > 1 {
                    'D'
                } else {
                    'S'
                };
            }
        }
        calls
    }
}

/// Check the cooperative process budget during cache and input handling.
pub fn check_memory(memory: MemoryLimit, stage: &str) -> Result<()> {
    memory.check(stage)
}

/// Check before opening the cache, including for a sparse file. A budget
/// failure must propagate to the caller without retrying a cache miss.
pub fn check_index_size(memory: MemoryLimit, bytes: u64) -> Result<()> {
    index::check_budget(memory.available()?, bytes)
}

// With the group removed, only the two highest remaining complete hits
// can affect whether adding back the old or proposed hit reports a D.
fn creates_duplicate(
    marker: &Marker,
    others: &BTreeMap<(i32, usize), &Hit>,
    old: &Hit,
    new: Option<&Hit>,
) -> bool {
    let mut top = others.values().rev().copied();
    let Some(best) = top.next() else {
        return false;
    };
    let second = top.next();
    let duplicated = |hit: Option<&Hit>| match hit {
        Some(h) if h.score > best.score => best.competitive(h.score, marker),
        _ => second
            .into_iter()
            .chain(hit)
            .any(|h| h.competitive(best.score, marker)),
    };
    !duplicated(Some(old)) && duplicated(new)
}

// With one surviving fragment per group, the top two include the strongest
// external hit. Its 80% threshold makes any lower-ranked anchor irrelevant.
fn ambiguous_gain(
    marker: &Marker,
    fragments: &BTreeMap<(i32, usize), &Hit>,
    anchor: usize,
    incoming: &Hit,
) -> bool {
    fragments
        .iter()
        .rev()
        .take(2)
        .any(|(&(_, group), fragment)| {
            if group == anchor {
                fragment.score >= incoming.score
            } else {
                fragment.competitive(incoming.score, marker)
            }
        })
}

impl Evidence<'_> {
    /// Keep the original groups. Visit their anchors in catalog order, updating
    /// support immediately so two groups cannot both abandon the last copy.
    /// All complete hits count for protection, even those that would only
    /// pass the relative score filter in a smaller subset.
    pub fn rerank(
        &mut self,
        ids: &[String],
        choices: &mut [Choice],
        memory: MemoryLimit,
    ) -> Result<()> {
        ensure!(
            ids.len() == choices.len() && ids.len() == self.records.len(),
            "catalog and representative map differ"
        );
        let mut best = vec![0; self.index.marker_count()];
        // Keep tied scores distinct by group, including currently filtered copies.
        let mut copies = vec![BTreeMap::new(); best.len()];
        // Skip fragment bookkeeping when no saved ORF can get shorter.
        let mut fragments = Vec::new();
        if choices.iter().any(|c| {
            choices
                .get(c.representative)
                .is_some_and(|anchor| c.orf_aa < anchor.orf_aa)
        }) {
            fragments.resize_with(best.len(), BTreeMap::new);
        }
        let mut candidates = Vec::new();
        let mut winners: Vec<_> = (0..ids.len()).collect();
        for (i, id) in ids.iter().enumerate() {
            let anchor = choices[i].representative;
            ensure!(
                choices
                    .get(anchor)
                    .is_some_and(|c| c.representative == anchor),
                "invalid representative for {id}"
            );
            let Some(record) = self.record(id) else {
                anyhow::bail!("unknown transcript {id}")
            };
            let mut complete = false;
            for h in &record.hits {
                if h.complete {
                    complete = true;
                    best[h.marker] = best[h.marker].max(h.score);
                    if anchor == i {
                        copies[h.marker].insert((h.score, anchor), h);
                    }
                } else if anchor == i && !fragments.is_empty() {
                    fragments[h.marker].insert((h.score, anchor), h);
                }
            }
            if complete && anchor != i {
                candidates.push((anchor, i));
            }
        }
        memory.check("ranking representatives")?;
        candidates.sort_unstable();
        let all_hits = |i: usize| &self.records[&ids[i]].hits;
        let hits = |i| all_hits(i).iter().filter(|h| h.complete);
        let credible = |h: &Hit| h.competitive(best[h.marker], &self.index.markers[h.marker]);
        for group in candidates.chunk_by(|a, b| a.0 == b.0) {
            let anchor = group[0].0;
            for h in hits(anchor) {
                copies[h.marker].remove(&(h.score, anchor));
            }
            let mut gain = 0;
            for &(_, i) in group {
                // No new duplicate support. Don't swap a unique, credible
                // complete hit for a weak one, even on a multi-marker path.
                if hits(i).any(|h| {
                    !copies[h.marker].is_empty() && !hits(anchor).any(|a| a.marker == h.marker)
                }) || hits(anchor).any(|a| {
                    copies[a.marker].is_empty()
                        && !hits(i).any(|h| h.marker == a.marker && (!credible(a) || credible(h)))
                }) {
                    continue;
                }
                let shorter = choices[i].orf_aa < choices[anchor].orf_aa;
                let added = hits(i)
                    .filter(|h| {
                        copies[h.marker].is_empty()
                            && credible(h)
                            && !hits(anchor).any(|a| a.marker == h.marker)
                    })
                    .filter(|h| {
                        !shorter
                            || !ambiguous_gain(
                                &self.index.markers[h.marker],
                                &fragments[h.marker],
                                anchor,
                                h,
                            )
                    })
                    .count();
                // The raw-copy check above already excludes duplicates on
                // incoming-only markers. A lost or replaced hit can unmask one.
                if added > gain
                    && !hits(anchor).any(|a| {
                        creates_duplicate(
                            &self.index.markers[a.marker],
                            &copies[a.marker],
                            a,
                            hits(i).find(|h| h.marker == a.marker),
                        )
                    })
                {
                    winners[anchor] = i;
                    gain = added;
                }
            }
            // Keep the original anchor's fragments until the group is settled.
            let winner = winners[anchor];
            let update_fragments = winner != anchor && !fragments.is_empty();
            if update_fragments {
                for h in all_hits(anchor).iter().filter(|h| !h.complete) {
                    fragments[h.marker].remove(&(h.score, anchor));
                }
            }
            for h in all_hits(winner) {
                if h.complete {
                    copies[h.marker].insert((h.score, anchor), h);
                } else if update_fragments {
                    fragments[h.marker].insert((h.score, anchor), h);
                }
            }
        }
        memory.check("ranking representatives")?;
        for (i, (id, choice)) in ids.iter().zip(choices).enumerate() {
            choice.representative = winners[choice.representative];
            self.label(id, i == choice.representative)?;
        }
        Ok(())
    }
}
