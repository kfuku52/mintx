//! Native transcriptome marker estimates. No assembly state is needed:
//! feed borrowed sequences in batches and reclassify any labeled subset.
#[path = "completeness_index.rs"]
mod index;
#[path = "completeness_profile.rs"]
mod profile;
#[path = "completeness_scan.rs"]
mod scan;

use crate::{genetic_code::GeneticCode, parallel, MemoryLimit};
use anyhow::{ensure, Result};
use std::collections::HashMap;

pub use index::FORMAT;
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
}

/// Immutable, shareable profile matrices and seed lookup table.
pub struct Index {
    name: String,
    date: String,
    markers: Vec<Marker>,
    seeds: Vec<index::Seed>,
    offsets: Vec<u32>,
    present: Vec<u64>,
    shift: u32,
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

pub struct Record {
    pub representative: bool,
    /// One best hit per supported marker, before relative copy filtering.
    pub hits: Vec<Hit>,
}

pub struct Evidence<'a> {
    index: &'a Index,
    code: GeneticCode,
    records: HashMap<String, Record>,
}

pub struct Call<'a> {
    pub status: char,
    pub hits: Vec<(&'a str, &'a Hit)>,
}

impl<'a> Evidence<'a> {
    pub fn new(index: &'a Index, code: GeneticCode) -> Self {
        Self {
            index,
            code,
            records: HashMap::new(),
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
            let results = parallel::ordered(n, |worker| {
                let mut scratch = scan::Scratch::default();
                chunk
                    .iter()
                    .skip(worker)
                    .step_by(n)
                    .map(|tx| {
                        let hits = scratch.scan(index, code, tx.sequence);
                        (
                            tx.id,
                            Record {
                                representative: tx.representative,
                                hits,
                            },
                        )
                    })
                    .collect::<Vec<_>>()
            })?;
            for (id, record) in results.into_iter().flatten() {
                match self.records.entry(id.to_owned()) {
                    std::collections::hash_map::Entry::Vacant(entry) => {
                        entry.insert(record);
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
                call.hits.retain(|(_, h)| {
                    h.complete == best.complete && h.score * 100 >= best.score * 80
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

/// Cache decoding holds the serialized bytes and the decoded postings
/// simultaneously. Check before reading, including for a sparse file.
pub fn check_index_size(memory: MemoryLimit, bytes: u64) -> Result<()> {
    ensure!(
        memory.available()? >= bytes.saturating_mul(2),
        "--max-memory budget exhausted loading completeness index ({bytes} bytes on disk)"
    );
    Ok(())
}
