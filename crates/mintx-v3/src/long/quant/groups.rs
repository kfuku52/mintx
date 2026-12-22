//! Prefer observed molecules, then coding potential, then length. A
//! member must overlap its own representative directly in one orientation.
use super::{atomic, fasta_record, sketch, Count, Index, MemoryLimit, Platform, Record, Result};
use crate::representatives::{orf_aa, GeneticCode, OrfStarts, MAP_HEADER};
use std::cmp::Reverse;
use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

pub struct Representatives<'a> {
    pub fasta: &'a Path,
    pub map: Option<&'a Path>,
    pub quant: Option<&'a Path>,
    pub code: GeneticCode,
    pub starts: OrfStarts,
}

#[derive(Default, Clone)]
struct Group {
    head: usize,
    members: usize,
    reads: f64,
    seeds: usize,
    orf: usize,
}

pub(super) fn write(
    spec: &Representatives<'_>,
    records: &[Record],
    counts: &[Count],
    assigned: usize,
    memory: MemoryLimit,
) -> Result<usize> {
    // Use the same 17-base grouping sketch across input technologies.
    let index = Index::new(records, Platform::Auto, memory)?;
    let mut groups: Vec<_> = records
        .iter()
        .enumerate()
        .map(|(i, rec)| Group {
            head: i,
            orf: orf_aa(&rec.seq, spec.code, spec.starts),
            ..Group::default()
        })
        .collect();
    let mut order: Vec<_> = (0..records.len()).collect();
    order.sort_by(|&a, &b| {
        counts[b]
            .reads
            .total_cmp(&counts[a].reads)
            .then(groups[b].orf.cmp(&groups[a].orf))
            .then(records[b].seq.len().cmp(&records[a].seq.len()))
    });
    let mut shared = HashMap::<(usize, bool), usize>::new();
    for (n, &i) in order.iter().enumerate() {
        if n % 256 == 0 {
            memory.check("long representative selection")?;
        }
        let seeds = sketch(&records[i].seq, index.k);
        groups[i].seeds = seeds.len();
        shared.clear();
        for s in &seeds {
            if let Some(postings) = index.postings.get(&s.key) {
                for &(id, position) in postings {
                    let j = id as usize;
                    // Only previously selected heads have nonzero membership.
                    if groups[j].members > 0 {
                        let reverse = (position & 1 != 0) != s.forward;
                        *shared.entry((j, reverse)).or_default() += 1;
                    }
                }
            }
        }
        let best = shared
            .iter()
            .filter_map(|(&(j, _), &matches)| {
                let a = seeds.len();
                let b = groups[j].seeds;
                (matches >= 4 && matches >= a.min(b).div_ceil(2) && matches >= a.max(b).div_ceil(4))
                    .then_some((matches, Reverse(j)))
            })
            .max();
        let head = best.map_or(i, |(_, Reverse(j))| j);
        groups[i].head = head;
        groups[head].members += 1;
        groups[head].reads += counts[i].reads;
    }
    drop(index);
    memory.check("long representative output")?;
    if let Some(path) = spec.map {
        atomic(path, |out| {
            writeln!(out, "{MAP_HEADER}")?;
            for (rec, g) in records.iter().zip(&groups) {
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}",
                    rec.id,
                    records[g.head].id,
                    rec.seq.len(),
                    g.orf
                )?;
            }
            Ok(())
        })?;
    }
    if let Some(path) = spec.quant {
        atomic(path, |out| {
            writeln!(out, "Name\tMembers\tCPM\tNumReads")?;
            for (rec, g) in records.iter().zip(&groups).filter(|(_, g)| g.members > 0) {
                writeln!(
                    out,
                    "{}\t{}\t{:.6}\t{:.6}",
                    rec.id,
                    g.members,
                    g.reads * 1e6 / assigned.max(1) as f64,
                    g.reads
                )?;
            }
            Ok(())
        })?;
    }
    atomic(spec.fasta, |out| {
        for (rec, g) in records.iter().zip(&groups) {
            if g.members > 0 {
                fasta_record(out, format_args!("{}", rec.id), &rec.seq)?;
            }
        }
        Ok(())
    })?;
    Ok(groups.iter().filter(|g| g.members > 0).count())
}
