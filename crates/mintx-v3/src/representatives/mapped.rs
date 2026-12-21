use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{bail, ensure, Context, Result};
use mintx_io::{paths::validate_paths, Reader, Record};

use super::{cds, GeneticCode, OrfStarts, Rules, Strand};
use crate::output::{atomic, fasta_record};

pub struct MappedStats {
    pub mapped: usize,
    pub unmapped: usize,
    pub selected: usize,
}

fn read_map(path: &Path) -> Result<HashMap<String, (String, Strand)>> {
    let mut genes = HashMap::new();
    let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    for (i, row) in BufReader::new(file).lines().enumerate() {
        let row = row?;
        if row.starts_with('#') || row.trim().is_empty() {
            continue;
        }
        let mut fields = row.split('\t');
        let id = fields.next().unwrap();
        let gene = fields.next().unwrap_or_default();
        let strand = match fields.next() {
            None => Strand::Both,
            Some("+") => Strand::Forward,
            Some("-") => Strand::Reverse,
            _ => bail!("invalid gene-map strand on line {}", i + 1),
        };
        ensure!(
            !id.is_empty()
                && !id.contains(char::is_whitespace)
                && !gene.trim().is_empty()
                && gene.trim() == gene
                && fields.next().is_none(),
            "invalid gene-map row on line {}",
            i + 1
        );
        ensure!(
            genes
                .insert(id.to_owned(), (gene.to_owned(), strand))
                .is_none(),
            "duplicate transcript in gene map: {id}"
        );
    }
    ensure!(!genes.is_empty(), "empty gene map");
    Ok(genes)
}

struct Winner {
    position: usize,
    id: String,
    sequence: Box<[u8]>,
    coding_len: usize,
    strand: Strand,
}

impl Winner {
    // Keep the full FASTA sequence only once. We need the oriented CDS
    // bytes again only if both length comparisons tie.
    fn preferred_to(&self, other: &Record, coding: &[u8], rules: Rules) -> bool {
        let lengths = (self.coding_len, self.sequence.len());
        let candidate = (coding.len(), other.seq.len());
        if lengths != candidate {
            return lengths > candidate;
        }
        if self.coding_len == 0 {
            return self.id <= other.id;
        }
        let current = cds(&self.sequence, self.strand, rules);
        (current.as_ref(), &self.id) <= (coding, &other.id)
    }
}

/// Select from a FASTA using headerless transcript/gene[/strand] TSV rows.
/// Only assigned records compete. Preserve the original transcript orientation.
pub fn from_gene_map(
    input: &Path,
    gene_map: &Path,
    output: &Path,
    coding_only: bool,
) -> Result<MappedStats> {
    from_gene_map_with_code(input, gene_map, output, coding_only, GeneticCode::Standard)
}

/// Select representative transcripts under the specified NCBI genetic code.
pub fn from_gene_map_with_code(
    input: &Path,
    gene_map: &Path,
    output: &Path,
    coding_only: bool,
    code: GeneticCode,
) -> Result<MappedStats> {
    from_gene_map_with_starts(
        input,
        gene_map,
        output,
        coding_only,
        code,
        code.default_starts(),
    )
}

/// Select representatives with an explicit initiation policy.
pub fn from_gene_map_with_starts(
    input: &Path,
    gene_map: &Path,
    output: &Path,
    coding_only: bool,
    code: GeneticCode,
    starts: OrfStarts,
) -> Result<MappedStats> {
    let rules = Rules { code, starts };
    validate_paths(
        &[("input", Some(input)), ("gene-map", Some(gene_map))],
        &[("output", Some(output))],
        None,
    )?;
    let mut genes = read_map(gene_map)?;
    let mapped = genes.len();
    let mut reader = Reader::from_path(input)?;
    let mut seen = HashSet::new();
    let mut winners = HashMap::<String, Winner>::new();
    while let Some(record) = reader.next_record()? {
        ensure!(record.qual.is_none(), "expected a transcript FASTA");
        ensure!(
            !record.id.trim().is_empty() && !record.seq.is_empty(),
            "empty FASTA ID or sequence"
        );
        ensure!(
            seen.insert(record.id.clone()),
            "duplicate FASTA ID: {}",
            record.id
        );
        let Some((gene, strand)) = genes.remove(&record.id) else {
            continue;
        };
        let coding = cds(&record.seq, strand, rules);
        if coding_only && coding.is_empty() {
            continue;
        }
        if let Some(best) = winners.get(&gene) {
            if best.preferred_to(&record, &coding, rules) {
                continue;
            }
        }
        winners.insert(
            gene,
            Winner {
                position: seen.len(),
                coding_len: coding.len(),
                strand,
                id: record.id,
                sequence: record.seq.into_boxed_slice(),
            },
        );
    }
    if let Some(id) = genes.keys().min() {
        bail!(
            "gene map contains {} transcript(s) missing from FASTA, including {id}",
            genes.len()
        );
    }
    let mut winners: Vec<_> = winners.into_values().collect();
    winners.sort_unstable_by_key(|w| w.position);
    atomic(output, |out| {
        for w in &winners {
            fasta_record(out, &w.id, &w.sequence)?;
        }
        Ok(())
    })?;
    Ok(MappedStats {
        mapped,
        unmapped: seen.len() - mapped,
        selected: winners.len(),
    })
}
