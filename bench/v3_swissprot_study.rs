//! Standalone extractor for the postassembly experiment. Only reads the two FASTAs.
#[allow(dead_code)]
#[path = "../crates/mintx-v3/src/genetic_code.rs"]
mod genetic_code;

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};

const MIN: usize = 30;
const SEED: usize = 8;

fn fasta(path: &str, mut visit: impl FnMut(&str, &[u8])) -> io::Result<()> {
    let mut name = String::new();
    let mut seq = Vec::new();
    for line in BufReader::new(File::open(path)?).lines() {
        let line = line?;
        if let Some(header) = line.strip_prefix('>') {
            if !name.is_empty() {
                assert!(!seq.is_empty());
                visit(&name, &seq);
                seq.clear();
            }
            name = header.split_whitespace().next().unwrap().to_owned();
        } else {
            assert!(!name.is_empty());
            seq.extend_from_slice(line.as_bytes());
        }
    }
    assert!(!seq.is_empty());
    visit(&name, &seq);
    Ok(())
}

// Visit every open frame, including incomplete ends in representatives.
// Keep internal translation here so that starts inside longer frames still match.
fn frames(seq: &[u8], mut visit: impl FnMut(bool, usize, &[u8], Option<usize>, bool)) {
    let rc: Vec<_> = seq
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'N' => b'N',
            _ => panic!("unexpected assembly base"),
        })
        .collect();
    let code = genetic_code::GeneticCode::Bacterial;
    let mut aa = Vec::new();
    for (reverse, strand) in [(false, seq), (true, rc.as_slice())] {
        for offset in 0..3.min(seq.len()) {
            let mut start = None;
            let mut left = offset;
            aa.clear();
            for codon in strand[offset..].chunks_exact(3) {
                let residue = code.translate(codon);
                if let Some(c) = residue.filter(|c| *c != b'*') {
                    if start.is_none() && matches!(codon, b"ATG" | b"GTG" | b"TTG") {
                        start = Some(aa.len());
                    }
                    aa.push(c);
                } else {
                    visit(reverse, left, &aa, start, residue == Some(b'*'));
                    left += 3 * (aa.len() + 1);
                    aa.clear();
                    start = None;
                }
            }
            visit(reverse, left, &aa, start, false);
        }
    }
}

#[derive(Default)]
struct Peptides {
    ids: HashMap<Vec<u8>, usize>,
    owners: Vec<Vec<(String, usize, usize, char)>>,
}

impl Peptides {
    fn collect(&mut self, name: &str, seq: &[u8]) {
        frames(seq, |rev, left, aa, start, stop| {
            let Some(i) = start else { return };
            if !stop || aa.len() - i < MIN {
                return;
            }
            let mut peptide = aa[i..].to_vec();
            peptide[0] = b'M';
            let id = self.ids.entry(peptide).or_insert_with(|| {
                self.owners.push(Vec::new());
                self.owners.len() - 1
            });
            let (a, b) = (left + 3 * i, left + 3 * aa.len());
            let (lo, hi, strand) = if rev {
                (seq.len() - b, seq.len() - a, '-')
            } else {
                (a, b, '+')
            };
            self.owners[*id].push((name.to_string(), lo, hi, strand));
        });
    }
}

// Any contiguous match covering >=90% must include this central seed.
// Extend on a single frame of one transcript. Never tile across witnesses.
fn middle(q: &[u8]) -> usize {
    (q.len() - SEED) / 2
}

fn covered(q: &[u8], frame: &[u8], pos: usize) -> bool {
    let mid = middle(q);
    // Ignore the initiator because the internal translation may differ.
    let left = q[1..mid]
        .iter()
        .rev()
        .zip(frame[..pos].iter().rev())
        .take_while(|(a, b)| a == b)
        .count();
    let right = q[mid + SEED..]
        .iter()
        .zip(&frame[pos + SEED..])
        .take_while(|(a, b)| a == b)
        .count();
    (left + SEED + right) * 10 >= (q.len() - 1) * 9
}

fn main() -> io::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let [_, full, rep, query, table, stats] = args.as_slice() else {
        panic!("orfs FULL REP QUERIES OCCURRENCES STATS")
    };
    let mut keep = HashSet::new();
    fasta(rep, |name, _| assert!(keep.insert(name.to_owned())))?;
    let mut candidates = Peptides::default();
    fasta(full, |name, seq| {
        if !keep.remove(name) {
            candidates.collect(name, seq);
        }
    })?;
    assert!(keep.is_empty());
    let mut peptides = vec![&[][..]; candidates.ids.len()];
    let mut index: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for (q, &id) in &candidates.ids {
        peptides[id] = q;
        let mid = middle(q);
        index.entry(&q[mid..mid + SEED]).or_default().push(id);
    }
    let mut seen = vec![false; peptides.len()];
    fasta(rep, |_, seq| {
        frames(seq, |_, _, frame, _, _| {
            if frame.len() * 10 < (MIN - 1) * 9 {
                return;
            }
            for (pos, seed) in frame.windows(SEED).enumerate() {
                if let Some(ids) = index.get(seed) {
                    for &id in ids {
                        if !seen[id] && covered(peptides[id], frame, pos) {
                            seen[id] = true;
                        }
                    }
                }
            }
        });
    })?;
    let mut queries = BufWriter::new(File::create(query)?);
    let mut occurrences = BufWriter::new(File::create(table)?);
    for (id, q) in peptides.iter().enumerate() {
        if seen[id] {
            continue;
        }
        writeln!(queries, ">q{id}\n{}", std::str::from_utf8(q).unwrap())?;
        for (name, lo, hi, strand) in &candidates.owners[id] {
            writeln!(occurrences, "q{id}\t{name}\t{lo}\t{hi}\t{strand}")?;
        }
    }
    queries.flush()?;
    occurrences.flush()?;
    writeln!(
        File::create(stats)?,
        "{}\t{}\t{}",
        candidates.owners.iter().map(Vec::len).sum::<usize>(),
        peptides.len(),
        seen.iter().filter(|s| **s).count()
    )
}
