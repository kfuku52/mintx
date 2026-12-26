//! Sequence features only. Assign peptide IDs in full FASTA order.
#[allow(dead_code)]
#[path = "../crates/mintx-v3/src/genetic_code.rs"]
mod genetic_code;
use genetic_code::GeneticCode;
use std::collections::{BTreeSet, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};

// Retain a deterministic ~1/32 of canonical 31-mers. Sampling by value
// permits comparison across offsets, orientations and different records.
fn seeds(seq: &[u8]) -> BTreeSet<u64> {
    let (mut f, mut r, mut n) = (0u64, 0u64, 0);
    let mut words = BTreeSet::new();
    for b in seq {
        let v = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            b'N' => {
                n = 0;
                continue;
            }
            _ => panic!("unexpected base"),
        };
        n += 1;
        f = ((f << 2) | v) & ((1 << 62) - 1);
        r = (r >> 2) | ((3 - v) << 60);
        let key = f.min(r);
        if n >= 31 && key.wrapping_mul(0x9e3779b97f4a7c15) >> 59 == 0 {
            words.insert(key);
        }
    }
    words
}

fn peptides(seq: &[u8], code: GeneticCode, mut visit: impl FnMut(&[u8], usize, usize, char)) {
    let rc: Vec<_> = seq
        .iter()
        .rev()
        .map(|b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'N' => b'N',
            _ => panic!("unexpected base"),
        })
        .collect();
    let mut aa = Vec::new();
    for (strand, dna) in [('+', seq), ('-', rc.as_slice())] {
        for frame in 0..3.min(dna.len()) {
            aa.clear();
            for (i, codon) in dna[frame..].chunks_exact(3).enumerate() {
                match code.translate(codon) {
                    None => aa.clear(),
                    Some(b'*') => {
                        if aa.len() >= 30 {
                            let end = frame + 3 * i;
                            let start = end - 3 * aa.len();
                            if strand == '+' {
                                visit(&aa, start, end, strand);
                            } else {
                                visit(&aa, seq.len() - end, seq.len() - start, strand);
                            }
                        }
                        aa.clear();
                    }
                    Some(c) if !aa.is_empty() => aa.push(c),
                    Some(_)
                        if codon == b"ATG"
                            || (code == GeneticCode::Bacterial
                                && matches!(codon, b"TTG" | b"GTG")) =>
                    {
                        aa.push(b'M')
                    }
                    _ => {}
                }
            }
        }
    }
}

fn main() -> io::Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let [_, code, fasta, mapping, out] = args.as_slice() else {
        panic!("extract CODE FULL MAP OUT")
    };
    let code = code.parse().unwrap();
    let mut map = BufReader::new(File::open(mapping)?).lines().skip(1);
    let writer = |name| File::create(format!("{out}/{name}")).map(BufWriter::new);
    let mut occ = writer("occ.tsv")?;
    let mut words = writer("seeds.tsv")?;
    let mut ids = HashMap::<Vec<u8>, usize>::new();
    let mut groups = HashMap::new();
    let mut seq = Vec::new();
    let mut tx = String::new();
    let mut lines = BufReader::new(File::open(fasta)?).lines().peekable();
    while let Some(line) = lines.next() {
        let line = line?;
        if let Some(header) = line.strip_prefix('>') {
            assert!(tx.is_empty());
            tx.push_str(header.split_whitespace().next().unwrap());
            continue;
        }
        seq.extend_from_slice(line.as_bytes());
        if matches!(lines.peek(), Some(Ok(next)) if !next.starts_with('>')) {
            continue;
        }
        let row = map.next().unwrap()?;
        let mut fields = row.split('\t');
        assert_eq!(fields.next(), Some(tx.as_str()));
        let group = fields.next().unwrap();
        assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), seq.len());
        let mut set = BTreeSet::new();
        peptides(&seq, code, |aa, lo, hi, strand| {
            let next = ids.len();
            let id = *ids.entry(aa.to_vec()).or_insert(next);
            set.insert(id);
            writeln!(occ, "{tx}\t{id}\t{lo}\t{hi}\t{strand}").unwrap();
        });
        groups
            .entry(group.to_owned())
            .or_insert_with(Vec::new)
            .push(set);
        write!(words, "{tx}")?;
        for word in seeds(&seq) {
            write!(words, "\t{word}")?;
        }
        writeln!(words)?;
        seq.clear();
        tx.clear();
    }
    assert!(tx.is_empty() && map.next().is_none());
    occ.flush()?;
    words.flush()?;

    // A peptide that never changes within any group cannot motivate or
    // veto a swap. Retain all its occurrences for the sequence control.
    let mut variable = vec![false; ids.len()];
    for group in groups.values() {
        for member in &group[1..] {
            for &id in member.symmetric_difference(&group[0]) {
                variable[id] = true;
            }
        }
    }
    let mut query = writer("query.faa")?;
    let mut ordered = vec![&[][..]; ids.len()];
    for (aa, &id) in &ids {
        ordered[id] = aa;
    }
    for (id, aa) in ordered.iter().enumerate() {
        if variable[id] {
            writeln!(query, ">q{id}\n{}", std::str::from_utf8(aa).unwrap())?;
        }
    }
    query.flush()
}

#[cfg(test)]
mod tests {
    use super::*;
    fn intervals(seq: &[u8], code: &str) -> Vec<(usize, usize, char)> {
        let mut out = vec![];
        peptides(seq, code.parse().unwrap(), |aa, a, b, strand| {
            assert_eq!(aa[0], b'M');
            out.push((a, b, strand))
        });
        out
    }

    #[test]
    fn starts_stops_and_strands() {
        let codons = "GCT".repeat(29);
        let seq = format!("GTG{codons}TAA");
        assert!(intervals(seq.as_bytes(), "1").is_empty());
        assert_eq!(intervals(seq.as_bytes(), "11"), [(0, 90, '+')]);
        let seq = format!("ATG{codons}TAATAGTGA");
        assert_eq!(intervals(seq.as_bytes(), "6"), [(0, 96, '+')]);
        assert_eq!(intervals(seq.as_bytes(), "1"), [(0, 90, '+')]);
        let rev = format!("TCACTATTA{}CAT", "AGC".repeat(29));
        assert_eq!(intervals(rev.as_bytes(), "6"), [(3, 99, '-')]);
        assert_eq!(seeds(rev.as_bytes()), seeds(seq.as_bytes()));
        assert!(intervals(&seq.as_bytes()[..90], "1").is_empty());
        assert!(intervals(seq.replace("TAA", "NNN").as_bytes(), "1").is_empty());
    }
}
