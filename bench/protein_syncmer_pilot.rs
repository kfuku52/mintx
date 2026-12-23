// Standalone terminal-overlap experiment. No ORF calls or reference access.
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

const END: usize = 180;
const MIN: usize = 90;
const FLANK: usize = 45;
const CAP: usize = 16;
const SPAN: usize = 27;
const CODE: &[u8] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

fn base(b: u8) -> u8 {
    match b {
        b'T' => 0,
        b'C' => 1,
        b'A' => 2,
        b'G' => 3,
        _ => 255,
    }
}

fn translate(c: &[u8]) -> u8 {
    let (a, b, d) = (base(c[0]), base(c[1]), base(c[2]));
    if a | b | d > 3 {
        return 255;
    }
    match CODE[(16 * a + 4 * b + d) as usize] {
        b'*' => 255,
        aa => aa - b'A',
    }
}

fn rc(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&x| b"AGTC"[base(x) as usize])
        .collect()
}

// Exact packed words. Rank the S-mers by a fixed permutation, selecting
// a closed syncmer if either boundary attains the minimum (ties included).
fn syncmers<const K: usize, const S: usize, const B: usize>(
    codes: impl Iterator<Item = u8>,
    mut emit: impl FnMut(usize, u64),
) {
    let mut ranks = [0; K];
    let width = K - S + 1;
    let (mut word, mut run) = (0u64, 0);
    for (i, c) in codes.enumerate() {
        if c == 255 {
            run = 0;
            word = 0;
            continue;
        }
        word = ((word << B) | c as u64) & ((1 << (K * B)) - 1);
        run += 1;
        let sub = word & ((1 << (S * B)) - 1);
        let last = sub.wrapping_mul(0x9e3779b97f4a7c15);
        ranks[i % width] = last;
        if run >= K {
            let edge = last.min(ranks[(i + 1) % width]);
            if ranks[..width].iter().all(|&r| r >= edge) {
                emit(i + 1 - K, word);
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Hit {
    key: u64,
    id: u32,
    suffix: bool,
    pos: u8, // from prefix start, or distance to suffix end including seed
    segment: u8,
}

fn seeds(seq: &[u8], id: u32, suffix: bool, aa: bool, hits: &mut Vec<Hit>) {
    let size = END.min(seq.len() - FLANK);
    let end = if suffix {
        &seq[seq.len() - size..]
    } else {
        &seq[..size]
    };
    let mut emit = |i, key, segment| {
        let pos = if suffix { size - i } else { i } as u8;
        hits.push(Hit {
            key,
            id,
            suffix,
            pos,
            segment,
        });
    };
    if aa {
        for frame in 0..3 {
            let mut peptide = [0; END / 3];
            let codons = end[frame..].chunks_exact(3);
            let len = codons.len();
            for (i, codon) in codons.enumerate() {
                peptide[i] = translate(codon);
            }
            let mut offset = 0;
            for run in peptide[..len].split(|&c| c == 255) {
                syncmers::<9, 3, 5>(run.iter().copied(), |i, key| {
                    emit(3 * (offset + i) + frame, key, offset as u8)
                });
                offset += run.len() + 1;
            }
        }
    } else {
        syncmers::<27, 15, 2>(end.iter().copied().map(base), |i, key| emit(i, key, 0));
    }
}

// Even and odd IDs are forward and reverse for the same original record.
// Reversing a placement swaps its two ends as well as their orientations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
struct Join(usize, usize, usize);

impl Join {
    fn canonical(self) -> Self {
        let Join(a, b, n) = self;
        self.min(Join(b ^ 1, a ^ 1, n))
    }
}

fn candidates(seqs: &[Vec<u8>], aa: bool) -> (BTreeSet<Join>, usize) {
    let mut hits = Vec::new();
    for (id, seq) in seqs.iter().enumerate() {
        if seq.len() >= MIN + FLANK {
            for suffix in [false, true] {
                seeds(seq, id.try_into().unwrap(), suffix, aa, &mut hits);
            }
        }
    }
    hits.sort_unstable_by_key(|h| h.key);
    let mut ranges = HashMap::new();
    let mut capped = 0;
    let mut start = 0;
    while start < hits.len() {
        let mut stop = start + 1;
        while stop < hits.len() && hits[stop].key == hits[start].key {
            stop += 1;
        }
        let group = &hits[start..stop];
        start = stop;
        if group.len() > CAP {
            capped += 1;
            continue;
        }
        if group.len() < 2 {
            continue;
        }
        // A key repeated within an oriented end cannot supply two anchors.
        let unique = |h: &Hit| {
            !group
                .iter()
                .any(|g| g.id == h.id && g.suffix == h.suffix && g.pos != h.pos)
        };
        for x in group.iter().filter(|h| h.suffix && unique(h)) {
            for y in group
                .iter()
                .filter(|h| !h.suffix && h.id / 2 != x.id / 2 && unique(h))
            {
                let n = x.pos as usize + y.pos as usize;
                if !(MIN..=END).contains(&n) {
                    continue;
                }
                let j = Join(x.id as usize, y.id as usize, n);
                if n + FLANK > seqs[j.0].len().min(seqs[j.1].len()) {
                    continue;
                }
                // Equal diagonal and, for peptides, equal translation phase.
                let phase = if aa { y.pos % 3 } else { 0 };
                let (lo, hi) = ranges
                    .entry((j, phase, x.segment, y.segment))
                    .or_insert((y.pos, y.pos));
                *lo = (*lo).min(y.pos);
                *hi = (*hi).max(y.pos);
            }
        }
    }
    let mut result = BTreeSet::new();
    for ((j, ..), (lo, hi)) in ranges {
        if (hi - lo) as usize >= SPAN {
            result.insert(j.canonical());
        }
    }
    (result, capped)
}

fn verify(a: &[u8], b: &[u8], n: usize) -> Option<usize> {
    if !(MIN..=END).contains(&n) || a.len().min(b.len()) < n + FLANK {
        return None;
    }
    let (x, y) = (&a[a.len() - n..], &b[..n]);
    for s in [x, y] {
        let mut freq = [0; 4];
        for &c in s {
            *freq.get_mut(base(c) as usize)? += 1;
        }
        if freq.iter().filter(|&&k| 10 * k >= n).count() < 3 {
            return None;
        }
    }
    let mm = |i: usize, j: usize| x[i..j].iter().zip(&y[i..j]).filter(|(u, v)| u != v).count();
    let errors = mm(0, n);
    (100 * errors <= 8 * n && mm(0, 15) <= 2 && mm(n - 15, n) <= 2).then_some(errors)
}

#[derive(Default)]
struct Stats {
    candidates: usize,
    aa_candidates: usize,
    aa_only: usize,
    verified: usize,
    aa_verified: usize,
    variable_verified: usize,
    ambiguous: usize,
    duplicates: usize,
    added: usize,
    aa_added: usize,
    nt_capped: usize,
    aa_capped: usize,
}

fn rescue(seqs: &[Vec<u8>], protein: bool, out: &mut impl Write) -> std::io::Result<Stats> {
    let (nt, nt_capped) = candidates(seqs, false);
    let (aa, aa_capped) = if protein {
        candidates(seqs, true)
    } else {
        Default::default()
    };
    let mut s = Stats {
        aa_candidates: aa.len(),
        nt_capped,
        aa_capped,
        ..Stats::default()
    };
    let mut verified = Vec::new();
    let mut degree = vec![0; seqs.len()];
    for &j @ Join(a, b, n) in nt.union(&aa) {
        let extra = !nt.contains(&j);
        s.candidates += 1;
        s.aa_only += extra as usize;
        if let Some(mm) = verify(&seqs[a], &seqs[b], n) {
            degree[a] += 1;
            degree[b ^ 1] += 1; // prefix of b is suffix of its reverse complement
            verified.push((j, mm, extra));
            s.aa_verified += extra as usize;
            s.variable_verified += (mm != 0) as usize;
        }
    }
    s.verified = verified.len();
    let originals: HashSet<&[u8]> = seqs.iter().map(Vec::as_slice).collect();
    let mut seen = HashSet::new();
    for (Join(a, b, n), mm, extra) in verified {
        if degree[a] != 1 || degree[b ^ 1] != 1 {
            s.ambiguous += 1;
            continue;
        }
        let merged = [&seqs[a][..], &seqs[b][n..]].concat();
        if originals.contains(merged.as_slice()) || !seen.insert(rc(&merged).min(merged.clone())) {
            s.duplicates += 1;
            continue;
        }
        let via = if extra { "aa" } else { "nt" };
        writeln!(out, ">pilot_{a}_{b}_{n} mm={mm} via={via}")?;
        out.write_all(&merged)?;
        writeln!(out)?;
        s.added += 1;
        s.aa_added += extra as usize;
    }
    Ok(s)
}

fn parse(data: &str) -> Result<Vec<Vec<u8>>, &'static str> {
    let mut seqs = Vec::new();
    let mut ids = HashSet::new();
    for line in data.lines().map(str::trim).filter(|s| !s.is_empty()) {
        if let Some(header) = line.strip_prefix('>') {
            let id = header.split_whitespace().next().ok_or("empty FASTA ID")?;
            if !ids.insert(id) || id.starts_with("pilot_") {
                return Err("duplicate or reserved FASTA ID");
            }
            seqs.push(Vec::new());
        } else {
            let record = seqs.last_mut().ok_or("expected FASTA header")?;
            record.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    if seqs.is_empty() || seqs.iter().any(Vec::is_empty) {
        return Err("empty input or record");
    }
    let mut oriented = Vec::new();
    for seq in seqs {
        if seq.iter().any(|&b| base(b) == 255) {
            if !seq.iter().all(|b| b"ACGTRYSWKMBDHVN".contains(b)) {
                return Err("invalid DNA");
            }
            oriented.extend([Vec::new(), Vec::new()]); // preserve input numbering
        } else {
            let rev = rc(&seq);
            oriented.extend([seq, rev]);
        }
    }
    Ok(oriented)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().collect();
    if args.len() != 4 || (args[1] != "nt" && args[1] != "protein") {
        return Err("usage: pilot nt|protein BASE.fa EXTRAS.fa".into());
    }
    let input = Path::new(&args[2]);
    let output = Path::new(&args[3]);
    let seqs = parse(&fs::read_to_string(input)?)?;
    if output.exists() {
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            let (a, b) = (input.metadata()?, output.metadata()?);
            if a.dev() == b.dev() && a.ino() == b.ino() {
                return Err("refusing to replace input".into());
            }
        }
        #[cfg(not(unix))]
        if input.canonicalize()? == output.canonicalize()? {
            return Err("refusing to replace input".into());
        }
    }
    let mut out = BufWriter::new(File::create(output)?);
    let s = rescue(&seqs, args[1] == "protein", &mut out)?;
    out.flush()?;
    println!("candidates={} aa_candidates={} aa_only={} verified={} aa_verified={} variable_verified={} ambiguous={} duplicates={} added={} aa_added={} nt_capped={} aa_capped={}",
        s.candidates, s.aa_candidates, s.aa_only, s.verified, s.aa_verified, s.variable_verified, s.ambiguous,
        s.duplicates, s.added, s.aa_added, s.nt_capped, s.aa_capped);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(n: usize, mut state: u32) -> Vec<u8> {
        (0..n)
            .map(|_| {
                state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGT"[(state >> 30) as usize]
            })
            .collect()
    }

    // All eight codon families allow any third base. No start codon required.
    fn fixture(step: usize) -> (Vec<u8>, Vec<u8>, Vec<u8>) {
        let mut overlap = Vec::new();
        let choices = dna(40, 53);
        for (i, &base) in dna(40, 31).iter().enumerate() {
            let first = [b"GC", b"CC", b"GG", b"AC", b"GT", b"CG", b"CT", b"TC"];
            let idx = (choices[i] as usize + 3 * i + base as usize) % 8;
            overlap.extend_from_slice(first[idx]);
            overlap.push(base);
        }
        let mut variant = overlap.clone();
        for i in (2..120).step_by(3 * step) {
            variant[i] = if variant[i] == b'A' { b'T' } else { b'A' };
        }
        assert!(overlap
            .chunks_exact(3)
            .map(translate)
            .eq(variant.chunks_exact(3).map(translate)));
        let a = [dna(71, 42), overlap].concat();
        let b = [variant, dna(80, 57)].concat();
        let expected = [&a[..], &b[120..]].concat();
        (a, b, expected)
    }

    fn run(seqs: &[&[u8]], protein: bool) -> (Stats, Vec<u8>) {
        let oriented: Vec<_> = seqs.iter().flat_map(|s| [s.to_vec(), rc(s)]).collect();
        let mut out = Vec::new();
        let stats = rescue(&oriented, protein, &mut out).unwrap();
        (stats, out)
    }

    #[test]
    fn synonymous_rescue_and_reverse_strands() {
        let (a, b, expected) = fixture(5);
        assert!(!a.windows(SPAN).any(|k| b.windows(SPAN).any(|t| t == k)));
        for left in [a.clone(), rc(&a)] {
            for right in [b.clone(), rc(&b)] {
                let (control, out) = run(&[&left, &right], false);
                assert_eq!(control.candidates, 0);
                assert!(out.is_empty());
                let (s, out) = run(&[&left, &right], true);
                assert_eq!(
                    (s.aa_only, s.aa_verified, s.aa_added, s.added),
                    (1, 1, 1, 1)
                );
                assert_eq!(out.split(|&c| c == b'\n').nth(1).unwrap(), expected);
                assert!(String::from_utf8(out).unwrap().contains("mm=8 via=aa"));
            }
        }
        // The first parent supplies all overlap bases, also in reverse.
        let (_, out) = run(&[&b, &a], true);
        assert_eq!(
            out.split(|&c| c == b'\n').nth(1).unwrap(),
            rc(&[&a[..71], &b].concat())
        );
    }

    #[test]
    fn exact_control_and_deduplication() {
        let a = dna(210, 12);
        let b = [&a[90..], &dna(70, 99)].concat();
        let merged = [&a[..], &b[120..]].concat();
        for protein in [false, true] {
            let (s, out) = run(&[&a, &b], protein);
            assert_eq!((s.added, s.aa_added, s.variable_verified), (1, 0, 0));
            assert_eq!(
                out,
                [b">pilot_0_2_120 mm=0 via=nt\n", &merged[..], b"\n"].concat()
            );
            let (s, out) = run(&[&a, &b, &rc(&merged)], protein);
            assert_eq!(s.duplicates, 1);
            assert!(out.is_empty());
        }
    }

    #[test]
    fn reject_peptide_only_and_unrelated() {
        let (a, b, _) = fixture(2);
        let (s, out) = run(&[&a, &b], true);
        assert!(s.aa_only >= 1);
        assert_eq!(s.verified, 0);
        assert!(out.is_empty());
        assert!(run(&[&a, &dna(220, 999)], true).1.is_empty());
    }

    #[test]
    fn two_partners_or_an_extra_translated_competitor() {
        let (a, b, _) = fixture(5);
        let c = [&a[71..], &dna(69, 81)].concat();
        let d = [&a[71..], &dna(60, 119)].concat();
        for protein in [false, true] {
            let (s, out) = run(&[&a, &c, &rc(&d)], protein);
            assert_eq!(s.ambiguous, 2);
            assert!(out.is_empty());
        }
        assert_eq!(run(&[&a, &c, &b], false).0.added, 1);
        let (s, out) = run(&[&a, &c, &b], true);
        assert_eq!((s.aa_verified, s.ambiguous), (1, 2));
        assert!(out.is_empty());
    }

    #[test]
    fn thresholds_and_edge_support() {
        let a = dna(250, 23);
        for n in [89, 90, 180, 181] {
            let b = [&a[250 - n..], &dna(45, 77)].concat();
            assert_eq!(verify(&a, &b, n).is_some(), n == 90 || n == 180);
            assert!(verify(&a, &b[..b.len() - 1], n).is_none());
        }
        let mut b = [&a[150..], &dna(50, 86)].concat();
        for i in 0..9 {
            b[10 * i] = b"AGTC"[base(b[10 * i]) as usize];
            assert_eq!(verify(&a, &b, 100).is_some(), i < 8);
        }
        let mut b = [&a[150..], &dna(50, 86)].concat();
        for i in 0..3 {
            b[i] = b"AGTC"[base(b[i]) as usize];
        }
        assert!(verify(&a, &b, 100).is_none());
        assert!(verify(&[b'T'; 200], &[b'T'; 200], 120).is_none());
    }

    #[test]
    fn stops_ambiguity_and_sampling() {
        assert_eq!(translate(b"ATG"), b'M' - b'A');
        for codon in [b"TAG", b"TAA", b"TGA", b"TAN"] {
            let dna = [b"GCC".repeat(8), codon.to_vec(), b"GCC".repeat(8)].concat();
            syncmers::<9, 3, 5>(dna.chunks_exact(3).map(translate), |_, _| panic!());
        }
        let mut pos = Vec::new();
        let codes: Vec<_> = dna(450, 37).chunks_exact(3).map(translate).collect();
        syncmers::<9, 3, 5>(codes.iter().copied(), |i, _| pos.push(i));
        let expected: Vec<_> = codes
            .windows(9)
            .enumerate()
            .filter_map(|(i, w)| {
                if w.contains(&255) {
                    return None;
                }
                let ranks: Vec<_> = w
                    .windows(3)
                    .map(|s| {
                        s.iter()
                            .fold(0u64, |u, &v| (u << 5) + v as u64)
                            .wrapping_mul(0x9e3779b97f4a7c15)
                    })
                    .collect();
                (ranks[0].min(ranks[6]) == *ranks.iter().min().unwrap()).then_some(i)
            })
            .collect();
        assert!(!expected.is_empty() && expected.len() < codes.len() / 2);
        assert_eq!(pos, expected);
        let input = parse(">a\ntC\nAg\n>b b\nACNRT").unwrap();
        assert_eq!(input, [b"TCAG".to_vec(), b"CTGA".to_vec(), vec![], vec![]]);
        for bad in ["A", ">a\n", ">a\nAC\n>a\nTT", ">a\nA#"] {
            assert!(parse(bad).is_err());
        }
    }

    #[test]
    fn cap_repeats_before_pairing() {
        let seqs = vec![dna(250, 2); CAP + 1];
        for aa in [false, true] {
            let (pairs, capped) = candidates(&seqs, aa);
            assert!(capped > 0 && pairs.is_empty());
        }
    }
}
