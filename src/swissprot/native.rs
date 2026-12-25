//! In-memory translated search. Build one immutable protein index for all
//! inputs. Only the ungapped shortlist goes through affine Smith-Waterman.
use std::io::{BufWriter, Write};
use std::path::Path;
use std::sync::Mutex;
use std::thread;

use anyhow::{ensure, Context, Result};
use mintx_v3::genetic_code::GeneticCode;

use super::{
    for_each_fasta_record, sanitize_tsv_text, translated_frame, AnnotationInput, FastaRecord,
    FRAMES,
};

pub(super) fn search(
    inputs: &[AnnotationInput],
    fasta: &Path,
    code: GeneticCode,
    threads: usize,
) -> Result<()> {
    let db = Database::load(fasta)?;
    let available = thread::available_parallelism().map_or(1, usize::from);
    let budget = if threads == 0 {
        available
    } else {
        threads.min(available)
    };
    for input in inputs {
        let mut queries = Vec::new();
        for_each_fasta_record(&input.query_fasta, |record| {
            queries.push((record, Vec::new()));
            Ok(())
        })?;
        // Workers claim independent records. Store hits in the original slots
        // so scheduling cannot change the order of queries or tied subjects.
        let workers = budget.min(queries.len());
        let jobs = Mutex::new(queries.iter_mut());
        thread::scope(|scope| -> Result<()> {
            for _ in 0..workers {
                thread::Builder::new().spawn_scoped(scope, || {
                    let mut scratch = Scratch::new();
                    loop {
                        let Some((query, hits)) = jobs.lock().unwrap().next() else {
                            break;
                        };
                        *hits = scratch.search(&db, query, code);
                    }
                })?;
            }
            Ok(())
        })?;

        let path = &input.evidence_path;
        let dir = path
            .parent()
            .filter(|p| !p.as_os_str().is_empty())
            .unwrap_or(Path::new("."));
        std::fs::create_dir_all(dir)?;
        let mut file = tempfile::NamedTempFile::new_in(dir)?;
        let mut out = BufWriter::new(file.as_file_mut());
        for (query, hits) in queries {
            for hit in hits {
                hit.write(&mut out, &query, &db)?;
            }
        }
        out.flush()?;
        drop(out);
        file.persist(path)
            .with_context(|| format!("writing {}", path.display()))?;
    }
    Ok(())
}

// BLOSUM62 in ARNDCQEGHILKMFPSTWYVBZX* order. Unknown codons are X.
// Neither ambiguities nor stops are seed letters.
const X: u8 = 22;
const END: u8 = 24;
const ENCODE: [u8; 256] = {
    let mut table = [X; 256];
    let mut i = 0;
    while i < 24 {
        table[b"ARNDCQEGHILKMFPSTWYVBZX*"[i] as usize] = i as u8;
        i += 1;
    }
    table
};

#[rustfmt::skip]
const BLOSUM62: [[i8; 24]; 24] = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0,-2,-1, 0,-4],
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3,-1, 0,-1,-4],
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3, 3, 0,-1,-4],
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3, 4, 1,-1,-4],
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1,-3,-3,-2,-4],
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2, 0, 3,-1,-4],
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4],
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3,-1,-2,-1,-4],
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3, 0, 0,-1,-4],
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3,-3,-3,-1,-4],
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1,-4,-3,-1,-4],
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2, 0, 1,-1,-4],
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1,-3,-1,-1,-4],
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1,-3,-3,-1,-4],
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2,-2,-1,-2,-4],
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2, 0, 0, 0,-4],
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0,-1,-1, 0,-4],
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3,-4,-3,-2,-4],
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1,-3,-2,-1,-4],
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4,-3,-2,-1,-4],
    [-2,-1, 3, 4,-3, 0, 1,-1, 0,-3,-4, 0,-3,-3,-2, 0,-1,-4,-3,-3, 4, 1,-1,-4],
    [-1, 0, 0, 1,-3, 3, 4,-2, 0,-3,-3, 1,-1,-3,-1, 0,-1,-3,-2,-2, 1, 4,-1,-4],
    [ 0,-1,-1,-1,-2,-1,-1,-1,-1,-1,-1,-1,-1,-1,-2, 0, 0,-2,-1,-1,-1,-1,-1,-4],
    [-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4,-4, 1],
];

#[inline]
fn score(a: u8, b: u8) -> i32 {
    i32::from(BLOSUM62[a as usize][b as usize])
}

// Spaced seed 110110101. Conservative pairs RK, NQ, DE, IV, LM, FY
// and ST share a letter. A dense directory avoids hashing each posting.
const SPAN: usize = 9;
const WORDS: usize = 13usize.pow(6);
const MAX_POSTINGS: usize = 1024;
const GROUP: [usize; 20] = [
    0, 1, 2, 3, 4, 2, 3, 5, 6, 7, 8, 1, 8, 9, 10, 11, 11, 12, 9, 7,
];

#[inline]
fn key(word: &[u8]) -> usize {
    let mut key = 0;
    // Put the center last so all its variants are contiguous.
    for i in [0, 1, 3, 6, 8, 4] {
        key = key * 13 + GROUP[word[i] as usize];
    }
    key
}

struct Protein {
    id: String,
    title: String,
    start: usize,
    end: usize,
}

struct Database {
    proteins: Vec<Protein>,
    residues: Vec<u8>,
    offsets: Vec<u32>,
    positions: Vec<u32>,
}

impl Database {
    fn load(fasta: &Path) -> Result<Self> {
        let mut proteins = Vec::new();
        let mut residues = Vec::new();
        for_each_fasta_record(fasta, |record| {
            let start = residues.len();
            residues.extend(record.seq.iter().map(|&aa| ENCODE[aa as usize]));
            proteins.push(Protein {
                id: record.id,
                title: record.title,
                start,
                end: residues.len(),
            });
            // Separators also stop ungapped extension at record boundaries.
            residues.push(END);
            ensure!(
                residues.len() <= u32::MAX as usize,
                "native Swiss-Prot index exceeds 32-bit positions"
            );
            Ok(())
        })?;
        ensure!(
            !proteins.is_empty(),
            "no protein records in {}",
            fasta.display()
        );

        // Count, prefix sum, then fill contiguous lists of 4-byte positions.
        // Keep only a bounded prefix even for pathological repeated words.
        let mut offsets = vec![0u32; WORDS + 1];
        let words = || {
            residues
                .windows(SPAN)
                .enumerate()
                .filter(|(_, w)| w.iter().all(|&a| a < 20))
                .map(|(pos, w)| (pos as u32, key(w)))
        };
        for (_, k) in words() {
            offsets[k + 1] += 1;
        }
        for k in 0..WORDS {
            offsets[k + 1] = offsets[k] + offsets[k + 1].min(MAX_POSTINGS as u32);
        }
        let mut positions = vec![0; offsets[WORDS] as usize];
        let mut next = offsets.clone();
        for (pos, k) in words() {
            if next[k] < offsets[k + 1] {
                positions[next[k] as usize] = pos;
                next[k] += 1;
            }
        }
        Ok(Self {
            proteins,
            residues,
            offsets,
            positions,
        })
    }

    fn postings(&self, word: &[u8], sensitive: bool) -> &[u32] {
        let k = key(word);
        if sensitive {
            // Also try the five-letter shape 110100101 in longer open
            // reading frames, unless the broader list would be too costly.
            let first = k - k % 13;
            let start = self.offsets[first] as usize;
            let end = self.offsets[first + 13] as usize;
            if end - start <= 1536 {
                return &self.positions[start..end];
            }
        }
        &self.positions[self.offsets[k] as usize..self.offsets[k + 1] as usize]
    }
}

// Soft-mask compositionally biased windows and recurring exact peptides.
// This also catches tandem repeats with a diverse amino acid alphabet.
// Keep the original residues for alignment and identity calculations.
fn low_complexity(query: &[u8]) -> Vec<bool> {
    let mut mask = vec![false; query.len()];
    let mut counts = [0usize; 24];
    let mut pairs = 0;
    const WINDOW: usize = 16;
    for (i, &aa) in query.iter().enumerate() {
        if i >= WINDOW && query[i - WINDOW] < 20 {
            let count = &mut counts[query[i - WINDOW] as usize];
            *count -= 1;
            pairs -= *count;
        }
        if aa < 20 {
            pairs += counts[aa as usize];
            counts[aa as usize] += 1;
        }
        if i + 1 >= WINDOW && pairs >= 24 {
            mask[i + 1 - WINDOW..=i].fill(true);
        }
    }
    let mut seen = super::U64HashMap::<(usize, usize)>::default();
    for (i, word) in query.windows(8).enumerate() {
        let key = u64::from_le_bytes(word.try_into().unwrap());
        let (first, second) = seen.entry(key).or_insert((usize::MAX, usize::MAX));
        if *first != usize::MAX && i - *first <= 128 {
            for start in [*first, *second, i] {
                mask[start..start + 8].fill(true);
            }
        }
        (*first, *second) = (*second, i);
    }
    mask
}

fn seeds(query: &[u8]) -> impl Iterator<Item = (usize, &[u8], bool)> {
    let mut offset = 0;
    query.split(|&aa| aa >= 20).flat_map(move |run| {
        let start = offset;
        offset += run.len() + 1;
        run.windows(SPAN)
            .enumerate()
            .map(move |(i, word)| (start + i, word, run.len() >= 60))
    })
}

// NCBI blast_stat.c, BLOSUM62, cost 11 + gap length (line 268):
// https://trace.ncbi.nlm.nih.gov/IEB/ToolBox/CPP_DOC/doxyhtml/blast__stat_8c_source.html
// B = (lambda*S - ln K) / ln 2, E = m*n*2^(-B). Approximate m by
// the total translated length across all six frames, n by database residues.
// Use the score after composition adjustment, without a finite-size correction.
// Counting all frames and ignoring edge losses is conservative.
const LAMBDA: f64 = 0.267;
const K: f64 = 0.041;
const MAX_E: f64 = 1e-5;

struct SearchSpace(f64);

impl SearchSpace {
    fn significance(&self, raw: i32) -> (f64, f64) {
        let bits = (LAMBDA * f64::from(raw) - K.ln()) / std::f64::consts::LN_2;
        (bits, (self.0.ln() - bits * std::f64::consts::LN_2).exp())
    }

    fn minimum_score(&self) -> i32 {
        ((K * self.0 / MAX_E).ln() / LAMBDA).ceil() as i32
    }
}

// Robinson & Robinson (1991) background frequencies in BLOSUM62 order.
// The positive ungapped root for this background is about 0.3176, distinct
// from the gapped lambda used to convert scores to bits above.
const BACKGROUND: [f64; 20] = [
    0.07805, 0.05129, 0.04487, 0.05364, 0.01925, 0.04264, 0.06295, 0.07377, 0.02199, 0.05142,
    0.09019, 0.05744, 0.02243, 0.03856, 0.05203, 0.07120, 0.05841, 0.01330, 0.03216, 0.06441,
];
const UNGAPPED_LAMBDA: f64 = 0.3176;

fn composition(span: &[u8]) -> ([f64; 20], bool) {
    let mut counts = [0.0; 20];
    for &aa in span {
        // Ambiguities and stops still contribute their original alignment scores.
        if aa < 20 {
            counts[aa as usize] += 1.0;
        }
    }
    // Smooth with one background observation per amino acid on average.
    // Short homologues share sampling noise, so also use the smoothed
    // frequencies p for the likelihood ratio G = 2 N sum p_i ln(p_i / b_i).
    // The chi-square(19) 95th percentile is a heuristic guard for ordinary
    // variation, especially with sparse counts. It gives no hit P-value.
    const PRIOR: f64 = 20.0;
    let total = counts.iter().sum::<f64>() + PRIOR;
    let mut divergence = 0.0;
    for (p, b) in counts.iter_mut().zip(BACKGROUND) {
        *p = (*p + PRIOR * b) / total;
        divergence += *p * (*p / b).ln();
    }
    (counts, 2.0 * total * divergence > 30.14)
}

// Inspired by Schäffer et al. (2001), doi:10.1093/nar/29.14.2994, and
// https://blast.ncbi.nlm.nih.gov/doc/blast-topics/blastsearchparams.html
// This is a one-pass approximation on the two aligned spans. Return (r, d)
// for S' = r S - d per residue pair. We rescore the existing path without
// reoptimizing it or fitting new gapped statistics.
fn composition_adjustment(query: &[u8], subject: &[u8]) -> (f64, f64) {
    let (p, query_biased) = composition(query);
    let (q, subject_biased) = composition(subject);
    if !query_biased && !subject_biased {
        return (1.0, 0.0);
    }

    // Under independent draws, P(S = s) = sum_{B_ij = s} p_i q_j.
    // Bin once by BLOSUM62 score (-4..11) for the root search.
    let mut prob = [0.0; 16];
    for (row, pi) in BLOSUM62.iter().zip(p) {
        for (&s, qj) in row.iter().zip(q) {
            prob[(s + 4) as usize] += pi * qj;
        }
    }
    // M(lambda) = E[exp(lambda S)]. With x = exp(lambda), evaluate
    // x^4 M(lambda) as a polynomial to account for the -4 bin offset.
    let moment = |x: f64| prob.iter().rev().fold(0.0, |acc, p| acc * x + p) / x.powi(4);
    let mut hi = UNGAPPED_LAMBDA.exp();
    if moment(hi) <= 1.0 {
        return (1.0, 0.0); // Never boost a score for dissimilar compositions.
    }

    // Usually r = lambda_pair / lambda_background, where M(lambda_pair) = 1.
    // For very biased spans the root can approach zero or disappear. Keep
    // half the substitution contrast (a heuristic) and subtract the log
    // moment per pair instead. This still gives E[exp(lambda_bg S')] = 1,
    // with a nonnegative penalty even when the original mean is positive.
    let mut lo = hi.sqrt();
    let half = moment(lo);
    if half >= 1.0 {
        return (0.5, half.ln() / UNGAPPED_LAMBDA);
    }

    // Convexity in lambda gives one crossing within this bracket.
    for _ in 0..24 {
        let mid = (lo + hi) * 0.5;
        if moment(mid) > 1.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    (lo.ln() / UNGAPPED_LAMBDA, 0.0)
}

// Direct-mapped cache of 16-residue diagonal bins. Keep the full diagonal
// for verification so collisions can only evict support, never create it.
const DIAGONAL_BINS: usize = 1 << 17;
const SHORTLIST: usize = 32;
const TARGETS: usize = 5;

// The slot already identifies bits 4..21 of the diagonal. Reuse those bits
// in the tag for a coverage flag and a nonzero frame number. Keep the other
// bits, including the sign, even for queries longer than a u32.
const BIN_MASK: usize = (DIAGONAL_BINS - 1) << 4;
const COVERED: usize = 1 << 4;
const FRAME_STEP: usize = 2 * COVERED;

struct Diagonals {
    tags: Vec<usize>,
    covered: Vec<usize>,
    epoch: usize,
}

#[derive(Debug, PartialEq, Eq)]
enum Support {
    Covered,
    Paired,
    Isolated,
}

impl Diagonals {
    fn new() -> Self {
        Self {
            tags: vec![0; DIAGONAL_BINS],
            covered: vec![0; DIAGONAL_BINS],
            epoch: 0,
        }
    }

    fn next_frame(&mut self) {
        self.epoch += FRAME_STEP;
        if self.epoch > BIN_MASK {
            self.tags.fill(0);
            self.epoch = FRAME_STEP;
        }
    }

    #[inline]
    fn visit(&mut self, q: usize, s: usize) -> Support {
        let delta = s.wrapping_sub(q);
        let slot = (delta & BIN_MASK) >> 4;
        let tag = (delta & !BIN_MASK) | self.epoch;
        let previous = self.tags[slot];
        if previous == (tag | COVERED) && q < self.covered[slot] {
            return Support::Covered;
        }
        // Even rejected seeds replace the previous vote. After stripping
        // the flag, distinct frames or high bits differ by at least 32-15,
        // so only shifts within this same bin and frame can pass.
        self.tags[slot] = tag;
        if (previous & !COVERED).abs_diff(tag) <= 8 {
            Support::Paired
        } else {
            Support::Isolated
        }
    }

    #[inline]
    fn cover(&mut self, q: usize, s: usize, end: usize) {
        let slot = (s.wrapping_sub(q) & BIN_MASK) >> 4;
        self.tags[slot] |= COVERED;
        self.covered[slot] = end;
    }
}

struct Candidate {
    subject: usize,
    frame: usize,
    q: usize,
    s: usize,
    score: i32,
}

struct Scratch {
    diagonals: Diagonals,
    trace: Vec<u8>,
}

impl Scratch {
    fn new() -> Self {
        Self {
            diagonals: Diagonals::new(),
            trace: Vec::new(),
        }
    }

    fn search(&mut self, db: &Database, record: &FastaRecord, code: GeneticCode) -> Vec<Hit> {
        let frames = FRAMES.map(|frame| {
            let aa: Vec<_> = translated_frame(&record.seq, code, frame)
                .map(|a| a.map_or(X, |c| ENCODE[c as usize]))
                .collect();
            let mask = low_complexity(&aa);
            (aa, mask)
        });
        let length: usize = frames.iter().map(|(q, _)| q.len()).sum();
        let space = SearchSpace(length as f64 * (db.residues.len() - db.proteins.len()) as f64);
        let minimum = space.minimum_score();
        let mut candidates = Vec::with_capacity(SHORTLIST + 1);
        for (frame, (query, mask)) in frames.iter().enumerate() {
            self.scan(db, query, mask, frame, minimum, &mut candidates);
        }

        let mut hits = Vec::new();
        for candidate in candidates {
            let protein = &db.proteins[candidate.subject];
            let (query, mask) = &frames[candidate.frame];
            let subject = &db.residues[protein.start..protein.end];
            let aln = align(
                query,
                mask,
                subject,
                candidate.q,
                candidate.s,
                &mut self.trace,
            );
            // Don't let a masked repeat alone lift a chance seed above threshold.
            if aln.score < minimum || aln.score - aln.masked_score < minimum.min(60) {
                continue;
            }
            let (bits, evalue) = space.significance(aln.adjusted_score(query, subject));
            if evalue <= MAX_E {
                hits.push(Hit {
                    subject: candidate.subject,
                    frame: FRAMES[candidate.frame],
                    aln,
                    bits,
                    evalue,
                });
            }
        }
        hits.sort_by(|a, b| {
            b.bits
                .total_cmp(&a.bits)
                .then_with(|| db.proteins[a.subject].id.cmp(&db.proteins[b.subject].id))
                .then_with(|| a.subject.cmp(&b.subject))
                .then_with(|| a.frame.cmp(&b.frame))
        });
        let mut seen = std::collections::HashSet::new();
        hits.retain(|h| seen.insert(&db.proteins[h.subject].id));
        hits.truncate(TARGETS);
        hits
    }

    fn scan(
        &mut self,
        db: &Database,
        query: &[u8],
        mask: &[bool],
        frame: usize,
        minimum: i32,
        best: &mut Vec<Candidate>,
    ) {
        self.diagonals.next_frame();
        for (q, word, sensitive) in seeds(query) {
            if mask[q..q + SPAN].contains(&true) {
                continue;
            }
            // Short repeats can fit entirely inside one masking window.
            let letters = word.iter().fold(0u32, |bits, aa| bits | (1 << aa));
            if letters.count_ones() < 4 {
                continue;
            }
            let postings = db.postings(word, sensitive);
            let common = postings.len() > 128;
            let rescue = postings.len() > 16 && (sensitive || !common);
            // Issue independent residue loads together. Only the first eight
            // bytes are needed for support. Consume votes in posting order,
            // including collisions within the batch.
            const BATCH: usize = 32;
            let mut words = [[0; 8]; BATCH];
            for chunk in postings.chunks(BATCH) {
                if rescue {
                    for (&pos, w) in chunk.iter().zip(&mut words) {
                        let start = pos as usize;
                        w.copy_from_slice(&db.residues[start..start + 8]);
                    }
                }
                for (&position, w) in chunk.iter().zip(&words) {
                    let s = position as usize;
                    let support = self.diagonals.visit(q, s);
                    if matches!(support, Support::Covered) {
                        continue;
                    }
                    // Rescue isolated seeds with support at the other positions.
                    // In short stretches require a second hit for common words.
                    if matches!(support, Support::Isolated) && postings.len() > 16 {
                        if !rescue {
                            continue;
                        }
                        let support = score(word[2], w[2])
                            + score(word[4], w[4])
                            + score(word[5], w[5])
                            + score(word[7], w[7]);
                        let required = if common { 6 } else { 4 };
                        if support < required {
                            continue;
                        }
                    }
                    let center = q + SPAN / 2;
                    let anchor = s + SPAN / 2;
                    let (left, _) = extend(
                        query[..center]
                            .iter()
                            .rev()
                            .zip(db.residues[..anchor].iter().rev()),
                    );
                    let (right, span) = extend(query[center..].iter().zip(&db.residues[anchor..]));
                    self.diagonals.cover(q, s, center + span);
                    let raw = left + right;
                    if raw < minimum.min(42)
                        || (best.len() == SHORTLIST && raw < best[SHORTLIST - 1].score)
                    {
                        continue;
                    }
                    let subject = db.proteins.partition_point(|p| p.start <= s) - 1;
                    let candidate = Candidate {
                        subject,
                        frame,
                        q: center,
                        s: anchor - db.proteins[subject].start,
                        score: raw,
                    };
                    insert_candidate(best, candidate, db);
                }
            }
        }
    }
}

fn insert_candidate(best: &mut Vec<Candidate>, candidate: Candidate, db: &Database) {
    if let Some(i) = best
        .iter()
        .position(|c| c.subject == candidate.subject && c.frame == candidate.frame)
    {
        if best[i].score >= candidate.score {
            return;
        }
        best.remove(i);
    }
    let i = best.partition_point(|c| {
        c.score > candidate.score
            || (c.score == candidate.score
                && db.proteins[c.subject].id <= db.proteins[candidate.subject].id)
    });
    best.insert(i, candidate);
    best.truncate(SHORTLIST);
}

// Ungapped X-drop in one direction. Cap work even on a huge exact match.
fn extend<'a>(pairs: impl Iterator<Item = (&'a u8, &'a u8)>) -> (i32, usize) {
    let (mut sum, mut best, mut span) = (0, 0, 0);
    for (i, (&q, &s)) in pairs.take(512).enumerate() {
        if s == END {
            break;
        }
        sum += score(q, s);
        if sum > best {
            best = sum;
            span = i + 1;
        } else if best - sum >= 18 {
            break;
        }
    }
    (best, span)
}

#[derive(Default, Debug)]
struct Alignment {
    score: i32,
    masked_score: i32,
    length: usize,
    identities: usize,
    mismatches: usize,
    gap_opens: usize,
    // Half-open amino acid coordinates in the original frame and protein.
    q_start: usize,
    q_end: usize,
    s_start: usize,
    s_end: usize,
}

impl Alignment {
    fn adjusted_score(&self, query: &[u8], subject: &[u8]) -> i32 {
        let (scale, penalty) = composition_adjustment(
            &query[self.q_start..self.q_end],
            &subject[self.s_start..self.s_end],
        );
        // Recover the substitution sum, adjust it once and round down.
        // Each gap column still pays EXTEND, including the first of each run.
        let pairs = self.identities + self.mismatches;
        let gap_letters = self.length - pairs;
        let cost = OPEN * self.gap_opens as i32 + EXTEND * gap_letters as i32;
        let adjusted = f64::from(self.score + cost) * scale - pairs as f64 * penalty;
        adjusted.floor() as i32 - cost
    }
}

const RADIUS: usize = 48;
const WIDTH: usize = 2 * RADIUS + 1;
const REACH: usize = 4096;
const OPEN: i32 = 11;
const EXTEND: i32 = 1;
const PAIR: u8 = 1;
const UP: u8 = 2;
const LEFT: u8 = 3;
const POSITIVE: u8 = 4;
const CONTINUE_UP: u8 = 8;
const CONTINUE_LEFT: u8 = 16;

// One rolling score row and one byte of traceback per visited band cell.
// At column k the old row holds the diagonal predecessor, k+1 the cell
// above, and the updated k-1 the cell to the left.
fn align(
    query: &[u8],
    mask: &[bool],
    subject: &[u8],
    q: usize,
    s: usize,
    trace: &mut Vec<u8>,
) -> Alignment {
    let lo = q.saturating_sub(REACH.min(s + RADIUS));
    let hi = query.len().min(q + REACH.min(subject.len() - s + RADIUS));
    let mut row = [(0i32, 0i32); WIDTH + 1];
    trace.resize((hi - lo) * WIDTH, 0);
    let mut aln = Alignment::default();
    let mut column = 0;
    for (i, &aa) in query.iter().enumerate().take(hi).skip(lo) {
        let first = s as isize + i as isize - q as isize - RADIUS as isize;
        let start = (-first).max(0) as usize;
        let end = (subject.len() as isize - first).min(WIDTH as isize) as usize;
        let dirs = &mut trace[(i - lo) * WIDTH..][..WIDTH];
        let (mut previous, mut horizontal) = (0i32, 0i32);
        for k in start..end {
            let j = (first + k as isize) as usize;
            let pair = row[k].0 + score(aa, subject[j]);
            let (above, gap) = row[k + 1];
            let vertical = gap.max(above - OPEN) - EXTEND;
            let continue_left = horizontal > previous - OPEN;
            horizontal = horizontal.max(previous - OPEN) - EXTEND;
            let h = 0.max(pair).max(vertical).max(horizontal);
            // Record comparisons without branching on the winning direction
            // in every cell. Resolve ties only along the traceback path.
            dirs[k] = u8::from(h == pair)
                | (u8::from(h == vertical) * UP)
                | (u8::from(h > 0) * POSITIVE)
                | (u8::from(gap > above - OPEN) * CONTINUE_UP)
                | (u8::from(continue_left) * CONTINUE_LEFT);
            row[k] = (h, vertical);
            previous = h;
            if h > aln.score {
                aln.score = h;
                aln.q_end = i + 1;
                aln.s_end = j + 1;
                column = k;
            }
        }
    }

    let (mut i, mut j) = (aln.q_end, aln.s_end);
    let mut state = 0;
    while i > lo && j > 0 {
        let flags = trace[(i - 1 - lo) * WIDTH + column];
        if state == 0 {
            if flags & POSITIVE == 0 {
                break;
            }
            state = if flags & PAIR != 0 {
                PAIR
            } else if flags & UP != 0 {
                UP
            } else {
                LEFT
            };
        }
        match state {
            PAIR => {
                i -= 1;
                j -= 1;
                if query[i] == subject[j] && query[i] < 20 {
                    aln.identities += 1;
                } else {
                    aln.mismatches += 1;
                }
                if mask[i] {
                    aln.masked_score += score(query[i], subject[j]).max(0);
                }
                state = 0;
            }
            UP | LEFT => {
                let continuation = if state == UP {
                    i -= 1;
                    column += 1;
                    CONTINUE_UP
                } else {
                    j -= 1;
                    column -= 1;
                    CONTINUE_LEFT
                };
                if flags & continuation == 0 {
                    aln.gap_opens += 1;
                    state = 0;
                }
            }
            _ => break,
        }
        aln.length += 1;
    }
    aln.q_start = i;
    aln.s_start = j;
    aln
}

struct Hit {
    subject: usize,
    frame: i8,
    aln: Alignment,
    bits: f64,
    evalue: f64,
}

impl Hit {
    fn write(&self, out: &mut impl Write, query: &FastaRecord, db: &Database) -> Result<()> {
        let a = &self.aln;
        let subject = &db.proteins[self.subject];
        let offset = usize::from(self.frame.unsigned_abs()) - 1;
        let left = offset + 3 * a.q_start;
        let right = offset + 3 * a.q_end;
        let (start, end) = if self.frame > 0 {
            (left + 1, right)
        } else {
            (query.seq.len() - left, query.seq.len() - right + 1)
        };
        writeln!(
            out,
            "{}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.6e}\t{:.6}\t{}\t{}",
            query.id,
            subject.id,
            100.0 * a.identities as f64 / a.length as f64,
            a.length,
            a.mismatches,
            a.gap_opens,
            start,
            end,
            a.s_start + 1,
            a.s_end,
            self.evalue,
            self.bits,
            self.frame,
            sanitize_tsv_text(&subject.title)
        )?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn encode(peptide: &[u8]) -> Vec<u8> {
        peptide.iter().map(|&aa| ENCODE[aa as usize]).collect()
    }

    #[test]
    fn diagonal_votes_preserve_bin_boundaries_and_full_signed_distances() {
        let mut d = Diagonals::new();
        let stride = 16 * DIAGONAL_BINS;
        let q = stride + 32;
        // Compare to full signed diagonals, including distinct diagonals
        // mapped to the same slot and shifts on either side of eight.
        for base in [0, stride, q - 16, q, q + stride, u32::MAX as usize - 15] {
            for a in 0..16 {
                for b in 0..16 {
                    d.next_frame();
                    let s = base + a;
                    assert_eq!(d.visit(q, s), Support::Isolated);
                    d.cover(q, s, q + 5);
                    let next = base + b;
                    let expected = match s.abs_diff(next) {
                        0 => Support::Covered,
                        1..=8 => Support::Paired,
                        _ => Support::Isolated,
                    };
                    assert_eq!(d.visit(q, next), expected);
                }
            }
        }

        d.next_frame();
        assert_eq!(d.visit(0, 15), Support::Isolated);
        assert_eq!(d.visit(0, 16), Support::Isolated);
        d.cover(0, 16, 100);
        assert_eq!(d.visit(0, 16 + stride), Support::Isolated);
        assert_eq!(d.visit(1, 17), Support::Isolated);
        assert_eq!(d.visit(2, 18), Support::Paired);
    }

    #[test]
    fn covered_ranges_are_half_open_and_do_not_survive_frame_wrap() {
        let mut d = Diagonals::new();
        d.next_frame();
        assert_eq!(d.visit(16, 0), Support::Isolated);
        d.cover(16, 0, 40);
        assert_eq!(d.visit(39, 23), Support::Covered);
        assert_eq!(d.visit(40, 24), Support::Paired);
        d.cover(40, 24, 60);
        for _ in 0..u16::MAX {
            d.next_frame();
        }
        assert_eq!(d.visit(16, 0), Support::Isolated);
    }

    #[test]
    fn traceback_stops_at_zero_and_prefers_a_pair_to_an_equally_good_gap() {
        // A/C scores zero. Either central A can be skipped for the same
        // score, but taking the pair first in traceback aligns the masked A.
        let q = encode(b"AWWWAAWWW");
        let s = encode(b"CWWWAWWW");
        let mut mask = vec![false; q.len()];
        mask[5] = true;
        let a = align(&q, &mask, &s, 4, 4, &mut Vec::new());
        assert_eq!((a.score, a.masked_score, a.gap_opens), (58, 4, 1));
        assert_eq!((a.q_start, a.q_end, a.s_start, a.s_end), (1, 9, 1, 8));
    }

    #[test]
    fn traceback_follows_affine_gaps_in_both_directions() {
        let q = encode(b"ACDEFGHIKGGGLMNPQRSTVWYACDEFGHIK");
        let s = encode(b"ACDEFGHIKLMNPQRSTVWYAAAACDEFGHIK");
        let a = align(&q, &low_complexity(&q), &s, 12, 9, &mut Vec::new());
        assert_eq!(a.score, 116 + 53 - 2 * (11 + 3));
        assert_eq!(
            (a.identities, a.mismatches, a.gap_opens, a.length),
            (29, 0, 2, 35)
        );
        assert_eq!((a.q_start, a.q_end, a.s_start, a.s_end), (0, 32, 0, 32));
    }

    #[test]
    fn long_ambiguous_flanks_preserve_offsets_and_bound_trace_storage() {
        let mut q = vec![X; 100_000];
        let mut s = vec![X; 150_000];
        let core = encode(b"ACDEFGHIKLMNPQRSTVWY");
        q[80_000..80_020].copy_from_slice(&core);
        s[130_000..130_020].copy_from_slice(&core);
        let mask = low_complexity(&q);
        assert!(!mask[80_000..80_020].contains(&true));
        let mut trace = Vec::new();
        let a = align(&q, &mask, &s, 80_005, 130_005, &mut trace);
        assert_eq!(a.score, 116);
        assert_eq!((a.q_start, a.q_end), (80_000, 80_020));
        assert_eq!((a.s_start, a.s_end), (130_000, 130_020));
        assert!(trace.len() <= WIDTH * 2 * REACH);
    }

    #[test]
    fn score_threshold_scales_with_the_entire_database() {
        let small = SearchSpace(116.0 * 20.0);
        let large = SearchSpace(116.0 * 200_000_000.0);
        assert!(small.significance(90).1 < MAX_E);
        assert!(large.significance(90).1 > MAX_E);
        for space in [small, large] {
            let cutoff = space.minimum_score();
            assert!(space.significance(cutoff - 1).1 > MAX_E);
            assert!(space.significance(cutoff).1 <= MAX_E);
        }
    }

    #[test]
    fn composition_adjustment_normalizes_biased_scores_without_boosting_them() {
        let moderate = encode(b"ILVFATGSDRKE").repeat(20);
        let extreme = encode(b"IV").repeat(100);
        // Dissimilar biases have a root above background. Ambiguities and
        // stops supply no evidence about canonical amino acid frequencies.
        assert_eq!(
            composition_adjustment(&extreme, &encode(b"DE").repeat(100)),
            (1.0, 0.0)
        );
        assert_eq!(composition_adjustment(&encode(b"X*BZ"), &[]), (1.0, 0.0));

        for span in [&moderate, &extreme] {
            let (scale, penalty) = composition_adjustment(span, span);
            if span == &moderate {
                assert!((0.5..1.0).contains(&scale) && penalty == 0.0);
            } else {
                // Positive mean under independent draws, no positive root.
                assert!(scale == 0.5 && penalty > 0.0);
            }
            // Check the defining equation directly, independently of the
            // histogram, change of variable and root search.
            let (p, _) = composition(span);
            let mut moment = 0.0;
            for (i, pi) in p.iter().enumerate() {
                for (j, pj) in p.iter().enumerate() {
                    let adjusted = scale * f64::from(BLOSUM62[i][j]) - penalty;
                    moment += pi * pj * (UNGAPPED_LAMBDA * adjusted).exp();
                }
            }
            assert!((moment - 1.0).abs() < 1e-7);
        }
    }
}
