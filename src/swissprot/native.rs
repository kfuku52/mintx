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

mod alignment;
mod index;
mod ungapped;

use alignment::{align, Trace};
use index::build_index;
use ungapped::{extend, rescue_scores, BATCH};

pub(super) fn search(
    inputs: &[AnnotationInput],
    fasta: &Path,
    code: GeneticCode,
    threads: usize,
) -> Result<()> {
    let available = thread::available_parallelism().map_or(1, usize::from);
    let budget = if threads == 0 {
        available
    } else {
        threads.min(available)
    };
    let db = Database::load(fasta, budget)?;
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

const X_DROP: i32 = 18;
type ScoreRow = [i8; 256];

// Index a row with a subject byte directly. END costs a full X-drop, so
// extension stops at a separator without a separate test for every pair.
static SCORES: [ScoreRow; 24] = {
    let mut rows = [[-X_DROP as i8; 256]; 24];
    let mut i = 0;
    while i < BLOSUM62.len() {
        let mut j = 0;
        while j < BLOSUM62[i].len() {
            rows[i][j] = BLOSUM62[i][j];
            j += 1;
        }
        i += 1;
    }
    rows
};

// Spaced seed 110110101. Conservative pairs RK, NQ, DE, IV, LM, FY
// and ST share a letter. A dense directory avoids hashing each posting.
const SPAN: usize = 9;
const WORDS: usize = 13usize.pow(6);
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
    fn load(fasta: &Path, budget: usize) -> Result<Self> {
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

        // Each chunk needs a 9.2 MiB count table. Bound scratch space even
        // with many search threads and keep small databases in one chunk.
        let chunk_size = residues.len().div_ceil(budget.min(4)).max(WORDS);
        let (offsets, positions) = build_index(&residues, chunk_size)?;
        Ok(Self {
            proteins,
            residues,
            offsets,
            positions,
        })
    }

    fn sequence(&self, subject: usize) -> &[u8] {
        let protein = &self.proteins[subject];
        &self.residues[protein.start..protein.end]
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
    const WINDOW: usize = 16;
    if let Some(first) = query.first_chunk::<WINDOW>() {
        // At most 120 pairs. Track every byte so ambiguous residues can
        // enter and leave the window without contributing to the score.
        let mut counts = [0u8; 256];
        let mut pairs = 0u8;
        for &aa in first {
            if aa < 20 {
                pairs += counts[aa as usize];
            }
            counts[aa as usize] += 1;
        }
        if pairs >= 24 {
            mask[..WINDOW].fill(true);
        }
        for (i, (&aa, &old)) in query[WINDOW..].iter().zip(query).enumerate() {
            counts[old as usize] -= 1;
            if old < 20 {
                pairs -= counts[old as usize];
            }
            if aa < 20 {
                pairs += counts[aa as usize];
            }
            counts[aa as usize] += 1;
            if pairs >= 24 {
                mask[i + 1..=i + WINDOW].fill(true);
            }
        }
    }

    // Three overlapping 8-mers require at least ten residues. Clear a
    // smaller directory for short frames.
    match query.len() {
        0..=9 => {}
        10..=95 => mask_recurring::<256>(query, &mut mask),
        _ => mask_recurring::<2048>(query, &mut mask),
    }
    mask
}

fn mask_recurring<const BUCKETS: usize>(query: &[u8], mask: &mut [bool]) {
    const RANGE: usize = 128;
    // Bucket links store position + 1 (zero ends the chain). Only the
    // last 128 starts can take part in a repeat with the current start.
    let mut heads = [0usize; BUCKETS];
    let mut next = [0usize; RANGE];
    for (i, word) in query.windows(8).enumerate() {
        let key = u64::from_le_bytes(word.try_into().unwrap());
        let bucket = (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> (64 - BUCKETS.ilog2())) as usize;
        let mut prev = heads[bucket];
        let mut second = 0;
        let oldest = i.saturating_sub(RANGE);
        while prev > oldest {
            let j = prev - 1;
            if &query[j..j + 8] == word {
                if second != 0 {
                    for start in [j, second - 1, i] {
                        mask[start..start + 8].fill(true);
                    }
                    break;
                }
                second = prev;
            }
            prev = next[j % RANGE];
        }
        // Read the link for i - RANGE before reusing its slot.
        next[i % RANGE] = heads[bucket];
        heads[bucket] = i + 1;
    }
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
    trace: Trace,
}

impl Scratch {
    fn new() -> Self {
        Self {
            diagonals: Diagonals::new(),
            trace: Trace::default(),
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
        // Tied candidates can refer to identical sequences under distinct
        // IDs. Share the alignment only within a run with the same anchor
        // and translated frame. Keep each record for ranking and reporting.
        for group in candidates.chunk_by(|a, b| {
            a.score == b.score
                && a.frame == b.frame
                && a.q == b.q
                && a.s == b.s
                && db.sequence(a.subject) == db.sequence(b.subject)
        }) {
            let candidate = &group[0];
            let (query, mask) = &frames[candidate.frame];
            let subject = db.sequence(candidate.subject);
            let aln = align(
                query,
                mask,
                subject,
                candidate.q,
                candidate.s,
                candidate.score,
                &mut self.trace,
            );
            // Don't let a masked repeat alone lift a chance seed above threshold.
            if aln.score < minimum || aln.score - aln.masked_score < minimum.min(60) {
                continue;
            }
            let (bits, evalue) = space.significance(aln.adjusted_score(query, subject));
            if evalue <= MAX_E {
                for c in group {
                    hits.push(Hit {
                        subject: c.subject,
                        frame: FRAMES[c.frame],
                        aln: aln.clone(),
                        bits,
                        evalue,
                    });
                }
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
        // Only rescue reads these buffers. All live lanes are overwritten
        // for every chunk, and rounded-up padding lanes never cast votes.
        let mut scores = [0; BATCH];
        let mut words = [[0; 8]; BATCH];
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
            if postings.is_empty() {
                continue;
            }
            let common = postings.len() > 128;
            let rescue = postings.len() > 16 && (sensitive || !common);
            let required = if common { 6 } else { 4 };
            let rows = [2, 4, 5, 7].map(|i| &SCORES[word[i] as usize]);
            let center = q + SPAN / 2;
            let (before, after) = query.split_at(center);
            // Small lists accept isolated seeds unconditionally. For common
            // words in short runs only a second vote can qualify a seed.
            for chunk in postings.chunks(BATCH) {
                if rescue {
                    // Issue the independent residue loads together, then
                    // score whole vectors. Unused lanes never cast votes.
                    for (&pos, w) in chunk.iter().zip(&mut words) {
                        let start = pos as usize;
                        w.copy_from_slice(&db.residues[start..start + 8]);
                    }
                    let len = chunk.len().next_multiple_of(16);
                    rescue_scores(rows, &words[..len], &mut scores[..len]);
                }
                // Votes and extensions remain in posting order, including
                // collisions between positions in the very same batch.
                for (&position, &support) in chunk.iter().zip(&scores) {
                    let s = position as usize;
                    match self.diagonals.visit(q, s) {
                        Support::Covered => continue,
                        Support::Isolated
                            if postings.len() > 16 && (!rescue || support < required) =>
                        {
                            continue
                        }
                        _ => {}
                    }
                    let anchor = s + SPAN / 2;
                    let (left, _) = extend::<true>(before, &db.residues[..anchor]);
                    let (right, span) = extend::<false>(after, &db.residues[anchor..]);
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

const OPEN: i32 = 11;
const EXTEND: i32 = 1;

#[derive(Default, Debug, Clone)]
#[cfg_attr(test, derive(PartialEq, Eq))]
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
fn encode(peptide: &[u8]) -> Vec<u8> {
    peptide.iter().map(|&aa| ENCODE[aa as usize]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn soft_mask_matches_window_counts_and_exact_repeats_despite_collisions() {
        let mut state = 7u32;
        for n in (0..=17).chain([31, 95, 96, 127, 128, 129, 257, 513]) {
            for period in [1, 3, 8, 19, 63, 64, 65, 513] {
                let mut q = Vec::new();
                for i in 0..n {
                    state = state.wrapping_mul(1664525).wrapping_add(1013904223);
                    let aa = if i >= period {
                        q[i - period]
                    } else {
                        ((state >> 16) % 23) as u8
                    };
                    q.push(aa);
                }
                let mut expected = vec![false; n];
                for (i, word) in q.windows(8).enumerate() {
                    let mut matches = (i.saturating_sub(128)..i)
                        .rev()
                        .filter(|&j| &q[j..j + 8] == word);
                    if let (Some(a), Some(b)) = (matches.next(), matches.next()) {
                        for j in [a, b, i] {
                            expected[j..j + 8].fill(true);
                        }
                    }
                }
                let mut collided = vec![false; n];
                mask_recurring::<2>(&q, &mut collided);
                assert_eq!(collided, expected, "length {n}, period {period}");
                for (i, w) in q.windows(16).enumerate() {
                    let mut pairs = 0;
                    for (j, &aa) in w.iter().enumerate() {
                        if aa < 20 {
                            pairs += w[..j].iter().filter(|&&b| b == aa).count();
                        }
                    }
                    if pairs >= 24 {
                        expected[i..i + 16].fill(true);
                    }
                }
                assert_eq!(low_complexity(&q), expected, "length {n}, period {period}");
            }
        }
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
