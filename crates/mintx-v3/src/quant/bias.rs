//! Matched case-control estimation of capture preferences. Within a target,
//! strand and span, abundance cancels from the odds of two possible starts.
//! Validate both start preferences and their implications for regional coverage.
mod schedule;

use super::{Features, Hit, MemoryLimit, Random};
use anyhow::Result;
use mintx_kmer::encode_base;
use schedule::{Schedule, Windows};

const SAMPLE: usize = 65_536;
const CONTROLS: usize = 4;
const MIN_CASES: usize = 128;
const MIN_LOCI: usize = 32;
const BLOCK: usize = 64;
const BINS: usize = 8;
const UNKNOWN: u8 = u8::MAX;
const GC: usize = 2;
// Two oriented trinucleotides and whole-fragment GC percentage.
const SIZES: [usize; 3] = [64, 64, 101];

#[derive(Clone, Copy, Default, Eq, Ord, PartialEq, PartialOrd)]
pub(super) struct Context(pub(super) [u8; 3]);

fn ends(window: &[u8]) -> [u8; 2] {
    let triplet = |a, b, c| -> Option<u8> {
        Some(16 * encode_base(a)? + 4 * encode_base(b)? + encode_base(c)?)
    };
    let n = window.len();
    [
        triplet(window[0], window[1], window[2]).unwrap_or(UNKNOWN),
        triplet(window[n - 1], window[n - 2], window[n - 3]).map_or(UNKNOWN, |x| 63 - x),
    ]
}

fn gc_count(seq: &[u8]) -> usize {
    seq.iter().filter(|&&b| matches!(b, b'C' | b'G')).count()
}

fn percent(gc: usize, span: usize) -> u8 {
    ((gc * 100 + span / 2) / span) as u8
}

impl Context {
    pub(super) fn at(seq: &[u8], hit: Hit, features: Features<'_>) -> Self {
        let window = &seq[hit.start..hit.start + hit.span];
        let mut codes = [UNKNOWN; 3];
        if features.seq_bias {
            let [a, b] = ends(window);
            (codes[0], codes[1]) = if hit.reverse { (b, a) } else { (a, b) };
        }
        if features.gc_bias {
            codes[GC] = percent(gc_count(window), hit.span);
        }
        Self(codes)
    }
}

pub(super) struct Training<'a> {
    features: Features<'a>,
    sample: Vec<Hit>,
    seen: u64,
    excluded: Vec<bool>,
    pub(super) strands: Vec<[u64; 2]>,
    pub(super) strengths: [f64; 3],
    pub(super) neutral_reason: Option<&'static str>,
    rng: Random,
}

impl<'a> Training<'a> {
    pub(super) fn new(features: Features<'a>, n: usize) -> Self {
        let enabled = features.seq_bias || features.gc_bias;
        Self {
            features,
            sample: Vec::new(),
            seen: 0,
            excluded: vec![false; if enabled { n } else { 0 }],
            strands: vec![[0; 2]; if features.seq_bias { n } else { 0 }],
            strengths: [0.; 3],
            neutral_reason: None,
            rng: Random(42),
        }
    }

    // Uniquely mapped fragments can be confined to an exon or junction.
    // Uniform controls elsewhere on such a target aren't comparable.
    pub(super) fn exclude(&mut self, targets: impl IntoIterator<Item = usize>) {
        if !self.excluded.is_empty() {
            for target in targets {
                self.excluded[target] = true;
            }
        }
    }

    // Called by the ordered consumer only, for a single verified locus.
    pub(super) fn observe(&mut self, hit: Hit) {
        if self.features.seq_bias {
            self.strands[hit.target][usize::from(hit.reverse)] += 1;
        }
        self.seen += 1;
        if self.sample.len() < SAMPLE {
            self.sample.push(hit);
        } else {
            let i = self.rng.below(self.seen) as usize;
            if i < SAMPLE {
                self.sample[i] = hit;
            }
        }
    }

    pub(super) fn fit(
        &mut self,
        targets: &[Vec<u8>],
        assigned: u64,
        hist: &[u64],
        effective: &mut [f64],
        memory: MemoryLimit,
        threads: usize,
    ) -> Result<Weights> {
        let requested = [
            self.features.seq_bias,
            self.features.seq_bias,
            self.features.gc_bias,
        ];
        if !requested.contains(&true) {
            return Ok(Weights::default());
        }
        let sampled = self.sample.len();
        self.sample.retain(|h| !self.excluded[h.target]);
        self.sample.sort_unstable_by_key(|h| (h.target, h.start));
        let mut cases = Vec::with_capacity(self.sample.len());
        for group in self.sample.chunk_by(|a, b| a.target == b.target) {
            let flip = self.rng.below(2) as usize;
            let seq = &targets[group[0].target];
            for &hit in group {
                if let Some(case) = Case::new(seq, hit, flip, self.features, &mut self.rng) {
                    cases.push(case);
                }
            }
        }
        drop(std::mem::take(&mut self.sample));
        memory.check("bias training")?;
        // Placement workers have joined. A capped run keeps the single
        // training workspace used for the memory plan.
        let workers = if memory.bytes().is_none() && cases.len() >= 4096 {
            threads.min(4)
        } else {
            1
        };
        let (support, reason) = validate(&mut cases, requested, &mut self.excluded, workers);
        let active = support.map(|s| s > 0.);
        let state = |i: usize| {
            if active[i] {
                "active"
            } else if requested[i] {
                "neutral"
            } else {
                "off"
            }
        };
        eprintln!(
            "mintx quant: sequence end 1={}, sequence end 2={}, GC={}",
            state(0),
            state(1),
            state(GC)
        );
        if active != requested {
            self.neutral_reason = Some(reason);
            let missing = [
                "--seq-bias (first end)",
                "--seq-bias (second end)",
                "--gc-bias",
            ]
            .into_iter()
            .enumerate()
            .filter_map(|(i, label)| (requested[i] && !active[i]).then_some(label))
            .collect::<Vec<_>>();
            eprintln!(
                "mintx quant: insufficient evidence for {} due to {reason}. Using neutral weights for these factors.",
                missing.join(", ")
            );
        }
        if !active.contains(&true) {
            return Ok(Weights::default());
        }
        let represented = training_strength(self.seen, assigned, cases.len(), sampled);
        let strengths = support.map(|s| s * represented);
        self.strengths = strengths;
        eprintln!(
            "mintx quant: applied bias strengths: sequence end 1={:.6}, sequence end 2={:.6}, GC={:.6}",
            strengths[0], strengths[1], strengths[GC]
        );
        let weights = Model::learn(cases.iter(), active).normalize(&cases, strengths);
        drop(cases);
        weights.adjust(targets, hist, &self.strands, effective, memory, workers)?;
        Ok(weights)
    }
}

// Only called after validation succeeds. Estimate eligibility among all
// unique placements from the fraction of the original reservoir retained.
fn training_strength(seen: u64, assigned: u64, retained: usize, sampled: usize) -> f64 {
    let fraction = (seen as f64 / assigned as f64) * (retained as f64 / sampled as f64);
    // Treat up to 1% incidental exclusions as full representation.
    (fraction / 0.99).min(1.)
}

struct Case {
    fold: usize,
    target: usize,
    start: usize,
    observed: Context,
    controls: [Context; CONTROLS],
    observed_bin: u8,
    control_bins: [u8; CONTROLS],
}

impl Case {
    fn new(
        seq: &[u8],
        hit: Hit,
        flip: usize,
        features: Features<'_>,
        rng: &mut Random,
    ) -> Option<Self> {
        let starts = seq.len() + 1 - hit.span;
        // Alternate contiguous blocks of starts between folds, including
        // every copy at a locus regardless of strand or span. Draw controls
        // uniformly from the same fold, accounting for a partial last block.
        let parity = hit.start / BLOCK % 2;
        let pairs = starts / (2 * BLOCK);
        let tail = (starts % (2 * BLOCK)).saturating_sub(parity * BLOCK);
        let available = pairs * BLOCK + tail.min(BLOCK);
        if available < 2 {
            return None;
        }
        let positions = std::array::from_fn(|_| {
            let i = rng.below(available as u64) as usize;
            (2 * (i / BLOCK) + parity) * BLOCK + i % BLOCK
        });
        let bin = |start: usize| (start * BINS / starts) as u8;
        Some(Self {
            fold: parity ^ flip,
            target: hit.target,
            start: hit.start,
            observed: Context::at(seq, hit, features),
            controls: positions.map(|start| Context::at(seq, Hit { start, ..hit }, features)),
            observed_bin: bin(hit.start),
            control_bins: positions.map(bin),
        })
    }

    // Conditional on the unordered matched set, the probability that a
    // start is the case is proportional to its weight. Compare the log
    // probability with and without each factor, conditioning on the rest.
    fn score(&self, model: &Model, coverage: &mut Coverage) -> [f64; 3] {
        let mut bins = [0.; BINS];
        bins[self.observed_bin as usize] = 1.;
        let mut full = 1.;
        let mut without = [1.; 3];
        for (control, bin) in self.controls.into_iter().zip(self.control_bins) {
            let diff = model.contrasts(control, self.observed);
            let log = diff.iter().sum::<f64>();
            let weight = log.exp();
            bins[bin as usize] += weight;
            full += weight;
            for i in 0..3 {
                without[i] += (log - diff[i]).exp();
            }
        }
        // One categorical draw per matched set. Sum probabilities within
        // each relative position bin before computing its variance.
        coverage.residual[self.observed_bin as usize] += 1.;
        for (r, sum) in coverage.residual.iter_mut().zip(bins) {
            let p = sum / full;
            *r -= p;
            coverage.variance += p * (1. - p);
        }
        without.map(|mass| (mass / full).ln())
    }
}

#[derive(Default)]
struct Coverage {
    residual: [f64; BINS],
    variance: f64,
}

#[derive(Default)]
struct Support {
    gain: [[f64; 3]; 2],
    squares: [f64; 3],
}

impl Support {
    fn add(&mut self, target: &Self, weight: f64) {
        for i in 0..3 {
            self.gain[0][i] += weight * target.gain[0][i];
            self.gain[1][i] += weight * target.gain[1][i];
            self.squares[i] += weight * weight * target.squares[i];
        }
    }

    fn strength(&self, i: usize) -> f64 {
        let (a, b) = (self.gain[0][i], self.gain[1][i]);
        let threshold = 3. * self.squares[i].sqrt();
        if a > 0. && b > 0. && a + b > threshold {
            // Smoothstep from the acceptance threshold to twice that
            // support, with zero slope at both ends.
            let t = ((a + b - threshold) / threshold).min(1.);
            t * t * (3. - 2. * t)
        } else {
            0.
        }
    }
}

// Cases are sorted by target and start. Check each target independently
// so that a single coverage peak cannot veto evidence on other targets.
fn target_support(group: &[Case], pilots: &[Model; 2]) -> Option<Support> {
    let mut coverage = [Coverage::default(), Coverage::default()];
    let mut support = Support::default();
    for site in group.chunk_by(|a, b| a.start == b.start) {
        // Treat all copies of a start as one cluster for uncertainty.
        let fold = site[0].fold;
        let mut cluster = [0.; 3];
        for case in site {
            let score = case.score(&pilots[fold], &mut coverage[fold]);
            for i in 0..3 {
                cluster[i] += score[i];
            }
        }
        for (i, value) in cluster.into_iter().enumerate() {
            support.gain[fold][i] += value;
            support.squares[i] += value * value;
        }
    }
    // Predicting exact starts need not imply reliable exposures. Require
    // regional RMS residuals within twice the expected scale.
    let error: f64 = coverage
        .iter()
        .flat_map(|c| c.residual)
        .map(|r| r * r)
        .sum();
    let variance: f64 = coverage.iter().map(|c| c.variance).sum();
    (error <= 4. * variance).then_some(support)
}

fn validate(
    cases: &mut Vec<Case>,
    requested: [bool; 3],
    excluded: &mut [bool],
    workers: usize,
) -> ([f64; 3], &'static str) {
    let loci = |cases: &[Case]| {
        cases
            .chunk_by(|a, b| (a.target, a.start) == (b.target, b.start))
            .count()
    };
    let total = loci(cases);
    if cases.len() < MIN_CASES || total < MIN_LOCI {
        return ([0.; 3], "too few unambiguous fragments or distinct starts");
    }

    // Both pilots see the same ordered cases and never share accumulators.
    // If no extra thread can be started, fit both on the caller as usual.
    let learn = |fold| Model::learn(cases.iter().filter(|c| c.fold != fold), requested);
    let pilots = if workers > 1 {
        std::thread::scope(|scope| {
            let worker = std::thread::Builder::new().spawn_scoped(scope, || learn(1));
            let first = learn(0);
            let second = match worker {
                Ok(handle) => handle.join().expect("bias training worker panicked"),
                Err(_) => learn(1),
            };
            [first, second]
        })
    } else {
        [0, 1].map(learn)
    };
    let mut support = Support::default();
    let mut balanced = Support::default();
    // Evaluate independent targets concurrently, but combine them in the
    // original order. Bound temporary results even for singleton-heavy fits.
    let groups = || cases.chunk_by(|a, b| a.target == b.target);
    let mut accumulate = |group: &[Case], estimate: Option<Support>| {
        let Some(target) = estimate else {
            excluded[group[0].target] = true;
            return;
        };
        support.add(&target, 1.);
        // A preference on just a few abundant targets can predict both
        // blocks well. Also test the mean per-fragment gain per transcript,
        // scaling the start clusters by the same inverse sampling depth.
        balanced.add(&target, 1. / group.len() as f64);
    };
    let parallel = workers > 1 && groups().take(4097).count() <= 4096;
    let estimates = parallel.then(|| {
        let groups = groups().collect::<Vec<_>>();
        crate::parallel::ordered(workers, |i| {
            let start = groups.len() * i / workers;
            let end = groups.len() * (i + 1) / workers;
            groups[start..end]
                .iter()
                .map(|g| target_support(g, &pilots))
                .collect::<Vec<_>>()
        })
    });
    if let Some(Ok(parts)) = estimates {
        for (group, estimate) in groups().zip(parts.into_iter().flatten()) {
            accumulate(group, estimate);
        }
    } else {
        for group in groups() {
            accumulate(group, target_support(group, &pilots));
        }
    }
    cases.retain(|c| !excluded[c.target]);
    // Don't extrapolate from a minority of the sampled locations.
    if cases.len() < MIN_CASES || loci(cases) < MIN_LOCI.max(total / 2 + 1) {
        return ([0.; 3], "uneven regional coverage");
    }
    let strengths = std::array::from_fn(|i| {
        if requested[i] {
            support.strength(i).min(balanced.strength(i))
        } else {
            0.
        }
    });
    (
        strengths,
        "weak prediction on held-out starts across transcripts",
    )
}

// Log preferences. Empty factors have unit weight.
struct Model {
    factors: [Vec<f64>; 3],
}

impl Model {
    fn contrasts(&self, a: Context, b: Context) -> [f64; 3] {
        std::array::from_fn(|i| {
            let f = &self.factors[i];
            // UNKNOWN is beyond every factor, and inactive factors are empty.
            match (f.get(a.0[i] as usize), f.get(b.0[i] as usize)) {
                (Some(x), Some(y)) => x - y,
                _ => 0.,
            }
        })
    }

    // Block Newton updates for the conditional logistic likelihood. The
    // information within one factor is a small weighted graph Laplacian:
    // each comparison contributes just a difference between two levels.
    fn learn<'a>(cases: impl Iterator<Item = &'a Case> + Clone, active: [bool; 3]) -> Self {
        let mut model = Self {
            factors: std::array::from_fn(|i| vec![0.; if active[i] { SIZES[i] } else { 0 }]),
        };
        let mut blocks = model.factors.each_ref().map(|f| Block::new(f.len()));
        for iteration in 0..10 {
            if iteration != 0 {
                for block in &mut blocks {
                    block.clear();
                }
            }
            for case in cases.clone() {
                let a = case.observed;
                for b in case.controls {
                    // All initial log preferences are exactly zero, including
                    // inactive and unknown levels. exp(0) is exactly one.
                    let (diff, residual) = if iteration == 0 {
                        ([0.; 3], 0.5)
                    } else {
                        let diff = model.contrasts(a, b);
                        (diff, 1.0 / (1.0 + diff.iter().sum::<f64>().exp()))
                    };
                    for (i, block) in blocks.iter_mut().enumerate() {
                        let (x, y) = (a.0[i] as usize, b.0[i] as usize);
                        if x != y && x < block.levels.len() && y < block.levels.len() {
                            block.add(x, y, residual, diff[i]);
                        }
                    }
                }
            }
            let mut change = 0.0f64;
            for (i, block) in blocks.iter_mut().enumerate() {
                if active[i] {
                    change = change.max(block.update(i, &mut model.factors[i]));
                }
            }
            if change < 0.001 {
                break;
            }
        }
        model
    }

    // Shrink log preferences before setting the unidentified intercept
    // so each factor still averages one over legal controls.
    fn normalize(mut self, cases: &[Case], strengths: [f64; 3]) -> Weights {
        for (i, f) in self.factors.iter_mut().enumerate() {
            if f.is_empty() {
                continue;
            }
            for x in f.iter_mut() {
                *x = (*x * strengths[i]).exp();
            }
            let (mut sum, mut n) = (0., 0.);
            for b in cases.iter().flat_map(|c| &c.controls) {
                if let Some(x) = f.get(b.0[i] as usize) {
                    sum += x;
                    n += 1.;
                }
            }
            let mean = sum / n;
            for x in f {
                *x /= mean;
            }
        }
        Weights {
            factors: self.factors,
        }
    }
}

// Exponentiate each level once. Use the same bounded product for both
// placement likelihoods and exposure on the two strands.
#[derive(Default)]
pub(super) struct Weights {
    factors: [Vec<f64>; 3],
}

fn clamp_weight(weight: f64) -> f64 {
    const MAX_WEIGHT: f64 = 148.413_159_102_576_6; // exp(5)
    weight.clamp(1. / MAX_WEIGHT, MAX_WEIGHT)
}

impl Weights {
    pub(super) fn weight(&self, c: Context) -> f64 {
        let mut weight = 1.;
        for (factor, code) in self.factors.iter().zip(c.0) {
            if let Some(x) = factor.get(code as usize) {
                weight *= x;
            }
        }
        clamp_weight(weight)
    }

    // Include unity for missing factors. The product is monotone
    // across these positive bounds in the same order as weight().
    fn within_limits(&self) -> bool {
        let (mut lo, mut hi) = (1., 1.);
        for factor in &self.factors {
            lo *= factor.iter().copied().fold(1., f64::min);
            hi *= factor.iter().copied().fold(1., f64::max);
        }
        clamp_weight(lo) == lo && clamp_weight(hi) == hi
    }

    fn adjust(
        &self,
        targets: &[Vec<u8>],
        hist: &[u64],
        strands: &[[u64; 2]],
        effective: &mut [f64],
        memory: MemoryLimit,
        workers: usize,
    ) -> Result<()> {
        let spans = hist
            .iter()
            .copied()
            .enumerate()
            .filter(|&(_, count)| count != 0)
            .collect::<Vec<_>>();
        let forward = strands.iter().map(|s| s[0]).sum::<u64>();
        let total = forward + strands.iter().map(|s| s[1]).sum::<u64>();
        let prior = (forward as f64 + 1.) / (total as f64 + 2.);
        let sequence = !self.factors[0].is_empty() || !self.factors[1].is_empty();
        let gc = !self.factors[GC].is_empty();
        // Pad every u8 code once per fit. Missing factors and unsupported
        // codes (including UNKNOWN) contribute unity, as in weight().
        // Each triplet can occur at either end depending on the strand.
        // Keep both factors together, with neutral entries for absent codes.
        let mut ends = [[1.; 2]; 256];
        for (i, factor) in self.factors[..2].iter().enumerate() {
            for (row, &weight) in ends.iter_mut().zip(factor) {
                row[i] = weight;
            }
        }
        let mut gc_weights = [1.; 256];
        gc_weights[..self.factors[GC].len()].copy_from_slice(&self.factors[GC]);
        let grid = Exposure { ends, gc_weights };
        // All windows use the same active factors. Select once per fit,
        // keeping the sampling and accumulation order identical for every mode.
        let sums = match (sequence, gc, self.within_limits()) {
            (true, true, true) => Exposure::sums::<true, true, true>,
            (true, true, false) => Exposure::sums::<true, true, false>,
            (true, false, true) => Exposure::sums::<true, false, true>,
            (true, false, false) => Exposure::sums::<true, false, false>,
            (false, true, _) => Exposure::sums::<false, true, false>,
            (false, false, _) => Exposure::sums::<false, false, false>,
        };
        let adjust = |i: usize,
                      value: &mut f64,
                      work: &mut ExposureScratch,
                      schedule: &Schedule,
                      cache: Option<&Windows>| {
            let sums = sums(&grid, &targets[i], work, schedule, cache);
            // The strand mix is observed *after* selection. Correct each
            // strand's rate before adding them, with two prior observations.
            let [a, b] = strands.get(i).copied().unwrap_or_default();
            let p = (a as f64 + 2. * prior) / ((a + b) as f64 + 2.);
            *value = (*value / (p / sums[0] + (1. - p) / sums[1])).max(1.);
        };
        if memory.bytes().is_some() || targets.len() < 256 {
            let mut work = ExposureScratch::default();
            for (i, value) in effective.iter_mut().enumerate() {
                if i % 256 == 0 {
                    memory.check("bias exposure")?;
                }
                if let Some(schedule) = Schedule::new(targets[i].len(), &spans) {
                    adjust(i, value, &mut work, &schedule, None);
                }
            }
            return Ok(());
        }
        // Equal lengths have identical sampling schedules. Visit nearby
        // lengths together, keeping the per-target draw and sum order
        // unchanged. Bound the ordering buffer independently of catalog size.
        crate::parallel::for_chunks_mut(effective, workers, |start, values| {
            // At most 128 KiB of ordering indices per worker on 64-bit.
            const BATCH: usize = 16_384;
            let mut work = ExposureScratch::default();
            let mut windows = Windows::default();
            let mut order = Vec::with_capacity(values.len().min(BATCH));
            for (j, batch) in values.chunks_mut(BATCH).enumerate() {
                let offset = start + j * BATCH;
                order.clear();
                order.extend(0..batch.len());
                let len = |&i: &usize| targets[offset + i].len();
                order.sort_unstable_by_key(len);
                for run in order.chunk_by(|a, b| len(a) == len(b)) {
                    let Some(schedule) = Schedule::new(len(&run[0]), &spans) else {
                        continue;
                    };
                    let cache = windows.prepare(&schedule, run.len());
                    for &i in run {
                        adjust(offset + i, &mut batch[i], &mut work, &schedule, cache);
                    }
                }
            }
        })
    }
}

struct Exposure {
    ends: [[f64; 2]; 256],
    gc_weights: [f64; 256],
}

#[derive(Default)]
struct ExposureScratch {
    prefix: Vec<u32>,
    triplets: Vec<[u8; 2]>,
}

// A three-bit digit for each base keeps unknown input distinct from
// all four bases. Sliding by one digit reuses the previous two bases.
// The entries contain the forward and reverse-complement codes.
fn dense_triplets(seq: &[u8], out: &mut Vec<[u8; 2]>) {
    const CODES: [[u8; 2]; 512] = {
        let mut codes = [[UNKNOWN; 2]; 512];
        let mut n = 0;
        while n < 64 {
            let (a, b, c) = (n >> 4, (n >> 2) & 3, n & 3);
            codes[(64 * a + 8 * b + c) as usize] = [n, 63 - (16 * c + 4 * b + a)];
            n += 1;
        }
        codes
    };
    let [a, b, rest @ ..] = seq else {
        return;
    };
    let digit = |b| usize::from(encode_base(b).unwrap_or(4));
    let mut key = 8 * digit(*a) + digit(*b);
    out.extend(rest.iter().map(|&base| {
        key = (key << 3 | digit(base)) & 511;
        CODES[key]
    }));
}

impl Exposure {
    // Keep the two running sums in the inner loop, including when
    // both sequence and GC weights are active.
    #[inline(always)]
    fn accumulate<const SEQUENCE: bool, const GC_ACTIVE: bool, const WITHIN_LIMITS: bool>(
        &self,
        seq: &[u8],
        work: &ExposureScratch,
        start: usize,
        span: usize,
        scale: f64,
        sums: &mut [f64; 2],
    ) {
        let ExposureScratch { prefix, triplets } = work;
        let [a, b] = if !SEQUENCE {
            [UNKNOWN; 2]
        } else if triplets.is_empty() {
            ends(&seq[start..start + span])
        } else {
            [triplets[start][0], triplets[start + span - 3][1]]
        };
        let g = if !GC_ACTIVE {
            UNKNOWN
        } else if prefix.is_empty() {
            percent(gc_count(&seq[start..start + span]), span)
        } else {
            percent((prefix[start + span] - prefix[start]) as usize, span)
        };
        let gc_weight = self.gc_weights[g as usize];
        let bounded = |x| if WITHIN_LIMITS { x } else { clamp_weight(x) };
        let [plus, minus] = if SEQUENCE {
            let [a_first, a_last] = self.ends[a as usize];
            let [b_first, b_last] = self.ends[b as usize];
            [
                bounded(a_first * b_last * gc_weight),
                bounded(b_first * a_last * gc_weight),
            ]
        } else {
            [clamp_weight(gc_weight); 2]
        };
        sums[0] += scale * plus;
        sums[1] += scale * minus;
    }

    fn sums<const SEQUENCE: bool, const GC_ACTIVE: bool, const WITHIN_LIMITS: bool>(
        &self,
        seq: &[u8],
        work: &mut ExposureScratch,
        schedule: &Schedule,
        cache: Option<&Windows>,
    ) -> [f64; 2] {
        let ExposureScratch { prefix, triplets } = work;
        // Reuse oriented triplets across spans on dense grids. Keep
        // sparse sampling bounded even for very long transcripts.
        triplets.clear();
        if SEQUENCE && schedule.dense() {
            dense_triplets(seq, triplets);
        }
        prefix.clear();
        if GC_ACTIVE && seq.len() <= 1_000_000 {
            prefix.reserve(seq.len() + 1);
            let mut count = 0;
            prefix.push(0);
            for &base in seq {
                count += u32::from(matches!(base, b'G' | b'C'));
                prefix.push(count);
            }
        }
        let mut sums = [0.; 2];
        if let Some(windows) = cache {
            for (span, starts, scale) in windows.groups() {
                for &start in starts {
                    self.accumulate::<SEQUENCE, GC_ACTIVE, WITHIN_LIMITS>(
                        seq, work, start, span, scale, &mut sums,
                    );
                }
            }
        } else {
            let mut rng = Random(schedule::SEED);
            for draws in schedule.draws() {
                let (span, scale) = (draws.span, draws.scale);
                for start in draws.positions(&mut rng) {
                    self.accumulate::<SEQUENCE, GC_ACTIVE, WITHIN_LIMITS>(
                        seq, work, start, span, scale, &mut sums,
                    );
                }
            }
        }
        sums
    }
}

struct Block {
    // Row-major coefficients followed by the solver's right-hand side.
    matrix: Vec<f64>,
    // The diagonal and right-hand side change together for each level.
    levels: Vec<[f64; 2]>,
}

impl Block {
    fn new(n: usize) -> Self {
        Self {
            matrix: vec![0.; n * (n + 1)],
            levels: vec![[0.; 2]; n],
        }
    }

    fn clear(&mut self) {
        self.matrix.fill(0.);
        self.levels.fill([0.; 2]);
    }

    fn link(&mut self, x: usize, y: usize, weight: f64) {
        // Both directions receive exactly the same subtractions in the
        // same order. Accumulate the upper triangle once, even for y < x.
        self.levels[x][0] += weight;
        self.levels[y][0] += weight;
        self.matrix[x.min(y) * self.levels.len() + x.max(y)] -= weight;
    }

    fn add(&mut self, x: usize, y: usize, residual: f64, diff: f64) {
        let curvature = residual * (1. - residual) / CONTROLS as f64;
        self.link(x, y, curvature);
        let value = residual / CONTROLS as f64 + curvature * diff;
        self.levels[x][1] += value;
        self.levels[y][1] -= value;
    }

    fn system(&mut self) -> (&mut [f64], &mut [f64]) {
        let n = self.levels.len();
        let (matrix, rhs) = self.matrix.split_at_mut(n * n);
        for (i, &[diagonal, value]) in self.levels.iter().enumerate() {
            matrix[i * n + i] = diagonal;
            rhs[i] = value;
            for j in 0..i {
                matrix[i * n + j] = matrix[j * n + i];
            }
        }
        (matrix, rhs)
    }

    fn update(&mut self, axis: usize, factor: &mut [f64]) -> f64 {
        let n = factor.len();
        // Shrink noisy contexts toward their shorter prefixes. Smooth GC
        // by penalizing adjacent differences; no extrapolated tail slopes.
        for i in 0..n {
            if axis == GC {
                self.levels[i][0] += 0.05;
                if i > 0 {
                    self.link(i - 1, i, 36.);
                }
            } else {
                self.levels[i][0] += 0.25;
                for j in (i / 16 * 16)..i {
                    self.link(i, j, if i / 4 == j / 4 { 1.5 } else { 0.12 });
                }
            }
        }
        // Positive definite after regularization. Solve the small normal
        // equations in place, damping simultaneous updates across factors.
        let (m, b) = self.system();
        for i in 0..n {
            let pivot_rhs = b[i];
            let (head, tail) = m.split_at_mut((i + 1) * n);
            let pivot = &head[i * n..];
            for (row, rhs) in tail.chunks_exact_mut(n).zip(&mut b[i + 1..]) {
                let multiplier = row[i] / pivot[i];
                if multiplier == 0. {
                    continue;
                }
                for (x, y) in row[i + 1..].iter_mut().zip(&pivot[i + 1..]) {
                    *x -= multiplier * y;
                }
                *rhs -= multiplier * pivot_rhs;
            }
        }
        let mut change = 0.0f64;
        for i in (0..n).rev() {
            let row = &m[i * n..][..n];
            for j in i + 1..n {
                b[i] -= row[j] * b[j];
            }
            b[i] /= row[i];
            let step = 0.65 * (b[i].clamp(-4., 4.) - factor[i]);
            factor[i] += step;
            change = change.max(step.abs());
        }
        change
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::quant::{effective_lengths, placement_weights, Classes, Evidence};

    #[test]
    fn unknown_levels_contribute_no_contrast_or_update() {
        let comparison = |observed, control| Case {
            fold: 0,
            target: 0,
            start: 0,
            observed: Context(observed),
            controls: [Context(control); CONTROLS],
            observed_bin: 0,
            control_bins: [0; CONTROLS],
        };
        let missing = [
            comparison([UNKNOWN, 5, 100], [1, UNKNOWN, 0]),
            comparison([0, 63, UNKNOWN], [63, 3, 8]),
        ];
        // Matching the two levels cancels their contribution exactly.
        let matched = [
            comparison([1, 5, 100], [1, 5, 0]),
            comparison([0, 63, 8], [63, 3, 8]),
        ];
        for mask in 0..8 {
            let active = std::array::from_fn(|i| mask & (1 << i) != 0);
            let model = Model::learn(missing.iter(), active);
            let reference = Model::learn(matched.iter(), active);
            assert_eq!(model.factors, reference.factors);
            for (a, b) in missing.iter().zip(&matched) {
                assert_eq!(
                    model.contrasts(a.observed, a.controls[0]),
                    reference.contrasts(b.observed, b.controls[0]),
                );
            }
        }
    }

    #[test]
    fn mirrored_system_matches_ordered_updates_in_both_directions() {
        for n in [SIZES[0], SIZES[GC]] {
            let mut block = Block::new(n);
            let mut matrix = vec![vec![0.; n]; n];
            let mut rhs = vec![0.; n];
            for i in 0..n {
                for (x, y) in [(i, n - 1), (0, i), (i, 0), (n - 1, i)] {
                    if x == y {
                        continue;
                    }
                    for residual in [0.5, 0.00001, 0.73, 1.0] {
                        let diff = x as f64 - y as f64;
                        block.add(x, y, residual, diff);
                        let w = residual * (1. - residual) / CONTROLS as f64;
                        matrix[x][x] += w;
                        matrix[y][y] += w;
                        matrix[x][y] -= w;
                        matrix[y][x] -= w;
                        let value = residual / CONTROLS as f64 + w * diff;
                        rhs[x] += value;
                        rhs[y] -= value;
                    }
                }
            }
            let (actual, values) = block.system();
            assert_eq!(actual, matrix.concat());
            assert_eq!(values, rhs);
            block.clear();
            let (actual, values) = block.system();
            assert!(actual.iter().chain(values.iter()).all(|&x| x == 0.));
        }
    }

    fn hit(target: usize, reverse: bool) -> Hit {
        Hit {
            target,
            span: 12,
            start: 0,
            reverse,
            cost: 0,
        }
    }

    #[test]
    fn prediction_strength_ramps_smoothly_but_still_requires_both_folds() {
        let strength = |a, b| {
            let mut support = Support::default();
            support.gain[0][GC] = a;
            support.gain[1][GC] = b;
            support.squares[GC] = 4.;
            support.strength(GC)
        };
        assert_eq!(strength(0., 14.), 0.);
        assert_eq!(strength(14., -1.), 0.);
        assert_eq!(strength(3., 3.), 0.);
        let marginal = strength(3., 3.003);
        assert!(marginal > 0. && marginal < 1e-6);
        assert_eq!(strength(4., 5.), 0.5);
        assert!(strength(6., 5.997) > 1. - 1e-6);
        assert_eq!(strength(6., 6.), 1.);
        assert_eq!(strength(8., 8.), 1.);
    }

    #[test]
    fn reservoir_cap_does_not_dilute_training_strength() {
        let seen = 8 * SAMPLE as u64;
        assert_eq!(training_strength(seen, seen, SAMPLE, SAMPLE), 1.);
        let large = training_strength(seen, 2 * seen, SAMPLE / 2, SAMPLE);
        let small = training_strength(512, 1024, 256, 512);
        assert_eq!(large, small);
        assert!((large - 0.25 / 0.99).abs() < 1e-12);
    }

    #[test]
    fn ambiguous_and_excluded_fragments_shrink_fitted_log_ratios() -> Result<()> {
        // Sample every G start across both folds. Extra unique placements
        // on the excluded target must count against representation too.
        let targets = [b"GAAA".repeat(260), b"A".repeat(24)];
        let features = Features {
            seq_bias: true,
            ..Default::default()
        };
        let at = |start| Hit {
            start,
            ..hit(0, false)
        };
        let fit = |excluded: usize, ambiguous: u64| -> Result<f64> {
            let mut training = Training::new(features, targets.len());
            for start in (0..1024).step_by(4) {
                training.observe(at(start));
            }
            for _ in 0..excluded {
                training.observe(hit(1, false));
            }
            training.exclude([1]);
            let assigned = training.seen + ambiguous;
            let mut hist = [0; 13];
            hist[12] = assigned;
            let mut lengths = effective_lengths(&targets, &hist);
            let model = training.fit(
                &targets,
                assigned,
                &hist,
                &mut lengths,
                MemoryLimit::default(),
                1,
            )?;
            let weight = |start| model.weight(Context::at(&targets[0], at(start), features));
            Ok((weight(0) / weight(1)).ln())
        };
        let clean = fit(0, 0)?;
        assert!(clean > 1.);
        assert_eq!(fit(0, 1)?, clean);
        assert!((fit(256, 512)? / clean - 0.25 / 0.99).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn concurrent_pilots_preserve_support_and_target_exclusions() {
        let run = |workers| {
            let mut rng = Random(184);
            let seq = b"GAAA".repeat(325);
            let features = Features {
                seq_bias: true,
                gc_bias: true,
                ..Default::default()
            };
            let mut input = (0..16)
                .flat_map(|target| {
                    (0..1280).step_by(4).map(move |start| Hit {
                        start: if target == 15 { 0 } else { start },
                        ..hit(target, false)
                    })
                })
                .map(|h| Case::new(&seq, h, h.target % 2, features, &mut rng).unwrap())
                .collect::<Vec<_>>();

            let mut excluded = [false; 16];
            let (support, reason) = validate(&mut input, [true; 3], &mut excluded, workers);
            assert!(support[0] > 0.);
            assert!(excluded[15]);
            (support.map(f64::to_bits), reason, excluded, input.len())
        };
        assert_eq!(run(1), run(3));
    }

    #[test]
    fn shrinkage_preserves_unit_mean_over_controls() {
        let mut case = Case::new(
            &[b'A'; 16],
            hit(0, false),
            0,
            Features::default(),
            &mut Random(42),
        )
        .unwrap();
        let low = Context([UNKNOWN, UNKNOWN, 0]);
        let high = Context([UNKNOWN, UNKNOWN, 1]);
        case.controls = [low, high, low, high];
        let model = Model {
            factors: [vec![], vec![], vec![0., 4f64.ln()]],
        };
        // Half the log preference gives a 2:1 ratio with mean one.
        let weights = model.normalize(&[case], [0., 0., 0.5]);
        assert!((weights.weight(low) - 2. / 3.).abs() < 1e-12);
        assert!((weights.weight(high) - 4. / 3.).abs() < 1e-12);
        assert_eq!(weights.weight(Context([UNKNOWN; 3])), 1.);
    }

    #[test]
    fn matched_controls_stay_in_the_held_out_blocks_including_the_tail() {
        let mut rng = Random(42);
        let mut h = hit(0, false);
        // With one block per position bin we can check every control's fold.
        let seq = vec![b'A'; BLOCK * BINS + h.span - 1];
        let mut seen = [false; BINS];
        for start in 0..BLOCK * BINS {
            h.start = start;
            let case = Case::new(&seq, h, 1, Features::default(), &mut rng).unwrap();
            assert_eq!(case.fold, 1 - start / BLOCK % 2);
            for bin in case.control_bins {
                assert_eq!(bin as usize % 2, start / BLOCK % 2);
                seen[bin as usize] = true;
            }
        }
        assert!(seen.into_iter().all(|b| b));
        h.start = BLOCK;
        let end = h.start + h.span;
        // A one-start fold cannot supply a contrast, even with many
        // opportunities in the other fold.
        assert!(Case::new(&seq[..end], h, 0, Features::default(), &mut rng).is_none());
        assert!(Case::new(&seq[..=end], h, 0, Features::default(), &mut rng).is_some());
    }

    #[test]
    fn contexts_use_oriented_ends_and_gc_including_the_unsequenced_gap() {
        let options = Features {
            seq_bias: true,
            gc_bias: true,
            ..Default::default()
        };
        let a = Context::at(b"AAAGCGCGCAAA", hit(0, false), options);
        let b = Context::at(b"AAAATATATAAA", hit(1, true), options);
        assert_eq!(a.0, [0, 63, 50]);
        assert_eq!(b.0, [63, 0, 0]);
        let mut model = Weights::default();
        model.factors[GC] = vec![1.; 101];
        model.factors[GC][50] = 4.;
        let evidence = [a, b].map(|context| Evidence {
            target: u32::from(context == b),
            context,
            ..Default::default()
        });
        let mut weights = Vec::new();
        placement_weights(evidence.into_iter(), &[], &model, &mut weights);
        let mut classes = Classes::new(2);
        classes.add_weighted(&weights, 30);
        assert!(classes.fit(&[100., 100.]).counts[0] > 29.99);
    }

    #[test]
    fn exposure_sums_all_legal_windows_conditioned_on_fitting_spans() -> Result<()> {
        let targets = [b"AAATTT".to_vec(), b"AA".to_vec()];
        let hist = [0, 0, 0, 1, 3, 0, 0, 1000];
        let mut effective = effective_lengths(&targets, &hist);
        assert_eq!(effective, [3.25, 2.]);
        let mut model = Weights::default();
        model.factors[0] = vec![1.; 64];
        model.factors[0][0] = 3.;
        model.adjust(
            &targets,
            &hist,
            &[[20, 10], [0, 0]],
            &mut effective,
            MemoryLimit::default(),
            1,
        )?;
        // One AAA per legal length on each strand gets two extra units.
        assert!((effective[0] - 5.25).abs() < 1e-10);
        assert_eq!(effective[1], 2.);
        Ok(())
    }

    #[test]
    fn exposure_multiplies_both_ends_before_gc() -> Result<()> {
        // One window with codes [0, 0, 0] on both strands. Multiplying
        // either end by GC first changes the result by one ulp.
        let weights = Weights {
            factors: [vec![1.1], vec![0.83], vec![2.7]],
        };
        let mut effective = [1.];
        weights.adjust(
            &[b"AAATTT".to_vec()],
            &[0, 0, 0, 0, 0, 0, 1],
            &[],
            &mut effective,
            MemoryLimit::default(),
            1,
        )?;
        let expected = 1.1_f64 * 0.83 * 2.7;
        assert_eq!(effective[0].to_bits(), expected.to_bits());
        Ok(())
    }

    fn check_exposure_against_scalar_weights(len: usize, sampled: bool) -> Result<()> {
        let features = Features {
            seq_bias: true,
            gc_bias: true,
            ..Default::default()
        };
        let mut bases = Random(17);
        let targets = [(0..len)
            .map(|_| b"ACGTACGTACGTACGTN"[bases.below(17) as usize])
            .collect::<Vec<_>>()];
        let (a, b) = (len - 12, len - 14);
        let mut hist = [0; 16];
        hist[13] = b as u64 * 1_000_000;
        hist[14] = u64::from(sampled);
        hist[15] = a as u64 * 1_000_000;
        for mask in 0..8 {
            let mut weights = Weights::default();
            // Include truncated factors, asymmetric ends and both clamp limits.
            for (i, size) in [64, 47, 83].into_iter().enumerate() {
                if mask & (1 << i) != 0 {
                    weights.factors[i] = (0..size)
                        .map(|j| [0.001, 0.83, 1.1, 2.7, 200.][(i + j) % 5])
                        .collect();
                }
            }

            // Equal mass gives each span half the weight and, when
            // sampled, 4096 draws. Evaluate both orientations directly.
            let mut rng = Random(314159);
            let mut sums = [0.; 2];
            for (span, starts) in [(13, a), (15, b)] {
                let count = if sampled { starts.min(4096) } else { starts };
                let scale = 0.5 / count as f64;
                for j in 0..count {
                    let start = if count == starts {
                        j
                    } else {
                        rng.below(starts as u64) as usize
                    };
                    for (sum, reverse) in sums.iter_mut().zip([false, true]) {
                        let h = Hit {
                            start,
                            span,
                            ..hit(0, reverse)
                        };
                        *sum += scale * weights.weight(Context::at(&targets[0], h, features));
                    }
                }
            }
            let mut effective = effective_lengths(&targets, &hist);
            // Counts [5, 1] give a prior of 3/4 and a strand mix of 13/16.
            let expected = (effective[0] / (0.8125 / sums[0] + 0.1875 / sums[1])).max(1.);
            weights.adjust(
                &targets,
                &hist,
                &[[5, 1]],
                &mut effective,
                MemoryLimit::default(),
                1,
            )?;
            assert_eq!(
                effective[0].to_bits(),
                expected.to_bits(),
                "mask={mask} len={len}"
            );
        }
        Ok(())
    }

    #[test]
    fn rolling_triplets_match_both_ends_and_recover_after_unknown_bases() {
        let mut seq: Vec<_> = (0..=u8::MAX).collect();
        let alphabet = b"ACGTUacgtuN-";
        for &a in alphabet {
            for &b in alphabet {
                for &c in alphabet {
                    seq.extend([a, b, c]);
                }
            }
        }
        for input in [&seq[..0], &seq[..1], &seq[..2], &seq[..]] {
            let mut codes = Vec::new();
            dense_triplets(input, &mut codes);
            assert!(codes.into_iter().eq(input.windows(3).map(ends)));
        }
    }

    #[test]
    fn direct_exposure_is_bit_exact_for_all_factor_masks() -> Result<()> {
        check_exposure_against_scalar_weights(20, false)?;
        // At length 4109 the two spans have exactly 8192 starts together.
        check_exposure_against_scalar_weights(4109, false)
    }

    #[test]
    fn sampled_exposure_is_bit_exact_for_all_factor_masks() -> Result<()> {
        // A rare middle span crosses the budget but gets zero draws.
        check_exposure_against_scalar_weights(4109, true)?;
        check_exposure_against_scalar_weights(5000, true)?;
        // Beyond both the triplet cache and the GC prefix limit.
        check_exposure_against_scalar_weights(1_000_001, true)
    }

    #[test]
    fn exposure_bounds_include_missing_levels_and_both_clamp_limits() {
        let check = |a, b, c| {
            Weights {
                factors: [vec![a], vec![b], vec![c]],
            }
            .within_limits()
        };
        assert!(Weights::default().within_limits());
        assert!(check(3., 4., 0.1));
        // The full products are legal. With a missing GC level the
        // product of the two ends alone would need clamping.
        assert!(!check(10., 20., 0.1));
        assert!(!check(0.02, 0.2, 100.));
        assert!(!check(6., 6., 6.));
        assert!(!check(0.1, 0.1, 0.1));
    }

    #[test]
    fn reordered_exposure_preserves_each_target_across_batches_and_workers() -> Result<()> {
        // Mix targets with no legal span, dense grids and sampled starts.
        // Leave a partial batch and uneven worker ranges.
        let targets: Vec<Vec<u8>> = (0..16_399)
            .map(|i| {
                let n = if i % 251 == 0 { 5017 } else { i * 17 % 49 + 8 };
                (0..n).map(|j| b"ACTCGNNGAAT"[(i + j) % 11]).collect()
            })
            .collect();
        let strands: Vec<_> = (0..16_396).map(|i| [i % 7, i % 13]).collect();
        let mut hist = [0; 36];
        hist[15] = 51;
        hist[27] = 9;
        hist[35] = 3;
        let weights = Weights {
            factors: SIZES.map(|n| (0..n).map(|i| 0.3 + (i % 19) as f64 / 11.).collect()),
        };
        let run = |workers, memory| -> Result<Vec<u64>> {
            let mut values = effective_lengths(&targets, &hist);
            weights.adjust(&targets, &hist, &strands, &mut values, memory, workers)?;
            Ok(values.into_iter().map(f64::to_bits).collect())
        };
        let reference = run(1, crate::memory::test_budget("1T"))?;
        for workers in [1, 3, 4] {
            assert_eq!(reference, run(workers, MemoryLimit::default())?);
        }
        Ok(())
    }

    #[test]
    fn dense_exposure_matches_direct_enumeration_on_both_strands() -> Result<()> {
        let targets = [b"AAAAGCGCCCNAGT".repeat(80)];
        let seq = &targets[0];
        let features = Features {
            seq_bias: true,
            gc_bias: true,
            ..Default::default()
        };
        let mut weights = Weights {
            factors: SIZES.map(|n| vec![1.; n]),
        };
        weights.factors[0][0] = 12.;
        weights.factors[1][63] = 20.;
        weights.factors[GC][50] = 2.;
        let direct = |span, reverse| {
            (0..=seq.len() - span)
                .map(|start| {
                    let h = Hit {
                        start,
                        span,
                        ..hit(0, reverse)
                    };
                    let codes = Context::at(seq, h, features).0;
                    let log = weights
                        .factors
                        .iter()
                        .zip(codes)
                        .filter_map(|(f, code)| f.get(code as usize))
                        .map(|x| x.ln())
                        .sum::<f64>();
                    log.clamp(-5., 5.).exp()
                })
                .sum::<f64>()
        };
        // Choose counts giving the two spans equal mass. Span 87 can
        // hit the product cap, and span 98 always has 50% GC.
        let a = (seq.len() + 1 - 98) as u64;
        let b = (seq.len() + 1 - 87) as u64;
        let mean = |reverse| {
            (a as f64 * direct(87, reverse) + b as f64 * direct(98, reverse)) / (a + b) as f64
        };
        let expected = 2. / (1. / mean(false) + 1. / mean(true));
        for dense in [false, true] {
            let mut hist = [0; 99];
            if dense {
                // The grid exceeds the budget but both common spans have
                // enough draws to cover every start. Rare spans round to zero.
                hist[87..=98].fill(1);
            }
            hist[87] = a * 1_000_000_000;
            hist[98] = b * 1_000_000_000;
            let mut effective = effective_lengths(&targets, &hist);
            weights.adjust(
                &targets,
                &hist,
                &[[1, 1]],
                &mut effective,
                MemoryLimit::default(),
                1,
            )?;
            assert!((effective[0] / expected - 1.).abs() < 1e-10);
        }
        Ok(())
    }

    #[test]
    fn repeated_single_loci_do_not_pass_the_evidence_gate() -> Result<()> {
        let targets = [
            b"AAAGCGCGCAAAAAATTT".to_vec(),
            b"TTTATATATTTTGGGCCC".to_vec(),
        ];
        let mut training = Training::new(
            Features {
                seq_bias: true,
                gc_bias: true,
                ..Default::default()
            },
            2,
        );
        for i in 0..512 {
            training.observe(hit(usize::from(i < 16), false));
        }
        let mut hist = [0; 13];
        hist[12] = 512;
        let mut lengths = effective_lengths(&targets, &hist);
        let model = training.fit(
            &targets,
            512,
            &hist,
            &mut lengths,
            MemoryLimit::default(),
            1,
        )?;
        assert_eq!(lengths, [7., 7.]);
        assert!(model.factors.iter().all(Vec::is_empty));
        Ok(())
    }
}
