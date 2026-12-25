//! Matched case-control estimation of positional preferences. For two
//! possible starts on the same target, strand and insert length, abundance
//! cancels from the odds that one is observed and the other drawn uniformly.
use super::{Features, Hit, MemoryLimit, Random};
use anyhow::Result;
use mintx_kmer::encode_base;

const SAMPLE: usize = 65_536;
const CONTROLS: usize = 4;
const MIN_CASES: usize = 128;
const MIN_LOCI: usize = 32;
const UNKNOWN: u8 = u8::MAX;
const GC: usize = 2;
// Two oriented trinucleotides and whole-fragment GC percentage.
const SIZES: [usize; 3] = [64, 64, 101];

#[derive(Clone, Copy, Default, Eq, Ord, PartialEq, PartialOrd)]
pub(super) struct Context([u8; 3]);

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
    strands: Vec<[u64; 2]>,
    rng: Random,
}

impl<'a> Training<'a> {
    pub(super) fn new(features: Features<'a>, n: usize) -> Self {
        Self {
            features,
            sample: Vec::new(),
            seen: 0,
            strands: vec![[0; 2]; if features.seq_bias { n } else { 0 }],
            rng: Random(42),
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
        mut self,
        targets: &[Vec<u8>],
        hist: &[u64],
        effective: &mut [f64],
        memory: MemoryLimit,
    ) -> Result<Model> {
        if self.sample.len() < MIN_CASES {
            return Ok(Model::default());
        }
        // A high count at a handful of repeated loci is poor evidence for
        // a transferable library preference, even after a random split.
        let mut loci = std::collections::BTreeSet::new();
        let mut cases = Vec::with_capacity(self.sample.len());
        for hit in self.sample {
            let seq = &targets[hit.target];
            let starts = seq.len() + 1 - hit.span;
            if starts < 2 {
                continue;
            }
            if loci.len() < MIN_LOCI {
                loci.insert((hit.target, hit.start));
            }
            let observed = Context::at(seq, hit, self.features);
            let controls = std::array::from_fn(|_| {
                let start = self.rng.below(starts as u64) as usize;
                Context::at(seq, Hit { start, ..hit }, self.features)
            });
            cases.push(Case { observed, controls });
        }
        memory.check("bias training")?;
        if cases.len() < MIN_CASES || loci.len() < MIN_LOCI {
            return Ok(Model::default());
        }
        // Randomize before holding out, including when reads arrive in
        // target order. Never spend the bootstrap seed on model fitting.
        for i in (1..cases.len()).rev() {
            let j = self.rng.below(i as u64 + 1) as usize;
            cases.swap(i, j);
        }
        let mut active = [
            self.features.seq_bias,
            self.features.seq_bias,
            self.features.gc_bias,
        ];
        let (test, train) = cases.split_at(cases.len() / 5);
        let pilot = Model::learn(train, active);
        for (axis, enabled) in active.iter_mut().enumerate() {
            *enabled = *enabled && pilot.supported(test, axis);
        }
        if !active.contains(&true) {
            return Ok(Model::default());
        }
        let mut model = Model::learn(&cases, active);
        model.normalize(&cases);
        drop(cases);
        model.adjust(targets, hist, &self.strands, effective, memory)?;
        Ok(model)
    }
}

struct Case {
    observed: Context,
    controls: [Context; CONTROLS],
}

// Log preferences. Empty factors have unit weight.
#[derive(Default)]
pub(super) struct Model {
    factors: [Vec<f64>; 3],
}

impl Model {
    fn contrasts(&self, a: Context, b: Context) -> [f64; 3] {
        std::array::from_fn(|i| {
            let f = &self.factors[i];
            if f.is_empty() || a.0[i] == UNKNOWN || b.0[i] == UNKNOWN {
                0.0
            } else {
                f[a.0[i] as usize] - f[b.0[i] as usize]
            }
        })
    }

    // Block Newton updates for the conditional logistic likelihood. The
    // information within one factor is a small weighted graph Laplacian:
    // each comparison contributes just a difference between two levels.
    fn learn(cases: &[Case], active: [bool; 3]) -> Self {
        let mut model = Self {
            factors: std::array::from_fn(|i| vec![0.; if active[i] { SIZES[i] } else { 0 }]),
        };
        for _ in 0..10 {
            let mut blocks = model.factors.each_ref().map(|f| Block::new(f.len()));
            for case in cases {
                let a = case.observed;
                for b in case.controls {
                    let diff = model.contrasts(a, b);
                    let residual = 1.0 / (1.0 + diff.iter().sum::<f64>().exp());
                    for (i, block) in blocks.iter_mut().enumerate() {
                        let (x, y) = (a.0[i], b.0[i]);
                        if active[i] && x != y && x != UNKNOWN && y != UNKNOWN {
                            block.add(x as usize, y as usize, residual, diff[i]);
                        }
                    }
                }
            }
            let mut change = 0.0f64;
            for (i, block) in blocks.into_iter().enumerate() {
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

    // Score the factor on independent molecules, conditioning on the other
    // preferences. Count the controls of one fragment as one observation.
    fn supported(&self, cases: &[Case], axis: usize) -> bool {
        let (mut score, mut squares) = (0., 0.);
        for case in cases {
            let mut contribution = 0.;
            for b in case.controls {
                let mut diff = self.contrasts(case.observed, b);
                let effect = std::mem::take(&mut diff[axis]);
                contribution += effect / (1. + diff.iter().sum::<f64>().exp());
            }
            score += contribution;
            squares += contribution * contribution;
        }
        score > 2.0 * squares.sqrt()
    }

    // The intercept is not identifiable. Give each factor mean weight one
    // over legal controls, leaving unknown contexts neutral.
    fn normalize(&mut self, cases: &[Case]) {
        for (i, f) in self.factors.iter_mut().enumerate() {
            if f.is_empty() {
                continue;
            }
            let (mut sum, mut n) = (0., 0.);
            for b in cases.iter().flat_map(|c| &c.controls) {
                if let Some(x) = f.get(b.0[i] as usize) {
                    sum += x.exp();
                    n += 1.;
                }
            }
            let offset = (sum / n).ln();
            for x in f {
                *x -= offset;
            }
        }
    }

    pub(super) fn weight(&self, c: Context) -> f64 {
        let mut log = 0.;
        for (factor, code) in self.factors.iter().zip(c.0) {
            if let Some(x) = factor.get(code as usize) {
                log += x;
            }
        }
        log.clamp(-5., 5.).exp()
    }

    fn adjust(
        &self,
        targets: &[Vec<u8>],
        hist: &[u64],
        strands: &[[u64; 2]],
        effective: &mut [f64],
        memory: MemoryLimit,
    ) -> Result<()> {
        let spans: Vec<_> = hist.iter().enumerate().filter(|&(_, n)| *n != 0).collect();
        let forward = strands.iter().map(|s| s[0]).sum::<u64>();
        let total = forward + strands.iter().map(|s| s[1]).sum::<u64>();
        let prior = (forward as f64 + 1.) / (total as f64 + 2.);
        let sequence = !self.factors[0].is_empty() || !self.factors[1].is_empty();
        let gc = !self.factors[GC].is_empty();
        let mut prefix = Vec::new();
        for (i, seq) in targets.iter().enumerate() {
            if i % 256 == 0 {
                memory.check("bias exposure")?;
            }
            let n = spans.partition_point(|&(span, _)| span <= seq.len());
            if n == 0 {
                continue;
            }
            // Bound work for libraries with many different fragment lengths.
            // For large grids, sample length in proportion to its number of
            // legal windows times its histogram mass, then a uniform start.
            let mut positions = 0;
            let mut mass = 0.;
            for &(span, &count) in &spans[..n] {
                let starts = seq.len() + 1 - span;
                positions += starts;
                mass += starts as f64 * count as f64;
            }
            const BUDGET: usize = 8192;
            let sampled = positions > BUDGET;
            let mut rng = Random(314159);
            let mut cumulative = 0.;
            prefix.clear();
            if gc && seq.len() <= 1_000_000 {
                prefix.push(0u32);
                for &base in seq {
                    prefix.push(prefix.last().unwrap() + u32::from(matches!(base, b'G' | b'C')));
                }
            }
            let mut sums = [0.; 2];
            for &(span, &count) in &spans[..n] {
                let starts = seq.len() + 1 - span;
                let before = cumulative;
                cumulative += starts as f64 * count as f64;
                let quota = |x: f64| (x / mass * BUDGET as f64).round() as usize;
                let samples = if sampled {
                    quota(cumulative) - quota(before)
                } else {
                    starts
                };
                let scale = if sampled {
                    1. / BUDGET as f64
                } else {
                    count as f64 / mass
                };
                for j in 0..samples {
                    let start = if sampled {
                        rng.below(starts as u64) as usize
                    } else {
                        j
                    };
                    let window = &seq[start..start + span];
                    let [a, b] = if sequence { ends(window) } else { [UNKNOWN; 2] };
                    let g = if !gc {
                        UNKNOWN
                    } else if prefix.is_empty() {
                        percent(gc_count(window), span)
                    } else {
                        percent((prefix[start + span] - prefix[start]) as usize, span)
                    };
                    let plus = self.weight(Context([a, b, g]));
                    let minus = if sequence {
                        self.weight(Context([b, a, g]))
                    } else {
                        plus
                    };
                    sums[0] += scale * plus;
                    sums[1] += scale * minus;
                }
            }
            // The strand mix is observed *after* selection. Correct each
            // strand's rate before adding them, with two prior observations.
            let [a, b] = strands.get(i).copied().unwrap_or_default();
            let p = (a as f64 + 2. * prior) / ((a + b) as f64 + 2.);
            effective[i] = (effective[i] / (p / sums[0] + (1. - p) / sums[1])).max(1.);
        }
        Ok(())
    }
}

struct Block {
    matrix: Vec<Vec<f64>>,
    rhs: Vec<f64>,
}

impl Block {
    fn new(n: usize) -> Self {
        Self {
            matrix: vec![vec![0.; n]; n],
            rhs: vec![0.; n],
        }
    }

    fn link(&mut self, x: usize, y: usize, weight: f64) {
        self.matrix[x][x] += weight;
        self.matrix[y][y] += weight;
        self.matrix[x][y] -= weight;
        self.matrix[y][x] -= weight;
    }

    fn add(&mut self, x: usize, y: usize, residual: f64, diff: f64) {
        let curvature = residual * (1. - residual) / CONTROLS as f64;
        self.link(x, y, curvature);
        let value = residual / CONTROLS as f64 + curvature * diff;
        self.rhs[x] += value;
        self.rhs[y] -= value;
    }

    fn update(mut self, axis: usize, factor: &mut [f64]) -> f64 {
        let n = factor.len();
        // Shrink noisy contexts toward their shorter prefixes. Smooth GC
        // by penalizing adjacent differences; no extrapolated tail slopes.
        for i in 0..n {
            if axis == GC {
                self.matrix[i][i] += 0.05;
                if i > 0 {
                    self.link(i - 1, i, 36.);
                }
            } else {
                self.matrix[i][i] += 0.25;
                for j in (i / 16 * 16)..i {
                    self.link(i, j, if i / 4 == j / 4 { 1.5 } else { 0.12 });
                }
            }
        }
        // Positive definite after regularization. Solve the small normal
        // equations in place, damping simultaneous updates across factors.
        let Self {
            matrix: mut m,
            rhs: mut b,
        } = self;
        for i in 0..n {
            let pivot_rhs = b[i];
            let (head, tail) = m.split_at_mut(i + 1);
            let pivot = &head[i];
            for (row, rhs) in tail.iter_mut().zip(&mut b[i + 1..]) {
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
            for j in i + 1..n {
                b[i] -= m[i][j] * b[j];
            }
            b[i] /= m[i][i];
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
        let mut model = Model::default();
        model.factors[GC] = vec![0.; 101];
        model.factors[GC][50] = 4f64.ln();
        let evidence = [a, b].map(|context| Evidence {
            target: usize::from(context == b),
            context,
            ..Default::default()
        });
        let weights = placement_weights(&evidence, &[], &model);
        let mut classes = Classes::new(2);
        classes.add_weighted(weights, 30);
        assert!(classes.fit(&[100., 100.]).counts[0] > 29.99);
    }

    #[test]
    fn exposure_sums_all_legal_windows_conditioned_on_fitting_spans() -> Result<()> {
        let targets = [b"AAATTT".to_vec(), b"AA".to_vec()];
        let hist = [0, 0, 0, 1, 3, 0, 0, 1000];
        let mut effective = effective_lengths(&targets, &hist);
        assert_eq!(effective, [3.25, 2.]);
        let mut model = Model::default();
        model.factors[0] = vec![0.; 64];
        model.factors[0][0] = 3f64.ln();
        model.adjust(
            &targets,
            &hist,
            &[[20, 10], [0, 0]],
            &mut effective,
            MemoryLimit::default(),
        )?;
        // One AAA per legal length on each strand gets two extra units.
        assert!((effective[0] - 5.25).abs() < 1e-10);
        assert_eq!(effective[1], 2.);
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
        let model = training.fit(&targets, &hist, &mut lengths, MemoryLimit::default())?;
        assert_eq!(lengths, [7., 7.]);
        assert!(model.factors.iter().all(Vec::is_empty));
        Ok(())
    }
}
