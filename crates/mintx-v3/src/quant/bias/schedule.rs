// Exposure draws depend on target length and the shared histogram.
// Replay the identical ordered windows for equal lengths in one batch.
use super::Random;

const BUDGET: usize = 8192;
pub(super) const SEED: u64 = 314159;

pub(super) struct Schedule<'a> {
    len: usize,
    spans: &'a [(usize, u64)],
    positions: usize,
    mass: f64,
}

pub(super) struct Draws {
    pub(super) span: usize,
    pub(super) scale: f64,
    starts: usize,
    samples: usize,
}

impl Draws {
    pub(super) fn positions(self, rng: &mut Random) -> impl ExactSizeIterator<Item = usize> + '_ {
        (0..self.samples).map(move |j| {
            if self.samples < self.starts {
                rng.below(self.starts as u64) as usize
            } else {
                j
            }
        })
    }
}

impl<'a> Schedule<'a> {
    pub(super) fn new(len: usize, spans: &'a [(usize, u64)]) -> Option<Self> {
        let n = spans.partition_point(|&(span, _)| span <= len);
        if n == 0 {
            return None;
        }
        let spans = &spans[..n];
        let mut positions = 0usize;
        let mut mass = 0.;
        for &(span, count) in spans {
            let starts = len + 1 - span;
            positions = positions.saturating_add(starts);
            mass += starts as f64 * count as f64;
        }
        Some(Self {
            len,
            spans,
            positions,
            mass,
        })
    }

    pub(super) fn dense(&self) -> bool {
        self.positions.min(BUDGET) > self.len
    }

    // Allocate draws in histogram order, proportional to the number
    // of legal windows times the mass at each span.
    pub(super) fn draws(&self) -> impl Iterator<Item = Draws> + '_ {
        let sampled = self.positions > BUDGET;
        let mut cumulative = 0.;
        self.spans.iter().map(move |&(span, count)| {
            let starts = self.len + 1 - span;
            let before = cumulative;
            cumulative += starts as f64 * count as f64;
            let quota = |x: f64| (x / self.mass * BUDGET as f64).round() as usize;
            let draws = if sampled {
                quota(cumulative) - quota(before)
            } else {
                starts
            };
            // If a span's quota covers every start, integrate it once
            // with its full share of the mass, consuming no random draws.
            let scale = if !sampled {
                count as f64 / self.mass
            } else if draws > starts {
                draws as f64 / (BUDGET as f64 * starts as f64)
            } else {
                1. / BUDGET as f64
            };
            Draws {
                span,
                scale,
                starts,
                samples: draws.min(starts),
            }
        })
    }
}

// One bounded workspace per worker. Spans store exclusive ends into
// the flat positions array, including consecutive draws of one start.
#[derive(Default)]
pub(super) struct Windows {
    spans: Vec<(usize, usize, f64)>,
    starts: Vec<usize>,
}

impl Windows {
    pub(super) fn prepare(&mut self, schedule: &Schedule, copies: usize) -> Option<&Self> {
        if copies < 2 || schedule.positions <= BUDGET {
            return None;
        }
        self.spans.clear();
        self.starts.clear();
        self.spans.reserve(schedule.spans.len().min(BUDGET));
        self.starts.reserve(BUDGET);
        let mut rng = Random(SEED);
        for draws in schedule.draws() {
            if draws.samples != 0 {
                let (span, scale) = (draws.span, draws.scale);
                self.starts.extend(draws.positions(&mut rng));
                self.spans.push((span, self.starts.len(), scale));
            }
        }
        Some(self)
    }

    pub(super) fn groups(&self) -> impl Iterator<Item = (usize, &[usize], f64)> {
        let mut from = 0;
        self.spans.iter().map(move |&(span, end, scale)| {
            let starts = &self.starts[from..end];
            from = end;
            (span, starts, scale)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replay_respects_the_budget_and_does_not_reuse_stale_starts() {
        let spans = [(13, 4), (14, 1), (15, 5)];
        let mut windows = Windows::default();
        assert!(Schedule::new(12, &spans).is_none());
        let direct = Schedule::new(24, &spans).unwrap();
        assert!(windows.prepare(&direct, 8).is_none());
        for len in [4109, 5000, 8193, 4109] {
            let schedule = Schedule::new(len, &spans).unwrap();
            assert!(windows.prepare(&schedule, 1).is_none());
            let cached = windows.prepare(&schedule, 2).unwrap();
            assert!(cached.starts.len() <= BUDGET);
            let mut rng = Random(SEED);
            let mut groups = cached.groups();
            for draws in schedule.draws() {
                let (span, starts, scale) = groups.next().unwrap();
                assert_eq!(span, draws.span);
                assert_eq!(scale.to_bits(), draws.scale.to_bits());
                assert!(starts.iter().copied().eq(draws.positions(&mut rng)));
            }
            assert!(groups.next().is_none());
        }
    }
}
