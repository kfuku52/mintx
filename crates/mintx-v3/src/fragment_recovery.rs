//! Phase a stalled seed through a crowded junction. Local depth alone can
//! pick a different transcript at each of several short shared segments.
use super::{Extender, Handle, MAX_BRANCHES, MAX_DOMINANT_BRANCHES, PHASE_BASES};

const STEPS: usize = 12;

impl Extender<'_> {
    /// Follow votes from the same long flank at every fork. An adjacent
    /// link witnesses the transition, even when a mate skips over a fork.
    fn flank_route(&self, start: Handle) -> Option<Vec<Handle>> {
        let g = self.graph;
        let mut route = Vec::with_capacity(STEPS + 1);
        route.push(start);
        let mut span = 0;
        let mut fork = false;
        for _ in 0..STEPS {
            let at = *route.last()?;
            let choices = g.outgoing(g.end(at));
            if choices.is_empty() || choices.len() > MAX_DOMINANT_BRANCHES {
                return None;
            }
            fork |= choices.len() > 1;
            let mut best = Handle::NONE;
            let (mut first, mut second) = (0, 0);
            for &x in choices {
                let votes = self.support.get(start, x);
                if votes > first {
                    best = x;
                    second = first;
                    first = votes;
                } else {
                    second = second.max(votes);
                }
            }
            if first < 3
                || first / 4 < second
                || self.support.get(at, best) < 2
                || route.iter().any(|h| h.index() == best.index())
                || g.segment(best).repeated_starts_only()
            {
                return None;
            }
            route.push(best);
            if g.span(best) > g.k {
                return fork.then_some(route);
            }
            span += g.span(best);
            if span > PHASE_BASES {
                return None;
            }
        }
        None
    }

    /// Require a fork seen from each flank, the same route in reverse,
    /// compatible junction depths and agreement with the entire walked
    /// suffix. Never drop an existing arm to make an extension fit.
    pub(super) fn recover_junction(&mut self, at: Handle, remaining: usize) -> Option<usize> {
        let g = self.graph;
        let v = g.end(at);
        if g.outgoing(v).is_empty()
            || g.outgoing(v).len().max(g.outgoing(v.rev()).len()) <= MAX_BRANCHES
        {
            return None;
        }
        let offset = self
            .path
            .iter()
            .rev()
            .take(STEPS)
            .position(|&x| g.span(x) > g.k)?;
        let suffix = &self.path[self.path.len() - 1 - offset..];
        let left = suffix[0];
        let route = self.flank_route(left)?;
        if !route.starts_with(suffix) {
            return None;
        }
        let new = &route[suffix.len()..];
        let right = *new.last()?;
        let (a, b) = (g.support(left.rev()), g.support(right));
        if a.min(b) < 2
            || a.max(b) > a.min(b).saturating_mul(3)
            || new.len() > remaining
            || new.iter().any(|x| self.on_path[x.index()])
            || !self
                .flank_route(right.rev())?
                .iter()
                .rev()
                .map(|x| x.rev())
                .eq(route.iter().copied())
        {
            return None;
        }
        for &x in new {
            self.on_path[x.index()] = true;
            self.path.push(x);
        }
        Some(new.len())
    }
}
