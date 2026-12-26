//! Test for a change in abundance downstream of a complete coding region.
use super::{Extender, Handle, Transcript, MAX_BRANCHES};
use crate::{representatives::translated_span, Config};

impl Extender<'_> {
    fn terminal_shift(&self, body: Handle, tail: Handle, emitted: &[bool]) -> bool {
        let g = self.graph;
        if g.span(body) < 2 * g.k || g.span(tail) <= g.k {
            return false;
        }
        let inner = g.segment(body);
        let outer = g.segment(tail);
        let depth = inner.mass / g.span(body) as u64;
        let limit = depth / 2;
        if depth < 8 || u64::from(g.support(body.rev())) > limit {
            return false;
        }
        // A dip can lead into a low-depth tail or into another abundant unit.
        // Round both comparisons against cutting the walk.
        if outer.mass.div_ceil(g.span(tail) as u64) > limit
            && outer.mass / (g.span(tail) as u64) < 2 * inner.mass.div_ceil(g.span(body) as u64)
        {
            return false;
        }
        let exits = g.outgoing(g.end(body));
        let votes = self.support.get(body, tail);
        // A minor arm can be a real alternative. Don't shorten it just
        // because most fragments on a shared exon follow another path.
        exits.len() <= MAX_BRANCHES
            && g.outgoing(g.end(body).rev()).len() <= MAX_BRANCHES
            && u64::from(votes) <= limit
            && !exits.iter().any(|&other| {
                other != tail && (emitted[other.index()] || self.support.get(body, other) >= votes)
            })
    }

    pub(super) fn terminate(
        &mut self,
        paths: &mut [Transcript],
        emitted: &[bool],
        read_len: usize,
        config: &Config,
    ) {
        let g = self.graph;
        let minimum = config.min_len.max(600);
        let extension = read_len.saturating_mul(2);
        let starts = config
            .orf_starts
            .unwrap_or_else(|| config.genetic_code.default_starts());
        for tx in paths {
            if tx.sequence.len() < minimum.saturating_add(extension)
                || tx.bridges != 0
                || !tx.path.windows(2).any(|p| {
                    self.terminal_shift(p[0], p[1], emitted)
                        || self.terminal_shift(p[1].rev(), p[0].rev(), emitted)
                })
                || tx.path.windows(3).any(|p| p[0] == p[2])
                || tx.path.iter().any(|&x| self.bridges.next(x).is_some())
            {
                continue;
            }
            let Some((reverse, cds)) = translated_span(&tx.sequence, config.genetic_code, starts)
            else {
                continue;
            };
            // Work from the outside in. Protect the stop and at least
            // one read length of untranslated sequence beyond it.
            let stop = if reverse {
                tx.sequence.len() - cds.start
            } else {
                cds.end
            } + 3;
            let mut kept = tx.sequence.len();
            for i in 1..tx.path.len() {
                let (body, tail) = if reverse {
                    (tx.path[i].rev(), tx.path[i - 1].rev())
                } else {
                    let j = tx.path.len() - i;
                    (tx.path[j - 1], tx.path[j])
                };
                kept -= g.span(tail);
                if kept < minimum || kept < stop.saturating_add(read_len) {
                    break;
                }
                if tx.sequence.len() - kept < extension
                    || 2 * cds.len() < kept
                    || !self.terminal_shift(body, tail, emitted)
                {
                    continue;
                }
                self.path.clear();
                self.path.extend_from_slice(if reverse {
                    &tx.path[i..]
                } else {
                    &tx.path[..tx.path.len() - i]
                });
                let (sequence, mass, bridges) = self.spell();
                if self.supported((kept - g.k) as u64, mass) {
                    debug_assert_eq!(sequence.len(), kept);
                    tx.sequence = sequence;
                    tx.mass = mass;
                    tx.bridges = bridges;
                    tx.path.clone_from(&self.path);
                }
                break;
            }
        }
    }
}
