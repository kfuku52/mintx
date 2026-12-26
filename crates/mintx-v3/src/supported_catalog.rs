//! Rescue against a single retained witness. A union of local matches across
//! unrelated paths can explain away both ends of a real splice combination.
use anyhow::{ensure, Result};

use crate::{compact::Compact, graph::Handle, paths::Transcript, representatives::Choice};

pub(crate) fn select(g: &Compact, tx: &[Transcript], choices: &[Choice]) -> Result<Vec<bool>> {
    let mut keep = Vec::with_capacity(tx.len());
    for (i, choice) in choices.iter().enumerate() {
        let rep = choice.representative;
        // An external Assessment may have changed the selections.
        ensure!(
            choices.get(rep).is_some_and(|c| c.representative == rep),
            "invalid representative for tx{}",
            i + 1
        );
        let candidate = &tx[i];
        let witness = &tx[rep];
        keep.push(
            i == rep
                || choice.orf_aa > 0
                || candidate.sequence.len() >= witness.sequence.len()
                || !explained(&candidate.path, &witness.path, |tip, rival| {
                    // The divergent edge must be a real fork, not a bridge.
                    // Require one observation per unit of span and a repeated
                    // competing exit. Never threshold whole-transcript depth.
                    let span = g.span(tip);
                    g.end(tip.rev()) == g.end(rival.rev())
                        && g.outgoing(g.end(tip)).is_empty()
                        && span <= 4 * g.k
                        && g.segment(tip).mass == span as u64
                        && g.support(rival) >= 2
                }),
        );
    }
    Ok(keep)
}

// Anchor either end of the candidate to either end of the representative.
// Compare every oriented step. Only the last one may differ, and only if
// the representative continues beyond the shared stem with stronger support.
// For divergent tips require a shared transition: one common segment alone
// can be a shared exon between two independently supported terminal paths.
fn explained(path: &[Handle], rep: &[Handle], weak_tip: impl Fn(Handle, Handle) -> bool) -> bool {
    if path.is_empty() || path.len() > rep.len() {
        return false;
    }
    let step = |p: &[Handle], reverse: bool, i: usize| {
        if reverse {
            p[p.len() - 1 - i].rev()
        } else {
            p[i]
        }
    };
    let last = path.len() - 1;
    for a in [false, true] {
        for b in [false, true] {
            if (0..last).all(|i| step(path, a, i) == step(rep, b, i)) {
                let tip = step(path, a, last);
                let rival = step(rep, b, last);
                if tip == rival || (last >= 2 && weak_tip(tip, rival)) {
                    return true;
                }
            }
        }
    }
    false
}
