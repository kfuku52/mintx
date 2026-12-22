//! Dense repeat regions can have hundreds of paths containing the same
//! segments. Cache transcript membership of ordered pairs as sparse bitsets.
use std::collections::HashMap;

use super::{Handle, Transcript};
use crate::paths::key;

type Mask = Vec<(usize, u64)>;
type Posting = Vec<(usize, usize)>;
pub(super) struct Dense {
    pairs: HashMap<(Handle, Handle), Mask>,
    repeated: Vec<bool>,
    intersection: Mask,
}

impl Dense {
    pub fn new(n: usize, posting: &[Posting]) -> Self {
        let mut repeated = vec![false; n];
        for ids in posting {
            for w in ids.windows(2) {
                if w[0].0 == w[1].0 {
                    repeated[w[0].0] = true;
                }
            }
        }
        Self {
            pairs: HashMap::new(),
            repeated,
            intersection: vec![],
        }
    }

    pub fn assign(
        &mut self,
        txs: &[Transcript],
        posting: &[Posting],
        path: &[Handle],
        out: &mut Vec<usize>,
    ) {
        for (j, w) in path.windows(2).enumerate() {
            let pair = key(w[0], w[1]);
            let mask = self
                .pairs
                .entry(pair)
                .or_insert_with(|| pair_mask(txs, posting, pair.0, pair.1));
            if j == 0 {
                self.intersection.clone_from(mask);
            } else {
                let mut k = 0;
                self.intersection.retain_mut(|(word, bits)| {
                    while k < mask.len() && mask[k].0 < *word {
                        k += 1;
                    }
                    if k == mask.len() || mask[k].0 != *word {
                        return false;
                    }
                    *bits &= mask[k].1;
                    *bits != 0
                });
            }
            if self.intersection.is_empty() {
                return;
            }
        }
        // Adjacent comparisons imply a single consistent orientation and
        // order when every segment has one position. Check repeats directly.
        for &(word, mut bits) in &self.intersection {
            while bits != 0 {
                let i = word * 64 + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                if !self.repeated[i]
                    || txs[i].path.iter().enumerate().any(|(pos, h)| {
                        h.index() == path[0].index() && super::anchored(&txs[i].path, pos, path, 0)
                    })
                {
                    out.push(i);
                }
            }
        }
    }
}

fn pair_mask(txs: &[Transcript], posting: &[Posting], a: Handle, b: Handle) -> Mask {
    let mut mask = Mask::new();
    let mut right = &posting[b.index()][..];
    for &(id, x) in &posting[a.index()] {
        while right.first().is_some_and(|&(i, _)| i < id) {
            right = &right[1..];
        }
        let tx = &txs[id].path;
        if right.iter().take_while(|&&(i, _)| i == id).any(|&(_, y)| {
            (x < y && tx[x] == a && tx[y] == b) || (y < x && tx[x] == a.rev() && tx[y] == b.rev())
        }) {
            let word = id / 64;
            if mask.last().is_none_or(|&(index, _)| index != word) {
                mask.push((word, 0));
            }
            mask.last_mut().unwrap().1 |= 1 << (id % 64);
        }
    }
    mask
}
