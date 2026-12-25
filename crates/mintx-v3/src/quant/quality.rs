//! Relative ungapped likelihoods. Factor out the probability of a match
//! at every called base, which is common to all placements of this read.
use mintx_kmer::complement_base;
use std::sync::OnceLock;

const SCALE: f64 = 16.0;

fn costs() -> &'static [u32; 256] {
    static COST: OnceLock<[u32; 256]> = OnceLock::new();
    COST.get_or_init(|| {
        std::array::from_fn(|q| {
            let phred = q.saturating_sub(33).min(60);
            let error = 10f64.powf(-(phred as f64) / 10.0).min(0.75);
            (SCALE * (3.0 * (1.0 - error) / error).ln()).round() as u32
        })
    })
}

pub(super) fn penalty(seq: &[u8], read: &[u8], qual: &[u8], reverse: bool) -> u32 {
    let cost = costs();
    let mut sum = 0u32;
    for (i, (&call, &q)) in read.iter().zip(qual).enumerate() {
        let base = if reverse {
            complement_base(seq[seq.len() - 1 - i])
        } else {
            seq[i]
        };
        if base != call && call != b'N' {
            sum = sum.saturating_add(cost[q as usize]);
        }
    }
    sum
}

// Keep alternatives within about six orders of magnitude of the best.
// Integer log costs let equivalent likelihood vectors collapse exactly.
pub(super) const MAX_DELTA: u32 = 14 * SCALE as u32;

pub(super) fn likelihood(delta: u32) -> f64 {
    (-(delta as f64) / SCALE).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn phred_odds_cancel_matches_and_follow_the_original_call() {
        let call = b"AGGT";
        let q = b"+I!I";
        let low = penalty(b"CGGT", call, q, false);
        assert!((likelihood(low) - 1.0 / 27.0).abs() < 0.002);
        assert_eq!(low, penalty(b"ACCG", call, q, true));
        assert!(penalty(b"AGGA", call, q, false) > low);
        assert_eq!(penalty(b"AGCT", call, q, false), 0);
        assert_eq!(penalty(b"AGGT", b"ANGT", q, false), 0);
    }
}
