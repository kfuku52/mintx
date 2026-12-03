use std::hash::{BuildHasher, BuildHasherDefault, DefaultHasher};

use mintx_cdbg::UnitigGraph;

use super::ThreadedRead;

pub const CALIBRATION_WINDOWS: [usize; 3] = [512, 1024, 2048];
const MAX_SPAN_BIN: usize = CALIBRATION_WINDOWS[2];
const MIN_CALIBRATION_PAIRS: u64 = 1000;

#[derive(Debug)]
pub struct FragmentSpanAudit {
    bridge_spans: Vec<u64>,
    calibration_spans: [Vec<u64>; CALIBRATION_WINDOWS.len()],
}

impl Default for FragmentSpanAudit {
    fn default() -> Self {
        Self {
            bridge_spans: vec![0; MAX_SPAN_BIN + 1],
            calibration_spans: std::array::from_fn(|_| vec![0; MAX_SPAN_BIN + 2]),
        }
    }
}

impl FragmentSpanAudit {
    pub(super) fn observe_bridge(&mut self, span: usize) {
        if let Some(count) = self.bridge_spans.get_mut(span) {
            *count += 1;
        }
    }

    /// Calibrate on exact placements inside one unitig, before applying the
    /// pair cutoff. Right sequence is still in its original read orientation.
    pub fn observe_calibration(
        &mut self,
        left: &ThreadedRead,
        right: &ThreadedRead,
        left_seq: &[u8],
        right_seq: &[u8],
        graph: &UnitigGraph,
    ) {
        let ([unitig], [right_unitig]) = (left.path.as_slice(), right.path.as_slice()) else {
            return;
        };
        if unitig != right_unitig {
            return;
        }
        let len = graph.store.unitigs[unitig.id].len;
        let (Some(left_range), Some(right_range)) = (read_range(left, len), read_range(right, len))
        else {
            return;
        };
        if right_range.start < left_range.start || right_range.end < left_range.end {
            return;
        }
        let runway = len - left_range.start;
        let windows = CALIBRATION_WINDOWS.partition_point(|&window| runway >= window);
        if windows == 0 {
            return;
        }
        // Take the same sample regardless of worker count and merge order.
        let placement = (unitig.id, unitig.forward, left_range.start, right_range.end);
        if BuildHasherDefault::<DefaultHasher>::default().hash_one(placement) % 4 != 0 {
            return;
        }
        let span = right_range.end - left_range.start;
        if graph
            .store
            .sequence_range(unitig.id, unitig.forward, left_range)
            .is_ok_and(|sequence| sequence == left_seq)
            && graph
                .store
                .sequence_range(
                    unitig.id,
                    !unitig.forward,
                    len - right_range.end..len - right_range.start,
                )
                .is_ok_and(|sequence| sequence == right_seq)
        {
            self.calibration_spans[windows - 1][span.min(MAX_SPAN_BIN + 1)] += 1;
        }
    }

    pub(super) fn merge(&mut self, other: Self) {
        for (target, source) in self.bridge_spans.iter_mut().zip(other.bridge_spans) {
            *target += source;
        }
        for (target, source) in self
            .calibration_spans
            .iter_mut()
            .zip(other.calibration_spans)
        {
            for (bin, count) in target.iter_mut().zip(source) {
                *bin += count;
            }
        }
    }

    pub fn calibration_pairs(&self, cohort: usize) -> u64 {
        self.calibration_spans[cohort].iter().sum()
    }

    pub fn quantile(&self, cohort: usize, permille: u64) -> Option<usize> {
        let total = self.calibration_pairs(cohort);
        if total == 0 {
            return None;
        }
        let rank = (u128::from(total) * u128::from(permille)).div_ceil(1000);
        let mut cumulative = 0_u128;
        for (span, count) in self.calibration_spans[cohort].iter().enumerate() {
            cumulative += u128::from(*count);
            if cumulative >= rank {
                return (span <= MAX_SPAN_BIN).then_some(span);
            }
        }
        None
    }

    pub fn proposed_cutoff(&self) -> Option<usize> {
        let cohort = (0..CALIBRATION_WINDOWS.len() - 1).rev().find(|&cohort| {
            self.calibration_pairs(cohort) >= MIN_CALIBRATION_PAIRS
                && self.calibration_pairs(cohort + 1) >= MIN_CALIBRATION_PAIRS
        })?;
        let short = self.quantile(cohort, 995)?;
        let long = self.quantile(cohort + 1, 995)?;
        // Compare disjoint cohorts. Both must have headroom to measure the
        // proposed cutoff and agree to within 10% of the longer-window estimate.
        (short.max(long) < CALIBRATION_WINDOWS[cohort] && short.abs_diff(long) * 10 <= long)
            .then_some(long)
    }

    pub fn bridges_within(&self, cutoff: usize) -> Option<u64> {
        self.bridge_spans
            .get(..=cutoff)
            .map(|bins| bins.iter().sum())
    }
}

fn read_range(read: &ThreadedRead, unitig_len: usize) -> Option<std::ops::Range<usize>> {
    let start = read
        .first_unitig_offset
        .checked_sub(read.first_read_offset)?;
    let end = start.checked_add(read.read_len)?;
    (end <= unitig_len && start.checked_add(read.last_read_offset) == Some(read.last_unitig_offset))
        .then_some(start..end)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn proposes_only_when_the_two_cohorts_support_the_upper_tail() {
        let mut audit = FragmentSpanAudit::default();
        audit.calibration_spans[0][250] = 1000;
        audit.calibration_spans[1][255] = 993;
        assert_eq!(audit.proposed_cutoff(), None);
        audit.calibration_spans[1][262] = 7;
        assert_eq!(audit.proposed_cutoff(), Some(262));
        audit.calibration_spans[1][600] = 15;
        assert_eq!(audit.proposed_cutoff(), None);
        audit.calibration_spans[1][MAX_SPAN_BIN + 1] = 20;
        assert_eq!(audit.quantile(1, 995), None);
        audit.calibration_spans[1][MAX_SPAN_BIN + 1] = 0;
        audit.calibration_spans[1][600] = 0;
        audit.calibration_spans[2][900] = 1200;
        assert_eq!(audit.proposed_cutoff(), None);
        audit.calibration_spans[1][255] = 0;
        audit.calibration_spans[1][262] = 0;
        audit.calibration_spans[1][900] = 1000;
        assert_eq!(audit.proposed_cutoff(), Some(900));
    }
}
