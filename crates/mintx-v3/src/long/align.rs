//! Anchor-guided global edit alignments for nearly coextensive inserts.
//! Trace back only between exact matches. Refuse large unanchored gaps,
//! including stretches consistent with a separate exon.
use super::Platform;

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(super) enum Change {
    // Insert before offset. Insertion events precede votes at that base.
    Insert(usize, Vec<u8>),
    Base(usize, u8), // zero denotes a deletion
}

pub(super) fn consensus(template: &[u8], changes: Vec<Change>, voters: usize) -> Vec<u8> {
    partial_consensus(template, changes, voters, &[])
}

pub(super) fn partial_consensus(
    template: &[u8],
    mut changes: Vec<Change>,
    voters: usize,
    partial: &[std::ops::Range<usize>],
) -> Vec<u8> {
    changes.sort_unstable();
    let mut result = Vec::with_capacity(template.len());
    let mut calls = Vec::new();
    let mut i = 0;
    while i < changes.len() {
        let mut j = i + 1;
        while j < changes.len() && changes[j] == changes[i] {
            j += 1;
        }
        // Missing flanks abstain. An insertion before the last base + 1
        // is also observable at the boundary of a covered interval.
        let missing = partial
            .iter()
            .filter(|range| match &changes[i] {
                Change::Base(pos, _) => !range.contains(pos),
                Change::Insert(pos, _) => *pos < range.start || *pos > range.end,
            })
            .count();
        if j - i > (voters - missing) / 2 {
            calls.push(&changes[i]);
        }
        i = j;
    }
    calls.sort_by_key(|event| match event {
        Change::Insert(i, _) => (*i, 0),
        Change::Base(i, _) => (*i, 1),
    });
    let mut start = 0;
    for call in calls {
        match call {
            Change::Insert(pos, seq) => {
                result.extend_from_slice(&template[start..*pos]);
                result.extend_from_slice(seq);
                start = *pos;
            }
            Change::Base(pos, base) => {
                result.extend_from_slice(&template[start..*pos]);
                if *base != 0 {
                    result.push(*base);
                }
                start = pos + 1;
            }
        }
    }
    result.extend_from_slice(&template[start..]);
    result
}

#[derive(Default)]
pub(super) struct Aligner {
    costs: Vec<u16>,
    edits: Vec<Change>,
}

pub(super) struct Overlap {
    pub score: usize,
    pub range: std::ops::Range<usize>,
    pub edits: Vec<Change>,
}

impl Aligner {
    // The terminal anchors estimate how much sequence is missing from
    // each end. Try both flanks, then retry between well separated anchors
    // if the ends disagree (e.g. residual adapters).
    pub fn overlap(
        &mut self,
        target: &[u8],
        query: &[u8],
        anchors: &[(usize, usize)],
        k: usize,
        platform: Platform,
        clip: (usize, usize),
    ) -> Option<Overlap> {
        let &(a, b) = anchors.first()?;
        let &(x, y) = anchors.last()?;
        if x < a + k || y < b + k {
            return None;
        }
        let u = target.len() - x - k;
        let v = query.len() - y - k;
        for (prefix, suffix) in [(a.min(b), u.min(v)), (0, 0)] {
            let left = (a - prefix, b - prefix);
            let right = (u - suffix, v - suffix);
            let ct = left.0 + right.0;
            let cq = left.1 + right.1;
            if ct > clip.0 || cq > clip.1 {
                break;
            }
            let mut local = Vec::with_capacity(anchors.len());
            for &(i, j) in anchors {
                if i > x || j > y {
                    return None;
                }
                local.push((i.checked_sub(left.0)?, j.checked_sub(left.1)?));
            }
            let range = left.0..target.len() - right.0;
            if let Some((score, edits)) = self.align(
                &target[range.clone()],
                &query[left.1..query.len() - right.1],
                &local,
                k,
                platform,
            ) {
                return Some(Overlap {
                    score: score + ct + cq,
                    range,
                    edits,
                });
            }
        }
        None
    }

    // Coordinates are zero-based starts of exact matches in the template
    // and the oriented query. Overlapping anchors only contribute once.
    pub fn align(
        &mut self,
        template: &[u8],
        query: &[u8],
        anchors: &[(usize, usize)],
        k: usize,
        platform: Platform,
    ) -> Option<(usize, Vec<Change>)> {
        let limit = match platform {
            Platform::PacBio => 3,
            Platform::Auto => 12,
            Platform::OntCdna => 18,
            Platform::OntDrna => 22,
        };
        let budget = template.len().max(query.len()) * limit / 100;
        self.edits.clear();
        let (mut left, mut right, mut score, mut matches) = (0, 0, 0, 0);
        for &(a, b) in anchors {
            if a < left || b < right {
                continue;
            }
            let delta = self.gap(&template[left..a], &query[right..b], left, limit)?;
            score += delta;
            if score > budget {
                return None;
            }
            left = a + k;
            right = b + k;
            matches += 1;
        }
        if matches < 2 {
            return None;
        }
        score += self.gap(&template[left..], &query[right..], left, limit)?;
        if score > budget {
            return None;
        }
        Some((score, self.edits.clone()))
    }

    fn gap(&mut self, a: &[u8], b: &[u8], start: usize, limit: usize) -> Option<usize> {
        if a == b {
            return Some(0);
        }
        let size = a.len().max(b.len());
        if size > 384 || a.len().abs_diff(b.len()) > 4 + (size / 12).min(12) {
            return None;
        }
        let stride = b.len() + 1;
        let dp = &mut self.costs;
        dp.resize((a.len() + 1) * stride, 0);
        for (j, v) in dp[..stride].iter_mut().enumerate() {
            *v = j as u16;
        }
        for i in 1..=a.len() {
            let row = i * stride;
            dp[row] = i as u16;
            for j in 1..stride {
                let cell = row + j;
                let sub = dp[cell - stride - 1] + u16::from(a[i - 1] != b[j - 1]);
                dp[cell] = sub.min(1 + dp[cell - 1].min(dp[cell - stride]));
            }
        }
        let score = *dp.last()? as usize;
        if score > 4 + size * (limit + 4) / 100 {
            return None;
        }
        let (mut i, mut j) = (a.len(), b.len());
        let mut run = 0;
        while i > 0 || j > 0 {
            let cell = i * stride + j;
            if i > 0 && j > 0 && dp[cell] == dp[cell - stride - 1] + u16::from(a[i - 1] != b[j - 1])
            {
                i -= 1;
                j -= 1;
                if a[i] != b[j] {
                    self.edits.push(Change::Base(start + i, b[j]));
                    run += 1;
                } else {
                    run = 0;
                }
            } else if i > 0 && dp[cell] == dp[cell - stride] + 1 {
                i -= 1;
                self.edits.push(Change::Base(start + i, 0));
                run += 1;
            } else {
                let end = j;
                while j > 0 && dp[i * stride + j] == dp[i * stride + j - 1] + 1 {
                    j -= 1;
                }
                self.edits
                    .push(Change::Insert(start + i, b[j..end].to_vec()));
                run += end - j;
            }
            if run > 6 {
                return None;
            }
        }
        Some(score)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn missing_coverage_abstains_from_substitution_and_indel_votes() {
        let mut changes = Vec::new();
        for _ in 0..2 {
            changes.extend([
                Change::Base(1, b'G'),
                Change::Base(2, 0),
                Change::Insert(3, vec![b'C']),
            ]);
        }
        let partial = [4..7, 4..7];
        assert_eq!(
            partial_consensus(b"AAAAAAA", changes.clone(), 5, &partial),
            b"AGCAAAA"
        );
        assert_eq!(consensus(b"AAAAAAA", changes, 5), b"AAAAAAA");
    }

    #[test]
    fn traceback_round_trip_and_ties() {
        let mut align = Aligner::default();
        for (a, b) in [
            ("ACGCT", "TCATT"),
            ("TTAT", "ACTTAT"),
            ("ACCCAT", "AGT"),
            ("GC", ""),
            ("", "TAG"),
        ] {
            align.edits.clear();
            align.gap(a.as_bytes(), b.as_bytes(), 0, 18).unwrap();
            assert_eq!(
                consensus(a.as_bytes(), align.edits.clone(), 2),
                a.as_bytes()
            );
            assert_eq!(
                consensus(
                    a.as_bytes(),
                    [align.edits.clone(), align.edits.clone()].concat(),
                    3
                ),
                b.as_bytes()
            );
        }
    }
}
