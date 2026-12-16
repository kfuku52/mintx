//! Reciprocal suffix/prefix joins and terminal conflicts for read validation.
//! Consecutive orientations are reverse complements of each other (i ^ 1).

const BASE: u64 = 0x100000001b3;
const MAX_BUCKET: usize = 32;

fn hash(sequence: &[u8]) -> u64 {
    sequence
        .iter()
        .fold(0_u64, |h, &b| h.wrapping_mul(BASE).wrapping_add(b as u64))
}

struct PrefixIndex {
    prefixes: Vec<(u64, usize)>,
    present: Vec<u64>,
    power: u64,
}

impl PrefixIndex {
    fn new(sequences: &[&[u8]], ordinary: usize, minimum: usize) -> Self {
        // Both orientations of each ordinary parent and one orientation
        // per alternative contribute a prefix.
        let mut prefixes = Vec::with_capacity(ordinary + (sequences.len() - ordinary) / 2);
        for i in (0..ordinary).chain((ordinary + 1..sequences.len()).step_by(2)) {
            prefixes.push((hash(&sequences[i][..minimum]), i));
        }
        prefixes.sort_unstable();
        let mut present = vec![0_u64; (prefixes.len().next_power_of_two() / 2).max(1)];
        for &(h, _) in &prefixes {
            let (idx, mask) = Self::slot(h, present.len());
            present[idx] |= mask;
        }
        let power = (0..minimum).fold(1u64, |p, _| p.wrapping_mul(BASE));
        Self {
            prefixes,
            present,
            power,
        }
    }

    // Check three six-bit fields in one word before searching the sorted
    // index. Coincident bits are harmless. The full hash and overlap are
    // still checked on every hit.
    fn slot(hash: u64, words: usize) -> (usize, u64) {
        (
            (hash >> 32) as usize & (words - 1),
            (1u64 << ((hash >> 26) & 63))
                | (1u64 << ((hash >> 20) & 63))
                | (1u64 << ((hash >> 14) & 63)),
        )
    }

    fn candidates(&self, h: u64) -> &[(u64, usize)] {
        let (idx, mask) = Self::slot(h, self.present.len());
        if self.present[idx] & mask != mask {
            return &[];
        }
        let begin = self.prefixes.partition_point(|e| e.0 < h);
        let rest = &self.prefixes[begin..];
        &rest[..rest.partition_point(|e| e.0 == h)]
    }
}

#[derive(Clone, Copy)]
pub(super) struct AlternateEnd {
    pub source: usize,
    // Number of original bases from the edited position through the end.
    pub replaced: usize,
}

#[derive(Default)]
pub(super) struct Matches {
    pub blocked: Vec<bool>,
    pub exact: Vec<(usize, usize, usize)>,
    pub prefixes: Vec<(usize, usize, usize)>,
    pub disputed: Vec<(usize, usize, usize)>,
    pub nested: Vec<(usize, usize, usize)>,
}

#[cfg(test)]
fn joins(
    seqs: &[&[u8]],
    alternate_ends: &[AlternateEnd],
    min: usize,
    max: usize,
    novel: usize,
) -> Matches {
    joins_from::<false>(seqs, alternate_ends, min, max, novel, |_| true, |_| true)
}

/// Return one representative per reverse-complement pair of joins. All
/// supplied sequences must have room for the minimum overlap and novel flank.
/// After the ordinary orientations, alternative pairs expose only the
/// corrected suffix and its reverse-complement prefix.
/// A reciprocal exact match needs two eligible sources. All prefixes,
/// including those of ineligible parents, still compete for each source.
/// PAIRED_PREFIXES is only for the short search. Its exact matches must
/// still pass the independent paired-flank check before they can be joined.
pub(super) fn joins_from<const PAIRED_PREFIXES: bool>(
    seqs: &[&[u8]],
    alternate_ends: &[AlternateEnd],
    min: usize,
    max: usize,
    novel: usize,
    eligible: impl Fn(usize) -> bool,
    allow_nested: impl Fn(usize) -> bool,
) -> Matches {
    if seqs.is_empty() {
        return Matches::default();
    }
    let ordinary = seqs.len() - 2 * alternate_ends.len();
    let original = |i: usize| {
        if i < ordinary {
            i
        } else {
            alternate_ends[(i - ordinary) / 2].source
        }
    };
    let unconfirmed = |i: usize| {
        let alt = alternate_ends[(i - ordinary) / 2];
        seqs[i].len() - seqs[alt.source].len() + alt.replaced
    };
    let index = PrefixIndex::new(seqs, ordinary, min);
    let mut occupied = vec![false; ordinary];
    let mut disputed = Vec::new();
    let mut pending = Vec::new();
    let mut prefix_groups = Vec::new();
    let mut alternatives = vec![0u8; ordinary];
    let mut outgoing = vec![None; seqs.len()];
    let mut seen = vec![usize::MAX; seqs.len()];
    'source: for (i, &left) in seqs.iter().enumerate() {
        if (i >= ordinary && i % 2 == 1) || !eligible(i) {
            continue;
        }
        // A proposed edit can only rescue an otherwise unresolved end
        // with no ordinary match. Never override a choice or a conflict.
        if i >= ordinary && occupied[original(i)] {
            continue;
        }
        let tail = &left[left.len().saturating_sub(max)..];
        let mut h = hash(&tail[..min]);
        let mut edge: Option<(usize, usize)> = None;
        let mut tied = Vec::new();
        // Rolling the prefix-sized window across the suffix visits possible
        // overlap lengths from longest to shortest in linear time.
        for start in 0..=tail.len() - min {
            if start > 0 {
                h = h
                    .wrapping_mul(BASE)
                    .wrapping_add(tail[start + min - 1] as u64)
                    .wrapping_sub((tail[start - 1] as u64).wrapping_mul(index.power));
            }
            let candidates = index.candidates(h);
            if candidates.len() > MAX_BUCKET {
                // A skipped repetitive bucket cannot certify uniqueness.
                occupied[original(i)] = true;
                continue 'source;
            }
            let suffix = &tail[start..];
            for &(_, j) in candidates {
                if original(i) / 2 == original(j ^ 1) / 2
                    || (i >= ordinary && j >= ordinary)
                    || seen[j] == i
                {
                    continue;
                }
                if !seqs[j].starts_with(suffix) {
                    // A single terminal disagreement can be checked against
                    // reads later. Count every competing partner first.
                    let n = suffix.len() - 1;
                    if i < ordinary
                        && j < ordinary
                        && n >= min
                        && left.len() - suffix.len() >= novel
                        && seqs[j].len() >= n.saturating_add(novel)
                        && seqs[j].starts_with(&suffix[..n])
                    {
                        // A tie used to end this search immediately. Inspect
                        // the rest only to veto the new group, never to change
                        // eligibility for an existing repair.
                        if !tied.is_empty() {
                            continue 'source;
                        }
                        alternatives[i] = alternatives[i].saturating_add(1);
                        alternatives[j ^ 1] = alternatives[j ^ 1].saturating_add(1);
                        if alternatives[i] == 1 && alternatives[j ^ 1] == 1 {
                            disputed.push((i, j, n));
                        }
                        // Count weak and repetitive competitors above, even
                        // when they cannot participate in a longer repair.
                        if usize::from(alternatives[i]) <= MAX_BUCKET
                            && alternatives[j ^ 1] == 1
                            && allow_nested(i)
                            && allow_nested(j)
                        {
                            pending.push((i, j, n));
                        }
                    }
                    continue;
                }
                // A shorter periodic match must not manufacture a novel
                // flank when the longest match contains one of the parents.
                seen[j] = i;
                if left.len() - suffix.len() < novel || seqs[j].len() - suffix.len() < novel {
                    continue;
                }
                // Even before the proposed change the two parents must
                // already agree on the full minimum number of bases.
                let extension = if i >= ordinary {
                    unconfirmed(i)
                } else if j >= ordinary {
                    unconfirmed(j)
                } else {
                    0
                };
                if suffix.len() - min < extension {
                    continue;
                }
                occupied[original(i)] = true;
                if let Some((previous, n)) = edge {
                    // Several partners can start at the same offset and
                    // differ only in how far their sequences extend. Keep
                    // all of them for reciprocal checks in the paired pass.
                    if PAIRED_PREFIXES
                        && n == suffix.len()
                        && i < ordinary
                        && previous < ordinary
                        && j < ordinary
                    {
                        if tied.is_empty() {
                            tied.push(previous);
                        }
                        tied.push(j);
                        continue;
                    }
                    // Nested parents may spell the exact same extension.
                    // Retain its longest witness, never a distinct alternative.
                    if tied.is_empty()
                        && n > suffix.len()
                        && seqs[previous][n..] == seqs[j][suffix.len()..]
                    {
                        continue;
                    }
                    continue 'source;
                }
                edge = Some((j, suffix.len()));
            }
        }
        if tied.is_empty() {
            outgoing[i] = edge;
        } else if let Some((_, n)) = edge {
            prefix_groups.push((i, n, tied));
        }
    }
    // Exact matches, ambiguous ends and existing paired corrections
    // always take precedence over a disputed base.
    let free = |end: usize| !occupied[end] && alternatives[end] == 1;
    disputed.retain(|&(i, j, _)| free(i) && free(j ^ 1));
    // A partner can already have a shorter exact continuation in the
    // opposite direction. Preserve that join. A longer repair must spell
    // all of it, plus a full novel flank. Collect one vote site per source.
    let mut nested = Vec::new();
    for group in pending.chunk_by(|a, b| a.0 == b.0) {
        let (i, j, n) = group[0];
        if occupied[i] || group.len() != usize::from(alternatives[i]) {
            continue;
        }
        // The scan visits the longest overlap first. Every other partner
        // must give the same sequence starting at the disputed base.
        let compatible = group.iter().all(|&(_, partner, overlap)| {
            let reverse = partner ^ 1;
            let Some((other, span)) = outgoing[reverse] else {
                return false;
            };
            alternatives[reverse] == 1
                && other < ordinary
                && other / 2 != i / 2
                && seqs[partner][overlap..] == seqs[j][n..]
                && seqs[i ^ 1][overlap + 1..]
                    .strip_prefix(&seqs[other][span..])
                    .is_some_and(|extra| extra.len() >= novel)
        });
        if compatible {
            nested.push((i, j, n));
        }
    }
    let exact = outgoing
        .iter()
        .enumerate()
        .filter_map(|(i, &edge)| {
            let (j, n) = edge?;
            (i < (j ^ 1) && outgoing[j ^ 1] == Some((i ^ 1, n))).then_some((i, j, n))
        })
        .collect();
    let mut prefixes = Vec::new();
    for (i, n, mut group) in prefix_groups {
        // Every partner must independently choose this source in reverse.
        // A weak, disputed or ambiguous copy is not evidence of uniqueness.
        if alternatives[i] != 0
            || group
                .iter()
                .any(|&j| alternatives[j ^ 1] != 0 || outgoing[j ^ 1] != Some((i ^ 1, n)))
        {
            continue;
        }
        group.sort_unstable_by_key(|&j| seqs[j].len());
        if group.windows(2).all(|w| seqs[w[1]].starts_with(seqs[w[0]])) {
            // Only the tied side can nominate this pair. Its own outgoing
            // slot is empty, so the reciprocal scan cannot emit it again.
            prefixes.push((i, *group.last().unwrap(), n));
        }
    }
    for (busy, choices) in occupied.iter_mut().zip(alternatives) {
        *busy |= choices != 0;
    }
    Matches {
        exact,
        prefixes,
        disputed,
        nested,
        blocked: occupied,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use mintx_kmer::reverse_complement_sequence;

    fn orientations(records: &[Vec<u8>]) -> Vec<Vec<u8>> {
        records
            .iter()
            .flat_map(|s| [s.clone(), reverse_complement_sequence(s)])
            .collect()
    }

    fn exhaustive(
        seqs: &[&[u8]],
        min: usize,
        max: usize,
        novel: usize,
    ) -> Vec<(usize, usize, usize)> {
        let mut edges = Vec::new();
        for (i, &left) in seqs.iter().enumerate() {
            for (j, &right) in seqs.iter().enumerate() {
                if i / 2 == j / 2 {
                    continue;
                }
                let limit = max.min(left.len()).min(right.len());
                if let Some(n) = (min..=limit).rev().find(|&n| left.ends_with(&right[..n])) {
                    if left.len() - n >= novel && right.len() - n >= novel {
                        edges.push((i, j, n));
                    }
                }
            }
        }
        edges
            .iter()
            .copied()
            .filter(|&(i, j, n)| {
                if i >= (j ^ 1) {
                    return false;
                }
                let joined = [seqs[i], &seqs[j][n..]].concat();
                edges.iter().all(|&(a, b, m)| {
                    (a != i && b != j)
                        || (a == i && b == j)
                        || (m < n && [seqs[a], &seqs[b][m..]].concat() == joined)
                })
            })
            .collect()
    }

    fn random_dna(state: &mut u64, n: usize) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *state ^= *state << 13;
                *state ^= *state >> 7;
                *state ^= *state << 17;
                b"ACGT"[(*state & 3) as usize]
            })
            .collect()
    }

    #[test]
    fn prefix_filter_collisions_preserve_exact_hash_ranges() {
        // A single word holds all these prefixes, including duplicates.
        // The filter doesn't inspect the low 14 bits of the hash.
        let seqs: &[&[u8]] = &[b"A", b"C", b"A", b"T"];
        let index = PrefixIndex::new(seqs, seqs.len(), 1);
        assert_eq!(index.present.len(), 2);
        assert_eq!(index.present[0], 1);
        assert_eq!(index.candidates(65), [(65, 0), (65, 2)]);
        assert_eq!(index.candidates(84), [(84, 3)]);
        assert!(index.candidates(71).is_empty());
        let one = PrefixIndex::new(&seqs[..1], 1, 1);
        assert_eq!(one.candidates(65), [(65, 0)]);
        let (_, mask) = PrefixIndex::slot((63 << 26) | (32 << 20) | (1 << 14), 1);
        assert_eq!(mask, (1 << 63) | (1 << 32) | 2);
    }

    #[test]
    fn finds_internal_anchors_and_checks_both_ends() {
        let dna = random_dna(&mut 193319, 1400);
        for overlap in [99, 100, 101, 169, 208, 1000, 1001] {
            let left = dna[..200 + overlap].to_vec();
            let right = reverse_complement_sequence(&dna[200..]);
            let records = orientations(&[left.clone(), right.clone()]);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let actual = joins(&seqs, &[], 100, 1000, 100).exact;
            assert_eq!(actual, exhaustive(&seqs, 100, 1000, 100));
            assert_eq!(actual.len(), usize::from((100..=1000).contains(&overlap)));
        }
        // Different overlap lengths compete, including an exact-minimum
        // match that used to appear unique from one direction.
        for records in [
            [
                dna[..400].to_vec(),
                dna[300..680].to_vec(),
                dna[231..700].to_vec(),
            ],
            [
                dna[..400].to_vec(),
                dna[300..680].to_vec(),
                dna[10..508].to_vec(),
            ],
            [
                dna[..400].to_vec(),
                dna[99..680].to_vec(),
                dna[800..1100].to_vec(),
            ],
        ] {
            let records = orientations(&records);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            assert!(exhaustive(&seqs, 100, 1000, 100).is_empty());
            assert!(joins(&seqs, &[], 100, 1000, 100).exact.is_empty());
        }
    }

    #[test]
    fn identical_extension_from_nested_parents_is_one_choice() {
        let dna = random_dna(&mut 1909, 1000);
        let mut reads = [
            dna[..600].to_vec(),
            dna[440..].to_vec(),
            dna[500..].to_vec(),
        ];
        for mismatch in [false, true] {
            if mismatch {
                reads[2][200] = if reads[2][200] == b'A' { b'T' } else { b'A' };
            }
            let records = orientations(&reads);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let actual = joins(&seqs, &[], 100, 1000, 100).exact;
            assert_eq!(actual, exhaustive(&seqs, 100, 1000, 100));
            if mismatch {
                assert!(actual.is_empty());
            } else {
                assert_eq!(actual, [(0, 2, 160)]);
            }
        }
    }

    #[test]
    fn paired_prefixes_need_a_single_offset_and_unanimous_reverse_matches() {
        let dna = random_dna(&mut 5891, 800);
        let check = |extra: Option<Vec<u8>>, expected: bool| {
            let mut parents = vec![
                dna[272..550].to_vec(),
                dna[272..700].to_vec(),
                dna[272..620].to_vec(),
                dna[..300].to_vec(),
            ];
            parents.extend(extra);
            let records = orientations(&parents);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let run =
                |skip| joins_from::<true>(&seqs, &[], 20, 1000, 100, |i| i != skip, |_| false);
            assert!(joins(&seqs, &[], 20, 1000, 100).exact.is_empty());
            let paired = run(usize::MAX);
            assert!(paired.exact.is_empty());
            assert_eq!(paired.prefixes.contains(&(6, 2, 28)), expected);
            // The middle-length competitor also has to qualify.
            assert!(!run(5).prefixes.contains(&(6, 2, 28)));
        };
        check(None, true);
        check(Some(dna[278..620].to_vec()), false);
        // A second left continuation makes the reverse lookup ambiguous.
        let mut alternative = dna[..300].to_vec();
        alternative[110] = if alternative[110] == b'A' { b'C' } else { b'A' };
        check(Some(alternative), false);
        // A shorter directional disagreement found after the tied prefix
        // bucket must still veto the join.
        let mut disputed = dna[278..620].to_vec();
        disputed[21] = if disputed[21] == b'A' { b'C' } else { b'A' };
        check(Some(disputed), false);
    }

    #[test]
    fn rolling_overlaps_match_all_pairs_with_repeats_and_containments() {
        let mut state = 123_456;
        for i in 0..128 {
            let mut dna = random_dna(&mut state, 80);
            if i % 2 == 0 {
                dna[16..40].copy_from_slice(b"ACACACACACACACACACACACAC");
            }
            let reads = (0..7)
                .map(|_| {
                    let seed = random_dna(&mut state, 2);
                    let start = (seed[0] as usize + state as u8 as usize) % 45;
                    let len = 12 + seed[1] as usize % 19;
                    dna[start..start + len].to_vec()
                })
                .collect::<Vec<_>>();
            let records = orientations(&reads);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            for (min, max, novel) in [(2, 10, 2), (4, usize::MAX, 3), (6, 6, 6)] {
                let mut expected = exhaustive(&seqs, min, max, novel);
                assert_eq!(
                    joins(&seqs, &[], min, max, novel).exact,
                    expected,
                    "case {i}"
                );
                let eligible = |end: usize| end % 3 != i % 3;
                expected.retain(|&(a, b, _)| eligible(a) && eligible(b ^ 1));
                assert_eq!(
                    joins_from::<false>(&seqs, &[], min, max, novel, eligible, |_| false).exact,
                    expected,
                    "selected ends in case {i}"
                );
            }
        }
    }

    #[test]
    fn an_edit_cannot_supply_missing_overlap_or_resolve_competing_paths() {
        let dna = random_dna(&mut 4919, 370);
        let alt = [AlternateEnd {
            source: 0,
            replaced: 1,
        }];
        let same_parent = [AlternateEnd {
            source: 2,
            replaced: 1,
        }];
        let mut parent = dna[..181].to_vec();
        parent[180] = if parent[180] == b'A' { b'T' } else { b'A' };
        let alternative = dna[..208].to_vec();
        for start in [80, 81] {
            let records =
                orientations(&[parent.clone(), dna[start..].to_vec(), alternative.clone()]);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            // The corrected terminal base and 27 added bases must be in
            // addition to the 100 already matching bases.
            assert_eq!(
                joins(&seqs, &alt, 100, 200, 50).exact.len(),
                usize::from(start == 80)
            );
            // Reject proposals from two copies of the same parent.
            assert!(joins(&seqs, &same_parent, 100, 200, 50).exact.is_empty());
        }
        let mut competitor = parent[80..].to_vec();
        competitor.extend(random_dna(&mut 117, 100));
        let records = orientations(&[parent, dna[80..].to_vec(), competitor, alternative]);
        let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
        assert_eq!(joins(&seqs, &alt, 100, 200, 50).exact, [(0, 4, 101)]);
    }

    #[test]
    fn minimum_overlap_excludes_every_base_from_an_internal_edit_onward() {
        let dna = random_dna(&mut 518, 370);
        let mut parent = dna[..197].to_vec();
        parent[180] = if parent[180] == b'A' { b'T' } else { b'A' };
        let alt = [AlternateEnd {
            source: 0,
            replaced: 17,
        }];
        for start in [80, 81] {
            let records =
                orientations(&[parent.clone(), dna[start..].to_vec(), dna[..224].to_vec()]);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            assert_eq!(
                joins(&seqs, &alt, 100, 200, 50).exact.len(),
                usize::from(start == 80)
            );
        }
    }

    #[test]
    fn disputed_ends_need_one_partner_and_cannot_displace_an_exact_match() {
        let dna = random_dna(&mut 911, 370);
        let mut parent = dna[..181].to_vec();
        parent[180] = if parent[180] == b'A' { b'T' } else { b'A' };
        let partner = dna[80..].to_vec();
        let mut exact = parent[80..].to_vec();
        exact.extend(random_dna(&mut 812, 100));
        let mut rival = partner.clone();
        rival[125] = if partner[125] == b'T' { b'A' } else { b'T' };
        for (extra, count) in [(None, 1), (Some(rival), 0), (Some(exact), 0)] {
            let mut input = vec![parent.clone(), partner.clone()];
            input.extend(extra);
            let records = orientations(&input);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let result = joins(&seqs, &[], 100, 200, 50);
            assert_eq!(result.disputed.len(), count);
            if count == 1 {
                assert_eq!(result.disputed, [(0, 2, 100)]);
            }
        }
    }

    #[test]
    fn longer_repair_needs_one_continuation_containing_every_exact_choice() {
        let dna = random_dna(&mut 792, 700);
        let mut left = dna[..481].to_vec();
        left[480] = if left[480] == b'A' { b'C' } else { b'A' };
        let mut input = vec![
            left,
            dna[260..].to_vec(),
            dna[300..].to_vec(),
            dna[100..430].to_vec(),
        ];
        let check = |input: &[Vec<u8>], weak: Option<usize>| {
            let records = orientations(input);
            let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
            let run = |nested: bool| {
                joins_from::<false>(
                    &seqs,
                    &[],
                    100,
                    1000,
                    100,
                    |_| true,
                    |i| nested && Some(i / 2) != weak,
                )
            };
            let before = run(false);
            let after = run(true);
            assert_eq!(after.exact, before.exact);
            assert_eq!(after.disputed, before.disputed);
            assert_eq!(after.blocked, before.blocked);
            after.nested
        };
        assert_eq!(check(&input, None), [(0, 2, 220)]);
        input.swap(1, 2);
        assert_eq!(check(&input, None), [(0, 4, 220)]);
        // Ignoring a weak alternative cannot create a unique source.
        for weak in 0..3 {
            assert!(check(&input, Some(weak)).is_empty());
        }
        // A different continuation past the disputed base vetoes the site.
        input[1].pop();
        assert!(check(&input, None).is_empty());
        input[1].push(dna[699]);
        // One less novel base, or a disagreement outside the shared
        // overlap, makes the exact partner incompatible.
        input[3] = dna[99..430].to_vec();
        assert!(check(&input, None).is_empty());
        input[3] = dna[100..430].to_vec();
        input[3][0] = if dna[100] == b'A' { b'C' } else { b'A' };
        assert!(check(&input, None).is_empty());
        input.pop();
        assert!(check(&input, None).is_empty());
    }

    #[test]
    fn unresolved_repetitive_anchor_cannot_certify_uniqueness() {
        let dna = random_dna(&mut 777, 300);
        let mut reads = vec![dna[..150].to_vec(), dna[100..].to_vec()];
        for i in 0..=MAX_BUCKET {
            let mut repeat = dna[60..110].to_vec();
            repeat.extend(random_dna(&mut (i as u64 + 1), 90));
            reads.push(repeat);
        }
        let records = orientations(&reads);
        let seqs = records.iter().map(Vec::as_slice).collect::<Vec<_>>();
        assert!(!joins(&seqs, &[], 50, 100, 40)
            .exact
            .iter()
            .any(|e| e.0 == 0));
    }
}
