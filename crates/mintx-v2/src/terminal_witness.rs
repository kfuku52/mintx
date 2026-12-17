//! Resolve a disagreement between a read ending at the singleton and
//! longer reads. Keep the overhangs linked to their own mate placements.
use super::{Config, EndSide, InferenceResult, TerminalInset};
use std::collections::HashSet;

// Keep the outer two cycles of a lone spanning read out of the next
// exact overlap. Even a high reported quality can mask a terminal error.
const EDGE_TRIM: usize = 2;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Mate {
    First,
    Second,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Placement {
    mate: Mate,
    quality: u8,
    span: usize,
}

// A single contiguous 2k match fixes the mate offset. The sampled mate
// screen alone allows separate matches at different offsets in a repeat.
pub(super) fn placement(
    mate: &[u8],
    transcript: &[u8],
    side: EndSide,
    overhang: &[u8],
    (source, quality): (Mate, &[u8]),
    k: usize,
    max_fragment: usize,
) -> Option<Placement> {
    if quality.len() != overhang.len()
        || (quality.len() > 1 && quality.iter().any(|&b| b < 33 + 20))
        || overhang
            .iter()
            .any(|&b| mintx_kmer::encode_base(b).is_none())
    {
        return None;
    }
    let width = 2 * k;
    let start = mate.len().checked_sub(width)? / 2;
    let marker = &mate[start..start + width];
    let inward = match side {
        EndSide::Prefix => mate.len() - start,
        EndSide::Suffix => start + width,
    };
    let offset = overhang.len() + inward;
    let limit = max_fragment.checked_sub(offset)?;
    let len = transcript.len().min(limit.saturating_add(width));
    let region = match side {
        EndSide::Prefix => &transcript[..len],
        EndSide::Suffix => &transcript[transcript.len() - len..],
    };
    let mut hits = region
        .windows(width)
        .enumerate()
        .filter(|(_, window)| window[..8] == marker[..8] && window[8..] == marker[8..]);
    let (pos, _) = hits.next()?;
    if hits.next().is_some() {
        return None;
    }
    let distance = match side {
        EndSide::Prefix => pos,
        EndSide::Suffix => len - width - pos,
    };
    Some(Placement {
        mate: source,
        quality: quality.last()?.saturating_sub(33).min(60),
        span: offset + distance,
    })
}

// A short fragment can have the inner read pointing out of the transcript.
// Its mate need not reach the existing sequence, but must confirm the read
// through a unique, exact overlap of at least two full k-mers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Overlap {
    start: usize,
    span: usize,
    quality: u8,
    covers_edit: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) enum Proof {
    Inward(Placement),
    Outward(Overlap),
}

pub(super) fn overlapping_pair(
    read: &[u8],
    (mate, reverse_mate): (&[u8], &[u8]),
    quality: &[u8],
    end: usize,
    k: usize,
    max_fragment: usize,
) -> Option<Overlap> {
    let tail = &read[end..];
    let width = 2 * k;
    if tail.len() <= k + EDGE_TRIM
        || read.len() <= width
        || reverse_mate.len() <= width
        || quality.len() != read.len()
        || quality[end] < 33 + 30
        || quality[end..].iter().any(|&q| q < 33 + 20)
        || tail.iter().any(|&b| mintx_kmer::encode_base(b).is_none())
    {
        return None;
    }
    let key = &read[read.len() - width..];
    let mut hits = reverse_mate
        .windows(width)
        .enumerate()
        .filter(|(_, w)| *w == key);
    let overlap = hits.next()?.0 + width;
    if hits.next().is_some()
        || overlap >= read.len().min(reverse_mate.len())
        || !read.ends_with(&reverse_mate[..overlap])
    {
        return None;
    }
    // Neither end of this fragment may vote again for the same marker.
    let marker = &read[end - k..end];
    if read.windows(k).filter(|w| *w == marker).count() != 1 || mate.windows(k).any(|w| w == marker)
    {
        return None;
    }
    let span = read.len() - overlap + reverse_mate.len();
    (span <= max_fragment).then_some(Overlap {
        start: end - k,
        span,
        quality: quality[end] - 33,
        covers_edit: overlap >= tail.len(),
    })
}

// Keep only one sequence, even at high depth. Agreement is checked up to
// the shorter of each pair of tails and only the common prefix is emitted.
#[derive(Debug, Clone)]
struct Outward {
    first: Overlap,
    different_start: bool,
    different_span: bool,
    covers_edit: bool,
    min_quality: u8,
    shortest: usize,
    longest: Vec<u8>,
}

impl Outward {
    fn add(&mut self, hit: Overlap, tail: Vec<u8>) {
        self.different_start |= hit.start != self.first.start;
        self.different_span |= hit.span != self.first.span;
        self.covers_edit |= hit.covers_edit;
        self.min_quality = self.min_quality.min(hit.quality);
        let shared = self.longest.len().min(tail.len());
        if self.longest[..shared] != tail[..shared] {
            self.shortest = 0;
        }
        self.shortest = self.shortest.min(tail.len());
        if self.longest.len() < tail.len() {
            self.longest = tail;
        }
    }

    fn resolve(
        &self,
        original: u8,
        stop: Placement,
        parent_len: usize,
        config: &Config,
    ) -> Option<Vec<u8>> {
        if !self.different_start
            || !self.different_span
            || !self.covers_edit
            || self.min_quality < stop.quality
            || self.shortest <= config.k + EDGE_TRIM
            || self.shortest - 1 > parent_len / 4
            || self.longest[0] == original
        {
            return None;
        }
        Some(self.longest[..self.shortest - EDGE_TRIM].to_vec())
    }
}

#[derive(Debug, Default, Clone)]
pub(super) struct Evidence {
    outward: Option<Box<Outward>>,
    reads: Vec<(Placement, Vec<u8>)>,
    rejected: bool,
}

// A read that stops at the disputed base contributes its first sequenced
// cycle. Measure how often that cycle disagrees with two independent reads
// that put the same base well inside the read. The two mates can behave
// very differently even when the input assigns all bases the same quality.
#[derive(Debug, Default, Clone, Copy)]
pub(super) struct FirstCycleNoise([bool; 2]);

impl FirstCycleNoise {
    pub(super) fn noisy_mate(self) -> Option<usize> {
        match self.0 {
            [true, false] => Some(0),
            [false, true] => Some(1),
            _ => None,
        }
    }

    pub(super) fn estimate(
        inference: &InferenceResult,
        insets: &[TerminalInset],
        witnesses: &[[Evidence; 2]],
        k: usize,
    ) -> Self {
        let mut seen = HashSet::new();
        let mut counts = [(0usize, 0usize); 2];
        for (inset, ends) in insets.iter().zip(witnesses) {
            if inset.bases != 1 {
                continue;
            }
            for (side, end) in ends.iter().enumerate() {
                let Some((source, disagrees)) = end.control(k) else {
                    continue;
                };
                // Several inferred paths can present the same inward anchor.
                let seq = &inference.transcripts[inset.parent].sequence;
                let key = if side == 0 {
                    mintx_kmer::encode_kmer(&seq[1..1 + k]).unwrap()
                } else {
                    let end = seq.len() - 1;
                    let bits = mintx_kmer::encode_kmer(&seq[end - k..end]).unwrap();
                    mintx_kmer::reverse_complement_bits(bits, k)
                };
                if seen.insert((source as usize, key)) {
                    let (n, errors) = &mut counts[source as usize];
                    *n += 1;
                    *errors += usize::from(disagrees);
                }
            }
        }
        // Require a majority across many distinct anchors. Sparse data
        // retain the quality-only decision.
        Self(counts.map(|(n, errors)| n >= 64 && errors > n / 2))
    }
}

impl Evidence {
    fn control(&self, k: usize) -> Option<(Mate, bool)> {
        let [a, b, c] = self.reads.as_slice() else {
            return None;
        };
        let mut ordered = [a, b, c];
        ordered.sort_unstable_by_key(|(_, tail)| tail.len());
        let [(stop, base), (other, short), (through, long)] = ordered;
        if base.len() != 1
            || short.len() <= k
            || short.len() == long.len()
            || short[0] != long[0]
            || stop.span == other.span
            || stop.span == through.span
            || other.span == through.span
        {
            return None;
        }
        Some((stop.mate, base[0] != long[0]))
    }

    pub(super) fn observe_outward(&mut self, hit: Overlap, tail: Vec<u8>) {
        let group = self.outward.get_or_insert_with(|| {
            Box::new(Outward {
                first: hit,
                different_start: false,
                different_span: false,
                covers_edit: false,
                min_quality: hit.quality,
                shortest: tail.len(),
                longest: Vec::new(),
            })
        });
        group.add(hit, tail);
    }

    pub(super) fn observe(
        &mut self,
        placement: Option<Placement>,
        mut tail: Vec<u8>,
        side: EndSide,
    ) {
        if self.rejected {
            return;
        }
        if let Some(hit) = placement.filter(|_| self.reads.len() < 3 && !tail.is_empty()) {
            if side == EndSide::Prefix {
                tail.reverse();
            }
            self.reads.push((hit, tail));
        } else {
            self.rejected = true;
            self.reads.clear();
        }
    }

    pub(super) fn resolve(
        &mut self,
        original: u8,
        parent_len: usize,
        config: &Config,
        noise: FirstCycleNoise,
    ) -> Option<Vec<u8>> {
        if self.rejected
            || config.terminal_extension_min_support != 1
            || config.terminal_extension_dominance > 1.0
        {
            return None;
        }
        // The separate outward search can only challenge an isolated
        // first-cycle stop. It cannot cast an ordinary vote or affect the
        // noise estimate, which uses only inward placements.
        if let [(stop, old)] = self.reads.as_slice() {
            if old == &[original] && noise.noisy_mate() == Some(stop.mate as usize) {
                return self
                    .outward
                    .as_ref()?
                    .resolve(original, *stop, parent_len, config);
            }
            return None;
        }
        self.reads.sort_unstable_by_key(|(_, tail)| tail.len());
        let (stop, old) = self.reads.first()?;
        let (through, tail) = self.reads.last()?;
        if old != &[original]
            || tail[0] == original
            || stop.span == through.span
            || tail.len() <= config.k + EDGE_TRIM
            || tail.len() - 1 > parent_len / 4
        {
            return None;
        }
        // With a consistently unreliable first cycle, an internal Q30
        // call can win a tie. A lower quality call still cannot win.
        let reliable_interior =
            noise.0[stop.mate as usize] && through.quality >= 30 && through.quality >= stop.quality;
        if self.reads.len() == 2 {
            if !reliable_interior && (through.quality < 30 || through.quality < stop.quality + 5) {
                return None;
            }
        } else {
            let (other, short) = &self.reads[1];
            // Require independent placements and agreement up to the last
            // base of the shorter witness. Only the longer read spans it.
            if other.span == through.span
                || other.span == stop.span
                || (short.len() <= config.k / 3
                    && !(reliable_interior
                        && short.len() > 2 * EDGE_TRIM
                        && noise.0[other.mate as usize]))
                || short.len() >= tail.len()
                || !tail.starts_with(&short[..short.len() - 1])
            {
                return None;
            }
        }
        let (_, mut tail) = self.reads.pop()?;
        tail.truncate(tail.len() - EDGE_TRIM);
        Some(tail)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::low_k_thread_test_config;
    use mintx_kmer::reverse_complement_sequence;

    fn config() -> Config {
        let mut config = low_k_thread_test_config(&std::env::temp_dir());
        config.k = 21;
        config.terminal_extension_min_support = 1;
        config.terminal_extension_dominance = 1.0;
        config
    }

    #[test]
    fn outward_repairs_need_independent_placements_and_unanimous_tails() {
        let c = config();
        let noise = FirstCycleNoise([false, true]);
        let tail = b"ATTGACCGAACTTGTGACTAAGTGGACCTTCAT";
        let a = Overlap {
            start: 10,
            span: 140,
            quality: 30,
            covers_edit: true,
        };
        let b = Overlap {
            start: 7,
            span: 142,
            covers_edit: false,
            ..a
        };
        let run = |x, y, other: &[u8], noise| {
            let mut e = Evidence::default();
            e.observe(
                Some(proof(Mate::Second, 220, 30)),
                vec![b'C'],
                EndSide::Suffix,
            );
            e.observe_outward(x, tail.to_vec());
            e.observe_outward(y, other.to_vec());
            e.resolve(b'C', 200, &c, noise)
        };
        let short = &tail[..29];
        assert_eq!(run(a, b, short, noise).unwrap(), &short[..27]);
        assert_eq!(run(b, a, short, noise).unwrap(), &short[..27]);
        assert!(run(a, b, short, FirstCycleNoise::default()).is_none());
        assert!(run(a, b, short, FirstCycleNoise([true, false])).is_none());
        assert!(run(a, a, short, noise).is_none());
        assert!(run(
            a,
            Overlap {
                start: a.start,
                ..b
            },
            short,
            noise
        )
        .is_none());
        assert!(run(a, Overlap { span: a.span, ..b }, short, noise).is_none());
        assert!(run(a, Overlap { quality: 29, ..b }, short, noise).is_none());
        assert!(run(
            Overlap {
                covers_edit: false,
                ..a
            },
            b,
            short,
            noise
        )
        .is_none());
        let mut different = short.to_vec();
        different[17] = b'G';
        assert_ne!(different[17], short[17]);
        assert!(run(a, b, &different, noise).is_none());
    }

    #[test]
    fn overlapping_mates_need_unique_exact_overlap_and_quality() {
        let dna = crate::tests::low_k_thread_dna(300, 982);
        let read = &dna[..100];
        let qual = [b'?'; 100];
        let check = |mate: &[u8], q: &[u8], limit| {
            overlapping_pair(
                read,
                (&reverse_complement_sequence(mate), mate),
                q,
                40,
                21,
                limit,
            )
        };
        let mate = &dna[36..136];
        assert!(check(mate, &qual, 136).unwrap().covers_edit);
        assert!(check(mate, &qual, 135).is_none());
        assert!(check(&dna[59..159], &qual, 200).is_none());
        assert!(check(&[mate, mate].concat(), &qual, 300).is_none());
        let mut bad = mate.to_vec();
        bad[0] = if bad[0] == b'A' { b'C' } else { b'A' };
        assert!(check(&bad, &qual, 200).is_none());
        for (i, q) in [(40, b'>'), (70, b'4')] {
            let mut low = qual;
            low[i] = q;
            assert!(check(mate, &low, 200).is_none());
        }
    }

    #[test]
    fn outward_pairs_repair_both_orientations_without_casting_inward_votes() {
        use crate::{
            collect_paired_terminal_round, repair_singleton_end, EndConsensus, ReadExtensions,
            TerminalEndIndex,
        };
        use std::fs;
        let dir =
            std::env::temp_dir().join(format!("mintx-overlapping-mates-{}", std::process::id()));
        fs::create_dir_all(&dir).unwrap();
        let mut c = low_k_thread_test_config(&dir);
        c.k = 21;
        c.revcomp_left = false;
        c.terminal_extension_min_support = 1;
        c.terminal_extension_dominance = 1.0;
        c.max_pair_fragment_bases = 500;
        let right = dir.join("right.fq");
        let seq = crate::tests::low_k_thread_dna(500, 1519);
        let mut old = seq[..301].to_vec();
        old[300] = if old[300] == b'A' { b'C' } else { b'A' };
        let mut files = [String::new(), String::new()];
        for (i, (read, mate)) in [
            (&old[80..180], &old[201..301]),
            (&seq[260..360], &seq[296..396]),
            (&seq[264..364], &seq[302..402]),
        ]
        .into_iter()
        .enumerate()
        {
            for (m, s) in [read.to_vec(), reverse_complement_sequence(mate)]
                .into_iter()
                .enumerate()
            {
                let raw = String::from_utf8(s).unwrap();
                files[m].push_str(&format!("@p{i}/{}\n{raw}\n+\n{}\n", m + 1, "?".repeat(100)));
            }
        }
        fs::write(&c.left, &files[0]).unwrap();
        fs::write(&right, &files[1]).unwrap();
        for (threads, flip) in [(1, false), (4, true)] {
            c.threads = threads;
            let orient = |s: &[u8]| {
                if flip {
                    reverse_complement_sequence(s)
                } else {
                    s.to_vec()
                }
            };
            let mut parent = crate::tests::paired_stitch_parent();
            parent.pair_support = 4;
            parent.read_support = 2;
            parent.sequence = orient(&old);
            let mut inference = InferenceResult {
                transcripts: vec![parent],
                ..Default::default()
            };
            let ends = ReadExtensions {
                extended: true,
                prefix_singleton: flip,
                suffix_singleton: !flip,
            };
            let index = TerminalEndIndex::build_paired(
                &inference,
                c.k,
                vec![TerminalInset {
                    parent: 0,
                    bases: 1,
                }],
                &[ends],
            );
            let mut votes = vec![EndConsensus::default(); 2];
            let mut evidence =
                collect_paired_terminal_round(&inference, &c, &right, &index, 100, 2, &mut votes)
                    .unwrap();
            let inward = if flip {
                &votes[1].prefix
            } else {
                &votes[1].suffix
            };
            assert_eq!(inward.len(), 1);
            assert_eq!(inward[0].iter().sum::<u32>(), 1);
            let mut resolve = |noise| {
                repair_singleton_end(
                    &inference.transcripts[0],
                    ends,
                    &votes[0],
                    &votes[1],
                    &mut evidence[0],
                    noise,
                    &c,
                )
            };
            assert!(resolve(FirstCycleNoise::default()).is_none());
            assert_eq!(
                resolve(FirstCycleNoise([false, true])).unwrap(),
                orient(&seq[..358])
            );

            // A second read-supported path ends at the same base, even
            // though it was never eligible for an inset query itself.
            let mut nested = crate::tests::paired_stitch_parent();
            nested.sequence = reverse_complement_sequence(&orient(&old[50..]));
            nested.read_support = 1;
            nested.pair_support = 0;
            inference.transcripts.push(nested);
            let index = TerminalEndIndex::build_paired(
                &inference,
                c.k,
                index.inset,
                &[ends, ReadExtensions::default()],
            );
            let mut votes = vec![EndConsensus::default(); 3];
            let evidence =
                collect_paired_terminal_round(&inference, &c, &right, &index, 100, 2, &mut votes)
                    .unwrap();
            let guarded = &evidence[0][usize::from(!flip)];
            assert!(guarded.outward.is_none());
            assert_eq!(guarded.reads.len(), 1);
        }
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn central_mate_marker_must_be_unique_and_inside_the_complete_fragment() {
        let transcript = b"ATTGCTGAACCGAACCCTTGGGCTAACCCTTTAAGCCCTGGAGGGCTTGCCACTGGACTTCGAATCTGCCTACGGACTACAAGCGACCGTTTAGGAT";
        let mate = &transcript[10..68];
        let tail = b"ATTACA";
        let q = b"5IIIID";
        let span = 68 + tail.len();
        for flip in [false, true] {
            let orient = |x: &[u8]| {
                if flip {
                    reverse_complement_sequence(x)
                } else {
                    x.to_vec()
                }
            };
            let side = if flip {
                EndSide::Suffix
            } else {
                EndSide::Prefix
            };
            let check = |s: &[u8], qual: &[u8], limit| {
                placement(
                    &orient(mate),
                    &orient(s),
                    side,
                    tail,
                    (Mate::First, qual),
                    21,
                    limit,
                )
            };
            assert_eq!(
                check(transcript, q, span),
                Some(Placement {
                    mate: Mate::First,
                    quality: 35,
                    span
                })
            );
            assert!(check(transcript, q, span - 1).is_none());
            assert!(check(transcript, b"4IIIID", span).is_none());
            assert!(check(transcript, b"IIIIIID", span).is_none());
            assert!(check(&transcript.repeat(2), q, 500).is_none());
        }
    }

    fn proof(mate: Mate, span: usize, quality: u8) -> Placement {
        Placement {
            mate,
            span,
            quality,
        }
    }

    fn control(disagree: bool, mate: Mate) -> Evidence {
        let mut e = Evidence::default();
        for (span, tail) in [
            (201, vec![b'A'; 24]),
            (133, vec![if disagree { b'C' } else { b'A' }]),
            (170, vec![b'A'; 22]),
        ] {
            e.observe(Some(proof(mate, span, 30)), tail, EndSide::Suffix);
        }
        e
    }

    #[test]
    fn first_cycle_controls_need_independent_internal_calls() {
        let e = control(true, Mate::Second);
        assert_eq!(e.control(21), Some((Mate::Second, true)));
        assert!(e.control(22).is_none());
        let mut duplicate = e.clone();
        duplicate.reads[1].0.span = 201;
        assert!(duplicate.control(21).is_none());
        let mut tied = e.clone();
        tied.reads[2].1.resize(24, b'A');
        assert!(tied.control(21).is_none());
        let mut mixed = e.clone();
        mixed.reads[2].1[0] = b'G';
        assert!(mixed.control(21).is_none());
        let mut rejected = e;
        rejected.observe(None, Vec::new(), EndSide::Suffix);
        assert!(rejected.control(21).is_none());
    }

    #[test]
    fn first_cycle_majority_counts_each_oriented_anchor_once_per_mate() {
        let k = 21;
        let mut inference = InferenceResult::default();
        let mut insets = Vec::new();
        let mut witnesses = Vec::new();
        for i in 0..64 {
            let mut tx = crate::tests::paired_stitch_parent();
            let anchor = mintx_kmer::decode_kmer(i as u128, k);
            tx.sequence = [
                vec![b'A'],
                anchor.clone(),
                vec![b'T'; 50],
                reverse_complement_sequence(&anchor),
                vec![b'C'],
            ]
            .concat();
            inference.transcripts.push(tx);
            insets.push(TerminalInset {
                parent: i,
                bases: 1,
            });
            witnesses.push([control(i < 32, Mate::First), control(true, Mate::Second)]);
        }
        let estimate = |ins: &[TerminalInset], votes: &[[Evidence; 2]]| {
            FirstCycleNoise::estimate(&inference, ins, votes, k).0
        };
        assert_eq!(estimate(&insets[..63], &witnesses[..63]), [false, false]);
        assert_eq!(estimate(&insets, &witnesses), [false, true]);
        // Many copies of the same path cannot turn a tie into a majority.
        for _ in 0..64 {
            insets.push(insets[0]);
            witnesses.push(witnesses[0].clone());
        }
        assert_eq!(estimate(&insets, &witnesses), [false, true]);
        // Prefix and reverse-complement suffix queries share this anchor.
        witnesses[63][1] = control(true, Mate::First);
        assert_eq!(estimate(&insets, &witnesses), [false, false]);
        witnesses[32][0] = control(true, Mate::First);
        assert_eq!(estimate(&insets, &witnesses), [true, false]);
        insets[32].bases = 2;
        assert_eq!(estimate(&insets, &witnesses), [false, false]);
    }

    #[test]
    fn noisy_first_cycle_can_break_only_a_supported_quality_tie() {
        assert_eq!(FirstCycleNoise([false, false]).noisy_mate(), None);
        assert_eq!(FirstCycleNoise([true, true]).noisy_mate(), None);
        assert_eq!(FirstCycleNoise([true, false]).noisy_mate(), Some(0));
        let noise = FirstCycleNoise([false, true]);
        assert_eq!(noise.noisy_mate(), Some(1));
        let tail = b"ATCTGACACTACGGCAACTTCCAT";
        let resolve = |mate, q, stop, extra: Option<(Mate, &[u8])>| {
            let mut e = Evidence::default();
            e.observe(Some(proof(mate, 121, stop)), vec![b'C'], EndSide::Suffix);
            e.observe(
                Some(proof(Mate::Second, 240, q)),
                tail.to_vec(),
                EndSide::Suffix,
            );
            if let Some((source, short)) = extra {
                e.observe(
                    Some(proof(source, 183, 30)),
                    short.to_vec(),
                    EndSide::Suffix,
                );
            }
            e.resolve(b'C', 128, &config(), noise)
        };
        assert_eq!(resolve(Mate::Second, 30, 30, None).unwrap(), &tail[..22]);
        assert!(resolve(Mate::First, 30, 30, None).is_none());
        assert!(resolve(Mate::Second, 29, 29, None).is_none());
        assert!(resolve(Mate::Second, 30, 31, None).is_none());
        for (mate, short, accepted) in [
            (Mate::Second, b"ATCTA".as_slice(), true),
            (Mate::First, b"ATCTA", false),
            (Mate::Second, b"ATCA", false),
            (Mate::Second, b"ATGTA", false),
        ] {
            assert_eq!(
                resolve(Mate::Second, 30, 30, Some((mate, short))).is_some(),
                accepted
            );
        }
    }

    #[test]
    fn without_calibration_quality_must_beat_the_stop_by_five() {
        let mut config = config();
        let seq = b"ATTACGGGCAAAATCATTGTGACG";
        let pair = |q, span, tail: &[u8], config: &Config, parent| {
            let mut e = Evidence::default();
            e.observe(
                Some(Placement {
                    mate: Mate::First,
                    quality: 25,
                    span: 150,
                }),
                vec![b'C'],
                EndSide::Suffix,
            );
            e.observe(
                Some(Placement {
                    mate: Mate::First,
                    quality: q,
                    span,
                }),
                tail.to_vec(),
                EndSide::Suffix,
            );
            e.resolve(b'C', parent, config, FirstCycleNoise::default())
        };
        assert_eq!(pair(30, 151, seq, &config, 92).unwrap(), &seq[..22]);
        assert!(pair(29, 151, seq, &config, 92).is_none());
        assert!(pair(35, 150, seq, &config, 92).is_none());
        assert!(pair(35, 151, seq, &config, 91).is_none());
        assert!(pair(35, 151, &seq[..23], &config, 92).is_none());
        config.terminal_extension_dominance = 1.1;
        assert!(pair(35, 151, seq, &config, 92).is_none());
        config.terminal_extension_dominance = 1.0;
        config.terminal_extension_min_support = 2;
        assert!(pair(35, 151, seq, &config, 92).is_none());
    }

    #[test]
    fn continuing_pairs_must_agree_before_the_shorter_read_stops() {
        let tail = b"ATCTGACACTACGGCAACTTCCAT";
        let check = |other: &[u8], span, extra: bool, side| {
            let mut evidence = Evidence::default();
            for (s, n) in [
                (tail.as_slice(), 231),
                (b"C".as_slice(), 152),
                (other, span),
            ] {
                let mut v = s.to_vec();
                if side == EndSide::Prefix {
                    v.reverse();
                }
                evidence.observe(
                    Some(Placement {
                        mate: Mate::First,
                        quality: 30,
                        span: n,
                    }),
                    v,
                    side,
                );
            }
            if extra {
                evidence.observe(None, vec![], side);
            }
            evidence.resolve(b'C', 128, &config(), FirstCycleNoise::default())
        };
        for side in [EndSide::Prefix, EndSide::Suffix] {
            assert_eq!(check(b"ATCTGACT", 173, false, side).unwrap(), &tail[..22]);
            assert!(check(b"ATGTGACT", 173, false, side).is_none());
            assert!(check(b"ATCTGAC", 173, false, side).is_none());
            assert!(check(b"ATCTGACT", 152, false, side).is_none());
            assert!(check(tail, 173, false, side).is_none());
            assert!(check(b"ATCTGACT", 173, true, side).is_none());
        }
    }
}
