use super::*;
use crate::tests::{low_k_thread_test_config, paired_stitch_parent};
use std::fs;

fn dna() -> Vec<u8> {
    let mut state = 581_u64;
    (0..650)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            b"ACGT"[(state >> 19) as usize & 3]
        })
        .collect()
}

fn write_pair_reads(config: &Config, seq: &[u8], offsets: &[(usize, usize)], inward: bool) {
    let mut sides = [String::new(), String::new()];
    for (i, &(l, r)) in offsets.iter().enumerate() {
        let a = seq[l..l + 80].to_vec();
        let b = if inward {
            reverse_complement_sequence(&seq[r - 80..r])
        } else {
            seq[r - 80..r].to_vec()
        };
        // Swap the mates of the second input pair.
        for (m, v) in [a, b].into_iter().enumerate() {
            let side = m ^ (i % 2);
            let read = String::from_utf8(v).unwrap();
            sides[side].push_str(&format!(
                "@pair{i}/{}\n{read}\n+\n{}\n",
                side + 1,
                "I".repeat(80)
            ));
        }
    }
    fs::write(&config.left, &sides[0]).unwrap();
    fs::write(config.right.as_ref().unwrap(), &sides[1]).unwrap();
}

#[test]
fn short_overlaps_require_distinct_inward_fragments_and_retain_parents() {
    let dir = std::env::temp_dir().join(format!("mintx-short-bridge-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut cfg = low_k_thread_test_config(&dir);
    cfg.k = 21;
    cfg.right = Some(dir.join("mate.fq"));
    cfg.revcomp_left = false;
    cfg.fragment_competitive_prune = true;
    cfg.reciprocal_overlap_stitch = true;
    cfg.discovery_min_pair_support = 2;
    cfg.paired_terminal_extension_rounds = 1;
    cfg.paired_terminal_extension_min_mate_kmers = 2;
    cfg.terminal_extension_min_support = 1;
    cfg.max_pair_fragment_bases = 273;

    let seq = dna();
    let canonical = |v: &[u8]| v.to_vec().min(reverse_complement_sequence(v));
    let parent = |s: &[u8]| {
        let mut t = paired_stitch_parent();
        t.sequence = s.to_vec();
        t.read_support = 1;
        t.pair_support = 4;
        t
    };
    let a = parent(&seq[..210]);
    let b = parent(&reverse_complement_sequence(&seq[190..400]));
    let inputs = vec![a.clone(), b.clone()];
    let check = |cfg: &Config, parents: &[Transcript], enabled: bool, expected: bool| {
        let mut inf = InferenceResult {
            transcripts: parents.to_vec(),
            ..Default::default()
        };
        let stats =
            stitch_reciprocal_overlaps(&mut inf, cfg, &[], &Default::default(), enabled).unwrap();
        assert_eq!(stats.accepted, usize::from(expected));
        assert_eq!(inf.transcripts.len(), parents.len() + usize::from(expected));
        for (tx, p) in inf.transcripts.iter().zip(parents) {
            assert_eq!(tx.sequence, canonical(&p.sequence));
        }
        if expected {
            assert_eq!(stats.paired_bridges, Some(1));
            assert_eq!(
                inf.transcripts.last().unwrap().sequence,
                canonical(&seq[..400])
            );
        }
    };
    let distinct = [(65, 330), (61, 334)];
    write_pair_reads(&cfg, &seq, &distinct, true);
    for threads in [1, 4] {
        cfg.threads = threads;
        check(&cfg, &inputs, true, true);
        check(&cfg, &inputs, false, false);
    }
    cfg.max_pair_fragment_bases = 272;
    check(&cfg, &inputs, true, false);
    cfg.max_pair_fragment_bases = 273;
    cfg.terminal_extension_min_support = 3;
    check(&cfg, &inputs, true, false);
    cfg.terminal_extension_min_support = 1;
    cfg.paired_terminal_extension_min_mate_kmers = 4;
    check(&cfg, &inputs, true, false);
    cfg.paired_terminal_extension_min_mate_kmers = 2;
    cfg.revcomp_left = true;
    check(&cfg, &inputs, true, false);
    cfg.revcomp_left = false;

    // The reverse-strand copy of b is a longer witness at the very same
    // offset. The full prefix must agree, including the far end.
    let mut short = parent(&seq[190..390]);
    let tied = [a.clone(), short.clone(), b.clone()];
    check(&cfg, &tied, true, true);
    check(&cfg, &tied, false, false);
    check(&cfg, &[b.clone(), short.clone(), a.clone()], true, true);
    short.pair_support = 3;
    check(&cfg, &[a.clone(), short.clone(), b.clone()], true, false);
    short.pair_support = 4;
    let last = short.sequence.last_mut().unwrap();
    *last = if *last == b'A' { b'C' } else { b'A' };
    check(&cfg, &[a.clone(), short, b.clone()], true, false);

    let mut weak = b.clone();
    weak.pair_support = 3;
    check(&cfg, &[a.clone(), weak], true, false);
    // A weak alternative still makes the suffix ambiguous.
    let mut rival = parent(&[&seq[190..210], &seq[400..590]].concat());
    rival.pair_support = 1;
    check(&cfg, &[a.clone(), b.clone(), rival], true, false);
    // Reducing the exact overlap to 19 cannot be rescued by the same pairs.
    check(&cfg, &[a, parent(&seq[191..400])], true, false);
    for offsets in [
        [(65, 330), (65, 330)],
        [(65, 330), (65, 334)],
        [(65, 330), (61, 330)],
    ] {
        write_pair_reads(&cfg, &seq, &offsets, true);
        check(&cfg, &inputs, true, false);
        check(&cfg, &tied, true, false);
    }
    write_pair_reads(&cfg, &seq, &distinct, false);
    check(&cfg, &inputs, true, false);
    check(&cfg, &tied, true, false);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn nested_repairs_keep_exact_joins_and_need_distinct_read_starts() {
    let dir = std::env::temp_dir().join(format!("mintx-nested-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut cfg = low_k_thread_test_config(&dir);
    cfg.k = 27;
    cfg.right = Some(dir.join("mate.fq"));
    cfg.revcomp_left = false;
    cfg.fragment_competitive_prune = true;
    cfg.discovery_min_pair_support = 2;
    cfg.paired_terminal_extension_rounds = 1;
    cfg.terminal_extension_min_support = 1;
    cfg.terminal_extension_dominance = 1.0;
    let seq = dna();
    let mut left = seq[..481].to_vec();
    left[480] = if left[480] == b'A' { b'C' } else { b'A' };
    let parents: Vec<_> = [
        left,
        reverse_complement_sequence(&seq[260..]),
        seq[300..].to_vec(),
        seq[100..430].to_vec(),
    ]
    .into_iter()
    .map(|sequence| {
        let mut parent = paired_stitch_parent();
        parent.sequence = sequence;
        parent.read_support = 3;
        parent.pair_support = 4;
        parent
    })
    .collect();
    let canonical = |s: &[u8]| s.to_vec().min(reverse_complement_sequence(s));
    for (threads, distinct) in [(1, false), (1, true), (4, true)] {
        cfg.threads = threads;
        let last = if distinct { 442 } else { 440 };
        write_pair_reads(&cfg, &seq, &[(440, 630), (441, 630), (last, 630)], true);
        let mut inf = InferenceResult {
            transcripts: parents.clone(),
            ..Default::default()
        };
        stitch_reciprocal_overlaps(&mut inf, &cfg, &[], &Default::default(), false).unwrap();
        let has = |s: &[u8]| inf.transcripts.iter().any(|t| t.sequence == canonical(s));
        assert!(has(&seq[100..]));
        assert_eq!(has(&seq), distinct);
        assert_eq!(
            inf.transcripts.len(),
            parents.len() + 1 + usize::from(distinct)
        );
        // A shared marker can never evict the original disputed site or
        // be counted twice when two new sites claim it.
        let seqs = &[seq.as_slice(), &seq[260..], &seq[300..]];
        let a = (0, 1, 220);
        let b = (0, 2, 180);
        let accepted = |old, new| {
            disputed::supported(seqs, old, new, Default::default(), None, &cfg)
                .unwrap()
                .disputed
        };
        assert!(accepted(vec![], vec![a, b]).is_empty());
        assert_eq!(accepted(vec![a], vec![b]).len(), usize::from(distinct));
        if distinct {
            assert_eq!(accepted(vec![a], vec![b]), [a]);
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn shared_flank_markers_cannot_vote_for_two_bridges() {
    let dir = std::env::temp_dir().join(format!("mintx-shared-bridge-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut cfg = low_k_thread_test_config(&dir);
    cfg.k = 21;
    cfg.max_pair_fragment_bases = 300;
    cfg.right = Some(dir.join("mate.fq"));
    cfg.discovery_min_pair_support = 2;
    cfg.paired_terminal_extension_rounds = 1;
    cfg.paired_terminal_extension_min_mate_kmers = 2;
    cfg.terminal_extension_min_support = 1;
    cfg.fragment_competitive_prune = true;
    let seq = dna();
    write_pair_reads(&cfg, &seq, &[(65, 330), (61, 334)], true);
    let alt = [&seq[190..210], &seq[400..590]].concat();
    let seqs = &[
        &seq[..210],
        &seq[190..400],
        &alt[..],
        &seq[..209],
        &seq[189..380],
    ];
    let evaluate = |bridges, prefixes| {
        disputed::supported(
            seqs,
            vec![],
            vec![],
            overlap::Matches {
                exact: bridges,
                prefixes,
                ..Default::default()
            },
            None,
            &cfg,
        )
        .unwrap()
        .bridges
    };
    let old = (0, 1, 20);
    let shared = (0, 2, 20);
    let shifted = (3, 4, 20);
    assert_eq!(evaluate(vec![old], vec![]), [old]);
    assert!(evaluate(vec![old, shared], vec![]).is_empty());
    assert_eq!(evaluate(vec![old], vec![shared]), [old]);
    // With a one-base shift, the two grids have no markers in common
    // but the same fragments support both. Give priority to the original
    // bridge and never let one pair support both candidates.
    assert_eq!(evaluate(vec![], vec![shifted]), [shifted]);
    assert_eq!(evaluate(vec![old], vec![shifted]), [old]);
    assert!(evaluate(vec![], vec![old, shifted]).is_empty());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn disputed_short_bridge_needs_both_base_and_flank_evidence() {
    let dir = std::env::temp_dir().join(format!("mintx-short-repair-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut cfg = low_k_thread_test_config(&dir);
    cfg.k = 27;
    cfg.right = Some(dir.join("mate.fq"));
    cfg.revcomp_left = false;
    cfg.fragment_competitive_prune = true;
    cfg.reciprocal_overlap_stitch = true;
    cfg.discovery_min_pair_support = 2;
    cfg.paired_terminal_extension_rounds = 1;
    cfg.paired_terminal_extension_min_mate_kmers = 2;
    cfg.terminal_extension_min_support = 2;
    cfg.max_pair_fragment_bases = 268;

    let seq = dna();
    let canonical = |v: &[u8]| v.to_vec().min(reverse_complement_sequence(v));
    let parent = |s: &[u8]| {
        let mut t = paired_stitch_parent();
        t.sequence = s.to_vec();
        t.read_support = 1;
        t.pair_support = 4;
        t
    };
    // Only 20 shared bases before the final mismatch. A marker for the
    // disputed base must therefore include seven bases from the left flank.
    let mut left = parent(&seq[..211]);
    left.sequence[210] = if seq[210] == b'A' { b'C' } else { b'A' };
    let right = parent(&reverse_complement_sequence(&seq[190..420]));
    let mut parents = vec![left.clone(), right];
    let check = |cfg: &Config, parents: &[Transcript], enabled: bool, expected: bool| {
        let mut inf = InferenceResult {
            transcripts: parents.to_vec(),
            ..Default::default()
        };
        let stats =
            stitch_reciprocal_overlaps(&mut inf, cfg, &[], &Default::default(), enabled).unwrap();
        assert_eq!(
            stats.paired_bridges,
            enabled.then_some(usize::from(expected))
        );
        assert_eq!(stats.accepted, usize::from(expected));
        for (tx, p) in inf.transcripts.iter().zip(parents) {
            assert_eq!(tx.sequence, canonical(&p.sequence));
        }
        if expected {
            assert_eq!(
                inf.transcripts.last().unwrap().sequence,
                canonical(&seq[..420])
            );
        }
    };
    let flanks = [(70, 330), (66, 334)];
    let votes = [(170, 370), (171, 371), (172, 372)];
    write_pair_reads(&cfg, &seq, &flanks, true);
    check(&cfg, &parents, true, false);
    write_pair_reads(&cfg, &seq, &votes, true);
    check(&cfg, &parents, true, false);
    let both = [flanks.as_slice(), votes.as_slice()].concat();
    write_pair_reads(&cfg, &seq, &both, true);
    check(&cfg, &parents, false, false);
    for threads in [1, 4] {
        cfg.threads = threads;
        check(&cfg, &parents, true, true);
        parents.reverse();
    }
    cfg.max_pair_fragment_bases = 267;
    check(&cfg, &parents, true, false);
    cfg.max_pair_fragment_bases = 268;
    // A weaker copy in the same register spells exactly the same
    // extension. Its complete suffix, including the old base, must match.
    let mut copy = parent(&left.sequence[10..]);
    copy.pair_support = 1;
    parents.push(copy.clone());
    check(&cfg, &parents, true, true);
    parents.pop();
    *copy.sequence.last_mut().unwrap() = b'N';
    parents.push(copy);
    check(&cfg, &parents, true, false);
    parents.pop();
    // A source skipped for low pair support could still claim the
    // same right partner if its own last base were clipped.
    let mut rival = parent(&[&seq[450..639], &left.sequence[190..]].concat());
    rival.pair_support = 1;
    parents.push(rival);
    check(&cfg, &parents, true, false);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn noisy_first_cycle_needs_entire_reads_and_independent_flank_pairs() {
    let dir = std::env::temp_dir().join(format!("mintx-noisy-repair-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut cfg = low_k_thread_test_config(&dir);
    cfg.k = 21;
    cfg.right = Some(dir.join("mate.fq"));
    cfg.discovery_min_pair_support = 2;
    cfg.paired_terminal_extension_rounds = 1;
    cfg.paired_terminal_extension_min_mate_kmers = 2;
    cfg.terminal_extension_min_support = 1;
    cfg.terminal_extension_dominance = 1.0;
    cfg.fragment_competitive_prune = true;
    cfg.max_pair_fragment_bases = 300;

    let seq = dna();
    let mut left = seq[..220].to_vec();
    left[219] = if seq[219] == b'A' { b'C' } else { b'A' };
    let left_rc = reverse_complement_sequence(&left);
    let seqs: &[&[u8]] = &[&left, &left_rc, &seq[190..420]];
    let edge = (0, 2, 29);
    let accepted = |cfg: &Config, noisy_mate| {
        let result = disputed::supported(
            seqs,
            vec![],
            vec![],
            overlap::Matches {
                disputed: vec![edge],
                ..Default::default()
            },
            noisy_mate,
            cfg,
        )
        .unwrap();
        assert_eq!(result.disputed.len(), result.repaired);
        result.disputed == [edge]
    };
    let cross = [(65, 330), (61, 334)];
    let write = |pairs: usize, stops: &[&[u8]], through: &[u8], swap: bool| {
        write_pair_reads(&cfg, &seq, &cross[..pairs], true);
        let right = cfg.right.as_ref().unwrap();
        let mut files = [fs::read(&cfg.left).unwrap(), fs::read(right).unwrap()];
        let mate = reverse_complement_sequence(&seq[275..355]);
        for (i, reads) in stops
            .iter()
            .map(|stop| [&seq[50..130], *stop])
            .chain([[through, mate.as_slice()]])
            .enumerate()
        {
            for (side, read) in reads.into_iter().enumerate() {
                let out = &mut files[side ^ usize::from(swap)];
                writeln!(out, "@extra{i}").unwrap();
                out.extend_from_slice(read);
                writeln!(out, "\n+\n{}", "I".repeat(read.len())).unwrap();
            }
        }
        fs::write(&cfg.left, &files[0]).unwrap();
        fs::write(right, &files[1]).unwrap();
    };
    let stop = &left_rc[..80];
    let through = &seq[190..270];
    for swap in [false, true] {
        write(2, &[stop], through, swap);
        assert!(accepted(&cfg, Some(usize::from(!swap))));
        assert!(!accepted(&cfg, Some(usize::from(swap))));
        assert!(!accepted(&cfg, None));
        let mut strict = cfg.clone();
        strict.terminal_extension_min_support = 2;
        assert!(!accepted(&strict, Some(usize::from(!swap))));
        strict.terminal_extension_min_support = 1;
        strict.terminal_extension_dominance = 3.0;
        assert!(!accepted(&strict, Some(usize::from(!swap))));
    }
    let mut shifted = vec![b'A'];
    shifted.extend_from_slice(stop);
    let mut wrong = through.to_vec();
    wrong[79] = b'N';
    let mut wrong_stop = stop.to_vec();
    wrong_stop[79] = b'N';
    for (pairs, stops, spanning) in [
        (1, vec![stop], through),
        (2, vec![], through),
        (2, vec![stop, stop], through),
        (2, vec![shifted.as_slice()], through),
        (2, vec![wrong_stop.as_slice()], through),
        (2, vec![stop], wrong.as_slice()),
        (2, vec![stop], &through[..70]),
    ] {
        write(pairs, &stops, spanning, false);
        assert!(!accepted(&cfg, Some(1)));
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn existing_markers_keep_priority_over_short_repairs() {
    let dir = std::env::temp_dir().join(format!("mintx-repair-priority-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut cfg = low_k_thread_test_config(&dir);
    cfg.k = 21;
    cfg.max_pair_fragment_bases = 300;
    cfg.right = Some(dir.join("mate.fq"));
    cfg.discovery_min_pair_support = 2;
    cfg.paired_terminal_extension_rounds = 1;
    cfg.paired_terminal_extension_min_mate_kmers = 2;
    cfg.terminal_extension_min_support = 1;
    cfg.fragment_competitive_prune = true;
    let seq = dna();
    write_pair_reads(&cfg, &seq, &[(65, 330), (61, 334)], true);
    let mut damaged = seq[..210].to_vec();
    damaged[209] = if damaged[209] == b'T' { b'C' } else { b'T' };
    let seqs: &[&[u8]] = &[&seq[..210], &seq[189..400], &damaged];
    let supported = disputed::supported(
        seqs,
        vec![],
        vec![],
        overlap::Matches {
            exact: vec![(0, 1, 21)],
            disputed: vec![(2, 1, 20)],
            ..Default::default()
        },
        None,
        &cfg,
    )
    .unwrap();
    assert_eq!(supported.bridges, [(0, 1, 21)]);
    assert_eq!(supported.repaired, 0);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn inset_witnesses_follow_raw_quality_coordinates_on_both_strands() {
    let dir = std::env::temp_dir().join(format!("mintx-end-witness-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut cfg = low_k_thread_test_config(&dir);
    cfg.k = 21;
    cfg.right = Some(dir.join("mate.fq"));
    cfg.revcomp_left = false;
    cfg.fragment_competitive_prune = true;
    cfg.reciprocal_overlap_stitch = true;
    cfg.discovery_min_pair_support = 2;
    cfg.paired_terminal_extension_rounds = 1;
    cfg.paired_terminal_extension_min_mate_kmers = 2;
    cfg.terminal_extension_min_support = 1;
    cfg.terminal_extension_dominance = 1.0;
    cfg.max_pair_fragment_bases = 300;
    let seq = dna();
    let mut old = seq[..240].to_vec();
    old[239] = if old[239] == b'A' { b'C' } else { b'A' };
    for (quality, third, accepted) in [(30, false, false), (35, false, true), (30, true, true)] {
        let mut reads = [Vec::new(), Vec::new()];
        for (i, (start, end)) in [(60, 240), (75, 279), (82, 270)]
            .into_iter()
            .take(if third { 3 } else { 2 })
            .enumerate()
        {
            let template = if i == 0 { &old } else { &seq };
            let mut right = reverse_complement_sequence(&template[end - 80..end]);
            if i == 1 {
                // An error just inside the far end must not break a later overlap.
                right[1] = if right[1] == b'A' { b'C' } else { b'A' };
            }
            for (mate, bases) in [&seq[start..start + 80], right.as_slice()]
                .into_iter()
                .enumerate()
            {
                let mut qual = vec![b'I'; 80];
                if mate == 1 {
                    qual[end - 240] = 33 + if i == 0 { 30 } else { quality };
                }
                let side = mate ^ (i % 2);
                let f = &mut reads[side];
                writeln!(f, "@w{i}/{}", side + 1).unwrap();
                f.extend_from_slice(bases);
                f.extend_from_slice(b"\n+\n");
                f.extend_from_slice(&qual);
                f.push(b'\n');
            }
        }
        fs::write(&cfg.left, &reads[0]).unwrap();
        fs::write(cfg.right.as_ref().unwrap(), &reads[1]).unwrap();
        for (flip, threads) in [(false, 1), (true, 4)] {
            cfg.threads = threads;
            let orient = |s: &[u8]| {
                if flip {
                    reverse_complement_sequence(s)
                } else {
                    s.to_vec()
                }
            };
            let mut parent = paired_stitch_parent();
            parent.sequence = orient(&old);
            parent.read_support = 2;
            parent.pair_support = 4;
            let mut inference = InferenceResult {
                transcripts: vec![parent],
                ..Default::default()
            };
            let ends = ReadExtensions {
                prefix_singleton: flip,
                suffix_singleton: !flip,
                extended: true,
            };
            let (stats, _) =
                extend_transcript_terminals_paired(&mut inference, &cfg, &[ends]).unwrap();
            assert_eq!(stats.bases, if accepted { 37 } else { 0 });
            assert_eq!(stats.displaced.len(), usize::from(accepted));
            assert_eq!(
                inference.transcripts[0].sequence,
                orient(if accepted { &seq[..277] } else { &old })
            );
        }
    }
    fs::remove_dir_all(dir).unwrap();
}
