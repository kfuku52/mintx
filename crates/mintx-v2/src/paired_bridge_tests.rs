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
        let stats = stitch_reciprocal_overlaps(&mut inf, cfg, &[], &[], enabled).unwrap();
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
    }
    write_pair_reads(&cfg, &seq, &distinct, false);
    check(&cfg, &inputs, true, false);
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
    let seqs = &[&seq[..210], &seq[190..400], &alt[..]];
    let evaluate = |bridges| {
        disputed::supported(seqs, vec![], bridges, vec![], &cfg)
            .unwrap()
            .bridges
    };
    assert_eq!(evaluate(vec![(0, 1, 20)]), vec![(0, 1, 20)]);
    assert!(evaluate(vec![(0, 1, 20), (0, 2, 20)]).is_empty());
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
        let stats = stitch_reciprocal_overlaps(&mut inf, cfg, &[], &[], enabled).unwrap();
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
    // A source skipped for low pair support could still claim the
    // same right partner if its own last base were clipped.
    let mut rival = parent(&[&seq[450..639], &left.sequence[190..]].concat());
    rival.pair_support = 1;
    parents.push(rival);
    check(&cfg, &parents, true, false);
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
    let supported =
        disputed::supported(seqs, vec![], vec![(0, 1, 21)], vec![(2, 1, 20)], &cfg).unwrap();
    assert_eq!(supported.bridges, [(0, 1, 21)]);
    assert_eq!(supported.repaired, 0);
    fs::remove_dir_all(dir).unwrap();
}
