//! Ground truth stays in the test. Exercise the production raw reader,
//! placement, evidence, path proposal, catalog protection and serialization.
use super::*;
use mintx_kmer::{decode_base, encode_base, reverse_complement_sequence as rc};
use std::io::Cursor;

pub(super) fn sequence(mut seed: u32, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            decode_base((seed >> 30) as u8)
        })
        .collect()
}

fn flip(seq: &[u8], sites: &[usize]) -> Vec<u8> {
    let mut s = seq.to_vec();
    for &pos in sites {
        s[pos] = decode_base(encode_base(s[pos]).unwrap() ^ 2);
    }
    s
}

#[derive(Default)]
pub(super) struct Library {
    pub(super) first: Vec<u8>,
    pub(super) second: Vec<u8>,
    n: usize,
}

impl Library {
    pub(super) fn add(&mut self, a: &[u8], b: Option<&[u8]>, mask: Option<usize>) {
        self.n += 1;
        for (i, seq) in std::iter::once(a).chain(b).enumerate() {
            let dest = if i == 0 {
                &mut self.first
            } else {
                &mut self.second
            };
            let mate = if b.is_none() {
                ""
            } else if i == 0 {
                "/1"
            } else {
                "/2"
            };
            writeln!(dest, "@r{}{mate}", self.n).unwrap();
            dest.extend_from_slice(seq);
            dest.extend_from_slice(b"\n+\n");
            let start = dest.len();
            dest.resize(start + seq.len(), b'I');
            if let Some(pos) = mask {
                dest[start + pos] = b'!';
            }
            dest.push(b'\n');
        }
    }

    fn tile(&mut self, seq: &[u8], insert: usize, stride: usize) {
        for (i, fragment) in seq.windows(insert).step_by(stride).enumerate() {
            // Both library directions. For PE, swap the two sequenced
            // ends instead of reversing their individual qualities.
            let a = &fragment[..100];
            let b = rc(&fragment[insert - 100..]);
            match (i % 2, insert == 100) {
                (0, true) => self.add(a, None, None),
                (_, true) => self.add(&b, None, None),
                (0, false) => self.add(a, Some(&b), None),
                (_, false) => self.add(&b, Some(a), None),
            }
        }
    }

    fn single_end_signals(&self) -> profile::Signals {
        assert!(self.second.is_empty());
        let mut reader = Reader::from_bufread(Box::new(Cursor::new(self.first.clone())));
        let mut survey = PhaseSurvey::default();
        while let Some(left) = reader.next_record().unwrap() {
            let n = left.seq.len();
            let mut fragment = Fragment { left, right: None };
            assert!(survey.observe(&mut fragment, n).unwrap());
        }
        survey.finish().unwrap()
    }

    fn phase(&self, seqs: &[&[u8]]) -> Vec<Vec<u8>> {
        let dir = tempfile::tempdir().unwrap();
        let first = dir.path().join("r1.fq");
        let second = dir.path().join("r2.fq");
        std::fs::write(&first, &self.first).unwrap();
        std::fs::write(&second, &self.second).unwrap();
        let fasta = dir.path().join("catalog.fa");
        let mut data = Vec::new();
        for (i, seq) in seqs.iter().enumerate() {
            writeln!(data, ">tx{} len={}", i + 1, seq.len()).unwrap();
            data.extend_from_slice(seq);
            data.push(b'\n');
        }
        std::fs::write(&fasta, data).unwrap();
        let run = Run {
            left: &first,
            right: (!self.second.is_empty()).then_some(second.as_path()),
            interleaved: false,
        };
        let bytes = derive(&[run], &fasta, None, MemoryLimit::default(), 1, None).unwrap();
        let mut reader = Reader::from_bufread(Box::new(Cursor::new(bytes)));
        let mut result = Vec::new();
        for (i, seq) in seqs.iter().enumerate() {
            let record = reader.next_record().unwrap().unwrap();
            assert_eq!(record.id, format!("tx{}.phased", i + 1));
            assert_eq!(record.seq.len(), seq.len());
            result.push(record.seq);
        }
        assert!(reader.next_record().unwrap().is_none());
        result
    }
}

#[test]
fn reciprocal_mosaics_recover_both_copies_even_when_one_is_rare_and_reversed() {
    let a = sequence(917, 500);
    let b = flip(&a, &[165, 205, 247]);
    let mosaic = flip(&a, &[205]);
    let reciprocal = flip(&b, &[205]);
    let mut library = Library::default();
    library.tile(&a, 100, 1);
    library.tile(&b, 100, 10);
    let phased = library.phase(&[&mosaic, &rc(&reciprocal)]);
    assert_eq!(phased, [a.clone(), rc(&b)]);
    assert_eq!(library.phase(&[&rc(&mosaic)]), [rc(&a)]);
    // A real minor path never changes to the abundant one.
    assert_eq!(library.phase(&[&b]), [b]);
}

#[test]
fn phased_pair_tie_is_strand_independent_and_preserves_a_close_block() {
    let a = sequence(122, 440);
    let b = flip(&a, &[100, 153]);
    let mixed = flip(&a, &[100]);
    let mut lib = Library::default();
    lib.tile(&a, 100, 2);
    lib.tile(&b, 100, 2);
    let result = lib.phase(&[&mixed]).remove(0);
    assert!(result == a || result == b);
    assert_eq!(lib.phase(&[&rc(&mixed)]), [rc(&result)]);
    // Three linked bases separated by less than a flank anchor the
    // current haplotype against an isolated conflicting SNP.
    let mut lib = Library::default();
    let b = flip(&a, &[100, 105, 110, 154]);
    lib.tile(&a, 100, 2);
    lib.tile(&b, 100, 2);
    assert_eq!(lib.phase(&[&flip(&a, &[154])]), [a]);
}

#[test]
fn paired_insert_links_missing_from_both_single_ends_repair_an_internal_switch() {
    let a = sequence(381, 565);
    let b = flip(&a, &[101, 250, 402]);
    let mixed = flip(&a, &[250]);
    for insert in [100, 250] {
        let mut lib = Library::default();
        lib.tile(&a, insert, 2);
        lib.tile(&b, insert, 3);
        let expected = if insert == 100 { &mixed } else { &a };
        assert_eq!(lib.phase(&[&mixed])[0], *expected);
        assert_eq!(lib.phase(&[&rc(&mixed)]), [rc(expected)]);
    }
}

#[test]
fn unlinked_boundary_or_any_real_third_combination_blocks_a_rewrite() {
    let a = sequence(10, 520);
    let mixed = flip(&a, &[210]);
    let b = flip(&a, &[135, 172, 210]);
    let mut lib = Library::default();
    lib.tile(&a, 100, 1);
    lib.tile(&b, 100, 1);
    assert_eq!(lib.phase(&[&mixed])[0], a);
    // One credible rare observation vetoes replacing its existing edge.
    lib.add(&mixed[125..225], None, None);
    assert_eq!(lib.phase(&[&mixed])[0], mixed);
    let mut pool = Library::default();
    for path in [&a, &b, &mixed, &flip(&b, &[210])] {
        pool.tile(path, 100, 3);
    }
    assert_eq!(pool.phase(&[&mixed])[0], mixed);
    let mut separated = Library::default();
    separated.tile(&a, 100, 1);
    separated.tile(&flip(&b, &[415]), 100, 1);
    assert_eq!(separated.phase(&[&mixed])[0], mixed);
}

#[test]
fn a_third_pairing_protects_the_incident_block() {
    let a = sequence(314, 410);
    let b = flip(&a, &[135, 180, 235]);
    let rare = flip(&a, &[135, 180]);
    let mut lib = Library::default();
    lib.tile(&a, 100, 1);
    lib.tile(&b, 100, 2);
    assert_eq!(lib.phase(&[&rare])[0], b);
    lib.tile(&flip(&a, &[135]), 100, 10);
    assert_eq!(lib.phase(&[&rare])[0], rare);
    assert_eq!(lib.phase(&[&rc(&rare)])[0], rc(&rare));
}

#[test]
fn internal_switches_can_be_repaired_without_moving_an_unlinked_endpoint() {
    let a = sequence(583, 800);
    let b = flip(&a, &[100, 245, 288, 331, 374, 417, 460, 503, 646]);
    // The 100-base reads cannot phase either of the two outer gaps.
    // Leave the final B block in place, even with greater support for A.
    let fixed = flip(&a, &[460, 503]);
    let mosaic = flip(&fixed, &[331]);
    let mut lib = Library::default();
    lib.tile(&a, 100, 1);
    lib.tile(&b, 100, 3);
    assert_eq!(lib.phase(&[&mosaic])[0], fixed);
    assert_eq!(lib.phase(&[&rc(&mosaic)])[0], rc(&fixed));
    assert_eq!(lib.phase(&[&fixed])[0], fixed);
    // The same internal edit is forbidden in a mixture that directly
    // supports one of the otherwise contradicted transitions.
    lib.add(&mosaic[264..364], None, None);
    assert_eq!(lib.phase(&[&mosaic])[0], mosaic);
}

#[test]
fn bad_quality_same_starts_repeats_and_extra_alleles_do_not_force_a_path() {
    let a = sequence(81, 415);
    let b = flip(&a, &[145, 181, 219]);
    let mixed = flip(&a, &[181]);
    for mode in 0..5 {
        let mut lib = Library::default();
        lib.tile(&a, 100, 1);
        match mode {
            0 => {} // monomorphic raw library
            1 => {
                for i in 0..=315 {
                    let mask = (i..i + 100).position(|j| j == 181);
                    lib.add(&b[i..i + 100], None, mask);
                }
            }
            2 => {
                // same start despite varying tails and identifiers
                for n in 100..120 {
                    lib.add(&b[130..130 + n], None, None);
                }
            }
            3 => {
                lib.tile(&b, 100, 2);
                let mut third = a.clone();
                third[181] = decode_base(encode_base(a[181]).unwrap() ^ 1);
                lib.tile(&third, 100, 7);
            }
            _ => {
                lib.tile(&b, 100, 2);
                let tandem = [mixed.as_slice(), &sequence(60, 41), &rc(&mixed)].concat();
                assert_eq!(lib.phase(&[&tandem])[0], tandem);
                continue;
            }
        }
        assert_eq!(lib.phase(&[&mixed])[0], mixed, "mode {mode}");
    }
}

#[test]
fn opposite_mates_overlap_once_and_disagreeing_sites_get_no_vote() {
    let a = sequence(778, 140);
    let record = |seq| Record {
        seq,
        ..Default::default()
    };
    let records = [record(a.clone())];
    let index = Index::build(&records, MemoryLimit::default()).unwrap();
    for from in [0, 20] {
        let mut f = Fragment {
            left: record(a[..100].to_vec()),
            right: Some(record(rc(&flip(&a, &[61])[from..from + 100]))),
        };
        f.left.seq[56] = b'N';
        let mut counts = vec![[0; 4]; a.len()];
        let n = Mapper::default().visit(&index, &records, &f, |_, p| {
            p.pileup(&mut counts);
            // R2 covers R1's hole at 56. Only R2 can claim an unbroken
            // physical span across it. A disagreement still vetoes a vote.
            assert_eq!(p.flanks(60, 25), [(3, 25), (25, 25)]);
            assert_eq!(p.base(61), None);
        });
        assert_eq!(n, 1);
        for (i, row) in counts.iter().enumerate() {
            let vote = i < 100 + from && i != 61;
            assert_eq!(row.iter().sum::<u16>(), u16::from(vote), "pos {i}");
            assert_eq!(row[encode_base(a[i]).unwrap() as usize], u16::from(vote));
        }
        f.right.as_mut().unwrap().reverse_complement_in_place();
        assert_eq!(
            Mapper::default().visit(&index, &records, &f, |_, _| panic!()),
            0
        );
    }
}

#[test]
fn raw_prefix_needs_both_replicated_variation_and_reliable_low_noise() {
    let clean = profile::Signals {
        pi: Some(0.002),
        error: Some(0.003),
        biallelic: 80,
        replicated: 70,
        unflagged_min: 900,
        fragments: 1000,
    };
    assert_eq!(Policy::from_raw(&clean).starts, 2);
    for raw in [
        profile::Signals::default(),
        profile::Signals {
            unflagged_min: 400,
            fragments: 420,
            ..clean
        },
        profile::Signals {
            unflagged_min: 900,
            fragments: 5000,
            ..clean
        },
        profile::Signals {
            error: None,
            ..clean
        },
        profile::Signals {
            error: Some(0.04),
            ..clean
        },
        profile::Signals {
            error: Some(0.01_f64.next_up()),
            ..clean
        },
        profile::Signals { pi: None, ..clean },
        profile::Signals {
            replicated: 30,
            ..clean
        },
        profile::Signals {
            replicated: 3,
            biallelic: 3,
            ..clean
        },
    ] {
        assert_eq!(Policy::from_raw(&raw).starts, 3);
    }
}

#[test]
fn all_q20_can_qualify_two_starts_even_when_the_unbounded_mean_rounds_up() {
    let mut lib = Library::default();
    for i in 1..=37 {
        let template = sequence(1731 * i, 95);
        for j in 0..14 {
            let mut read = if j % 2 == 0 {
                flip(&template, &[48])
            } else {
                template.clone()
            };
            read.push(b'N');
            read.extend(mintx_kmer::decode_kmer(j, 5));
            lib.add(&read, None, None);
            let end = lib.first.len() - 1;
            lib.first[end - read.len()..end].fill(b'5');
        }
    }
    let raw = lib.single_end_signals();
    assert_eq!(raw.fragments, 518);
    assert_eq!(raw.error, Some(0.01));
    assert_eq!(Policy::from_raw(&raw).starts, 2);
}

#[test]
fn measured_background_can_qualify_two_local_starts_but_never_supply_a_link() {
    let a = sequence(221, 400);
    let b = flip(&a, &[165, 195, 225]);
    let mosaic = flip(&a, &[195]);
    for (mode, copies, expected) in [
        ("none", 2, &mosaic),
        ("clean", 2, &a),
        ("duplicates", 2, &mosaic),
        ("masked_q19", 2, &a),
        ("masked_q2", 2, &a),
        ("masked_q0", 2, &a),
        ("masked_tail", 2, &a),
        ("masked_center", 2, &mosaic),
        ("noisy", 2, &mosaic),
        ("clean", 1, &mosaic),
    ] {
        let mut lib = Library::default();
        lib.tile(&a, 100, 4);
        for start in 143..143 + copies {
            // Move one mask without changing the score distribution.
            let mask = match mode {
                "masked_tail" => Some(99),
                "masked_center" => Some(195 - start),
                _ => None,
            };
            lib.add(&b[start..start + 100], None, mask);
        }
        // Independent, variable background sequences unrelated to the
        // target. The N isolates a distinct fragment tag from each window.
        if mode != "none" {
            for i in 0..32 {
                let template = sequence(1731 * (i + 1), 95);
                for j in 0..24 {
                    let mut read = template.clone();
                    if j % 2 == 0 {
                        read = flip(&read, &[48]);
                    }
                    if mode == "noisy" {
                        // One singleton at each of 24 centers per template.
                        // The opposite end still supplies 12 matching votes,
                        // and the replicated SNP at 48 keeps both flanks.
                        let pos = if j < 12 { 12 + j } else { 58 + j };
                        read = flip(&read, &[pos as usize]);
                    }
                    read.push(b'N');
                    read.extend(mintx_kmer::decode_kmer(j, 4));
                    for _ in 0..if mode == "duplicates" { 4 } else { 1 } {
                        lib.add(&read, None, None);
                        if matches!(mode, "masked_q19" | "masked_q2") {
                            let end = lib.first.len() - 1;
                            let q = if mode == "masked_q19" { 19 } else { 2 };
                            lib.first[end - 2..end].fill(33 + q);
                        }
                        if mode == "masked_q0" {
                            // The old noisy control used four identical Q0
                            // bases. Once masked, these supply no error evidence.
                            let start = lib.first.len() - 101;
                            lib.first[start..start + 4].fill(b'!');
                        }
                    }
                }
            }
        }
        if mode == "noisy" {
            let raw = lib.single_end_signals();
            assert!(raw.error.unwrap() > 0.01);
            assert_eq!(Policy::from_raw(&raw).starts, 3);
            // Only the empirical error signal prevents relaxation.
            let quiet = profile::Signals {
                error: Some(0.01),
                ..raw
            };
            assert_eq!(Policy::from_raw(&quiet).starts, 2);
        }
        assert_eq!(&lib.phase(&[&mosaic])[0], expected, "{mode}, {copies}");
    }
}

#[test]
fn proposals_cannot_make_duplicate_or_contained_isoforms_on_either_strand() {
    let a = sequence(559, 320);
    let x = flip(&a, &[50]);
    let y = flip(&a, &[202]);
    let record = |seq| Record {
        seq,
        ..Default::default()
    };
    let plan = |pos| solve::Proposal {
        edits: vec![(pos, a[pos])],
        repaired: 1,
    };
    for (other, proposal) in [
        (y, plan(202)),
        (a.clone(), Default::default()),
        (rc(&a[43..58]), Default::default()),
        (rc(&a[12..250]), Default::default()),
        (
            [&rc(&a)[..], &sequence(89, 20)].concat(),
            Default::default(),
        ),
    ] {
        let mut records = [record(x.clone()), record(other)];
        let before = records.clone();
        let mut stats = solve::Stats::default();
        let (n, edits, _) = protect::apply(
            &mut records,
            vec![plan(50), proposal],
            &mut stats,
            MemoryLimit::default(),
        )
        .unwrap();
        assert_eq!((n, edits, stats.repaired), (0, 0, 0));
        assert_eq!(records, before);
    }
}

#[test]
fn a_third_projection_across_a_masked_middle_site_vetoes_the_whole_block() {
    let a = sequence(917, 500);
    let b = flip(&a, &[165, 205, 247]);
    let mixed = flip(&a, &[205]);
    let mut lib = Library::default();
    lib.tile(&a, 100, 1);
    lib.tile(&b, 100, 3);
    assert_eq!(lib.phase(&[&mixed])[0], a);
    // The flanking alleles are incompatible with both full paths. The
    // missing middle must not hide that fact from adjacent-pair tests.
    let third = flip(&a, &[165]);
    for start in 148..=153 {
        lib.add(&third[start..start + 100], None, Some(205 - start));
    }
    assert_eq!(lib.phase(&[&mixed])[0], mixed);
}

#[test]
fn alternative_insert_geometries_cannot_supply_a_bridge() {
    let a = sequence(42, 430);
    let with_gap = [&a[..170], &sequence(213, 33), &a[170..]].concat();
    let record = |seq| Record {
        seq,
        ..Default::default()
    };
    let f = Fragment {
        left: record(a[20..120].to_vec()),
        right: Some(record(rc(&a[241..341]))),
    };
    for (other, expected) in [(flip(&a, &[157]), 2), (with_gap, 0)] {
        let records = [record(a.clone()), record(other)];
        let index = Index::build(&records, MemoryLimit::default()).unwrap();
        let mut visits = 0;
        let placed = Mapper::default().visit(&index, &records, &f, |_, _| visits += 1);
        assert_eq!((placed, visits), (expected, expected));
    }
}

#[test]
fn a_missed_terminal_variant_cannot_leave_an_unobserved_new_combination() {
    let a = sequence(10, 520);
    let mixed = flip(&a, &[210]);
    let b = flip(&a, &[135, 172, 210]);
    let mut lib = Library::default();
    lib.tile(&a[..250], 100, 1);
    lib.tile(&b, 100, 1);
    let other = flip(&a, &[250]);
    lib.add(&other[170..270], None, None);
    // Only one vote for the extra position, always with the proposed
    // base. This is not enough to call a new SNP or rewrite its neighbor.
    assert_eq!(lib.phase(&[&mixed])[0], mixed);
    lib.add(&a[170..270], None, None);
    lib.add(&a[171..271], None, None);
    assert_eq!(lib.phase(&[&mixed])[0], a);
}

#[test]
fn vetoing_one_record_cannot_remove_an_allele_on_another_column() {
    let a = sequence(293, 320);
    let b = flip(&a, &[60, 180, 270]);
    let mut records = [a.clone(), rc(&b)].map(|seq| Record {
        seq,
        ..Default::default()
    });
    let original = records.clone();
    // A reciprocal swap at 180 would preserve both alleles. Losing
    // the only copy at 60 forces the first record to stay unchanged,
    // which in turn makes the second edit destructive at 180.
    let plans = vec![
        solve::Proposal {
            edits: vec![(60, b[60]), (180, b[180])],
            repaired: 1,
        },
        solve::Proposal {
            edits: vec![(319 - 180, mintx_kmer::complement_base(a[180]))],
            repaired: 1,
        },
    ];
    let result = protect::apply(
        &mut records,
        plans,
        &mut Default::default(),
        MemoryLimit::default(),
    )
    .unwrap();
    assert_eq!(result, (0, 0, 2));
    assert_eq!(records, original);
}

#[test]
fn omitted_mates_consume_the_raw_budget_and_never_supply_a_vote() {
    let target = sequence(1987, 350);
    let a = &target[8..108];
    let b = rc(&target[85..185]);
    let mut lib = Library::default();
    lib.add(a, Some(&vec![b'A'; profile::MAX_READ + 1]), None);
    let mut adapter = b.clone();
    adapter[87..].copy_from_slice(b"AGATCGGAAGAGC");
    lib.add(a, Some(&adapter), None);
    lib.add(a, Some(&b), None);
    let dir = tempfile::tempdir().unwrap();
    let left = dir.path().join("one.fq");
    let right = dir.path().join("two.fq");
    std::fs::write(&left, lib.first).unwrap();
    std::fs::write(&right, lib.second).unwrap();
    let runs = [Run {
        left: &left,
        right: Some(&right),
        interleaved: false,
    }];
    let records = [Record {
        seq: target,
        ..Default::default()
    }];
    let memory = MemoryLimit::default();
    let index = Index::build(&records, memory).unwrap();
    for limit in [5, 6] {
        let replay = Replay {
            records: &records,
            index: &index,
            runs: &runs,
            threads: 1,
            limit: Some(ReadLimit::Reads(limit)),
            memory,
        };
        let mut seen = Vec::new();
        let sample = replay
            .scan(None, Pass::Pileup(&mut Cache::new()), |_, p| {
                seen.push(p.endpoints())
            })
            .unwrap();
        assert_eq!((sample.oversized, sample.adapters), (1, 1));
        assert_eq!(sample.fragments, limit as usize / 2);
        assert_eq!(sample.placed, usize::from(limit == 6));
        assert_eq!(seen, vec![[8, 185]; sample.placed]);
    }
}
