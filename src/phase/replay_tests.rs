use super::*;
use crate::phase::{
    tests::{sequence, Library},
    Index, Run,
};
use mintx_io::reads::ReadLimit;
use mintx_kmer::reverse_complement_sequence as rc;
use mintx_v3::MemoryLimit;
use std::{fs, io::Write};

fn record(seq: Vec<u8>) -> Record {
    Record {
        seq,
        ..Record::default()
    }
}

#[derive(Debug, PartialEq, Eq)]
struct Observation {
    tx: usize,
    endpoints: [i32; 2],
    start: usize,
    calls: Vec<Option<u8>>,
    flanks: [(usize, usize); 2],
}

fn observation(tx: usize, p: Placement<'_>) -> Observation {
    Observation {
        tx,
        endpoints: p.endpoints(),
        start: p.start(),
        calls: (p.start()..p.end()).map(|i| p.base(i)).collect(),
        flanks: p.flanks(p.start() + 37, 25),
    }
}

#[test]
fn ordered_decisions_match_fresh_mapping_with_cache_overflow_and_workers() {
    assert_eq!(parallel::workers(1), 0);
    assert!(parallel::workers(usize::MAX) <= 7);
    let a = sequence(613, 810);
    let gap = [&a[..350], &sequence(912, 24), &a[350..]].concat();
    let records = [record(a.clone()), record(rc(&a)), record(gap)];
    let memory = MemoryLimit::default();
    let index = Index::build(&records, memory).unwrap();
    let dir = tempfile::tempdir().unwrap();
    let left = dir.path().join("one.fq");
    let right = dir.path().join("two.fq");
    for paired in [false, true] {
        let mut lib = Library::default();
        let half = [&sequence(33, 50), &a[..50]].concat();
        let short = [&sequence(33, 51), &a[..49]].concat();
        let tail = rc(&[&a[760..], &sequence(422, 50)].concat());
        let mut conflict = rc(&a[58..154]);
        conflict[61] = if conflict[61] == b'A' { b'C' } else { b'A' };
        for i in 0..4 * BLOCK + 7 {
            // Several targets on opposite strands. Include unequal lengths,
            // clipped mates, masked overlaps, same-strand pairs and a pair
            // rejected because the third target has a different insert span.
            let (x, y): (&[u8], Vec<u8>) = match i % 8 {
                0 => (&half, rc(&a[70..175])),
                1 => (&short, rc(&a[70..175])),
                2 => (&a[663..763], tail.clone()),
                3 => (&a[12..112], conflict.clone()),
                4 => (&a[200..300], rc(&a[450..550])),
                5 => (&a[30..130], a[95..180].to_vec()),
                6 => (&[b'N'; 100], rc(&a[95..180])),
                _ => (&a[10..110], rc(&a[59..147])),
            };
            let mask = (i % 3 == 0).then_some(35);
            if paired && i % 16 >= 8 {
                lib.add(&y, Some(x), mask);
            } else if !paired && i % 16 >= 8 {
                lib.add(&rc(x), None, mask);
            } else {
                lib.add(x, paired.then_some(y.as_slice()), mask);
            }
        }
        fs::write(&left, &lib.first).unwrap();
        fs::write(&right, &lib.second).unwrap();
        let runs = [Run {
            left: &left,
            right: paired.then_some(right.as_path()),
            interleaved: false,
        }];
        let mut replay = Replay {
            records: &records,
            index: &index,
            runs: &runs,
            threads: 1,
            limit: None,
            memory,
        };
        let mut fresh = Cache::new();
        fresh.remaining = 0;
        let mut expected = Vec::new();
        let sample = replay
            .scan(None, Pass::Pileup(&mut fresh), |tx, p| {
                expected.push(observation(tx, p))
            })
            .unwrap();
        assert_eq!(sample.fragments, 4 * BLOCK + 7);
        assert!(sample.placed < sample.fragments && expected.len() > sample.placed);
        assert!(expected.iter().any(|o| o.endpoints[0] == -50));
        assert!(!expected.iter().any(|o| o.endpoints[0] == -51));
        assert!(expected.iter().any(|o| o.calls.contains(&None)));
        let mut first_cost = 0;
        for (threads, blocks) in [(1, 4), (2, 4), (4, 1), (1, 1), (usize::MAX, 4), (4, 0)] {
            replay.threads = threads;
            let mut cache = Cache::new();
            if blocks == 1 {
                cache.remaining = first_cost;
            } else if blocks == 0 {
                replay.memory = "512M".parse().unwrap();
            }
            let compare = |pass: Pass<'_>, survey: Option<&mut PhaseSurvey>| {
                let mut next = expected.iter();
                let actual = replay
                    .scan(survey, pass, |tx, p| {
                        assert_eq!(next.next(), Some(&observation(tx, p)));
                    })
                    .unwrap();
                assert_eq!(actual, sample);
                assert!(next.next().is_none());
            };
            compare(Pass::Pileup(&mut cache), Some(&mut PhaseSurvey::default()));
            assert_eq!(cache.blocks.len(), blocks);
            if threads == 1 && blocks == 4 {
                let block = &cache.blocks[0];
                assert!(block.1.counts.contains(&0));
                assert!(block.1.counts.contains(&3));
                first_cost = std::mem::size_of_val(block)
                    + BLOCK
                    + block.1.hits.len() * size_of::<Location>();
            }
            compare(Pass::Links(&cache), None);
        }
    }
}

#[test]
fn cached_prefix_checks_changed_mates_and_negative_decisions_before_use() {
    let a = sequence(15, 300);
    let dir = tempfile::tempdir().unwrap();
    let left = dir.path().join("one.fq");
    let right = dir.path().join("two.fq");
    let runs = [Run {
        left: &left,
        right: Some(&right),
        interleaved: false,
    }];
    let records = [record(a.clone())];
    let memory = MemoryLimit::default();
    let index = Index::build(&records, memory).unwrap();
    let replay = Replay {
        records: &records,
        index: &index,
        runs: &runs,
        threads: 4,
        limit: None,
        memory,
    };
    for mapped in [false, true] {
        let make = |change: usize| {
            let mut lib = Library::default();
            let b = if mapped {
                rc(&a[199..299])
            } else {
                vec![b'N'; 100]
            };
            for i in 0..BLOCK {
                let n = if i == 1 && change == 1 { 20 } else { 100 };
                lib.add(&a[..100], Some(&b[..n]), None);
            }
            if change == 2 {
                // Same length, same masked bases, different raw quality.
                let i = lib.second.len() - 2;
                lib.second[i] = b'H';
            }
            fs::write(&left, lib.first).unwrap();
            fs::write(&right, lib.second).unwrap();
        };
        make(0);
        let mut cache = Cache::new();
        let original = replay
            .scan(None, Pass::Pileup(&mut cache), |_, _| {})
            .unwrap();
        assert_eq!(original.placed, if mapped { BLOCK } else { 0 });
        assert_eq!(cache.blocks.len(), 1);
        for change in [1, 2] {
            make(change);
            let error = replay
                .scan(None, Pass::Links(&cache), |_, _| {
                    panic!("stale observation")
                })
                .unwrap_err();
            assert!(error.to_string().contains(CHANGED), "{error:#}");
        }
        make(0);
        let limited = Replay {
            limit: Some(ReadLimit::Reads((2 * BLOCK - 1) as u64)),
            ..replay
        };
        let error = limited
            .scan(None, Pass::Links(&cache), |_, _| panic!())
            .unwrap_err();
        assert!(error.to_string().contains(CHANGED));
    }
}

#[test]
fn replay_does_not_hide_decode_or_budget_errors() {
    let a = sequence(751, 350);
    let mut lib = Library::default();
    for _ in 0..2 * BLOCK + 1 {
        lib.add(&a[..100], None, None);
    }
    let dir = tempfile::tempdir().unwrap();
    let left = dir.path().join("r.fq.gz");
    mintx_io::output::atomic(&left, |out| Ok(out.write_all(&lib.first)?)).unwrap();
    let runs = [Run {
        left: &left,
        right: None,
        interleaved: false,
    }];
    let records = [record(a)];
    let memory = MemoryLimit::default();
    let index = Index::build(&records, memory).unwrap();
    let mut replay = Replay {
        records: &records,
        index: &index,
        runs: &runs,
        threads: 4,
        limit: None,
        memory,
    };
    let mut cache = Cache::new();
    let empty_index = Index::build(&[], memory).unwrap();
    let empty = Replay {
        records: &[],
        index: &empty_index,
        ..replay
    };
    let mut survey = PhaseSurvey::default();
    let sample = empty
        .scan(Some(&mut survey), Pass::Pileup(&mut cache), |_, _| panic!())
        .unwrap();
    assert_eq!(sample.fragments, 2 * BLOCK + 1);
    assert_eq!(survey.finish().unwrap().fragments, sample.fragments);
    assert_eq!(sample.placed, 0);
    assert!(cache.blocks.is_empty());
    replay
        .scan(None, Pass::Pileup(&mut cache), |_, _| {})
        .unwrap();
    let mut bytes = fs::read(&left).unwrap();
    bytes.truncate(bytes.len() - 4);
    fs::write(&left, bytes).unwrap();
    let decode = replay
        .scan(None, Pass::Links(&cache), |_, _| {})
        .unwrap_err();
    assert!(!decode.to_string().contains(CHANGED), "{decode:#}");
    let error = replay
        .scan(None, Pass::Pileup(&mut Cache::new()), |_, _| {})
        .unwrap_err();
    assert_eq!(format!("{error:#}"), format!("{decode:#}"));
    replay.memory = "1".parse().unwrap();
    let error = replay
        .scan(None, Pass::Pileup(&mut Cache::new()), |_, _| panic!())
        .unwrap_err();
    assert!(error.to_string().contains("budget exhausted"), "{error:#}");
}

#[test]
fn exact_hit_target_and_insert_limits_survive_reconstruction() {
    use mintx_kmer::{closed_syncmer_seeds, ClosedSyncmerConfig};

    let a = sequence(482, 800);
    let seeds = closed_syncmer_seeds(&a, ClosedSyncmerConfig { k: 19, s: 11 });
    let mut mapper = Mapper::default();
    for copies in [8, 9] {
        let records: Vec<_> = (0..copies)
            .map(|i| record(if i % 2 == 0 { a.clone() } else { rc(&a) }))
            .collect();
        let index = Index::build(&records, MemoryLimit::default()).unwrap();
        let mut check = |left: Vec<u8>, right: Option<Vec<u8>>, allowed: bool| {
            let f = Fragment {
                left: record(left),
                right: right.map(record),
            };
            let mut hits = Vec::new();
            let mut expected = Vec::new();
            let count = mapper.visit(&index, &records, &f, |tx, p| {
                hits.push(p.location(tx));
                expected.push(observation(tx, p));
            });
            assert_eq!(count, if allowed && copies == 8 { 8 } else { 0 });
            let mut actual = Vec::new();
            mapper
                .revisit(&records, &f, &hits, |tx, p| actual.push(observation(tx, p)))
                .unwrap();
            assert_eq!(actual, expected);
        };
        // The first 64 selected words across eight targets give exactly
        // 512 hits. Including the next word must suppress the entire end.
        for n in [64, 65] {
            let read = &a[..seeds[n - 1].position + 19];
            check(read.to_vec(), None, n == 64);
            check(rc(read), None, n == 64);
        }
        for span in [600, 601] {
            let x = a[..100].to_vec();
            let y = rc(&a[span - 87..span]);
            check(x.clone(), Some(y.clone()), span == 600);
            check(y, Some(x), span == 600);
        }
    }
}

#[test]
fn both_clipped_mates_must_still_overlap_the_target() {
    let a = sequence(47, 250);
    let records = [record(a.clone())];
    let index = Index::build(&records, MemoryLimit::default()).unwrap();
    let mut mapper = Mapper::default();
    let mut f = Fragment {
        left: record([&sequence(761, 50), &a[..50]].concat()),
        right: Some(record(rc(&[&a[200..], &sequence(876, 50)].concat()))),
    };
    let mut hits = Vec::new();
    let n = mapper.visit(&index, &records, &f, |tx, p| {
        assert_eq!(p.endpoints(), [-50, 300]);
        hits.push(p.location(tx));
    });
    assert_eq!(n, 1);
    mapper
        .revisit(&records, &f, &hits, |_, p| {
            assert_eq!(p.endpoints(), [-50, 300])
        })
        .unwrap();
    // Even bypassing the raw digest here cannot turn a changed mate
    // shape into an invalid slice or a vote with a missing mate.
    let left = f.left.seq.clone();
    f.left.seq.truncate(50);
    assert!(mapper
        .revisit(&records, &f, &hits, |_, _| panic!())
        .is_err());
    f.left.seq = left;
    f.right.as_mut().unwrap().seq.truncate(50);
    assert!(mapper
        .revisit(&records, &f, &hits, |_, _| panic!())
        .is_err());
    f.right = None;
    assert!(mapper
        .revisit(&records, &f, &hits, |_, _| panic!())
        .is_err());
}
