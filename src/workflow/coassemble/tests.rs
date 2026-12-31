use super::*;
use std::fs;

#[cfg(unix)]
#[test]
fn relative_loader_path_pins_both_absolute_names() -> Result<()> {
    // Reproduce a relative dladdr result even on hosts where the system
    // loader resolves symlinks first. Keep the original path through "..".
    let loaded = Path::new("tests/fixtures/../fixtures/vdb.c");
    let image = loaded.canonicalize()?;
    let mut inputs = state::Inputs::default();
    pin_decoder(&mut inputs, &image, Some(loaded))?;
    let hashes = inputs.fingerprints()?;
    assert_eq!(hashes.len(), 2);
    assert!(hashes.keys().all(|p| p.is_absolute()));
    assert_eq!(
        hashes[&image],
        hashes[&std::env::current_dir()?.join(loaded)]
    );
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Kind {
    Fastq,
    Archive,
    Lite,
}
use Kind::*;

fn spot(left: u8, right: Option<u8>, quality: u8) -> Fragment {
    let read = |base| mintx_io::Record {
        seq: vec![base; 124],
        qual: Some(vec![quality; 124]),
        ..Default::default()
    };
    Fragment {
        left: read(left),
        right: right.map(read),
    }
}

// Exercise the biological comparison independently of container decoding.
// The CLI tests use the actual VDB fixture and compressed FASTQ readers.
fn check(runs: &[(Kind, &[Fragment])], duplicate: bool) {
    for reverse in [false, true] {
        let mut ordered = runs.to_vec();
        if reverse {
            ordered.reverse();
        }
        let any_lite = runs.iter().any(|(source, _)| *source == Lite);
        let mut seen = Streams::default();
        let input = Reads::from_fragments(|_| Ok(false));
        let result = ordered
            .into_iter()
            .enumerate()
            .try_for_each(|(run, (kind, spots))| {
                let mut span = Span::new(
                    Format {
                        archive: kind != Fastq,
                        lite: kind == Lite,
                    },
                    Format {
                        archive: true,
                        lite: any_lite,
                    },
                );
                for (row, f) in spots.iter().enumerate() {
                    // Model independent FASTQ identifiers, even on matching inserts.
                    let record = |r: &mintx_io::Record| mintx_io::Record {
                        id: format!("{run}.{row}"),
                        ..r.clone()
                    };
                    span.fragment(
                        &Fragment {
                            left: record(&f.left),
                            right: f.right.as_ref().map(record),
                        },
                        &input,
                    );
                }
                let view = View::run(&Arc::new(span.finish(None)?));
                seen.verify(&view)?;
                seen.insert(view);
                Ok::<_, anyhow::Error>(())
            });
        if duplicate {
            let err = result.unwrap_err();
            assert!(err.to_string().contains("duplicate"), "{err:#}");
        } else {
            result.unwrap();
        }
    }
}

#[test]
fn mixed_spots_match_their_two_fastq_streams_in_either_order() {
    let pair = || spot(b'A', Some(b'T'), b'I');
    let single = || spot(b'A', None, b'I');
    let pairs: Vec<_> = (42..50).map(|_| pair()).collect();
    let mut mixed: Vec<_> = (42..50).map(|_| pair()).collect();
    mixed.push(single());
    for pos in [8, 3, 0] {
        mixed.swap(8, pos);
        let archive = (Archive, mixed.as_slice());
        let pe = (Fastq, pairs.as_slice());
        let se = (Fastq, &[single()][..]);
        check(&[archive, pe, se], true);
        check(&[archive, se, pe], true);
        check(&[se, archive, pe], true);
        check(&[archive, pe], true);
        check(&[archive, se], true);
        mixed.swap(8, pos);
    }
    for base in [b'A', b'T'] {
        let mate: Vec<_> = (42..50).map(|_| spot(base, None, b'I')).collect();
        check(&[(Archive, &mixed), (Fastq, &mate)], true);
    }
}

#[test]
fn anonymous_pair_matches_both_ends_of_one_run_and_respects_scores() {
    let mixed = [spot(b'A', None, b'I'), spot(b'C', Some(b'G'), b'I')];
    let pair = [spot(b'C', Some(b'G'), b'I')];
    let swapped = [spot(b'G', Some(b'C'), b'I')];
    let se = [spot(b'A', None, b'I')];
    let other_se = [spot(b'A', None, b'H')];
    let mut changed = [spot(b'C', Some(b'G'), b'I')];
    changed[0].right.as_mut().unwrap().qual.as_mut().unwrap()[33] = b'J';
    let crossed = [spot(b'T', Some(b'G'), b'I')];
    let unrelated = [spot(b'T', None, b'I'), spot(b'C', None, b'I')];
    check(&[(Archive, &pair), (Fastq, &swapped)], true);
    check(&[(Archive, &pair), (Fastq, &changed)], false);
    check(&[(Archive, &mixed), (Fastq, &swapped), (Fastq, &se)], true);
    // A matching singleton or a complete pair is enough on its own.
    check(
        &[
            (Archive, &mixed),
            (Fastq, &changed),
            (Fastq, &crossed),
            (Fastq, &se),
        ],
        true,
    );
    check(
        &[
            (Archive, &mixed),
            (Fastq, &pair),
            (Fastq, &other_se),
            (Lite, &unrelated),
        ],
        true,
    );
    // Each end is present, but in a different PE library.
    check(
        &[
            (Archive, &mixed),
            (Fastq, &changed),
            (Fastq, &crossed),
            (Fastq, &other_se),
        ],
        false,
    );
    // Omitting scores requires Lite evidence on that particular comparison.
    check(
        &[
            (Archive, &mixed),
            (Fastq, &changed),
            (Fastq, &other_se),
            (Lite, &unrelated),
        ],
        false,
    );
    check(
        &[(Archive, &mixed), (Fastq, &pair), (Lite, &other_se)],
        true,
    );
    check(
        &[(Lite, &mixed), (Fastq, &changed), (Fastq, &other_se)],
        true,
    );
}

fn check_run(seen: &mut Streams, run: &reads::Run) -> Result<String> {
    let mut lib = Library {
        count: 1,
        runs: vec![],
        joined: None,
        budget: 0,
        plan: Format {
            archive: false,
            lite: false,
        },
        mixed: false,
    };
    let hash = lib.read(run)?;
    seen.check(lib)?;
    Ok(hash)
}

#[test]
fn unlabeled_stream_cannot_be_its_own_mate() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let left = tmp.path().join("left.fq");
    let right = tmp.path().join("right.fq");
    let record = |label, q| format!("@p{label}\nACGT\n+\n{q}\n");
    for interleaved in [false, true] {
        let run = reads::Run {
            id: "pair".into(),
            left: left.clone(),
            right: (!interleaved).then(|| right.clone()),
            interleaved,
        };
        for (a, b, q, valid) in [
            ("", "", "IIII", false),
            ("", " 2:N:0:A", "IIII", false),
            ("/1", "/2", "IIII", true),
            ("/1", " 2:N:0:A", "IIII", true),
            (" 1:N:0:A", " 2:Y:0:A", "IIII", true),
            ("", "", "IIJI", true),
        ] {
            let l = record(a, "IIII");
            let r = record(b, q).replace('\n', "\r\n");
            if interleaved {
                fs::write(&left, l + &r)?;
            } else {
                fs::write(&left, l)?;
                fs::write(&right, r)?;
            }
            let result = check_run(&mut Streams::default(), &run);
            if valid {
                result?;
            } else {
                assert!(result.unwrap_err().to_string().contains("duplicate"));
            }
        }
    }
    Ok(())
}

#[test]
fn equal_inserts_within_a_pair_are_valid_and_late_mates_are_pinned() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let left = tmp.path().join("left.fq");
    let right = tmp.path().join("right.fq");
    let mate = |n| {
        (0..1026)
            .map(|i| format!("@p{i}/{n}\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n"))
            .collect::<String>()
    };
    let original = mate(2).replace("@p1025/2", "@p1025 2:N:0:A");
    fs::write(&left, mate(1))?;
    fs::write(&right, &original)?;
    let run = reads::Run {
        id: "a".into(),
        left,
        right: Some(right.clone()),
        interleaved: false,
    };
    let mut unique = Streams::default();
    let key = check_run(&mut unique, &run)?;
    assert!(check_run(&mut unique, &run).is_err());
    let source = Source {
        sample: "one".into(),
        tissue: "root".into(),
        reads: ShortLibrary {
            library: "paired".into(),
            layout: "PE".into(),
            runs: vec![run],
        },
        trim: Trim::Off,
        orientation: "reverse".into(),
        input_bases: 1025 * 32,
        fastq_sha256: BTreeMap::from([("a".into(), key)]),
        archive_sha256: BTreeMap::new(),
    };
    let replay = || -> Result<()> {
        let (mut input, reports) = source.stream();
        let mut f = Fragment::default();
        for i in 0..1025 {
            assert!(input.next_fragment_into(&mut f)?);
            assert_eq!(f.left.id, format!("p{i}/2"));
            assert_eq!(f.right.as_ref().unwrap().id, format!("p{i}/1"));
        }
        let end = input.next_fragment_into(&mut f);
        assert_eq!(reports.borrow().len(), usize::from(end.is_ok()));
        assert!(!end?);
        Ok(())
    };
    replay()?;
    for (old, new, reason) in [
        (
            "@p1025 2:N:0:A\nA",
            "@p1025 2:N:0:A\nT",
            "decoded FASTQ reads changed",
        ),
        ("@p1025 2:N:0:A", "@p1025", "decoded FASTQ reads changed"),
        ("@p1025", "@x1025", "mate ID mismatch"),
    ] {
        fs::write(&right, original.replace(old, new))?;
        let err = replay().unwrap_err();
        assert!(format!("{err:#}").contains(reason), "{err:#}");
    }
    fs::write(right, original)?;
    replay()
}

#[test]
fn swapped_ends_of_mixed_archives() {
    let left = [spot(b'A', None, b'I'), spot(b'C', Some(b'G'), b'I')];
    let right = [spot(b'A', None, b'I'), spot(b'G', Some(b'C'), b'I')];
    check(&[(Archive, &left), (Archive, &right)], true);
}

#[test]
fn mixed_paired_conversion_alone() {
    let mixed = [spot(b'A', None, b'I'), spot(b'C', Some(b'G'), b'I')];
    let pairs = [spot(b'C', Some(b'G'), b'I')];
    check(&[(Archive, &mixed), (Fastq, &pairs)], true);
}

#[test]
fn mixed_singleton_conversion_alone() {
    let mixed = [spot(b'A', None, b'I'), spot(b'C', Some(b'G'), b'I')];
    let single = [spot(b'A', None, b'I')];
    check(&[(Archive, &mixed), (Fastq, &single)], true);
}

#[test]
fn archive_comparison_is_symmetric_for_all_conversion_types() {
    let mixed = [spot(b'A', None, b'I'), spot(b'C', Some(b'G'), b'I')];
    let cases = [
        (vec![spot(b'C', Some(b'G'), b'I')], true, true),
        (vec![spot(b'G', Some(b'C'), b'I')], true, true),
        (vec![spot(b'C', None, b'I')], true, true),
        (vec![spot(b'G', None, b'I')], true, true),
        (vec![spot(b'A', None, b'I')], true, true),
        (vec![spot(b'A', None, b'H')], false, true),
        (vec![spot(b'G', Some(b'C'), b'H')], false, true),
        (vec![spot(b'T', None, b'I')], false, false),
        (vec![spot(b'C', Some(b'T'), b'I')], false, false),
    ];
    for a in [Archive, Lite] {
        for b in [Fastq, Archive, Lite] {
            for (spots, scored, bases) in &cases {
                let expected = if a == Lite || b == Lite {
                    *bases
                } else {
                    *scored
                };
                check(&[(a, &mixed), (b, spots)], expected);
            }
        }
        for b in [Archive, Lite] {
            for (base, q, expected) in [
                (b'A', b'I', true),
                (b'T', b'I', false),
                (b'A', b'H', a == Lite || b == Lite),
            ] {
                let other = [spot(b'G', Some(b'C'), b'I'), spot(base, None, q)];
                check(&[(a, &mixed), (b, &other)], expected);
            }
        }
    }
    // Named sources must not lose names just because a third run lacks them.
    let pair = [spot(b'C', Some(b'G'), b'I')];
    let independent = [spot(b'T', None, b'I')];
    check(
        &[(Fastq, &pair), (Fastq, &pair), (Lite, &independent)],
        false,
    );
}

#[test]
fn mixed_archive_preserves_interleaved_order_and_scores() {
    let mixed = [
        spot(b'A', Some(b'T'), b'I'),
        spot(b'G', None, b'J'),
        spot(b'C', Some(b'A'), b'I'),
    ];
    let mut converted: Vec<_> = mixed
        .iter()
        .flat_map(|f| std::iter::once(&f.left).chain(&f.right))
        .map(|r| Fragment {
            left: r.clone(),
            right: None,
        })
        .collect();
    check(&[(Archive, &mixed), (Fastq, &converted)], true);
    converted.swap(1, 2);
    check(&[(Archive, &mixed), (Fastq, &converted)], false);
    converted.swap(1, 2);
    converted[2].left.qual.as_mut().unwrap()[0] = b'H';
    check(&[(Archive, &mixed), (Fastq, &converted)], false);
    check(&[(Lite, &mixed), (Fastq, &converted)], true);
}

#[test]
fn compare_admitted_concatenation_rechecks_even_excluded_records() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let a = "@x/1\nACGT\n+\nIIII\n";
    let b = "@y/1\nCCGT\n+\nIIII\n";
    let c = "@z/1\nGCGT\n+\nIIII\n";
    let ab = format!("{a}{b}{c}");
    let path = tmp.path().join("AB");
    fs::write(tmp.path().join("A"), a)?;
    fs::write(tmp.path().join("B"), b)?;
    let source = Source {
        sample: "one".into(),
        tissue: "leaf".into(),
        reads: ShortLibrary {
            library: "split".into(),
            layout: "SE".into(),
            runs: ["A", "AB", "B"]
                .into_iter()
                .map(|id| reads::Run {
                    id: id.into(),
                    left: tmp.path().join(id),
                    right: None,
                    interleaved: false,
                })
                .collect(),
        },
        trim: Trim::Off,
        orientation: "forward".into(),
        input_bases: 24,
        fastq_sha256: BTreeMap::new(),
        archive_sha256: BTreeMap::new(),
    };
    let prepare = |text: &str| -> Result<Library> {
        fs::write(&path, text)?;
        let mut library = Library::new(&source, false, false);
        for run in &source.reads.runs {
            library.read(run)?;
        }
        Ok(library)
    };
    let check = |library| Streams::default().check(library);
    let pending = prepare(&ab)?;
    fs::write(&path, ab.replace("@z", "@changed"))?;
    let err = check(pending).unwrap_err();
    assert!(
        err.to_string().contains("changed during comparison"),
        "{err:#}"
    );
    for (text, reason) in [
        (ab.clone(), "duplicate"),
        (
            ab.replace("/1", " 2:N:0:A").replace("ACGT", "TCGT"),
            "complementary",
        ),
    ] {
        let err = check(prepare(&text)?).unwrap_err();
        assert!(err.to_string().contains(reason), "{err:#}");
    }
    check(prepare(&ab.replace("@x", "@different"))?)
}

#[test]
fn changed_pair_boundaries_do_not_change_ordered_read_identity() {
    let mixed = [
        spot(b'A', Some(b'T'), b'I'),
        spot(b'G', None, b'I'),
        spot(b'C', None, b'I'),
    ];
    let mut converted = [spot(b'A', Some(b'T'), b'I'), spot(b'G', Some(b'C'), b'I')];
    check(&[(Archive, &mixed), (Fastq, &converted)], true);
    converted[1] = spot(b'G', Some(b'C'), b'H');
    check(&[(Archive, &mixed), (Fastq, &converted)], false);
    check(&[(Lite, &mixed), (Fastq, &converted)], true);
    // Equal pair counts, but different singleton positions and projections.
    let shifted = [
        spot(b'A', None, b'I'),
        spot(b'T', Some(b'G'), b'I'),
        spot(b'C', None, b'I'),
    ];
    check(&[(Archive, &mixed), (Archive, &shifted)], true);
}

#[test]
fn partitioned_library_compares_full_and_capped_streams() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    for paired in [false, true] {
        let mut source = Source {
            sample: "one".into(),
            tissue: "leaf".into(),
            reads: ShortLibrary {
                library: "split".into(),
                layout: if paired { "PE" } else { "SE" }.into(),
                runs: vec![],
            },
            trim: Trim::Off,
            orientation: "forward".into(),
            input_bases: if paired { 64 } else { 32 },
            fastq_sha256: BTreeMap::new(),
            archive_sha256: BTreeMap::new(),
        };
        // The complete left side is ABCD, its admitted side ABC.
        // The complete right side is ABCDE, its admitted side ABCD.
        for (i, ids) in ["A", "BCD", "AB", "CDE"].iter().enumerate() {
            let left = tmp.path().join(i.to_string());
            let mut text = String::new();
            for id in ids.chars() {
                text += &format!("@{id}/1\nACGT\n+\nIIII\n");
                if paired {
                    text += &format!("@{id}/2\nTGCA\n+\nIIII\n");
                }
            }
            fs::write(&left, text)?;
            source.reads.runs.push(reads::Run {
                id: i.to_string(),
                left,
                right: None,
                interleaved: paired,
            });
        }
        let prepare = || -> Result<Library> {
            let mut library = Library::new(&source, false, false);
            for run in &source.reads.runs {
                library.read(run)?;
            }
            Ok(library)
        };
        let check = |lib| Streams::default().check(lib);
        let err = check(prepare()?).unwrap_err();
        assert!(err.to_string().contains("duplicate"), "{err:#}");
        let pending = prepare()?;
        let path = &source.reads.runs[1].left;
        let original = fs::read_to_string(path)?;
        fs::write(path, original.replace("@B", "@other"))?;
        let err = check(pending).unwrap_err();
        assert!(
            err.to_string().contains("changed during comparison"),
            "{err:#}"
        );
        check(prepare()?)?;
    }
    Ok(())
}

#[test]
fn joined_label_check_precedes_sequence_and_quality_comparison() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let library = |side, parts: [&str; 2]| -> Result<Library> {
        let runs = parts
            .into_iter()
            .map(|part| {
                let id = format!("r{side}_{part}");
                let left = tmp.path().join(&id);
                let mut fq = String::new();
                for name in part.chars() {
                    fq += &if side == 1 {
                        format!("@{name}/1\nTACC\n+\nHHHH\n")
                    } else {
                        format!("@{name} 2:N:0:G\nTTCC\n+\nIIII\n")
                    };
                }
                fs::write(&left, fq)?;
                Ok(reads::Run {
                    id,
                    left,
                    right: None,
                    interleaved: false,
                })
            })
            .collect::<Result<_>>()?;
        let source = Source {
            sample: "one".into(),
            tissue: "leaf".into(),
            reads: ShortLibrary {
                library: format!("lib{side}"),
                layout: "SE".into(),
                runs,
            },
            trim: Trim::Off,
            orientation: "forward".into(),
            input_bases: 0,
            fastq_sha256: BTreeMap::new(),
            archive_sha256: BTreeMap::new(),
        };
        // Include the score-only and base-only comparison keys as well.
        let mut library = Library::new(&source, true, true);
        for run in &source.reads.runs {
            library.read(run)?;
        }
        Ok(library)
    };
    let mut seen = Streams::default();
    seen.check(library(1, ["A", "BC"])?)?;
    let err = seen.check(library(2, ["AB", "C"])?).unwrap_err();
    assert!(err.to_string().contains("complementary"), "{err:#}");
    seen.check(library(2, ["AX", "C"])?)
}
