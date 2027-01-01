use super::*;
use graph::Builder;
use mintx_io::reads::Reads;
use paths::Assembly;

fn bases(mut state: u64, n: usize) -> Vec<u8> {
    (0..n)
        .map(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            b"ACGT"[(state >> 62) as usize]
        })
        .collect()
}

fn rc(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            _ => b'N',
        })
        .collect()
}

fn single_stream(mut count: usize) -> Reads {
    Reads::from_fragments(move |f| {
        if count == 0 {
            return Ok(false);
        }
        count -= 1;
        f.left.seq = b"ACGT".to_vec();
        f.right = None;
        Ok(true)
    })
}

#[test]
fn joint_prefix_is_identical_across_a_settled_library_boundary() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let config = Config::new("reads.fq", dir.path().join("out.fa"));
    let stream = |mut from: usize, end: usize| {
        Reads::from_fragments(move |f| {
            if from == end {
                return Ok(false);
            }
            f.left.seq = bases((from / 2) as u64, 48);
            f.right = None;
            from += 1;
            Ok(true)
        })
    };
    let mut reference = None;
    // All three first libraries are informative. Only the shorter one
    // must take the last member of a pair of identical reads from its peer.
    for cut in [8191, 8192, 8193] {
        let (graph, _, stats, _) = input::load_from(
            &config,
            Library::new(&config.left, None),
            1,
            MemoryLimit::default(),
            None,
            vec![stream(0, cut), stream(cut, 8196)],
            false,
        )?;
        assert_eq!(stats.records, 8196);
        assert_eq!(stats.sample.fragments, 8192);
        assert!(stats.sample.centers >= 10_000);
        let result = (
            stats.sample.centers,
            stats.sample.discordant,
            graph.vertices(),
            graph.edges(),
        );
        assert_eq!(*reference.get_or_insert(result), result);
    }
    Ok(())
}

#[test]
fn late_libraries_choose_overlap_modes_before_correction() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut config = Config::new("reads.fq", dir.path().join("out.fa"));
    config.scratch_dir = Some(dir.path().into());
    let pairs = |mut count: usize| {
        Reads::from_fragments(move |f| {
            if count == 0 {
                return Ok(false);
            }
            count -= 1;
            f.left.seq = bases(17, 60);
            let mate = if count == 0 {
                rc(&f.left.seq)
            } else {
                bases(35, 60)
            };
            f.right = Some(mintx_io::Record {
                seq: mate,
                ..Default::default()
            });
            Ok(true)
        })
    };
    for (threads, correction) in [(1, Correction::Off), (4, Correction::On)] {
        config.correction = correction;
        // The joint prefix ends one fragment before the second SE
        // library does. Both PE libraries start after sampling.
        let streams = vec![
            single_stream(1),
            single_stream(65536),
            pairs(1024),
            pairs(1),
        ];
        let mut library = Library::new(&config.left, None);
        library.scratch = config.scratch_dir.as_deref();
        let (_, _, stats, replay) = input::load_from(
            &config,
            library,
            threads,
            memory::test_budget("1G"),
            None,
            streams,
            false,
        )?;
        assert!(replay.is_none());
        assert_eq!(stats.sample.fragments, 65536);
        assert_eq!((stats.counts.singles, stats.counts.pairs), (65537, 1025));
        assert_eq!(stats.records, 65537 + 2 * 1025);
        assert_eq!((stats.overlap.pairs, stats.overlap.hits), (1025, 2));
        // Identical overlapping pairs, separate in the first library
        // (one hit in 1024 pairs), merged in the second (one in one).
        assert_eq!(stats.merged, 1);
        assert_eq!(
            stats.correction_scratch_bytes > 0,
            memory::HAS_RSS && correction == Correction::On
        );
    }
    Ok(())
}

#[test]
fn invalid_or_interrupted_libraries_cannot_publish_a_partial_graph() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let config = Config::new("reads.fq", dir.path().join("out.fa"));
    let mut started = single_stream(1);
    started.next_fragment()?;
    for (streams, reason) in [
        (vec![], "at least one library"),
        (vec![single_stream(1), started], "fresh preprocessed"),
        (vec![single_stream(1), single_stream(0)], "no reads"),
        (
            vec![
                single_stream(65537),
                Reads::from_fragments(|_| anyhow::bail!("late failure")),
            ],
            "late failure",
        ),
    ] {
        let error = assemble_libraries(&config, streams, MemoryLimit::default())
            .err()
            .expect("invalid stream");
        assert!(format!("{error:#}").contains(reason), "{error:#}");
        assert!(!config.output.exists());
    }
    assemble_libraries(
        &config,
        vec![single_stream(1), single_stream(1)],
        MemoryLimit::default(),
    )?;
    assert!(config.output.is_file());
    Ok(())
}

fn add(builder: &mut Builder, count: usize, reads: &[&[u8]]) {
    for _ in 0..count {
        for read in reads {
            builder.add_read(read).unwrap();
        }
        builder.fragments.finish_fragment();
    }
}

fn test_config() -> Config {
    Config {
        min_len: 1,
        ..Config::new("input.fa", "output.fa")
    }
}

fn assemble(builder: Builder) -> (Assembly, Pruned) {
    assemble_with_pairs(builder, None)
}

fn assemble_with_pairs(builder: Builder, paired_read_len: Option<usize>) -> (Assembly, Pruned) {
    assemble_with_model(builder, paired_read_len, &test_config())
}

fn assemble_with_model(
    builder: Builder,
    paired_read_len: Option<usize>,
    options: &Config,
) -> (Assembly, Pruned) {
    assemble_with_settings(
        builder,
        paired_read_len,
        options,
        &AssemblyOptions::default(),
    )
}

fn assemble_with_settings(
    builder: Builder,
    paired_read_len: Option<usize>,
    options: &Config,
    settings: &AssemblyOptions,
) -> (Assembly, Pruned) {
    let (mut graph, mut fragments) = builder.finish();
    let pruned = graph.simplify();
    let (mut compact, translation, _) = Compact::build(graph, std::mem::take(&mut fragments.tails));
    let assembly = paths::infer(
        &mut compact,
        translation,
        fragments,
        paired_read_len,
        &mut filters::Audit::default(),
        options,
        settings,
    )
    .unwrap();
    (assembly, pruned)
}

fn with_long_control(mut builder: Builder, read_len: Option<usize>, length: usize) -> Vec<Vec<u8>> {
    let control = bases(9059, length);
    add(&mut builder, 3, &[&control]);
    let mut seqs = sequences(&assemble_with_pairs(builder, read_len).0);
    let control = rc(&control).min(control);
    let index = seqs.iter().position(|seq| seq == &control).unwrap();
    seqs.remove(index);
    seqs
}

#[test]
fn short_molecules_need_a_longer_segment_for_comparison() {
    let seq = bases(9061, 200);
    for pileup in [false, true] {
        let build = || {
            let mut builder = Builder::new(25);
            if pileup {
                add(&mut builder, 6, &[&seq]);
            } else {
                add(&mut builder, 1, &[&seq[..152]]);
                add(&mut builder, 1, &[&seq[48..]]);
            }
            builder
        };
        let keep = expected(&[&seq]);
        assert_eq!(sequences(&assemble_with_pairs(build(), Some(100)).0), keep);
        assert_eq!(with_long_control(build(), Some(100), 400), keep);
        assert!(with_long_control(build(), Some(100), 401).is_empty());
    }
}

#[test]
fn paired_short_fragments_need_evidence_beyond_a_shallow_overlap() {
    let seq = bases(9061, 200);
    for reverse in [false, true] {
        let s = if reverse { rc(&seq) } else { seq.clone() };
        let build = |left, middle, right, read_len, inner: &[u8]| {
            let mut builder = Builder::new(25);
            add(&mut builder, left, &[&s[..152]]);
            add(&mut builder, middle, &[inner]);
            add(&mut builder, right, &[&s[48..]]);
            with_long_control(builder, Some(read_len), 600)
        };
        let inner = &s[80..120];
        assert!(build(1, 0, 1, 100, inner).is_empty());
        assert!(build(1, 2, 1, 100, inner).is_empty());
        let keep = expected(&[&s]);
        assert_eq!(build(2, 0, 1, 100, inner), keep);
        assert_eq!(build(1, 0, 2, 100, inner), keep);
        // Five fragments at low depth or four fragments reaching 2x.
        assert_eq!(build(1, 3, 1, 100, inner), keep);
        assert_eq!(build(1, 2, 1, 100, &s[35..165]), keep);
        assert_eq!(build(1, 0, 1, 60, inner), keep);
    }
}

#[test]
fn a_one_sided_pileup_can_hide_a_full_kmer_of_single_observations() {
    let seq = bases(9061, 200);
    for s in [seq.clone(), rc(&seq)] {
        let build = |paired, organism, extra, prune_shallow_fragments| {
            let mut builder = Builder::new(25);
            add(&mut builder, 2, &[&s[..144]]);
            add(&mut builder, extra, &[&s[100..]]);
            add(&mut builder, 3, &[&bases(9059, 600)]);
            let options = Config {
                organism,
                prune_shallow_fragments,
                ..test_config()
            };
            sequences(&assemble_with_model(builder, paired, &options).0)
                .contains(&s.clone().min(rc(&s)))
        };
        assert!(build(Some(100), Organism::Eukaryote, 1, false));
        assert!(!build(Some(100), Organism::Eukaryote, 1, true));
        assert!(build(Some(100), Organism::Eukaryote, 2, true));
        assert!(build(None, Organism::Eukaryote, 1, true));
        assert!(build(Some(100), Organism::Prokaryote, 1, true));
    }
}

#[test]
fn paired_short_pileups_need_independent_evidence() {
    let seq = bases(9062, 200);
    for reverse in [false, true] {
        let s = if reverse { rc(&seq) } else { seq.clone() };
        let build = |copies, extra: Option<&[u8]>, paired| {
            let mut builder = Builder::new(25);
            add(&mut builder, copies, &[&s]);
            if let Some(read) = extra {
                add(&mut builder, 1, &[read]);
            }
            with_long_control(builder, paired, 600)
        };
        let keep = expected(&[&s]);
        assert!(build(6, None, Some(100)).is_empty());
        assert_eq!(build(6, None, None), keep);
        assert_eq!(build(6, None, Some(60)), keep);
        assert!(build(6, Some(&s[40..]), Some(100)).is_empty());
        assert!(build(6, Some(&s[..160]), Some(100)).is_empty());
        assert_eq!(build(6, Some(&s[40..160]), Some(100)), keep);
        // The compatibility profile preserves high-depth pileups.
        assert_eq!(build(254, Some(&s[40..]), Some(100)), keep);
        assert_eq!(build(255, None, Some(100)), keep);
    }
}

#[test]
fn paired_short_walks_use_directional_votes_at_both_ends() {
    let short = bases(9063, 200);
    let long = bases(9064, 600);
    for reverse in [false, true] {
        let s = if reverse { rc(&short) } else { short.clone() };
        let build = |forward, backward, internal, paired| {
            let mut builder = Builder::new(25);
            add(&mut builder, forward, &[&s, &long]);
            add(&mut builder, backward, &[&long, &s]);
            add(&mut builder, internal, &[&s[20..180]]);
            add(&mut builder, 3, &[&long]);
            // The original off profile abstains from 255 votes onwards.
            sequences(
                &assemble_with_model(
                    builder,
                    paired,
                    &Config {
                        high_depth: HighDepth::Off,
                        ..test_config()
                    },
                )
                .0,
            )
        };
        let both = expected(&[&short, &long]);
        let keep_long = expected(&[&long]);
        // The same number of linked fragments split between the two
        // ends cannot establish a continuation at either end.
        assert_eq!(build(2, 2, 2, Some(100)), both);
        assert_eq!(build(3, 0, 3, Some(100)), both);
        assert_eq!(build(4, 0, 3, Some(100)), keep_long);
        assert_eq!(build(4, 0, 2, Some(100)), keep_long);
        assert_eq!(build(0, 4, 2, Some(100)), keep_long);
        assert_eq!(build(4, 0, 2, None), both);
        assert_eq!(build(4, 0, 2, Some(60)), both);
        assert_eq!(build(254, 0, 1, Some(100)), both);
        // A shallow walk needs less evidence of an unfinished end.
        assert_eq!(build(1, 0, 2, Some(100)), keep_long);
        assert_eq!(build(1, 0, 6, Some(100)), both);
    }
}

#[test]
fn intermediate_walks_need_low_depth_and_stronger_exit_evidence() {
    let seq = bases(9067, 360);
    let keep = expected(&[&seq]);
    for s in [seq.clone(), rc(&seq)] {
        let build = |forward, backward, inner, paired, longest| {
            let mut builder = Builder::new(25);
            let control = bases(9059, longest);
            add(&mut builder, forward, &[&s, &control]);
            add(&mut builder, backward, &[&control, &s]);
            add(&mut builder, inner, &[&s[20..340]]);
            with_long_control(builder, paired, longest)
        };
        // One weak exit can also be an alternative transcript end.
        assert_eq!(build(1, 0, 2, Some(100), 1000), keep);
        assert!(build(1, 1, 1, Some(100), 1000).is_empty());
        assert!(build(2, 0, 1, Some(100), 1000).is_empty());
        assert_eq!(build(3, 0, 2, Some(100), 1000), keep);
        assert_eq!(build(1, 1, 1, None, 1000), keep);
        assert_eq!(build(1, 1, 1, Some(60), 1000), keep);
        assert_eq!(build(1, 1, 1, Some(100), 720), keep);
        assert!(build(1, 1, 1, Some(100), 721).is_empty());
    }
}

#[test]
fn intermediate_walks_need_an_unconfirmed_tail_on_the_exit_side() {
    let seq = bases(9068, 360);
    let keep = expected(&[&seq]);
    for s in [seq.clone(), rc(&seq)] {
        let build = |exits: usize, inner, left, right, paired| {
            let mut builder = Builder::new(25);
            let control = bases(9059, 1000);
            add(&mut builder, 1, &[&s, &control]);
            if exits > 1 {
                add(&mut builder, exits - 1, &[&s[left..right], &control]);
            }
            add(&mut builder, inner, &[&s[left..right]]);
            with_long_control(builder, paired, 1000)
        };
        let paired = Some(100);
        // Two exits out of six reach one third. A seventh vote from
        // the interior protects the walk even below depth two.
        for right in [170, 210] {
            assert!(build(2, 4, 110, right, paired).is_empty());
            assert_eq!(build(2, 5, 110, right, paired), keep);
        }
        assert_eq!(build(2, 4, 110, 210, None), keep);
        // A single vote needs depth below two. Covering the exit end
        // protects it even if the opposite end has a long weak tail.
        assert!(build(1, 1, 40, 320, paired).is_empty());
        assert_eq!(build(1, 1, 40, 360, paired), keep);
        assert_eq!(build(1, 1, 40, 357, paired), keep);
        assert_eq!(build(1, 2, 40, 320, paired), keep);
    }
}

#[test]
fn a_shallow_walk_can_end_at_a_fork_without_a_spanning_fragment() {
    // The last syncmer of the stem is the first of every arm. No
    // fragment links the stem to a particular continuation.
    let stem = bases(21, 240);
    let build = |depth, paired| {
        let mut builder = Builder::new(25);
        add(&mut builder, depth, &[&stem]);
        for seed in 821..=830 {
            let arm = [&stem[215..], &bases(seed, 120)].concat();
            add(&mut builder, 3, &[&arm]);
        }
        with_long_control(builder, paired, 600).contains(&stem.clone().min(rc(&stem)))
    };
    assert!(build(3, None));
    assert!(!build(3, Some(100)));
    assert!(build(4, Some(100)));
}

#[test]
fn very_shallow_intermediate_walks_stop_at_unresolved_graph_edges() {
    let stem = bases(21, 240);
    let build = |end, organism| {
        let mut builder = Builder::new(25);
        add(&mut builder, 1, &[&stem]);
        add(&mut builder, 1, &[&stem[..end]]);
        for seed in 821..=830 {
            add(
                &mut builder,
                3,
                &[&[&stem[215..], &bases(seed, 120)].concat()],
            );
        }
        add(&mut builder, 3, &[&bases(9059, 600)]);
        let options = Config {
            organism,
            prune_shallow_fragments: true,
            ..test_config()
        };
        sequences(&assemble_with_model(builder, Some(60), &options).0)
            .contains(&stem.clone().min(rc(&stem)))
    };
    assert!(!build(180, Organism::Eukaryote));
    assert!(build(240, Organism::Eukaryote));
    assert!(build(180, Organism::Prokaryote));
}

#[test]
fn a_mate_beyond_a_bridged_walk_needs_a_weak_tail_on_that_side() {
    let seq = bases(1337, 360);
    let control = bases(9059, 1000);
    let build = |exit, organism| {
        let mut builder = Builder::new(25);
        add(&mut builder, 2, &[&seq[..190], &seq[180..255]]);
        add(&mut builder, 1, &[&seq[180..255]]);
        if exit {
            add(&mut builder, 1, &[&seq[180..], &control]);
        } else {
            add(&mut builder, 1, &[&seq[180..]]);
        }
        add(&mut builder, 3, &[&control]);
        let options = Config {
            organism,
            prune_shallow_fragments: true,
            ..test_config()
        };
        let assembly = assemble_with_model(builder, Some(100), &options).0;
        assert_eq!(assembly.bridges.len(), 1);
        sequences(&assembly).contains(&seq.clone().min(rc(&seq)))
    };
    assert!(!build(true, Organism::Eukaryote));
    assert!(build(false, Organism::Eukaryote));
    assert!(build(true, Organism::Prokaryote));
}

#[test]
fn mirrored_fragment_steps_do_not_establish_an_exit_direction() {
    let short = bases(9065, 200);
    let long = bases(9066, 600);
    let mut builder = Builder::new(25);
    add(&mut builder, 3, &[&short, &long, &rc(&short)]);
    add(&mut builder, 1, &[&short[20..180]]);
    add(&mut builder, 3, &[&long]);
    let assembly = assemble_with_pairs(builder, Some(100)).0;
    assert_eq!(sequences(&assembly), expected(&[&short, &long]));
}

#[test]
fn a_weak_junction_without_evidence_past_either_end_survives() {
    let molecule = bases(1337, 190);
    for reverse in [false, true] {
        let s = if reverse {
            rc(&molecule)
        } else {
            molecule.clone()
        };
        let build = |linked, confirmed, paired| {
            let mut builder = Builder::new(25);
            add(&mut builder, linked, &[&s[..100], &s[90..]]);
            add(&mut builder, 6, &[&s[20..100]]);
            add(&mut builder, 6, &[&s[90..]]);
            add(&mut builder, confirmed, &[&s[..100]]);
            with_long_control(builder, paired, 600)
        };
        let keep = expected(&[&molecule]);
        assert_eq!(build(1, 0, None), keep);
        assert_eq!(build(1, 0, Some(100)), keep);
        assert_eq!(build(1, 1, Some(100)), keep);
        assert_eq!(build(2, 0, Some(100)), keep);
    }
}

fn sequences(assembly: &Assembly) -> Vec<Vec<u8>> {
    let mut seqs: Vec<_> = assembly
        .transcripts
        .iter()
        .map(|t| {
            let reverse = rc(&t.sequence);
            t.sequence.clone().min(reverse)
        })
        .collect();
    seqs.sort();
    seqs
}

fn expected(reads: &[&[u8]]) -> Vec<Vec<u8>> {
    let mut seqs = reads
        .iter()
        .map(|s| s.to_vec().min(rc(s)))
        .collect::<Vec<_>>();
    seqs.sort();
    seqs
}

#[test]
fn observed_transitions_and_terminal_bases_are_strand_invariant() {
    let seq = bases(3, 302);
    for k in (15..=31).step_by(2) {
        let mut builder = Builder::new(k);
        add(&mut builder, 1, &[&seq]);
        add(&mut builder, 1, &[&rc(&seq)]);
        let (assembly, _) = assemble(builder);
        assert_eq!(sequences(&assembly), expected(&[&seq]), "k={k}");
        assert_eq!(assembly.transcripts[0].path.len(), 1);
    }
}

#[test]
fn tiled_reads_recover_the_ends_beyond_the_first_and_last_syncmers() {
    let seq = bases(77, 460);
    let mut builder = Builder::new(25);
    for (index, read) in seq.windows(100).step_by(30).enumerate() {
        if index % 2 == 0 {
            add(&mut builder, 2, &[read]);
        } else {
            add(&mut builder, 2, &[&rc(read)]);
        }
    }
    let (assembly, _) = assemble(builder);
    assert_eq!(sequences(&assembly), expected(&[&seq]));
}

#[test]
fn a_shallow_isolated_chain_needs_distinct_fragments() {
    let sequence = bases(9061, 200);
    let left = &sequence[..152];
    let right = &sequence[48..];
    let mut separate = Builder::new(25);
    add(&mut separate, 1, &[left]);
    add(&mut separate, 1, &[right]);
    let (assembly, _) = assemble(separate);
    assert_eq!(sequences(&assembly), expected(&[&sequence]));
    let mass = assembly.transcripts[0].mass;
    assert!(3 * mass >= 4 * 175 && 2 * mass < 3 * 175);

    // The same observations can come from one pair whose mates failed
    // to merge. Both orientations of a segment count just once per pair.
    for mate in [right.to_vec(), rc(right)] {
        let mut single = Builder::new(25);
        add(&mut single, 1, &[left, &mate]);
        assert!(assemble(single).0.transcripts.is_empty());
    }
}

#[test]
fn a_shallow_chain_can_pass_with_a_central_overlap_from_two_fragments() {
    let seq = bases(2719, 260);
    for reversed in [false, true] {
        let orient = |s: &[u8]| if reversed { rc(s) } else { s.to_vec() };
        for (start, end, keep) in [(100, 160, true), (35, 95, false), (112, 148, false)] {
            let mut builder = Builder::new(25);
            add(&mut builder, 1, &[&orient(&seq[..end])]);
            add(&mut builder, 1, &[&orient(&seq[start..])]);
            let (assembly, _) = assemble(builder);
            if keep {
                assert_eq!(sequences(&assembly), expected(&[&seq]));
                assert!(3 * assembly.transcripts[0].mass < 4 * 235);
            } else {
                assert!(assembly.transcripts.is_empty());
            }
        }
    }
    // A single unmerged pair can also supply both sides of the overlap.
    let mut pair = Builder::new(25);
    add(&mut pair, 1, &[&seq[..160], &seq[100..]]);
    assert!(assemble(pair).0.transcripts.is_empty());
}

#[test]
fn repeating_a_central_read_cannot_confirm_a_shallow_overlap() {
    let seq = bases(3095, 260);
    let mut positions = Vec::new();
    let config = mintx_kmer::ClosedSyncmerConfig { k: 25, s: 17 };
    mintx_kmer::for_each_closed_syncmer(&seq, config, |seed, _| positions.push(seed.position));
    let a = *positions.iter().find(|&&i| i >= 95).unwrap();
    let b = *positions.iter().find(|&&i| i >= 135).unwrap();
    let mut builder = Builder::new(25);
    // The outer reads end exactly on the first and last shared seeds.
    // Only the two identical central reads contain the intervening edges.
    add(&mut builder, 1, &[&seq[..a + 25]]);
    add(&mut builder, 2, &[&seq[a..b + 25]]);
    add(&mut builder, 1, &[&seq[b..]]);
    assert!(assemble(builder).0.transcripts.is_empty());
}

#[test]
fn ambiguous_bases_break_the_graph_and_do_not_become_arbitrary_sequence() {
    let (a, b) = (bases(12, 149), bases(52, 106));
    let seq = [a.as_slice(), b"NNN", &b].concat();
    let mut builder = Builder::new(25);
    add(&mut builder, 3, &[&seq]);
    let (assembly, _) = assemble(builder);
    assert_eq!(assembly.transcripts.len(), 2);
    for t in &assembly.transcripts {
        let s = &t.sequence;
        assert!(s.len() >= 99);
        assert!(s.iter().all(|b| *b != b'N'));
        assert!(seq.windows(s.len()).any(|w| w == s || w == rc(s)));
    }
}

#[test]
fn one_erroneous_base_is_removed_but_a_distinct_internal_exon_survives() {
    let reference = bases(433, 420);
    let mut error = reference.clone();
    error[217] = if reference[217] == b'A' { b'C' } else { b'A' };
    let mut alternate = reference.clone();
    alternate[90..164].copy_from_slice(&bases(812, 74));
    let mut builder = Builder::new(25);
    add(&mut builder, 8, &[&reference]);
    add(&mut builder, 1, &[&error]);
    add(&mut builder, 4, &[&alternate]);
    let (assembly, pruned) = assemble(builder);
    assert_eq!(pruned.bubbles, 1);
    assert_eq!(sequences(&assembly), expected(&[&reference, &alternate]));
}

#[test]
fn a_second_fork_inside_a_bubble_only_prunes_the_singleton() {
    let reference = bases(433, 260);
    let variant = |i: usize| {
        let mut seq = reference.clone();
        seq[i] = if seq[i] == b'A' { b'C' } else { b'A' };
        seq
    };
    // The variant at 130 splits the main arm before the substitution
    // at 120 can rejoin it. No two linear arms have the same endpoint.
    let (early, late) = (variant(120), variant(130));
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        for count in [1, 2] {
            let mut builder = Builder::new(25);
            add(&mut builder, 4, &[&orient(&reference)]);
            add(&mut builder, 3, &[&orient(&rc(&late))]);
            add(&mut builder, count, &[&orient(&early)]);
            let (assembly, pruned) = assemble(builder);
            assert_eq!(pruned.crossovers, 0);
            if count == 1 {
                assert_eq!(pruned.bubbles, 1);
                assert_eq!(sequences(&assembly), expected(&[&reference, &late]));
            } else {
                assert_eq!(pruned.bubbles, 0);
                assert_eq!(sequences(&assembly), expected(&[&reference, &late, &early]));
            }
        }
    }
}

#[test]
fn one_base_indel_bubbles_respect_relative_support_on_both_strands() {
    let reference = bases(856, 390);
    let shorter = [&reference[..175], &reference[176..]].concat();
    for (major, other) in [(&reference, &shorter), (&shorter, &reference)] {
        for count in [2, 8] {
            let mut builder = Builder::new(25);
            add(&mut builder, 9, &[major]);
            add(&mut builder, count, &[&rc(other)]);
            let (assembly, pruned) = assemble(builder);
            if count == 2 {
                assert_eq!(pruned.bubbles, 1);
                assert_eq!(sequences(&assembly), expected(&[major]));
            } else {
                assert_eq!(sequences(&assembly), expected(&[major, other]));
            }
        }
    }
}

#[test]
fn fragment_votes_phase_alternatives_across_a_shared_exon() {
    let shared = bases(200, 76);
    let a = [bases(1, 131), shared.clone(), bases(2, 148)].concat();
    let b = [bases(3, 147), shared, bases(4, 160)].concat();
    let mut builder = Builder::new(25);
    add(&mut builder, 4, &[&a]);
    add(&mut builder, 4, &[&b]);
    let (assembly, _) = assemble(builder);
    assert_eq!(sequences(&assembly), expected(&[&a, &b]));
}

#[test]
fn reciprocal_fragment_links_recover_weak_arms_at_a_shared_exon() {
    let shared = bases(611, 95);
    let major = [bases(612, 197), shared.clone(), bases(613, 165)].concat();
    let minor = [bases(614, 219), shared.clone(), bases(615, 181)].concat();
    let competing = [bases(614, 219), shared, bases(613, 165)].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        for rival in [false, true] {
            let mut builder = Builder::new(25);
            for i in 0..12 {
                add(&mut builder, 1, &[&orient(&major[i..])]);
            }
            for i in 0..3 {
                add(&mut builder, 1, &[&orient(&minor[i..])]);
            }
            if rival {
                add(&mut builder, 1, &[&orient(&competing)]);
            }
            let (assembly, _) = assemble(builder);
            let seqs = sequences(&assembly);
            assert!(seqs.contains(&expected(&[&major])[0]));
            assert_eq!(
                seqs.contains(&expected(&[&minor])[0]),
                !rival,
                "{reverse}, {rival}"
            );
        }
    }
}

#[test]
fn fragments_spanning_both_forks_outweigh_local_exon_depth() {
    let shared = bases(200, 86);
    let a = [bases(1, 211), shared.clone(), bases(2, 148)].concat();
    let b = [bases(3, 184), shared, bases(4, 160)].concat();
    for reverse in [false, true] {
        let mut builder = Builder::new(25);
        let orient = |seq: &[u8]| if reverse { rc(seq) } else { seq.to_vec() };
        add(&mut builder, 5, &[&orient(&a)]);
        add(&mut builder, 4, &[&orient(&b)]);
        // Additional reads cover only the shared exon and the end of B.
        // None of them establish a link from the start of A to that end.
        add(&mut builder, 24, &[&orient(&b[184..])]);
        let (assembly, _) = assemble(builder);
        assert_eq!(sequences(&assembly), expected(&[&a, &b]));
    }
}

#[test]
fn adjacent_bubbles_recover_only_fragment_supported_combinations() {
    let transcript = |left, right| {
        [
            bases(7, 162),
            bases(left, 95),
            bases(99, 98),
            bases(right, 115),
            bases(12, 180),
        ]
        .concat()
    };
    let a = transcript(83, 103);
    let b = transcript(85, 104);
    let c = transcript(83, 104);
    for count in 0..=2 {
        for reverse in [false, true] {
            let mut builder = Builder::new(25);
            let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
            add(&mut builder, 9, &[&orient(&a)]);
            add(&mut builder, 7, &[&orient(&b)]);
            // Both arms of C already occur in A and B. Two observations
            // on one fragment still count as a single vote. A separate
            // pair can establish the combination across its insert.
            let witness = orient(&c);
            if count > 0 {
                add(&mut builder, 1, &[&witness, &witness]);
            }
            if count == 2 {
                add(&mut builder, 1, &[&witness[..270], &witness[390..]]);
            }
            let (assembly, _) = assemble(builder);
            let want = if count < 2 {
                expected(&[&a, &b])
            } else {
                expected(&[&a, &b, &c])
            };
            assert_eq!(assembly.transcripts.len(), want.len(), "{count} {reverse}");
            assert_eq!(assembly.phased_paths, usize::from(count == 2));
            assert_eq!(sequences(&assembly), want);
        }
    }
}

#[test]
fn a_shared_repeat_without_flanking_bubbles_cannot_seed_an_extra_path() {
    let shared = bases(200, 76);
    let a = [bases(1, 131), shared.clone(), bases(2, 148)].concat();
    let b = [bases(3, 147), shared.clone(), bases(4, 160)].concat();
    let crossover = [bases(1, 131), shared, bases(4, 160)].concat();
    let mut builder = Builder::new(25);
    add(&mut builder, 7, &[&a]);
    add(&mut builder, 7, &[&b]);
    add(&mut builder, 2, &[&crossover]);
    let (assembly, _) = assemble(builder);
    assert_eq!(sequences(&assembly), expected(&[&a, &b]));
}

#[test]
fn repeated_read_offsets_do_not_outvote_a_stronger_diverse_alternative() {
    let stem = bases(3071, 221);
    let major = [stem.clone(), bases(3072, 162)].concat();
    let minor = [stem, bases(3073, 175)].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        let a = orient(&major);
        let b = orient(&minor);
        for (diverse_major, diverse_minor) in [(true, false), (true, true), (false, false)] {
            let mut builder = Builder::new(25);
            // Insert the minor arm first so reversing the reads also
            // reverses which end is visited first during compaction.
            let b_start = if diverse_minor { 15 } else { 0 };
            let a_start = if diverse_major { 11 } else { 0 };
            add(&mut builder, 1, &[&b]);
            add(&mut builder, 1, &[&b[b_start..]]);
            add(&mut builder, 4, &[&a]);
            add(&mut builder, 1, &[&a[a_start..]]);
            let (assembly, _) = assemble(builder);
            let seqs = sequences(&assembly);
            assert!(seqs.contains(&expected(&[&major])[0]));
            assert_eq!(
                seqs.contains(&expected(&[&minor])[0]),
                !diverse_major || diverse_minor,
                "reverse={reverse}, major={diverse_major}, minor={diverse_minor}"
            );
        }
    }

    // Saturating large offsets must not create a spurious match.
    let mut builder = Builder::new(25);
    let mut long_read = vec![b'N'; 1 << 14];
    long_read.extend_from_slice(&minor);
    add(&mut builder, 1, &[&long_read]);
    add(&mut builder, 1, &[&long_read[10..]]);
    add(&mut builder, 4, &[&major]);
    add(&mut builder, 1, &[&major[11..]]);
    let (assembly, _) = assemble(builder);
    assert_eq!(sequences(&assembly), expected(&[&major, &minor]));
}

fn coding_sequence(seed: u64, len: usize) -> Vec<u8> {
    let mut seq = bases(seed, len);
    for codon in seq.as_chunks_mut::<3>().0 {
        if matches!(&*codon, b"TAA" | b"TAG" | b"TGA" | b"ATG") {
            codon[0] = b'C';
        }
    }
    seq[..3].copy_from_slice(b"ATG");
    seq[len - 3..].copy_from_slice(b"TAA");
    seq
}

fn coding_fork_arm(seed: u64, len: usize, first: &[u8]) -> Vec<u8> {
    let mut seq = coding_sequence(seed, len);
    seq[..360].copy_from_slice(&coding_sequence(451, 600)[..360]);
    seq[360..363].copy_from_slice(first);
    seq
}

#[test]
fn orf_branch_defaults_preserve_explicit_library_choices() -> Result<()> {
    let temp = tempfile::tempdir()?;
    let mut config = Config::new(temp.path().join("reads.fa"), temp.path().join("out.fa"));
    config.k = 25;
    config.correction = Correction::Off;
    // A frequent arm stops at the fork. A rarer arm completes the ORF.
    let major = String::from_utf8(coding_fork_arm(452, 540, b"TAA"))?;
    let mut reads = format!(">major\n{major}\n").repeat(11);
    for (seed, len, first) in [(453, 600, b"CAA"), (454, 510, b"GAT")] {
        let seq = String::from_utf8(coding_fork_arm(seed, len, first))?;
        reads.push_str(&format!(
            ">{seed}\n{seq}\n>{seed}b\n{}\n",
            &seq[15..len - 10]
        ));
    }
    std::fs::write(&config.left, reads)?;
    let explicit = |orf_branches| AssemblyOptions {
        orf_branches,
        ..Default::default()
    };
    let off = assemble_with_options(&config, explicit(false))?;
    assert_eq!(off.orf_branch_paths, None);
    let old = std::fs::read(&config.output)?;
    let on = super::assemble(&config)?;
    assert_eq!(on.orf_branch_paths, Some(1));
    assert_eq!(on.orf_extensions, None);
    assert_eq!(on.output_records, off.output_records + 1);
    let new = std::fs::read(&config.output)?;
    assert!(new.starts_with(&old));
    assemble_with_options(&config, explicit(true))?;
    assert_eq!(std::fs::read(&config.output)?, new);

    let long = long::LongReads {
        path: config.left.clone(),
        platform: long::Platform::Auto,
        map_only: true,
        evidence: None,
        resolved: None,
        combined: None,
    };
    let hybrid = assemble_hybrid(&config, MemoryLimit::default(), &long)?;
    assert_eq!(hybrid.orf_branch_paths, None);
    assert_eq!(std::fs::read(&config.output)?, old);
    config.organism = Organism::Prokaryote;
    assert_eq!(super::assemble(&config)?.orf_branch_paths, None);
    let prok = std::fs::read(&config.output)?;
    assemble_with_options(&config, AssemblyOptions::default())?;
    assert_eq!(std::fs::read(&config.output)?, prok);
    assert!(assemble_with_options(&config, explicit(true)).is_err());
    Ok(())
}

#[test]
fn coding_rephasing_requires_links_across_the_shared_path() {
    let coding = coding_sequence(223, 660);
    let right = [&bases(225, 225), &coding[255..]].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        let run = |links: usize, enabled, complete: bool| {
            let mut left = [&coding[..405], &bases(224, 243)].concat();
            if !complete {
                left[..3].copy_from_slice(b"GCT");
            }
            let mut builder = Builder::new(25);
            for seq in [&left, &right] {
                for i in 0..8 {
                    add(&mut builder, 1, &[&orient(&seq[i..])]);
                }
            }
            // Neither mate reaches the shared sequence. Separate local
            // junction observations stay the same as the link count varies.
            for i in 0..links {
                let a = &coding[55 + i..211 + i];
                let b = &coding[452 + i..608 + i];
                let parts = if reverse {
                    [rc(b), rc(a)]
                } else {
                    [a.to_vec(), b.to_vec()]
                };
                add(&mut builder, 1, &[&parts[0], &parts[1]]);
            }
            assemble_with_settings(
                builder,
                None,
                &test_config(),
                &AssemblyOptions {
                    orf_branches: enabled,
                    ..Default::default()
                },
            )
            .0
        };
        let left = [&coding[..405], &bases(224, 243)].concat();
        let old = run(2, false, true);
        let broken = run(2, true, false);
        assert_eq!(broken.orf_branch_paths, 0);
        assert_eq!(broken.transcripts.len(), 2);
        assert_eq!(sequences(&old), expected(&[&left, &right]));
        for n in 0..=2 {
            let new = run(n, true, true);
            assert_eq!(new.orf_branch_paths, usize::from(n == 2), "{reverse} {n}");
            if n == 2 {
                assert_eq!(sequences(&new), expected(&[&left, &right, &coding]));
                for (x, y) in old.transcripts.iter().zip(&new.transcripts) {
                    assert_eq!(x.path, y.path);
                    assert_eq!(x.sequence, y.sequence);
                }
            }
        }
    }
}

#[test]
fn coding_rephasing_can_use_a_pair_beyond_the_immediate_flank() {
    // In the last case the shared segment still fits the 600-base
    // limit, but the additional intervening flank pushes it over.
    for (extra, in_range) in [(0, true), (300, true), (450, false)] {
        let coding = [
            &coding_sequence(227, extra + 3)[..extra],
            &coding_sequence(223, 660),
        ]
        .concat();
        let left = [&coding[..405 + extra], &bases(224, 243)].concat();
        let right = [&bases(225, 225), &coding[255 + extra..]].concat();
        // This fork separates the first mate from the flank just before
        // the shared stretch of 150 bases. The second mate lies beyond it.
        let fork = [&coding[..144], &bases(226, 180)].concat();
        for reverse in [false, true] {
            let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
            let run = |votes: usize, direct: bool, enabled: bool| {
                let mut builder = Builder::new(25);
                for i in 0..8 {
                    add(&mut builder, 1, &[&orient(&right[i..right.len() - i])]);
                    // Preserve local junctions while removing the fragment
                    // link across the two arms of the original left path.
                    if direct {
                        add(&mut builder, 1, &[&orient(&left[i..left.len() - i])]);
                    } else {
                        add(&mut builder, 1, &[&orient(&left[i..365 + extra - i])]);
                        add(
                            &mut builder,
                            1,
                            &[&orient(&left[300 + extra + i..left.len() - i])],
                        );
                    }
                }
                for i in 0..4 {
                    add(&mut builder, 1, &[&orient(&fork[i..fork.len() - i])]);
                }
                for i in 0..votes {
                    let a = &coding[10 + i..110 + i];
                    let b = &coding[452 + extra + i..608 + extra + i];
                    let pair = if reverse {
                        [rc(b), rc(a)]
                    } else {
                        [a.to_vec(), b.to_vec()]
                    };
                    add(&mut builder, 1, &[&pair[0], &pair[1]]);
                }
                assemble_with_settings(
                    builder,
                    None,
                    &test_config(),
                    &AssemblyOptions {
                        orf_branches: enabled,
                        ..Default::default()
                    },
                )
                .0
            };
            let target = expected(&[&coding]).remove(0);
            for (votes, direct, enabled) in [
                (0, false, true),
                (1, false, true),
                (2, false, false),
                (2, false, true),
                (2, true, true),
            ] {
                let result = run(votes, direct, enabled);
                let expected = votes >= 2 && !direct && enabled && in_range;
                assert_eq!(
                    result.orf_branch_paths,
                    usize::from(expected),
                    "{extra} {reverse} {votes} {direct} {enabled}"
                );
                assert_eq!(sequences(&result).contains(&target), expected);
            }
        }
    }
}

#[test]
fn coding_forks_keep_the_original_and_require_a_unique_supported_winner() {
    let original = coding_fork_arm(452, 540, b"TAA");
    let best = coding_fork_arm(453, 600, b"CAA");
    let shorter = coding_fork_arm(454, 510, b"GAT");
    let tied = coding_fork_arm(455, 600, b"GAT");
    for reverse in [false, true] {
        let orient = |seq: &[u8]| if reverse { rc(seq) } else { seq.to_vec() };
        let run = |alternative: &[u8], start, enabled, extend_orfs| {
            let mut builder = Builder::new(25);
            add(&mut builder, 11, &[&orient(&original)]);
            for (seq, begin) in [(&best[..], start), (alternative, 15)] {
                add(&mut builder, 1, &[&orient(seq)]);
                add(&mut builder, 1, &[&orient(&seq[begin..seq.len() - 10])]);
            }
            assemble_with_settings(
                builder,
                None,
                &test_config(),
                &AssemblyOptions {
                    orf_branches: enabled,
                    extend_orfs,
                    ..Default::default()
                },
            )
            .0
        };
        let baseline = run(&shorter, 15, false, false);
        let resolved = run(&shorter, 15, true, false);
        assert_eq!(resolved.orf_branch_paths, 1);
        assert_eq!(resolved.transcripts.len(), baseline.transcripts.len() + 1);
        for (old, new) in baseline.transcripts.iter().zip(&resolved.transcripts) {
            assert_eq!(old.sequence, new.sequence);
            assert_eq!(old.path, new.path);
        }
        assert_eq!(
            expected(&[&resolved.transcripts.last().unwrap().sequence]),
            expected(&[&best])
        );
        assert_eq!(run(&tied, 15, true, false).orf_branch_paths, 0);
        // With only one link to the longer arm the shorter supported
        // coding alternative wins. No extension may be emitted twice.
        let weak = run(&shorter, 390, true, false);
        assert_eq!(weak.orf_branch_paths, 1);
        assert_eq!(
            expected(&[&weak.transcripts.last().unwrap().sequence]),
            expected(&[&shorter])
        );
        let extended = run(&shorter, 15, true, true);
        assert_eq!(extended.orf_extensions, 2);
        assert_eq!(extended.orf_branch_paths, 0);
    }
}

#[test]
fn coding_terminal_alternatives_keep_a_shared_reading_frame() {
    let mut shared = coding_sequence(417, 900);
    shared[840..843].copy_from_slice(b"GGG");
    let original = [&shared[..], &bases(419, 150)].concat();
    let arm = |n, tail| {
        let mut alt = coding_sequence(420, n);
        alt[..840].copy_from_slice(&shared[..840]);
        alt[840..843].copy_from_slice(b"CAA");
        alt.extend(bases(421, tail));
        alt
    };
    let shorter = arm(873, 60);
    let utr = [&original[..920], &bases(422, 70)].concat();
    for reverse in [false, true] {
        let orient = |seq: &[u8]| if reverse { rc(seq) } else { seq.to_vec() };
        let run = |arms: &[&[u8]], enabled, varied| {
            let mut builder = Builder::new(25);
            add(&mut builder, 11, &[&orient(&original)]);
            if varied {
                add(&mut builder, 1, &[&orient(&original[80..1000])]);
            }
            for seq in arms {
                add(&mut builder, 1, &[&orient(seq)]);
                add(&mut builder, 1, &[&orient(&seq[125..seq.len() - 10])]);
            }
            assemble_with_settings(
                builder,
                None,
                &test_config(),
                &AssemblyOptions {
                    orf_branches: enabled,
                    ..Default::default()
                },
            )
            .0
        };
        for alt in [&shorter, &utr] {
            assert_eq!(run(&[alt], true, false).orf_branch_paths, 0);
            let baseline = run(&[alt], false, true);
            let expanded = run(&[alt], true, true);
            assert_eq!(expanded.orf_branch_paths, 1);
            assert_eq!(expanded.transcripts.len(), baseline.transcripts.len() + 1);
            assert_eq!(
                expected(&[&expanded.transcripts.last().unwrap().sequence]),
                expected(&[alt])
            );
        }
        // A small tip-length difference is insufficient. Multiple qualifying
        // alternative ends cannot be resolved by construction order.
        assert_eq!(run(&[&arm(873, 170)], true, true).orf_branch_paths, 0);
        let mut second = [shared[..840].to_vec(), bases(423, 105)].concat();
        second[840..843].copy_from_slice(b"TAG");
        assert_eq!(run(&[&second], true, true).orf_branch_paths, 1);
        for arms in [[&shorter[..], &second[..]], [&second, &shorter]] {
            assert_eq!(run(&arms, true, true).orf_branch_paths, 0);
        }

        // A longer ORF still takes precedence over a qualifying terminal
        // alternative. It must also pass the original coverage check.
        let mut longer = coding_sequence(425, 960);
        longer[..840].copy_from_slice(&shared[..840]);
        longer[840..843].copy_from_slice(b"AAA");
        let expanded = run(&[&shorter, &longer], true, true);
        assert_eq!(expanded.orf_branch_paths, 1);
        assert_eq!(
            expected(&[&expanded.transcripts.last().unwrap().sequence]),
            expected(&[&longer])
        );
        longer.extend(bases(424, 540));
        assert_eq!(run(&[&shorter, &longer], true, true).orf_branch_paths, 0);
    }
}

#[test]
fn coding_fork_requires_one_entrance_and_two_thirds_coding_bases() {
    // The stop codon is not part of the 200 translated amino acids.
    let rare = [coding_sequence(451, 603), bases(456, 298)].concat();
    let mut major = [&rare[..360], &bases(452, 220)].concat();
    major[360] = if rare[360] == b'A' { b'C' } else { b'A' };
    // Join the other entrance at the last selected syncmer of the stem.
    let config = mintx_kmer::ClosedSyncmerConfig { k: 25, s: 17 };
    let fork = mintx_kmer::closed_syncmer_seeds(&major[..360], config)
        .last()
        .unwrap()
        .position;
    let mut other = [bases(457, fork), major[fork..].to_vec()].concat();
    other[fork - 1] = if major[fork - 1] == b'A' { b'C' } else { b'A' };
    for reverse in [false, true] {
        let orient = |seq: &[u8]| if reverse { rc(seq) } else { seq.to_vec() };
        let count = |len, second_entrance| {
            let mut builder = Builder::new(25);
            add(&mut builder, 11, &[&orient(&major)]);
            if second_entrance {
                add(&mut builder, 4, &[&orient(&other)]);
                add(&mut builder, 1, &[&orient(&other[25..550])]);
            }
            add(&mut builder, 1, &[&orient(&rare[..len])]);
            add(&mut builder, 1, &[&orient(&rare[125..580])]);
            let (assembly, _) = assemble_with_settings(
                builder,
                None,
                &test_config(),
                &AssemblyOptions {
                    orf_branches: true,
                    ..Default::default()
                },
            );
            assembly.orf_branch_paths
        };
        assert_eq!(count(900, false), 1);
        assert_eq!(count(901, false), 0);
        assert_eq!(count(900, true), 0);
    }
}

#[test]
fn coding_fork_needs_local_support_even_when_a_pair_spans_the_fork() {
    let rare = coding_sequence(451, 600);
    let major = [&rare[..360], &bases(452, 220)].concat();
    for paired in [false, true] {
        let mut builder = Builder::new(25);
        add(&mut builder, 11, &[&major]);
        add(&mut builder, 1, &[&rare]);
        // Both cases have two fragment votes. The second pair skips
        // the fork, leaving only one observation of the new edge.
        if paired {
            add(&mut builder, 1, &[&rare[125..300], &rare[405..580]]);
        } else {
            add(&mut builder, 1, &[&rare[125..580]]);
        }
        let (assembly, _) = assemble_with_settings(
            builder,
            None,
            &test_config(),
            &AssemblyOptions {
                orf_branches: true,
                ..Default::default()
            },
        );
        assert_eq!(assembly.orf_branch_paths, usize::from(!paired));
    }
}

fn assemble_coding_merge(
    mut builder: Builder,
    minor: &[u8],
    reverse: bool,
    extra_pair: bool,
    extend_orfs: bool,
) -> Assembly {
    if extra_pair {
        // Neither mate covers the junction itself.
        let (left, right) = (&minor[75..300], &minor[405..580]);
        if reverse {
            add(&mut builder, 1, &[&rc(right), &rc(left)]);
        } else {
            add(&mut builder, 1, &[left, right]);
        }
    }
    assemble_with_settings(
        builder,
        None,
        &test_config(),
        &AssemblyOptions {
            extend_orfs,
            ..Default::default()
        },
    )
    .0
}

#[test]
fn coding_extension_checks_the_flank_before_a_short_arm() {
    let minor = coding_sequence(451, 600);
    let major = [&minor[..360], &bases(452, 220)].concat();
    let config = mintx_kmer::ClosedSyncmerConfig { k: 25, s: 17 };
    let start = mintx_kmer::closed_syncmer_seeds(&minor[..360], config)
        .last()
        .unwrap()
        .position;
    // Introduce a second fork just beyond the main one.
    let other = [&minor[start..375], &bases(458, 180)].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        let run = |extra_pair| {
            let mut builder = Builder::new(25);
            add(&mut builder, 16, &[&orient(&major)]);
            add(&mut builder, 1, &[&orient(&minor)]);
            add(&mut builder, 1, &[&orient(&minor[15..580])]);
            add(&mut builder, 1, &[&orient(&other)]);
            assemble_coding_merge(builder, &minor, reverse, extra_pair, true)
        };
        let weak = run(false);
        assert_eq!(weak.orf_extensions, 0);
        assert!(!sequences(&weak).contains(&expected(&[&minor])[0]));
        let strong = run(true);
        assert_eq!(strong.orf_extensions, 1);
        assert!(sequences(&strong).contains(&expected(&[&minor])[0]));
    }
}

#[test]
fn coding_extension_needs_support_beyond_discounted_starts() {
    let minor = coding_sequence(451, 600);
    let major = [&minor[..360], &bases(452, 220)].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        let run = |copies, extra_pair, extend_orfs| {
            let mut builder = Builder::new(25);
            add(&mut builder, 10, &[&orient(&major)]);
            add(&mut builder, 1, &[&orient(&major[15..550])]);
            add(&mut builder, copies, &[&orient(&minor)]);
            // The minor arm has varied starts away from the merge.
            add(&mut builder, 1, &[&orient(&minor[410..580])]);
            assemble_coding_merge(builder, &minor, reverse, extra_pair, extend_orfs)
        };
        for copies in [2, 3] {
            let rejected = run(copies, false, true);
            assert_eq!(sequences(&rejected), sequences(&run(copies, false, false)));
            assert_eq!(rejected.orf_extensions, 0);
            assert!(!sequences(&rejected).contains(&expected(&[&minor])[0]));
        }
        for copies in [1, 2, 3] {
            let rescued = run(copies, true, true);
            assert_eq!(sequences(&rescued), expected(&[&major, &minor]));
            // With four fragment links, ordinary traversal already
            // follows the long minor arm without ORF assistance.
            assert_eq!(rescued.orf_extensions, usize::from(copies < 3));
            if copies == 3 {
                assert_eq!(sequences(&rescued), sequences(&run(copies, true, false)));
            }
        }
    }
}

#[test]
fn coding_extension_needs_a_spanning_orf_and_fragment_support() {
    // The low-depth isoform shares its start codon with the major path,
    // but its stop codon is on the weak arm.
    let minor = coding_sequence(451, 600);
    let major = [&minor[..360], &bases(452, 220)].concat();
    // A short overlap elsewhere on the path makes this join ambiguous,
    // even with two fragments and the same full coding sequence.
    let mut bridged = Builder::new(25);
    add(&mut bridged, 11, &[&major]);
    for start in [0, 15] {
        add(&mut bridged, 1, &[&minor[start..493], &minor[486..]]);
    }
    let (assembly, _) = assemble_with_settings(
        bridged,
        None,
        &test_config(),
        &AssemblyOptions {
            extend_orfs: true,
            ..Default::default()
        },
    );
    assert_eq!(assembly.bridges.len(), 1);
    assert!(assembly.transcripts.iter().any(|tx| tx.bridges == 1));
    assert_eq!(assembly.orf_extensions, 0);

    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        let run = |seq: &[u8], start: usize, enabled, config: &Config| {
            let major = [&seq[..360], &bases(452, 220)].concat();
            let mut builder = Builder::new(25);
            add(&mut builder, 11, &[&orient(&major)]);
            add(&mut builder, 1, &[&orient(seq)]);
            let end = if start == 0 {
                seq.len()
            } else {
                seq.len() - 10
            };
            add(&mut builder, 1, &[&orient(&seq[start..end])]);
            assemble_with_settings(
                builder,
                None,
                config,
                &AssemblyOptions {
                    extend_orfs: enabled,
                    ..Default::default()
                },
            )
            .0
        };
        let config = test_config();
        let baseline = run(&minor, 15, false, &config);
        assert!(!sequences(&baseline).contains(&expected(&[&minor])[0]));
        let extended = run(&minor, 15, true, &config);
        assert_eq!(extended.orf_extensions, 1);
        assert_eq!(sequences(&extended), expected(&[&major, &minor]));
        for (old, new) in baseline.transcripts.iter().zip(&extended.transcripts) {
            assert!(
                new.sequence.starts_with(&old.sequence) || new.sequence.ends_with(&old.sequence)
            );
        }

        // Repeated copies or only one fragment spanning the join.
        for start in [0, 390] {
            assert_eq!(run(&minor, start, true, &config).orf_extensions, 0);
        }
        // An ORF ending entirely in the shared stem is not enough.
        let mut split = minor.clone();
        split[330..333].copy_from_slice(b"TGA");
        assert_eq!(run(&split, 15, true, &config).orf_extensions, 0);
        // Code 4 reads the internal TGA as tryptophan.
        let mut other = test_config();
        other.genetic_code = "4".parse().unwrap();
        other.orf_starts = Some(representatives::OrfStarts::Atg);
        assert_eq!(run(&split, 15, true, &other).orf_extensions, 1);
    }
}

#[test]
fn spanning_pairs_can_back_a_long_minor_arm_at_a_simple_fork() {
    let stem = bases(451, 195);
    let major = [stem.clone(), bases(452, 204)].concat();
    let minor = [stem, bases(453, 211)].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        for extra_pair in [false, true] {
            let mut builder = Builder::new(25);
            add(&mut builder, 11, &[&orient(&major)]);
            for start in [0, 8, 15] {
                add(&mut builder, 1, &[&orient(&minor[start..])]);
            }
            if extra_pair {
                // Neither mate covers the fork itself. Together they
                // identify both the common stem and the rare extension.
                let left = &minor[33..163];
                let right = &minor[230..360];
                if reverse {
                    add(&mut builder, 1, &[&rc(right), &rc(left)]);
                } else {
                    add(&mut builder, 1, &[left, right]);
                }
            }
            let (assembly, _) = assemble(builder);
            let seqs = sequences(&assembly);
            assert!(seqs.contains(&expected(&[&major])[0]));
            assert_eq!(seqs.contains(&expected(&[&minor])[0]), extra_pair);
        }
    }
}

#[test]
fn paired_retry_requires_a_spanning_fragment_and_preserves_the_major_arm() {
    let stem = bases(451, 650);
    let major = [stem.clone(), bases(452, 204)].concat();
    let minor = [stem, bases(453, 211)].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        let build = |spanning, paired| {
            let mut builder = Builder::new(25);
            add(&mut builder, 11, &[&orient(&major)]);
            add(&mut builder, 1, &[&orient(&minor)]);
            add(&mut builder, 1, &[&orient(&minor[15..])]);
            if spanning {
                let left = &minor[485..615];
                let right = &minor[685..815];
                if reverse {
                    add(&mut builder, 1, &[&rc(right), &rc(left)]);
                } else {
                    add(&mut builder, 1, &[left, right]);
                }
            }
            sequences(&assemble_with_pairs(builder, paired).0)
        };
        assert_eq!(build(false, Some(100)), expected(&[&major]));
        assert_eq!(build(true, Some(100)), expected(&[&major, &minor]));
        assert!(!build(true, None).contains(&minor.clone().min(rc(&minor))));
    }
}

#[test]
fn dropping_a_weak_tail_keeps_the_shared_stem_for_another_arm() {
    let stem = bases(451, 315);
    let major = [stem.clone(), bases(452, 135)].concat();
    let minor = [stem, bases(453, 315)].concat();
    let control = bases(9059, 1400);
    for weak_tail in [false, true] {
        let mut builder = Builder::new(25);
        // Four fragments observe the major arm. Two continue beyond
        // it, but only one reaches its tip when the last read is short.
        add(&mut builder, 1, &[&major, &control]);
        add(&mut builder, 1, &[&major[230..420], &control]);
        add(&mut builder, 1, &[&major[230..390]]);
        let stop = if weak_tail { 390 } else { major.len() };
        add(&mut builder, 1, &[&major[230..stop]]);
        // The minor arm needs the retry from the shared stem.
        add(&mut builder, 1, &[&minor]);
        add(&mut builder, 1, &[&minor[155..280], &minor[350..455]]);
        let seqs = with_long_control(builder, Some(100), 1400);
        if weak_tail {
            assert_eq!(seqs, expected(&[&minor]));
        } else {
            assert_eq!(seqs, expected(&[&major, &minor]));
        }
    }
}

#[test]
fn a_low_depth_exon_skipping_path_rejoins_the_abundant_transcript() {
    let full = bases(4839, 504);
    let skipped = [&full[..202], &full[285..]].concat();
    for reverse in [false, true] {
        let mut builder = Builder::new(25);
        add(&mut builder, 18, &[&full]);
        let minor = if reverse {
            rc(&skipped)
        } else {
            skipped.clone()
        };
        add(&mut builder, 2, &[&minor]);
        let (assembly, _) = assemble(builder);
        assert_eq!(sequences(&assembly), expected(&[&full, &skipped]));
    }
}

#[test]
fn a_shallow_splice_needs_a_canonical_gap_and_a_second_flanking_fragment() {
    for reverse in [false, true] {
        for canonical in [false, true] {
            let mut full = bases(4839, 504);
            full[202..204].copy_from_slice(if canonical { b"GT" } else { b"GG" });
            full[283..285].copy_from_slice(b"AG");
            let skipped = [&full[..202], &full[285..]].concat();
            let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
            for (second_mate, organism) in [
                (false, Organism::Eukaryote),
                (true, Organism::Eukaryote),
                (true, Organism::Prokaryote),
            ] {
                let mut builder = Builder::new(25);
                // Reads covering the retained interval stop inside it. They
                // support both boundaries but cannot link the outer exons.
                add(&mut builder, 5, &[&orient(&full[..275])]);
                add(&mut builder, 5, &[&orient(&full[212..])]);
                add(&mut builder, 1, &[&orient(&skipped)]);
                let left = orient(&skipped[70..212]);
                let right = orient(&skipped[265..]);
                if !second_mate {
                    add(&mut builder, 1, &[&left]);
                } else if reverse {
                    add(&mut builder, 1, &[&right, &left]);
                } else {
                    add(&mut builder, 1, &[&left, &right]);
                }
                let (assembly, _) = assemble_with_model(
                    builder,
                    None,
                    &Config {
                        organism,
                        ..test_config()
                    },
                );
                let rescued = canonical && second_mate && organism == Organism::Eukaryote;
                assert_eq!(assembly.splice_paths, usize::from(rescued));
                let want = if rescued {
                    expected(&[&full, &skipped])
                } else {
                    expected(&[&full])
                };
                assert!(
                    sequences(&assembly) == want,
                    "{reverse} {canonical} {second_mate}"
                );
            }
        }
    }
}

fn four_way_junction() -> (Vec<u8>, Vec<u8>, usize, usize) {
    use mintx_kmer::{closed_syncmer_seeds, ClosedSyncmerConfig};

    let mut a = bases(863, 380);
    let seed = closed_syncmer_seeds(&a, ClosedSyncmerConfig { k: 25, s: 17 })
        .into_iter()
        .find(|s| s.position >= 165)
        .unwrap();
    let i = seed.position;
    let j = i + 25;
    // Both molecules share exactly one graph vertex.
    let mut b = bases(61, a.len());
    b[i..j].copy_from_slice(&a[i..j]);
    for x in [i - 1, j] {
        a[x] = b'A';
        b[x] = b'T';
    }
    (a, b, i, j)
}

#[test]
fn one_fragment_cannot_phase_a_four_way_junction() {
    let (a, b, i, j) = four_way_junction();
    for witnesses in 1..=2 {
        let mut builder = Builder::new(25);
        for molecule in [&a, &b] {
            add(&mut builder, 4, &[&molecule[..j]]);
            add(&mut builder, 4, &[&molecule[i..]]);
            add(&mut builder, witnesses, &[molecule]);
        }
        let (assembly, _) = assemble(builder);
        if witnesses == 1 {
            assert_eq!(
                sequences(&assembly),
                expected(&[&a[..j], &a[i..], &b[..j], &b[i..]])
            );
        } else {
            assert_eq!(sequences(&assembly), expected(&[&a, &b]));
        }
    }
}

#[test]
fn weak_pair_at_one_vertex_needs_distinct_flanks_of_comparable_depth() {
    let (major, minor, i, j) = four_way_junction();
    // The shared vertex ends at j. The last two cases leave less and
    // more than k bases beyond the shared vertex, respectively.
    for (end, extra, rescued) in [
        (minor.len(), 0, true),
        (minor.len(), 12, false),
        (j + 20, 0, false),
        (j + 30, 0, true),
    ] {
        let arm = &minor[..end];
        let mut builder = Builder::new(25);
        for start in 0..12 {
            add(&mut builder, 1, &[&major[start..]]);
        }
        for start in 0..3 {
            add(&mut builder, 1, &[&arm[start..]]);
        }
        add(&mut builder, extra, &[&arm[i..]]);
        let (assembly, _) = assemble(builder);
        let seqs = sequences(&assembly);
        assert!(seqs.contains(&expected(&[&major])[0]));
        assert_eq!(
            seqs.contains(&expected(&[arm])[0]),
            rescued,
            "{end} {extra}"
        );
    }
}

#[test]
fn only_a_unique_fragment_supported_short_overlap_is_bridged() {
    let molecule = bases(1337, 190);
    let left = &molecule[..100];
    let right = &molecule[90..];
    let mut linked = Builder::new(25);
    add(&mut linked, 3, &[left, right]);
    let (assembly, _) = assemble(linked);
    assert_eq!(assembly.bridges.len(), 1);
    assert_eq!(assembly.transcripts[0].bridges, 1);
    assert_eq!(sequences(&assembly), expected(&[&molecule]));

    let mut independent = Builder::new(25);
    add(&mut independent, 3, &[left]);
    add(&mut independent, 3, &[right]);
    let (assembly, _) = assemble(independent);
    assert_eq!(assembly.bridges.len(), 0);
    assert_eq!(sequences(&assembly), expected(&[left, right]));

    let mut competing = Builder::new(25);
    let other = [&right[..10], &bases(7, 90)].concat();
    add(&mut competing, 3, &[left, right]);
    add(&mut competing, 3, &[left, &other]);
    let (assembly, _) = assemble(competing);
    assert_eq!(assembly.bridges.len(), 0);
    assert_eq!(sequences(&assembly), expected(&[left, right, &other]));
}

#[test]
fn independent_tips_require_two_fragments_moderate_depth_and_nineteen_bases() {
    let molecule = bases(951, 275);
    for (overlap, n, join) in [
        (18, 3, false),
        (19, 2, true),
        (23, 3, true),
        (23, 10, false),
    ] {
        let left = &molecule[..155];
        let right = &molecule[155 - overlap..];
        for reverse in [false, true] {
            let mut builder = Builder::new(25);
            if reverse {
                add(&mut builder, 3, &[&rc(right)]);
                add(&mut builder, n, &[left]);
            } else {
                add(&mut builder, n, &[left]);
                add(&mut builder, 3, &[right]);
            }
            let (assembly, _) = assemble(builder);
            assert_eq!(assembly.bridges.overlap_only, usize::from(join));
            assert!(assembly.transcripts.iter().all(|t| t.bridges == 0));
            if join {
                assert_eq!(sequences(&assembly), expected(&[&molecule]));
            } else {
                assert_eq!(sequences(&assembly), expected(&[left, right]));
            }
        }
    }
    // Two observations from the same fragment cast only one vote.
    let mut builder = Builder::new(25);
    add(&mut builder, 1, &[&molecule[..155], &molecule[..155]]);
    add(&mut builder, 3, &[&molecule[132..]]);
    assert_eq!(assemble(builder).0.bridges.len(), 0);

    // The left tip has sufficient depth to emit on its own but its
    // two reads share at most 83 - k of the 155 - k transition bases.
    let mut builder = Builder::new(25);
    add(&mut builder, 1, &[&molecule[..120]]);
    add(&mut builder, 1, &[&molecule[37..155]]);
    add(&mut builder, 3, &[&molecule[132..]]);
    let (assembly, _) = assemble(builder);
    assert_eq!(assembly.bridges.len(), 0);
    assert_eq!(
        sequences(&assembly),
        expected(&[&molecule[..155], &molecule[132..]])
    );
}

#[test]
fn a_repeated_anchor_anywhere_in_the_graph_blocks_sequence_only_joins() {
    let molecule = bases(952, 275);
    let left = &molecule[..155];
    let right = &molecule[132..];
    for start in [132, 136] {
        let mut decoy = bases(953, 180);
        decoy[82..101].copy_from_slice(&rc(&molecule[start..start + 19]));
        let mut builder = Builder::new(25);
        add(&mut builder, 3, &[left]);
        add(&mut builder, 3, &[right]);
        add(&mut builder, 1, &[&decoy]);
        assert_eq!(assemble(builder).0.bridges.len(), 0);
    }
}

#[test]
fn conflicting_fragment_links_block_a_longer_sequence_only_match() {
    let molecule = bases(954, 275);
    let left = &molecule[..155];
    let right = &molecule[132..];
    let a = [&left[145..], &bases(955, 120)].concat();
    let b = [&left[145..], &bases(956, 120)].concat();
    for conflict in [false, true] {
        let mut builder = Builder::new(25);
        add(&mut builder, 3, &[right]);
        add(&mut builder, 2, &[left, &a]);
        if conflict {
            add(&mut builder, 2, &[left, &b]);
        }
        let (assembly, _) = assemble(builder);
        assert_eq!(assembly.bridges.len(), usize::from(!conflict));
        assert_eq!(assembly.bridges.overlap_only, 0);
    }
}

#[test]
fn neighboring_pairs_need_two_fragments_per_tip_and_a_long_exact_overlap() {
    let molecule = bases(771, 450);
    let stem = &molecule[..140];
    let left = &molecule[..266];
    let sibling = [stem, &bases(772, 124)].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        for (copies, overlap, linked, should_join) in [
            (2, 16, true, true),
            (1, 16, true, false),
            (2, 15, true, false),
            (2, 16, false, false),
        ] {
            let right = &molecule[266 - overlap..];
            let mut builder = Builder::new(25);
            add(&mut builder, copies, &[&orient(left)]);
            add(&mut builder, 2, &[&orient(&sibling)]);
            add(&mut builder, 2, &[&orient(right)]);
            // The first mate is confined to the common stem, not the
            // branch whose last 16 bases match the other tip.
            if linked {
                if reverse {
                    add(&mut builder, 1, &[&rc(right), &rc(&stem[..100])]);
                } else {
                    add(&mut builder, 1, &[&stem[..100], right]);
                }
            }
            let (assembly, _) = assemble(builder);
            assert_eq!(assembly.bridges.len(), usize::from(should_join));
            if should_join {
                assert_eq!(sequences(&assembly), expected(&[&molecule, &sibling]));
            }
        }
    }
}

#[test]
fn neighboring_pairs_cannot_choose_between_competing_exact_tips() {
    let molecule = bases(810, 420);
    let left = &molecule[..250];
    let right = &molecule[232..];
    let sibling = [&left[..100], &bases(811, 95), &left[232..]].concat();
    for direct in [false, true] {
        let mut builder = Builder::new(25);
        add(&mut builder, 3, &[left]);
        add(&mut builder, 3, &[&sibling]);
        add(&mut builder, 2, &[&left[..85], right]);
        if direct {
            add(&mut builder, 1, &[left, right]);
        }
        let (assembly, _) = assemble(builder);
        assert_eq!(assembly.bridges.len(), usize::from(direct));
        if direct {
            assert_eq!(sequences(&assembly), expected(&[&molecule, &sibling]));
        }
    }
}

#[test]
fn nonreciprocal_direct_evidence_still_blocks_an_indirect_proposal() {
    let molecule = bases(864, 420);
    let left = &molecule[..220];
    let right = &molecule[202..];
    let other_branch = [&left[..120], &bases(865, 117)].concat();
    let competitor = [&bases(866, 180), &left[202..]].concat();
    let alternative = [&right[..18], &bases(867, 163)].concat();
    let mut builder = Builder::new(25);
    add(&mut builder, 3, &[left]);
    add(&mut builder, 3, &[&other_branch]);
    add(&mut builder, 1, &[&left[..90], right]);
    // The competitor is directly linked to two possible right ends.
    // Neither of its proposals is reciprocal, but both are stronger
    // than the indirect link from the shared prefix.
    add(&mut builder, 2, &[&competitor, right]);
    add(&mut builder, 2, &[&competitor, &alternative]);
    let (assembly, _) = assemble(builder);
    assert_eq!(assembly.bridges.len(), 0);
}

#[test]
fn multiple_neighbors_can_nominate_the_same_unique_bridge() {
    let molecule = bases(844, 420);
    let left = &molecule[..220];
    let right = &molecule[202..];
    let alt_left = [&left[..120], &bases(845, 114)].concat();
    let alt_right = [&bases(846, 110), &right[100..]].concat();
    for extra in [false, true] {
        let mut builder = Builder::new(25);
        for read in [left, right, &alt_left, &alt_right] {
            add(&mut builder, 3, &[read]);
        }
        // Both reads land on shared sequence one segment from the break.
        add(&mut builder, 1, &[&left[..90], &right[130..]]);
        if extra {
            add(&mut builder, 1, &[&left[..90], right]);
            add(&mut builder, 1, &[left, &right[130..]]);
        }
        let (assembly, _) = assemble(builder);
        assert_eq!(assembly.bridges.len(), 1);
        assert!(sequences(&assembly).contains(&expected(&[&molecule])[0]));
    }
}

#[test]
fn a_fragment_can_correct_a_single_unconfirmed_terminal_base_only() {
    let molecule = bases(276, 192);
    let mut left = molecule[..100].to_vec();
    let right = &molecule[84..];
    left[99] = if left[99] == b'A' { b'C' } else { b'A' };
    for reverse in [false, true] {
        for observations in [1, 2] {
            let mut builder = Builder::new(25);
            if reverse {
                add(&mut builder, observations, &[&rc(right), &rc(&left)]);
            } else {
                add(&mut builder, observations, &[&left, right]);
            }
            add(&mut builder, 3, &[right]);
            let (assembly, _) = assemble(builder);
            if observations == 1 {
                assert_eq!(assembly.bridges.len(), 1);
                assert_eq!(sequences(&assembly), expected(&[&molecule]));
            } else {
                assert_eq!(assembly.bridges.len(), 0);
                assert_eq!(sequences(&assembly), expected(&[&left, right]));
            }
        }
    }
}

#[test]
fn paired_terminal_errors_require_single_observations_on_both_tips() {
    let molecule = bases(276, 192);
    let mut left = molecule[..109].to_vec();
    let mut right = molecule[89..].to_vec();
    for base in [&mut left[106], &mut right[1]] {
        *base = if *base == b'A' { b'C' } else { b'A' };
    }
    for reverse in [false, true] {
        for (repeat_left, repeat_right) in [(false, false), (true, false), (false, true)] {
            let mut builder = Builder::new(25);
            let mut pair = |l: &[u8], r: &[u8]| {
                if reverse {
                    add(&mut builder, 1, &[&rc(r), &rc(l)]);
                } else {
                    add(&mut builder, 1, &[l, r]);
                }
            };
            pair(&left, &right);
            pair(
                if repeat_left { &left } else { &left[..90] },
                if repeat_right { &right } else { &right[20..] },
            );
            let (assembly, _) = assemble(builder);
            if repeat_left || repeat_right {
                assert_eq!(assembly.bridges.len(), 0);
                assert_eq!(assembly.bridges.trimmed_bases, 0);
                assert_eq!(sequences(&assembly), expected(&[&left, &right]));
            } else {
                assert_eq!(assembly.bridges.len(), 1);
                assert_eq!(assembly.bridges.trimmed_ends, 2);
                assert_eq!(assembly.bridges.trimmed_bases, 5);
                assert_eq!(sequences(&assembly), expected(&[&molecule]));
            }
        }
    }
}

#[test]
fn a_longer_tip_can_be_cut_only_when_the_disagreement_is_unconfirmed() {
    let molecule = bases(276, 240);
    let mut left = molecule[..120].to_vec();
    let right = &molecule[94..];
    left[108] = if left[108] == b'A' { b'C' } else { b'A' };
    for reverse in [false, true] {
        for copies in [1, 2] {
            let mut builder = Builder::new(25);
            if reverse {
                add(&mut builder, copies, &[&rc(right), &rc(&left)]);
            } else {
                add(&mut builder, copies, &[&left, right]);
            }
            add(&mut builder, 3, &[right]);
            let (assembly, _) = assemble(builder);
            if copies == 1 {
                assert_eq!(assembly.bridges.trimmed_bases, 12);
                assert_eq!(sequences(&assembly), expected(&[&molecule]));
            } else {
                assert_eq!(assembly.bridges.len(), 0);
                assert_eq!(sequences(&assembly), expected(&[&left, right]));
            }
        }
    }
}

#[test]
fn a_repeated_near_tip_can_overrule_distance_to_the_disagreement() {
    let molecule = bases(276, 240);
    let mut left = molecule[..120].to_vec();
    let right = &molecule[92..];
    // The mismatch is 16 bases from the left segment's end and 13
    // from the start of the right. Only the left side can be clipped.
    left[104] = if left[104] == b'A' { b'C' } else { b'A' };
    for reverse in [false, true] {
        let mut builder = Builder::new(25);
        if reverse {
            add(&mut builder, 1, &[&rc(right), &rc(&left)]);
        } else {
            add(&mut builder, 1, &[&left, right]);
        }
        add(&mut builder, 3, &[right]);
        let (assembly, _) = assemble(builder);
        assert_eq!(assembly.bridges.trimmed_bases, 16);
        assert_eq!(sequences(&assembly), expected(&[&molecule]));
    }
}

#[test]
fn a_short_terminal_correction_needs_three_linking_fragments() {
    let molecule = bases(276, 192);
    let mut left = molecule[..100].to_vec();
    let right = &molecule[90..];
    left[99] = if left[99] == b'A' { b'C' } else { b'A' };
    for reverse in [false, true] {
        for links in [2, 3] {
            let mut builder = Builder::new(25);
            // Only one read reaches the disagreement on the left. The
            // other fragments link the same two segments farther out.
            let mut pair = |l: &[u8], r: &[u8]| {
                if reverse {
                    add(&mut builder, 1, &[&rc(r), &rc(l)]);
                } else {
                    add(&mut builder, 1, &[l, r]);
                }
            };
            pair(&left, right);
            for i in 1..links {
                pair(&left[..96 - 4 * i], &right[4 * i..]);
            }
            let (assembly, _) = assemble(builder);
            if links == 3 {
                assert_eq!(assembly.bridges.trimmed_bases, 1);
                assert_eq!(sequences(&assembly), expected(&[&molecule]));
            } else {
                assert_eq!(assembly.bridges.len(), 0);
                assert_eq!(sequences(&assembly), expected(&[&left, right]));
            }
        }
    }
}

#[test]
fn competing_corrections_do_not_change_either_dead_end() {
    let right = bases(174, 94);
    let mut overlap = right[..16].to_vec();
    overlap[15] = if overlap[15] == b'A' { b'C' } else { b'A' };
    let a = [bases(8, 89), overlap.clone()].concat();
    let b = [bases(26, 92), overlap].concat();
    let mut builder = Builder::new(25);
    add(&mut builder, 1, &[&a, &right]);
    add(&mut builder, 1, &[&b, &right]);
    let (assembly, _) = assemble(builder);
    assert_eq!(assembly.bridges.len(), 0);
    assert_eq!(assembly.bridges.trimmed_bases, 0);
    assert_eq!(sequences(&assembly), expected(&[&right]));
}

#[test]
fn an_isolated_cross_between_emitted_paths_needs_additional_evidence() {
    let left = bases(700, 221);
    let right = bases(701, 238);
    let a = [left.clone(), bases(702, 192)].concat();
    let b = [bases(703, 197), right.clone()].concat();
    let cross = [left, right].concat();
    for witnesses in [2, 3] {
        let mut builder = Builder::new(25);
        add(&mut builder, 5, &[&a]);
        add(&mut builder, 5, &[&b]);
        add(&mut builder, witnesses, &[&cross]);
        let (assembly, _) = assemble(builder);
        let mut truth = vec![a.as_slice(), b.as_slice()];
        if witnesses == 3 {
            truth.push(&cross);
        }
        assert_eq!(sequences(&assembly), expected(&truth), "{witnesses}");
    }
}

#[test]
fn a_repeated_read_cannot_join_independently_supported_arms() {
    let left = bases(700, 221);
    let right = bases(701, 238);
    let a = [left.clone(), bases(702, 192)].concat();
    let b = [bases(703, 197), right.clone()].concat();
    let cross = [left, right].concat();
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        for offset in [0, 17, 1 << 14] {
            let mut builder = Builder::new(25);
            add(&mut builder, 5, &[&orient(&a)]);
            add(&mut builder, 5, &[&orient(&b)]);
            // Different starts well inside each arm support the alternatives
            // without changing the counts at the two branch points.
            add(&mut builder, 1, &[&orient(&a[254..])]);
            add(&mut builder, 1, &[&orient(&b[..135])]);
            if offset < cross.len() {
                add(&mut builder, 2, &[&orient(&cross)]);
                add(
                    &mut builder,
                    1,
                    &[&orient(&cross[offset..cross.len() - offset])],
                );
            } else {
                // Saturated offsets cannot prove identical starts.
                let mut padded = vec![b'N'; offset];
                padded.extend(orient(&cross));
                add(&mut builder, 3, &[&padded]);
            }
            let (assembly, _) = assemble(builder);
            let mut truth = vec![a.as_slice(), b.as_slice()];
            if offset != 0 {
                truth.push(&cross);
            }
            assert!(
                sequences(&assembly) == expected(&truth),
                "{reverse} {offset}"
            );
        }
    }
}

#[test]
fn a_crowded_fork_needs_a_dominant_continuation_and_two_witnesses() {
    // The last 25 bases of the stem select a syncmer. Each suffix
    // reaches a different next syncmer, producing ten outgoing arms.
    let stem = bases(21, 240);
    let main = [stem.clone(), bases(821, 120)].concat();
    for (depth, witnesses, accepted) in [(63, 63, false), (64, 1, false), (64, 2, true)] {
        let mut builder = Builder::new(25);
        add(&mut builder, witnesses, &[&main]);
        add(&mut builder, depth - witnesses, &[&stem]);
        add(&mut builder, depth - witnesses, &[&main[215..]]);
        for seed in 822..=830 {
            let minor = [stem.clone(), bases(seed, 120)].concat();
            add(&mut builder, 16, &[&minor]);
        }
        let (assembly, _) = assemble(builder);
        assert_eq!(
            sequences(&assembly).contains(&main.clone().min(rc(&main))),
            accepted,
            "depth {depth}, witnesses {witnesses}"
        );
    }
}

#[test]
fn low_fraction_pruning_is_local_and_capped() {
    let main = bases(662, 358);
    let alternate = [&main[..160], &bases(463, 198)].concat();
    let isolated = bases(841, 258);
    for (depth, minor, removed) in [(19, 1, 0), (20, 1, 1), (340, 16, 0)] {
        let mut builder = Builder::new(25);
        add(&mut builder, depth, &[&main]);
        add(&mut builder, minor, &[&alternate]);
        add(&mut builder, 2, &[&isolated]);
        let (assembly, pruned) = assemble(builder);
        assert_eq!(pruned.low_fraction, removed);
        assert!(sequences(&assembly).contains(&isolated.clone().min(rc(&isolated))));
    }
}

#[test]
fn two_flanked_copies_spell_the_observed_sequence_without_extra_depth() {
    let left = bases(619, 230);
    let right = bases(620, 170);
    let unit = bases(621, 42);
    let spacer = bases(622, 19);
    for (prefix, suffix) in [(&left, &right), (&right, &left)] {
        let seq = [&prefix[..], &unit, &spacer, &unit, &suffix[..]].concat();
        let mut builder = Builder::new(25);
        add(&mut builder, 2, &[&seq]);
        add(&mut builder, 1, &[&rc(&seq)]);
        let (assembly, _) = assemble(builder);
        assert_eq!(sequences(&assembly), expected(&[&seq]));
        let tx = &assembly.transcripts[0];
        assert_eq!(tx.path.len(), 5);
        assert_eq!(tx.path[1], tx.path[3]);
        assert_eq!(tx.bridges, 0);
        // Only the overhangs, each at most STEP - 1, can be missing.
        let span = seq.len() - 25;
        let shortest = span - 2 * (graph::STEP - 1);
        assert!((3 * shortest..=3 * span).contains(&(tx.mass as usize)));
    }
}

#[test]
fn weak_or_higher_copy_evidence_does_not_assert_two_copies() {
    let left = bases(619, 230);
    let right = bases(620, 170);
    let unit = bases(621, 42);
    let spacer = bases(622, 19);
    let middle = [&unit[..], &spacer, &unit].concat();
    let both = [&left[..], &middle, &right].concat();
    let triple = [&left[..], &middle, &spacer, &unit, &right].concat();
    let prefix = [&left[..], &middle].concat();
    let suffix = [&middle[..], &right].concat();
    for (reads, n) in [
        (vec![&both], 2),
        (vec![&triple], 4),
        (vec![&prefix, &suffix], 4),
    ] {
        let mut builder = Builder::new(25);
        for read in reads {
            add(&mut builder, n, &[read]);
        }
        let (assembly, _) = assemble(builder);
        for tx in assembly.transcripts {
            let mut ids = std::collections::HashSet::new();
            assert!(tx.path.iter().all(|h| ids.insert(h.index())));
        }
    }
}

#[test]
fn completing_and_clipping_ends_preserves_neighbors_across_sequence_blocks() {
    let mut builder = Builder::new(31);
    let reads: Vec<_> = (0..40).map(|seed| bases(seed + 11000, 8192)).collect();
    for read in &reads {
        add(&mut builder, 1, &[read]);
    }
    let (graph, fragments) = builder.finish();
    let (mut compact, _, (ends, _)) = Compact::build(graph, fragments.tails);
    assert!(ends > reads.len());
    assert_eq!(compact.segments.len(), reads.len());
    let mut original: Vec<_> = compact
        .segments
        .iter()
        .map(|s| compact.bases(s).to_vec())
        .collect();
    let mut observed: Vec<_> = original.iter().map(|s| rc(s).min(s.clone())).collect();
    observed.sort();
    let mut expected: Vec<_> = reads.iter().map(|s| rc(s).min(s.clone())).collect();
    expected.sort();
    assert_eq!(observed, expected);
    for (i, seq) in original.iter_mut().enumerate().step_by(2) {
        let id = graph::Handle::new(i);
        compact.clip_end(id, 2);
        compact.clip_end(id.rev(), 3);
        seq.truncate(seq.len() - 2);
        seq.drain(..3);
    }
    for (segment, seq) in compact.segments.iter().zip(original) {
        assert_eq!(compact.bases(segment), seq);
    }
}

#[test]
fn a_hairpin_can_become_a_dead_end_only_after_compaction() {
    let left = bases(3, 49);
    let read = [left.as_slice(), &rc(&left)[..18]].concat();
    let reverse = rc(&read);
    for input in [&read, &reverse] {
        let mut builder = Builder::new(25);
        add(&mut builder, 1, &[input]);
        let (mut graph, fragments) = builder.finish();
        graph.simplify();
        // The raw vertex still has a successor. That edge has already
        // been traversed on the other strand when the segment ends.
        assert_eq!(fragments.tails.len(), 1);
        assert!(graph.linear(fragments.tails[0].vertex()));
        let (compact, _, completed) = Compact::build(graph, fragments.tails);
        assert_eq!(completed, (1, 4));
        assert_eq!(compact.segments.len(), 1);
        let sequence = compact.bases(&compact.segments[0]);
        assert!(sequence == read || sequence == reverse);
    }
}

#[test]
fn cycles_and_hairpins_never_reuse_a_segment_in_one_path() {
    let repeat = bases(922, 78);
    let palindrome = [repeat.clone(), rc(&repeat)].concat();
    for seq in [
        repeat.repeat(8),
        palindrome,
        b"ACGT".repeat(50),
        b"A".repeat(80),
    ] {
        let mut builder = Builder::new(25);
        add(&mut builder, 2, &[&seq]);
        let (assembly, _) = assemble(builder);
        for t in assembly.transcripts {
            let mut ids = std::collections::HashSet::new();
            assert!(t.path.iter().all(|id| ids.insert(id.index())));
            assert!(t.sequence.len() <= seq.len());
            assert!(t.bridges < t.path.len());
        }
    }
}

#[test]
fn deep_votes_distinguish_a_majority_from_a_tie_beyond_255() {
    let short = bases(9063, 200);
    let long = bases(9064, 600);
    for linked in [200, 201] {
        let mut builder = Builder::new(25);
        add(&mut builder, linked, &[&short, &long]);
        add(&mut builder, 400 - linked, &[&short[20..180]]);
        add(&mut builder, 3, &[&long]);
        let (assembly, _) = assemble_with_model(
            builder,
            Some(100),
            &Config {
                high_depth: HighDepth::On,
                ..test_config()
            },
        );
        assert_eq!(assembly.high_depth_segments, 1);
        assert_eq!(assembly.saturated_segments, 0);
        let want = if linked == 200 {
            expected(&[&short, &long])
        } else {
            expected(&[&long])
        };
        assert_eq!(sequences(&assembly), want);
    }
}

#[test]
fn prokaryote_retains_supported_short_isolated_units() {
    let short = bases(9062, 200);
    let long = bases(9059, 600);
    for organism in [Organism::Eukaryote, Organism::Prokaryote] {
        let mut builder = Builder::new(25);
        add(&mut builder, 6, &[&short]);
        add(&mut builder, 3, &[&long]);
        let (assembly, _) = assemble_with_model(
            builder,
            Some(100),
            &Config {
                organism,
                ..test_config()
            },
        );
        assert_eq!(
            sequences(&assembly),
            if organism == Organism::Prokaryote {
                expected(&[&long, &short])
            } else {
                expected(&[&long])
            }
        );
    }
}

#[test]
fn longer_shared_exons_need_multiple_spanning_fragments() {
    let isoform = |left, right| {
        [
            bases(817, 162),
            bases(left, 95),
            bases(811, 290),
            bases(right, 115),
            bases(819, 180),
        ]
        .concat()
    };
    let a = isoform(812, 813);
    let b = isoform(814, 815);
    let c = isoform(812, 815);
    for reverse in [false, true] {
        let orient = |s: &[u8]| if reverse { rc(s) } else { s.to_vec() };
        for votes in 0..=3 {
            let mut builder = Builder::new(25);
            add(&mut builder, 9, &[&orient(&a)]);
            add(&mut builder, 7, &[&orient(&b)]);
            // Both sides have separate coverage. Only the paired reads
            // distinguish C from the unobserved fourth combination.
            for i in 0..votes {
                let left = orient(&c[150 + i..290 + i]);
                let right = orient(&c[520 + i..660 + i]);
                if reverse {
                    add(&mut builder, 1, &[&right, &left]);
                } else {
                    add(&mut builder, 1, &[&left, &right]);
                }
            }
            let (assembly, _) = assemble(builder);
            let want = if votes >= 3 {
                expected(&[&a, &b, &c])
            } else {
                expected(&[&a, &b])
            };
            assert_eq!(assembly.transcripts.len(), want.len(), "{votes} {reverse}");
            assert_eq!(sequences(&assembly), want);
        }
    }
}

#[test]
fn exact_deep_votes_do_not_discard_a_full_short_insert() {
    let short = bases(9062, 200);
    let long = bases(9059, 600);
    let mut builder = Builder::new(25);
    add(&mut builder, 300, &[&short]);
    add(&mut builder, 3, &[&long]);
    let (assembly, _) = assemble_with_model(
        builder,
        Some(100),
        &Config {
            high_depth: HighDepth::On,
            ..test_config()
        },
    );
    assert_eq!(sequences(&assembly), expected(&[&short, &long]));
}

#[test]
fn automatic_high_depth_requires_strong_continuation_at_one_end_of_a_short_walk() {
    let short = bases(9063, 200);
    let long = bases(9064, 600);
    for (forward, backward, total, paired, drop) in [
        (229, 0, 255, Some(100), false),
        (230, 0, 255, Some(100), true),
        (254, 0, 255, Some(100), true),
        (0, 270, 300, Some(100), true),
        (135, 135, 300, Some(100), false),
        (269, 0, 300, Some(100), false),
        (270, 0, 300, Some(60), false),
        (270, 0, 300, None, false),
        (0, 0, 300, Some(100), false),
    ] {
        let mut builder = Builder::new(25);
        add(&mut builder, forward, &[&short, &long]);
        add(&mut builder, backward, &[&long, &short]);
        let unlinked = if forward + backward == 0 {
            &short[..]
        } else {
            &short[20..180]
        };
        add(&mut builder, total - forward - backward, &[unlinked]);
        add(&mut builder, 3, &[&long]);
        let (assembly, _) = assemble_with_pairs(builder, paired);
        assert_eq!(
            assembly.deep_incomplete,
            usize::from(drop),
            "{forward}/{backward}/{total}"
        );
        let want = if drop {
            expected(&[&long])
        } else {
            expected(&[&short, &long])
        };
        assert_eq!(
            sequences(&assembly),
            want,
            "{forward}/{backward}/{total} {paired:?}"
        );
    }
}

#[test]
fn crowded_pairs_need_reciprocal_support_and_local_depth() {
    // A common syncmer separates ten equally abundant entrance/exit pairs.
    let repeat = &bases(21, 240)[215..];
    let arms: Vec<_> = (0..10)
        .map(|i| [bases(i + 127, 130), repeat.to_vec(), bases(i + 821, 130)].concat())
        .collect();
    let build = |cross: usize, extra: usize, copies: usize, reverse: bool| {
        let mut builder = Builder::new(25);
        let mut load = |s: &[u8], count| {
            for i in 0..count {
                let read = &s[i % 2..s.len() - i % 2];
                if reverse {
                    add(&mut builder, 1, &[&rc(read)]);
                } else {
                    add(&mut builder, 1, &[read]);
                }
            }
        };
        for (i, seq) in arms.iter().enumerate() {
            load(seq, if i == 0 { copies } else { 6 });
        }
        // One candidate still has a unique forward vote, but it shares
        // its exit with a second entrance on the reverse traversal.
        load(&[&arms[1][..130], &arms[0][130..]].concat(), cross);
        load(&arms[0][..155], extra);
        builder
    };
    let truth = expected(&arms.iter().map(Vec::as_slice).collect::<Vec<_>>());
    let main = arms[0].clone().min(rc(&arms[0]));
    for reverse in [false, true] {
        let paired = |cross, extra, copies| {
            sequences(&assemble_with_pairs(build(cross, extra, copies, reverse), Some(150)).0)
        };
        assert_eq!(paired(0, 0, 6), truth);
        assert!(!paired(3, 0, 6).contains(&main));
        assert!(!paired(0, 26, 6).contains(&main));
        assert!(!paired(0, 0, 2).contains(&main));
    }
    let control = || build(0, 0, 6, false);
    let unchanged = sequences(&assemble(control()).0);
    assert!(!unchanged.contains(&main));
    let config = Config {
        organism: Organism::Prokaryote,
        ..test_config()
    };
    assert_eq!(
        sequences(&assemble_with_model(control(), Some(150), &config).0),
        unchanged
    );
    let library = long::LongReads {
        path: "unused".into(),
        platform: long::Platform::Auto,
        evidence: None,
        map_only: true,
        resolved: None,
        combined: None,
    };
    let settings = AssemblyOptions {
        long: Some(&library),
        ..AssemblyOptions::default()
    };
    assert_eq!(
        sequences(&assemble_with_settings(control(), Some(150), &test_config(), &settings).0),
        unchanged
    );
}

#[test]
fn terminal_depth_change_needs_weak_oriented_continuation() {
    // The last k-mer of this UTR is a selected syncmer.
    let body = [coding_sequence(3001, 720), bases(21, 240)].concat();
    let full = [body.clone(), bases(821, 320)].concat();
    let rare = [body.clone(), bases(822, 320)].concat();
    let build = |reverse: bool, pile: usize, paired: usize, inward: bool, fork: bool| {
        let mut b = Builder::new(25);
        let mut load = |seq: &[u8], copies| {
            for i in 0..copies {
                let read = &seq[i % 2..];
                if reverse {
                    add(&mut b, 1, &[&rc(read)]);
                } else {
                    add(&mut b, 1, &[read]);
                }
            }
        };
        load(&body[..810], pile);
        load(&full, 5);
        let merge = [bases(822, 150), full[body.len() - 25..].to_vec()].concat();
        load(if fork { &rare } else { &merge }, 2);
        // These fragments change the links without covering the fork.
        let left = &body[..100];
        let right = &full[1150..];
        if reverse {
            add(&mut b, paired, &[&rc(right), &rc(left)]);
        } else if inward {
            add(&mut b, paired, &[left, right]);
        } else {
            add(&mut b, paired, &[right, left]);
        }
        b
    };
    let spelled = |b| sequences(&assemble_with_pairs(b, Some(100)).0);
    let original = full.clone().min(rc(&full));
    let shorter = body.clone().min(rc(&body));
    for reverse in [false, true] {
        let stopped = spelled(build(reverse, 24, 0, true, false));
        assert!(
            stopped.contains(&shorter),
            "{:?}",
            stopped.iter().map(Vec::len).collect::<Vec<_>>()
        );
        assert!(!stopped.contains(&original));
        assert!(spelled(build(reverse, 0, 0, true, false)).contains(&original));
        assert!(spelled(build(reverse, 24, 16, true, false)).contains(&original));
    }
    assert_eq!(
        spelled(build(false, 24, 0, true, true)),
        expected(&[&full, &rare])
    );
    assert!(spelled(build(false, 24, 16, false, false)).contains(&shorter));
    let weak = || build(false, 24, 0, true, false);
    assert!(sequences(&assemble(weak()).0).contains(&original));
    let prok = Config {
        organism: Organism::Prokaryote,
        ..test_config()
    };
    let long = long::LongReads {
        path: "unused".into(),
        platform: long::Platform::Auto,
        evidence: None,
        map_only: true,
        resolved: None,
        combined: None,
    };
    let mixed = AssemblyOptions {
        long: Some(&long),
        ..AssemblyOptions::default()
    };
    let min = Config {
        min_len: body.len() + 1,
        ..test_config()
    };
    for assembly in [
        assemble_with_model(weak(), Some(100), &prok).0,
        assemble_with_model(weak(), Some(100), &min).0,
        assemble_with_settings(weak(), Some(100), &test_config(), &mixed).0,
    ] {
        assert!(sequences(&assembly).contains(&original));
    }
}

#[test]
fn a_depth_dip_alone_cannot_shorten_a_short_or_uncoded_walk() {
    for coding in [coding_sequence(3001, 300), bases(3001, 720)] {
        let body = [coding, bases(21, 240)].concat();
        let full = [body.clone(), bases(821, 320)].concat();
        let merge = [bases(822, 150), full[body.len() - 25..].to_vec()].concat();
        let mut builder = Builder::new(25);
        for i in 0..24 {
            add(&mut builder, 1, &[&body[i % 2..body.len() - 80]]);
        }
        for i in 0..5 {
            add(&mut builder, 1, &[&full[i % 2..]]);
        }
        add(&mut builder, 1, &[&merge]);
        add(&mut builder, 1, &[&merge[1..]]);
        let tx = assemble_with_pairs(builder, Some(100)).0;
        assert!(sequences(&tx).contains(&full.clone().min(rc(&full))));
    }
}
