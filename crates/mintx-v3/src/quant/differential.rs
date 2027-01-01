//! Compare complete ordered placements to exhaustive closed-syncmer scans.
//! Keep selection, scoring and deduplication independent of the fast path.
use super::*;
use mintx_kmer::reverse_complement_sequence as rc;
use std::collections::HashMap;

type Locus = (usize, bool, usize, usize, u32);

pub(super) fn paged<'a>(targets: &'a [Vec<u8>], dir: &Path) -> Result<Index<'a>> {
    if crate::memory::HAS_RSS {
        return Index::external(targets, "1B".parse().unwrap(), Some(dir));
    }
    // Without live RSS, force full-width sites with a target that is too
    // long for compact positions. It contributes no seeds or placements.
    let mut wide = targets.to_vec();
    wide.push(vec![b'N'; (1 << 16) + SEEDS.k]);
    let catalog = Index::external(&wide, MemoryLimit::default(), Some(dir))?.catalog;
    assert!(matches!(catalog, Catalog::Paged(_)));
    Ok(Index {
        targets,
        catalog,
        shared: None,
    })
}

fn loci(hits: &[Placement]) -> Vec<Locus> {
    hits.iter()
        .map(|p| (p.target, p.reverse, p.start, p.errors, p.penalty))
        .collect()
}

fn reference(
    targets: &[Vec<u8>],
    catalog: &HashMap<u64, Vec<Site>>,
    read: &[u8],
    qual: Option<&[u8]>,
) -> Vec<Locus> {
    let mid = read.len().saturating_sub(SEEDS.k).div_ceil(2);
    type Anchor<'a> = (usize, bool, &'a [Site]);
    let mut anchors: [Option<Anchor>; 4] = [None; 4];
    for_each_closed_syncmer(read, SEEDS, |seed, forward| {
        let Some(sites) = catalog.get(&(seed.key.bits() as u64)) else {
            return;
        };
        if sites.len() > MAX_OCCURRENCES {
            return;
        }
        let i =
            usize::from(seed.position >= mid) + 2 * usize::from(qual.is_some() && sites.len() > 1);
        if anchors[i].is_none_or(|(_, _, a)| sites.len() < a.len()) {
            anchors[i] = Some((seed.position, forward, sites));
        }
    });
    let reverse_read = rc(read);
    let mut hits = Vec::new();
    for (pos, forward, sites) in anchors.into_iter().flatten() {
        for site in sites {
            let reverse = forward != site.forward;
            let offset = if reverse {
                read.len() - SEEDS.k - pos
            } else {
                pos
            };
            let Some(start) = (site.position as usize).checked_sub(offset) else {
                continue;
            };
            let id = site.target as usize;
            let Some(window) = targets[id].get(start..start + read.len()) else {
                continue;
            };
            let oriented = if reverse {
                reverse_read.as_slice()
            } else {
                read
            };
            let errors = window
                .iter()
                .zip(oriented)
                .filter(|&(&base, &call)| base != call || call == b'N')
                .count();
            if errors <= read.len() / 20 {
                let penalty = qual
                    .filter(|_| errors != 0)
                    .map_or(0, |q| quality::penalty(window, read, q, reverse));
                hits.push((id, reverse, start, errors, penalty));
            }
        }
    }
    hits.sort_unstable();
    hits.dedup();
    hits
}

#[test]
fn placement_matches_exhaustive_anchor_selection_and_scoring() -> Result<()> {
    let mut rng = Random(171);
    let template: Vec<_> = (0..640).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
    let mut variant = template.clone();
    for base in variant.iter_mut().step_by(53) {
        *base = b'N';
    }
    let targets = [
        template.clone(),
        rc(&variant),
        [&template[50..184], &template[50..184]].concat(),
        template[220..400].to_vec(),
        vec![b'A'; SEEDS.k + MAX_OCCURRENCES],
    ];
    let mut catalog = HashMap::<_, Vec<Site>>::new();
    for (id, seq) in targets.iter().enumerate() {
        for_each_closed_syncmer(seq, SEEDS, |seed, forward| {
            catalog
                .entry(seed.key.bits() as u64)
                .or_default()
                .push(Site {
                    target: id as u32,
                    position: seed.position as u32,
                    forward,
                });
        });
    }
    let index = Index::new(&targets, MemoryLimit::default(), None)?;
    let ordinary = Index::build(&targets, MemoryLimit::default(), None, 1, false)?;
    assert!(index.shared.is_some() && ordinary.shared.is_none());
    let dir = tempfile::tempdir()?;
    let disk = paged(&targets, dir.path())?;
    let compact = Index::external(&targets, MemoryLimit::default(), Some(dir.path()))?;
    let catalogs = [
        ("memory", &index),
        ("no block index", &ordinary),
        ("disk", &disk),
        ("compact", &compact),
    ];
    let mut hits = Vec::new();
    for len in [
        0, 24, 25, 26, 39, 40, 63, 64, 65, 98, 99, 100, 101, 127, 150, 251, 479,
    ] {
        for trial in 0..48 {
            let start = rng.below((template.len() - len + 1) as u64) as usize;
            let mut read = template[start..start + len].to_vec();
            if trial & 1 != 0 {
                read = rc(&read);
            }
            if len != 0 {
                for _ in 0..trial % 7 {
                    read[rng.below(len as u64) as usize] = b"ACGTNURa"[rng.below(8) as usize];
                }
            }
            let qual: Vec<_> = (0..len).map(|_| 33 + rng.below(70) as u8).collect();
            for q in [None, Some(qual.as_slice())] {
                let expected = reference(&targets, &catalog, &read, q);
                for (name, catalog) in catalogs {
                    catalog.place(&read, q, &mut hits);
                    assert_eq!(
                        loci(&hits),
                        expected,
                        "{name}, len={len}, trial={trial}, quality={}",
                        q.is_some()
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn exact_suffix_checks_the_last_seed_start_and_repeat_cutoff() -> Result<()> {
    let mut rng = Random(719);
    let mut read: Vec<_> = (0..300).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
    let mut seeds = Vec::new();
    for_each_closed_syncmer(&read, SEEDS, |seed, f| {
        seeds.push((seed.position, seed.key.bits() as u64, f));
    });
    let (first, key, forward) = seeds[0];
    let last = seeds.last().unwrap().0;
    assert!(last > first + 128);
    read.truncate(last + SEEDS.k);
    let mut mismatch = read.clone();
    mismatch[last] = b'N';
    let mut longer = read.clone();
    longer.extend([b'A'; 128]);
    for reverse in [false, true] {
        // Only the final seed is shared, at the inner edge of a 64-base block.
        let padding = if reverse { 63 } else { (64 - last % 64) % 64 };
        let seq = if reverse { rc(&read) } else { read.clone() };
        let mut targets = vec![[vec![b'N'; padding], seq].concat()];
        for copies in [1, 2, 3, 4, MAX_OCCURRENCES, MAX_OCCURRENCES + 1] {
            targets.resize(copies, read[last..].to_vec());
            let index = Index::new(&targets, MemoryLimit::default(), None)?;
            let sites = index.bucket_sites(key).unwrap();
            let exact = |calls| index.unique_suffix(calls, first, forward, &sites);
            assert_eq!(exact(&read), copies == 1 || copies > MAX_OCCURRENCES);
            assert!(!exact(&mismatch));
            assert!(!exact(&longer));
        }
    }
    Ok(())
}

#[test]
fn shared_extension_includes_the_last_base_of_a_crossing_seed() -> Result<()> {
    let mut rng = Random(719);
    let mut read: Vec<_> = (0..300).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
    let mut seeds = Vec::new();
    for_each_closed_syncmer(&read, SEEDS, |seed, f| {
        seeds.push((seed.position, seed.key.bits() as u64, f));
    });
    let (first, key, forward) = seeds[0];
    // Put two overlapping seeds on opposite sides of the midpoint.
    // Only the last seed on the left sees the differing call in that half.
    let last = seeds
        .windows(2)
        .find(|w| w[0].0 > first + SEEDS.k && w[1].0 < w[0].0 + SEEDS.k)
        .unwrap()[0]
        .0;
    read.truncate(2 * (last + 1) + SEEDS.k);
    let end = last + SEEDS.k;
    let mut variant = read.clone();
    variant[end - 1] = b'N';
    for other in [variant.clone(), rc(&variant)] {
        let targets = [read.clone(), other];
        let index = Index::new(&targets, MemoryLimit::default(), None)?;
        let sites = index.bucket_sites(key).unwrap();
        assert_eq!(sites.len(), 2);
        let start = first + SEEDS.k;
        assert!(index.shared_extension(&read[start..end - 1], forward, sites.iter()));
        assert!(!index.shared_extension(&read[start..end], forward, sites.iter()));

        // Both halves have a singleton. Only quality-aware placement
        // also retains the earlier shared alternative.
        let mut hits = Vec::new();
        index.place(&read, None, &mut hits);
        assert_eq!(loci(&hits), [(0, false, 0, 0, 0)]);
        index.place(&read, Some(&vec![b'I'; read.len()]), &mut hits);
        assert_eq!(hits.len(), 2);
        assert_eq!(hits[1].target, 1);
    }
    Ok(())
}

#[test]
fn block_scores_match_every_target_and_call_byte_in_both_orientations() {
    // Include a scalar tail, lowercase, U and every ambiguous byte.
    for base in 0..=u8::MAX {
        for call in 0..=u8::MAX {
            let same_strand = usize::from(base != call || call == b'N');
            let c = complement_base(call);
            let opposite = usize::from(base != c || c == b'N');
            assert_eq!(
                mismatches(&[base; 17], &[call; 17], false),
                17 * same_strand
            );
            assert_eq!(mismatches(&[base; 17], &[call; 17], true), 17 * opposite);
        }
    }

    let mut rng = Random(9);
    for n in 0..=257 {
        let mut sequence = || {
            (0..n)
                .map(|_| b"ACGTNUacgtur"[rng.below(12) as usize])
                .collect::<Vec<_>>()
        };
        let (seq, read) = (sequence(), sequence());
        for reverse in [false, true] {
            let oriented = if reverse { rc(&read) } else { read.clone() };
            let errors = seq
                .iter()
                .zip(oriented)
                .filter(|&(&a, b)| a != b || b == b'N')
                .count();
            assert_eq!(
                mismatches(&seq, &read, reverse),
                errors,
                "length {n}, reverse {reverse}"
            );
        }
    }
}

#[test]
fn shared_alternatives_survive_exact_hits_at_different_offsets() -> Result<()> {
    let read = b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGTCGGTAGTTGAGCACTATCGTCAGTTAGTCACTGACCTAGGTCGGTTTT";
    let q = [b'!'; 99];
    let read = &read[..q.len()];
    for start in [0, 1, 31, 32, 63, 64] {
        for last in [36, 48] {
            let mut variant = read.to_vec();
            variant[23] = b'N';
            variant[last] = b'N';
            let targets = [[vec![b'N'; start], read.to_vec()].concat(), rc(&variant)];
            let index = Index::new(&targets, MemoryLimit::default(), None)?;
            let mut hits = Vec::new();
            for qual in [None, Some(q.as_slice())] {
                index.place(read, qual, &mut hits);
                let mut expected = vec![(0, false, start, 0, 0)];
                // With a change at 48, a unique anchor at 37 outranks
                // the shared one unless quality evidence is being kept.
                if last == 36 || qual.is_some() {
                    expected.push((1, true, 0, 2, 0));
                }
                assert_eq!(loci(&hits), expected);
            }
        }
    }
    Ok(())
}

#[test]
fn full_keys_counts_and_coordinates_survive_bucket_growth() {
    let mut bucket = Bucket::default();
    let key = |i: u64| i << 38;
    // The first few keys collide in a small table. Grow repeatedly after
    // converting one singleton to a repeat and another to an ignored key.
    let site = |i: u32| Site {
        target: u32::MAX - i,
        position: u32::MAX - 2 * i,
        forward: !i.is_multiple_of(2),
    };
    for n in 0..=MAX_OCCURRENCES {
        bucket.add(key(0), site(n as u32));
        if n < MAX_OCCURRENCES {
            bucket.add(key(1), site(n as u32));
        }
    }
    for i in 2..4096 {
        bucket.add(key(i), site(i as u32));
    }
    // Losing the ignored key on resize would let this copy revive it.
    bucket.add(key(0), site(4096));
    assert!(bucket.get(0).is_none());
    assert!(bucket.get(key(1) | 256).is_none());
    for i in 1..4096 {
        let sites = bucket.get(key(i)).unwrap();
        assert_eq!(sites.len(), if i == 1 { MAX_OCCURRENCES } else { 1 });
        assert_eq!(sites.iter().count(), sites.len());
        for (j, s) in sites.iter().enumerate() {
            let expected = site(if i == 1 { j as u32 } else { i as u32 });
            assert_eq!(
                (s.target, s.position, s.forward),
                (expected.target, expected.position, expected.forward)
            );
        }
    }
    bucket.add(key(1), site(MAX_OCCURRENCES as u32));
    assert!(bucket.get(key(1)).is_none());
}

#[test]
fn full_width_fallback_keeps_a_seed_beyond_the_compact_position_range() -> Result<()> {
    let read = b"GACTCCGTGATTTGCACGCTACAGGGCTAGTACAACTGACGCATGTCCAGTCGGTAGTTGAGCACTATCGAGGTAGTC";
    let offset = 1 << 16;
    let mut target = vec![b'N'; offset];
    target.extend_from_slice(read);
    let targets = [target];
    let index = Index::external(&targets, MemoryLimit::default(), None)?;
    assert!(matches!(index.catalog, Catalog::Paged(_)));
    for (seq, reverse) in [(read.to_vec(), false), (rc(read), true)] {
        let mut hits = Vec::new();
        index.place(&seq, None, &mut hits);
        assert_eq!(loci(&hits), [(0, reverse, offset, 0, 0)]);
    }
    Ok(())
}

#[test]
fn tied_endpoints_and_duplicate_windows_obey_the_same_disk_cutoff() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let q = [b'I'; 25];
    // Every overlapping 25-mer is selected, even with equal interior and
    // endpoint scores. Repeats can all occur within one transcript.
    for n in [2, MAX_OCCURRENCES, MAX_OCCURRENCES + 1] {
        let targets = [vec![b'A'; SEEDS.k + n - 1]];
        let ram = Index::new(&targets, MemoryLimit::default(), None)?;
        let disk = paged(&targets, dir.path())?;
        let compact = Index::external(&targets, MemoryLimit::default(), Some(dir.path()))?;
        for (letter, reverse) in [(b'A', false), (b'T', true)] {
            for qual in [None, Some(q.as_slice())] {
                let read = [letter; SEEDS.k];
                for index in [&ram, &disk, &compact] {
                    let mut hits = Vec::new();
                    index.place(&read, qual, &mut hits);
                    assert_eq!(hits.len(), if n > MAX_OCCURRENCES { 0 } else { n });
                    for (position, hit) in hits.iter().enumerate() {
                        assert_eq!(
                            (hit.target, hit.reverse, hit.start, hit.errors, hit.penalty),
                            (0, reverse, position, 0, 0)
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn deferred_order_matches_full_keys_at_all_bit_boundaries() {
    let limit = 1 << Evidence::TARGET_BITS;
    let mut rows = Vec::new();
    for target in [0, 1, 65535, (limit - 1) as u32] {
        for span in [0, 1, 255, 256, MAX_INSERT as u16] {
            for delta in [0, 1, quality::MAX_DELTA as u8] {
                for context in [[0, 0, 0], [0, 0, 255], [0, 63, 100], [63, 0, 0], [255; 3]] {
                    let site = Evidence {
                        target,
                        span,
                        delta,
                        context: bias::Context(context),
                    };
                    assert!(Evidence::unpack(site.pack()) == site);
                    rows.push(vec![site]);
                    rows.push(vec![site, site]);
                    rows.push(vec![site, Evidence::default()]);
                }
            }
        }
    }

    let mut rng = Random(7339);
    for i in (1..rows.len()).rev() {
        rows.swap(i, rng.below(i as u64 + 1) as usize);
    }

    for n in [limit, limit + 1] {
        let mut reference = BTreeMap::new();
        let mut stored = BTreeMap::new();
        for row in &rows {
            let key = EvidenceList::new(n, row.iter().copied());
            assert_eq!(matches!(key, EvidenceList::Packed(_)), n == limit);
            assert_eq!(key.len(), row.len());
            *reference.entry(row).or_insert(0) += 1;
            *stored.entry(key).or_insert(0) += 1;
        }
        assert_eq!(reference.len(), stored.len());
        for ((expected, a), (actual, b)) in reference.into_iter().zip(stored) {
            assert!(actual.iter().eq(expected.iter().copied()));
            assert_eq!(a, b);
        }
    }
    let last = Evidence {
        target: u32::MAX,
        ..Evidence::default()
    };
    let full = EvidenceList::new(usize::MAX, std::iter::once(last));
    assert!(full.iter().eq([last]));
}
