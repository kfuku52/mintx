use super::*;

// Frozen beee8d9 oracles keep comparisons independent from optimized code.
pub(super) fn frozen_contains_path(
    container: &[OrientedUnitig],
    needle: &[OrientedUnitig],
) -> bool {
    if needle.is_empty() || needle.len() > container.len() {
        return false;
    }
    if container
        .windows(needle.len())
        .any(|window| window == needle)
    {
        return true;
    }
    let reverse = needle
        .iter()
        .rev()
        .map(|unitig| unitig.reverse())
        .collect::<Vec<_>>();
    container
        .windows(reverse.len())
        .any(|window| window == reverse)
}

fn frozen_fit_abundances(
    transcripts: &mut [Transcript],
    evidence: &EvidenceHypergraph,
    iterations: usize,
) -> usize {
    if transcripts.is_empty() {
        return 0;
    }
    let max_unitig = transcripts
        .iter()
        .flat_map(|transcript| transcript.path.iter().map(|unitig| unitig.id))
        .max()
        .unwrap_or(0);
    let mut by_unitig = vec![Vec::<usize>::new(); max_unitig + 1];
    for (transcript_index, transcript) in transcripts.iter().enumerate() {
        let mut ids = transcript
            .path
            .iter()
            .map(|unitig| unitig.id)
            .collect::<Vec<_>>();
        ids.sort_unstable();
        ids.dedup();
        for id in ids {
            by_unitig[id].push(transcript_index);
        }
    }
    let classes = evidence
        .classes
        .iter()
        .filter_map(|class| {
            // Containment requires every evidence unitig to occur in the
            // transcript. Start from the rarest unitig's posting list rather
            // than scanning every transcript for every evidence class.
            let candidates = class
                .path
                .iter()
                .filter_map(|unitig| by_unitig.get(unitig.id))
                .min_by_key(|indices| indices.len())?;
            let compatible = candidates
                .iter()
                .copied()
                .filter(|&index| frozen_contains_path(&transcripts[index].path, &class.path))
                .collect::<Vec<_>>();
            (!compatible.is_empty()).then(|| (compatible, class.total_support() as f64))
        })
        .collect::<Vec<_>>();
    let mut abundance = vec![1.0 / transcripts.len() as f64; transcripts.len()];
    for _ in 0..iterations {
        let mut next = vec![0.0; transcripts.len()];
        for (compatible, count) in &classes {
            let denominator = compatible
                .iter()
                .map(|&index| abundance[index])
                .sum::<f64>();
            if denominator <= f64::EPSILON {
                continue;
            }
            for &index in compatible {
                next[index] += count * abundance[index] / denominator;
            }
        }
        let total = next.iter().sum::<f64>();
        if total <= f64::EPSILON {
            break;
        }
        for value in &mut next {
            *value /= total;
        }
        abundance = next;
    }
    for (transcript, abundance) in transcripts.iter_mut().zip(abundance) {
        transcript.abundance = abundance;
    }
    classes.len()
}

fn node(id: usize, forward: bool) -> OrientedUnitig {
    OrientedUnitig { id, forward }
}

fn reverse(path: &[OrientedUnitig]) -> Vec<OrientedUnitig> {
    path.iter().rev().map(|u| u.reverse()).collect()
}

fn random(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

fn random_path(state: &mut u64, length: usize) -> Vec<OrientedUnitig> {
    (0..length)
        .map(|_| {
            let value = random(state);
            node((value % 9) as usize, value & 16 != 0)
        })
        .collect()
}

#[test]
fn repeated_matches_reuse_the_same_class_across_both_orientations() {
    let unitig = |id| OrientedUnitig { id, forward: true };
    let needle = [unitig(1), unitig(2), unitig(1)];
    let backwards = reverse(&needle);
    let mut matches = path_matcher(&needle);
    for container in [
        &needle[..],
        &[unitig(1), unitig(2), unitig(3)],
        &backwards,
        &needle[..1],
        &needle,
        &backwards,
    ] {
        assert_eq!(matches(container), frozen_contains_path(container, &needle));
    }
}

fn check(container: &[OrientedUnitig], needle: &[OrientedUnitig]) {
    let expected = frozen_contains_path(container, needle);
    assert_eq!(
        path_matcher(needle)(container),
        expected,
        "container {container:?}, needle {needle:?}"
    );
    for path in [
        CandidatePath::from(container.to_vec()),
        CandidatePath::Wide(container.to_vec()),
    ] {
        assert_eq!(
            path.contains_path(needle),
            expected,
            "candidate container {container:?}, needle {needle:?}"
        );
    }
}

#[test]
fn containment_boundaries_orientations_repeats_and_partial_matches() {
    let a = node(0, true);
    let b = node(1, false);
    let c = node(usize::MAX, true);
    let d = node(usize::MAX / 2, false);
    let paths = vec![
        vec![],
        vec![a],
        vec![a.reverse()],
        vec![a, b, c],
        vec![a, b, b.reverse(), a.reverse()], // reverse palindrome
        vec![a; 200],
        vec![a, b, a, b, a, b],
        vec![d, c, b, a],
    ];
    for container in &paths {
        for needle in &paths {
            check(container, needle);
            check(container, &reverse(needle));
        }
        for start in 0..container.len() {
            for end in start + 1..=container.len() {
                check(container, &container[start..end]);
                check(container, &reverse(&container[start..end]));
            }
        }
    }
    let mut partial = vec![a.reverse(); 127];
    partial[0] = b;
    check(&vec![a; 256], &partial);
    partial[126] = d;
    check(&vec![a; 256], &partial);
    for position in [0, 63, 126] {
        let mut partial = vec![a.reverse(); 127];
        partial[position] = b;
        check(&vec![a; 256], &partial);
    }
}

#[test]
fn containment_generated_cases_match_frozen_vector_oracle() {
    let mut state = 0xc0ffee1234567;
    for case in 0..12_000 {
        let length = (random(&mut state) % 97) as usize;
        let container = random_path(&mut state, length);
        let needle_length = (random(&mut state) % 109) as usize;
        let needle = random_path(&mut state, needle_length);
        check(&container, &needle);
        if !container.is_empty() {
            let start = random(&mut state) as usize % container.len();
            let end = start + 1 + random(&mut state) as usize % (container.len() - start);
            let needle = &container[start..end];
            check(&container, needle);
            check(&container, &reverse(needle));
            if case % 3 == 0 {
                let mut partial = reverse(needle);
                partial[0].id = usize::MAX;
                check(&container, &partial);
            }
        }
    }
}

fn transcript(path: Vec<OrientedUnitig>) -> Transcript {
    Transcript {
        path,
        sequence: Vec::new(),
        tier: ConfidenceTier::Discovery,
        confidence: 0.5,
        read_support: 0,
        pair_support: 0,
        long_support: 0,
        ambiguous_transitions: 0,
        min_ambiguous_transition_support: 0,
        non_dominant_transitions: 0,
        unsupported_ambiguous_transitions: 0,
        abundance: 0.0,
    }
}

#[test]
fn abundance_class_counts_and_f64_bits_match_frozen_algorithm() {
    let mut state = 0xabcdef012345;
    for case in 0..160 {
        let mut originals = Vec::new();
        let mut evidence = EvidenceHypergraph::default();
        for index in 0..24 {
            let length = (random(&mut state) % 33) as usize;
            let path = random_path(&mut state, length);
            if !path.is_empty() {
                let start = random(&mut state) as usize % path.len();
                let end = start + 1 + random(&mut state) as usize % (path.len() - start);
                let needle = if index % 2 == 0 {
                    reverse(&path[start..end])
                } else {
                    path[start..end].to_vec()
                };
                for _ in 0..=index % 4 {
                    evidence.add_read(needle.clone());
                }
            }
            originals.push(transcript(path));
        }
        for _ in 0..48 {
            let length = (random(&mut state) % 40) as usize;
            evidence.add_read(random_path(&mut state, length));
        }
        if case % 5 == 0 {
            originals.truncate(0);
        }
        if case % 7 == 0 {
            evidence = EvidenceHypergraph::default();
        }
        for iterations in [0, 1, 2, 10, 100] {
            let mut expected = originals.clone();
            let mut actual = originals.clone();
            assert_eq!(
                fit_abundances(&mut actual, &evidence, iterations),
                frozen_fit_abundances(&mut expected, &evidence, iterations)
            );
            let actual = actual
                .iter()
                .map(|x| x.abundance.to_bits())
                .collect::<Vec<_>>();
            let expected = expected
                .iter()
                .map(|x| x.abundance.to_bits())
                .collect::<Vec<_>>();
            assert_eq!(actual, expected, "case {case}, iterations {iterations}");
        }
    }
}
