fn fit_abundances(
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
                .filter(|&index| contains_path(&transcripts[index].path, &class.path))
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

