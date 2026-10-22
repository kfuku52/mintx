fn mate_maps_near_terminal(
    mate: &[u8],
    transcript: &[u8],
    side: EndSide,
    k: usize,
    max_fragment_bases: usize,
    min_matches: usize,
) -> bool {
    if mate.len() < k || transcript.len() < k {
        return false;
    }
    let window_count = mate.len() - k + 1;
    let samples = window_count.min(8);
    let mut offsets = (0..samples)
        .map(|index| {
            if samples == 1 {
                0
            } else {
                index * (window_count - 1) / (samples - 1)
            }
        })
        .collect::<Vec<_>>();
    offsets.dedup();
    // Only k-mer starts in the allowed terminal interval can supply a mate hit.
    let terminal = match side {
        EndSide::Prefix => &transcript[..transcript.len().min(max_fragment_bases.saturating_add(k))],
        EndSide::Suffix => &transcript[transcript.len().saturating_sub(k).saturating_sub(max_fragment_bases)..],
    };
    let mut matched = 0_usize;
    for offset in offsets {
        let marker = &mate[offset..offset + k];
        let near_terminal = terminal.windows(k).any(|window| window == marker);
        if near_terminal {
            matched += 1;
            if matched >= min_matches {
                return true;
            }
        }
    }
    false
}
