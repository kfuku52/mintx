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
    let mut matched = 0_usize;
    for offset in offsets {
        let marker = &mate[offset..offset + k];
        let near_terminal = transcript.windows(k).enumerate().any(|(position, window)| {
            if window != marker {
                return false;
            }
            match side {
                EndSide::Prefix => position <= max_fragment_bases,
                EndSide::Suffix => {
                    position
                        .saturating_add(k)
                        .saturating_add(max_fragment_bases)
                        >= transcript.len()
                }
            }
        });
        if near_terminal {
            matched += 1;
            if matched >= min_matches {
                return true;
            }
        }
    }
    false
}
