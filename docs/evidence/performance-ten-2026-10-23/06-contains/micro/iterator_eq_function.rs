fn contains_path(container: &[OrientedUnitig], needle: &[OrientedUnitig]) -> bool {
    if needle.is_empty() || needle.len() > container.len() {
        return false;
    }
    if container
        .windows(needle.len())
        .any(|window| window == needle)
    {
        return true;
    }
    if needle.len() == 1 {
        return container.contains(&needle[0].reverse());
    }
    let last = needle.len() - 1;
    let reverse_first = needle[last].reverse();
    let reverse_last = needle[0].reverse();
    container.windows(needle.len()).any(|window| {
        window[0] == reverse_first
            && window[last] == reverse_last
            && window[1..last]
                .iter()
                .copied()
                .eq(needle[1..last].iter().rev().map(|u| u.reverse()))
    })
}
