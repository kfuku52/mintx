//! Each decisive edge specifies the relative orientation of two binary
//! observations. A connected run therefore has exactly two candidate paths.
use super::evidence::{Policy, Site, MAX_SPAN};
use mintx_kmer::decode_base;

#[derive(Default)]
pub(super) struct Stats {
    pub eligible: usize,
    pub links: usize,
    pub contradicted: usize,
    pub repaired: usize,
}

#[derive(Default)]
pub(super) struct Proposal {
    pub edits: Vec<(usize, u8)>,
    pub repaired: usize,
}

pub(super) fn propose(sites: &[Site], policy: Policy, stats: &mut Stats) -> Proposal {
    stats.eligible += sites.iter().filter(|s| s.eligible(policy)).count();
    let mut proposal = Proposal::default();
    let mut begin = 0;
    let mut path = Vec::new();
    while begin < sites.len() {
        path.clear();
        path.push(false);
        let mut switches = 0;
        let mut decisive = false;
        let mut end = begin + 1;
        while end < sites.len() && sites[end - 1].eligible(policy) && sites[end].eligible(policy) {
            let Some((crossed, strong)) = sites[end - 1].link(policy) else {
                break;
            };
            path.push(path.last().unwrap() ^ crossed);
            switches += usize::from(crossed);
            stats.links += 1;
            decisive |= crossed && strong;
            end += 1;
        }
        if switches > 0 {
            stats.contradicted += switches;
            if decisive && choose(sites, begin, &mut path, policy) {
                proposal.repaired += path.windows(2).filter(|p| p[0] != p[1]).count();
                for (site, &flip) in sites[begin..end].iter().zip(&path) {
                    if flip {
                        proposal
                            .edits
                            .push((site.pos, decode_base(site.alternate.unwrap())));
                    }
                }
            }
        }
        begin = end;
    }
    proposal
}

fn invert(path: &mut [bool]) {
    for x in path {
        *x = !*x;
    }
}

// Recurrent third combinations suggest a shared locus even if the SNP
// at this junction stays fixed. Freeze both incident blocks. A singleton
// still vetoes a directly conflicting edit in link() or valid().
fn mixed(sites: &[Site], start: usize, end: usize) -> bool {
    for (i, site) in sites[..end]
        .iter()
        .enumerate()
        .skip(start.saturating_sub(MAX_SPAN))
    {
        let [a, b, c, d] = site.recurrent;
        // At least three of the four bits at the same marker distance.
        let mut conflicts = (a & b & (c | d)) | (c & d & (a | b));
        while conflicts != 0 {
            let j = i + 1 + conflicts.trailing_zeros() as usize;
            if i >= start || (start..end).contains(&j) {
                return true;
            }
            conflicts &= conflicts - 1;
        }
    }
    false
}

fn choose(sites: &[Site], start: usize, path: &mut [bool], policy: Policy) -> bool {
    if mixed(sites, start, start + path.len()) {
        return false;
    }
    let changes = path.iter().filter(|&&x| x).count();
    let tie = changes * 2 == path.len();
    // A tie between two observed paths is distinct from uncertainty about
    // linkage. Preserve the same anchor on both strands and in reciprocal
    // records. Do not break ties by abundance or transcript/read order.
    let anchor = (0..path.len())
        .min_by_key(|&i| sites[start + i].key)
        .unwrap();
    let mut unique = [0; 2];
    for (s, &change) in sites[start..].iter().zip(path.iter()) {
        unique[usize::from(change)] += usize::from(s.unique_allele);
    }
    let prefer_inverse = unique[1] > unique[0] || unique[1] == unique[0] && path[anchor];
    if changes * 2 > path.len() || tie && prefer_inverse {
        invert(path);
    }
    if valid(sites, start, path, policy) {
        return true;
    }
    if tie {
        invert(path);
        if valid(sites, start, path, policy) {
            return true;
        }
        invert(path);
    }
    interior(sites, start, path, policy)
}

// A weak boundary can freeze one end of a run with several switches.
// Consider the interior only when it rejoins the original path at BOTH
// sides. Never introduce a switch at a cut or split a conflicting block.
fn interior(sites: &[Site], start: usize, path: &mut [bool], policy: Policy) -> bool {
    let end = start + path.len();
    if !(start > 0 && path[0] || end < sites.len() && path[path.len() - 1]) {
        return false;
    }
    let first = path.iter().take_while(|&&flip| flip).count();
    let last = path.len() - path.iter().rev().take_while(|&&flip| flip).count();
    let core = &path[first..last];
    if !core.contains(&true) {
        return false;
    }
    for (i, site) in sites[start..end].iter().enumerate() {
        for (bit, &other) in path[i + 1..].iter().take(MAX_SPAN).enumerate() {
            let forbidden = usize::from(path[i] == other);
            if (site.seen[forbidden] | site.seen[forbidden ^ 3]) & (1 << bit) != 0 {
                return false;
            }
        }
    }
    if core.windows(2).enumerate().any(|(i, pair)| {
        pair[0] != pair[1] && sites[start + first + i].link(policy) != Some((true, true))
    }) || !valid(sites, start + first, core, policy)
    {
        return false;
    }
    path[..first].fill(false);
    path[last..].fill(false);
    true
}

fn valid(sites: &[Site], start: usize, path: &[bool], policy: Policy) -> bool {
    let end = start + path.len();
    // Never replace an endpoint shared with a weak or missing adjacency.
    if (start > 0 && path[0]) || (end < sites.len() && path[path.len() - 1]) {
        return false;
    }
    let changed = |i: usize| (start..end).contains(&i) && path[i - start];
    for (i, s) in sites
        .iter()
        .enumerate()
        .take(end)
        .skip(start.saturating_sub(MAX_SPAN))
    {
        let a = usize::from(changed(i));
        if a == 1 && !s.witnessed() {
            return false;
        }
        let span = s.run[0].max(s.run[1]);
        if i >= start {
            // Pairwise agreement alone cannot certify an observed triple.
            // Require a witness for every changed consecutive projection.
            let covered = span.min(end - i);
            if s.run[a] < covered && path[i - start..i - start + covered].iter().any(|&v| v) {
                return false;
            }
        }
        let mut later = s.seen.iter().fold(0, |mask, &bits| mask | bits);
        while later != 0 {
            let bit = later.trailing_zeros();
            later &= later - 1;
            let j = i + 1 + bit as usize;
            let b = usize::from(changed(j));
            let present = 1 << bit;
            if a == 0 && b == 0 {
                // A masked middle or insert gap can expose a third path
                // even when *neither* of these two bases would change.
                if i >= start && j < end && (s.seen[1] | s.seen[2]) & present != 0 {
                    return false;
                }
                continue;
            }
            // Endpoints on both sides of a boundary cannot be edited.
            // Check observed connections to them too. Reject couplings
            // to independent choices further outside this block.
            if i + 1 < start || j > end {
                return false;
            }
            let new = 2 * a + b;
            if bit == 0 && !s.supports(new, policy) {
                return false;
            }
            if s.seen[new] & present == 0 || (s.seen[new ^ 1] | s.seen[new ^ 2]) & present != 0 {
                return false;
            }
        }
    }
    true
}
