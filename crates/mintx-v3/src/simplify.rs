//! Remove local alternatives, not all low-count edges. An isolated chain of
//! singleton observations may be the only evidence for a weakly expressed exon.
use crate::graph::{Graph, Handle, STEP};

const PARALLEL_FORKS: usize = 16_384;
const FORKS_PER_WORKER: usize = 2048;

#[derive(Debug, Default, Eq, PartialEq)]
pub(crate) struct Pruned {
    pub low_fraction: usize,
    pub tips: usize,
    pub bubbles: usize,
    pub crossovers: usize,
}

#[derive(Clone, Copy)]
struct Arm {
    first: Handle,
    end: Handle,
    span: usize,
    mass: u64,
    peak: u32,
    count: u32,
}

#[derive(Clone, Copy)]
enum Reason {
    Tip,
    Bubble,
    Crossover,
}

#[derive(Clone, Copy)]
struct Removal {
    first: Handle,
    span: usize,
    reason: Reason,
}

impl Removal {
    fn count(self, stats: &mut Pruned) {
        match self.reason {
            Reason::Tip => stats.tips += 1,
            Reason::Bubble => stats.bubbles += 1,
            Reason::Crossover => stats.crossovers += 1,
        }
    }
}

impl Arm {
    fn rank(&self) -> (u32, u64, usize) {
        (self.count, self.mass, self.span)
    }

    fn short_tip(self, k: usize) -> bool {
        self.span <= k + STEP && self.count <= 2
    }

    fn shallow_tip(self, k: usize, other: u32) -> bool {
        self.span <= 2 * (k + STEP) && other >= 4 && self.coverage() <= 1.5
    }

    fn coverage(&self) -> f64 {
        self.mass as f64 / self.span as f64
    }
}

impl Graph {
    /// In very abundant transcripts even an error can be observed repeatedly.
    /// Compare a branch only to a competing extension at the same position.
    /// Preserve well-supported alternatives regardless of the depth ratio.
    fn nominate(&self, [first, second, third]: [Handle; 3], weak: &mut Vec<Handle>) {
        const RATIO: u32 = 20;
        const MAX_MINOR: u32 = 15;
        // Every fork has at least two live edges. Keep their counts and
        // revisit only the remaining edges once the threshold is known.
        let edges = self.siblings_from(third);
        let a = self.count(first);
        let b = self.count(second);
        let highest = edges
            .clone()
            .map(|e| self.count(e))
            .fold(a.max(b), u32::max);
        let limit = MAX_MINOR.min(highest / RATIO);
        if limit != 0 {
            if a <= limit {
                weak.push(first);
            }
            if b <= limit {
                weak.push(second);
            }
            weak.extend(edges.filter(|&e| self.count(e) <= limit));
        }
    }

    fn nominate_forks(&self, forks: &[Handle], weak: &mut Vec<Handle>) {
        // Link lookups are dependent within an incidence list. Fetch one
        // level across several independent forks before following the next.
        // Emit nominations in the original vertex and adjacency order.
        const WIDTH: usize = 32;
        let mut heads = [[Handle::NONE; 3]; WIDTH];
        for chunk in forks.chunks(WIDTH) {
            let group = &mut heads[..chunk.len()];
            for ([first, _, _], &v) in group.iter_mut().zip(chunk) {
                *first = self.first(v);
            }
            for [first, second, _] in group.iter_mut() {
                *second = self.next(*first);
            }
            for [_, second, third] in group.iter_mut() {
                *third = self.next(*second);
            }
            for &edges in group.iter() {
                self.nominate(edges, weak);
            }
        }
    }

    fn prune_low_fraction(&mut self, forks: &[Handle], threads: usize) -> anyhow::Result<usize> {
        let parts = if threads > 1 && self.budget_bytes().is_none() && forks.len() >= PARALLEL_FORKS
        {
            let workers = threads.min(forks.len().div_ceil(8192));
            let width = forks.len().div_ceil(workers);
            crate::parallel::ordered(workers, |i| {
                let mut weak = Vec::new();
                let chunk = &forks[i * width..((i + 1) * width).min(forks.len())];
                self.nominate_forks(chunk, &mut weak);
                weak
            })?
        } else {
            let mut weak = Vec::new();
            for chunk in forks.chunks(1024) {
                self.checkpoint()?;
                self.nominate_forks(chunk, &mut weak);
            }
            vec![weak]
        };
        // Decide from the original counts on both strands, then unlink each
        // transition once even if both endpoints nominated it.
        let mut removed = 0;
        for (i, edge) in parts.into_iter().flatten().enumerate() {
            if i % 1024 == 0 {
                self.checkpoint()?;
            }
            if self.count(edge) != 0 {
                self.remove(edge);
                removed += 1;
            }
        }
        Ok(removed)
    }

    fn arm(&self, first: Handle, limit: usize) -> Arm {
        let mut edge = first;
        let initial = self.count(first);
        let mut span = 0;
        let mut mass = 0;
        let mut peak = 0;
        loop {
            let count = self.count(edge);
            let gap = self.gap(edge);
            span += gap;
            mass += gap as u64 * u64::from(count);
            peak = peak.max(count);
            let end = self.end(edge);
            // We arrived on a live edge, so the reverse list is nonempty.
            // A single continuation requires one exit and no fork on either side.
            let next = self.first(end);
            if span >= limit || next == Handle::NONE || self.branched(end) {
                return Arm {
                    first,
                    end,
                    span,
                    mass,
                    peak,
                    count: initial,
                };
            }
            edge = next;
        }
    }
}

// Each worker and the serial pass reuse a pair across forks. Only comparisons
// below the arm limit (3 * k + 2 * STEP) need space, plus the final edge.
type PathBuffers = [Vec<u8>; 2];

// Most dependencies are just the ends of two or three arms. Keep these
// handles beside the fork. A longer walk can spill and reuse its allocation.
enum Watch {
    Inline { vertices: [Handle; 3], len: u8 },
    Heap(Vec<Handle>),
}

impl Watch {
    fn new() -> Self {
        Self::Inline {
            vertices: [Handle::NONE; 3],
            len: 0,
        }
    }

    fn clear(&mut self) {
        match self {
            Self::Inline { len, .. } => *len = 0,
            Self::Heap(vertices) => vertices.clear(),
        }
    }

    fn as_slice(&self) -> &[Handle] {
        match self {
            Self::Inline { vertices, len } => &vertices[..usize::from(*len)],
            Self::Heap(vertices) => vertices,
        }
    }

    fn extend(&mut self, extra: impl ExactSizeIterator<Item = Handle>) {
        match self {
            Self::Heap(vertices) => vertices.extend(extra),
            Self::Inline { vertices, len } => {
                let n = usize::from(*len);
                if extra.len() <= vertices.len() - n {
                    for v in extra {
                        vertices[usize::from(*len)] = v;
                        *len += 1;
                    }
                } else {
                    let mut full = Vec::with_capacity(n + extra.len());
                    full.extend_from_slice(&vertices[..n]);
                    full.extend(extra);
                    *self = Self::Heap(full);
                }
            }
        }
    }
}

/// The graph only loses edges. An edit to a linear arm must first
/// touch its start or end. Remember the vertices read outside those arms
/// as well, so later passes can skip forks whose decision cannot change.
struct Fork {
    vertex: Handle,
    watch: Watch,
}

impl Fork {
    fn new(vertex: Handle) -> Self {
        Self {
            vertex,
            watch: Watch::new(),
        }
    }

    fn untouched_since(&self, edited: &[u8], since: u8) -> bool {
        edited[self.vertex.index()] < since
            && self
                .watch
                .as_slice()
                .iter()
                .all(|v| edited[v.index()] < since)
    }

    /// Starting with the given edge, require min_count on each continuation.
    /// Callers that only need bases can truncate the final edge.
    fn preferred_path(
        &mut self,
        g: &Graph,
        arm: Arm,
        span: usize,
        min_count: u32,
        seq: &mut Vec<u8>,
    ) -> Handle {
        let mut edge = arm.first;
        seq.clear();
        seq.reserve_exact(span + STEP);
        loop {
            g.append(edge, seq);
            if seq.len() >= span {
                break;
            }
            let end = g.end(edge);
            // A shorter alternative can continue beyond its measured
            // arm. A later edit to that continuation can change the match.
            if seq.len() > arm.span {
                self.watch.extend(std::iter::once(end));
            }
            let Some(next) = g.outgoing(end).max_by_key(|&e| g.count(e)) else {
                break;
            };
            if g.count(next) < min_count {
                break;
            }
            edge = next;
        }
        edge
    }

    fn preferred_sequence(&mut self, g: &Graph, arm: Arm, span: usize, seq: &mut Vec<u8>) {
        self.preferred_path(g, arm, span, 1, seq);
        seq.truncate(span);
    }

    fn similar(&mut self, g: &Graph, a: Arm, b: Arm, [x, y]: &mut PathBuffers) -> bool {
        // A shorter terminal arm cannot supply the requested prefix.
        if b.span < a.span && g.first(b.end) == Handle::NONE {
            return false;
        }
        self.preferred_sequence(g, a, a.span, x);
        self.preferred_sequence(g, b, a.span, y);
        x.len() == y.len()
            && x.iter().zip(y.iter()).filter(|(p, q)| p != q).count() <= 1 + a.span / 25
    }

    fn weak_tip(&mut self, g: &Graph, a: Arm, main: Arm, paths: &mut PathBuffers) -> bool {
        let count = a.count;
        let other = main.count;
        // One substitution affects a full k-window and can create a short
        // fork. Longer competing ends need evidence of low depth or a close
        // sequence match to avoid trimming distinct transcript ends.
        let short = a.short_tip(g.k)
            && (main.span >= a.span || other > count || g.first(main.end) != Handle::NONE);
        let shallow = a.shallow_tip(g.k, other);
        short || shallow || (other / 2 >= count && self.similar(g, a, main, paths))
    }

    /// One extra base shifts all downstream comparisons. Compare the two
    /// arms up to their common end instead of extending the shorter one
    /// past the merge to make its length match.
    fn single_indel(
        &mut self,
        g: &Graph,
        a: Arm,
        b: Arm,
        [shorter, longer]: &mut PathBuffers,
    ) -> bool {
        if a.span.abs_diff(b.span) != 1 {
            return false;
        }
        let (a, b) = if a.span < b.span { (a, b) } else { (b, a) };
        self.preferred_sequence(g, a, a.span, shorter);
        self.preferred_sequence(g, b, b.span, longer);
        let same = shorter
            .iter()
            .zip(longer.iter())
            .take_while(|(x, y)| x == y)
            .count();
        shorter[same..] == longer[same + 1..]
    }

    fn minor_bubble(
        &mut self,
        g: &Graph,
        a: Arm,
        b: Arm,
        limit: usize,
        paths: &mut PathBuffers,
    ) -> bool {
        a.end == b.end
            && a.span.abs_diff(b.span) <= 2
            && b.span < limit
            && (b.coverage() >= a.coverage() * 3.0
                || (a.count <= 2 && a.span <= g.k + 2 * STEP + 2))
            && (self.similar(g, a, b, paths) || self.single_indel(g, a, b, paths))
    }

    /// A second fork can interrupt the main arm before a singleton
    /// substitution rejoins it. Require a supported path all the way to
    /// the same oriented vertex, without clipping the last edge.
    fn nested_bubble(&mut self, g: &Graph, a: Arm, main: Arm, [x, y]: &mut PathBuffers) -> bool {
        if a.peak != 1
            || a.span <= g.k
            || a.span > g.k + 2 * STEP + 5
            || main.span >= a.span
            || g.branch_support(main.first) < 2
        {
            return false;
        }
        let last = self.preferred_path(g, main, a.span, 2, y);
        if y.len() != a.span || g.end(last) != a.end || g.branch_support(last.rev()) < 2 {
            return false;
        }
        self.preferred_sequence(g, a, a.span, x);
        let differences = x.iter().zip(y.iter()).filter(|(p, q)| p != q).count();
        (1..=1 + a.span / 25).contains(&differences)
    }

    fn removable(
        &mut self,
        g: &Graph,
        arms: &mut Vec<Arm>,
        paths: &mut PathBuffers,
    ) -> Option<Removal> {
        let limit = 3 * g.k + 2 * STEP;
        arms.clear();
        self.watch.clear();
        let mut edges = g.outgoing(self.vertex);
        let first = edges.next().unwrap();
        let second = edges.next().unwrap();
        let a = g.arm(first, limit);
        arms.push(a);
        if let Some(third) = edges.next() {
            arms.push(g.arm(second, limit));
            arms.push(g.arm(third, limit));
            arms.extend(edges.map(|e| g.arm(e, limit)));
            arms.sort_by_key(Arm::rank);
        } else {
            // With exactly two arms, strictly greater support fixes the
            // winner. For a short or shallow tip the rest of that path
            // cannot change the decision. Keep a.end for prediction checks.
            let other = g.count(second);
            if a.count < other
                && (a.short_tip(g.k) || a.shallow_tip(g.k, other))
                && g.first(a.end) == Handle::NONE
            {
                return Some(Removal {
                    first: a.first,
                    span: a.span,
                    reason: Reason::Tip,
                });
            }
            let b = g.arm(second, limit);
            arms.push(b);
            // Preserve adjacency order on equal ranks, as in the stable sort.
            if a.rank() > b.rank() {
                arms.swap(0, 1);
            }
        }
        let main = arms[arms.len() - 1];
        for (i, &a) in arms[..arms.len() - 1].iter().enumerate() {
            if a.span >= limit {
                continue;
            }
            let reason = if g.first(a.end) == Handle::NONE {
                if !self.weak_tip(g, a, main, paths) {
                    continue;
                }
                Reason::Tip
            } else if arms[i + 1..]
                .iter()
                .any(|&b| self.minor_bubble(g, a, b, limit, paths))
                || self.nested_bubble(g, a, main, paths)
            {
                Reason::Bubble
            } else if a.span <= g.k + 2 * STEP + 5
                && a.peak == 1
                && main.count >= 6
                && g.outgoing(a.end.rev()).any(|x| g.count(x) >= 6)
            {
                Reason::Crossover
            } else {
                continue;
            };
            return Some(Removal {
                first: a.first,
                span: a.span,
                reason,
            });
        }
        // Keep dependencies for the next pass. Committing a removal
        // already invalidates this fork by marking its start vertex.
        self.watch.extend(arms.iter().map(|a| a.end));
        None
    }
}

impl Graph {
    fn remove_arm(&mut self, arm: Removal, edited: &mut [u8], stamp: u8) {
        let mut remaining = arm.span;
        let mut edge = arm.first;
        // A hairpin can meet an already removed mirror edge. Never continue
        // beyond the measured arm even if the junction becomes linear.
        while remaining > 0 && edge != Handle::NONE && self.count(edge) != 0 {
            let end = self.end(edge);
            edited[end.index()] = stamp;
            let next = self.first(end);
            remaining -= self.gap(edge);
            self.remove(edge);
            edge = next;
        }
    }

    // Run the expensive walks against one immutable graph, then validate
    // against earlier edits before committing in the original order.
    fn predict(
        &self,
        forks: &mut [Fork],
        predictions: &mut [Option<Removal>],
        edited: &[u8],
        previous: u8,
        threads: usize,
    ) -> anyhow::Result<()> {
        // Walk lengths and fork degrees vary. Lock only to claim disjoint
        // slices, so a slow walk cannot delay assignment of the next one.
        let workers = threads.min(forks.len().div_ceil(FORKS_PER_WORKER));
        let chunks = std::sync::Mutex::new(forks.chunks_mut(512).zip(predictions.chunks_mut(512)));
        crate::parallel::ordered(workers, |_| {
            let mut arms = Vec::new();
            let mut paths = PathBuffers::default();
            loop {
                let next = chunks.lock().unwrap().next();
                let Some((part, out)) = next else { break };
                for (fork, result) in part.iter_mut().zip(out) {
                    *result = None;
                    if !fork.untouched_since(edited, previous) && self.fork(fork.vertex) {
                        *result = fork.removable(self, &mut arms, &mut paths);
                        if result.is_some() {
                            // A successful proposal also needs the endpoints
                            // until we commit it. Intermediate vertices are linear.
                            fork.watch.extend(arms.iter().map(|a| a.end));
                        }
                    }
                }
            }
        })?;
        Ok(())
    }

    #[cfg(test)]
    pub fn simplify(&mut self) -> Pruned {
        self.simplify_parallel(1).unwrap()
    }

    pub fn simplify_parallel(&mut self, threads: usize) -> anyhow::Result<Pruned> {
        let parts = self.scan(threads, |graph, v, out| {
            for id in [v, v.rev()] {
                if graph.fork(id) {
                    out.push(id);
                }
            }
        })?;
        let forks = parts.into_iter().flatten().collect::<Vec<_>>();
        let mut stats = Pruned {
            low_fraction: self.prune_low_fraction(&forks, threads)?,
            ..Pruned::default()
        };
        let mut active = Vec::new();
        for (i, v) in forks.into_iter().enumerate() {
            if i % 1024 == 0 {
                self.checkpoint()?;
            }
            if self.fork(v) {
                active.push(Fork::new(v));
            }
        }
        let mut forks = active;
        let mut arms = Vec::new();
        let mut paths = PathBuffers::default();
        let mut edited = vec![0_u8; self.vertices()];
        let budget = self.budget_bytes();
        let mut parallel = threads > 1 && budget.is_none() && forks.len() >= PARALLEL_FORKS;
        let mut predictions = Vec::new();
        let mapped = self.disk_bytes() != 0;
        // A group of 1,024 competing arms can fault in about 32 MiB.
        // Halve the interval when the usual one-eighth margin is that
        // small. Both intervals are powers of two.
        let check_mask = if budget.is_some_and(|n| n <= 256 << 20) {
            512 - 1
        } else {
            1024 - 1
        };
        // All edits still fit in one byte per vertex. Reserve disjoint stamp
        // ranges for successive passes, leaving zero for untouched vertices.
        const PASSES: u8 = 20;
        const STAMPS: u8 = u8::MAX / PASSES;
        // Smaller groups see more of the preceding edits. Allow up to 64
        // workers per group while bounding prediction storage at 131072 forks.
        let group_size = threads.clamp(32, 64) * FORKS_PER_WORKER;
        for pass in 0..PASSES {
            let start = 1 + pass * STAMPS;
            let previous = start.saturating_sub(STAMPS);
            let mut changes = 0;
            // Bound proposal storage independently of graph size. Budgeted
            // runs retain the original serial walk and remap checkpoints.
            let groups = forks.chunks_mut(group_size);
            // When groups outnumber stamps, sharing a stamp can only cause
            // an extra recheck of an earlier group's edit.
            let shared = groups.len().div_ceil(usize::from(STAMPS));
            for (index, group) in groups.enumerate() {
                let stamp = start + (index / shared) as u8;
                if parallel {
                    predictions.resize(group.len(), None);
                    self.predict(group, &mut predictions, &edited, previous, threads)?;
                }
                for (i, fork) in group.iter_mut().enumerate() {
                    if mapped && i & check_mask == 0 {
                        self.checkpoint()?;
                    }
                    // Predictions already see edits from all earlier groups.
                    // Recheck any fork touched since this group began, even
                    // when it was stable and skipped by the parallel walk.
                    let removal = if parallel && fork.untouched_since(&edited, stamp) {
                        predictions[i]
                    } else {
                        if (!parallel && fork.untouched_since(&edited, previous))
                            || !self.fork(fork.vertex)
                        {
                            continue;
                        }
                        fork.removable(self, &mut arms, &mut paths)
                    };
                    if let Some(arm) = removal {
                        arm.count(&mut stats);
                        edited[fork.vertex.index()] = stamp;
                        self.remove_arm(arm, &mut edited, stamp);
                        changes += 1;
                    }
                }
            }
            // Once edits become sparse, avoid a second scan for validation.
            parallel &= changes >= 2048;
            if changes == 0 {
                break;
            }
            forks.retain(|f| edited[f.vertex.index()] < start || self.fork(f.vertex));
        }
        Ok(stats)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Builder;

    const TEMPLATE: &[u8; 147] = b"TGGTATCGCCTTTAGCACGTAAATGTCATCAATAGACTCCGCCAGCTAG\
                                     GTGCACTCTAAGTCGGCTACCTCCCATTGACGCTCAGCAACATTCGCAT\
                                     AGGGCCTACGTATCATGACTCAGAGAGACCGGAACGGATATTACAACGA";

    fn variant(errors: &[usize]) -> Vec<u8> {
        let mut seq = TEMPLATE.to_vec();
        for &i in errors {
            seq[i] = if seq[i] == b'A' { b'C' } else { b'A' };
        }
        seq
    }

    fn alternatives(k: usize, alt: &[u8], copies: usize) -> Graph {
        let mut builder = Builder::new(k);
        for _ in 0..copies {
            builder.add_read(TEMPLATE).unwrap();
            builder.add_read(alt).unwrap();
        }
        builder.finish().0
    }

    #[test]
    fn low_fraction_keeps_fork_order_and_both_thresholds() {
        for counts in [
            [19, 1, 0, 0],
            [1, 20, 0, 0],
            [320, 15, 16, 1],
            [1, 16, 15, 320],
        ] {
            let mut builder = Builder::new(25);
            for (&base, depth) in b"ACGT".iter().zip(counts) {
                let mut seq = *TEMPLATE;
                seq[64] = base;
                for _ in 0..depth {
                    builder.add_read(&seq).unwrap();
                }
            }
            let g = builder.finish().0;
            let mut expected = Vec::new();
            let mut actual = Vec::new();
            let mut widest = 0;
            let forks: Vec<_> = g.states().filter(|&v| g.fork(v)).collect();
            // Two full groups and a final single fork.
            let forks: Vec<_> = forks.iter().copied().cycle().take(65).collect();
            for &v in &forks {
                let edges: Vec<_> = g.outgoing(v).collect();
                widest = widest.max(edges.len());
                let max = edges.iter().map(|&e| g.count(e)).max().unwrap();
                expected.extend(edges.into_iter().filter(|&e| {
                    let n = g.count(e);
                    n <= 15 && 20 * n <= max
                }));
            }
            g.nominate_forks(&forks, &mut actual);
            assert_eq!(widest, counts.iter().filter(|&&n| n != 0).count());
            assert_eq!(actual, expected);
        }
    }

    fn starts(g: &Graph) -> Vec<Handle> {
        let starts = g
            .states()
            .filter(|&v| g.first(v) != Handle::NONE && g.first(v.rev()) == Handle::NONE)
            .collect::<Vec<_>>();
        assert_eq!(starts.len(), 2);
        starts
    }

    // Decode whole destination vertices. Choose the last tied winner explicitly,
    // independently of append, the reusable buffers and max_by_key.
    fn reference_path(
        g: &Graph,
        arm: Arm,
        span: usize,
        min_count: u32,
    ) -> (Vec<u8>, Handle, Vec<Handle>) {
        let mut bases = Vec::new();
        let mut watch = Vec::new();
        let mut edge = arm.first;
        loop {
            let end = g.end(edge);
            let mut vertex = Vec::new();
            g.append_vertex(end, &mut vertex);
            bases.extend_from_slice(&vertex[g.k - g.gap(edge)..]);
            if bases.len() >= span {
                break;
            }
            if bases.len() > arm.span {
                watch.push(end);
            }
            let next = g
                .outgoing(end)
                .filter(|&e| g.count(e) >= min_count)
                .reduce(|a, b| if g.count(a) > g.count(b) { a } else { b });
            let Some(next) = next else { break };
            edge = next;
        }
        (bases, edge, watch)
    }

    #[test]
    fn watches_keep_all_endpoints_in_order_and_reuse_overflow_storage() {
        #[cfg(target_pointer_width = "64")]
        assert!(size_of::<Watch>() <= size_of::<Vec<Handle>>());
        let a = Handle::new(2);
        let b = Handle::new(7).rev();
        let values = [a, b, a, a.rev(), Handle::NONE];
        for split in 0..=values.len() {
            let mut watch = Watch::new();
            watch.extend(values[..split].iter().copied());
            assert_eq!(watch.as_slice(), &values[..split]);
            assert_eq!(matches!(watch, Watch::Inline { .. }), split <= 3);
            watch.extend(values[split..].iter().copied());
            assert_eq!(watch.as_slice(), &values);
            let ptr = watch.as_slice().as_ptr();
            watch.clear();
            assert!(watch.as_slice().is_empty());
            watch.extend(std::iter::once(b));
            assert_eq!(watch.as_slice(), &[b]);
            assert_eq!(watch.as_slice().as_ptr(), ptr);
            watch.extend((0..512).map(Handle::new));
            assert!(watch
                .as_slice()
                .iter()
                .copied()
                .eq(std::iter::once(b).chain((0..512).map(Handle::new))));
        }
    }

    #[test]
    fn both_inline_and_spilled_dependencies_invalidate_predictions() {
        let mut fork = Fork::new(Handle::new(0));
        for n in 1..=6 {
            fork.watch.extend(std::iter::once(Handle::new(n).rev()));
            for changed in 0..=7 {
                let mut edited = [1; 8];
                edited[changed] = 2;
                assert_eq!(fork.untouched_since(&edited, 2), changed > n);
                assert!(fork.untouched_since(&edited, 3));
            }
        }
        fork.watch.clear();
        assert!(fork.untouched_since(&[0, 3, 3, 3, 3, 3, 3, 3], 2));
    }

    #[test]
    fn reused_paths_preserve_ties_stops_whole_edges_and_watches() {
        let alt = variant(&[70]);
        let mut seq = vec![b'?'; 160];
        let capacity = seq.capacity();
        for k in [15, 25, 31] {
            let g = alternatives(k, &alt, 1);
            for v in starts(&g) {
                let arm = g.arm(g.first(v), 1);
                let mut fork = Fork::new(v);
                let mut watch = Vec::new();
                for span in [150, 0, 1, 8, 7, 64, 9, 105, 25, 2, 50, 3] {
                    for min in [1, 2, 3] {
                        let (mut bases, last, visited) = reference_path(&g, arm, span, min);
                        watch.extend_from_slice(&visited);
                        assert_eq!(fork.preferred_path(&g, arm, span, min, &mut seq), last);
                        assert_eq!(seq, bases);
                        assert_eq!(fork.watch.as_slice(), watch);
                        if min == 1 {
                            fork.preferred_sequence(&g, arm, span, &mut seq);
                            bases.truncate(span);
                            watch.extend(visited);
                            assert_eq!(seq, bases);
                            assert_eq!(fork.watch.as_slice(), watch);
                        }
                    }
                }
            }
        }
        assert_eq!(seq.capacity(), capacity);
    }

    #[test]
    fn equal_support_skips_walks_and_similarity_uses_the_requested_span() {
        for (errors, boundary) in [(&[64, 71][..], 25), (&[64, 71, 80][..], 50)] {
            let g = alternatives(25, &variant(errors), 4);
            let forks = g.states().filter(|&v| g.fork(v)).collect::<Vec<_>>();
            assert_eq!(forks.len(), 2);
            for v in forks {
                let mut fork = Fork::new(v);
                let mut arms = Vec::new();
                let mut paths = PathBuffers::default();
                assert!(fork.removable(&g, &mut arms, &mut paths).is_none());
                assert!(fork
                    .watch
                    .as_slice()
                    .iter()
                    .copied()
                    .eq(arms.iter().map(|a| a.end)));
                assert!(!fork.single_indel(&g, arms[0], arms[1], &mut paths));
                assert_eq!(paths.each_ref().map(Vec::capacity), [0, 0]);
                let mut a = arms[0];
                a.span = boundary;
                assert!(fork.similar(&g, a, arms[1], &mut paths));
                a.span -= 1;
                assert!(!fork.similar(&g, a, arms[1], &mut paths));
            }
        }
    }

    #[test]
    fn comparisons_match_prefix_and_deletion_references_in_both_orders() {
        let mut paths = [vec![b'?'; 128], vec![b'!'; 97]];
        for extra_error in [false, true] {
            let mut alt = variant(if extra_error { &[72] } else { &[] });
            alt.remove(65);
            let g = alternatives(25, &alt, 1);
            let forks = g.states().filter(|&v| g.fork(v)).collect::<Vec<_>>();
            assert_eq!(forks.len(), 2);
            for v in forks {
                let mut fork = Fork::new(v);
                let mut arms = g.outgoing(v).map(|e| g.arm(e, TEMPLATE.len()));
                let (a, b) = (arms.next().unwrap(), arms.next().unwrap());
                assert_eq!(a.span.abs_diff(b.span), 1);
                for (a, b) in [(a, b), (b, a)] {
                    assert_eq!(fork.single_indel(&g, a, b, &mut paths), !extra_error);
                    let x = reference_path(&g, a, 150, 1).0;
                    let y = reference_path(&g, b, 150, 1).0;
                    for n in [105, 0, 1, 2, 7, 8, 9, 24, 25, 26, 49, 50, 51, 65] {
                        let a = Arm { span: n, ..a };
                        let u = &x[..n.min(x.len())];
                        let w = &y[..n.min(y.len())];
                        let matches = u.len() == w.len()
                            && (0..u.len()).filter(|&i| u[i] != w[i]).count() <= 1 + n / 25;
                        assert_eq!(fork.similar(&g, a, b, &mut paths), matches, "span {n}");
                        if n <= x.len() && n < y.len() {
                            let b = Arm { span: n + 1, ..b };
                            let shift =
                                (0..=n).any(|i| u[..i] == y[..i] && u[i..] == y[i + 1..n + 1]);
                            assert_eq!(fork.single_indel(&g, a, b, &mut paths), shift);
                            assert_eq!(fork.single_indel(&g, b, a, &mut paths), shift);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn nested_bubbles_need_an_uninterrupted_exact_supported_path() {
        let mut paths = [vec![b'!'; 63], vec![b'?'; 80]];
        let mut overshot = false;
        for copies in [4, 1] {
            let mut builder = Builder::new(25);
            for _ in 0..copies {
                builder.add_read(TEMPLATE).unwrap();
            }
            for pos in [65, 75] {
                builder.add_read(&variant(&[pos])).unwrap();
            }
            let g = builder.finish().0;
            let mut tested = 0;
            for v in g.states().filter(|&v| g.fork(v)) {
                let Some(main) = g.outgoing(v).find(|&e| g.count(e) == copies + 1) else {
                    continue;
                };
                let weak = g.outgoing(v).find(|&e| g.count(e) == 1).unwrap();
                let (a, main) = (g.arm(weak, TEMPLATE.len()), g.arm(main, TEMPLATE.len()));
                let (y, last, watch) = reference_path(&g, main, a.span, 2);
                let previous = paths[0].clone();
                let mut fork = Fork::new(v);
                assert_eq!(fork.nested_bubble(&g, a, main, &mut paths), copies > 1);
                assert_eq!(fork.watch.as_slice(), watch);
                assert_eq!(paths[1], y);
                if copies > 1 {
                    assert_eq!((y.len(), g.end(last)), (a.span, a.end));
                    assert_eq!(paths[0], reference_path(&g, a, a.span, 1).0);
                    if g.gap(last) > 1 {
                        let short = Arm {
                            span: a.span - 1,
                            ..a
                        };
                        paths[1].push(b'?');
                        assert!(!fork.nested_bubble(&g, short, main, &mut paths));
                        assert_eq!(paths[1], y);
                        overshot = true;
                    }
                } else {
                    assert!(y.len() < a.span);
                    assert_eq!(paths[0], previous);
                }
                tested += 1;
            }
            assert_eq!(tested, 2);
        }
        assert!(overshot);
    }

    #[test]
    fn preferred_path_stops_before_a_singleton_between_supported_ends() {
        let template = TEMPLATE;
        let mut builder = Builder::new(25);
        for read in [template.as_slice(), &template[..65], &template[80..]] {
            builder.add_read(read).unwrap();
        }
        let g = builder.finish().0;
        for v in starts(&g) {
            let arm = g.arm(g.first(v), 1);
            assert_eq!(g.count(arm.first), 2);
            let mut fork = Fork::new(v);
            let mut supported = Vec::new();
            let last = fork.preferred_path(&g, arm, 105, 2, &mut supported);
            assert_eq!(g.count(last), 2);
            assert_eq!(g.count(g.first(g.end(last))), 1);
            let mut ordinary = Vec::new();
            fork.preferred_sequence(&g, arm, 105, &mut ordinary);
            assert_eq!(ordinary.len(), 105);
            assert!(ordinary.starts_with(&supported));
        }
    }

    fn rescan(g: &mut Graph) -> Pruned {
        let forks = g.states().filter(|&v| g.fork(v)).collect::<Vec<_>>();
        let mut stats = Pruned {
            low_fraction: g.prune_low_fraction(&forks, 1).unwrap(),
            ..Pruned::default()
        };
        let mut edits = vec![0; g.vertices()];
        let mut arms = Vec::new();
        for pass in 1..=20 {
            let mut changed = false;
            for &v in &forks {
                if !g.fork(v) {
                    continue;
                }
                // Give the uncached walk fresh buffers for each decision.
                if let Some(arm) = Fork::new(v).removable(g, &mut arms, &mut PathBuffers::default())
                {
                    arm.count(&mut stats);
                    g.remove_arm(arm, &mut edits, pass);
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        stats
    }

    #[test]
    fn nearby_substitutions_and_truncated_reads_match_full_rescans() {
        for k in (15..=31).step_by(2) {
            let graph = || {
                let mut builder = Builder::new(k);
                let template = TEMPLATE;
                for i in 0..18 {
                    let mut read = *template;
                    if i % 3 != 0 {
                        let j = 22 + i * 17 % 90;
                        read[j] = if read[j] == b'A' { b'T' } else { b'A' };
                    }
                    builder
                        .add_read(&read[i % 16..template.len() - i % 31])
                        .unwrap();
                }
                builder.finish().0
            };
            let (mut cached, mut full) = (graph(), graph());
            let expected = rescan(&mut full);
            assert!(expected.tips + expected.bubbles > 0, "k={k}, {expected:?}");
            assert_eq!(cached.simplify(), expected, "k={k}");
            for v in full.states() {
                assert!(cached.outgoing(v).eq(full.outgoing(v)), "k={k}, {v:?}");
            }
        }
    }
}
