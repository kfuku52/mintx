//! Compare declared runs and accepted library streams before trimming.
//! The same boundaries apply to full inputs and budget-admitted prefixes.
use super::*;
use std::{collections::HashSet, rc::Rc, sync::Arc};

mod input;
use input::{Channel, Channel::*, Format, Pin, Span, Summary, Track};

#[derive(Clone)]
struct Windows {
    full: Span,
    prefix: Option<Box<Span>>,
}

impl Windows {
    fn new(format: Format, plan: Format) -> Self {
        Self {
            full: Span::new(format, plan),
            prefix: None,
        }
    }

    fn fragment(&mut self, f: &Fragment, input: &Reads, admitted: bool) {
        // Both streams are identical up to the first exclusion. A joined
        // prefix can start accepting fragments again at the next run.
        if admitted {
            if let Some(prefix) = &mut self.prefix {
                prefix.fragment(f, input);
            }
        } else if self.prefix.is_none() {
            self.prefix = Some(Box::new(self.full.clone()));
        }
        self.full.fragment(f, input);
    }

    fn finish(self, pin: Option<Arc<Pin>>) -> Result<Vec<Arc<Summary>>> {
        let mut keys = vec![Arc::new(self.full.finish(pin.clone())?)];
        if let Some(prefix) = self.prefix {
            keys.push(Arc::new(prefix.finish(pin)?));
        }
        Ok(keys)
    }
}

pub(super) struct Library {
    runs: Vec<Vec<Arc<Summary>>>,
    joined: Option<Windows>,
    mixed: bool,
    budget: u64,
    count: usize,
    plan: Format,
}

impl Library {
    pub(super) fn new(lib: &Source, archives: bool, any_lite: bool) -> Self {
        let count = lib.reads.runs.len();
        let plan = Format {
            archive: archives,
            lite: any_lite,
        };
        let format = Format {
            archive: lib.archive(),
            lite: lib.reads.runs.iter().any(|r| Format::of(r).lite),
        };
        let mixed = lib.reads.runs.iter().any(|r| Format::of(r) != format);
        let budget = lib.input_bases;
        Self {
            runs: vec![],
            joined: (count > 1).then(|| Windows::new(format, plan)),
            mixed,
            budget,
            count,
            plan,
        }
    }

    pub(super) fn read(&mut self, run: &reads::Run) -> Result<String> {
        let format = Format::of(run);
        let limit = reads::run_limit(self.budget, self.count, self.runs.len());
        let mut windows = Windows::new(format, self.plan);
        // A homogeneous library starts with exactly the first run's hash
        // state. Mixed libraries use different evidence for the joined view.
        let seed_join = self.runs.is_empty() && !self.mixed && self.joined.is_some();
        let mut joined = self.joined.as_mut().filter(|_| !seed_join);
        let mut total = 0u64;
        let mut admitted = false;
        let decoded = input::scan(run, |f, input| {
            for r in std::iter::once(&f.left).chain(&f.right) {
                if !format.archive {
                    reads::qualities(r)?;
                }
                total += r.seq.len() as u64;
            }
            let take = limit.is_none_or(|n| total <= n);
            admitted |= take;
            windows.fragment(f, input, take);
            if let Some(joined) = &mut joined {
                joined.fragment(f, input, take);
            }
            Ok(())
        })?;
        ensure!(admitted, "no biological reads within budget");
        if seed_join {
            self.joined = Some(windows.clone());
        }
        let pin = Arc::new(Pin {
            run: run.clone(),
            decoded: decoded.clone(),
        });
        self.runs.push(windows.finish(Some(pin))?);
        Ok(decoded)
    }
}

// Decode at most one batch ahead. Only the caller compares summaries,
// including any re-reads for uneven splits, strictly in declaration order.
pub(super) fn check_libraries(
    libs: &mut [Source],
    width: usize,
    scan: impl Fn(usize, &mut Source) -> Result<Library> + Sync,
) -> Result<()> {
    let mut unique = Streams::default();
    let scan = &scan;
    for (batch, chunk) in libs.chunks_mut(width).enumerate() {
        let base = batch * width;
        let results = std::thread::scope(|scope| -> Result<_> {
            let (first, rest) = chunk.split_first_mut().unwrap();
            let mut jobs = Vec::new();
            for (offset, lib) in rest.iter_mut().enumerate() {
                jobs.push(
                    std::thread::Builder::new()
                        .spawn_scoped(scope, move || scan(base + 1 + offset, lib))?,
                );
            }
            let mut results = vec![scan(base, first)];
            for job in jobs {
                results.push(
                    job.join()
                        .map_err(|_| anyhow::anyhow!("library scan panicked"))?,
                );
            }
            Ok(results)
        })?;
        for (lib, result) in chunk.iter().zip(results) {
            unique
                .check(result?)
                .with_context(|| format!("validate library {}", lib.reads.library))?;
        }
    }
    unique.finish()
}

#[derive(Clone, Copy, Default)]
struct Counts {
    reads: u64,
    pairs: u64,
}

impl Counts {
    fn of(s: &Summary) -> Self {
        Self {
            reads: s.key(All).count,
            pairs: s.key(Left).count,
        }
    }

    fn singles(self) -> u64 {
        self.reads - 2 * self.pairs
    }

    fn conversions(self) -> impl Iterator<Item = u64> {
        let singles = self.singles();
        std::iter::once(self.reads)
            .chain((self.pairs > 0).then_some(self.pairs))
            .chain(
                (singles > 0 && singles != self.reads && singles != self.pairs).then_some(singles),
            )
    }

    // Index by total reads first. Re-pairing singletons can change the
    // pair count while preserving the entire ordered biological stream.
    // Use component lengths only if the totals differ.
    fn comparison_length(self, b: Self) -> Option<u64> {
        if self.reads == b.reads {
            return Some(self.reads);
        }
        match (self.pairs, b.pairs) {
            (0, _) => b.conversions().find(|&n| n == self.reads),
            (_, 0) => self.conversions().find(|&n| n == b.reads),
            (a, b) => (a == b).then_some(a),
        }
    }
}

#[derive(Clone)]
struct View {
    counts: Counts,
    parts: Vec<Arc<Summary>>,
    joined: Option<Arc<Summary>>,
    mixed: bool,
}

impl View {
    fn section(counts: Counts, parts: &[Arc<Summary>]) -> Self {
        Self {
            counts,
            parts: parts.to_vec(),
            joined: None,
            mixed: true,
        }
    }

    fn run(s: &Arc<Summary>) -> Self {
        Self {
            counts: Counts::of(s),
            parts: vec![s.clone()],
            joined: Some(s.clone()),
            mixed: false,
        }
    }

    fn same(&self, side: Channel, b: &Self, other: Channel) -> Result<bool> {
        let labels = self.counts.pairs == 0 && b.counts.pairs == 0;
        // Both ends of a FASTQ pair share a normalized ID. Reject impossible
        // name matches before rereading any unaligned technical runs.
        if (self.joined.is_none() || b.joined.is_none()) && self.named() && b.named() {
            fn names(v: &View) -> (&str, &str) {
                (&v.parts[0].ends.first, &v.parts.last().unwrap().ends.last)
            }
            if names(self) != names(b) {
                return Ok(false);
            }
        }
        // A joined hash is only a rejection filter when different kinds of
        // evidence occur within a stream. Confirm every aligned run segment.
        if let (Some(left), Some(right)) = (&self.joined, &b.joined) {
            let a = Track {
                parts: std::slice::from_ref(left),
                channel: side,
            };
            let b_track = Track {
                parts: std::slice::from_ref(right),
                channel: other,
            };
            if !a.matches(&b_track, labels)? {
                return Ok(false);
            }
            if !self.mixed && !b.mixed {
                return Ok(true);
            }
        }
        let a = Track {
            parts: &self.parts,
            channel: side,
        };
        let b = Track {
            parts: &b.parts,
            channel: other,
        };
        a.matches(&b, labels)
    }

    fn named(&self) -> bool {
        self.parts.iter().all(|s| s.key(All).named.is_some())
    }

    fn boundary(&self, labelled: bool) -> Option<&input::Ends> {
        let summary = self.joined.as_ref()?;
        (summary.key(All).named.is_some() && (!labelled || summary.labelled()))
            .then_some(&summary.ends)
    }

    fn duplicate(&self, b: &Self) -> Result<bool> {
        let (a_count, b_count) = (self.counts, b.counts);
        if a_count.pairs == 0 {
            // All includes both ends of each biological spot in read order.
            for (n, side) in [
                (b_count.reads, All),
                (b_count.pairs, Left),
                (b_count.pairs, Right),
                (b_count.singles(), Singles),
            ] {
                if n == a_count.reads && self.same(All, b, side)? {
                    return Ok(true);
                }
                if b_count.pairs == 0 {
                    break;
                }
            }
            return Ok(false);
        }
        if b_count.pairs == 0 {
            return b.duplicate(self);
        }
        // Pure PE inputs already compare both ends below. In a mixed
        // archive the same reads may have different spot boundaries.
        if a_count.reads == b_count.reads
            && (a_count.singles() > 0 || b_count.singles() > 0)
            && self.same(All, b, All)?
        {
            return Ok(true);
        }
        if a_count.pairs != b_count.pairs {
            return Ok(false);
        }
        // A named mate is attributable individually. Two anonymous paired
        // inputs need both ends together (and singletons if both are mixed).
        if self.named() && b.named() {
            return Ok(self.same(Left, b, Left)?
                || self.same(Right, b, Right)?
                || self.same(Left, b, Right)?
                || self.same(Right, b, Left)?);
        }
        if a_count.singles() > 0
            && b_count.singles() > 0
            && (a_count.singles() != b_count.singles() || !self.same(Singles, b, Singles)?)
        {
            return Ok(false);
        }
        Ok((self.same(Left, b, Left)? && self.same(Right, b, Right)?)
            || (self.same(Left, b, Right)? && self.same(Right, b, Left)?))
    }

    fn verify(&self, other: &Self) -> Result<()> {
        ensure!(!self.duplicate(other)?, "duplicate decoded read stream");
        Ok(())
    }
}

// For a run versus its own library exclude that run, in both windows.
// No search for arbitrary subsets. Lengths eliminate impossible matches
// before constructing either ordering of the remaining technical runs.
fn within(runs: &[Vec<Arc<Summary>>], parts: &[Arc<Summary>], total: Counts) -> Result<()> {
    if parts.len() < 3 {
        return Ok(());
    }
    for (i, windows) in runs.iter().enumerate() {
        let here = Counts::of(&parts[i]);
        let counts = Counts {
            reads: total.reads - here.reads,
            pairs: total.pairs - here.pairs,
        };
        for s in windows {
            if counts.comparison_length(Counts::of(s)).is_none() {
                continue;
            }
            let one = View::run(s);
            let mut rest = View::section(counts, parts);
            rest.parts.remove(i);
            one.verify(&rest)?;
            rest.parts.reverse();
            one.verify(&rest)?;
        }
    }
    Ok(())
}

// Compare two contiguous streams covering the library at each run cut.
// Single-run sides are covered by within and the run index. Each side
// can be full or budget-admitted. A cap outside a side leaves it unchanged.
fn partitions(windows: &[View]) -> Result<()> {
    let mut checked = HashSet::new();
    for a in windows {
        for b in windows {
            let mut left = Counts::default();
            let mut right = b.counts;
            for (i, (x, y)) in a.parts.iter().zip(&b.parts).enumerate() {
                let (x, y) = (Counts::of(x), Counts::of(y));
                left.reads += x.reads;
                left.pairs += x.pairs;
                right.reads -= y.reads;
                right.pairs -= y.pairs;
                let cut = i + 1;
                if cut >= 2
                    && b.parts.len() - cut >= 2
                    && left.comparison_length(right).is_some()
                    && checked.insert((cut, left.reads, right.reads))
                {
                    let first = View::section(left, &a.parts[..cut]);
                    let second = View::section(right, &b.parts[cut..]);
                    first.verify(&second)?;
                }
            }
        }
    }
    Ok(())
}

// Require an entire declared FASTQ run on one side. Its first name and
// length identify possible matches made of consecutive, intact technical
// runs. Across independent libraries only explicit complementary labels
// establish a split pair stream, and the anchor must be a whole library.
// No starts or ends inside a declaration, no subset or permutation search.
fn check_boundaries(units: &[Vec<View>], libraries: bool) -> Result<()> {
    if units.len() < 2 {
        return Ok(());
    }
    let capped = units.iter().any(|w| w.len() > 1);
    for window in 0..=usize::from(capped) {
        let mut order: Vec<_> = units
            .iter()
            .enumerate()
            .map(|(i, w)| (i, &w[window.min(w.len() - 1)]))
            .collect();
        // Readers restart at every run. Check the actual FASTQ endpoints
        // at both kinds of join, even in a library containing archives.
        for pair in order.windows(2) {
            let a = &pair[0].1.parts.last().unwrap().ends;
            let b = &pair[1].1.parts[0].ends;
            if let (Some(left), Some(right)) = (a.last_label, b.first_label) {
                ensure!(
                    left == right || a.last != b.first,
                    "paired FASTQ records for {} across SE inputs (complementary labels)",
                    a.last
                );
            }
        }
        if units.len() < 3 {
            continue;
        }
        check_order(units, &order, window, libraries)?;
        if libraries {
            // Accept either declaration direction for the split libraries.
            // Never reverse reads or the runs within a library.
            order.reverse();
            check_order(units, &order, window, true)?;
        }
    }
    Ok(())
}

fn check_order(
    units: &[Vec<View>],
    order: &[(usize, &View)],
    window: usize,
    libraries: bool,
) -> Result<()> {
    let mut starts = BTreeMap::<&str, Vec<usize>>::new();
    let mut offsets = vec![0u64];
    for (i, (_, v)) in order.iter().enumerate() {
        if let Some(ends) = v.boundary(libraries) {
            starts.entry(&ends.first).or_default().push(i);
        }
        offsets.push(
            offsets[i]
                .checked_add(v.counts.reads)
                .context("read count overflow")?,
        );
    }
    for (index, windows) in units.iter().enumerate() {
        for anchor in windows {
            let Some(ends) = anchor.boundary(libraries) else {
                continue;
            };
            for &start in starts.get(ends.first.as_str()).into_iter().flatten() {
                let Some(end) = offsets[start].checked_add(anchor.counts.reads) else {
                    continue;
                };
                let Ok(stop) = offsets.binary_search(&end) else {
                    continue;
                };
                let block = &order[start..stop];
                // Singletons and one run versus the rest are already checked.
                if block.len() < 2
                    || (!libraries && block.len() + 1 == units.len())
                    || (window == 1 && block.iter().all(|(j, _)| units[*j].len() == 1))
                {
                    continue;
                }
                let Some(last) = block[block.len() - 1].1.boundary(libraries) else {
                    continue;
                };
                if ends.last != last.last
                    || block.iter().any(|(j, v)| {
                        *j == index
                            || (v.counts.pairs == 0) != (anchor.counts.pairs == 0)
                            || v.boundary(libraries).is_none()
                    })
                {
                    continue;
                }
                if libraries
                    && (ends.first_label == block[0].1.boundary(true).unwrap().first_label
                        || ends.last_label == last.last_label)
                {
                    continue;
                }
                let other = View {
                    counts: anchor.counts,
                    parts: block
                        .iter()
                        .flat_map(|(_, v)| v.parts.iter().cloned())
                        .collect(),
                    joined: None,
                    mixed: false,
                };
                if libraries {
                    // Only the complementary label check applies across a
                    // split of independent libraries. Equal inserts alone
                    // give no evidence about their pairing.
                    anchor.same(All, &other, All)?;
                } else {
                    anchor.verify(&other)?;
                }
            }
        }
    }
    Ok(())
}

#[derive(Default)]
pub(super) struct Streams {
    libraries: Vec<Vec<View>>,
    index: BTreeMap<u64, Vec<Rc<View>>>,
}

impl Streams {
    fn verify(&self, view: &View) -> Result<()> {
        for n in view.counts.conversions() {
            if let Some(previous) = self.index.get(&n) {
                for other in previous {
                    if view.counts.comparison_length(other.counts) == Some(n) {
                        view.verify(other)?;
                    }
                }
            }
        }
        Ok(())
    }

    fn insert(&mut self, view: View) {
        let view = Rc::new(view);
        for n in view.counts.conversions() {
            self.index.entry(n).or_default().push(view.clone());
        }
    }

    pub(super) fn finish(&self) -> Result<()> {
        check_boundaries(&self.libraries, true)
    }

    pub(super) fn check(&mut self, library: Library) -> Result<()> {
        let mut joined = Vec::new();
        if let Some(windows) = library.joined {
            for (i, summary) in windows.finish(None)?.into_iter().enumerate() {
                let parts: Vec<_> = library
                    .runs
                    .iter()
                    .map(|r| r[i.min(r.len() - 1)].clone())
                    .collect();
                let counts = Counts::of(&summary);
                within(&library.runs, &parts, counts)?;
                let view = View {
                    counts,
                    parts,
                    joined: Some(summary),
                    mixed: library.mixed,
                };
                self.verify(&view)?;
                joined.push(view);
            }
            partitions(&joined)?;
        }
        let runs: Vec<Vec<_>> = library
            .runs
            .iter()
            .map(|w| w.iter().map(View::run).collect())
            .collect();
        for run in &runs {
            for v in run {
                self.verify(v)?;
            }
            for v in run {
                self.insert(v.clone());
            }
        }
        check_boundaries(&runs, false)?;
        for view in &joined {
            self.insert(view.clone());
        }
        self.libraries.push(if joined.is_empty() {
            runs.into_iter().next().context("missing run")?
        } else {
            joined
        });
        Ok(())
    }
}

#[cfg(test)]
#[path = "tests.rs"]
mod tests;
