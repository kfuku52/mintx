mod correct;
mod inline;
mod mapping;
pub(crate) use mapping::{Mapping, QuantReplay};
#[cfg(any(test, feature = "short-study"))]
#[path = "short_study.rs"]
pub(crate) mod short_study;
mod spectrum;
mod stored;

use std::collections::VecDeque;
use std::path::Path;
use std::sync::mpsc::sync_channel;
use std::sync::Arc;

use crate::{trim, Library, Trim};
use anyhow::{ensure, Context, Result};
use mintx_io::{
    reads::{Counts, Fragment, ReadLimit, Reads},
    trim::trim_quality_tail,
    Record,
};

use crate::graph::{Builder, Fragments, Graph, Prepared, PreparedPool};
use crate::overlap::{self, Overlap};
use crate::Correction;
use crate::MemoryLimit;
use correct::{Corrector, Sample};
use inline::InlineTag;
use spectrum::{Counter, Lookup, Spectrum};
use stored::Replay;
pub(crate) use stored::{packed_windows, Stored};

#[derive(Default)]
pub(crate) struct InputStats {
    pub counts: Counts,
    pub trim: Option<trim::Stats>,
    pub records: u64,
    pub correction_scratch_bytes: u64,
    pub graph_scratch_bytes: u64,
    pub end_scratch_bytes: u64,
    pub input_threads: usize,
    pub batch_size: usize,
    pub spectrum_scratch_bytes: u64,
    pub bases: u64,
    pub merged: u64,
    pub inline_clipped_bases: u64,
    pub quality_clipped_reads: u64,
    pub quality_clipped_bases: u64,
    pub adapter_clipped_pairs: u64,
    pub adapter_clipped_bases: u64,
    pub overlap: overlap::Sample,
    pub multiple_libraries: bool,
    pub sample: Sample,
    pub correction: bool,
    pub corrected_bases: u64,
    pub corrected_reads: u64,
}

#[derive(Default)]
pub(crate) struct Pass {
    pub limit: Option<ReadLimit>,
    pub replay: Option<Reads>,
}

#[derive(Default)]
pub(crate) struct AssemblyPass {
    pub limit: Option<ReadLimit>,
    pub streams: Vec<Reads>,
    pub trim: Trim,
}

// Only the sample APIs require a producer. Standalone quantification may
// instead replay a recorded FASTX input with its own independent budget.
pub(crate) fn validate_sample_stream(reads: &Reads) -> Result<()> {
    ensure!(
        reads.is_fresh_stream() && reads.counts.pairs == 0 && reads.counts.singles == 0,
        "sample requires a fresh preprocessed stream from Reads::from_fragments"
    );
    Ok(())
}

pub(crate) struct Input {
    reads: Reads,
    first: Option<Fragment>,
    filter: trim::Filter,
    tag: InlineTag,
    trim_quality: bool,
    clipped_reads: u64,
    clipped_bases: u64,
}

// A FASTQ pair owns six allocations. Pack validated fragments so the reader
// can refill the same pair and workers can reuse their own merge buffers.
#[derive(Default)]
struct Batch {
    bytes: Vec<u8>,
    lengths: Vec<(Lengths, Option<Lengths>)>,
    // Unpacked records always come last. This is the whole batch for
    // budgeted local preparation, or the fragment reaching a base limit.
    direct: Vec<Fragment>,
}

// Sampling and unpacked batches count retained bases. A truncated read can
// still own the entire raw buffer. Keep ordinary growth slack and leave the
// reusable reader buffers on the packed path alone.
fn compact(mut fragment: Fragment) -> Fragment {
    for read in std::iter::once(&mut fragment.left).chain(&mut fragment.right) {
        for bytes in std::iter::once(&mut read.seq).chain(&mut read.qual) {
            if bytes.capacity() > 2 * bytes.len() {
                bytes.shrink_to_fit();
            }
        }
    }
    fragment
}

struct Lengths {
    seq: usize,
    qual: Option<usize>,
}

impl Lengths {
    fn append(bytes: &mut Vec<u8>, read: &Record, keep_quality: bool) -> Self {
        bytes.extend_from_slice(&read.seq);
        let qual = read.qual.as_ref().filter(|_| keep_quality).map(|q| {
            bytes.extend_from_slice(q);
            q.len()
        });
        Self {
            seq: read.seq.len(),
            qual,
        }
    }

    fn restore(self, bytes: &mut &[u8], read: &mut Record) {
        let mut copy = |dest: &mut Vec<u8>, len| {
            let (part, rest) = bytes.split_at(len);
            dest.clear();
            dest.extend_from_slice(part);
            *bytes = rest;
        };
        copy(&mut read.seq, self.seq);
        if let Some(len) = self.qual {
            copy(read.qual.get_or_insert_with(Vec::new), len);
        } else {
            read.qual = None;
        }
    }
}

impl Batch {
    fn pack(&mut self, fragment: &Fragment, keep_quality: bool) {
        debug_assert!(self.direct.is_empty());
        let left = Lengths::append(&mut self.bytes, &fragment.left, keep_quality);
        let right = fragment
            .right
            .as_ref()
            .map(|r| Lengths::append(&mut self.bytes, r, keep_quality));
        self.lengths.push((left, right));
    }

    fn len(&self) -> usize {
        self.lengths.len() + self.direct.len()
    }

    fn visit(self, mut visit: impl FnMut(&mut Record, Option<&mut Record>)) {
        // Reuse both records (including space for a merged insert)
        // within this batch. Don't retain outliers across batches.
        let (mut left, mut right) = (Record::default(), Record::default());
        let mut rest = self.bytes.as_slice();
        for (a, b) in self.lengths {
            a.restore(&mut rest, &mut left);
            if let Some(b) = b {
                b.restore(&mut rest, &mut right);
                visit(&mut left, Some(&mut right));
            } else {
                visit(&mut left, None);
            }
        }
        debug_assert!(rest.is_empty());
        for mut f in self.direct {
            visit(&mut f.left, f.right.as_mut());
        }
    }
}

/// A prepared read in fragment orientation. Clipping always slices the
/// corresponding qualities, including at the beginning of a reversed R2.
#[derive(Clone, Copy)]
pub(crate) struct Read<'a> {
    pub seq: &'a [u8],
    pub qual: Option<&'a [u8]>,
}

impl<'a> Read<'a> {
    fn slice(record: &'a Record, range: std::ops::Range<usize>) -> Self {
        Self {
            seq: &record.seq,
            qual: record.qual.as_deref(),
        }
        .clip(range)
    }

    fn clip(self, range: std::ops::Range<usize>) -> Self {
        Self {
            seq: &self.seq[range.clone()],
            qual: self.qual.map(|q| &q[range]),
        }
    }

    fn terminal(mut self, pairs: &overlap::Sample) -> Self {
        #[cfg(feature = "short-study")]
        if let Some(tag) = &pairs.terminal_tag {
            self = self.clip(tag.clip_range(self.seq));
        }
        if pairs.clip_tails {
            self = self.clip(tail_range(self.seq));
        }
        self
    }
}

fn pair_policy(sample: &[Fragment], clip_tails: bool, _detect_tags: bool) -> overlap::Sample {
    let mut pairs = overlap::Sample::measure(
        sample
            .iter()
            .filter_map(|f| Some((&f.left, f.right.as_ref()?))),
    );
    pairs.clip_tails = clip_tails;
    #[cfg(feature = "short-study")]
    if _detect_tags {
        pairs.terminal_tag = short_study::Tag::detect(sample);
    }
    pairs
}

impl Input {
    pub fn open(
        library: Library<'_>,
        trim_quality: bool,
        pass: Pass,
        record: bool,
    ) -> Result<Self> {
        Self::open_with_trim(library, trim_quality, pass, record, Trim::Off)
    }

    pub fn open_with_trim(
        library: Library<'_>,
        trim_quality: bool,
        pass: Pass,
        record: bool,
        trim: Trim,
    ) -> Result<Self> {
        ensure!(
            trim == Trim::Off || !trim_quality,
            "choose either preprocessing or legacy quality trimming"
        );
        mintx_io::reads::validate_trim_quality(library.left, trim_quality)?;
        let lite = mintx_io::reads::is_sra_lite(library.left);
        ensure!(
            trim != Trim::On || !lite,
            "--trim on needs per-base qualities, unavailable in SRA Lite"
        );
        let mut reads = match pass.replay {
            Some(reads) => reads,
            None => Reads::short(
                library.left,
                library.right,
                library.interleaved,
                library.scratch,
            )?,
        };
        // A supplied producer may already carry a read or base budget.
        if pass.limit.is_some() {
            reads = reads.with_limit(pass.limit);
        }
        if record {
            reads.record_fastx(library.scratch)?;
        }
        reads.omit_sra_spot_ids();
        let mut filter = trim::Filter::open(&mut reads, lite, trim)?;
        let mut fragment = Fragment::default();
        let first = filter.next(&mut reads, &mut fragment)?.then_some(fragment);
        // A nonempty raw prefix can legitimately yield no retained reads.
        // Keep the original no-input error for an empty library or budget.
        if reads.counts.pairs == 0 && reads.counts.singles == 0 {
            anyhow::bail!(if record {
                "input contains no reads to replay for a second pass"
            } else {
                "input contains no reads"
            });
        }
        Ok(Self {
            reads,
            first,
            filter,
            tag: InlineTag::default(),
            trim_quality,
            clipped_reads: 0,
            clipped_bases: 0,
        })
    }
    fn next(&mut self) -> Result<Option<Fragment>> {
        match self.first.take() {
            Some(first) => Ok(Some(first)),
            None => {
                let mut f = Fragment::default();
                Ok(self.filter.next(&mut self.reads, &mut f)?.then_some(f))
            }
        }
    }

    fn prepare(&mut self, fragment: &mut Fragment) {
        self.tag.clip(&mut fragment.left);
        if self.trim_quality {
            for read in std::iter::once(&mut fragment.left).chain(&mut fragment.right) {
                let clipped = trim_quality_tail(read);
                self.clipped_reads += u64::from(clipped != 0);
                self.clipped_bases += clipped as u64;
            }
        }
    }

    fn batches(
        &mut self,
        sample: Vec<Fragment>,
        size: usize,
        memory: MemoryLimit,
        pack_qualities: Option<bool>,
    ) -> impl FnMut() -> Result<Option<Batch>> + '_ {
        debug_assert!(self.first.is_none());
        let mut sample = sample.into_iter();
        move || {
            let batch = self.next_batch(&mut sample, size, memory, pack_qualities)?;
            if batch.is_none() {
                self.filter.stats.log("quant");
            }
            Ok(batch)
        }
    }

    fn next_batch(
        &mut self,
        sample: &mut std::vec::IntoIter<Fragment>,
        size: usize,
        memory: MemoryLimit,
        pack_qualities: Option<bool>,
    ) -> Result<Option<Batch>> {
        // Prepared seeds scale with bases, not just record count. End a
        // budgeted batch at a whole fragment, including both mates.
        let base_limit = memory.bytes().map_or(usize::MAX, |_| size * 256);
        let mut records = Batch::default();
        let mut bases = 0usize;
        // Keep reusable FASTQ buffers local to this batch. Sampled
        // fragments have already passed through prepare.
        let mut record = Fragment::default();
        for _ in 0..size {
            if let Some(prepared) = sample.next() {
                record = prepared;
                // Release the sample's array of up to 65,536 fragments
                // before building the rest of the graph or mapping.
                if sample.len() == 0 {
                    *sample = Default::default();
                }
            } else {
                if !self
                    .filter
                    .next(&mut self.reads, &mut record)
                    .context("reading RNA fragments")?
                {
                    break;
                }
                self.prepare(&mut record);
            }
            bases += record.left.seq.len() + record.right.as_ref().map_or(0, |r| r.seq.len());
            if bases >= base_limit {
                // Never grow the packed buffer for an oversized fragment.
                records.direct.push(compact(record));
                break;
            }
            if let Some(keep) = pack_qualities {
                records.pack(&record, keep);
            } else {
                records.direct.push(compact(std::mem::take(&mut record)));
            }
        }
        Ok((records.len() != 0).then_some(records))
    }
}

impl Sampling for Input {
    fn paired(&self) -> bool {
        // The quality probe may have read ahead or discarded pairs.
        self.first.as_ref().is_some_and(|f| f.right.is_some())
    }

    fn next_for_sample(&mut self) -> Result<Option<Fragment>> {
        self.next()
    }

    fn prepare_prefix(&mut self, fragments: &mut [Fragment], first_new: usize) {
        // Detect on retained reads before legacy quality clipping.
        // InlineTag rejects paired samples, including mixed archives.
        if first_new == 0 {
            self.tag = InlineTag::detect(fragments).unwrap_or_default();
        }
        for fragment in &mut fragments[first_new..] {
            self.prepare(fragment);
        }
    }
}

fn initial_limit(paired: bool, adaptive: bool) -> usize {
    if !paired {
        inline::SAMPLE
    } else if adaptive {
        8192
    } else {
        overlap::SAMPLE_PAIRS
    }
}

trait Sampling {
    fn paired(&self) -> bool;
    fn next_for_sample(&mut self) -> Result<Option<Fragment>>;
    fn prepare_prefix(&mut self, _fragments: &mut [Fragment], _first_new: usize) {}

    /// Grow the prefix when repeated contexts are scarce or the disagreement
    /// rate is borderline. Bound both bases and record count.
    fn sample(&mut self, adaptive: bool) -> Result<(Vec<Fragment>, Sample)> {
        const MAX_BASES: usize = 4_000_000;
        const MAX_READS: usize = 65_536;
        let paired = self.paired();
        let mut limit = initial_limit(paired, adaptive);
        let max_fragments = if paired { MAX_READS / 2 } else { MAX_READS };
        let mut fragments = Vec::new();
        let mut bases = 0;
        let mut estimate = Sample::default();
        loop {
            let first_new = fragments.len();
            while fragments.len() < limit && (fragments.len() < 256 || bases < MAX_BASES) {
                let Some(fragment) = self.next_for_sample()? else {
                    break;
                };
                bases +=
                    fragment.left.seq.len() + fragment.right.as_ref().map_or(0, |r| r.seq.len());
                fragments.push(compact(fragment));
            }
            self.prepare_prefix(&mut fragments, first_new);
            if !adaptive || fragments.len() == estimate.fragments {
                break;
            }
            estimate = Sample::measure(&fragments);
            if estimate.settled()
                || fragments.len() < limit
                || bases >= MAX_BASES
                || limit >= max_fragments
            {
                break;
            }
            limit *= 2;
        }
        Ok((fragments, estimate))
    }
}

struct SampledLibrary {
    input: Input,
    prefix: std::vec::IntoIter<Fragment>,
    pairs: Arc<overlap::Sample>,
    sampled: usize,
}

impl SampledLibrary {
    fn new(input: Input, prefix: Vec<Fragment>, pairs: overlap::Sample) -> Self {
        Self {
            input,
            prefix: prefix.into_iter(),
            pairs: Arc::new(pairs),
            sampled: 0,
        }
    }
}

// A joint correction sample can span several small libraries. Only the
// last one can still be reading. A batch always belongs to one library,
// even when several policies are in flight on preparation workers.
struct Libraries<'a> {
    library: Library<'a>,
    remaining: std::vec::IntoIter<Reads>,
    ready: VecDeque<SampledLibrary>,
    detect_tags: bool,
    memory: MemoryLimit,
    totals: InputStats,
    replay: Option<Reads>,
}

impl Sampling for Libraries<'_> {
    fn paired(&self) -> bool {
        self.ready.front().unwrap().input.reads.counts.pairs != 0
    }

    fn next_for_sample(&mut self) -> Result<Option<Fragment>> {
        loop {
            let lib = self.ready.back_mut().unwrap();
            if let Some(f) = lib.prefix.next() {
                lib.sampled += 1;
                return Ok(Some(f));
            }
            if let Some(mut f) = lib.input.next()? {
                lib.input.prepare(&mut f);
                lib.sampled += 1;
                return Ok(Some(f));
            }
            if !self.open_next()? {
                return Ok(None);
            }
        }
    }
}

impl Libraries<'_> {
    fn open_next(&mut self) -> Result<bool> {
        let Some(reads) = self.remaining.next() else {
            return Ok(false);
        };
        let pass = Pass {
            limit: None,
            replay: Some(reads),
        };
        let mut input = Input::open(self.library, false, pass, false)?;
        let (prefix, _) = input.sample(true)?;
        let pairs = pair_policy(&prefix, true, self.detect_tags);
        self.ready
            .push_back(SampledLibrary::new(input, prefix, pairs));
        self.memory.check("library sampling")?;
        Ok(true)
    }

    fn joint_sample(&mut self, config: &crate::Config) -> Result<(Sample, usize)> {
        // Apply the ordinary bounded k and correction sampling rules to
        // already prepared fragments. Move the prefix back in plan order
        // without cloning sequences or reopening a producer.
        let (prefix, estimate) = self.sample(true)?;
        let k = graph_k(config, &prefix, &estimate);
        let mut prefix = prefix.into_iter();
        for lib in &mut self.ready {
            let local = std::mem::take(&mut lib.prefix);
            lib.prefix = prefix
                .by_ref()
                .take(lib.sampled)
                .chain(local)
                .collect::<Vec<_>>()
                .into_iter();
        }
        debug_assert!(prefix.next().is_none());
        Ok((estimate, k))
    }

    fn next_batch(
        &mut self,
        threads: usize,
        size: usize,
    ) -> Result<Option<(Batch, Arc<overlap::Sample>)>> {
        let pack = Source::Reads.workers(threads) != 0 || self.memory.bytes().is_none();
        loop {
            if self.ready.is_empty() && !self.open_next()? {
                return Ok(None);
            }
            let lib = self.ready.front_mut().unwrap();
            let handoff = pack.then(|| lib.pairs.mode() != overlap::Mode::Separate);
            if let Some(batch) =
                lib.input
                    .next_batch(&mut lib.prefix, size, self.memory, handoff)?
            {
                return Ok(Some((batch, Arc::clone(&lib.pairs))));
            }
            let lib = self.ready.pop_front().unwrap();
            self.replay = self.totals.finish_input(lib.input)?;
            let total = &mut self.totals.overlap;
            total.pairs += lib.pairs.pairs;
            total.hits += lib.pairs.hits;
            total.bases += lib.pairs.bases;
            total.errors += lib.pairs.errors;
            total.adapter_pairs += lib.pairs.adapter_pairs;
        }
    }

    fn finish(self, stats: &mut InputStats) -> Option<Reads> {
        stats.counts = self.totals.counts;
        stats.trim = self.totals.trim;
        stats.inline_clipped_bases = self.totals.inline_clipped_bases;
        stats.quality_clipped_reads = self.totals.quality_clipped_reads;
        stats.quality_clipped_bases = self.totals.quality_clipped_bases;
        stats.bases += self.totals.bases;
        stats.overlap = self.totals.overlap;
        self.replay
    }
}

fn automatic_k(sample: &[Fragment], correct: bool) -> usize {
    if sample.is_empty() {
        return 15;
    }
    let mut lengths = sample
        .iter()
        .take(256)
        .map(|f| f.left.seq.len())
        .collect::<Vec<_>>();
    let middle = lengths.len() / 2;
    let median = *lengths.select_nth_unstable(middle).1;
    // A quarter of a short read gives too many repeat collisions. Increase
    // the floor gradually from 17 at 40 bases to 23 at 70. Corrected reads
    // can support slightly longer exact matches.
    let cap = if correct { 25 } else { 23 };
    let floor = (median / 5 + 9).min(cap);
    (floor.max(median / 4) | 1).clamp(15, 31)
}

fn correct_reads(config: &crate::Config, estimate: &Sample) -> bool {
    match config.correction {
        Correction::Auto => estimate.noisy(),
        Correction::On => true,
        Correction::Off => false,
    }
}

fn graph_k(config: &crate::Config, sample: &[Fragment], estimate: &Sample) -> usize {
    if config.k == 0 {
        automatic_k(sample, correct_reads(config, estimate))
    } else {
        config.k
    }
}

// Terminal poly(A) and reverse-strand poly(T) runs connect otherwise unrelated
// molecules. Keep a short anchor at the start of a tail. Leave internal runs
// untouched, including those spanning the interior of a long fragment.
fn tail_range(seq: &[u8]) -> std::ops::Range<usize> {
    const RUN: usize = 13;
    const FLANK: usize = 16;
    fn runs(flank: &[u8], base: u8) -> impl DoubleEndedIterator<Item = usize> + '_ {
        // Starts 0..=9 cover bases 9..13. Later starts through 16
        // cover the first four bases of the last possible window.
        const PROBE: usize = 4;
        const _: () = assert!(FLANK <= 2 * (RUN - PROBE) + 1);
        let possible = flank.len().checked_sub(RUN).is_some_and(|last| {
            let word = [base; PROBE];
            (flank[RUN - PROBE..RUN] == word) | (flank[last..last + PROBE] == word)
        });
        let scan = if possible { flank } else { &[] };
        scan.windows(RUN)
            .enumerate()
            .filter_map(move |(i, w)| (w == [base; RUN]).then_some(i))
    }

    let head = seq.len().min(RUN + FLANK);
    let tail = seq.len() - head;
    let end = runs(&seq[tail..], b'A')
        .next()
        .map_or(seq.len(), |p| tail + p + 3);
    let start = runs(&seq[..head.min(end)], b'T')
        .next_back()
        .map_or(0, |p| p + RUN - 3);
    start..end
}

#[cfg(test)]
pub(crate) fn load_from(
    config: &crate::Config,
    library: Library<'_>,
    threads: usize,
    memory: MemoryLimit,
    limit: Option<ReadLimit>,
    streams: Vec<Reads>,
    reuse_merged: bool,
) -> Result<(Graph, Fragments, InputStats, Option<QuantReplay>)> {
    load(
        config,
        library,
        threads,
        memory,
        AssemblyPass {
            limit,
            streams,
            trim: Trim::Off,
        },
        reuse_merged,
    )
}

pub(crate) fn load(
    config: &crate::Config,
    library: Library<'_>,
    threads: usize,
    memory: MemoryLimit,
    pass: AssemblyPass,
    reuse_merged: bool,
) -> Result<(Graph, Fragments, InputStats, Option<QuantReplay>)> {
    let AssemblyPass {
        limit,
        streams,
        trim,
    } = pass;
    let quant = config.quant_out.is_some() || config.representative_quant.is_some();
    let record = quant
        && std::iter::once(library.left)
            .chain(library.right)
            .any(|p| p == Path::new("-") || !p.is_file());
    let stream = !streams.is_empty();
    let multiple_libraries = streams.len() > 1;
    let mut remaining = streams.into_iter();
    let (replay, check) = if reuse_merged
        && quant
        && !record
        && !stream
        && memory.bytes().is_none()
        && !cfg!(feature = "short-study")
        && config.fragment_storage != crate::FragmentStorage::Disk
        && config.correction != Correction::Off
        && mapping::eligible(library, limit)
    {
        let (reads, check) =
            Reads::fingerprinted_gzip(library.left, library.right, library.interleaved)?;
        (Some(reads), Some(check))
    } else {
        (remaining.next(), None)
    };
    let mut input = Input::open_with_trim(
        library,
        config.trim_quality,
        Pass { limit, replay },
        record,
        trim,
    )?;
    let mut replay;
    // A mixed stream may need a longer prefix to see the same pairs as
    // quantification, even when substitution correction is forced on or off.
    let (sample, estimate) = input.sample(stream || config.correction == Correction::Auto)?;
    // Sample replay must use the same boundaries even if assembly later
    // corrects substitutions. Standalone correction still trims afterwards.
    let clip_tails = stream || !correct_reads(config, &estimate);
    let detect_tags = config.organism == crate::Organism::Eukaryote && !config.keep_short_fragments;
    let pairs = pair_policy(&sample, clip_tails, detect_tags);
    let mut inputs = Libraries {
        library,
        remaining,
        ready: VecDeque::from([SampledLibrary::new(input, sample, pairs)]),
        detect_tags,
        memory,
        totals: InputStats::default(),
        replay: None,
    };
    // When the first library filled and settled the first sampling round,
    // the joint sampler would inspect exactly the same prepared fragments.
    // Preparation can only shorten them, so its base limit cannot stop it
    // earlier. A partial round may still need reads from the next library.
    let complete = estimate.fragments == initial_limit(inputs.paired(), true) && estimate.settled();
    let (estimate, k) = if multiple_libraries && !complete {
        inputs.joint_sample(config)?
    } else {
        let k = graph_k(config, inputs.ready[0].prefix.as_slice(), &estimate);
        (estimate, k)
    };
    let mut stats = InputStats {
        correction: correct_reads(config, &estimate),
        sample: estimate,
        multiple_libraries,
        ..InputStats::default()
    };
    memory.check("sampling")?;
    let (threads, size) = memory.plan(threads)?;
    stats.input_threads = threads;
    stats.batch_size = size;
    let mut builder = Builder::new(k);
    builder.budget(memory, library.scratch);
    if memory.bytes().is_some() {
        builder.fragments.limit_buffers(memory.available()?);
    }
    let storage = match config.fragment_storage {
        crate::FragmentStorage::Auto if memory.bytes().is_some() => crate::FragmentStorage::Disk,
        mode => mode,
    };
    builder
        .fragments
        .configure_storage(storage, config.scratch_dir.as_deref())?;
    let pool = PreparedPool::new(memory);
    if stats.correction {
        // Keep merged bases and read boundaries only. This avoids reopening
        // the input, decompressing it twice or retaining names and qualities.
        // Keep one slot each for input, merging, and dispatch. Further
        // workers update disjoint tables while batches arrive in order.
        let count_workers = if memory.bytes().is_some() {
            0
        } else {
            threads.saturating_sub(3).min(4)
        };
        let mut runs = None;
        // The finished spectrum must coexist with the replay workers
        // and graph. Reserve extra room for those on small budgets.
        let free = memory.available()?;
        let table_budget = (free / 3)
            .min(free.saturating_sub(16 << 20) / 2)
            .max(free / 6)
            .max(256 << 10);
        let mut stored = Replay::new(
            memory.bytes().is_some() && storage == crate::FragmentStorage::Disk,
            config.scratch_dir.as_deref(),
        )?;
        let mut counter =
            Counter::for_replay(memory, table_budget).populate(count_workers, |counter| {
                pipeline(
                    Source::Reads,
                    || inputs.next_batch(threads, size),
                    |(records, pairs), worker| store(records, worker, &pairs),
                    |(batch, counts)| {
                        stats.add(counts);
                        batch.count(counter);
                        if counter.needs_spill(memory, table_budget)? {
                            if runs.is_none() {
                                runs = Some(counter.start_spill(library.scratch)?);
                            }
                            counter.spill(runs.as_mut().unwrap())?;
                        }
                        memory.check("correction spectrum")?;
                        stored.push(batch)
                    },
                    threads - count_workers,
                )
            })?;
        // Close input handles and release VDB/decompression buffers
        // before replay allocates the graph.
        replay = inputs.finish(&mut stats).map(QuantReplay::from);
        let keep = check.is_some() && stored.fits(mapping::MAX_REPLAY);
        let mut retained = Vec::with_capacity(if keep { stored.batches() } else { 0 });
        let spectrum = if let Some(mut runs) = runs {
            counter.spill(&mut runs)?;
            drop(counter);
            stats.spectrum_scratch_bytes = runs.written();
            Spectrum::merge(runs, library.scratch, memory)?
        } else {
            builder.reserve_replay(counter.replay_slots());
            counter.finish()
        };
        let lookup = spectrum.lookup();
        stats.correction_scratch_bytes = stored.rewind()?;
        let (threads, _) = memory.plan(threads)?;
        builder.write(threads, &pool, |threads, consume| {
            pipeline(
                Source::Stored,
                || stored.next(),
                |batch, worker| {
                    let (prepared, counts) =
                        batch.prepare(worker, &lookup, k, pool.take(), !clip_tails);
                    (prepared, counts, keep.then_some(batch))
                },
                |(prepared, counts, batch)| {
                    if let Some(batch) = batch {
                        retained.push(batch);
                    }
                    stats.add(counts);
                    spectrum.check()?;
                    consume(prepared)
                },
                threads,
            )
        })?;
        if let Some(check) = check.filter(|_| keep) {
            replay = Some(QuantReplay::Merged(
                check,
                retained,
                stats.counts.singles + stats.counts.pairs,
            ));
        }
    } else {
        drop(check);
        #[cfg(target_os = "macos")]
        if memory.bytes().is_none() && Source::Reads.workers(threads) != 0 {
            builder.reserve_handoff();
        }
        builder.write(threads, &pool, |threads, consume| {
            pipeline(
                Source::Reads,
                || inputs.next_batch(threads, size),
                |(records, pairs), overlap| {
                    let mut prepared = pool.take();
                    let counts = merge(records, overlap, &pairs, |seq, last| {
                        prepare_read(&mut prepared, seq, k, last)
                    });
                    (prepared, counts)
                },
                |(prepared, counts)| {
                    stats.add(counts);
                    consume(prepared)
                },
                threads,
            )
        })?;
        replay = inputs.finish(&mut stats).map(QuantReplay::from);
    }
    drop(pool);
    stats.graph_scratch_bytes = builder.scratch_bytes();

    let (graph, fragments) = builder.try_finish()?;
    Ok((graph, fragments, stats, replay))
}

impl InputStats {
    fn finish_input(&mut self, input: Input) -> Result<Option<Reads>> {
        self.counts.pairs += input.reads.counts.pairs;
        self.counts.singles += input.reads.counts.singles;
        self.counts.excluded += input.reads.counts.excluded;
        self.inline_clipped_bases += input.tag.clipped;
        self.quality_clipped_reads += input.clipped_reads;
        self.quality_clipped_bases += input.clipped_bases;
        self.bases += input.tag.clipped + input.clipped_bases;
        // Only standalone file input uses this filter. Sample libraries
        // arrive preprocessed, with their own per-run QC reports.
        if input.filter.stats.mode != Trim::Off {
            input.filter.stats.log("assemble");
            self.trim = Some(input.filter.stats);
        }
        input.reads.into_replay()
    }

    fn add(&mut self, input: Self) {
        self.records += input.records;
        self.bases += input.bases;
        self.merged += input.merged;
        self.adapter_clipped_pairs += input.adapter_clipped_pairs;
        self.adapter_clipped_bases += input.adapter_clipped_bases;
        self.corrected_bases += input.corrected_bases;
        self.corrected_reads += input.corrected_reads;
    }
}

fn prepare_read(prepared: &mut Prepared, seq: &[u8], k: usize, last: bool) {
    if let Some(bytes) = stored::pack_short(seq) {
        prepared.push_packed(&bytes, seq, k, last);
    } else {
        prepared.push(seq, k, last);
    }
}

fn store(records: Batch, overlap: &mut Overlap, pairs: &overlap::Sample) -> (Stored, InputStats) {
    let mut batch = Stored::default();
    let counts = merge(records, overlap, pairs, |seq, last| batch.push(seq, last));
    (batch, counts)
}

impl Stored {
    fn prepare(
        &self,
        worker: &mut Corrector,
        lookup: &Lookup<'_>,
        k: usize,
        mut prepared: Prepared,
        trim_after_correction: bool,
    ) -> (Prepared, InputStats) {
        let mut counts = InputStats::default();
        let mut support = correct::SupportCheck::default();
        worker.prefetch(self, lookup.spectrum);
        self.visit_with_packed(|seq, last, packed| {
            let mut original = packed;
            let n = worker.apply_checked(seq, lookup, packed, &mut support);
            if n != 0 {
                counts.corrected_bases += n as u64;
                counts.corrected_reads += 1;
                original = None;
            }
            let range = if trim_after_correction {
                tail_range(seq)
            } else {
                0..seq.len()
            };
            // A right clip only shortens the scan. Edits or a shifted
            // start require scanning the corrected, clipped sequence.
            if let Some(bytes) = original.filter(|_| range.start == 0) {
                prepared.push_packed(bytes, &seq[range], k, last);
            } else {
                prepare_read(&mut prepared, &seq[range], k, last);
            }
        });
        (prepared, counts)
    }
}

#[derive(Clone, Copy)]
enum Source {
    Reads,
    Stored,
    Mapping,
}

impl Source {
    fn workers(self, threads: usize) -> usize {
        // Reserve the caller and, unless mapping, the ordered writer.
        let reserved = if matches!(self, Self::Mapping) { 1 } else { 2 };
        threads.saturating_sub(reserved)
    }
}

/// A reader, optional preparation workers and an ordered consumer.
/// Each queue holds one batch. Dispatch and collect in the same round-robin
/// order so vertex IDs, tie breaks and output order never depend on timing.
fn pipeline<I: Send, O: Send, State: Default>(
    source: Source,
    mut batch: impl FnMut() -> Result<Option<I>>,
    prepare: impl Fn(I, &mut State) -> O + Sync,
    mut consume: impl FnMut(O) -> Result<()> + Send,
    threads: usize,
) -> Result<()> {
    if threads == 1 {
        let mut state = State::default();
        while let Some(records) = batch()? {
            consume(prepare(records, &mut state))?;
        }
        return Ok(());
    }
    let prepare = &prepare;
    std::thread::scope(|scope| {
        let mapping = matches!(source, Source::Mapping);
        let workers = source.workers(threads);
        // Replaying the stored batches needs no dedicated I/O thread.
        // Give the caller the last preparation slot in each round.
        let local = workers == 0 || matches!(source, Source::Stored);
        let (mut outputs, results): (Vec<_>, Vec<_>) = (0..workers + usize::from(local))
            .map(|_| sync_channel(1))
            .unzip();
        let local = local.then(|| outputs.pop().unwrap());
        let mut jobs = Vec::with_capacity(workers);
        for send in outputs {
            let (job, tasks) = sync_channel(1);
            jobs.push(job);
            std::thread::Builder::new().spawn_scoped(scope, move || {
                let mut state = State::default();
                for records in tasks {
                    if send.send(prepare(records, &mut state)).is_err() {
                        break;
                    }
                }
            })?;
        }
        if mapping {
            // Mapping's cheap reduction fits on the reader, leaving one
            // more thread for placement. Dispatch a second batch to each
            // worker before waiting for its first, then drain in order.
            let mut pending = 0;
            let mut receive = results.iter().cycle();
            for send in jobs.iter().cycle() {
                let Some(records) = batch()? else { break };
                send.send(records).expect("mapping worker disconnected");
                if pending == workers {
                    consume(receive.next().unwrap().recv()?)?;
                } else {
                    pending += 1;
                }
            }
            for receiver in receive.take(pending) {
                consume(receiver.recv()?)?;
            }
            return Ok(());
        }
        let writer = std::thread::Builder::new().spawn_scoped(scope, move || -> Result<()> {
            for receiver in results.iter().cycle() {
                let Ok(ready) = receiver.recv() else { break };
                consume(ready)?;
            }
            Ok(())
        })?;
        {
            let mut state = State::default();
            'dispatch: loop {
                for send in &jobs {
                    let Some(records) = batch()? else {
                        break 'dispatch;
                    };
                    if send.send(records).is_err() {
                        break 'dispatch;
                    }
                }
                if let Some(send) = &local {
                    let Some(records) = batch()? else { break };
                    if send.send(prepare(records, &mut state)).is_err() {
                        break;
                    }
                }
            }
        }
        drop((jobs, local));
        // Dropping the senders lets the writer drain the last partial round.
        // A disconnected consumer reports its original graph error here.
        writer.join().expect("graph writer panicked")
    })
}

fn merge(
    records: Batch,
    overlap: &mut Overlap,
    pairs: &overlap::Sample,
    mut observe: impl FnMut(&[u8], bool),
) -> InputStats {
    merge_fragments(records, overlap, pairs, |left, right, _| {
        observe(left.seq, right.is_none());
        if let Some(right) = right {
            observe(right.seq, true);
        }
    })
}

fn merge_fragments(
    records: Batch,
    overlap: &mut Overlap,
    pairs: &overlap::Sample,
    mut observe: impl FnMut(Read<'_>, Option<Read<'_>>, bool),
) -> InputStats {
    let mut stats = InputStats::default();
    let mode = pairs.mode();
    let mut observe = |left: Read<'_>, right: Option<Read<'_>>, paired| {
        observe(
            left.terminal(pairs),
            right.map(|r| r.terminal(pairs)),
            paired,
        )
    };
    records.visit(|left, right| {
        let paired = right.is_some();
        stats.records += 1;
        stats.bases += left.seq.len() as u64;
        if let Some(b) = right {
            stats.records += 1;
            stats.bases += b.seq.len() as u64;
            b.reverse_complement_in_place();
            if overlap.merge(left, b, mode) {
                stats.merged += 1;
                // Consensus can fill in missing mate scores. Do not interpret
                // these synthetic scores as measured placement evidence.
                if b.qual.is_none() {
                    left.qual = None;
                }
            } else if let Some(n) = pairs.adapter_insert(&left.seq, &b.seq) {
                // The two 5' ends delimit the insert. The right mate is
                // already reversed. Preserve both observations and their
                // common fragment boundary in the absence of a valid merge.
                let end = n.min(left.seq.len());
                let start = b.seq.len().saturating_sub(n);
                stats.adapter_clipped_pairs += 1;
                stats.adapter_clipped_bases += (left.seq.len() - end + start) as u64;
                if n > 0 {
                    observe(
                        Read::slice(left, 0..end),
                        Some(Read::slice(b, start..b.seq.len())),
                        paired,
                    );
                }
                return;
            } else {
                observe(
                    Read::slice(left, 0..left.seq.len()),
                    Some(Read::slice(b, 0..b.seq.len())),
                    paired,
                );
                return;
            }
        }
        observe(Read::slice(left, 0..left.seq.len()), None, paired);
    });
    stats
}

#[cfg(test)]
mod tests {
    use super::*;
    use anyhow::ensure;

    #[test]
    fn packed_preparation_matches_plain_seeds_and_overhangs() {
        let mut state = 17_u64;
        let mut seq: Vec<_> = (0..=512)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"AcGuTgCa"[(state >> 61) as usize]
            })
            .collect();
        for k in [15, 25, 31] {
            let mut actual = Prepared::default();
            let mut expected = Prepared::default();
            // A right clip can end inside a byte and leave entire trailing
            // bytes from the original read. Neither belongs to its tail.
            let bytes = stored::pack_short(&seq[..512]).unwrap();
            for n in k - 1..=k + 64 {
                actual.push_packed(&bytes, &seq[..n], k, true);
                expected.push(&seq[..n], k, true);
                assert_eq!(actual, expected, "clipped k={k} n={n}");
            }
            for n in [
                0, 15, 31, 47, 48, 49, 63, 64, 65, 101, 150, 255, 300, 511, 512, 513,
            ] {
                prepare_read(&mut actual, &seq[..n], k, false);
                expected.push(&seq[..n], k, false);
                if n > 0 {
                    let saved = seq[n - 1];
                    seq[n - 1] = b'N';
                    prepare_read(&mut actual, &seq[..n], k, true);
                    expected.push(&seq[..n], k, true);
                    seq[n - 1] = saved;
                }
                assert_eq!(actual, expected, "k={k} n={n}");
            }
        }
    }

    #[test]
    fn quality_tail_stops_at_the_first_passing_window_and_never_discards() {
        for (len, quality, removed) in [
            (25, None, 0),
            (8, Some(vec![b'!'; 8]), 0),
            (25, Some(vec![b'!'; 25]), 10),
            (25, Some(vec![b'5'; 25]), 0),
            (25, Some([vec![b'I'; 21], vec![b'!'; 4]].concat()), 2),
        ] {
            let mut read = Record {
                id: String::new(),
                seq: vec![b'G'; len],
                qual: quality,
            };
            assert_eq!(trim_quality_tail(&mut read), removed);
            assert_eq!(read.seq.len(), len - removed);
            if let Some(q) = read.qual {
                assert_eq!(q.len(), read.seq.len());
            }
        }
    }

    fn reads(n: usize) -> Vec<Fragment> {
        (0..n)
            .map(|_| Fragment {
                left: Record {
                    id: String::from("read"),
                    seq: b"ACGT".to_vec(),
                    qual: None,
                },
                right: None,
            })
            .collect()
    }

    #[test]
    fn budgeted_batches_bound_bases_without_losing_a_mate_or_sample_boundary() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let left = dir.path().join("l.fa");
        let right = dir.path().join("r.fa");
        let data: String = (0..5)
            .map(|i| format!(">r{i}\n{}\n", "ACGT".repeat(75)))
            .collect();
        std::fs::write(&left, &data)?;
        std::fs::write(&right, &data)?;
        for (memory, expected) in [
            (MemoryLimit::default(), vec![4, 1]),
            ("1G".parse().unwrap(), vec![2, 2, 1]),
        ] {
            let mut input = Input::open(
                Library::new(&left, Some(&right)),
                false,
                Pass::default(),
                false,
            )?;
            let sample = vec![input.next()?.unwrap()];
            let mut next = input.batches(sample, 4, memory, None);
            let mut batches = Vec::new();
            let mut i = 0;
            while let Some(batch) = next()? {
                assert!(batch.lengths.is_empty(), "expected original records");
                let batch = batch.direct;
                batches.push(batch.len());
                for f in batch {
                    assert_eq!(f.left.id, format!("r{i}"));
                    assert_eq!(f.right.unwrap().id, f.left.id);
                    i += 1;
                }
            }
            assert_eq!(batches, expected);
        }
        Ok(())
    }

    #[test]
    fn oversized_pair_follows_packed_reads_without_growing_the_buffer() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("pairs.fq");
        let mut data = String::new();
        for (i, n) in [32, 1200, 48].into_iter().enumerate() {
            for mate in [1, 2] {
                let seq = if mate == 1 { "a" } else { "c" }.repeat(n);
                data.push_str(&format!("@{i}/{mate}\n{seq}\n+\n{}\n", "I".repeat(n)));
            }
        }
        std::fs::write(&path, data)?;
        let mut library = Library::new(&path, None);
        library.interleaved = true;
        let mut input = Input::open(library, false, Pass::default(), false)?;
        let sample = vec![input.next()?.unwrap()];
        let mut next = input.batches(sample, 3, "1G".parse().unwrap(), Some(false));
        let first = next()?.unwrap();
        assert_eq!(first.bytes.len(), 64);
        assert_eq!(first.len(), 2);
        let mut lengths = Vec::new();
        let mut check = |left: &mut Record, right: Option<&mut Record>| {
            let right = right.unwrap();
            let n = left.seq.len();
            assert_eq!(left.seq, vec![b'A'; n]);
            assert_eq!(right.seq, vec![b'C'; n]);
            lengths.push(n);
        };
        first.visit(&mut check);
        next()?.unwrap().visit(check);
        assert_eq!(lengths, [32, 1200, 48]);
        assert!(next()?.is_none());
        Ok(())
    }

    #[test]
    fn automatic_k_uses_the_median_and_scales_down_for_very_short_reads() {
        let mut sample = reads(3);
        sample[2].left.seq.resize(500, b'A');
        for (length, plain, corrected) in [
            (24, 15, 15),
            (40, 17, 17),
            (50, 19, 19),
            (60, 21, 21),
            (75, 23, 25),
            (101, 25, 25),
            (150, 31, 31),
        ] {
            sample[1].left.seq.resize(length, b'A');
            assert_eq!(automatic_k(&sample, false), plain, "length {length}");
            assert_eq!(automatic_k(&sample, true), corrected, "length {length}");
        }
    }

    #[test]
    fn heavily_clipped_pairs_use_the_same_sample_as_manual_clipping() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let insert = "ACGT".repeat(15);
        let raw = format!("{insert}AGATCGGAAGAGC{}", "T".repeat(951));
        // Both mates together exceed the sampling base limit before clipping.
        let open = |seq: &str, trim| {
            let path = dir.path().join("reads.fq");
            let record = format!("@pair\n{seq}\n+\n{}\n", "I".repeat(seq.len()));
            std::fs::write(&path, record.repeat(2050))?;
            Input::open_with_trim(
                Library::new(&path, Some(&path)),
                false,
                Pass::default(),
                false,
                trim,
            )
        };
        let (sample, _) = open(&raw, Trim::Auto)?.sample(true)?;
        let (manual, _) = open(&insert, Trim::Off)?.sample(true)?;
        assert_eq!(sample.len(), 2050);
        assert_eq!(sample.len(), manual.len());
        let check = |f: &Fragment, expected: &Fragment| {
            assert_eq!(f.left, expected.left);
            assert_eq!(f.right, expected.right);
            for read in [&f.left, f.right.as_ref().unwrap()] {
                assert!(read.seq.capacity() <= 2 * insert.len());
                assert!(read.qual.as_ref().unwrap().capacity() <= 2 * insert.len());
            }
        };
        for (f, expected) in sample.iter().zip(&manual) {
            check(f, expected);
        }

        // Budgeted single-thread batches also retain unpacked fragments.
        let mut input = open(&raw, Trim::Auto)?;
        let first = input.next()?.unwrap();
        let batch = input.batches(vec![first], 32, "1G".parse().unwrap(), None)()?.unwrap();
        assert_eq!(batch.direct.len(), 32);
        for f in &batch.direct {
            check(f, &manual[0]);
        }
        Ok(())
    }

    #[test]
    fn uninformative_noise_samples_have_a_read_limit_and_preserve_the_next_record() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("tiny.fa");
        let mut data = ">tiny\nACGT\n".repeat(32_768);
        data.push_str(">middle\nACGT\n");
        data.push_str(&">tiny\nACGT\n".repeat(32_767));
        data.push_str(">end\nACGT\n");
        std::fs::write(&path, data).unwrap();
        for (paired, n, next) in [(true, 32_768, "middle"), (false, 65_536, "end")] {
            let mut input = Input::open(
                Library::new(&path, paired.then_some(path.as_path())),
                false,
                Pass::default(),
                false,
            )
            .unwrap();
            let (prefix, estimate) = input.sample(true).unwrap();
            assert_eq!(prefix.len(), n);
            assert_eq!(estimate.fragments, n);
            assert!(!estimate.settled());
            assert!(!estimate.noisy());
            assert_eq!(input.next().unwrap().unwrap().left.id, next);
        }
    }

    #[test]
    fn handoff_overwrites_merged_records_and_preserves_missing_mates_and_qualities() {
        let mut batch = Batch::default();
        let mut expected = Vec::new();
        for (i, n) in [85, 0, 13, 70_001, 1, 39].into_iter().enumerate() {
            let record = |len, quality: bool| Record {
                id: String::new(),
                seq: vec![b"ACNTUG"[i]; len],
                qual: quality.then(|| vec![b'!' + i as u8; len]),
            };
            let left = record(n, i % 2 == 0);
            let right = (i != 2).then(|| record(7 + i, i % 3 == 0));
            expected.push((left.clone(), right.clone()));
            batch.pack(&Fragment { left, right }, true);
        }
        let mut expected = expected.into_iter();
        batch.visit(|left, right| {
            let (a, b) = expected.next().unwrap();
            assert_eq!(*left, a);
            assert_eq!(right.as_deref(), b.as_ref());
            if let Some(right) = right {
                right.reverse_complement_in_place();
                left.seq.extend_from_slice(&right.seq);
                if let Some(q) = &mut left.qual {
                    q.resize(left.seq.len(), b'!');
                }
            }
        });
        assert!(expected.next().is_none());
    }

    #[test]
    fn handoff_drains_every_partial_round_after_a_slow_first_batch() -> Result<()> {
        let threads = 8;
        let workers = Source::Reads.workers(threads);
        for count in 2 * workers..3 * workers {
            let mut batches = (0..count).map(|i| {
                let mut batch = Batch::default();
                for f in reads(i + 1) {
                    batch.pack(&f, true);
                }
                batch
            });
            let (ready, wait) = sync_channel(1);
            let wait = std::sync::Mutex::new(wait);
            let mut seen = Vec::new();
            pipeline(
                Source::Reads,
                || Ok(batches.next()),
                |batch, worker| {
                    // Make the second worker finish preparation before the first starts.
                    let n = batch.len();
                    if n == 1 {
                        wait.lock()
                            .unwrap()
                            .recv_timeout(std::time::Duration::from_secs(10))
                            .unwrap();
                    }
                    let result = store(batch, worker, &overlap::Sample::default());
                    if n == 2 {
                        ready.send(()).unwrap();
                    }
                    result
                },
                |(_, stats)| {
                    seen.push(stats.records);
                    Ok(())
                },
                threads,
            )?;
            assert_eq!(seen, (1..=count as u64).collect::<Vec<_>>());
        }
        Ok(())
    }

    #[test]
    fn split_writer_drains_partial_rounds_and_preserves_io_errors() -> Result<()> {
        for source in [Source::Stored, Source::Reads] {
            for failure in [None, Some("reader"), Some("writer")] {
                let pool = PreparedPool::new(MemoryLimit::default());
                let mut builder = Builder::new(21);
                let tmp = tempfile::NamedTempFile::new()?;
                if failure == Some("writer") {
                    builder
                        .fragments
                        .fail_writes(std::fs::File::open(tmp.path())?);
                }
                let mut left = 57;
                let result = builder.write(8, &pool, |threads, consume| {
                    assert_eq!(threads, 7);
                    pipeline(
                        source,
                        || {
                            if left == 0 {
                                ensure!(failure != Some("reader"), "reader failed");
                                return Ok(None);
                            }
                            left -= 1;
                            Ok(Some(left))
                        },
                        |_, _: &mut ()| {
                            let mut batch = pool.take();
                            batch.push(&[b'A'; 64], 21, true);
                            batch
                        },
                        consume,
                        threads,
                    )
                });
                match failure {
                    Some("reader") => assert_eq!(result.unwrap_err().to_string(), "reader failed"),
                    Some("writer") => {
                        assert_eq!(result.unwrap_err().to_string(), "writing fragment starts");
                        assert!(left > 0);
                    }
                    _ => {
                        result?;
                        assert_eq!(builder.fragments.runs().count(), 57);
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn pipeline_preserves_order_including_partial_rounds() {
        for source in [Source::Reads, Source::Stored, Source::Mapping] {
            for threads in [1, 2, 3, 4, 7] {
                for count in [0, 1, 4, 5, 13] {
                    let mut input = (1..=count).map(reads);
                    let mut seen = Vec::new();
                    pipeline(
                        source,
                        || Ok(input.next()),
                        |records, worker| {
                            store(
                                Batch {
                                    direct: records,
                                    ..Batch::default()
                                },
                                worker,
                                &overlap::Sample::default(),
                            )
                        },
                        |(_, stats)| {
                            seen.push(stats.records);
                            Ok(())
                        },
                        threads,
                    )
                    .unwrap();
                    assert_eq!(seen, (1..=count as u64).collect::<Vec<_>>());
                }
            }
        }
    }

    #[test]
    fn pipeline_propagates_read_and_graph_errors_with_batches_in_flight() {
        for (source, handoff) in [
            (Source::Reads, false),
            (Source::Reads, true),
            (Source::Stored, false),
            (Source::Mapping, false),
        ] {
            for threads in [1, 2, 3, 5, 8] {
                let batch = || {
                    let mut batch = Batch::default();
                    if handoff {
                        for f in reads(3) {
                            batch.pack(&f, true);
                        }
                    } else {
                        batch.direct = reads(3);
                    }
                    batch
                };
                let mut left = 20;
                let error = pipeline(
                    source,
                    || {
                        ensure!(left > 0, "malformed record");
                        left -= 1;
                        Ok(Some(batch()))
                    },
                    |records, worker| store(records, worker, &overlap::Sample::default()),
                    |_| Ok(()),
                    threads,
                )
                .unwrap_err();
                assert_eq!(error.to_string(), "malformed record");
                let error = pipeline(
                    source,
                    || Ok(Some(batch())),
                    |records, worker| store(records, worker, &overlap::Sample::default()),
                    |_| anyhow::bail!("graph error"),
                    threads,
                )
                .unwrap_err();
                assert_eq!(error.to_string(), "graph error");
            }
        }
    }

    #[test]
    fn terminal_clipping_slices_reversed_mate_qualities_and_preserves_standalone_mapping() {
        let mut mate = Record {
            seq: b"TTTTTTTTTTTTTACGTCAAAAAAAAAAAAA".to_vec(),
            ..Record::default()
        };
        mate.qual = Some((0..mate.seq.len() as u8).map(|i| 33 + i).collect());
        mate.reverse_complement_in_place();
        let read = Read::slice(&mate, 0..mate.seq.len());
        let standalone = read.terminal(&pair_policy(&[], false, false));
        assert_eq!(standalone.seq, mate.seq);
        assert_eq!(standalone.qual, mate.qual.as_deref());
        let clipped = read.terminal(&pair_policy(&[], true, false));
        assert_eq!(clipped.seq, b"TTTGACGTAAA");
        assert_eq!(
            clipped.qual.unwrap(),
            &[53, 52, 51, 50, 49, 48, 47, 46, 45, 44, 43]
        );
    }

    #[test]
    fn terminal_runs_cover_every_start_in_short_and_full_flanks() {
        for len in 0..=62 {
            let mut seq = vec![b'C'; len];
            assert_eq!(tail_range(&seq), 0..len);
            for p in 0..=len.saturating_sub(13) {
                let run = p..(p + 13).min(len);
                let full = run.len() == 13;
                seq[run.clone()].fill(b'A');
                let end = if full && len - p <= 29 { p + 3 } else { len };
                assert_eq!(tail_range(&seq), 0..end, "A at {p} of {len}");
                seq[run.clone()].fill(b'T');
                let start = if full && p <= 16 { p + 10 } else { 0 };
                assert_eq!(tail_range(&seq), start..len, "T at {p} of {len}");
                seq[run].fill(b'C');
            }
        }
    }

    #[test]
    fn poly_a_clipping_respects_the_fragment_orientation_and_interior() {
        fn trim_tail(seq: &[u8]) -> &[u8] {
            &seq[tail_range(seq)]
        }
        assert_eq!(trim_tail(b"TTTTTTTTTTTTTAGCCGT"), b"TTTAGCCGT");
        assert_eq!(trim_tail(b"AGCCGTAAAAAAAAAAAAAC"), b"AGCCGTAAA");
        let inside = b"CTGACCAACAAAAAAAAAAAAACCTTGTTAACTCCTTTTGATAA";
        assert_eq!(trim_tail(inside), inside);
    }
}
