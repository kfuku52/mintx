//! One run at a time, including a bounded look-ahead retained for this pass.
use super::SampleDigest;
use anyhow::{ensure, Context, Result};
use mintx_io::{
    reads::{Fragment, Reads},
    Record,
};
use serde::{Deserialize, Serialize};
use std::{
    cell::RefCell,
    collections::{HashSet, VecDeque},
    fs,
    path::{Path, PathBuf},
    rc::Rc,
};

#[derive(Clone, Copy, Debug, clap::ValueEnum, Serialize, Deserialize, PartialEq)]
#[serde(rename_all = "lowercase")]
pub enum Trim {
    Auto,
    On,
    Off,
}

#[derive(Debug, Deserialize, Serialize)]
pub struct Manifest {
    sample: String,
    library_type: String,
    pub taxid: u32,
    #[serde(flatten)]
    libraries: Libraries,
}

// Serde also accepts positional arrays for structs. Require names in
// declarations, without losing duplicate keys by parsing through Value.
pub(crate) fn object<'de, D, T>(input: D) -> Result<T, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de>,
{
    use serde::de::{value::MapAccessDeserializer, MapAccess, Visitor};

    struct Object<T>(std::marker::PhantomData<T>);
    impl<'de, T: Deserialize<'de>> Visitor<'de> for Object<T> {
        type Value = T;

        fn expecting(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
            f.write_str("a JSON object")
        }

        fn visit_map<M: MapAccess<'de>>(self, map: M) -> Result<T, M::Error> {
            T::deserialize(MapAccessDeserializer::new(map))
        }
    }
    input.deserialize_map(Object(std::marker::PhantomData))
}

pub(crate) fn runs<'de, D, T>(input: D) -> Result<Vec<T>, D::Error>
where
    D: serde::Deserializer<'de>,
    T: Deserialize<'de>,
{
    #[derive(Deserialize)]
    #[serde(bound(deserialize = "T: Deserialize<'de>"))]
    struct Item<T>(#[serde(deserialize_with = "object")] T);

    Ok(Vec::<Item<T>>::deserialize(input)?
        .into_iter()
        .map(|item| item.0)
        .collect())
}

// The original short-only fields stay at the top level. New manifests
// declare each library explicitly under the shared sample and taxid.
#[derive(Debug, Deserialize, Serialize)]
#[serde(untagged, deny_unknown_fields)]
enum Libraries {
    Short(ShortLibrary),
    Long {
        #[serde(deserialize_with = "object")]
        long: LongLibrary,
    },
    Hybrid {
        #[serde(deserialize_with = "object")]
        short: ShortLibrary,
        #[serde(deserialize_with = "object")]
        long: LongLibrary,
    },
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ShortLibrary {
    pub(crate) library: String,
    pub(crate) layout: String,
    #[serde(deserialize_with = "runs")]
    pub runs: Vec<Run>,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct LongLibrary {
    library: String,
    pub platform: String,
    #[serde(deserialize_with = "runs")]
    pub runs: Vec<LongRun>,
}

#[derive(Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct LongRun {
    pub id: String,
    pub path: PathBuf,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Run {
    pub(crate) id: String,
    pub left: PathBuf,
    pub right: Option<PathBuf>,
    #[serde(default)]
    pub(crate) interleaved: bool,
}

pub(super) fn extension(path: &Path, ext: &str) -> bool {
    path.extension()
        .is_some_and(|s| s.eq_ignore_ascii_case(ext))
}

impl ShortLibrary {
    pub fn paired(&self) -> bool {
        self.layout == "PE"
    }
}

impl Manifest {
    pub fn short(&self) -> Option<&ShortLibrary> {
        match &self.libraries {
            Libraries::Short(short) | Libraries::Hybrid { short, .. } => Some(short),
            Libraries::Long { .. } => None,
        }
    }

    pub fn long(&self) -> Option<&LongLibrary> {
        match &self.libraries {
            Libraries::Long { long } | Libraries::Hybrid { long, .. } => Some(long),
            Libraries::Short(_) => None,
        }
    }

    pub fn needs_vdb(&self) -> bool {
        self.short()
            .is_some_and(|s| s.runs.iter().any(|r| mintx_io::reads::is_archive(&r.left)))
            || self.long().is_some_and(|l| {
                l.runs
                    .iter()
                    .any(|r| extension(&r.path, "sra") || extension(&r.path, "sralite"))
            })
    }

    pub fn load(path: &Path, trim: Trim, inputs: &mut super::state::Inputs) -> Result<Self> {
        let mut m: Self = serde_json::from_reader(fs::File::open(path)?).context(
            "expected a short library or long and optional short objects, with no extra fields",
        )?;
        ensure!(
            !m.sample.trim().is_empty() && m.taxid > 0,
            "expected a sample and a positive taxid"
        );
        ensure!(
            m.library_type == "bulk-rna",
            "unsupported library type: expected bulk-rna"
        );
        let (short, long) = match &mut m.libraries {
            Libraries::Short(short) => (Some(short), None),
            Libraries::Long { long } => (None, Some(long)),
            Libraries::Hybrid { short, long } => {
                ensure!(
                    short.library.trim() != long.library.trim(),
                    "duplicate library ID"
                );
                (Some(short), Some(long))
            }
        };
        let mut register = |id: &str, p: &mut PathBuf| -> Result<()> {
            super::require_local(p)
                .with_context(|| format!("expected a local file path for run {id}"))?;
            let name = super::state::utf8(p)?;
            let accession = name.split_at_checked(3).is_some_and(|(prefix, n)| {
                matches!(prefix.to_ascii_uppercase().as_str(), "SRR" | "DRR" | "ERR")
                    && !n.is_empty()
                    && n.bytes().all(|b| b.is_ascii_digit())
            });
            ensure!(
                !name.trim().is_empty() && name != "-" && !name.contains("://") && !accession,
                "expected a local file path for run {id}"
            );
            *p = path.parent().unwrap().join(&*p);
            inputs.add_read(p, id)
        };
        let mut ids = HashSet::new();
        let mut check_id = |id: &str| -> Result<()> {
            ensure!(!id.trim().is_empty(), "empty run ID");
            ensure!(ids.insert(id.to_owned()), "duplicate run ID {id}");
            Ok(())
        };
        if let Some(s) = short {
            ensure!(
                !s.library.trim().is_empty() && !s.runs.is_empty(),
                "expected a short library with runs"
            );
            ensure!(
                matches!(s.layout.as_str(), "SE" | "PE"),
                "layout must be SE or PE"
            );
            s.runs.sort_by(|a, b| a.id.cmp(&b.id));
            for run in &mut s.runs {
                check_id(&run.id)?;
                for p in std::iter::once(&mut run.left).chain(&mut run.right) {
                    ensure!(!extension(p, "bam"), "expected local FASTQ or SRA");
                    register(&run.id, p)?;
                }
                mintx_io::reads::validate_layout(&run.left, run.right.as_deref(), run.interleaved)?;
                mintx_io::reads::validate_trim_quality(&run.left, trim == Trim::On)?;
                ensure!(
                    mintx_io::reads::is_archive(&run.left)
                        || (s.layout == "PE") == (run.right.is_some() || run.interleaved),
                    "incompatible layout for run {}",
                    run.id
                );
            }
        }
        if let Some(l) = long {
            ensure!(
                !l.library.trim().is_empty() && !l.runs.is_empty(),
                "expected a long library with runs"
            );
            l.runs.sort_by(|a, b| a.id.cmp(&b.id));
            for run in &mut l.runs {
                check_id(&run.id)?;
                register(&run.id, &mut run.path)?;
            }
        }
        Ok(m)
    }
}

#[derive(Default, Serialize)]
struct Qc {
    reads: u64,
    bases: u64,
    acgtn: [u64; 5],
    reads_with_n: u64,
    short_lt_25: u64,
    min_length: Option<usize>,
    max_length: usize,
    low_q20_bases: u64,
    low_quality_tails: u64,
    adapter_reads: u64,
    poly_g_reads: u64,
    low_complexity_reads: u64,
}

pub(super) const ADAPTER: &[u8] = b"AGATCGGAAGAGC";
pub(super) const NEXTERA: &[u8] = b"CTGTCTCTTATAC";
pub(crate) fn adapter(seq: &[u8]) -> Option<usize> {
    let mut i = 0;
    // Test 16 possible starts together (16 + 10 - 1 bytes). Both
    // motifs have TC at 3..5 and equal bytes at 1/5 and 7/8.
    // A positive block still needs the exact, ordered overlap check.
    while let Some(block) = seq[i..].first_chunk::<25>() {
        let mut any = false;
        for j in 0..16 {
            any |= (block[j + 3] == b'T')
                & (block[j + 4] == b'C')
                & (block[j + 1] == block[j + 5])
                & (block[j + 7] == block[j + 8]);
        }
        if any {
            if let Some(offset) = adapter_block(&seq[i..]) {
                return Some(i + offset);
            }
        }
        i += 16;
    }
    adapter_block(&seq[i..]).map(|p| p + i)
}

fn adapter_block(seq: &[u8]) -> Option<usize> {
    // Compare a fixed-width seed before checking the variable 10–13
    // base overlap. Most positions fail on the first machine word.
    seq.windows(10).take(16).enumerate().find_map(|(i, seed)| {
        let word = u64::from_le_bytes(seed[..8].try_into().unwrap());
        if word != u64::from_le_bytes(*b"AGATCGGA") && word != u64::from_le_bytes(*b"CTGTCTCT") {
            return None;
        }
        let tail = &seq[i..(i + 13).min(seq.len())];
        (ADAPTER.starts_with(tail) || NEXTERA.starts_with(tail)).then_some(i)
    })
}

fn poly_g(seq: &[u8]) -> usize {
    let n = seq.iter().rev().take_while(|&&b| b == b'G').count();
    if n >= 10 {
        n
    } else {
        0
    }
}

fn poor(q: &[u8]) -> bool {
    q.len() >= 4 && q[q.len() - 4..].iter().map(|&v| u16::from(v)).sum::<u16>() < 4 * (33 + 20)
}

// Independent byte sums let the compiler vectorize comparisons. No
// partial count exceeds 16. Short QC puts every non-ACGT byte in bin 5.
pub(super) fn base_counts(seq: &[u8]) -> [u64; 5] {
    let (blocks, tail) = seq.as_chunks::<16>();
    let [mut a, mut c, mut g, mut t] = [0u64; 4];
    for block in blocks {
        let [mut na, mut nc, mut ng, mut nt] = [0u8; 4];
        for &b in block {
            na += u8::from(b == b'A');
            nc += u8::from(b == b'C');
            ng += u8::from(b == b'G');
            nt += u8::from(b == b'T');
        }
        a += u64::from(na);
        c += u64::from(nc);
        g += u64::from(ng);
        t += u64::from(nt);
    }
    for &b in tail {
        a += u64::from(b == b'A');
        c += u64::from(b == b'C');
        g += u64::from(b == b'G');
        t += u64::from(b == b'T');
    }
    [a, c, g, t, seq.len() as u64 - (a + c + g + t)]
}

pub(super) fn valid_phred(q: &[u8]) -> bool {
    q.iter().fold(true, |ok, &v| ok & (33..=126).contains(&v))
}

#[derive(Default)]
struct Observation {
    len: usize,
    counts: [u64; 5],
    clip: Option<usize>,
    poly_g: usize,
    low_q20: u64,
    poor_tail: bool,
}

impl Observation {
    fn measure(r: &Record) -> Self {
        let q = r.qual.as_deref().unwrap_or_default();
        let (blocks, tail) = q.as_chunks::<16>();
        let mut low_q20 = 0;
        for block in blocks {
            let mut count = 0u8;
            for &v in block {
                count += u8::from(v < 53);
            }
            low_q20 += u64::from(count);
        }
        low_q20 += tail.iter().filter(|&&v| v < 53).count() as u64;
        Self {
            len: r.seq.len(),
            counts: base_counts(&r.seq),
            clip: adapter(&r.seq),
            poly_g: poly_g(&r.seq),
            low_q20,
            poor_tail: poor(q),
        }
    }
}

impl Qc {
    fn add(&mut self, observation: &Observation) {
        let n = observation.len;
        self.reads += 1;
        self.bases += n as u64;
        self.short_lt_25 += u64::from(n < 25);
        self.min_length = Some(self.min_length.unwrap_or(n).min(n));
        self.max_length = self.max_length.max(n);
        let counts = observation.counts;
        self.reads_with_n += u64::from(counts[4] > 0);
        self.low_complexity_reads += u64::from(counts.iter().max().unwrap() * 5 >= n as u64 * 4);
        for (sum, v) in self.acgtn.iter_mut().zip(counts) {
            *sum += v;
        }
        self.adapter_reads += u64::from(observation.clip.is_some());
        self.poly_g_reads += u64::from(observation.poly_g > 0);
        self.low_q20_bases += observation.low_q20;
        self.low_quality_tails += u64::from(observation.poor_tail);
    }
}

#[derive(Clone, Copy, Default, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
enum Quality {
    #[default]
    FastqPhred33,
    SraFull,
    LitePerRead,
    UncertainLiteLike,
}

#[derive(Default, Serialize)]
pub struct Report {
    run: String,
    source: &'static str,
    quality_mode: Quality,
    sampled_fragments: usize,
    quality_trim: bool,
    pairs: u64,
    singletons: u64,
    dropped_fragments: u64,
    adapter_bases: u64,
    poly_g_bases: u64,
    quality_bases: u64,
    before: Qc,
    after: Qc,
    replay_sha256: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    usage: Option<Usage>,
}

// A cap selects a whole-fragment prefix, but validation continues to EOF.
// Report.before covers the selected prefix, before any trimming.
#[derive(Default, Serialize)]
struct Usage {
    limit_bases: Option<u64>,
    available_bases: u64,
    excluded_fragments: u64,
    retained_pairs: u64,
    reverse: bool,
}

/// Totals at the handoff to the core, before overlap consensus or correction.
pub fn retained(reports: &[Report]) -> (u64, u64, u64) {
    let mut fragments = 0;
    let mut reads = 0;
    let mut bases = 0;
    for r in reports {
        fragments += r.pairs + r.singletons - r.dropped_fragments;
        reads += r.after.reads;
        bases += r.after.bases;
    }
    (fragments, reads, bases)
}

struct Pass {
    reads: Reads,
    prefix: VecDeque<Fragment>,
    report: Report,
    digest: SampleDigest,
    decoded: Option<SampleDigest>,
}

pub(super) fn open_short(run: &Run) -> Result<(Reads, bool)> {
    let mut reads = Reads::short(&run.left, run.right.as_deref(), run.interleaved, None)?;
    reads.check_mate_order();
    reads.omit_sra_spot_ids();
    Ok((reads, extension(&run.left, "sralite")))
}

pub(super) fn read_short(reads: &mut Reads, lite: bool, f: &mut Fragment) -> Result<bool> {
    if lite {
        reads.next_sra_bases_into(f)
    } else {
        reads.next_fragment_into(f)
    }
}

pub(super) fn qualities(r: &Record) -> Result<&[u8]> {
    let q = r
        .qual
        .as_deref()
        .context("expected FASTQ with qualities or SRA")?;
    ensure!(
        !q.is_empty() && valid_phred(q),
        "invalid Phred+33 qualities"
    );
    Ok(q)
}

impl Pass {
    fn open(run: Run, trim: Trim, paired: bool, usage: Option<Usage>) -> Result<Self> {
        let input = open_short(&run)?;
        Self::start(run, trim, paired, usage, input)
    }

    fn start(
        run: Run,
        trim: Trim,
        paired: bool,
        usage: Option<Usage>,
        (reads, lite): (Reads, bool),
    ) -> Result<Self> {
        let source = if lite {
            "sra_lite"
        } else if extension(&run.left, "sra") {
            "sra"
        } else {
            "fastq"
        };
        let mut pass = Self {
            reads,
            prefix: VecDeque::new(),
            decoded: usage.as_ref().map(|_| SampleDigest::default()),
            report: Report {
                run: run.id,
                source,
                usage,
                ..Default::default()
            },
            digest: SampleDigest::default(),
        };
        let mut lite_like = true;
        let mut bases = 0;
        while !lite && pass.prefix.len() < 1024 && bases < 1_000_000 {
            let mut f = Fragment::default();
            if !pass.read_admitted(&mut f, paired)? {
                break;
            }
            for r in std::iter::once(&f.left).chain(&f.right) {
                let q = qualities(r)?;
                bases += q.len();
                lite_like &= matches!(q[0], 36 | 63) && q.iter().all(|&v| v == q[0]);
            }
            pass.prefix.push_back(f);
        }
        ensure!(lite || !pass.prefix.is_empty(), "no biological reads");
        pass.report.quality_mode = if lite {
            Quality::LitePerRead
        } else if lite_like {
            Quality::UncertainLiteLike
        } else if source == "sra" {
            Quality::SraFull
        } else {
            Quality::FastqPhred33
        };
        let usable = !(lite || lite_like);
        ensure!(
            trim != Trim::On || usable,
            "forced quality trimming needs per-base qualities"
        );
        pass.report.sampled_fragments = pass.prefix.len();
        pass.report.quality_trim = trim != Trim::Off && usable;
        Ok(pass)
    }

    // Hash and account for each decoded fragment exactly once, before it
    // can affect quality inference or enter the bounded look-ahead buffer.
    fn read_admitted(&mut self, f: &mut Fragment, paired: bool) -> Result<bool> {
        let lite = self.report.source == "sra_lite";
        while read_short(&mut self.reads, lite, f)? {
            let Some(usage) = &mut self.report.usage else {
                return Ok(true);
            };
            let fastq = self.report.source == "fastq";
            if let Some(digest) = &mut self.decoded {
                if fastq {
                    digest.fastq_fragment(f, &self.reads);
                } else {
                    digest.fragment(f, !lite);
                }
            }
            ensure!(paired || f.right.is_none(), "paired spot in SE library");
            for read in std::iter::once(&f.left).chain(&f.right) {
                if fastq {
                    ensure!(!read.id.is_empty(), "missing FASTQ read ID");
                }
                usage.available_bases += read.seq.len() as u64;
            }
            if usage
                .limit_bases
                .is_none_or(|limit| usage.available_bases <= limit)
            {
                return Ok(true);
            }
            if !lite {
                for read in std::iter::once(&f.left).chain(&f.right) {
                    qualities(read)?;
                }
            }
            usage.excluded_fragments += 1;
        }
        Ok(false)
    }

    fn prepare(&mut self, f: &mut Fragment, trim: Trim, paired: bool) -> Result<bool> {
        let report = &mut self.report;
        if f.right.is_some() {
            ensure!(paired, "paired spot in SE library");
            report.pairs += 1;
        } else {
            report.singletons += 1;
        }
        let mut keep = true;
        let mut before = [Observation::default(), Observation::default()];
        for (r, obs) in std::iter::once(&mut f.left)
            .chain(&mut f.right)
            .zip(&mut before)
        {
            if report.quality_mode != Quality::LitePerRead {
                qualities(r)?;
            }
            if report.quality_mode == Quality::UncertainLiteLike {
                r.qual = None;
            }
            *obs = Observation::measure(r);
            report.before.add(obs);
            if trim != Trim::Off {
                let mut end = r.seq.len();
                let g = if let Some(i) = obs.clip {
                    report.adapter_bases += (end - i) as u64;
                    end = i;
                    poly_g(&r.seq[..end])
                } else {
                    obs.poly_g
                };
                end -= g;
                report.poly_g_bases += g as u64;
                if let Some(q) = &mut r.qual {
                    if end != obs.len || obs.poor_tail {
                        let start = end;
                        while end > 15 && poor(&q[..end]) {
                            end -= 1;
                        }
                        report.quality_bases += (start - end) as u64;
                        q.truncate(end);
                    }
                }
                r.seq.truncate(end);
                keep &= end >= 15;
            }
        }
        if !keep {
            report.dropped_fragments += 1;
            return Ok(false);
        }
        if let Some(usage) = &mut report.usage {
            usage.retained_pairs += u64::from(f.right.is_some());
        }
        // Commit neither mate until both pass. Trimming only shortens a
        // prefix, which can expose a new partial adapter or low-quality tail.
        for (r, obs) in std::iter::once(&f.left).chain(&f.right).zip(&before) {
            if obs.len == r.seq.len() {
                report.after.add(obs);
            } else {
                report.after.add(&Observation::measure(r));
            }
        }
        if report.usage.as_ref().is_some_and(|u| u.reverse) {
            if let Some(right) = &mut f.right {
                // Inward-facing PE: the opposite fragment orientation
                // starts with R2. Preserve the sequence/quality pairing.
                std::mem::swap(&mut f.left, right);
            } else if !paired {
                f.left.reverse_complement_in_place();
            }
        }
        self.digest.update(&[u8::from(f.right.is_some())]);
        for r in std::iter::once(&f.left).chain(&f.right) {
            self.digest.sequence(&r.seq);
            if let Some(q) = &r.qual {
                self.digest.update(q);
            }
        }
        Ok(true)
    }

    fn next(&mut self, f: &mut Fragment, trim: Trim, paired: bool) -> Result<bool> {
        loop {
            if let Some(first) = self.prefix.pop_front() {
                *f = first;
            } else if !self.read_admitted(f, paired)? {
                return Ok(false);
            }
            if self.prepare(f, trim, paired)? {
                return Ok(true);
            }
        }
    }
}

// A removed archive symlink can leave a target with no format suffix.
// Decode the pinned target, using the original declaration for Lite and QC.
pub(super) fn archive_report(
    run: &Run,
    mut input: Reads,
    trim: Trim,
    paired: bool,
) -> Result<Report> {
    input.omit_sra_spot_ids();
    let lite = extension(&run.left, "sralite");
    let mut pass = Pass::start(run.clone(), trim, paired, None, (input, lite))?;
    let mut fragment = Fragment::default();
    while pass.next(&mut fragment, trim, paired)? {}
    pass.report.replay_sha256 = pass.digest.finish();
    Ok(pass.report)
}

/// Completed reports become available only after each run reaches EOF.
pub fn stream(manifest: &ShortLibrary, trim: Trim) -> (Reads, Rc<RefCell<Vec<Report>>>) {
    stream_with_policy(manifest, trim, None)
}

pub(super) struct Policy {
    pub bases: u64,
    pub reverse: bool,
    pub decoded: std::collections::BTreeMap<String, String>,
}

// Preflight and replay must admit exactly the same whole-fragment prefix.
pub(super) fn run_limit(bases: u64, count: usize, index: usize) -> Option<u64> {
    let count = count as u64;
    (bases != 0).then(|| bases / count + u64::from((index as u64) < bases % count))
}

pub(super) fn stream_with_policy(
    manifest: &ShortLibrary,
    trim: Trim,
    policy: Option<Policy>,
) -> (Reads, Rc<RefCell<Vec<Report>>>) {
    let reports = Rc::new(RefCell::new(Vec::new()));
    let completed = reports.clone();
    let paired = manifest.paired();
    let count = manifest.runs.len();
    let mut runs = manifest.runs.clone().into_iter().enumerate();
    let mut current: Option<Pass> = None;
    let reads = Reads::from_fragments(move |f| loop {
        if current.is_none() {
            let Some((index, run)) = runs.next() else {
                return Ok(false);
            };
            let id = run.id.clone();
            let usage = policy.as_ref().map(|policy| Usage {
                limit_bases: run_limit(policy.bases, count, index),
                reverse: policy.reverse,
                ..Default::default()
            });
            let pass =
                Pass::open(run, trim, paired, usage).with_context(|| format!("open run {id}"))?;
            current = Some(pass);
        }
        let pass = current.as_mut().unwrap();
        if pass
            .next(f, trim, paired)
            .with_context(|| format!("reading run {}", pass.report.run))?
        {
            return Ok(true);
        }
        let Pass {
            mut report,
            digest,
            decoded,
            ..
        } = current.take().unwrap();
        if let Some(policy) = &policy {
            let actual = decoded.context("missing decoded run digest")?.finish();
            let source = if report.source == "fastq" {
                "FASTQ"
            } else {
                "archive"
            };
            ensure!(
                policy.decoded.get(&report.run) == Some(&actual),
                "decoded {source} reads changed for run {}",
                report.run
            );
        }
        ensure!(
            !paired
                || (report.pairs > 0 && report.usage.as_ref().is_none_or(|u| u.retained_pairs > 0)),
            "no pairs in PE run {}",
            report.run
        );
        ensure!(
            report.after.reads > 0,
            "no retained reads in run {}",
            report.run
        );
        report.replay_sha256 = digest.finish();
        completed.borrow_mut().push(report);
    });
    (reads, reports)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn only_whole_admitted_pairs_inform_quality_mode() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let run = Run {
            id: "mixed".into(),
            left: dir.path().join("pairs.fq"),
            right: None,
            interleaved: true,
        };
        let pair = |id: &str, len: usize, score: &str| {
            (1..=2)
                .map(|mate| {
                    format!(
                        "@{id}/{mate}\n{}\n+\n{}\n",
                        "AC".repeat(len / 2),
                        score.repeat(len)
                    )
                })
                .collect::<String>()
        };
        // The second R1 would fit, and the last pair would fit if the
        // second pair were skipped. Neither belongs to the selected prefix.
        let text = pair("first", 32, "$") + &pair("over", 32, "I") + &pair("last", 16, "I");
        fs::write(&run.left, &text)?;
        let open = |trim, limit_bases| {
            Pass::open(
                run.clone(),
                trim,
                true,
                Some(Usage {
                    limit_bases,
                    ..Default::default()
                }),
            )
        };
        let mut pass = open(Trim::Auto, Some(100))?;
        let mut f = Fragment::default();
        assert!(pass.next(&mut f, Trim::Auto, true)?);
        assert_eq!(f.left.seq.len(), 32);
        assert!(f.left.qual.is_none());
        assert_eq!(f.right.as_ref().unwrap().seq.len(), 32);
        assert!(!pass.next(&mut f, Trim::Auto, true)?);
        let report = pass.report;
        assert!(report.quality_mode == Quality::UncertainLiteLike);
        assert_eq!(report.sampled_fragments, 1);
        assert!(!report.quality_trim);
        assert_eq!((report.before.bases, report.after.bases), (64, 64));
        let usage = report.usage.unwrap();
        assert_eq!(usage.available_bases, 160);
        assert_eq!((usage.retained_pairs, usage.excluded_fragments), (1, 2));
        let err = open(Trim::On, Some(100)).err().unwrap();
        assert!(err.to_string().contains("per-base qualities"));
        for pass in [
            open(Trim::On, None)?,
            Pass::open(run.clone(), Trim::On, true, None)?,
        ] {
            assert!(pass.report.quality_mode == Quality::FastqPhred33);
            assert!(pass.report.quality_trim);
            assert_eq!(pass.report.sampled_fragments, 3);
        }
        fs::write(&run.left, text.replace("IIII", "I II"))?;
        let err = open(Trim::Auto, Some(100)).err().unwrap();
        assert!(err.to_string().contains("Phred+33"));
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn retargeted_run_cannot_duplicate_another_run_during_planning() -> Result<()> {
        use super::super::state::{Inputs, State};
        use serde_json::json;
        use std::os::unix::fs::symlink;

        let tmp = tempfile::tempdir()?;
        let dir = tmp.path();
        let path = dir.join("manifest.json");
        let link = dir.join("second.fq");
        let out = dir.join("out");
        fs::write(dir.join("a.fq"), "@a\nAC\n+\nII\n")?;
        fs::write(dir.join("b.fq"), "@b\nAC\n+\nII\n")?;
        symlink("b.fq", &link)?;
        fs::write(
            &path,
            json!({
                "sample":"s","library":"L","library_type":"bulk-rna","layout":"SE","taxid":1,
                "runs":[{"id":"a","left":"a.fq"},{"id":"b","left":"second.fq"}]
            })
            .to_string(),
        )?;
        let mut inputs = Inputs::default();
        let manifest = Manifest::load(&path, Trim::Auto, &mut inputs)?;
        fs::remove_file(&link)?;
        symlink("a.fq", &link)?;
        let plan = json!({"manifest":manifest});
        let err = State::open(&out, false, inputs, plan, &["assembly"])
            .err()
            .unwrap();
        assert!(err.to_string().contains("input changed"), "{err}");
        assert!(!out.exists());
        let err = Manifest::load(&path, Trim::Auto, &mut Inputs::default()).unwrap_err();
        assert!(err.to_string().contains("repeated input"), "{err}");
        Ok(())
    }

    #[test]
    fn vector_counts_and_scanner_match_scalar_definitions() {
        for n in 0..=512 {
            let mut seq: Vec<u8> = b"ACGTNRY-Xu".iter().copied().cycle().take(n).collect();
            let mut counts = [0; 5];
            for &b in &seq {
                counts[b"ACGT".iter().position(|&v| v == b).unwrap_or(4)] += 1;
            }
            assert_eq!(base_counts(&seq), counts);
            let mut q: Vec<u8> = (0..n).map(|i| [33, 52, 53, 126][i % 4]).collect();
            assert!(valid_phred(&q));
            let record = Record {
                seq: seq.clone(),
                qual: Some(q.clone()),
                ..Default::default()
            };
            assert_eq!(
                Observation::measure(&record).low_q20,
                q.iter().filter(|&&v| v < 53).count() as u64
            );
            if n != 0 {
                for invalid in [0, 32, 127, 255] {
                    q[n / 2] = invalid;
                    assert!(!valid_phred(&q));
                }
            }
            // Cross every block boundary. Include near matches that would
            // be accepted if a block edge were mistaken for the read end.
            for motif in [ADAPTER, NEXTERA] {
                let len = 9 + n / 16 % 5;
                seq.truncate(n);
                seq.extend_from_slice(&motif[..len]);
                assert_eq!(adapter(&seq), (len >= 10).then_some(n));
                if len < 13 {
                    seq.push(b'N');
                    seq.extend_from_slice(ADAPTER);
                    assert_eq!(adapter(&seq), Some(n + len + 1));
                }
            }
        }
    }

    #[test]
    fn replay_and_qc_commit_only_retained_fragments() -> Result<()> {
        use sha2::{Digest, Sha256};
        for mode in [
            Quality::FastqPhred33,
            Quality::SraFull,
            Quality::LitePerRead,
            Quality::UncertainLiteLike,
        ] {
            let per_base = matches!(mode, Quality::FastqPhred33 | Quality::SraFull);
            for trim in [Trim::Off, Trim::Auto, Trim::On] {
                if trim == Trim::On && !per_base {
                    continue; // rejected at open
                }
                let mut pass = Pass {
                    reads: Reads::from_fragments(|_| Ok(false)),
                    prefix: VecDeque::new(),
                    report: Report {
                        quality_mode: mode,
                        ..Default::default()
                    },
                    digest: SampleDigest::default(),
                    decoded: None,
                };
                let record = |seq: &str, tail: &[u8]| {
                    let mut q = vec![b'I'; seq.len() - tail.len()];
                    q.extend_from_slice(tail);
                    Record {
                        seq: seq.as_bytes().to_vec(),
                        qual: (mode != Quality::LitePerRead).then_some(q),
                        ..Default::default()
                    }
                };
                let unchanged = record("AAAAAAAAAAAAAAAAAAAANRY-N", b"5555");
                let short = record("ACGTACGTACGTACAGATCGGAAGAGC", b"");
                let both = record("ACGTACGTACGTACAGGGGGGGGGGCTGTCTCTTATAC", b"");
                let exposed = record("ACGTACGTACGTACACTGTCTCTTAGGGGGGGGGG", b"");
                let low = record("ACGTACGTACGTACAT", b"5554");
                let mut expected = Sha256::new();
                let mut after = Qc::default();
                let mut before = Qc::default();
                for (left, right, ends) in [
                    (&unchanged, Some(&short), [25, 14]),
                    (&short, Some(&both), [14, 15]),
                    (&unchanged, Some(&both), [25, 15]),
                    (&exposed, Some(&unchanged), [25, 25]),
                    (&low, None, [if per_base { 15 } else { 16 }, 0]),
                ] {
                    let mut f = Fragment {
                        left: left.clone(),
                        right: right.cloned(),
                    };
                    let keep =
                        trim == Trim::Off || (ends[0] >= 15 && (right.is_none() || ends[1] >= 15));
                    assert_eq!(pass.prepare(&mut f, trim, true)?, keep);
                    if keep {
                        expected.update([u8::from(right.is_some())]);
                    }
                    for (original, end) in std::iter::once(left).chain(right).zip(ends) {
                        let mut r = original.clone();
                        if !per_base {
                            r.qual = None;
                        }
                        before.add(&Observation::measure(&r));
                        if keep {
                            if trim != Trim::Off {
                                r.seq.truncate(end);
                                if let Some(q) = &mut r.qual {
                                    q.truncate(end);
                                }
                            }
                            after.add(&Observation::measure(&r));
                            expected.update((r.seq.len() as u64).to_le_bytes());
                            expected.update(&r.seq);
                            if let Some(q) = r.qual {
                                expected.update(q);
                            }
                        }
                    }
                }
                let report = pass.report;
                let clipped = u64::from(trim != Trim::Off);
                assert_eq!(report.dropped_fragments, 2 * clipped);
                assert_eq!(report.adapter_bases, 52 * clipped);
                assert_eq!(report.poly_g_bases, 30 * clipped);
                assert_eq!(report.quality_bases, u64::from(per_base) * clipped);
                assert_eq!(report.before.low_complexity_reads, 3);
                assert_eq!(
                    serde_json::to_value(report.before)?,
                    serde_json::to_value(before)?
                );
                assert_eq!(
                    serde_json::to_value(report.after)?,
                    serde_json::to_value(after)?
                );
                assert_eq!(pass.digest.finish(), format!("{:x}", expected.finalize()));
            }
        }
        Ok(())
    }

    #[test]
    fn adapter_scan_accepts_exact_partial_tails_and_checks_the_whole_overlap() {
        for motif in [ADAPTER, NEXTERA] {
            for n in 0..=motif.len() {
                let mut s = [&b"TGCGATTAA"[..], &motif[..n]].concat();
                assert_eq!(adapter(&s), (n >= 10).then_some(9));
                if n >= 10 {
                    *s.last_mut().unwrap() = b'N';
                    assert_eq!(adapter(&s), None);
                }
            }
            let s = [motif, b"ACGTACT", ADAPTER].concat();
            assert_eq!(adapter(&s), Some(0));
        }
        assert_eq!(adapter(b""), None);
    }
}
