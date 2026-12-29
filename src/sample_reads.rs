//! One run at a time, including a bounded look-ahead retained for this pass.
use anyhow::{ensure, Context, Result};
use mintx_io::{
    reads::{Fragment, Reads},
    Record,
};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::{
    cell::RefCell,
    collections::{HashSet, VecDeque},
    fs,
    path::{Path, PathBuf},
    rc::Rc,
};

#[derive(Clone, Copy, Debug, clap::ValueEnum, Serialize, PartialEq)]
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
fn object<'de, D, T>(input: D) -> Result<T, D::Error>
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

fn runs<'de, D, T>(input: D) -> Result<Vec<T>, D::Error>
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
    library: String,
    layout: String,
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
    id: String,
    pub left: PathBuf,
    pub right: Option<PathBuf>,
    #[serde(default)]
    interleaved: bool,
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
fn adapter(seq: &[u8]) -> Option<usize> {
    // Compare a fixed-width seed before checking the variable 10–13
    // base overlap. Most positions fail on the first machine word.
    seq.windows(10).enumerate().find_map(|(i, seed)| {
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

impl Qc {
    fn observe(&mut self, r: &Record) -> Option<usize> {
        let n = r.seq.len();
        self.reads += 1;
        self.bases += n as u64;
        self.short_lt_25 += u64::from(n < 25);
        self.min_length = Some(self.min_length.unwrap_or(n).min(n));
        self.max_length = self.max_length.max(n);
        let mut counts = [0u64; 5];
        for &b in &r.seq {
            counts[match b {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => 4,
            }] += 1;
        }
        self.reads_with_n += u64::from(counts[4] > 0);
        self.low_complexity_reads += u64::from(counts.iter().max().unwrap() * 5 >= n as u64 * 4);
        for (sum, v) in self.acgtn.iter_mut().zip(counts) {
            *sum += v;
        }
        let clip = adapter(&r.seq);
        self.adapter_reads += u64::from(clip.is_some());
        self.poly_g_reads += u64::from(poly_g(&r.seq) > 0);
        if let Some(q) = &r.qual {
            self.low_q20_bases += q.iter().filter(|&&v| v < 53).count() as u64;
            self.low_quality_tails += u64::from(poor(q));
        }
        clip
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
    digest: Sha256,
}

fn qualities(r: &Record) -> Result<&[u8]> {
    let q = r
        .qual
        .as_deref()
        .context("expected FASTQ with qualities or SRA")?;
    ensure!(
        !q.is_empty() && q.iter().all(|v| (33..=126).contains(v)),
        "invalid Phred+33 qualities"
    );
    Ok(q)
}

impl Pass {
    fn open(run: Run, trim: Trim) -> Result<Self> {
        let mut reads = Reads::short(&run.left, run.right.as_deref(), run.interleaved, None)?;
        reads.check_mate_order();
        reads.omit_sra_spot_ids();
        let lite = extension(&run.left, "sralite");
        let mut prefix = VecDeque::new();
        let mut lite_like = true;
        let mut bases = 0;
        while !lite && prefix.len() < 1024 && bases < 1_000_000 {
            let Some(f) = reads.next_fragment()? else {
                break;
            };
            for r in std::iter::once(&f.left).chain(&f.right) {
                let q = qualities(r)?;
                bases += q.len();
                lite_like &= matches!(q[0], 36 | 63) && q.iter().all(|&v| v == q[0]);
            }
            prefix.push_back(f);
        }
        ensure!(lite || !prefix.is_empty(), "no biological reads");
        let source = if lite {
            "sra_lite"
        } else if extension(&run.left, "sra") {
            "sra"
        } else {
            "fastq"
        };
        let quality_mode = if lite {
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
        let report = Report {
            run: run.id,
            source,
            quality_mode,
            sampled_fragments: prefix.len(),
            quality_trim: trim != Trim::Off && usable,
            ..Default::default()
        };
        Ok(Self {
            reads,
            prefix,
            report,
            digest: Sha256::new(),
        })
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
        for r in std::iter::once(&mut f.left).chain(&mut f.right) {
            if report.quality_mode != Quality::LitePerRead {
                qualities(r)?;
            }
            if report.quality_mode == Quality::UncertainLiteLike {
                r.qual = None;
            }
            let clip = report.before.observe(r);
            if trim != Trim::Off {
                let mut end = r.seq.len();
                if let Some(i) = clip {
                    report.adapter_bases += (end - i) as u64;
                    end = i;
                }
                let g = poly_g(&r.seq[..end]);
                end -= g;
                report.poly_g_bases += g as u64;
                if let Some(q) = &mut r.qual {
                    let start = end;
                    while end > 15 && poor(&q[..end]) {
                        end -= 1;
                    }
                    report.quality_bases += (start - end) as u64;
                    q.truncate(end);
                }
                r.seq.truncate(end);
                keep &= end >= 15;
            }
        }
        if !keep {
            report.dropped_fragments += 1;
            return Ok(false);
        }
        self.digest.update([u8::from(f.right.is_some())]);
        for r in std::iter::once(&f.left).chain(&f.right) {
            report.after.observe(r);
            self.digest.update((r.seq.len() as u64).to_le_bytes());
            self.digest.update(&r.seq);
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
            } else {
                let present = if self.report.quality_mode == Quality::LitePerRead {
                    self.reads.next_sra_bases_into(f)?
                } else {
                    self.reads.next_fragment_into(f)?
                };
                if !present {
                    return Ok(false);
                }
            }
            if self.prepare(f, trim, paired)? {
                return Ok(true);
            }
        }
    }
}

/// Completed reports become available only after each run reaches EOF.
pub fn stream(manifest: &ShortLibrary, trim: Trim) -> (Reads, Rc<RefCell<Vec<Report>>>) {
    let reports = Rc::new(RefCell::new(Vec::new()));
    let completed = reports.clone();
    let paired = manifest.paired();
    let mut runs = manifest.runs.clone().into_iter();
    let mut current: Option<Pass> = None;
    let reads = Reads::from_fragments(move |f| loop {
        if current.is_none() {
            let Some(run) = runs.next() else {
                return Ok(false);
            };
            let id = run.id.clone();
            current = Some(Pass::open(run, trim).with_context(|| format!("open run {id}"))?);
        }
        let pass = current.as_mut().unwrap();
        if pass
            .next(f, trim, paired)
            .with_context(|| format!("reading run {}", pass.report.run))?
        {
            return Ok(true);
        }
        let Pass {
            mut report, digest, ..
        } = current.take().unwrap();
        ensure!(
            !paired || report.pairs > 0,
            "no pairs in PE run {}",
            report.run
        );
        ensure!(
            report.after.reads > 0,
            "no retained reads in run {}",
            report.run
        );
        report.replay_sha256 = format!("{:x}", digest.finalize());
        completed.borrow_mut().push(report);
    });
    (reads, reports)
}

#[cfg(test)]
mod tests {
    use super::*;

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
