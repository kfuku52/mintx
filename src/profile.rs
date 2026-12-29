//! Optional raw diagnostics. The experimental derived FASTA shares the reader,
//! masks and window statistics. Nothing flows back to graph inference.
mod catalog;
mod metrics;
mod raw;
mod spectrum;
#[cfg(test)]
mod tests;
mod windows;

use anyhow::{ensure, Context, Result};
use metrics::{Metrics, Support};
use mintx_io::reads::{self, Fragment, ReadLimit};
use mintx_v3::{
    representatives::{GeneticCode, OrfStarts},
    MemoryLimit,
};
pub(crate) use raw::{mask, PhaseSurvey, Signals};
use serde::Serialize;
use serde_json::{json, Value};
use std::{
    collections::HashSet,
    io::{BufRead, Write},
    num::{NonZeroU16, NonZeroU32},
    path::{Path, PathBuf},
};
pub(crate) use windows::{canonical_flanks, FLANK};

const MAX_FRAGMENTS: u32 = 100_000;
const MAX_BASES: usize = 30_000_000;
pub(crate) const MAX_READ: usize = 1024;
const MIN_PHRED: u8 = 20;

#[derive(clap::Args, Debug, Default)]
#[command(next_help_heading = "Short-read profile")]
pub(crate) struct ProfileArgs {
    /// Write a diagnostic JSON[.gz] from a bounded raw short-read replay. Keep outside sample directories.
    #[arg(long, value_name = "FILE")]
    pub profile_out: Option<PathBuf>,
    /// Limit the profile prefix to this many whole fragments (1-100000, default 100000).
    #[arg(long, requires = "profile_out", value_name = "N", value_parser = clap::value_parser!(u32).range(1..=MAX_FRAGMENTS as i64))]
    profile_max_fragments: Option<u32>,
    /// Known number of contributors, including 1 for a single individual. Omit if unknown.
    #[arg(long, requires = "profile_out", value_name = "N")]
    profile_individuals: Option<NonZeroU32>,
    /// Known somatic ploidy per contributor. Suppress heterozygosity for haploids.
    #[arg(long, requires = "profile_out", value_name = "N")]
    profile_ploidy: Option<NonZeroU16>,
    /// Known R1/SE protocol relative to RNA. Metadata only.
    #[arg(long, requires = "profile_out", value_enum)]
    profile_strand: Option<Strand>,
}

#[derive(clap::ValueEnum, Clone, Copy, Debug, Serialize)]
#[serde(rename_all = "snake_case")]
enum Strand {
    Sense,
    Antisense,
    Unstranded,
}

#[derive(Clone, Copy)]
pub(crate) struct Run<'a> {
    pub left: &'a Path,
    pub right: Option<&'a Path>,
    pub interleaved: bool,
}

impl Run<'_> {
    pub fn validate(self, flag: &str) -> Result<()> {
        reads::validate_layout(self.left, self.right, self.interleaved)?;
        // A coordinate-sorted BAM can require full external collation, even
        // when the caller only asks for the first few fragments.
        ensure!(
            !self
                .left
                .extension()
                .is_some_and(|s| s.eq_ignore_ascii_case("bam")),
            "--{flag} does not support BAM collation"
        );
        for path in std::iter::once(self.left).chain(self.right) {
            ensure!(
                path != Path::new("-") && path.is_file(),
                "--{flag} requires re-readable regular short-read files: {}",
                path.display()
            );
        }
        Ok(())
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Study<'a> {
    pub fasta: &'a Path,
    pub code: GeneticCode,
    pub starts: OrfStarts,
    pub memory: MemoryLimit,
    pub assembly_limit: Option<ReadLimit>,
    // Unknown for standalone archives. Singletons there may be either mate.
    pub paired: Option<bool>,
    pub sample_products: Option<&'a Value>,
}

// Thin by key, never by the allele or the order of observations of a key.
// SplitMix64's bijective finalizer on nonzero encoded words ensures that
// even an arbitrarily frequent key eventually leaves the sample.
struct Subsample<T> {
    entries: Vec<(u64, T)>,
    bits: u32,
    capacity: usize,
}

fn priority(key: u64) -> u32 {
    let mut z = key + 1;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    (z ^ (z >> 31)).trailing_zeros()
}

impl<T> Subsample<T> {
    fn new(capacity: usize) -> Self {
        Self {
            entries: Vec::new(),
            bits: 0,
            capacity,
        }
    }

    fn keeps(&self, key: u64) -> bool {
        self.bits == 0 || priority(key) >= self.bits
    }

    fn push(&mut self, key: u64, value: T) {
        while self.keeps(key) {
            if self.entries.len() < self.capacity {
                self.entries.push((key, value));
                return;
            }
            self.bits += 1;
            self.entries.retain(|&(k, _)| priority(k) >= self.bits);
        }
    }
}

#[derive(Default, Serialize)]
struct Prefix {
    runs_opened: usize,
    fragments: usize,
    pairs: usize,
    bases: usize,
    oversized_fragments: usize,
    scored_bases: usize,
    unscored_bases: usize,
    low_quality_bases: usize,
    constant_q3_or_q30_reads: usize,
    masked_constant_q3_bases: usize,
    adapter_fragments: usize,
    fragment_limit_reached: bool,
    base_limit_reached: bool,
}

struct Survey {
    prefix: Prefix,
    scores: [usize; 94],
    sequences: HashSet<[u8; 32]>,
    sites: windows::Windows,
    phase: windows::Windows,
    catalog: catalog::Catalog,
}

impl Survey {
    fn new(catalog: catalog::Catalog) -> Self {
        Self {
            prefix: Prefix::default(),
            scores: [0; 94],
            sequences: HashSet::new(),
            sites: windows::Windows::sites(),
            phase: windows::Windows::phase(),
            catalog,
        }
    }

    fn observe_sites(&mut self, f: &mut Fragment) -> Result<Option<bool>> {
        let p = &mut self.prefix;
        p.fragments += 1;
        p.pairs += usize::from(f.right.is_some());
        if std::iter::once(&f.left)
            .chain(&f.right)
            .any(|r| r.seq.len() > MAX_READ)
        {
            p.oversized_fragments += 1;
            return Ok(None);
        }
        let mut digest = ring::digest::Context::new(&ring::digest::SHA256);
        let mut adapter = false;
        for r in std::iter::once(&mut f.left).chain(&mut f.right) {
            digest.update(&(r.seq.len() as u64).to_le_bytes());
            digest.update(&r.seq);
            adapter |= crate::sample::adapter(&r.seq).is_some();
            raw::quality(r, p, &mut self.scores)?;
        }
        p.adapter_fragments += usize::from(adapter);
        let first_copy = self
            .sequences
            .insert(digest.finish().as_ref().try_into().unwrap());
        self.sites.observe(f, first_copy);
        Ok(Some(first_copy))
    }

    fn observe(&mut self, f: &mut Fragment, paired: Option<bool>) -> Result<()> {
        if let Some(first_copy) = self.observe_sites(f)? {
            self.phase.observe(f, first_copy);
            self.catalog
                .observe(f, f.right.is_some() || paired == Some(false));
        }
        Ok(())
    }

    fn scan<'a>(
        &mut self,
        runs: impl IntoIterator<Item = Run<'a>>,
        study: &Study<'_>,
        limit: usize,
    ) -> Result<()> {
        let mut fragment = Fragment::default();
        'runs: for run in runs {
            let mut input = run.open(study.assembly_limit)?;
            self.prefix.runs_opened += 1;
            loop {
                if self.prefix.fragments.is_multiple_of(512) {
                    study.memory.check("sampling raw short reads for profile")?;
                }
                if !input.next(&mut fragment)? {
                    break;
                }
                let n =
                    fragment.left.seq.len() + fragment.right.as_ref().map_or(0, |r| r.seq.len());
                if n > MAX_BASES - self.prefix.bases {
                    self.prefix.base_limit_reached = true;
                    break 'runs;
                }
                self.prefix.bases += n;
                self.observe(&mut fragment, study.paired)?;
                self.prefix.fragment_limit_reached = self.prefix.fragments == limit;
                self.prefix.base_limit_reached = self.prefix.bases == MAX_BASES;
                if self.prefix.fragment_limit_reached || self.prefix.base_limit_reached {
                    break 'runs;
                }
            }
        }
        Ok(())
    }

    fn raw_metrics(&self, metrics: &mut Metrics) {
        let p = &self.prefix;
        let fragments = Support {
            scope: "raw_short_read_prefix",
            n: p.fragments - p.oversized_fragments,
            unit: "eligible_fragments",
            empty: "no_eligible_fragments",
        };
        metrics.insert(
            "duplicate_fragment_fraction",
            fragments.fraction(fragments.n - self.sequences.len()),
        );
        metrics.insert(
            "adapter_contamination_fraction",
            fragments.fraction(p.adapter_fragments),
        );
        let scored = Support {
            n: p.scored_bases,
            unit: "scored_bases",
            empty: "no_usable_base_qualities",
            ..fragments
        };
        let expected = self
            .scores
            .iter()
            .enumerate()
            .map(|(q, &n)| n as f64 * 10f64.powf(-(q as f64) / 10.));
        metrics.insert(
            "phred_expected_error",
            scored.mean(expected.clone().sum(), "errors_per_base"),
        );
        let retained = Support {
            n: p.scored_bases - p.low_quality_bases,
            unit: "retained_scored_bases",
            empty: "no_retained_base_qualities",
            ..scored
        };
        let mut q20 = retained.mean(
            expected.skip(usize::from(MIN_PHRED)).sum(),
            "errors_per_base",
        );
        // A mean over Q20+ cannot exceed 0.01, even if the division rounds up.
        q20.value = q20.value.map(|v| v.min(0.01));
        metrics.insert("phred_expected_error_q20", q20);
    }
}

impl ProfileArgs {
    pub fn check(&self, short: bool) -> Result<()> {
        if let Some(path) = &self.profile_out {
            ensure!(short, "--profile-out requires a short-read library");
            ensure!(path != Path::new("-"), "--profile-out requires a file path");
        }
        Ok(())
    }

    pub fn prepare<'a>(
        &'a self,
        runs: &[Run<'_>],
        study: Study<'_>,
        phased_out: Option<&'a Path>,
        threads: usize,
    ) -> Result<Vec<Sidecar<'a>>> {
        let mut outputs = Vec::new();
        let mut reuse = None;
        if let Some(path) = &self.profile_out {
            let (bytes, signals) = self.measure(runs.iter().copied(), study)?;
            // A user-specified smaller JSON sample must never change the
            // independent, fixed-size pre-correction phasing policy.
            if self.profile_max_fragments.unwrap_or(MAX_FRAGMENTS) == MAX_FRAGMENTS {
                reuse = Some(signals);
            }
            outputs.push(Sidecar {
                flag: "profile-out",
                path,
                bytes,
            });
        }
        if let Some(path) = phased_out {
            let bytes = crate::phase::derive(
                runs,
                study.fasta,
                study.assembly_limit,
                study.memory,
                threads,
                reuse,
            )?;
            outputs.push(Sidecar {
                flag: "phased-out",
                path,
                bytes,
            });
        }
        Ok(outputs)
    }

    fn measure<'a>(
        &self,
        runs: impl IntoIterator<Item = Run<'a>>,
        study: Study<'_>,
    ) -> Result<(Vec<u8>, Signals)> {
        let limit = self.profile_max_fragments.unwrap_or(MAX_FRAGMENTS) as usize;
        let mut survey = Survey::new(catalog::Catalog::load(&study)?);
        survey.scan(runs, &study, limit)?;
        study.memory.check("finishing short-read profile replay")?;
        let mut metrics = Metrics::new();
        survey.raw_metrics(&mut metrics);
        let catalog = survey
            .catalog
            .summarize(&mut metrics, study.sample_products)?;
        let mut fit = spectrum::Spectrum::default();
        let sites = survey.sites.summarize_sites(&mut metrics, self, &mut fit);
        let (phase, nearby_variation) = survey.phase.summarize_phase(&mut metrics, &mut fit);
        let (spectrum_fit, conditional_dosage) = fit.reports();
        study.memory.check("summarizing profile")?;
        metrics::validate(&metrics)?;
        let assembly_limit = study.assembly_limit.map(|l| match l {
            ReadLimit::Reads(n) => json!({"reads": n}),
            ReadLimit::Bases(n) => json!({"bases": n}),
        });
        let report = json!({
            "schema": 1, "kind": "mintx.short_read_profile",
            "mintx_version": env!("CARGO_PKG_VERSION"),
            "supplied": {
                "individuals": self.profile_individuals, "ploidy": self.profile_ploidy,
                "strand": self.profile_strand, "paired": study.paired,
            },
            "sampling": {
                "max_fragments": limit, "max_bases": MAX_BASES, "max_read_length": MAX_READ,
                "min_phred": MIN_PHRED, "assembly_limit": assembly_limit,
                "orf_starts": match study.starts { OrfStarts::Atg => "atg", OrfStarts::Table => "table" },
                "flank_bases": windows::FLANK, "min_depth": windows::MIN_DEPTH,
                "min_support": windows::MIN_SUPPORT, "min_allele_fraction": windows::MIN_FRACTION,
            },
            "evidence": {
                "reads": survey.prefix, "sites": sites, "phase": phase, "catalog": catalog,
                "spectrum_fit": spectrum_fit, "conditional_dosage": conditional_dosage,
                "nearby_variation": nearby_variation,
            },
            "metrics": metrics,
        });
        let mut bytes = serde_json::to_vec_pretty(&report)?;
        bytes.push(b'\n');
        Ok((bytes, Signals::from_metrics(&metrics)))
    }
}

pub(crate) struct Sidecar<'a> {
    pub flag: &'static str,
    pub path: &'a Path,
    pub bytes: Vec<u8>,
}

impl Sidecar<'_> {
    pub fn publish(&self) -> Result<()> {
        mintx_io::output::atomic(self.path, |out| Ok(out.write_all(&self.bytes)?))
            .with_context(|| format!("writing --{} {}", self.flag, self.path.display()))
    }

    // Check every requested file on a completed resume before creating
    // any new sidecar. Never replace a different file or a symlink.
    pub fn verify_sample(&self, resume: bool) -> Result<bool> {
        let Self { flag, path, bytes } = self;
        if !resume || !path.try_exists()? {
            return Ok(false);
        }
        ensure!(path.symlink_metadata()?.is_file(), "invalid --{flag} file");
        let mut previous = mintx_io::open_text(path)?;
        let mut remaining = bytes.as_slice();
        loop {
            let buf = previous.fill_buf()?;
            let size = buf.len();
            if size == 0 {
                ensure!(
                    remaining.is_empty(),
                    "existing --{flag} differs, choose a new file"
                );
                break;
            }
            remaining = remaining
                .strip_prefix(buf)
                .with_context(|| format!("existing --{flag} differs, choose a new file"))?;
            previous.consume(size);
        }
        Ok(true)
    }
}
