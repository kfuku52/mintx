//! Apply the shared short-read filters inside each raw, independently budgeted pass.
use anyhow::{ensure, Result};
use mintx_io::{
    reads::{Fragment, Reads},
    trim::{self, Scores},
};
use std::{collections::VecDeque, io::Write};

/// Standalone short-read preprocessing. Existing Rust entry points leave it
/// off, including those with the separate legacy quality-only switch.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Trim {
    #[default]
    Off,
    Auto,
    On,
}

#[derive(Default)]
pub(crate) struct Stats {
    pub mode: Trim,
    lite: bool,
    scores: Scores,
    without_scores: u64,
    pub raw_bases: u64,
    pub dropped_pairs: u64,
    dropped_fragments: u64,
    adapter: u64,
    poly_g: u64,
    quality: u64,
    quality_reads: u64,
}

impl Stats {
    fn mode(&self) -> &'static str {
        match self.mode {
            Trim::Off => "off",
            Trim::Auto => "auto",
            Trim::On => "on",
        }
    }

    fn scores(&self) -> &'static str {
        if self.lite {
            "lite_per_read"
        } else if self.scores == Scores::LiteLike {
            "uncertain_lite_like"
        } else if self.without_scores == 0 {
            "phred33"
        } else {
            "missing_or_partial"
        }
    }

    pub fn log(&self, pass: &str) {
        if self.mode != Trim::Off {
            eprintln!(
                "mintx {pass} trim: {} ({}), {} reads without usable scores, clipped bases: {} adapter, {} polyG, {} quality, {} dropped fragments",
                self.mode(), self.scores(), self.without_scores, self.adapter, self.poly_g, self.quality, self.dropped_fragments,
            );
        }
    }

    pub fn report(&self, out: &mut impl Write) -> Result<()> {
        writeln!(out, "trim\t{}", self.mode())?;
        writeln!(out, "trim_quality_mode\t{}", self.scores())?;
        writeln!(out, "trim_unscored_reads\t{}", self.without_scores)?;
        writeln!(out, "trim_adapter_bases\t{}", self.adapter)?;
        writeln!(out, "trim_poly_g_bases\t{}", self.poly_g)?;
        writeln!(out, "quality_clipped_reads\t{}", self.quality_reads)?;
        writeln!(out, "quality_clipped_bases\t{}", self.quality)?;
        writeln!(out, "trim_dropped_fragments\t{}", self.dropped_fragments)?;
        Ok(())
    }
}

pub(crate) struct Filter {
    prefix: VecDeque<Fragment>,
    pub stats: Stats,
}

impl Filter {
    pub fn open(reads: &mut Reads, lite: bool, mode: Trim) -> Result<Self> {
        let (prefix, scores) = if mode == Trim::Off || lite {
            (VecDeque::new(), Scores::Missing)
        } else {
            trim::probe(reads, mode == Trim::On)?
        };
        ensure!(
            mode != Trim::On || scores != Scores::LiteLike,
            "--trim on needs per-base qualities, found only Lite-like Q3/Q30 reads"
        );
        Ok(Self {
            prefix,
            stats: Stats {
                mode,
                lite,
                scores,
                ..Default::default()
            },
        })
    }

    pub fn next(&mut self, reads: &mut Reads, f: &mut Fragment) -> Result<bool> {
        let stats = &mut self.stats;
        if stats.mode == Trim::Off {
            return reads.next_fragment_into(f);
        }
        loop {
            if let Some(first) = self.prefix.pop_front() {
                *f = first;
            } else if stats.lite {
                if !reads.next_sra_bases_into(f)? {
                    return Ok(false);
                }
            } else {
                if !reads.next_fragment_into(f)? {
                    return Ok(false);
                }
                for r in std::iter::once(&f.left).chain(&f.right) {
                    trim::check_qualities(r, stats.mode == Trim::On)?;
                }
            }
            for r in std::iter::once(&mut f.left).chain(&mut f.right) {
                stats.scores.mask(r);
                stats.without_scores += u64::from(r.qual.is_none());
                stats.raw_bases += r.seq.len() as u64;
            }
            if trim::prepare(
                f,
                true,
                |_, _, _| {},
                |clip| {
                    stats.adapter += clip.adapter as u64;
                    stats.poly_g += clip.poly_g as u64;
                    stats.quality += clip.quality as u64;
                    stats.quality_reads += u64::from(clip.quality > 0);
                },
            ) {
                return Ok(true);
            }
            stats.dropped_fragments += 1;
            stats.dropped_pairs += u64::from(f.right.is_some());
        }
    }
}
