//! Streaming library input. Keep the transcript/catalog Reader FASTX-only.
mod bam;
mod sra;

use std::io::{self, BufReader, BufWriter};
use std::path::Path;

use anyhow::{ensure, Context, Result};

use super::{normalized_pair_id, Reader, Record};

pub struct Fragment {
    pub left: Record,
    pub right: Option<Record>,
}

/// Budget for a prefix of whole fragments, before any trimming or filtering.
#[derive(Clone, Copy, Debug)]
pub enum ReadLimit {
    Reads(u64),
    Bases(u64),
}

impl ReadLimit {
    fn take(&mut self, fragment: &Fragment) -> bool {
        let (remaining, cost) = match self {
            Self::Reads(n) => (n, 1 + u64::from(fragment.right.is_some())),
            Self::Bases(n) => {
                let left = fragment.left.seq.len() as u64;
                let right = fragment.right.as_ref().map_or(0, |r| r.seq.len() as u64);
                (n, left + right)
            }
        };
        let fits = cost <= *remaining;
        // A rejected fragment ends this pass, even if a later one would fit.
        *remaining = remaining.saturating_sub(cost);
        fits
    }
}

#[derive(Default)]
pub struct Counts {
    pub pairs: u64,
    pub singles: u64,
    pub excluded: u64,
}

pub struct Reads {
    data: Data,
    remaining: Option<ReadLimit>,
    pub counts: Counts,
}

enum Data {
    Fastx(Reader, Option<Reader>, bool),
    Bam(Box<bam::Bam>),
    Sra(Box<sra::Sra>),
    Exhausted,
}

/// Check the native dependency before downloading a potentially large run.
pub fn check_vdb() -> Result<()> {
    sra::vdb::check_library()
}

pub fn is_archive(path: &Path) -> bool {
    ["sra", "sralite", "bam"].iter().any(|s| extension(path, s))
}

fn extension(path: &Path, ext: &str) -> bool {
    path.extension()
        .is_some_and(|s| s.eq_ignore_ascii_case(ext))
}

fn fastx(path: &Path) -> Result<Reader> {
    if path == Path::new("-") {
        Ok(Reader::from_bufread(Box::new(BufReader::new(io::stdin()))))
    } else {
        Reader::from_path(path)
    }
}

impl Reads {
    pub fn long(path: &Path) -> Result<Self> {
        Self::open(path, None, false, None, true)
    }

    pub fn short(
        path: &Path,
        right: Option<&Path>,
        interleaved: bool,
        scratch: Option<&Path>,
    ) -> Result<Self> {
        Self::open(path, right, interleaved, scratch, false)
    }

    fn open(
        path: &Path,
        right: Option<&Path>,
        interleaved: bool,
        scratch: Option<&Path>,
        long: bool,
    ) -> Result<Self> {
        ensure!(
            !interleaved || right.is_none(),
            "--interleaved cannot be combined with -2"
        );
        ensure!(
            !right.is_some_and(is_archive),
            "use -i alone for a BAM or SRA library"
        );
        ensure!(
            path != Path::new("-") || right != Some(path),
            "only one input can use stdin"
        );
        let data = if is_archive(path) {
            ensure!(
                right.is_none() && !interleaved,
                "BAM and SRA have their own layout, omit -2 and --interleaved"
            );
            if extension(path, "bam") {
                Data::Bam(Box::new(bam::Bam::open(path, scratch, long)?))
            } else {
                Data::Sra(Box::new(
                    sra::Sra::open(path).with_context(|| format!("open SRA {}", path.display()))?,
                ))
            }
        } else {
            Data::Fastx(fastx(path)?, right.map(fastx).transpose()?, interleaved)
        };
        Ok(Self {
            data,
            remaining: None,
            counts: Counts::default(),
        })
    }

    /// Apply an independent budget to this pass. None reads to EOF.
    pub fn with_limit(mut self, limit: Option<ReadLimit>) -> Self {
        self.remaining = limit;
        self
    }

    /// Record a non-seekable FASTX library from the start for a second pass.
    pub fn record_fastx(&mut self, scratch: Option<&Path>) -> Result<()> {
        let Data::Fastx(left, right, _) = &mut self.data else {
            anyhow::bail!("a second pass over BAM or SRA needs a regular file");
        };
        for reader in std::iter::once(left).chain(right) {
            let file = scratch.map_or_else(tempfile::tempfile, tempfile::tempfile_in)?;
            reader.prefix = Some(BufWriter::new(file));
        }
        Ok(())
    }

    /// Return a fresh pass only for a recorded library. Drop other handles now.
    pub fn into_replay(self) -> Result<Option<Self>> {
        let Data::Fastx(left, right, interleaved) = self.data else {
            return Ok(None);
        };
        if left.prefix.is_none() {
            return Ok(None);
        }
        Ok(Some(Self {
            data: Data::Fastx(
                left.replay()?,
                right.map(Reader::replay).transpose()?,
                interleaved,
            ),
            counts: Counts::default(),
            remaining: None,
        }))
    }

    /// The assembler uses spot boundaries from VDB, without the numeric
    /// identifiers. Other formats still need names for mate validation.
    pub fn omit_sra_spot_ids(&mut self) {
        if let Data::Sra(reader) = &mut self.data {
            reader.emit_ids = false;
        }
    }

    pub fn next_record(&mut self) -> Result<Option<Record>> {
        self.single(true)
    }

    /// Read one long insert for algorithms which only consume bases.
    /// Skip expanding SRA quality scores for this pass.
    pub fn next_sequence(&mut self) -> Result<Option<Vec<u8>>> {
        let Some(record) = self.single(false)? else {
            return Ok(None);
        };
        ensure!(
            !record.seq.is_empty(),
            "empty sequence in long-read input: {}",
            record.id
        );
        Ok(Some(record.seq))
    }

    fn single(&mut self, with_quality: bool) -> Result<Option<Record>> {
        let Some(fragment) = self.fragment(with_quality)? else {
            return Ok(None);
        };
        ensure!(
            fragment.right.is_none(),
            "expected one long insert per record, found paired reads"
        );
        Ok(Some(fragment.left))
    }

    pub fn next_fragment(&mut self) -> Result<Option<Fragment>> {
        self.fragment(true)
    }

    fn fragment(&mut self, with_quality: bool) -> Result<Option<Fragment>> {
        // Known paired layouts never need to inspect an out-of-budget mate.
        // Archives can mix singletons and pairs, so look at one fragment when
        // just one read remains, stopping permanently if it does not fit.
        if matches!(
            self.remaining,
            Some(ReadLimit::Reads(0) | ReadLimit::Bases(0))
        ) || (matches!(self.remaining, Some(ReadLimit::Reads(1)))
            && matches!(
                self.data,
                Data::Fastx(_, Some(_), _) | Data::Fastx(_, _, true)
            ))
        {
            return Ok(None);
        }
        let pair = self.counts.pairs + 1;
        let fragment = match &mut self.data {
            Data::Exhausted => return Ok(None),
            Data::Sra(reader) => {
                let Some(fragment) = reader.next(with_quality)? else {
                    // Release VDB blocks before graph construction or consensus
                    // continues with the buffered records.
                    self.data = Data::Exhausted;
                    return Ok(None);
                };
                fragment
            }
            Data::Bam(reader) => {
                let Some(fragment) = reader.next(&mut self.counts)? else {
                    return Ok(None);
                };
                fragment
            }
            Data::Fastx(reader, mate, interleaved) => {
                let left = reader.next_record()?;
                let right = if let Some(second) = mate {
                    let mate = second.next_record()?;
                    ensure!(
                        left.is_some() == mate.is_some(),
                        "mate files have different record counts at pair {pair}"
                    );
                    mate
                } else if *interleaved && left.is_some() {
                    Some(
                        reader
                            .next_record()?
                            .with_context(|| format!("missing interleaved mate at pair {pair}"))?,
                    )
                } else {
                    None
                };
                let Some(left) = left else { return Ok(None) };
                if let Some(r) = &right {
                    ensure!(
                        normalized_pair_id(&left.id) == normalized_pair_id(&r.id),
                        "mate ID mismatch at pair {pair}: {} and {}",
                        left.id,
                        r.id
                    );
                    if *interleaved {
                        ensure!(
                            !left.id.ends_with("/2") && !r.id.ends_with("/1"),
                            "interleaved reads out of order at pair {pair}"
                        );
                    }
                }
                Fragment { left, right }
            }
        };
        // FASTX replay has already recorded this candidate, including both
        // mates, in case it fits the next pass's budget.
        if self
            .remaining
            .as_mut()
            .is_some_and(|limit| !limit.take(&fragment))
        {
            return Ok(None);
        }
        if fragment.right.is_some() {
            self.counts.pairs += 1;
        } else {
            self.counts.singles += 1;
        }
        Ok(Some(fragment))
    }
}
