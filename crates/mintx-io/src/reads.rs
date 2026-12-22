//! Streaming library input. Keep the transcript/catalog Reader FASTX-only.
mod bam;

use std::io::{self, BufReader};
use std::path::Path;
use std::process::{Child, ChildStdout, Command, Stdio};

use anyhow::{bail, ensure, Context, Result};
use tempfile::TempDir;

use super::{normalized_pair_id, Reader, Record};

pub struct Fragment {
    pub left: Record,
    pub right: Option<Record>,
}

#[derive(Default)]
pub struct Counts {
    pub pairs: u64,
    pub singles: u64,
    pub excluded: u64,
}

pub struct Reads {
    data: Data,
    pub counts: Counts,
}

enum Data {
    Fastx(Reader, Option<Reader>, bool),
    Archive(Archive),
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
            let source = if extension(path, "bam") {
                Source::Bam(Box::new(bam::Bam::open(path, scratch, long)?))
            } else {
                let mut command = Command::new("fasterq-dump");
                command.args([
                    "--split-spot",
                    "--stdout",
                    "--skip-technical",
                    "--seq-defline",
                    "@$si/$ri",
                    "--qual-defline",
                    "+",
                    "-e",
                    "1",
                    "-t",
                ]);
                let (process, stdout) = Converter::start(command, path, scratch, "fasterq-dump")?;
                Source::Sra(
                    Reader::from_bufread(Box::new(BufReader::with_capacity(128 * 1024, stdout))),
                    process,
                )
            };
            Data::Archive(Archive {
                source,
                pending: None,
            })
        } else {
            Data::Fastx(fastx(path)?, right.map(fastx).transpose()?, interleaved)
        };
        Ok(Self {
            data,
            counts: Counts::default(),
        })
    }

    pub fn next_record(&mut self) -> Result<Option<Record>> {
        let Some(fragment) = self.next_fragment()? else {
            return Ok(None);
        };
        ensure!(
            fragment.right.is_none(),
            "expected one long insert per record, found paired reads"
        );
        Ok(Some(fragment.left))
    }

    pub fn next_fragment(&mut self) -> Result<Option<Fragment>> {
        let pair = self.counts.pairs + 1;
        let fragment = match &mut self.data {
            Data::Archive(archive) => {
                let Some(fragment) = archive.next(&mut self.counts)? else {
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
        if fragment.right.is_some() {
            self.counts.pairs += 1;
        } else {
            self.counts.singles += 1;
        }
        Ok(Some(fragment))
    }
}

// A successful EOF is meaningful only if the producer also exited cleanly.
// Reap it on early parse errors and on memory-limit failures too.
struct Converter {
    child: Option<Child>,
    tool: &'static str,
    _dir: TempDir,
}

impl Converter {
    fn start(
        mut command: Command,
        input: &Path,
        scratch: Option<&Path>,
        tool: &'static str,
    ) -> Result<(Self, ChildStdout)> {
        let path = input
            .canonicalize()
            .with_context(|| format!("open {}", input.display()))?;
        let dir = match scratch {
            Some(p) => tempfile::tempdir_in(p)?,
            None => tempfile::tempdir()?,
        };
        let temp = if tool == "samtools" {
            dir.path().join("collate")
        } else {
            dir.path().to_owned()
        };
        let mut child = command
            .arg(temp)
            .arg(path)
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .spawn()
            .with_context(|| {
                format!(
                    "start {tool} for {}. Check that {tool} is on PATH",
                    input.display()
                )
            })?;
        let stdout = child.stdout.take().unwrap();
        Ok((
            Self {
                child: Some(child),
                tool,
                _dir: dir,
            },
            stdout,
        ))
    }

    fn finish(&mut self) -> Result<()> {
        if let Some(mut child) = self.child.take() {
            let status = child.wait()?;
            ensure!(status.success(), "{} failed ({status})", self.tool);
        }
        Ok(())
    }
}

impl Drop for Converter {
    fn drop(&mut self) {
        if let Some(mut child) = self.child.take() {
            let _ = child.kill();
            let _ = child.wait();
        }
    }
}

enum Source {
    Bam(Box<bam::Bam>),
    Sra(Reader, Converter),
}

struct Archive {
    source: Source,
    pending: Option<Segment>,
}

struct Segment {
    record: Record,
    // Zero denotes an unsegmented BAM record. SRA read indices can
    // skip technical reads, so preserve their order within each spot.
    order: u32,
}

impl Archive {
    fn read(&mut self, counts: &mut Counts) -> Result<Option<Segment>> {
        match &mut self.source {
            Source::Bam(reader) => reader.read(counts),
            Source::Sra(reader, converter) => {
                let Some(mut record) = reader.next_record()? else {
                    converter.finish()?;
                    return Ok(None);
                };
                let (spot, index) = record
                    .id
                    .rsplit_once('/')
                    .context("missing SRA spot/read index")?;
                ensure!(
                    !spot.is_empty() && record.qual.is_some(),
                    "invalid SRA FASTQ"
                );
                let order = index.parse::<u32>().context("invalid SRA read index")?;
                ensure!(order > 0, "zero SRA read index");
                record.id.truncate(spot.len());
                Ok(Some(Segment { record, order }))
            }
        }
    }

    fn next(&mut self, counts: &mut Counts) -> Result<Option<Fragment>> {
        let first = match self.pending.take() {
            Some(s) => s,
            None => match self.read(counts)? {
                Some(s) => s,
                None => return Ok(None),
            },
        };
        let mut fragment = Fragment {
            left: first.record,
            right: None,
        };
        if first.order == 0 {
            return Ok(Some(fragment));
        }
        self.pending = self.read(counts)?;
        if self
            .pending
            .as_ref()
            .is_none_or(|s| s.record.id != fragment.left.id)
        {
            if let Source::Bam(ref b) = self.source {
                ensure!(
                    b.grouped,
                    "missing adjacent mate for {}. Group BAM by name with samtools collate",
                    fragment.left.id
                );
            }
            return Ok(Some(fragment));
        }
        let second = self.pending.take().unwrap();
        ensure!(
            second.order > 0 && first.order != second.order,
            "ambiguous mate flags for {}",
            fragment.left.id
        );
        let mut mate = second.record;
        if first.order > second.order {
            std::mem::swap(&mut fragment.left, &mut mate);
        }
        fragment.right = Some(mate);
        self.pending = self.read(counts)?;
        if self
            .pending
            .as_ref()
            .is_some_and(|s| s.record.id == fragment.left.id)
        {
            bail!(
                "more than two primary biological reads for {}",
                fragment.left.id
            );
        }
        Ok(Some(fragment))
    }
}
