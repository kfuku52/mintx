//! Streaming library input. Keep the transcript/catalog Reader FASTX-only.
mod bam;
mod fingerprint;
mod sra;

pub use fingerprint::GzipFingerprint;
pub use sra::vdb::offline_vdb;
#[cfg(unix)]
pub use sra::vdb::vdb_library_path;

use std::cell::RefCell;
use std::io::{self, BufReader, BufWriter};
use std::path::{Path, PathBuf};
use std::rc::Rc;

use anyhow::{ensure, Context, Result};

use super::{normalized_pair_id, MateCheck, Reader, Record};

#[derive(Default)]
pub struct Fragment {
    pub left: Record,
    pub right: Option<Record>,
}

/// Budget for a prefix of whole fragments, before any trimming or filtering.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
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
    check_mates: bool,
    previous_mate: Option<(String, u8)>,
    paired_labels: [bool; 2],
    pub counts: Counts,
}

type NextFragment = dyn FnMut(&mut Fragment) -> Result<bool>;

enum Data {
    Stream {
        next: Box<NextFragment>,
        started: bool,
    },
    Fastx(Reader, Option<Reader>, bool),
    Bam(Box<bam::Bam>),
    Sra(Box<sra::Sra>),
    LongRuns(Box<LongRuns>),
    Exhausted,
}

type Observe = dyn FnMut(usize, Option<&Record>, &Counts) -> Result<()>;

struct LongSource {
    paths: Vec<PathBuf>,
    observe: RefCell<Box<Observe>>,
}

thread_local! {
    static LONG_SOURCE: RefCell<Option<Rc<LongSource>>> = const { RefCell::new(None) };
}

/// Scope a multi-run library to synchronous, path-based long-read engines.
/// Each Reads::long open of the first path on this thread starts a fresh
/// pass, including opens internal to polishing. The caller must validate
/// all run paths against its outputs. Observe each insert before handoff
/// and None at each run's EOF, with that run's counts. SRA is bases only.
pub fn with_long_runs<T>(
    paths: Vec<PathBuf>,
    observe: impl FnMut(usize, Option<&Record>, &Counts) -> Result<()> + 'static,
    run: impl FnOnce() -> Result<T>,
) -> Result<T> {
    struct Scope;
    impl Drop for Scope {
        fn drop(&mut self) {
            LONG_SOURCE.take();
        }
    }
    ensure!(!paths.is_empty(), "empty long library");
    ensure!(
        LONG_SOURCE.with_borrow(Option::is_none),
        "nested long libraries"
    );
    LONG_SOURCE.set(Some(Rc::new(LongSource {
        paths,
        observe: RefCell::new(Box::new(observe)),
    })));
    let _scope = Scope;
    run()
}

struct LongRuns {
    source: Rc<LongSource>,
    index: usize,
    current: Option<Reads>,
}

impl LongRuns {
    fn next(&mut self, f: &mut Fragment, counts: &mut Counts) -> Result<bool> {
        while let Some(path) = self.source.paths.get(self.index) {
            if self.current.is_none() {
                let mut reader = Reads::open(path, None, false, None, true)
                    .with_context(|| format!("open long run {}", path.display()))?;
                reader.check_mate_order();
                self.current = Some(reader);
            }
            let reader = self.current.as_mut().unwrap();
            let present = match &mut reader.data {
                Data::Bam(bam) => bam.read_insert(&mut reader.counts, f),
                _ => reader.read_into(false, f),
            }
            .with_context(|| format!("reading long run {}", path.display()))?;
            ensure!(
                !present || f.right.is_none(),
                "paired reads in long run {}",
                path.display()
            );
            (self.source.observe.borrow_mut())(
                self.index,
                present.then_some(&f.left),
                &reader.counts,
            )
            .with_context(|| format!("checking long run {}", path.display()))?;
            if present {
                return Ok(true);
            }
            counts.excluded += reader.counts.excluded;
            self.current = None;
            self.index += 1;
        }
        Ok(false)
    }
}

/// Check the native dependency before downloading a potentially large run.
pub fn check_vdb() -> Result<()> {
    sra::vdb::check_library()
}

pub fn is_archive(path: &Path) -> bool {
    extension(path, "sra") || is_sra_lite(path) || extension(path, "bam")
}

/// Declared Lite archives have per-read scores, even before a VDB cursor is opened.
pub fn is_sra_lite(path: &Path) -> bool {
    extension(path, "sralite")
}

fn extension(path: &Path, ext: &str) -> bool {
    path.extension()
        .is_some_and(|s| s.eq_ignore_ascii_case(ext))
}

/// Check the library layout without opening any files or consuming stdin.
pub fn validate_layout(path: &Path, right: Option<&Path>, interleaved: bool) -> Result<()> {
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
    ensure!(
        !is_archive(path) || (right.is_none() && !interleaved),
        "BAM and SRA have their own layout, omit -2 and --interleaved"
    );
    Ok(())
}

/// SRA Lite lacks the per-base scores required for quality trimming.
pub fn validate_trim_quality(path: &Path, trim_quality: bool) -> Result<()> {
    ensure!(
        !trim_quality || !is_sra_lite(path),
        "--trim-quality needs per-base qualities, unavailable in SRA Lite"
    );
    Ok(())
}

fn fastx(path: &Path) -> Result<Reader> {
    if path == Path::new("-") {
        Ok(Reader::from_bufread(Box::new(BufReader::new(io::stdin()))))
    } else if extension(path, "bz2") {
        let file = std::fs::File::open(path).with_context(|| format!("open {}", path.display()))?;
        Ok(Reader::from_bufread(Box::new(BufReader::with_capacity(
            128 << 10,
            bzip2::read::MultiBzDecoder::new(file),
        ))))
    } else {
        Reader::from_path(path)
    }
}

impl Reads {
    /// A single pass over whole fragments. The producer owns its inputs
    /// and fills both mates before yielding, just like the archive readers.
    /// Each supplied quality vector must have one score per base.
    pub fn from_fragments(next: impl FnMut(&mut Fragment) -> Result<bool> + 'static) -> Self {
        Self {
            data: Data::Stream {
                next: Box::new(next),
                started: false,
            },
            remaining: None,
            check_mates: false,
            previous_mate: None,
            paired_labels: [false; 2],
            counts: Counts::default(),
        }
    }

    pub fn is_stream(&self) -> bool {
        matches!(self.data, Data::Stream { .. })
    }

    /// Whether the fragment producer has yet to be called. Changing a
    /// budget cannot rewind a call that failed or yielded an oversized pair.
    pub fn is_fresh_stream(&self) -> bool {
        matches!(self.data, Data::Stream { started: false, .. })
    }

    pub fn long(path: &Path) -> Result<Self> {
        if let Some(source) =
            LONG_SOURCE.with_borrow(|s| s.as_ref().filter(|s| s.paths[0] == path).cloned())
        {
            return Ok(Self {
                data: Data::LongRuns(Box::new(LongRuns {
                    source,
                    index: 0,
                    current: None,
                })),
                remaining: None,
                check_mates: false,
                previous_mate: None,
                paired_labels: [false; 2],
                counts: Counts::default(),
            });
        }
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

    /// Open an explicitly identified archive, including the canonical
    /// target of a removed .sra or .sralite symlink without that suffix.
    pub fn sra(path: &Path) -> Result<Self> {
        let source =
            sra::Sra::open(path).with_context(|| format!("open SRA {}", path.display()))?;
        Ok(Self::from_data(Data::Sra(Box::new(source))))
    }

    /// Read a known long-read BAM without collation, even if the retained
    /// target of a removed .bam symlink has a different suffix.
    pub fn long_bam(path: &Path) -> Result<Self> {
        Self::bam(path, None, true)
    }

    fn bam(path: &Path, scratch: Option<&Path>, long: bool) -> Result<Self> {
        let source = bam::Bam::open(path, scratch, long)?;
        Ok(Self::from_data(Data::Bam(Box::new(source))))
    }

    fn open(
        path: &Path,
        right: Option<&Path>,
        interleaved: bool,
        scratch: Option<&Path>,
        long: bool,
    ) -> Result<Self> {
        validate_layout(path, right, interleaved)?;
        if is_archive(path) {
            if extension(path, "bam") {
                return Self::bam(path, scratch, long);
            }
            return Self::sra(path);
        }
        Ok(Self::from_data(Data::Fastx(
            fastx(path)?,
            right.map(fastx).transpose()?,
            interleaved,
        )))
    }

    fn from_data(data: Data) -> Self {
        Self {
            data,
            remaining: None,
            check_mates: false,
            previous_mate: None,
            paired_labels: [false; 2],
            counts: Counts::default(),
        }
    }

    /// Require explicit FASTQ mate labels, when present, to agree with
    /// their position in paired inputs. Reject labeled pairs in SE inputs.
    pub fn check_mate_order(&mut self) {
        self.check_mates = true;
    }

    /// Slash or CASAVA label (1 or 2) of the last successfully read SE
    /// FASTQ record, when mate checking is enabled. Unlabeled reads clear it.
    pub fn single_mate_label(&self) -> Option<u8> {
        self.previous_mate.as_ref().map(|&(_, label)| label)
    }

    /// Which ends of the last successfully checked FASTQ pair had an
    /// explicit slash or CASAVA label agreeing with their position.
    pub fn paired_mate_labels(&self) -> [bool; 2] {
        self.paired_labels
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
            check_mates: self.check_mates,
            previous_mate: None,
            paired_labels: [false; 2],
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
        let mut fragment = Fragment::default();
        Ok(self
            .read_into(with_quality, &mut fragment)?
            .then_some(fragment))
    }

    /// Like [`Self::next_fragment`], reusing storage for buffered FASTQ and SRA reads.
    /// Only use the contents of `fragment` when this returns `Ok(true)`.
    pub fn next_fragment_into(&mut self, fragment: &mut Fragment) -> Result<bool> {
        self.read_into(true, fragment)
    }

    /// Read a biological spot without asking VDB for synthetic qualities.
    pub fn next_sra_bases_into(&mut self, fragment: &mut Fragment) -> Result<bool> {
        ensure!(
            matches!(self.data, Data::Sra(_) | Data::Exhausted),
            "expected SRA source"
        );
        self.read_into(false, fragment)
    }

    fn read_into(&mut self, with_quality: bool, fragment: &mut Fragment) -> Result<bool> {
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
            return Ok(false);
        }
        let pair = self.counts.pairs + 1;
        match &mut self.data {
            Data::Exhausted => return Ok(false),
            Data::LongRuns(runs) => {
                if !runs.next(fragment, &mut self.counts)? {
                    self.data = Data::Exhausted;
                    return Ok(false);
                }
            }
            Data::Stream { next, started } => {
                *started = true;
                if !next(fragment)? {
                    self.data = Data::Exhausted;
                    return Ok(false);
                }
                for (i, read) in std::iter::once(&fragment.left)
                    .chain(&fragment.right)
                    .enumerate()
                {
                    if let Some(qual) = &read.qual {
                        ensure!(
                            qual.len() == read.seq.len(),
                            "streamed mate {} has {} bases and {} quality scores",
                            i + 1,
                            read.seq.len(),
                            qual.len()
                        );
                    }
                }
            }
            Data::Sra(reader) => {
                if !reader.next_into(with_quality, fragment)? {
                    // Release VDB blocks before graph construction or consensus
                    // continues with the buffered records.
                    self.data = Data::Exhausted;
                    return Ok(false);
                }
            }
            Data::Bam(reader) => {
                let Some(next) = reader.next(&mut self.counts)? else {
                    return Ok(false);
                };
                *fragment = next;
            }
            Data::Fastx(reader, mate, interleaved) => {
                let left = &mut fragment.left;
                let check = self.check_mates.then(|| {
                    if mate.is_some() || *interleaved {
                        MateCheck::Paired(1, &mut self.paired_labels[0])
                    } else {
                        MateCheck::Single(&mut self.previous_mate)
                    }
                });
                let present = reader.next_record_into(left, check).with_context(|| {
                    if mate.is_some() || *interleaved {
                        format!("reading first mate of pair {pair}")
                    } else {
                        format!("FASTA/FASTQ read {}", self.counts.singles + 1)
                    }
                })?;
                let second_mate = || format!("reading second mate of pair {pair}");
                if let Some(second) = mate {
                    let right = fragment.right.get_or_insert_with(Record::default);
                    let has_mate = second
                        .next_record_into(
                            right,
                            self.check_mates
                                .then_some(MateCheck::Paired(2, &mut self.paired_labels[1])),
                        )
                        .with_context(second_mate)?;
                    ensure!(
                        present == has_mate,
                        "mate files have different record counts at pair {pair}"
                    );
                } else if *interleaved && present {
                    let right = fragment.right.get_or_insert_with(Record::default);
                    ensure!(
                        reader
                            .next_record_into(
                                right,
                                self.check_mates
                                    .then_some(MateCheck::Paired(2, &mut self.paired_labels[1]))
                            )
                            .with_context(second_mate)?,
                        "missing interleaved mate at pair {pair}"
                    );
                } else {
                    fragment.right = None;
                }
                if !present {
                    return Ok(false);
                }
                if let Some(r) = &fragment.right {
                    let left_id = normalized_pair_id(&left.id);
                    let right_id = normalized_pair_id(&r.id);
                    ensure!(
                        !left_id.trim().is_empty() && !right_id.trim().is_empty(),
                        "missing mate ID at pair {pair}"
                    );
                    ensure!(
                        left_id == right_id,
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
            }
        }
        // FASTX replay has already recorded this candidate, including both
        // mates, in case it fits the next pass's budget.
        if self
            .remaining
            .as_mut()
            .is_some_and(|limit| !limit.take(fragment))
        {
            return Ok(false);
        }
        if fragment.right.is_some() {
            self.counts.pairs += 1;
        } else {
            self.counts.singles += 1;
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn long_scope_reopens_in_order_and_releases_on_error() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let a = dir.path().join("a.fa");
        let b = dir.path().join("b.fa");
        std::fs::write(&a, ">a\nACGT\n")?;
        std::fs::write(&b, ">b\nGTCA\n")?;
        let read = |path: &Path| -> Result<Vec<Vec<u8>>> {
            let mut reads = Reads::long(path)?;
            let mut result = Vec::new();
            while let Some(seq) = reads.next_sequence()? {
                result.push(seq);
            }
            Ok(result)
        };
        let err = with_long_runs(
            vec![a.clone(), b.clone()],
            |_, _, _| Ok(()),
            || -> Result<()> {
                for _ in 0..2 {
                    assert_eq!(read(&a)?, [b"ACGT", b"GTCA"]);
                }
                assert_eq!(read(&b)?, [b"GTCA"]);
                assert_eq!(
                    std::thread::scope(|s| s.spawn(|| read(&a)).join().unwrap())?,
                    [b"ACGT"]
                );
                anyhow::bail!("interrupted")
            },
        )
        .unwrap_err();
        assert_eq!(err.to_string(), "interrupted");
        assert_eq!(read(&a)?, [b"ACGT"]);
        Ok(())
    }

    #[test]
    fn reused_pair_survives_fastq_fasta_transitions_and_replays_a_rejected_pair() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("pairs");
        std::fs::write(
            &path,
            concat!(
                "@long/1 desc\nacguac\n+\n123456\n@long/2\nACGT\n+\n!@@!\n",
                ">a/1\nau\n>a/2\ncn\n",
                "@β/1\r\nga\r\n+\r\n !\r\n@β/2\nc\nu\n+\nI\nJ\n",
                "@wrong/1\nA\n+\n!\n@mate/2\nT\n+\n!\n",
            ),
        )?;
        let mut reads =
            Reads::short(&path, None, true, None)?.with_limit(Some(ReadLimit::Bases(17)));
        reads.record_fastx(None)?;
        let mut pair = Fragment::default();
        assert!(reads.next_fragment_into(&mut pair)?);
        assert_eq!(pair.left.seq, b"ACGTAC");
        assert_eq!(
            pair.right.as_ref().unwrap().qual.as_deref(),
            Some(&b"!@@!"[..])
        );
        assert!(reads.next_fragment_into(&mut pair)?);
        assert_eq!(pair.left.seq, b"AT");
        assert_eq!(pair.left.qual, None);
        assert_eq!(pair.right.as_ref().unwrap().qual, None);
        assert!(!reads.next_fragment_into(&mut pair)?);
        assert!(!reads.next_fragment_into(&mut pair)?);
        assert_eq!(reads.counts.pairs, 2);

        let mut replay = reads.into_replay()?.unwrap();
        for _ in 0..3 {
            assert!(replay.next_fragment_into(&mut pair)?);
        }
        assert_eq!(pair.left.id, "β/1");
        assert_eq!(pair.left.seq, b"GA");
        assert_eq!(pair.left.qual.as_deref(), Some(&b" !"[..]));
        let mate = pair.right.as_ref().unwrap();
        assert_eq!(mate.seq, b"CT");
        assert_eq!(mate.qual.as_deref(), Some(&b"IJ"[..]));
        let err = replay.next_fragment_into(&mut pair).unwrap_err();
        assert_eq!(
            err.to_string(),
            "mate ID mismatch at pair 4: wrong/1 and mate/2"
        );
        Ok(())
    }
}
