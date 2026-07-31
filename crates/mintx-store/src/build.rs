use std::cmp::Reverse;
use std::collections::BinaryHeap;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

use anyhow::{bail, Context, Result};

use crate::format::{
    self, Manifest, PageMeta, SeedEntry, SpoolRecord, PAGE_FRAME_HEADER_LEN, POSTINGS_HEADER_LEN,
    READ_HEADER_LEN,
};
use crate::{closed_syncmer_seeds, BuildStats, PairId, Record, StoreConfig, StorePaths};

/// Streaming builder for a paired-read store.
///
/// The destination must not exist.  All visible files are assembled in a
/// hidden sibling directory and the directory is renamed to the destination
/// only after every file and the manifest have been flushed.
pub struct StoreBuilder {
    config: StoreConfig,
    output: PathBuf,
    staging: PathBuf,
    reads: Option<BufWriter<File>>,
    pages: Option<BufWriter<File>>,
    spool: Option<BufWriter<File>>,
    reads_position: u64,
    pair_count: u64,
    page_count: u64,
    posting_observations: u64,
    page_first_pair: u64,
    page_offsets: Vec<u32>,
    page_records: Vec<u8>,
    poisoned: bool,
    published: bool,
}

impl StoreBuilder {
    pub fn create(output_dir: impl AsRef<Path>, config: StoreConfig) -> Result<Self> {
        config.validate()?;
        let output = output_dir.as_ref().to_path_buf();
        if output.as_os_str().is_empty() {
            bail!("paired-read store destination must not be empty");
        }
        if path_entry_exists(&output)? {
            bail!(
                "paired-read store destination already exists: {}",
                output.display()
            );
        }
        let parent = nonempty_parent(&output);
        fs::create_dir_all(parent).with_context(|| {
            format!(
                "failed to create paired-read store parent {}",
                parent.display()
            )
        })?;
        let staging = create_staging_dir(parent, &output)?;
        let paths = StorePaths::new(&staging);

        let initialize = || -> Result<(BufWriter<File>, BufWriter<File>, BufWriter<File>)> {
            let mut reads =
                BufWriter::with_capacity(config.io_buffer_bytes, File::create(&paths.reads)?);
            format::write_read_header(&mut reads)?;
            let mut pages =
                BufWriter::with_capacity(config.io_buffer_bytes, File::create(&paths.pages)?);
            format::write_page_index_header(&mut pages, 0, 0)?;
            let spool = BufWriter::with_capacity(
                config.io_buffer_bytes,
                File::create(staging.join(format::SPOOL_FILE))?,
            );
            Ok((reads, pages, spool))
        };
        let (reads, pages, spool) = match initialize() {
            Ok(files) => files,
            Err(error) => {
                let _ = fs::remove_dir_all(&staging);
                return Err(error).context("failed to initialize paired-read store");
            }
        };

        Ok(Self {
            config,
            output,
            staging,
            reads: Some(reads),
            pages: Some(pages),
            spool: Some(spool),
            reads_position: READ_HEADER_LEN,
            pair_count: 0,
            page_count: 0,
            posting_observations: 0,
            page_first_pair: 0,
            page_offsets: vec![0],
            page_records: Vec::with_capacity(4096),
            poisoned: false,
            published: false,
        })
    }

    pub fn config(&self) -> &StoreConfig {
        &self.config
    }

    pub fn pair_count(&self) -> u64 {
        self.pair_count
    }

    /// Store a complete pair while preserving identifiers, sequences, and
    /// qualities exactly as supplied.
    pub fn push_records(&mut self, left: &Record, right: &Record) -> Result<PairId> {
        if self.poisoned {
            bail!("paired-read store builder is poisoned by an earlier I/O error");
        }
        self.validate_records(left, right)?;
        if self.pair_count == u64::MAX {
            bail!("paired-read store cannot contain more than 2^64-1 pairs");
        }

        let encoded_len = format::encoded_pair_len(left, right)?;
        let mut encoded = Vec::with_capacity(encoded_len);
        format::encode_pair(left, right, &mut encoded)?;
        debug_assert_eq!(encoded.len(), encoded_len);

        let mut seeds = closed_syncmer_seeds(&left.seq, self.config.seeds)
            .into_iter()
            .map(|seed| seed.key)
            .collect::<Vec<_>>();
        seeds.extend(
            closed_syncmer_seeds(&right.seq, self.config.seeds)
                .into_iter()
                .map(|seed| seed.key),
        );
        seeds.sort_unstable();
        seeds.dedup();

        let pair_id = PairId(self.pair_count);
        let commit = self.commit_pair(pair_id, &encoded, &seeds);
        if commit.is_err() {
            self.poisoned = true;
        }
        commit.map(|()| pair_id)
    }

    /// Convenience path for sequence-only callers.  Deterministic synthetic
    /// identifiers are retained in the page store and qualities are absent.
    pub fn push_pair(&mut self, left: &[u8], right: &[u8]) -> Result<PairId> {
        let pair = self.pair_count;
        let left = Record {
            id: format!("pair_{pair}/1"),
            seq: left.to_vec(),
            qual: None,
        };
        let right = Record {
            id: format!("pair_{pair}/2"),
            seq: right.to_vec(),
            qual: None,
        };
        self.push_records(&left, &right)
    }

    pub fn finish(mut self) -> Result<BuildStats> {
        if self.poisoned {
            bail!("cannot finish a poisoned paired-read store builder");
        }
        self.flush_page()?;
        self.finish_primary_files()?;

        let spool_path = self.staging.join(format::SPOOL_FILE);
        let spool_bytes = spool_path.metadata()?.len();
        let expected_spool_bytes = self
            .posting_observations
            .checked_mul(format::SPOOL_RECORD_LEN)
            .ok_or_else(|| anyhow::anyhow!("posting spool length overflows"))?;
        if spool_bytes != expected_spool_bytes {
            bail!("posting spool length mismatch: {spool_bytes} != {expected_spool_bytes}");
        }
        let runs_dir = self.staging.join(".sort-runs");
        fs::create_dir(&runs_dir)?;
        let run_count = generate_sorted_runs(
            &spool_path,
            &runs_dir,
            self.config.max_sort_records,
            self.config.io_buffer_bytes,
        )?;
        let sorted = collapse_runs(
            &runs_dir,
            run_count,
            self.config.merge_fan_in,
            self.config.io_buffer_bytes,
        )?;
        let (distinct_seeds, postings) = self.write_final_indexes(sorted.as_deref())?;

        if let Some(path) = sorted {
            fs::remove_file(path)?;
        }
        fs::remove_file(&spool_path)?;
        fs::remove_dir_all(&runs_dir)?;

        let paths = StorePaths::new(&self.staging);
        let sizes = [
            file_len(&paths.reads)?,
            file_len(&paths.pages)?,
            file_len(&paths.seeds)?,
            file_len(&paths.postings)?,
        ];
        let manifest = Manifest::from_build(
            &self.config,
            self.pair_count,
            self.page_count,
            distinct_seeds,
            postings,
            sizes,
        );
        format::write_manifest(&paths.manifest, manifest)?;
        sync_directory(&self.staging)?;

        // Re-check immediately before publication.  rename(2) also refuses to
        // replace a nonempty destination directory on supported platforms.
        if path_entry_exists(&self.output)? {
            bail!(
                "paired-read store destination appeared during build: {}",
                self.output.display()
            );
        }
        fs::rename(&self.staging, &self.output).with_context(|| {
            format!(
                "failed to atomically publish paired-read store {}",
                self.output.display()
            )
        })?;
        sync_directory(nonempty_parent(&self.output))?;
        self.published = true;

        let manifest_bytes = file_len(&self.output.join(format::MANIFEST_FILE))?;
        let store_bytes = sizes
            .iter()
            .copied()
            .sum::<u64>()
            .saturating_add(manifest_bytes);
        Ok(BuildStats {
            pairs: self.pair_count,
            pages: self.page_count,
            distinct_seeds,
            postings,
            spool_bytes,
            reads_bytes: sizes[0],
            page_index_bytes: sizes[1],
            seed_index_bytes: sizes[2],
            postings_bytes: sizes[3],
            store_bytes,
        })
    }

    fn validate_records(&self, left: &Record, right: &Record) -> Result<()> {
        for (mate, record) in [("left", left), ("right", right)] {
            if record.id.len() > self.config.max_record_id_len {
                bail!(
                    "{mate} record ID length {} exceeds configured maximum {}",
                    record.id.len(),
                    self.config.max_record_id_len
                );
            }
            if record.seq.len() > self.config.max_read_len {
                bail!(
                    "{mate} read length {} exceeds configured maximum {}",
                    record.seq.len(),
                    self.config.max_read_len
                );
            }
            if record
                .qual
                .as_ref()
                .is_some_and(|qual| qual.len() != record.seq.len())
            {
                bail!("{mate} sequence/quality length mismatch");
            }
        }
        if mintx_io::normalized_pair_id(&left.id) != mintx_io::normalized_pair_id(&right.id) {
            bail!(
                "paired record IDs differ at pair {}: {} != {}",
                self.pair_count,
                left.id,
                right.id
            );
        }
        let encoded_len = format::encoded_pair_len(left, right)?;
        if encoded_len
            .checked_add(8)
            .is_none_or(|payload| payload > self.config.page_target_bytes)
        {
            bail!(
                "encoded pair requires {} bytes and does not fit page_target_bytes {}",
                encoded_len + 8,
                self.config.page_target_bytes
            );
        }
        Ok(())
    }

    fn commit_pair(
        &mut self,
        pair_id: PairId,
        encoded: &[u8],
        seeds: &[crate::SeedKey],
    ) -> Result<()> {
        let new_offset_count = self.page_offsets.len() + 1;
        let new_payload = new_offset_count
            .checked_mul(4)
            .and_then(|value| value.checked_add(self.page_records.len()))
            .and_then(|value| value.checked_add(encoded.len()))
            .ok_or_else(|| anyhow::anyhow!("page payload length overflows"))?;
        if self.page_offsets.len() > 1 && new_payload > self.config.page_target_bytes {
            self.flush_page()?;
        }

        let spool = self
            .spool
            .as_mut()
            .ok_or_else(|| anyhow::anyhow!("paired-read store builder is already finished"))?;
        for &seed in seeds {
            format::write_spool_record(
                spool,
                SpoolRecord {
                    key: seed.bits(),
                    pair_id: pair_id.0,
                },
            )?;
        }
        self.posting_observations = self
            .posting_observations
            .checked_add(seeds.len() as u64)
            .ok_or_else(|| anyhow::anyhow!("posting count overflows u64"))?;

        self.page_records.extend_from_slice(encoded);
        self.page_offsets.push(
            u32::try_from(self.page_records.len()).context("page record offsets exceed u32")?,
        );
        self.pair_count += 1;
        Ok(())
    }

    fn flush_page(&mut self) -> Result<()> {
        let pair_count = self.page_offsets.len().saturating_sub(1);
        if pair_count == 0 {
            return Ok(());
        }
        let offsets_bytes = self
            .page_offsets
            .len()
            .checked_mul(4)
            .ok_or_else(|| anyhow::anyhow!("page offsets overflow"))?;
        let payload_len = offsets_bytes
            .checked_add(self.page_records.len())
            .ok_or_else(|| anyhow::anyhow!("page payload overflows"))?;
        if payload_len > self.config.page_target_bytes {
            bail!(
                "internal page payload {} exceeds configured target {}",
                payload_len,
                self.config.page_target_bytes
            );
        }

        let mut checksum = crc32fast::Hasher::new();
        for &offset in &self.page_offsets {
            checksum.update(&offset.to_le_bytes());
        }
        checksum.update(&self.page_records);
        let checksum = checksum.finalize();
        let meta = PageMeta {
            page_id: self.page_count,
            first_pair_id: self.page_first_pair,
            pair_count: u32::try_from(pair_count).context("too many pairs in one page")?,
            payload_len: u32::try_from(payload_len).context("page payload exceeds u32")?,
            file_offset: self.reads_position,
            frame_len: PAGE_FRAME_HEADER_LEN + payload_len as u64,
        };

        let reads = self
            .reads
            .as_mut()
            .ok_or_else(|| anyhow::anyhow!("paired-read store builder is already finished"))?;
        format::write_page_frame_header(reads, meta, checksum)?;
        for &offset in &self.page_offsets {
            format::write_u32(reads, offset)?;
        }
        reads.write_all(&self.page_records)?;
        let pages = self
            .pages
            .as_mut()
            .ok_or_else(|| anyhow::anyhow!("paired-read store builder is already finished"))?;
        format::write_page_meta(pages, meta)?;

        self.reads_position += meta.frame_len;
        self.page_count += 1;
        self.page_first_pair = self.pair_count;
        self.page_offsets.clear();
        self.page_offsets.push(0);
        self.page_records.clear();
        Ok(())
    }

    fn finish_primary_files(&mut self) -> Result<()> {
        let mut reads = self
            .reads
            .take()
            .ok_or_else(|| anyhow::anyhow!("read store is already closed"))?;
        reads.flush()?;
        reads.get_ref().sync_all()?;

        let mut pages = self
            .pages
            .take()
            .ok_or_else(|| anyhow::anyhow!("page index is already closed"))?;
        pages.flush()?;
        pages.seek(SeekFrom::Start(0))?;
        format::write_page_index_header(&mut pages, self.page_count, self.pair_count)?;
        pages.flush()?;
        pages.get_ref().sync_all()?;

        let mut spool = self
            .spool
            .take()
            .ok_or_else(|| anyhow::anyhow!("posting spool is already closed"))?;
        spool.flush()?;
        spool.get_ref().sync_all()?;
        Ok(())
    }

    fn write_final_indexes(&self, sorted: Option<&Path>) -> Result<(u64, u64)> {
        let paths = StorePaths::new(&self.staging);
        let mut seeds =
            BufWriter::with_capacity(self.config.io_buffer_bytes, File::create(&paths.seeds)?);
        format::write_seed_index_header(&mut seeds, self.config.seeds, 0, self.pair_count)?;
        let mut postings =
            BufWriter::with_capacity(self.config.io_buffer_bytes, File::create(&paths.postings)?);
        format::write_postings_header(&mut postings)?;

        let mut distinct = 0_u64;
        let mut posting_count = 0_u64;
        let mut posting_position = POSTINGS_HEADER_LEN;
        if let Some(sorted) = sorted {
            let mut reader =
                BufReader::with_capacity(self.config.io_buffer_bytes, File::open(sorted)?);
            let mut current_key = None::<u128>;
            let mut current_offset = posting_position;
            let mut current_bytes = 0_u64;
            let mut current_count = 0_u64;
            let mut previous_pair = 0_u64;
            let mut current_crc = crc32fast::Hasher::new();

            while let Some(record) = format::read_spool_record(&mut reader)? {
                if current_key != Some(record.key) {
                    if let Some(key) = current_key {
                        let posting_crc =
                            std::mem::replace(&mut current_crc, crc32fast::Hasher::new())
                                .finalize();
                        format::write_seed_entry(
                            &mut seeds,
                            SeedEntry {
                                key,
                                offset: current_offset,
                                byte_len: current_bytes,
                                count: current_count,
                                posting_crc,
                            },
                        )?;
                        distinct += 1;
                    }
                    current_key = Some(record.key);
                    current_offset = posting_position;
                    current_bytes = 0;
                    current_count = 0;
                    previous_pair = 0;
                }
                let delta = if current_count == 0 {
                    record.pair_id
                } else {
                    record
                        .pair_id
                        .checked_sub(previous_pair)
                        .ok_or_else(|| anyhow::anyhow!("sorted postings are not increasing"))?
                };
                if current_count > 0 && delta == 0 {
                    bail!("sorted postings contain a duplicate pair ID");
                }
                let (encoded, encoded_len) = format::encode_varint(delta);
                postings.write_all(&encoded[..encoded_len])?;
                current_crc.update(&encoded[..encoded_len]);
                let written = encoded_len as u64;
                current_bytes += written;
                posting_position += written;
                current_count += 1;
                posting_count += 1;
                previous_pair = record.pair_id;
            }
            if let Some(key) = current_key {
                let posting_crc = current_crc.finalize();
                format::write_seed_entry(
                    &mut seeds,
                    SeedEntry {
                        key,
                        offset: current_offset,
                        byte_len: current_bytes,
                        count: current_count,
                        posting_crc,
                    },
                )?;
                distinct += 1;
            }
        }
        if posting_count != self.posting_observations {
            bail!(
                "posting count changed during external sort: {} != {}",
                posting_count,
                self.posting_observations
            );
        }

        seeds.flush()?;
        seeds.seek(SeekFrom::Start(0))?;
        format::write_seed_index_header(&mut seeds, self.config.seeds, distinct, self.pair_count)?;
        seeds.flush()?;
        seeds.get_ref().sync_all()?;
        postings.flush()?;
        postings.get_ref().sync_all()?;
        Ok((distinct, posting_count))
    }
}

impl Drop for StoreBuilder {
    fn drop(&mut self) {
        if !self.published {
            let _ = fs::remove_dir_all(&self.staging);
        }
    }
}

fn generate_sorted_runs(
    spool: &Path,
    runs_dir: &Path,
    max_records: usize,
    buffer_bytes: usize,
) -> Result<u64> {
    let first_pass = runs_dir.join("pass-0000");
    fs::create_dir(&first_pass)?;
    let mut reader = BufReader::with_capacity(buffer_bytes, File::open(spool)?);
    let mut run_count = 0_u64;
    loop {
        let mut records = Vec::with_capacity(max_records);
        while records.len() < max_records {
            let Some(record) = format::read_spool_record(&mut reader)? else {
                break;
            };
            records.push(record);
        }
        if records.is_empty() {
            break;
        }
        records.sort_unstable();
        records.dedup();
        let path = run_path(&first_pass, run_count);
        write_run(&path, &records, buffer_bytes)?;
        run_count = run_count
            .checked_add(1)
            .ok_or_else(|| anyhow::anyhow!("sorted run count overflows u64"))?;
    }
    Ok(run_count)
}

fn collapse_runs(
    runs_dir: &Path,
    mut run_count: u64,
    fan_in: usize,
    buffer_bytes: usize,
) -> Result<Option<PathBuf>> {
    if run_count == 0 {
        return Ok(None);
    }
    let fan_in = u64::try_from(fan_in).context("merge fan-in exceeds u64")?;
    let mut pass = 0_usize;
    let mut current_dir = runs_dir.join(format!("pass-{pass:04}"));
    while run_count > 1 {
        let next_dir = runs_dir.join(format!("pass-{:04}", pass + 1));
        fs::create_dir(&next_dir)?;
        let mut input_index = 0_u64;
        let mut output_index = 0_u64;
        while input_index < run_count {
            let group_len = fan_in.min(run_count - input_index);
            let output = run_path(&next_dir, output_index);
            if group_len == 1 {
                fs::rename(run_path(&current_dir, input_index), &output)?;
            } else {
                let mut group = Vec::with_capacity(group_len as usize);
                for offset in 0..group_len {
                    group.push(run_path(&current_dir, input_index + offset));
                }
                merge_run_group(&group, &output, buffer_bytes)?;
                for input in group {
                    fs::remove_file(input)?;
                }
            }
            input_index += group_len;
            output_index += 1;
        }
        fs::remove_dir(&current_dir)?;
        current_dir = next_dir;
        run_count = output_index;
        pass += 1;
    }
    Ok(Some(run_path(&current_dir, 0)))
}

fn run_path(directory: &Path, index: u64) -> PathBuf {
    directory.join(format!("run-{index:020}.bin"))
}

fn merge_run_group(inputs: &[PathBuf], output: &Path, buffer_bytes: usize) -> Result<()> {
    let mut readers = inputs
        .iter()
        .map(|path| {
            File::open(path)
                .map(|file| BufReader::with_capacity(buffer_bytes, file))
                .with_context(|| format!("failed to open sorted run {}", path.display()))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut heap = BinaryHeap::<Reverse<(SpoolRecord, usize)>>::new();
    for (index, reader) in readers.iter_mut().enumerate() {
        if let Some(record) = format::read_spool_record(reader)? {
            heap.push(Reverse((record, index)));
        }
    }
    let mut writer = BufWriter::with_capacity(buffer_bytes, File::create(output)?);
    let mut previous = None;
    while let Some(Reverse((record, reader_index))) = heap.pop() {
        if previous != Some(record) {
            format::write_spool_record(&mut writer, record)?;
            previous = Some(record);
        }
        if let Some(next) = format::read_spool_record(&mut readers[reader_index])? {
            heap.push(Reverse((next, reader_index)));
        }
    }
    writer.flush()?;
    Ok(())
}

fn write_run(path: &Path, records: &[SpoolRecord], buffer_bytes: usize) -> Result<()> {
    let mut writer = BufWriter::with_capacity(buffer_bytes, File::create(path)?);
    for &record in records {
        format::write_spool_record(&mut writer, record)?;
    }
    writer.flush()?;
    Ok(())
}

fn create_staging_dir(parent: &Path, output: &Path) -> Result<PathBuf> {
    let name = output
        .file_name()
        .ok_or_else(|| anyhow::anyhow!("store destination must have a file name"))?
        .to_string_lossy();
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    for attempt in 0..100_u32 {
        let staging = parent.join(format!(
            ".{name}.mintx-store-build-{}-{nonce}-{attempt}",
            std::process::id()
        ));
        match fs::create_dir(&staging) {
            Ok(()) => return Ok(staging),
            Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => continue,
            Err(error) => return Err(error.into()),
        }
    }
    bail!("failed to allocate a unique paired-read store staging directory")
}

fn nonempty_parent(path: &Path) -> &Path {
    path.parent()
        .filter(|parent| !parent.as_os_str().is_empty())
        .unwrap_or_else(|| Path::new("."))
}

fn path_entry_exists(path: &Path) -> Result<bool> {
    match fs::symlink_metadata(path) {
        Ok(_) => Ok(true),
        Err(error) if error.kind() == std::io::ErrorKind::NotFound => Ok(false),
        Err(error) => {
            Err(error).with_context(|| format!("failed to inspect destination {}", path.display()))
        }
    }
}

fn file_len(path: &Path) -> Result<u64> {
    path.metadata()
        .map(|metadata| metadata.len())
        .with_context(|| format!("failed to stat {}", path.display()))
}

fn sync_directory(path: &Path) -> Result<()> {
    File::open(path)
        .with_context(|| format!("failed to open directory {}", path.display()))?
        .sync_all()
        .with_context(|| format!("failed to sync directory {}", path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn merge_is_sorted_and_deduplicated_across_runs() {
        let root = test_dir("merge");
        fs::create_dir(&root).unwrap();
        let one = root.join("one");
        let two = root.join("two");
        let output = root.join("out");
        write_run(
            &one,
            &[
                SpoolRecord { key: 1, pair_id: 0 },
                SpoolRecord { key: 3, pair_id: 7 },
            ],
            4096,
        )
        .unwrap();
        write_run(
            &two,
            &[
                SpoolRecord { key: 1, pair_id: 0 },
                SpoolRecord { key: 2, pair_id: 9 },
            ],
            4096,
        )
        .unwrap();
        merge_run_group(&[one, two], &output, 4096).unwrap();
        let mut reader = BufReader::new(File::open(output).unwrap());
        let mut observed = Vec::new();
        while let Some(record) = format::read_spool_record(&mut reader).unwrap() {
            observed.push(record);
        }
        assert_eq!(
            observed,
            vec![
                SpoolRecord { key: 1, pair_id: 0 },
                SpoolRecord { key: 2, pair_id: 9 },
                SpoolRecord { key: 3, pair_id: 7 },
            ]
        );
        fs::remove_dir_all(root).unwrap();
    }

    fn test_dir(label: &str) -> PathBuf {
        std::env::temp_dir().join(format!(
            "mintx-store-{label}-{}-{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ))
    }
}
