//! Private scratch storage. A file mapping is created only after writing the
//! backing bytes, so a full scratch device fails at write time. Preserve
//! indices on migration and release resident pages between bounded passes.
use anyhow::{Context, Result};
use std::fs::File;
use std::io::{Read, Seek, SeekFrom, Write};
use std::ops::{Deref, DerefMut};
use std::path::Path;

pub(crate) fn create(dir: Option<&Path>) -> Result<File> {
    let path = dir.map_or_else(std::env::temp_dir, Path::to_owned);
    tempfile::tempfile_in(&path)
        .with_context(|| format!("creating scratch file in {}", path.display()))
}

/// # Safety
/// Fixed-width data without padding, pointers or invalid bit patterns.
/// Bytes are local to this process and never a persistent interchange format.
pub(crate) unsafe trait Plain: Copy + Send + Sync {}
// SAFETY: integers have no padding and all bit patterns are valid.
unsafe impl Plain for u16 {}
unsafe impl Plain for u32 {}
unsafe impl Plain for u64 {}
unsafe impl Plain for u128 {}

fn bytes<T: Plain>(data: &[T]) -> &[u8] {
    // SAFETY: Plain has no uninitialized bytes. Borrow the same extent.
    unsafe { std::slice::from_raw_parts(data.as_ptr().cast(), std::mem::size_of_val(data)) }
}

fn bytes_mut<T: Plain>(data: &mut [T]) -> &mut [u8] {
    // SAFETY: Plain permits arbitrary byte values, including on a short read.
    unsafe { std::slice::from_raw_parts_mut(data.as_mut_ptr().cast(), std::mem::size_of_val(data)) }
}

fn read<T: Plain>(file: &mut File, data: &mut [T]) -> Result<()> {
    file.read_exact(bytes_mut(data))
        .context("reading scratch data")
}

#[derive(Debug, Default)]
pub(crate) struct Array<T: Plain> {
    ram: Vec<T>,
    mapping: Option<Mapping<T>>,
}

impl<T: Plain> From<Vec<T>> for Array<T> {
    fn from(ram: Vec<T>) -> Self {
        Self { ram, mapping: None }
    }
}

impl<T: Plain> Deref for Array<T> {
    type Target = [T];
    #[inline]
    fn deref(&self) -> &[T] {
        match &self.mapping {
            None => &self.ram,
            // SAFETY: Mapping owns len initialized elements until drop.
            Some(m) => unsafe { std::slice::from_raw_parts(m.ptr, m.len) },
        }
    }
}

impl<T: Plain> DerefMut for Array<T> {
    #[inline]
    fn deref_mut(&mut self) -> &mut [T] {
        match &mut self.mapping {
            None => &mut self.ram,
            // SAFETY: unique access to a private mapping, as above.
            Some(m) => unsafe { std::slice::from_raw_parts_mut(m.ptr, m.len) },
        }
    }
}

impl Array<u32> {
    /// Resident hash tables can return pages at rehash and stage boundaries.
    /// Anonymous mappings start zeroed. Small tables and unavailable mappings
    /// use a vector.
    pub fn resident_slots(n: usize, empty: u32) -> Self {
        // With 256 independent power-of-two spectrum tables, the last
        // generation below this cutoff totals at most 32 MiB.
        const MIN_SLOTS: usize = 64 * 1024;
        if n >= MIN_SLOTS {
            if let Ok(mapping) = Mapping::new(None, n, n) {
                let mut slots = Self {
                    ram: Vec::new(),
                    mapping: Some(mapping),
                };
                if empty != 0 {
                    slots.fill(empty);
                }
                return slots;
            }
        }
        vec![empty; n].into()
    }
}

impl<T: Plain> Array<T> {
    #[cfg(test)]
    pub fn is_anonymous(&self) -> bool {
        self.mapping.as_ref().is_some_and(|m| m.file.is_none())
    }

    pub fn disk_bytes(&self) -> u64 {
        self.mapping
            .as_ref()
            .filter(|m| m.file.is_some())
            .map_or(0, |m| m.capacity as u64 * size_of::<T>() as u64)
    }

    pub(crate) fn capacity(&self) -> usize {
        self.mapping
            .as_ref()
            .map_or(self.ram.capacity(), |m| m.capacity)
    }

    /// Growth temporarily duplicates the live prefix. The caller already
    /// budgets for the new records. Untouched anonymous pages cost no RSS.
    pub fn copy_bytes(&self, extra: usize) -> u64 {
        if extra > self.capacity() - self.len() {
            std::mem::size_of_val(&self[..]) as u64
        } else {
            0
        }
    }

    pub fn spill(&mut self, dir: Option<&Path>) -> Result<()> {
        if self.disk_bytes() == 0 {
            let mut file = create(dir)?;
            file.write_all(bytes(self))
                .context("writing scratch array")?;
            let len = self.len();
            self.mapping = Some(Mapping::new(Some(file), len, len.max(1))?);
            self.ram = Vec::new();
        }
        Ok(())
    }

    pub fn filled(n: usize, value: T, disk: bool, dir: Option<&Path>) -> Result<Self> {
        if !disk || n == 0 {
            return Ok(vec![value; n].into());
        }
        let mut file = create(dir)?;
        let chunk = vec![value; n.min(65536 / size_of::<T>())];
        for start in (0..n).step_by(chunk.len()) {
            file.write_all(bytes(&chunk[..(n - start).min(chunk.len())]))
                .context("initializing scratch array")?;
        }
        Ok(Self {
            ram: Vec::new(),
            mapping: Some(Mapping::new(Some(file), n, n)?),
        })
    }

    /// An unbudgeted replay can also use resident arrays to return the
    /// graph's pages at compaction. The reservation is optional. Small
    /// arrays and systems without mappings retain normal Vec growth.
    pub fn reserve_hint(&mut self, capacity: usize) {
        assert!(self.is_empty() && self.mapping.is_none());
        let _ = self.reserve_batch(capacity);
    }

    /// A batch can outgrow the initial estimate. If a larger resident
    /// mapping is unavailable, preserve the prefix and resume Vec growth.
    pub fn extend_hint(&mut self, extra: usize) {
        if self.mapping.is_some() && self.reserve_batch(extra).is_err() {
            assert_eq!(self.disk_bytes(), 0);
            *self = self.to_vec().into();
        }
    }

    /// Reserve before each budgeted batch. Use anonymous pages for large
    /// resident arrays so a resize or spill releases them immediately,
    /// even on allocators that keep freed buffers resident.
    pub fn reserve_batch(&mut self, extra: usize) -> Result<()> {
        let needed = self
            .len()
            .checked_add(extra)
            .context("scratch array too large")?;
        if needed <= self.capacity() {
            return Ok(());
        }
        if let Some(file) = self.mapping.as_ref().and_then(|m| m.file.as_ref()) {
            // File growth writes the entire extension, even if the
            // current batch is the last. Split each doubling into four
            // steps, then cap a step at 4 MiB for 16-byte links. Rounding
            // cannot exceed the checked power of two.
            let upper = needed
                .checked_next_power_of_two()
                .context("scratch array too large")?;
            let step = (upper / 8).clamp(1, 1 << 18);
            let capacity = needed.next_multiple_of(step);
            self.mapping = Some(Mapping::new(Some(file.try_clone()?), self.len(), capacity)?);
        } else if cfg!(unix) && needed >= (1 << 20) / size_of::<T>() {
            let capacity = needed
                .checked_next_power_of_two()
                .context("graph array too large")?;
            let mut next = Self {
                ram: Vec::new(),
                mapping: Some(Mapping::new(None, self.len(), capacity)?),
            };
            next.copy_from_slice(self);
            *self = next;
        }
        Ok(())
    }

    pub fn clear(&mut self) {
        if let Some(m) = &mut self.mapping {
            m.len = 0;
        } else {
            self.ram.clear();
        }
    }

    #[inline]
    pub fn push(&mut self, value: T) {
        if let Some(m) = &mut self.mapping {
            assert!(m.len < m.capacity);
            // SAFETY: the reserved element is inside this exclusive mapping.
            unsafe { m.ptr.add(m.len).write(value) };
            m.len += 1;
        } else {
            self.ram.push(value);
        }
    }

    /// The insert-only dictionary dirties scattered pages at every
    /// resize. Release its resident set without a synchronous whole-file
    /// write for every batch. Both views share the same file contents.
    pub fn remap(&mut self) -> Result<()> {
        if let Some(m) = &mut self.mapping {
            if let Some(file) = &m.file {
                *m = Mapping::new(Some(file.try_clone()?), m.len, m.capacity)?;
            }
        }
        Ok(())
    }

    /// Drop resident pages between batches of random reads. Keep the
    /// file cache warm for the next batch. On macOS MS_INVALIDATE would
    /// force those reads back to disk, even for an unchanged translation.
    pub fn release(&mut self) -> Result<()> {
        #[cfg(target_os = "linux")]
        {
            if let Some(m) = &self.mapping {
                if m.file.is_some() {
                    m.release()?;
                }
            }
            Ok(())
        }
        #[cfg(not(target_os = "linux"))]
        self.remap()
    }
}

#[derive(Debug)]
struct Mapping<T> {
    ptr: *mut T,
    file: Option<File>,
    len: usize,
    capacity: usize,
}

// SAFETY: only Array exposes references, with Vec's borrowing rules.
unsafe impl<T: Plain> Send for Mapping<T> {}
unsafe impl<T: Plain> Sync for Mapping<T> {}

impl<T: Plain> Mapping<T> {
    #[cfg(unix)]
    fn new(mut file: Option<File>, len: usize, capacity: usize) -> Result<Self> {
        use std::os::fd::AsRawFd;
        let size = capacity
            .checked_mul(size_of::<T>())
            .context("scratch array too large")?;
        anyhow::ensure!(
            size > 0 && size <= isize::MAX as usize && len <= capacity,
            "invalid scratch size"
        );
        let (flags, fd) = if let Some(file) = file.as_mut() {
            let mut end = file.seek(SeekFrom::End(0))? as usize;
            const ZEROS: &[u8] = &[0; 65536];
            while end < size {
                let n = ZEROS.len().min(size - end);
                file.write_all(&ZEROS[..n])
                    .context("growing scratch array")?;
                end += n;
            }
            (libc::MAP_SHARED, file.as_raw_fd())
        } else {
            (libc::MAP_ANON | libc::MAP_PRIVATE, -1)
        };
        // SAFETY: anonymous zeroed pages or an unlinked, fully written file.
        // Neither is truncated or writable by an external process.
        // No reference into the previous mapping survives a resize.
        let ptr = unsafe {
            libc::mmap(
                std::ptr::null_mut(),
                size,
                libc::PROT_READ | libc::PROT_WRITE,
                flags,
                fd,
                0,
            )
        };
        if ptr == libc::MAP_FAILED {
            return Err(std::io::Error::last_os_error()).context("mapping scratch array");
        }
        if ptr.is_null() || !(ptr as usize).is_multiple_of(align_of::<T>()) {
            // SAFETY: the successful mapping has no live references.
            unsafe {
                libc::munmap(ptr, size);
            }
            anyhow::bail!("invalid scratch mapping");
        }
        // Avoid sequential readahead for hash probes and graph walks.
        // SAFETY: this is a hint on the entire live mapping.
        unsafe {
            libc::madvise(ptr, size, libc::MADV_RANDOM);
        }
        Ok(Self {
            ptr: ptr.cast(),
            file,
            len,
            capacity,
        })
    }

    #[cfg(not(unix))]
    fn new(_: Option<File>, _: usize, _: usize) -> Result<Self> {
        anyhow::bail!("scratch mappings require Unix")
    }

    #[cfg(target_os = "linux")]
    fn release(&self) -> Result<()> {
        // SAFETY: MAP_SHARED keeps contents across invalidation. The
        // address and length describe this entire live mapping.
        let status = unsafe {
            libc::madvise(
                self.ptr.cast(),
                self.capacity * size_of::<T>(),
                libc::MADV_DONTNEED,
            )
        };
        if status != 0 {
            return Err(std::io::Error::last_os_error()).context("releasing scratch pages");
        }
        Ok(())
    }
}

impl<T> Drop for Mapping<T> {
    fn drop(&mut self) {
        #[cfg(unix)]
        // SAFETY: this is the original base and length and all borrows ended.
        unsafe {
            libc::munmap(self.ptr.cast(), self.capacity * size_of::<T>());
        }
    }
}

// A single descriptor for all sorted runs. Merge at most FAN_IN buffers
// at a time, even if input depth exceeds the open-file limit.
const FAN_IN: usize = 32;
type Range = std::ops::Range<u64>;

pub(crate) struct Runs<T> {
    file: File,
    ranges: Vec<Range>,
    last: Option<T>,
}

impl<T: Plain + Ord + Default> Runs<T> {
    pub fn new(dir: Option<&Path>) -> Result<Self> {
        Ok(Self {
            file: create(dir)?,
            ranges: Vec::new(),
            last: None,
        })
    }

    pub fn write(&mut self, values: &mut [T]) -> Result<()> {
        if values.is_empty() {
            return Ok(());
        }
        values.sort_unstable();
        let start = self.file.stream_position()?;
        self.file
            .write_all(bytes(values))
            .context("writing sorted scratch run")?;
        let end = self.file.stream_position()?;
        // Consecutive table blocks often occupy disjoint key ranges.
        // Keep a single run whenever the boundary is already ordered.
        if self.last.is_some_and(|v| v <= values[0]) {
            self.ranges.last_mut().unwrap().end = end;
        } else {
            self.ranges.push(start..end);
        }
        self.last = values.last().copied();
        Ok(())
    }

    pub fn written(&self) -> u64 {
        self.ranges.last().map_or(0, |r| r.end)
    }

    fn merge(
        file: &mut File,
        ranges: &[Range],
        mut visit: impl FnMut(T) -> Result<()>,
    ) -> Result<()> {
        use std::cmp::Reverse;
        use std::collections::{binary_heap::PeekMut, BinaryHeap};
        // Share the same 512 KiB input budget across fewer active runs.
        let bytes = (FAN_IN * 16384 / ranges.len().next_power_of_two()).min(65536);
        let mut heap = BinaryHeap::with_capacity(ranges.len());
        let mut cursors = Vec::with_capacity(ranges.len());
        for (i, range) in ranges.iter().enumerate() {
            let mut cursor = Cursor {
                range: range.clone(),
                chunk: (bytes / size_of::<T>() * size_of::<T>()) as u64,
                buffer: Vec::new(),
                at: 0,
            };
            if let Some(value) = cursor.next(file)? {
                heap.push(Reverse((value, i)));
            }
            cursors.push(cursor);
        }
        // Keep the winner outside the heap. Consecutive wins need no
        // heap updates, and a change of winner needs just one sift.
        // Compare the run index too, preserving the order of equal keys.
        let Some(Reverse(mut head)) = heap.pop() else {
            return Ok(());
        };
        while let Some(mut other) = heap.peek_mut() {
            visit(head.0)?;
            if let Some(value) = cursors[head.1].next(file)? {
                head.0 = value;
                if head > other.0 {
                    std::mem::swap(&mut head, &mut other.0);
                }
            } else {
                head = PeekMut::pop(other).0;
            }
        }
        visit(head.0)?;
        while let Some(value) = cursors[head.1].next(file)? {
            visit(value)?;
        }
        Ok(())
    }
}

impl<T: Plain + Ord + Default> SortedStream<T> for Runs<T> {
    fn visit(mut self, dir: Option<&Path>, visit: impl FnMut(T) -> Result<()>) -> Result<()> {
        while self.ranges.len() > FAN_IN {
            let mut next = Self::new(dir)?;
            for group in self.ranges.chunks(FAN_IN) {
                let start = next.file.stream_position()?;
                let mut out = std::io::BufWriter::with_capacity(65536, &mut next.file);
                Self::merge(&mut self.file, group, |value| {
                    out.write_all(bytes(&[value]))?;
                    Ok(())
                })?;
                out.flush()?;
                drop(out);
                next.ranges.push(start..next.file.stream_position()?);
            }
            self = next;
        }
        Self::merge(&mut self.file, &self.ranges, visit)
    }
}

/// A collection of sorted runs whose high 32 bits are supplied by the
/// partition. Keep one file even when many partitions spill repeatedly.
pub(crate) struct PrefixRuns {
    file: File,
    ranges: Vec<Vec<Range>>,
    written: u64,
}

impl PrefixRuns {
    pub fn new(prefixes: usize, dir: Option<&Path>) -> Result<Self> {
        Ok(Self {
            file: create(dir)?,
            ranges: vec![Vec::new(); prefixes],
            written: 0,
        })
    }

    pub fn write(&mut self, prefix: usize, values: &mut [u32], work: &mut [u32]) -> Result<()> {
        if values.is_empty() {
            return Ok(());
        }
        let values = sort_prefix(values, work);
        self.file
            .write_all(bytes(values))
            .context("writing prefix run")?;
        let start = self.written;
        self.written += std::mem::size_of_val(values) as u64;
        self.ranges[prefix].push(start..self.written);
        Ok(())
    }

    pub fn written(&self) -> u64 {
        self.written
    }
}

// Sort all 32 bits in three stable passes. Count the digits in one
// traversal and write the last pass straight into the borrowed buffer.
fn sort_prefix<'a>(values: &'a mut [u32], work: &'a mut [u32]) -> &'a [u32] {
    if values.len() < 2048 || work.len() < values.len() {
        values.sort_unstable();
        return values;
    }
    let work = &mut work[..values.len()];
    let mut low = [0; 2048];
    let mut mid = [0; 2048];
    let mut high = [0; 1024];
    for &v in values.iter() {
        low[v as usize & 2047] += 1;
        mid[(v >> 11) as usize & 2047] += 1;
        high[(v >> 22) as usize] += 1;
    }
    scatter(values, work, &mut low, 0);
    scatter(work, values, &mut mid, 11);
    scatter(values, work, &mut high, 22);
    work
}

#[inline]
fn scatter<const N: usize>(src: &[u32], dst: &mut [u32], counts: &mut [usize; N], shift: u32) {
    let mut offset = 0;
    for count in counts.iter_mut() {
        let n = *count;
        *count = offset;
        offset += n;
    }
    for &v in src {
        let pos = &mut counts[(v >> shift) as usize & (N - 1)];
        dst[*pos] = v;
        *pos += 1;
    }
}

impl SortedStream<u64> for PrefixRuns {
    fn visit(self, dir: Option<&Path>, mut visit: impl FnMut(u64) -> Result<()>) -> Result<()> {
        for (i, ranges) in self.ranges.into_iter().enumerate() {
            if ranges.is_empty() {
                continue;
            }
            // Finish one prefix before moving on. Each merge can reuse
            // the normal bounded fan-in even for very deep inputs.
            let runs = Runs::<u32> {
                file: self.file.try_clone()?,
                ranges,
                last: None,
            };
            let prefix = (i as u64) << 32;
            runs.visit(dir, |v| visit(prefix | u64::from(v)))?;
        }
        Ok(())
    }
}

/// Both run layouts produce complete keys in the same order. Reduction
/// and page boundaries are independent of the temporary representation.
pub(crate) trait SortedStream<T: Plain + Ord>: Sized {
    fn visit(self, dir: Option<&Path>, visit: impl FnMut(T) -> Result<()>) -> Result<()>;

    /// Coalesce adjacent records in the final merge, before choosing
    /// how each result is stored.
    fn visit_reduced(
        self,
        dir: Option<&Path>,
        mut combine: impl FnMut(&mut T, T) -> bool,
        mut emit: impl FnMut(T) -> Result<()>,
    ) -> Result<()> {
        let mut last = None;
        self.visit(dir, |v| {
            if let Some(prev) = &mut last {
                if combine(prev, v) {
                    return Ok(());
                }
                emit(*prev)?;
            }
            last = Some(v);
            Ok(())
        })?;
        if let Some(v) = last {
            emit(v)?;
        }
        Ok(())
    }

    /// Keep one key per page in RAM so a lookup touches only a small
    /// part of the file.
    fn index(
        self,
        dir: Option<&Path>,
        combine: impl FnMut(&mut T, T) -> bool,
    ) -> Result<Sorted<T>> {
        let mut file = create(dir)?;
        let mut out = std::io::BufWriter::with_capacity(65536, &mut file);
        let mut pages = Vec::new();
        let mut n = 0;
        self.visit_reduced(dir, combine, |v| {
            if n % Sorted::<T>::WIDTH == 0 {
                pages.push(v);
            }
            out.write_all(bytes(&[v]))
                .context("writing scratch index")?;
            n += 1;
            Ok(())
        })?;
        out.flush()?;
        drop(out);
        Ok(Sorted {
            #[cfg(unix)]
            file,
            #[cfg(not(unix))]
            file: std::sync::Mutex::new(file),
            len: n,
            pages,
            error: Default::default(),
        })
    }
}

struct Cursor<T> {
    range: Range,
    chunk: u64,
    buffer: Vec<T>,
    at: usize,
}

impl<T: Plain + Default> Cursor<T> {
    fn next(&mut self, file: &mut File) -> Result<Option<T>> {
        if self.at == self.buffer.len() {
            if self.range.is_empty() {
                return Ok(None);
            }
            let n = (self.range.end - self.range.start).min(self.chunk);
            file.seek(SeekFrom::Start(self.range.start))?;
            self.buffer
                .resize(n as usize / size_of::<T>(), T::default());
            read(file, &mut self.buffer)?;
            self.range.start += n;
            self.at = 0;
        }
        self.at += 1;
        Ok(Some(self.buffer[self.at - 1]))
    }
}

pub(crate) struct Sorted<T: Plain> {
    #[cfg(unix)]
    file: File,
    #[cfg(not(unix))]
    file: std::sync::Mutex<File>,
    len: usize,
    pages: Vec<T>,
    error: std::sync::OnceLock<std::io::Error>,
}

impl<T: Plain + Ord> Sorted<T> {
    pub const WIDTH: usize = 1024 / size_of::<T>();

    pub fn len(&self) -> usize {
        self.len
    }

    // A probe or scan only needs its own buffer. Concurrent readers share
    // the file without faulting pages into a process-wide mapping.
    pub fn read_at(&self, start: usize, values: &mut [T]) -> std::io::Result<()> {
        debug_assert!(start <= self.len && values.len() <= self.len - start);
        let offset = start as u64 * size_of::<T>() as u64;
        #[cfg(unix)]
        {
            use std::os::unix::fs::FileExt;
            self.file.read_exact_at(bytes_mut(values), offset)
        }
        #[cfg(not(unix))]
        {
            let mut file = self.file.lock().unwrap();
            file.seek(SeekFrom::Start(offset))?;
            file.read_exact(bytes_mut(values))
        }
    }

    /// One positioned read covers the predecessor page and enough
    /// following records to resolve a tie even across a page boundary.
    /// Probes run inside infallible iterator predicates. Latch the first
    /// I/O error and reject the batch before publishing any results.
    pub fn probe<'a>(&self, key: T, buffer: &'a mut [T]) -> &'a [T] {
        debug_assert!(buffer.len() > Self::WIDTH);
        if self.pages.is_empty() || self.error.get().is_some() {
            return &[];
        }
        let page = self.pages.partition_point(|&v| v < key).saturating_sub(1);
        let start = page * Self::WIDTH;
        let n = (self.len - start).min(buffer.len());
        let values = &mut buffer[..n];
        if let Err(err) = self.read_at(start, values) {
            let _ = self.error.set(err);
            return &[];
        }
        &values[values.partition_point(|&v| v < key)..]
    }

    pub fn check(&self) -> Result<()> {
        if let Some(err) = self.error.get() {
            anyhow::bail!("reading scratch index: {err}");
        }
        Ok(())
    }
}

// A reduced index can be streamed sequentially if its exact record
// count makes an in-memory layout affordable after all.
impl<T: Plain + Ord + Default> SortedStream<T> for Sorted<T> {
    fn visit(self, _: Option<&Path>, mut visit: impl FnMut(T) -> Result<()>) -> Result<()> {
        self.check()?;
        let chunk = (65536 / size_of::<T>()).max(1);
        let mut buffer = vec![T::default(); self.len.min(chunk)];
        let mut start = 0;
        while start < self.len {
            let n = buffer.len().min(self.len - start);
            self.read_at(start, &mut buffer[..n])
                .context("scanning scratch index")?;
            for &v in &buffer[..n] {
                visit(v)?;
            }
            start += n;
        }
        Ok(())
    }
}

#[cfg(all(test, any(target_os = "macos", target_os = "linux")))]
mod tests {
    use super::*;

    #[test]
    fn resident_slots_initialize_both_sentinels_without_scratch() {
        for empty in [0, u32::MAX] {
            for n in [0, 1024, 65536] {
                let slots = Array::resident_slots(n, empty);
                assert_eq!(slots.is_anonymous(), n == 65536);
                assert_eq!(slots.disk_bytes(), 0);
                assert_eq!(slots.len(), n);
                assert!(slots.iter().all(|&x| x == empty));
            }
        }
    }

    #[test]
    fn optional_resident_storage_grows_and_falls_back_without_spilling() {
        let mut numbers: Array<u32> = Vec::new().into();
        // An impossible estimate must leave the normal vector usable.
        numbers.reserve_hint(usize::MAX);
        assert!(numbers.mapping.is_none());
        numbers.push(0);
        numbers.extend_hint(300_000);
        assert!(numbers.mapping.is_none());

        let mut numbers: Array<u32> = Vec::new().into();
        numbers.reserve_hint(1 << 18);
        assert!(numbers.mapping.is_some());
        for n in 0..200_000 {
            numbers.push(n);
        }
        numbers.extend_hint(200_000);
        for n in 200_000..400_000 {
            numbers.push(n);
        }
        assert!(numbers.mapping.is_some());
        assert_eq!(numbers.disk_bytes(), 0);
        // Force a failed reservation without exhausting system memory.
        numbers.extend_hint(usize::MAX);
        assert!(numbers.mapping.is_none());
        numbers.push(400_000);
        assert!(numbers.iter().copied().eq(0..=400_000));
    }

    #[test]
    fn sorted_run_buffers_reuse_storage_without_retaining_entries() -> Result<()> {
        for n in [4, 1 << 17] {
            let mut keys = Array::<u128>::default();
            keys.reserve_batch(n)?;
            for i in 0..n {
                keys.push(i as u128);
            }
            let capacity = keys.capacity();
            assert_eq!(keys.is_anonymous(), n == 1 << 17);
            keys.clear();
            assert!(keys.is_empty());
            keys.push(123);
            assert_eq!(&*keys, &[123]);
            assert_eq!(keys.capacity(), capacity);
        }
        Ok(())
    }

    #[test]
    fn resident_growth_then_spill_preserves_all_elements() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let mut numbers: Array<u32> = vec![0, 1, 2].into();
        assert_eq!(numbers.copy_bytes(1), 12);
        numbers.reserve_batch(300_000)?;
        assert_eq!(numbers.copy_bytes(300_000), 0);
        for n in 3..300_000 {
            numbers.push(n);
        }
        numbers.reserve_batch(300_000)?;
        for n in 300_000..600_000 {
            numbers.push(n);
        }
        numbers.remap()?;
        numbers.release()?;
        assert_eq!(numbers.disk_bytes(), 0);
        assert!(numbers.iter().copied().eq(0..600_000));
        numbers.spill(Some(tmp.path()))?;
        assert_eq!(numbers.disk_bytes(), 600_000 * 4);
        numbers[0] = 17;
        numbers.remap()?;
        assert_eq!(numbers[0], 17);
        assert!(numbers[1..].iter().copied().eq(1..600_000));
        Ok(())
    }

    #[test]
    fn file_growth_limits_unused_space_and_keeps_the_dirty_prefix() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let mut numbers = Array::<u32>::default();
        numbers.spill(Some(tmp.path()))?;
        for n in [
            1, 2, 5, 8, 9, 11, 13, 15, 16, 17, 65536, 65537, 81921, 131072,
        ] {
            numbers.reserve_batch(n - numbers.len())?;
            assert!((n..=n + n / 4).contains(&numbers.capacity()));
            assert_eq!(numbers.disk_bytes(), (numbers.capacity() * 4) as u64);
            for i in numbers.len()..n {
                numbers.push(i as u32);
            }
            assert!(numbers.iter().copied().eq(0..n as u32));
        }
        // Cross 2^21 by one record. The proportional step would be
        // twice the maximum increment of 2^18 slots.
        numbers.reserve_batch((1 << 21) + 1 - numbers.len())?;
        assert_eq!(numbers.capacity(), (1 << 21) + (1 << 18));
        assert!(numbers.reserve_batch(usize::MAX - numbers.len()).is_err());
        assert!(numbers.iter().copied().eq(0..131072));
        Ok(())
    }

    #[test]
    fn mapping_preserves_dirty_data_across_growth_and_release() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let mut numbers: Array<u32> = vec![4, 5, 6].into();
        numbers.spill(Some(tmp.path()))?;
        numbers[1] = 42;
        numbers.reserve_batch(10000)?;
        for n in 0..10000 {
            numbers.push(n);
        }
        numbers.remap()?;
        numbers.release()?;
        assert_eq!(&numbers[..3], &[4, 42, 6]);
        assert!(numbers[3..].iter().copied().eq(0..10000));
        drop(numbers);
        assert!(tmp.path().read_dir()?.next().is_none());
        Ok(())
    }

    #[test]
    fn prefix_sort_matches_all_bits_with_and_without_a_spare_table() {
        for n in [0usize, 1, 2047, 2048, 2049, 100_003] {
            let mut seed = 0x9517_173bu32;
            let mut input: Vec<u32> = (0..n)
                .map(|i| {
                    seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                    match i % 11 {
                        0 => 0,
                        1 => u32::MAX,
                        2 => 1 << 11,
                        3 => (1 << 22) - 1,
                        4 => 1 << 22,
                        _ => seed,
                    }
                })
                .collect();
            let mut expected = input.clone();
            expected.sort_unstable();
            for capacity in [n.saturating_sub(1), n, n + 57] {
                let mut work = vec![37; capacity];
                let mut row = input.clone();
                let sorted = sort_prefix(&mut row, &mut work);
                assert_eq!(sorted, expected);
                assert!(work.iter().skip(n).all(|&v| v == 37));
                input.reverse();
            }
        }
    }

    #[test]
    fn ordered_boundaries_join_and_interleaved_runs_keep_every_duplicate() -> Result<()> {
        let mut runs = Runs::new(None)?;
        let mut expected = Vec::new();
        for mut block in [
            vec![4u128, 0, 1],
            vec![],
            vec![7, 4, 5],
            vec![u128::MAX, 8],
            vec![3, 2, 2],
            vec![3, 5],
            vec![0, 1],
        ] {
            expected.extend_from_slice(&block);
            runs.write(&mut block)?;
        }
        assert_eq!(runs.ranges.len(), 3);
        assert_eq!(runs.written(), (expected.len() * 16) as u64);
        expected.sort_unstable();
        let mut actual = Vec::new();
        runs.visit(None, |v| {
            actual.push(v);
            Ok(())
        })?;
        assert_eq!(actual, expected);
        Ok(())
    }

    #[test]
    fn six_byte_overhangs_keep_record_boundaries_when_refilling() -> Result<()> {
        use crate::graph::{Handle, Overhang};

        let mut runs = Runs::new(None)?;
        for offset in 0..3 {
            let mut block = vec![Overhang::default(); 12_000];
            for (i, record) in block.iter_mut().enumerate() {
                record.set_vertex(Handle::new(3 * i + offset));
            }
            runs.write(&mut block)?;
        }
        let mut seen = 0;
        runs.visit(None, |record| {
            assert_eq!(record.vertex().index(), seen);
            seen += 1;
            Ok(())
        })?;
        assert_eq!(seen, 36_000);
        Ok(())
    }

    #[test]
    fn merged_stream_propagates_errors_before_and_after_the_last_switch() -> Result<()> {
        for fail in [0, 1, 2, 3, 8192, 9999] {
            let mut runs = Runs::new(None)?;
            runs.write(&mut [1u64])?;
            runs.write(&mut (0..10_000).filter(|&v| v != 1).collect::<Vec<_>>())?;
            let mut seen = 0;
            let result = runs.visit(None, |value| {
                assert_eq!(value, seen);
                anyhow::ensure!(seen != fail, "test stop");
                seen += 1;
                Ok(())
            });
            assert_eq!(result.unwrap_err().to_string(), "test stop");
            assert_eq!(seen, fail);
        }
        Ok(())
    }

    #[test]
    fn external_merge_crosses_pages_runs_and_multiple_passes() -> Result<()> {
        let tmp = tempfile::tempdir()?;
        let dir = Some(tmp.path());
        let mut runs = Runs::new(dir)?;
        for r in 0..70u64 {
            runs.write(&mut (0..4097).rev().map(|i| i * 70 + r).collect::<Vec<_>>())?;
        }
        let sorted = runs.index(dir, |_, _| false)?;
        assert_eq!(sorted.len(), 70 * 4097);
        let mut chunk = [0; 4096];
        for start in (0..sorted.len()).step_by(chunk.len()) {
            let n = chunk.len().min(sorted.len() - start);
            sorted.read_at(start, &mut chunk[..n])?;
            assert!(chunk[..n]
                .iter()
                .copied()
                .eq(start as u64..(start + n) as u64));
        }
        for i in (0..sorted.len()).step_by(127) {
            assert_eq!(
                sorted.probe(i as u64, &mut [0; 129]).first(),
                Some(&(i as u64))
            );
        }
        assert!(sorted.probe(u64::MAX, &mut [0; 129]).is_empty());
        sorted.check()?;
        let mut next = 0;
        sorted.visit(dir, |value| {
            assert_eq!(value, next);
            next += 1;
            Ok(())
        })?;
        assert_eq!(next, 70 * 4097);
        Ok(())
    }

    #[test]
    fn truncated_index_never_emits_a_partial_refill() -> Result<()> {
        let mut runs = Runs::new(None)?;
        runs.write(&mut (0..8195u64).collect::<Vec<_>>())?;
        let sorted = runs.index(None, |_, _| false)?;
        sorted.file.set_len(8195 * 8 - 1)?;
        let mut seen = 0;
        let err = sorted
            .visit(None, |_| {
                seen += 1;
                Ok(())
            })
            .unwrap_err();
        assert_eq!(seen, 8192);
        assert_eq!(
            err.downcast_ref::<std::io::Error>().unwrap().kind(),
            std::io::ErrorKind::UnexpectedEof
        );
        Ok(())
    }

    #[test]
    fn truncated_index_reports_scan_and_deferred_probe_errors() -> Result<()> {
        let mut runs = Runs::new(None)?;
        runs.write(&mut [0u64, 1, 2])?;
        let sorted = runs.index(None, |_, _| false)?;
        sorted.file.set_len(9)?;
        assert_eq!(
            sorted.read_at(0, &mut [0; 3]).unwrap_err().kind(),
            std::io::ErrorKind::UnexpectedEof
        );
        assert!(sorted.probe(1, &mut [0; 129]).is_empty());
        assert!(sorted.check().is_err());
        assert!(sorted.visit(None, |_| panic!("latched error")).is_err());
        Ok(())
    }
}
