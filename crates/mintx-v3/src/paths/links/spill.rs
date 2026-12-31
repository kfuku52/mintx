//! Scratch records sort by the two oriented handles, then the count.
//! Use the same representation in runs, page keys and the final index.
use super::{oriented, Block, Handle, BLOCK_BITS, COUNT_BITS};
use crate::scratch::{Plain, Runs, Sorted, SortedStream};
use anyhow::{Context, Result};
use std::{ops::Range, path::Path};

#[derive(Clone, Copy)]
struct Packing {
    width: u32,
    mask: u64,
}

impl Packing {
    fn new(segments: usize, votes: u32) -> Option<Self> {
        // One strand bit per handle. There is no benefit in reserving
        // more than 32 bits for the saturating vote count.
        let width = (usize::BITS - segments.saturating_sub(1).leading_zeros() + 1).max(16);
        if width >= 32 {
            return None;
        }
        let mask = (1u64 << (64 - 2 * width)) - 1;
        (u64::from(votes) <= mask).then_some(Self { width, mask })
    }

    fn encode(self, key: u64, count: u32) -> u64 {
        let (a, b) = (key >> 32, u64::from(key as u32));
        debug_assert!((a | b) >> self.width == 0 && u64::from(count) <= self.mask);
        (a << (64 - self.width)) | (b << (64 - 2 * self.width)) | u64::from(count)
    }

    fn decode(self, value: u64) -> (u64, u32) {
        let a = value >> (64 - self.width);
        let b = (value << self.width) >> (64 - self.width);
        ((a << 32) | b, (value & self.mask) as u32)
    }

    fn combine(self, prev: &mut u64, next: u64) -> bool {
        if (*prev ^ next) & !self.mask != 0 {
            return false;
        }
        let total = ((*prev & self.mask) as u32).saturating_add((next & self.mask) as u32);
        debug_assert!(u64::from(total) <= self.mask);
        *prev = (next & !self.mask) | u64::from(total);
        true
    }
}

fn wide(key: u64, count: u32) -> u128 {
    (u128::from(key) << 32) | u128::from(count)
}

enum Storage<A, B> {
    Compact(Packing, A),
    Wide(B),
}

pub(in crate::paths) struct Spill(Storage<Runs<u64>, Runs<u128>>);
pub(super) struct Index(Storage<Sorted<u64>, Sorted<u128>>);
pub(super) struct Scan<'a>(Storage<Window<'a, u64>, Window<'a, u128>>);

impl Spill {
    pub(in crate::paths) fn new(segments: usize, votes: u32, dir: Option<&Path>) -> Result<Self> {
        Ok(Self(match Packing::new(segments, votes) {
            Some(p) => Storage::Compact(p, Runs::new(dir)?),
            None => Storage::Wide(Runs::new(dir)?),
        }))
    }

    pub(super) fn write(&mut self, blocks: impl Iterator<Item = Block>) -> Result<()> {
        match &mut self.0 {
            Storage::Compact(p, runs) => write_blocks(blocks, runs, |k, n| p.encode(k, n)),
            Storage::Wide(runs) => write_blocks(blocks, runs, wide),
        }
    }

    pub(super) fn merge(self, dir: Option<&Path>) -> Result<Index> {
        Ok(Index(match self.0 {
            Storage::Compact(p, runs) => {
                Storage::Compact(p, runs.index(dir, |a, b| p.combine(a, b))?)
            }
            Storage::Wide(runs) => Storage::Wide(runs.index(dir, |prev, next| {
                if *prev >> 32 != next >> 32 {
                    return false;
                }
                let n = (*prev as u32).saturating_add(next as u32);
                *prev = (next & !u128::from(u32::MAX)) | u128::from(n);
                true
            })?),
        }))
    }

    #[cfg(all(test, unix))]
    pub(super) fn written(&self) -> u64 {
        match &self.0 {
            Storage::Compact(_, runs) => runs.written(),
            Storage::Wide(runs) => runs.written(),
        }
    }

    #[cfg(all(test, unix))]
    pub(super) fn write_records(
        &mut self,
        records: impl Iterator<Item = (u64, u32)>,
    ) -> Result<()> {
        match &mut self.0 {
            Storage::Compact(p, runs) => {
                runs.write(&mut records.map(|(k, n)| p.encode(k, n)).collect::<Vec<_>>())
            }
            Storage::Wide(runs) => {
                runs.write(&mut records.map(|(k, n)| wide(k, n)).collect::<Vec<_>>())
            }
        }
    }
}

fn write_blocks<T: Plain + Ord + Default>(
    blocks: impl Iterator<Item = Block>,
    runs: &mut Runs<T>,
    encode: impl Fn(u64, u32) -> T,
) -> Result<()> {
    let mut values = Vec::with_capacity((256 << 10) / size_of::<T>());
    for (i, block) in blocks.enumerate() {
        // A boundary between blocks is already ordered. Avoid splitting
        // a block when a fresh buffer could hold it whole.
        if block.size > values.capacity() - values.len() {
            runs.write(&mut values)?;
            values.clear();
        }
        for &slot in block.slots.iter().filter(|&&v| v != 0) {
            let key = ((i as u64) << (BLOCK_BITS + 1 + 32)) | (slot >> COUNT_BITS);
            values.push(encode(key, block.count(slot)));
            if values.len() == values.capacity() {
                runs.write(&mut values)?;
                values.clear();
            }
        }
    }
    runs.write(&mut values)
}

impl Index {
    pub(super) fn disk_bytes(&self) -> u64 {
        let width = match self.0 {
            Storage::Compact(..) => size_of::<u64>(),
            Storage::Wide(_) => size_of::<u128>(),
        };
        self.len() as u64 * width as u64
    }

    pub(super) fn len(&self) -> usize {
        match &self.0 {
            Storage::Compact(_, d) => d.len(),
            Storage::Wide(d) => d.len(),
        }
    }

    pub(super) fn check(&self) -> Result<()> {
        match &self.0 {
            Storage::Compact(_, d) => d.check(),
            Storage::Wide(d) => d.check(),
        }
    }

    pub(super) fn get(&self, key: u64) -> u32 {
        match &self.0 {
            Storage::Compact(p, d) => {
                let start = p.encode(key, 0);
                d.probe(start, &mut [0; Sorted::<u64>::WIDTH + 1])
                    .first()
                    .filter(|&&v| v & !p.mask == start)
                    .map_or(0, |&v| (v & p.mask) as u32)
            }
            Storage::Wide(d) => d
                .probe(wide(key, 0), &mut [0; Sorted::<u128>::WIDTH + 1])
                .first()
                .filter(|&&v| v >> 32 == u128::from(key))
                .map_or(0, |&v| v as u32),
        }
    }

    fn scan(&self) -> Scan<'_> {
        Scan(match &self.0 {
            Storage::Compact(p, d) => Storage::Compact(*p, Window::new(d)),
            Storage::Wide(d) => Storage::Wide(Window::new(d)),
        })
    }

    // Keep buffered reads out of the resident scan.
    #[inline(never)]
    pub(super) fn next_from<'a>(
        &'a self,
        scan: &mut Option<Scan<'a>>,
        range: &mut Range<usize>,
        offset: &mut usize,
        keep: impl Fn(Handle) -> bool,
    ) -> Result<Option<(Handle, Handle, u32)>> {
        match &mut scan.get_or_insert_with(|| self.scan()).0 {
            Storage::Compact(p, w) => w.next_from(range, offset, keep, |v| p.decode(v)),
            Storage::Wide(w) => w.next_from(range, offset, keep, |v| ((v >> 32) as u64, v as u32)),
        }
    }
}

struct Window<'a, T: Plain> {
    disk: &'a Sorted<T>,
    buffer: Vec<T>,
}

impl<'a, T: Plain + Ord + Default> Window<'a, T> {
    fn new(disk: &'a Sorted<T>) -> Self {
        Self {
            disk,
            buffer: Vec::new(),
        }
    }

    fn next_from(
        &mut self,
        range: &mut Range<usize>,
        offset: &mut usize,
        keep: impl Fn(Handle) -> bool,
        decode: impl Fn(T) -> (u64, u32),
    ) -> Result<Option<(Handle, Handle, u32)>> {
        loop {
            if *offset == self.buffer.len() {
                // Each worker scans its partition sequentially. Refilling
                // 64 KiB here also bounds the space for rejected links.
                let n = range.len().min(65536 / size_of::<T>());
                if n == 0 {
                    return Ok(None);
                }
                self.buffer.resize(n, T::default());
                self.disk
                    .read_at(range.start, &mut self.buffer)
                    .context("reading fragment links")?;
                range.start += n;
                *offset = 0;
            }
            let (key, count) = decode(self.buffer[*offset]);
            *offset += 1;
            let a = oriented((key >> 32) as usize);
            if keep(a) {
                return Ok(Some((a, oriented(key as u32 as usize), count)));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn handle_and_count_limits_choose_an_exact_layout() {
        assert!(Packing::new(0, 0).is_some());
        assert!(Packing::new(usize::MAX, 0).is_none());
        for bits in 16..=31 {
            let segments = 1usize << (bits - 1);
            let max = ((1u64 << (64 - 2 * bits)) - 1) as u32;
            let p = Packing::new(segments, max).unwrap();
            assert_eq!(p.width, bits);
            assert!(Packing::new(segments + 1, max).is_none());
            if max < u32::MAX {
                assert!(Packing::new(segments, max + 1).is_none());
            }
            let high = (1u64 << bits) - 1;
            let mut previous = None;
            for a in [0, 1, high - 1, high] {
                for b in [0, 1, high - 1, high] {
                    let key = (a << 32) | b;
                    for n in [0, 1, max - 1, max] {
                        let v = p.encode(key, n);
                        assert_eq!(p.decode(v), (key, n));
                        assert!(previous.is_none_or(|prev| prev < v));
                        previous = Some(v);
                    }
                    let mut v = p.encode(key, max - 1);
                    assert!(!p.combine(&mut v, p.encode(key ^ 1, 1)));
                    assert!(p.combine(&mut v, p.encode(key, 1)));
                    assert_eq!(p.decode(v), (key, max));
                }
            }
            assert_eq!(previous, Some(u64::MAX));
        }
    }

    #[test]
    #[cfg(unix)]
    fn uneven_runs_preserve_order_counts_and_misses_on_page_boundaries() -> Result<()> {
        let segments = 1 << 21;
        let votes = (1 << 20) - 1;
        let highest = (2 * segments - 1) as u64;
        let key = |i: usize| (highest << 32) | (highest - (516 - i) as u64 * 2);
        for limit in [votes, votes + 1] {
            let mut runs = Spill::new(segments, limit, None)?;
            runs.write_records((0..517).rev().map(|i| (key(i), votes - i as u32)))?;
            runs.write_records((1..517).step_by(2).map(|i| (key(i), i as u32)))?;
            let index = runs.merge(None)?;
            assert_eq!(
                index.disk_bytes(),
                517 * if limit == votes { 8 } else { 16 }
            );
            for i in 0..517 {
                assert_eq!(
                    index.get(key(i)),
                    if i % 2 == 0 { votes - i as u32 } else { votes }
                );
                assert_eq!(index.get(key(i) - 1), 0);
            }
            index.check()?;
        }
        Ok(())
    }
}
