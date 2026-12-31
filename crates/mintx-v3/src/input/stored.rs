//! Retain normalized reads for short-read correction and direct RNA polishing.
//! The reader has already normalized case and replaced U with T. Keep reads
//! with ambiguous bases verbatim, including the positions of all gaps.

use mintx_kmer::{decode_base, encode_base};

use anyhow::{Context, Result};
use std::collections::VecDeque;
use std::io::{Read, Seek, Write};
use std::path::Path;

/// Replay the same packed batches, optionally backed by a private scratch file.
/// Batch sizes and exceptional lengths stay in memory, never inferred from disk.
#[derive(Default)]
pub(super) struct Replay {
    queue: VecDeque<Stored>,
    disk: Option<Disk>,
}

struct Disk {
    file: std::fs::File,
    batches: VecDeque<(usize, usize, Vec<usize>)>,
    buffer: Vec<u8>,
}

impl Replay {
    pub fn new(spill: bool, dir: Option<&Path>) -> Result<Self> {
        let mut replay = Self::default();
        if spill {
            let dir = dir.map_or_else(std::env::temp_dir, Path::to_owned);
            replay.disk = Some(Disk {
                file: tempfile::tempfile_in(&dir).with_context(|| {
                    format!("creating correction scratch file in {}", dir.display())
                })?,
                batches: VecDeque::new(),
                buffer: Vec::new(),
            });
        }
        Ok(replay)
    }

    pub fn push(&mut self, batch: Stored) -> Result<()> {
        if let Some(d) = &mut self.disk {
            d.buffer.clear();
            for header in &batch.reads {
                d.buffer.extend_from_slice(&header.to_ne_bytes());
            }
            d.file
                .write_all(&d.buffer)
                .context("writing read headers")?;
            d.file
                .write_all(&batch.bases)
                .context("writing correction scratch")?;
            d.batches
                .push_back((d.buffer.len(), batch.bases.len(), batch.long_lengths));
        } else {
            self.queue.push_back(batch);
        }
        Ok(())
    }

    pub fn batches(&self) -> usize {
        self.queue.len()
    }

    /// Cap the storage retained past correction, including spare capacity.
    pub fn fits(&self, limit: usize) -> bool {
        self.disk.is_none()
            && self.queue.capacity() * size_of::<Stored>()
                + self
                    .queue
                    .iter()
                    .map(|b| {
                        b.bases.capacity()
                            + b.reads.capacity() * size_of::<u16>()
                            + b.long_lengths.capacity() * size_of::<usize>()
                    })
                    .sum::<usize>()
                <= limit
    }

    pub fn rewind(&mut self) -> Result<u64> {
        let Some(d) = &mut self.disk else {
            return Ok(0);
        };
        let bytes = d.file.stream_position()?;
        d.file.rewind()?;
        Ok(bytes)
    }

    pub fn next(&mut self) -> Result<Option<Stored>> {
        let Some(d) = &mut self.disk else {
            return Ok(self.queue.pop_front());
        };
        let Some((headers, n, long_lengths)) = d.batches.pop_front() else {
            return Ok(None);
        };
        d.buffer.resize(headers, 0);
        d.file
            .read_exact(&mut d.buffer)
            .context("reading correction headers")?;
        let reads = d
            .buffer
            .as_chunks::<2>()
            .0
            .iter()
            .copied()
            .map(u16::from_ne_bytes)
            .collect();
        let mut bases = vec![0; n];
        d.file
            .read_exact(&mut bases)
            .context("reading correction scratch")?;
        Ok(Some(Stored {
            bases,
            reads,
            long_lengths,
        }))
    }
}

// Two flags and a 14-bit length per read. Reserve the largest length
// for an entry in long_lengths, in the same order as the reads.
const PACKED: u16 = 1;
const LAST: u16 = 2;
const LONG: usize = (u16::MAX >> 2) as usize;

// Invert pack one byte at a time, with the earliest base in the low bits.
static DECODED: [[u8; 4]; 256] = {
    let mut words = [[0; 4]; 256];
    let mut i = 0;
    while i < words.len() {
        let x = i as u8;
        words[i] = [
            decode_base(x),
            decode_base(x >> 2),
            decode_base(x >> 4),
            decode_base(x >> 6),
        ];
        i += 1;
    }
    words
};

#[derive(Default)]
pub(crate) struct Stored {
    bases: Vec<u8>,
    reads: Vec<u16>,
    long_lengths: Vec<usize>,
}

impl Stored {
    pub(crate) fn read_count(&self) -> usize {
        self.reads.len()
    }

    pub(crate) fn push(&mut self, seq: &[u8], last: bool) {
        let start = self.bases.len();
        let packed = pack(seq, &mut self.bases).is_some();
        if !packed {
            self.bases.truncate(start);
            self.bases.extend_from_slice(seq);
        }
        let len = seq.len().min(LONG);
        if len == LONG {
            self.long_lengths.push(seq.len());
        }
        let mut header = (len as u16) << 2;
        if packed {
            header |= PACKED;
        }
        if last {
            header |= LAST;
        }
        self.reads.push(header);
    }

    /// Visit each stored slice, its base count and the packed and end-of-fragment
    /// flags. Only packed slices can be passed to packed_windows.
    pub(crate) fn encoded(&self, mut visit: impl FnMut(&[u8], usize, bool, bool)) {
        let mut rest = self.bases.as_slice();
        let mut long_lengths = self.long_lengths.iter();
        for &header in &self.reads {
            let mut len = usize::from(header >> 2);
            if len == LONG {
                len = *long_lengths.next().unwrap();
            }
            let packed = header & PACKED != 0;
            let last = header & LAST != 0;
            let bytes = if packed { len.div_ceil(4) } else { len };
            let (head, tail) = rest.split_at(bytes);
            rest = tail;
            visit(head, len, packed, last);
        }
    }

    /// Count concrete reads in their packed representation. Verbatim
    /// reads still need the normal restart at each ambiguous base.
    pub(super) fn count(&self, counter: &mut super::Counter) {
        self.encoded(|head, len, packed, _| {
            if packed {
                counter.observe_packed(head, len);
            } else {
                counter.observe(head);
            }
        });
    }

    /// Edits only affect the scratch buffer, reused across reads in this batch.
    pub(crate) fn visit(&self, mut observe: impl FnMut(&mut [u8], bool)) {
        self.visit_with_packed(|seq, last, _| observe(seq, last));
    }

    /// Offer the original packed bytes alongside the mutable decoded copy.
    pub(super) fn visit_with_packed(
        &self,
        mut observe: impl FnMut(&mut [u8], bool, Option<&[u8]>),
    ) {
        let mut seq = Vec::new();
        self.encoded(|head, len, packed, last| {
            seq.clear();
            if packed {
                seq.reserve(head.len() * 4);
                seq.extend(head.iter().flat_map(|&x| DECODED[x as usize]));
                seq.truncate(len);
            } else {
                seq.extend_from_slice(head);
            }
            observe(&mut seq, last, packed.then_some(head));
        });
    }
}

// Stored places the first base in the low pair. The forward word
// needs that pair first (high), while the reverse strand only needs
// the complement. One update supplies all four overlapping windows.
pub(crate) fn packed_windows<const K: usize>(
    bytes: &[u8],
    len: usize,
    mut visit: impl FnMut([u64; 2]),
) {
    const SWAP: [u8; 256] = {
        let mut table = [0; 256];
        let mut i = 0;
        while i < 256 {
            let x = i as u8;
            table[i] = (x >> 6) | ((x >> 2) & 12) | ((x << 2) & 48) | (x << 6);
            i += 1;
        }
        table
    };
    const { assert!(K > 0 && K + 3 <= 32) };
    let mask = (1u64 << (2 * K)) - 1;
    let warmup = (K - 1) / 4;
    if len < K {
        return;
    }
    let (mut forward, mut reverse) = (0u64, 0u64);
    let mut append = |x: u8| {
        forward = (forward << 8) | u64::from(SWAP[x as usize]);
        reverse = (reverse >> 8) | (u64::from(!x) << (2 * K - 2));
        (forward, reverse)
    };
    for &x in &bytes[..warmup] {
        append(x);
    }
    for (j, &x) in bytes[warmup..].iter().enumerate() {
        let (f, r) = append(x);
        let start = 4 * (j + warmup);
        let strands = |i: usize| [(f >> (6 - 2 * i)) & mask, (r >> (2 * i)) & mask];
        if j != 0 && start + 4 <= len {
            for i in 0..4 {
                visit(strands(i));
            }
        } else {
            // The first and last byte can coincide, including at len=K.
            for i in (K - 1).saturating_sub(start)..(len - start).min(4) {
                visit(strands(i));
            }
        }
    }
}

// Decode whole blocks before packing, so the common case only branches
// once per 32 calls. C/G and T/U each differ by one bit.
#[inline]
fn pack_block(block: &[u8; 32]) -> Option<[u8; 8]> {
    const CG: u8 = b'C' ^ b'G';
    const TU: u8 = b'T' ^ b'U';
    let mut codes = [0u8; 32];
    let mut valid = true;
    for (out, &base) in codes.iter_mut().zip(block) {
        let q = base & !0x20;
        valid &= (q == b'A') | (q & !CG == b'C') | (q & !TU == b'T');
        // ASCII bits 1 and 2 give 0,1,3,2 for A,C,G,T/U. Swap 2 and 3.
        *out = ((q >> 1) & 3) ^ ((q >> 2) & 1);
    }
    if !valid {
        return None;
    }
    let mut packed = [0u8; 8];
    for (calls, pair) in codes
        .as_chunks::<8>()
        .0
        .iter()
        .zip(packed.as_chunks_mut::<2>().0)
    {
        // Shift the four two-bit digits by 24, 18, 12 and 6. Their
        // contributions meet in the top byte of each 32-bit half.
        let x = u64::from_le_bytes(*calls).wrapping_mul(0x0104_1040);
        *pair = [(x >> 24) as u8, (x >> 56) as u8];
    }
    Some(packed)
}

// The last full block may begin in the middle of a byte. Drop just
// enough overlapping bases to align its end with the padded final byte.
#[inline]
fn pack_last(seq: &[u8]) -> Option<[u8; 8]> {
    let raw = pack_block(seq.last_chunk::<32>()?)?;
    let padding = seq.len().wrapping_neg() & 3;
    Some((u64::from_le_bytes(raw) >> (2 * padding)).to_le_bytes())
}

// Use the packed scanner for typical short and merged reads. Below 48
// bases the packing overhead dominates. Keep the block encoder out of
// the two scan loops so each has a small, independent working set.
#[inline(never)]
pub(super) fn pack_short(seq: &[u8]) -> Option<[u8; 128]> {
    if !(48..=512).contains(&seq.len()) {
        return None;
    }
    let mut bytes = [0; 128];
    let (words, tail) = seq.as_chunks::<32>();
    for (word, dst) in words.iter().zip(bytes.as_chunks_mut::<8>().0) {
        *dst = pack_block(word)?;
    }
    if !tail.is_empty() {
        let end = seq.len().div_ceil(4);
        bytes[end - 8..end].copy_from_slice(&pack_last(seq)?);
    }
    Some(bytes)
}

/// Append four bases per byte, with the first base in the low bits. The
/// caller discards any partially encoded prefix on failure.
fn pack(seq: &[u8], dst: &mut Vec<u8>) -> Option<()> {
    dst.reserve(seq.len().div_ceil(4));
    let (words, rest) = seq.as_chunks::<32>();
    for word in words {
        dst.extend_from_slice(&pack_block(word)?);
    }
    if !words.is_empty() && rest.len() >= 8 {
        let tail = pack_last(seq)?;
        // Replace only the bytes of this read that overlap the tail.
        dst.truncate(dst.len() - (8 - rest.len().div_ceil(4)));
        dst.extend_from_slice(&tail);
        return Some(());
    }
    let (blocks, tail) = rest.as_chunks::<4>();
    // Fewer than eight groups remain. Check them together before
    // adding the final partial byte.
    let mut codes = 0;
    dst.extend(blocks.iter().map(|&block| {
        let [a, b, c, d] = block.map(|base| encode_base(base).unwrap_or(u8::MAX));
        codes |= a | b | c | d;
        a | b << 2 | c << 4 | d << 6
    }));
    if codes > 3 {
        return None;
    }
    if !tail.is_empty() {
        let mut value = 0;
        for (i, &b) in tail.iter().enumerate() {
            value |= encode_base(b)? << (i * 2);
        }
        dst.push(value);
    }
    Some(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn replay_retention_counts_spare_capacity_and_excludes_disk() -> Result<()> {
        let mut ram = Replay::new(false, None)?;
        let mut batch = Stored::default();
        batch.push(b"ACGT", true);
        batch.bases.reserve(1 << 16);
        ram.push(batch)?;
        assert!(!ram.fits(1 << 16));
        assert!(ram.fits(1 << 17));
        assert_eq!(ram.batches(), 1);
        let disk = Replay::new(true, None)?;
        assert!(!disk.fits(usize::MAX));
        Ok(())
    }

    #[test]
    fn block_packing_matches_single_calls_including_ambiguities_and_padding() {
        let check = |seq: &[u8]| {
            let mut stored = Stored::default();
            stored.push(b"TT", false);
            stored.push(seq, true);
            let mut expected = vec![0; seq.len().div_ceil(4)];
            let valid = seq.iter().enumerate().all(|(i, &b)| {
                let Some(code) = encode_base(b) else {
                    return false;
                };
                expected[i / 4] |= code << (2 * (i % 4));
                true
            });
            let short = pack_short(seq);
            assert_eq!(short.is_some(), valid && (48..=512).contains(&seq.len()));
            if let Some(bytes) = short {
                assert_eq!(&bytes[..expected.len()], &expected);
            }
            assert_eq!(stored.reads[1] & PACKED != 0, valid);
            assert_eq!(stored.bases[0], 15);
            assert_eq!(&stored.bases[1..], if valid { &expected[..] } else { seq });
        };
        let mut seq: Vec<_> = b"CgtUaGuTcaA".iter().copied().cycle().take(99).collect();
        for len in 0..=seq.len() {
            check(&seq[..len]);
        }
        for i in 0..seq.len() {
            let saved = seq[i];
            for byte in 0..=u8::MAX {
                seq[i] = byte;
                check(&seq);
                if i < 95 {
                    check(&seq[..95]);
                }
            }
            seq[i] = saved;
        }
    }

    #[test]
    fn every_four_base_word_uses_one_byte_and_round_trips() {
        let mut batch = Stored::default();
        let mut reads = Vec::new();
        for &a in b"ACGT" {
            for &b in b"ACGT" {
                for &c in b"ACGT" {
                    for &d in b"ACGT" {
                        let seq = [a, b, c, d];
                        batch.push(&seq, true);
                        reads.push(seq);
                    }
                }
            }
        }
        assert_eq!(batch.bases.len(), 256);
        let mut expected = reads.into_iter();
        batch.visit(|seq, last| {
            assert!(last);
            assert_eq!(seq, expected.next().unwrap());
        });
        assert!(expected.next().is_none());
    }

    #[test]
    fn replay_truncates_every_packed_byte_to_the_recorded_length() -> Result<()> {
        let dir = tempfile::tempdir()?;
        for spill in [false, true] {
            let mut replay = Replay::new(spill, Some(dir.path()))?;
            for n in 1..=4 {
                let mut batch = Stored::default();
                for x in 0..=u8::MAX {
                    // Nonzero padding must not reach this read or the next.
                    batch.bases.push(x);
                    let flag = if x & 1 == 0 { 0 } else { LAST };
                    batch.reads.push((n << 2) | PACKED | flag);
                }
                replay.push(batch)?;
            }
            assert_eq!(replay.rewind()?, if spill { 4 * 256 * 3 } else { 0 });
            for n in 1..=4 {
                let batch = replay.next()?.unwrap();
                for _ in 0..2 {
                    let mut bytes = 0..=u8::MAX;
                    batch.visit(|seq, last| {
                        let x = bytes.next().unwrap();
                        assert_eq!(last, x & 1 != 0);
                        assert_eq!(seq.len(), n);
                        assert!(seq
                            .iter()
                            .copied()
                            .eq((0..n).map(|i| decode_base(x >> (2 * i)))));
                        seq.fill(b'N');
                    });
                    assert!(bytes.next().is_none());
                }
            }
            assert!(replay.next()?.is_none());
        }
        Ok(())
    }

    #[test]
    fn compact_boundaries_preserve_long_and_ambiguous_reads() {
        let mut batch = Stored::default();
        let mut reads = Vec::new();
        for (i, len) in [150, 16_382, 16_383, 25, 16_384, 65_537, 0, 151]
            .into_iter()
            .enumerate()
        {
            let mut bases = b"ACGT"
                .iter()
                .copied()
                .cycle()
                .take(len)
                .collect::<Vec<_>>();
            if i % 2 == 1 {
                bases[len - 1] = b'N';
            }
            let last = i % 3 != 0;
            batch.push(&bases, last);
            reads.push((bases, last));
        }
        assert_eq!(std::mem::size_of_val(&batch.reads[..]), 2 * reads.len());
        assert_eq!(batch.long_lengths, [16_383, 16_384, 65_537]);
        for _ in 0..2 {
            let mut expected = reads.iter();
            batch.visit(|seq, last| {
                let (bases, end) = expected.next().unwrap();
                assert_eq!(seq, bases.as_slice());
                assert_eq!(last, *end);
            });
            assert!(expected.next().is_none());
        }
    }

    #[test]
    fn preserves_partial_bytes_ambiguous_reads_and_fragment_boundaries() {
        let mut batch = Stored::default();
        let mut reads = Vec::new();
        for n in 0..=13 {
            let seq = &b"TGCATGCATGCAT"[..n];
            batch.push(seq, false);
            reads.push((seq.to_vec(), false));
            let mut raw = seq.to_vec();
            raw.push(b'N');
            if n % 4 == 3 {
                raw.extend_from_slice(b"AGRY");
            }
            batch.push(&raw, true);
            reads.push((raw, true));
        }
        for _ in 0..2 {
            let mut expected = reads.iter();
            batch.visit(|seq, last| {
                let (bases, end) = expected.next().unwrap();
                assert_eq!(seq, bases.as_slice());
                assert_eq!(last, *end);
                seq.fill(b'T');
            });
            assert!(expected.next().is_none());
        }
    }
}
