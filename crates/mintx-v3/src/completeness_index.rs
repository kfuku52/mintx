use super::{profile, Index, Marker};
use anyhow::{ensure, Result};
use std::io::{Read, Take, Write};

pub const FORMAT: &str = "mintx-completeness-v2";
pub const CACHE_BUFFER_BYTES: usize = 64 << 10;
pub(super) const K: usize = 6;
const SPACE: u32 = 20u32.pow(K as u32);
// ID length, at least one ID byte, minimum, floor, row count and one row.
const MIN_MARKER_BYTES: u64 = 2 + 1 + 2 + 4 + 2 + 20;
const SEED_BLOCK: usize = 1024;

/// Dense prefix directory over sorted fixed-width tuples. Keep positions
/// for diagonal voting, including alternate positions on the same marker.
#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
pub(super) struct Seed {
    key: u32,
    pub marker: u16,
    pub position: u16,
}

const _: () = assert!(size_of::<Seed>() == 8 && SEED_BLOCK.is_power_of_two());

struct LookupLayout {
    shift: u32,
    presence_shift: u32,
    offsets: usize,
    present: usize,
}

impl LookupLayout {
    fn new(seeds: usize) -> Self {
        let shift = (SPACE as usize / seeds)
            .next_power_of_two()
            .trailing_zeros()
            .clamp(4, 16);
        // Small tables can share a 64-bit filter within each prefix.
        // Always check the full key before accepting either kind of seed.
        let presence_shift = if seeds >= 100_000 { 6 } else { shift };
        Self {
            shift,
            presence_shift,
            offsets: (SPACE >> shift) as usize + 2,
            present: ((SPACE - 1) >> presence_shift) as usize + 1,
        }
    }
}

/// Upper bound on live storage requested by the streamed decoder. IDs,
/// matrix rows and seeds fit byte-for-byte in the file length. Bound the
/// extra marker headers and lookup tables independently before any I/O.
fn streamed_bytes(bytes: u64) -> Option<u64> {
    let markers = (bytes / MIN_MARKER_BYTES).min(u64::from(u16::MAX));
    let seeds = (bytes / 8).clamp(1, u64::from(u32::MAX));
    // Both lookup lengths are nondecreasing in the posting count.
    let layout = LookupLayout::new(seeds as usize);
    let lookup = (layout.offsets as u64 * size_of::<u32>() as u64)
        .checked_add(layout.present as u64 * size_of::<u64>() as u64)?;
    // At most one alternative per matrix row. Only one profile's
    // consensus is live, before constructing the lookup tables.
    let rows = bytes / 20;
    let consensus = rows.min(u64::from(u16::MAX)) * size_of::<(i8, u8)>() as u64;
    let derived = rows * size_of::<Seed>() as u64 + consensus.max(lookup);
    // A moving reallocation can overlap the previous power-of-two
    // reservation with the new one. Lookup tables are built only afterwards.
    let previous = if seeds > SEED_BLOCK as u64 {
        seeds.checked_next_power_of_two()? / 2
    } else {
        0
    };
    bytes
        .checked_add(markers * size_of::<Marker>() as u64)?
        .checked_add(derived.max(previous * size_of::<Seed>() as u64))?
        .checked_add((CACHE_BUFFER_BYTES + SEED_BLOCK * 8 + size_of::<Index>()) as u64)
}

pub(super) fn check_budget(available: u64, bytes: u64) -> Result<()> {
    ensure!(
        streamed_bytes(bytes).is_some_and(|needed| needed <= available),
        "--max-memory budget exhausted loading completeness index ({bytes} bytes on disk)"
    );
    Ok(())
}

pub(super) fn words(sequence: &[u8]) -> impl Iterator<Item = (usize, u32)> + '_ {
    let (mut key, mut run) = (0, 0);
    sequence.iter().enumerate().filter_map(move |(i, &aa)| {
        if aa >= 20 {
            run = 0;
            key = 0;
            return None;
        }
        key = (key % (SPACE / 20)) * 20 + aa as u32;
        run += 1;
        (run >= K).then(|| (i + 1 - K, key))
    })
}

impl Seed {
    fn diverse(word: &[u8]) -> bool {
        word.iter()
            .fold(0u32, |set, &aa| set | (1 << aa))
            .count_ones()
            >= 3
    }

    pub fn append(seeds: &mut Vec<Self>, marker: usize, length: usize, sequence: &[u8]) {
        for (i, key) in words(sequence) {
            if Self::diverse(&sequence[i..i + K]) {
                seeds.push(Self {
                    key,
                    marker: marker as u16,
                    position: ((i as u64 * length as u64) / sequence.len() as u64) as u16,
                });
            }
        }
    }
}

// Try a favorable runner-up only in the strongest consensus word
// containing that column. Leave a word on either side for independent
// support. This table is derived from the matrices, never serialized.
fn alternatives(markers: &[Marker]) -> Vec<Seed> {
    let mut seeds = Vec::with_capacity(markers.iter().map(|m| m.matrix.len()).sum());
    for (id, m) in markers.iter().enumerate() {
        let n = m.matrix.len();
        if n <= 2 * super::scan::VOTE_SPAN as usize {
            continue;
        }
        let peaks: Vec<_> = m
            .matrix
            .iter()
            .map(|row| row.iter().copied().zip(0u8..).max().unwrap())
            .collect();
        for i in K..n - K {
            let (value, residue) = m.matrix[i]
                .iter()
                .copied()
                .zip(0u8..)
                .filter(|&(_, a)| a != peaks[i].1)
                .max()
                .unwrap();
            if value < 8 {
                continue;
            }
            let (score, start) = ((i + 1 - K).max(K)..=i.min(n - 2 * K))
                .map(|p| {
                    (
                        peaks[p..p + K]
                            .iter()
                            .map(|&(v, _)| i32::from(v))
                            .sum::<i32>(),
                        p,
                    )
                })
                .max()
                .unwrap();
            // At least one bit on the substitution and two per residue
            // on average across the resulting word.
            if score - i32::from(peaks[i].0) + i32::from(value) < 16 * K as i32 {
                continue;
            }
            let mut word: [u8; K] = std::array::from_fn(|j| peaks[start + j].1);
            word[i - start] = residue;
            if Seed::diverse(&word) {
                seeds.push(Seed {
                    key: words(&word).next().unwrap().1,
                    marker: id as u16,
                    position: start as u16,
                });
            }
        }
    }
    seeds.sort_unstable();
    seeds
}

pub(super) enum Match<'a> {
    Exact(&'a [Seed]),
    Alternative(&'a Seed),
}

impl Index {
    pub(super) fn new(
        name: String,
        date: String,
        markers: Vec<Marker>,
        seeds: Vec<Seed>,
    ) -> Result<Self> {
        ensure!(
            !seeds.is_empty() && seeds.len() <= u32::MAX as usize,
            "empty or oversized seed index"
        );
        let layout = LookupLayout::new(seeds.len());
        let shift = layout.shift;
        let presence_shift = layout.presence_shift;
        let alternatives = alternatives(&markers);
        let mut offsets = vec![0; layout.offsets];
        // Share a single membership test on the hot path.
        let mut present = vec![0; layout.present];
        for s in seeds.iter().chain(&alternatives) {
            present[(s.key >> presence_shift) as usize] |= 1 << (s.key & 63);
        }
        for s in &seeds {
            offsets[(s.key >> shift) as usize + 1] += 1;
        }
        for i in 1..offsets.len() {
            offsets[i] += offsets[i - 1];
        }
        Ok(Self {
            name,
            date,
            markers,
            seeds,
            alternatives,
            offsets,
            present,
            shift,
            presence_shift,
        })
    }

    #[inline]
    pub(super) fn lookup(&self, key: u32) -> Option<Match<'_>> {
        if self.present[(key >> self.presence_shift) as usize] & (1 << (key & 63)) == 0 {
            return None;
        }
        let b = (key >> self.shift) as usize;
        let group = &self.seeds[self.offsets[b] as usize..self.offsets[b + 1] as usize];
        let start = group.partition_point(|s| s.key < key);
        let found = &group[start..];
        let n = found.iter().take(33).take_while(|s| s.key == key).count();
        if n != 0 {
            return (n <= 32).then(|| Match::Exact(&found[..n]));
        }
        // Only a unique alternative with no exact posting can qualify.
        let alt = &self.alternatives;
        let i = alt.partition_point(|s| s.key < key);
        let seed = alt.get(i)?;
        (seed.key == key && alt.get(i + 1).is_none_or(|s| s.key != key))
            .then_some(Match::Alternative(seed))
    }

    /// Length-delimited, little-endian. The cache also covers the source
    /// digest and this payload with a checksum keyed by lineage.
    pub fn write(&self, mut w: impl Write) -> Result<()> {
        fn string(w: &mut impl Write, s: &str) -> Result<()> {
            w.write_all(&u16::try_from(s.len())?.to_le_bytes())?;
            w.write_all(s.as_bytes())?;
            Ok(())
        }
        string(&mut w, FORMAT)?;
        string(&mut w, &self.name)?;
        string(&mut w, &self.date)?;
        w.write_all(&(self.markers.len() as u16).to_le_bytes())?;
        for m in &self.markers {
            string(&mut w, &m.id)?;
            w.write_all(&(m.minimum as u16).to_le_bytes())?;
            w.write_all(&m.fragment_floor.to_le_bytes())?;
            w.write_all(&(m.matrix.len() as u16).to_le_bytes())?;
            for row in &m.matrix {
                w.write_all(&row.map(|x| x as u8))?;
            }
        }
        w.write_all(&(self.seeds.len() as u32).to_le_bytes())?;
        for s in &self.seeds {
            w.write_all(&s.key.to_le_bytes())?;
            w.write_all(&s.marker.to_le_bytes())?;
            w.write_all(&s.position.to_le_bytes())?;
        }
        Ok(())
    }

    pub fn decode(data: &[u8]) -> Result<Self> {
        Self::read(data, data.len() as u64)
    }

    /// Read exactly one v2 payload from a buffered source. Validate all
    /// counts against the remaining byte budget before allocating tables.
    pub fn read(reader: impl Read, bytes: u64) -> Result<Self> {
        fn number(data: &mut impl Read) -> Result<usize> {
            let mut buf = [0; 2];
            data.read_exact(&mut buf)?;
            Ok(u16::from_le_bytes(buf) as usize)
        }
        fn string(data: &mut Take<impl Read>) -> Result<String> {
            let n = number(data)?;
            ensure!(n as u64 <= data.limit(), "truncated index");
            let mut buf = vec![0; n];
            data.read_exact(&mut buf)?;
            Ok(String::from_utf8(buf)?)
        }
        let mut data = reader.take(bytes);
        ensure!(
            string(&mut data)? == FORMAT,
            "wrong completeness index format"
        );
        let name = string(&mut data)?;
        let date = string(&mut data)?;
        ensure!(
            profile::valid_name(&name) && profile::valid_date(&date),
            "bad lineage metadata"
        );
        let count = number(&mut data)?;
        ensure!(count > 0, "empty index");
        ensure!(
            count as u64 * MIN_MARKER_BYTES <= data.limit(),
            "truncated index"
        );
        let mut markers = Vec::with_capacity(count);
        for _ in 0..count {
            let id = string(&mut data)?;
            let minimum = number(&mut data)?;
            let mut floor = [0; 4];
            data.read_exact(&mut floor)?;
            let fragment_floor = i32::from_le_bytes(floor);
            let length = number(&mut data)?;
            ensure!(
                profile::valid_id(&id)
                    && length > 0
                    && minimum > 0
                    && fragment_floor > 0
                    && markers.last().is_none_or(|m: &Marker| m.id < id),
                "invalid marker metadata"
            );
            ensure!(data.limit() >= 20 * length as u64, "truncated matrix");
            let mut matrix = Vec::with_capacity(length);
            for _ in 0..length {
                let mut row = [0; 20];
                data.read_exact(&mut row)?;
                matrix.push(row.map(|x| x as i8));
            }
            markers.push(Marker::new(id, matrix, minimum, fragment_floor));
        }
        let mut n = [0; 4];
        data.read_exact(&mut n)?;
        let n = u32::from_le_bytes(n) as usize;
        ensure!(8 * n as u64 == data.limit(), "invalid seed data size");
        let mut seeds = Vec::new();
        // Amortize reads over blocks of postings. A matching file length
        // can still describe a sparse or truncated stream, so reserve
        // progressively instead of trusting n for a single allocation.
        let mut block = [0; SEED_BLOCK * 8];
        let mut reserved = 0;
        while seeds.len() < n {
            let remaining = n - seeds.len();
            let entries = remaining.min(block.len() / 8);
            let bytes = &mut block[..entries * 8];
            data.read_exact(bytes)?;
            // Double the requested capacity in whole blocks, capping the
            // final reservation at n. Keep this in sync with streamed_bytes.
            if seeds.len() == reserved {
                let additional = reserved.max(entries).min(remaining);
                seeds.try_reserve_exact(additional)?;
                reserved += additional;
            }
            for chunk in bytes.as_chunks::<8>().0 {
                let key = u32::from_le_bytes(chunk[..4].try_into().unwrap());
                let marker = u16::from_le_bytes(chunk[4..6].try_into().unwrap());
                let position = u16::from_le_bytes(chunk[6..].try_into().unwrap());
                let seed = Seed {
                    key,
                    marker,
                    position,
                };
                ensure!(
                    key < SPACE
                        && (marker as usize) < count
                        && (position as usize) < markers[marker as usize].matrix.len()
                        && seeds.last().is_none_or(|s| *s < seed),
                    "invalid seed entry"
                );
                seeds.push(seed);
            }
        }
        Self::new(name, date, markers, seeds)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn streamed_budget_covers_lookup_and_seed_growth() {
        // The file bounds both posting and matrix counts. Account for
        // the small filter, exact bitmap, and the point where the old
        // seed reservation dominates even with the alternative table.
        for (seeds, lookup, previous) in [
            (99_999u64, 62_500 * 8 + 62_502 * 4, 65_536 * 8),
            (100_000, 8_000_000 + 62_502 * 4, 65_536 * 8),
            (1 << 22, 8_000_000 + 4_000_002 * 4, 1 << 24),
            ((1 << 22) + 1, 8_000_000 + 4_000_002 * 4, 1 << 25),
            ((1 << 23) + 1, 8_000_000 + 4_000_002 * 4, 1 << 26),
        ] {
            let bytes = seeds * 8;
            let markers = (bytes / 31).min(u64::from(u16::MAX));
            let needed = bytes
                + markers * size_of::<Marker>() as u64
                + previous.max(lookup + bytes / 20 * 8)
                + (64 << 10)
                + 8192
                + size_of::<Index>() as u64;
            check_budget(needed, bytes).unwrap();
            assert!(check_budget(needed - 1, bytes).is_err());
        }
        // A 100 MiB cache fits with room for existing RSS under 192 MiB.
        check_budget(180 << 20, 100 << 20).unwrap();
        assert!(check_budget(192 << 20, 8 * u64::from(u32::MAX)).is_err());
        assert!(check_budget(u64::MAX, u64::MAX).is_err());
    }

    #[test]
    fn v2_payload_is_byte_compatible_and_bounded() {
        // Literal v2 fields, independent of the encoder: one row,
        // a fragment floor of 792 and two sorted postings.
        let mut bytes = b"\x15\0mintx-completeness-v2\x09\0toy_odb12\x0a\x002026-01-01\
            \x01\0\x01\0m\x01\0\x18\x03\0\0\x01\0"
            .to_vec();
        bytes.extend([0x80, 0x7f]);
        bytes.extend([0; 18]);
        let count = bytes.len();
        bytes.extend(2u32.to_le_bytes());
        bytes.extend(1u64.to_le_bytes());
        bytes.extend(2u64.to_le_bytes());

        let mut input = bytes.as_slice().chain(&b"trailer"[..]);
        let index = Index::read(&mut input, bytes.len() as u64).unwrap();
        let mut trailer = [0; 7];
        input.read_exact(&mut trailer).unwrap();
        assert_eq!(&trailer, b"trailer");
        assert_eq!(index.markers[0].maximum, 127);
        assert_eq!(index.markers[0].fragment_floor, 792);
        let mut encoded = Vec::new();
        index.write(&mut encoded).unwrap();
        assert_eq!(encoded, bytes);

        for end in 0..bytes.len() {
            assert!(Index::decode(&bytes[..end]).is_err(), "end={end}");
        }
        let last = bytes.len() - 8;
        for invalid in [1, SPACE as u64, 1 << 32, 1 << 48] {
            bytes[last..].copy_from_slice(&invalid.to_le_bytes());
            assert!(Index::decode(&bytes).is_err());
        }
        bytes.truncate(count);
        bytes.extend(u32::MAX.to_le_bytes());
        assert!(Index::decode(&bytes).is_err());
        // Even when the advertised stream length agrees with the count,
        // an EOF before the first seed must not reserve 32 GiB.
        let claimed = bytes.len() as u64 + 8 * u64::from(u32::MAX);
        assert!(Index::read(&bytes[..], claimed).is_err());
    }

    #[test]
    fn reject_old_tag_and_invalid_encoded_fragment_floors() {
        let marker = Marker::new("m".into(), vec![[1; 20]; K], 5, 792);
        let mut seeds = Vec::new();
        Seed::append(&mut seeds, 0, K, &[0, 1, 2, 3, 4, 5]);
        let mut index =
            Index::new("toy_odb12".into(), "2026-01-01".into(), vec![marker], seeds).unwrap();
        let mut bytes = Vec::new();
        index.write(&mut bytes).unwrap();
        assert_eq!(
            Index::decode(&bytes).unwrap().markers[0].fragment_floor,
            792
        );
        bytes[2..2 + FORMAT.len()].copy_from_slice(b"mintx-completeness-v1");
        assert!(Index::decode(&bytes).is_err());
        for invalid in [0, -1] {
            index.markers[0].fragment_floor = invalid;
            bytes.clear();
            index.write(&mut bytes).unwrap();
            assert!(Index::decode(&bytes).is_err());
        }
    }
}
