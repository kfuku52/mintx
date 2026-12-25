use super::{profile, Index, Marker};
use anyhow::{ensure, Context, Result};
use std::io::{Read, Write};

pub const FORMAT: &str = "mintx-completeness-v2";
pub(super) const K: usize = 6;
const SPACE: u32 = 20u32.pow(K as u32);

/// Dense prefix directory over sorted fixed-width tuples. Keep positions
/// for diagonal voting, including alternate positions on the same marker.
#[derive(Clone, Copy, Eq, Ord, PartialEq, PartialOrd)]
pub(super) struct Seed {
    key: u32,
    pub marker: u16,
    pub position: u16,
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
    pub fn append(seeds: &mut Vec<Self>, marker: usize, length: usize, sequence: &[u8]) {
        for (i, key) in words(sequence) {
            let mask = sequence[i..i + K]
                .iter()
                .fold(0u32, |set, &aa| set | (1 << aa));
            if mask.count_ones() >= 3 {
                seeds.push(Self {
                    key,
                    marker: marker as u16,
                    position: ((i as u64 * length as u64) / sequence.len() as u64) as u16,
                });
            }
        }
    }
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
        let shift = (SPACE as usize / seeds.len())
            .next_power_of_two()
            .trailing_zeros()
            .clamp(4, 16);
        let mut offsets = vec![0; (SPACE >> shift) as usize + 2];
        // Most six-mers are absent. A small exact membership bitmap
        // avoids two random accesses into the much larger posting list.
        let mut present = if seeds.len() >= 100_000 {
            vec![0; (SPACE as usize).div_ceil(64)]
        } else {
            Vec::new()
        };
        for s in &seeds {
            if !present.is_empty() {
                present[(s.key >> 6) as usize] |= 1 << (s.key & 63);
            }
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
            offsets,
            present,
            shift,
        })
    }

    #[inline]
    pub(super) fn lookup(&self, key: u32) -> &[Seed] {
        if !self.present.is_empty() && self.present[(key >> 6) as usize] & (1 << (key & 63)) == 0 {
            return &[];
        }
        let b = (key >> self.shift) as usize;
        let group = &self.seeds[self.offsets[b] as usize..self.offsets[b + 1] as usize];
        let start = group.partition_point(|s| s.key < key);
        let found = &group[start..];
        let n = found.iter().take(33).take_while(|s| s.key == key).count();
        if n > 32 {
            &[]
        } else {
            &found[..n]
        }
    }

    /// Length-delimited, little-endian. The cache verifies the content
    /// digest before decoding. Recheck all bounds used by the hot path.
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

    pub fn decode(mut data: &[u8]) -> Result<Self> {
        fn number(data: &mut &[u8]) -> Result<usize> {
            let mut buf = [0; 2];
            data.read_exact(&mut buf)?;
            Ok(u16::from_le_bytes(buf) as usize)
        }
        fn string(data: &mut &[u8]) -> Result<String> {
            let n = number(data)?;
            Ok(std::str::from_utf8(data.split_off(..n).context("truncated index")?)?.to_owned())
        }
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
        let mut markers = Vec::new();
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
            let matrix = data
                .split_off(..20 * length)
                .context("truncated matrix")?
                .as_chunks::<20>()
                .0
                .iter()
                .map(|row| row.map(|x| x as i8))
                .collect();
            markers.push(Marker {
                id,
                matrix,
                minimum,
                fragment_floor,
            });
        }
        let mut n = [0; 4];
        data.read_exact(&mut n)?;
        let n = u32::from_le_bytes(n) as usize;
        ensure!(
            n.checked_mul(8) == Some(data.len()),
            "invalid seed data size"
        );
        let mut seeds = Vec::with_capacity(n);
        for chunk in data.chunks_exact(8) {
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
        Self::new(name, date, markers, seeds)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reject_old_tag_and_invalid_encoded_fragment_floors() {
        let marker = Marker {
            id: "m".into(),
            minimum: 5,
            matrix: vec![[1; 20]; K],
            fragment_floor: 792,
        };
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
