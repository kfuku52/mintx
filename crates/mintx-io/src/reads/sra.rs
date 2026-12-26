//! One VDB row is a spot. Slice out its biological reads in stored order,
//! keeping singletons and omitting empty or technical segments.
pub(super) mod vdb;

use std::{fmt::Write, ops::Range, path::Path};

use anyhow::{ensure, Context, Result};

use super::{Fragment, Record};
use crate::normalize_base;
use vdb::{Column, Cursor};

pub(super) struct Sra {
    pub(super) emit_ids: bool,
    rows: Range<i64>,
    read: Column,
    quality: Column,
    start: Column,
    length: Column,
    kind: Column,
    cursor: Cursor,
}

impl Sra {
    pub fn open(path: &Path) -> Result<Self> {
        let (cursor, (read, quality, start, length, kind, rows)) = Cursor::open(path, |cursor| {
            let read = cursor.column(c"(INSDC:dna:text)READ")?;
            // The schema projects the original per-base qualities for SRA and
            // the per-read filter as Phred+33 for Lite, including rejected reads.
            let quality = cursor.column(c"(INSDC:quality:text:phred_33)QUALITY")?;
            let start = cursor.column(c"READ_START")?;
            let length = cursor.column(c"READ_LEN")?;
            let kind = cursor.column(c"READ_TYPE")?;
            let rows = cursor.rows(&read)?;
            Ok((read, quality, start, length, kind, rows))
        })?;
        Ok(Self {
            emit_ids: true,
            cursor,
            rows,
            read,
            quality,
            start,
            length,
            kind,
        })
    }

    pub fn next_into(&mut self, with_quality: bool, fragment: &mut Fragment) -> Result<bool> {
        while let Some(row) = self.rows.next() {
            if self
                .spot(row, with_quality, fragment)
                .with_context(|| format!("SRA spot {row}"))?
            {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn spot(&mut self, row: i64, with_quality: bool, fragment: &mut Fragment) -> Result<bool> {
        let starts = self.start.cell(&mut self.cursor, row, 32)?;
        let lengths = self.length.cell(&mut self.cursor, row, 32)?;
        let types = self.kind.cell(&mut self.cursor, row, 8)?;
        let [left, right] = biological_reads(decode_u32(starts), decode_u32(lengths), types)?;
        let Some(left) = left else { return Ok(false) };
        let bases = self.read.cell(&mut self.cursor, row, 8)?;
        let quality = if with_quality {
            let q = self.quality.cell(&mut self.cursor, row, 8)?;
            ensure!(bases.len() == q.len(), "READ and QUALITY lengths differ");
            Some(q)
        } else {
            None
        };
        let id = (self.emit_ids && with_quality).then_some(row);
        let fill = |record: &mut Record, range: Range<usize>| {
            let seq = bases
                .get(range.clone())
                .context("read extends beyond READ")?;
            fill_record(record, id, seq, quality.map(|q| &q[range]))
        };
        fill(&mut fragment.left, left)?;
        if let Some(right) = right {
            fill(fragment.right.get_or_insert_with(Record::default), right)?;
        } else {
            fragment.right = None;
        }
        Ok(true)
    }
}

fn fill_record(
    record: &mut Record,
    id: Option<i64>,
    bases: &[u8],
    quality: Option<&[u8]>,
) -> Result<()> {
    record.id.clear();
    if let Some(id) = id {
        write!(record.id, "{id}")?;
    }
    record.seq.resize(bases.len(), 0);
    for (out, &base) in record.seq.iter_mut().zip(bases) {
        *out = normalize_base(base);
    }
    if let Some(quality) = quality {
        let qual = record.qual.get_or_insert_with(Vec::new);
        qual.clear();
        qual.extend_from_slice(quality);
    } else {
        record.qual = None;
    }
    Ok(())
}

// VDB U32 cells are in native byte order and may be unaligned.
fn decode_u32(bytes: &[u8]) -> impl ExactSizeIterator<Item = u32> + '_ {
    let (words, _) = bytes.as_chunks::<4>();
    words.iter().copied().map(u32::from_ne_bytes)
}

fn biological_reads(
    starts: impl ExactSizeIterator<Item = u32>,
    lengths: impl ExactSizeIterator<Item = u32>,
    types: &[u8],
) -> Result<[Option<Range<usize>>; 2]> {
    // INSDC READ_TYPE_BIOLOGICAL is a flag and can include orientation bits.
    const BIOLOGICAL: u8 = 1;
    ensure!(
        starts.len() == lengths.len() && lengths.len() == types.len(),
        "inconsistent READ_START, READ_LEN and READ_TYPE counts"
    );
    let mut reads = [None, None];
    let mut n = 0;
    let mut previous = 0;
    for ((start, len), &kind) in starts.zip(lengths).zip(types) {
        if len == 0 {
            continue;
        }
        let end = start.checked_add(len).context("invalid read extent")?;
        ensure!(start >= previous, "overlapping read extents");
        previous = end;
        if kind & BIOLOGICAL != 0 {
            ensure!(n < 2, "more than two biological reads");
            reads[n] = Some(start as usize..end as usize);
            n += 1;
        }
    }
    Ok(reads)
}

#[cfg(test)]
mod tests {
    use super::{fill_record, Record};
    use std::ops::Range;

    #[test]
    fn reused_record_replaces_bases_qualities_and_optional_id() -> anyhow::Result<()> {
        let mut read = Record::default();
        fill_record(&mut read, Some(123), b"aaaa", Some(b"IIII"))?;
        let seq = read.seq.as_ptr();
        let qual = read.qual.as_ref().unwrap().as_ptr();
        fill_record(&mut read, Some(42), b"cu", Some(b"!?"))?;
        assert_eq!(read.id, "42");
        assert_eq!(read.seq, b"CT");
        assert_eq!(read.seq.as_ptr(), seq);
        assert_eq!(read.qual.as_deref(), Some(&b"!?"[..]));
        assert_eq!(read.qual.as_ref().unwrap().as_ptr(), qual);

        fill_record(&mut read, None, b"n", Some(b"#"))?;
        assert!(read.id.is_empty());
        assert_eq!(read.qual.as_deref(), Some(&b"#"[..]));
        fill_record(&mut read, None, b"Ug", None)?;
        assert_eq!(read.seq, b"TG");
        assert!(read.qual.is_none());
        Ok(())
    }

    fn biological_reads(
        starts: &[u32],
        lengths: &[u32],
        types: &[u8],
    ) -> anyhow::Result<[Option<Range<usize>>; 2]> {
        super::biological_reads(starts.iter().copied(), lengths.iter().copied(), types)
    }

    #[test]
    fn keeps_spot_boundaries_with_missing_or_technical_segments() {
        assert_eq!(
            biological_reads(&[0, 7, 11, 11], &[7, 4, 0, 2], &[3, 0, 1, 5]).unwrap(),
            [Some(0..7), Some(11..13)]
        );
        assert_eq!(
            biological_reads(&[0, 0], &[0, 4], &[3, 5]).unwrap(),
            [Some(0..4), None]
        );
        assert_eq!(
            biological_reads(&[0, 3], &[3, 4], &[0, 2]).unwrap(),
            [None, None]
        );
        assert_eq!(biological_reads(&[], &[], &[]).unwrap(), [None, None]);
    }

    #[test]
    fn rejects_malformed_spot_layouts() {
        assert!(biological_reads(&[0], &[2], &[]).is_err());
        assert!(biological_reads(&[u32::MAX], &[3], &[1]).is_err());
        assert!(biological_reads(&[0, 2], &[3, 3], &[1, 1]).is_err());
        assert!(biological_reads(&[0, 2, 4], &[2, 2, 2], &[1, 1, 1]).is_err());
    }
}
