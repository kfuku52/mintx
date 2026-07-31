use std::io::{Read, Write};
use std::path::Path;

use anyhow::{bail, Context, Result};

use crate::{ClosedSyncmerConfig, PairId, ReadPair, StoreConfig};

pub(crate) const MANIFEST_FILE: &str = "manifest.bin";
pub(crate) const READS_FILE: &str = "reads.bin";
pub(crate) const PAGES_FILE: &str = "pages.bin";
pub(crate) const SEEDS_FILE: &str = "seeds.bin";
pub(crate) const POSTINGS_FILE: &str = "postings.bin";
pub(crate) const SPOOL_FILE: &str = "postings.spool";

pub(crate) const VERSION: u32 = 1;
pub(crate) const READ_HEADER_LEN: u64 = 16;
pub(crate) const PAGE_FRAME_HEADER_LEN: u64 = 40;
pub(crate) const PAGE_INDEX_HEADER_LEN: u64 = 32;
pub(crate) const PAGE_INDEX_RECORD_LEN: u32 = 40;
pub(crate) const SEED_INDEX_HEADER_LEN: u64 = 32;
pub(crate) const SEED_INDEX_RECORD_LEN: u64 = 48;
pub(crate) const POSTINGS_HEADER_LEN: u64 = 16;
pub(crate) const SPOOL_RECORD_LEN: u64 = 24;

const MANIFEST_MAGIC: [u8; 8] = *b"MINTXM01";
const READS_MAGIC: [u8; 8] = *b"MINTXR01";
const PAGE_MAGIC: [u8; 8] = *b"MTPAGE01";
const PAGES_MAGIC: [u8; 8] = *b"MINTXP01";
const SEEDS_MAGIC: [u8; 8] = *b"MINTXS01";
const POSTINGS_MAGIC: [u8; 8] = *b"MINTXO01";

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub(crate) struct Manifest {
    pub config: ClosedSyncmerConfig,
    pub page_target_bytes: u64,
    pub max_read_len: u64,
    pub max_record_id_len: u64,
    pub pairs: u64,
    pub pages: u64,
    pub seeds: u64,
    pub postings: u64,
    pub reads_bytes: u64,
    pub pages_bytes: u64,
    pub seeds_bytes: u64,
    pub postings_bytes: u64,
}

impl Manifest {
    pub fn from_build(
        config: &StoreConfig,
        pairs: u64,
        pages: u64,
        seeds: u64,
        postings: u64,
        sizes: [u64; 4],
    ) -> Self {
        Self {
            config: config.seeds,
            page_target_bytes: config.page_target_bytes as u64,
            max_read_len: config.max_read_len as u64,
            max_record_id_len: config.max_record_id_len as u64,
            pairs,
            pages,
            seeds,
            postings,
            reads_bytes: sizes[0],
            pages_bytes: sizes[1],
            seeds_bytes: sizes[2],
            postings_bytes: sizes[3],
        }
    }
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub(crate) struct PageMeta {
    pub page_id: u64,
    pub first_pair_id: u64,
    pub pair_count: u32,
    pub payload_len: u32,
    pub file_offset: u64,
    pub frame_len: u64,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub(crate) struct SeedEntry {
    pub key: u128,
    pub offset: u64,
    pub byte_len: u64,
    pub count: u64,
    pub posting_crc: u32,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) struct SpoolRecord {
    pub key: u128,
    pub pair_id: u64,
}

pub(crate) fn write_read_header(writer: &mut impl Write) -> Result<()> {
    writer.write_all(&READS_MAGIC)?;
    write_u32(writer, VERSION)?;
    write_u32(writer, 0)?;
    Ok(())
}

pub(crate) fn read_read_header(reader: &mut impl Read) -> Result<()> {
    expect_magic(reader, READS_MAGIC, "read-store")?;
    expect_version(reader, "read-store")?;
    let _reserved = read_u32(reader)?;
    Ok(())
}

pub(crate) fn write_page_frame_header(
    writer: &mut impl Write,
    meta: PageMeta,
    checksum: u32,
) -> Result<()> {
    writer.write_all(&PAGE_MAGIC)?;
    write_u64(writer, meta.page_id)?;
    write_u64(writer, meta.first_pair_id)?;
    write_u32(writer, meta.pair_count)?;
    write_u32(writer, meta.payload_len)?;
    write_u32(writer, checksum)?;
    write_u32(writer, 0)?;
    Ok(())
}

pub(crate) fn read_page_frame_header(reader: &mut impl Read) -> Result<(PageMeta, u32)> {
    expect_magic(reader, PAGE_MAGIC, "read page")?;
    let page_id = read_u64(reader)?;
    let first_pair_id = read_u64(reader)?;
    let pair_count = read_u32(reader)?;
    let payload_len = read_u32(reader)?;
    let checksum = read_u32(reader)?;
    let _reserved = read_u32(reader)?;
    Ok((
        PageMeta {
            page_id,
            first_pair_id,
            pair_count,
            payload_len,
            file_offset: 0,
            frame_len: PAGE_FRAME_HEADER_LEN + payload_len as u64,
        },
        checksum,
    ))
}

pub(crate) fn write_page_index_header(
    writer: &mut impl Write,
    pages: u64,
    pairs: u64,
) -> Result<()> {
    writer.write_all(&PAGES_MAGIC)?;
    write_u32(writer, VERSION)?;
    write_u32(writer, PAGE_INDEX_RECORD_LEN)?;
    write_u64(writer, pages)?;
    write_u64(writer, pairs)?;
    Ok(())
}

pub(crate) fn read_page_index_header(reader: &mut impl Read) -> Result<(u64, u64)> {
    expect_magic(reader, PAGES_MAGIC, "page index")?;
    expect_version(reader, "page index")?;
    let record_len = read_u32(reader)?;
    if record_len != PAGE_INDEX_RECORD_LEN {
        bail!(
            "unsupported page-index record length {record_len}, expected {PAGE_INDEX_RECORD_LEN}"
        );
    }
    Ok((read_u64(reader)?, read_u64(reader)?))
}

pub(crate) fn write_page_meta(writer: &mut impl Write, meta: PageMeta) -> Result<()> {
    write_u64(writer, meta.page_id)?;
    write_u64(writer, meta.first_pair_id)?;
    write_u32(writer, meta.pair_count)?;
    write_u32(writer, meta.payload_len)?;
    write_u64(writer, meta.file_offset)?;
    write_u64(writer, meta.frame_len)?;
    Ok(())
}

pub(crate) fn read_page_meta(reader: &mut impl Read) -> Result<PageMeta> {
    Ok(PageMeta {
        page_id: read_u64(reader)?,
        first_pair_id: read_u64(reader)?,
        pair_count: read_u32(reader)?,
        payload_len: read_u32(reader)?,
        file_offset: read_u64(reader)?,
        frame_len: read_u64(reader)?,
    })
}

pub(crate) fn write_seed_index_header(
    writer: &mut impl Write,
    seeds: ClosedSyncmerConfig,
    entries: u64,
    pairs: u64,
) -> Result<()> {
    writer.write_all(&SEEDS_MAGIC)?;
    write_u32(writer, VERSION)?;
    write_u16(writer, seeds.k as u16)?;
    write_u16(writer, seeds.s as u16)?;
    write_u64(writer, entries)?;
    write_u64(writer, pairs)?;
    Ok(())
}

pub(crate) fn read_seed_index_header(
    reader: &mut impl Read,
) -> Result<(ClosedSyncmerConfig, u64, u64)> {
    expect_magic(reader, SEEDS_MAGIC, "seed index")?;
    expect_version(reader, "seed index")?;
    let config = ClosedSyncmerConfig {
        k: read_u16(reader)? as usize,
        s: read_u16(reader)? as usize,
    };
    config.validate().context("invalid seed-index parameters")?;
    Ok((config, read_u64(reader)?, read_u64(reader)?))
}

pub(crate) fn write_seed_entry(writer: &mut impl Write, entry: SeedEntry) -> Result<()> {
    let mut bytes = [0_u8; SEED_INDEX_RECORD_LEN as usize];
    bytes[0..16].copy_from_slice(&entry.key.to_le_bytes());
    bytes[16..24].copy_from_slice(&entry.offset.to_le_bytes());
    bytes[24..32].copy_from_slice(&entry.byte_len.to_le_bytes());
    bytes[32..40].copy_from_slice(&entry.count.to_le_bytes());
    bytes[40..44].copy_from_slice(&entry.posting_crc.to_le_bytes());
    let entry_crc = crc32fast::hash(&bytes[..44]);
    bytes[44..48].copy_from_slice(&entry_crc.to_le_bytes());
    writer.write_all(&bytes)?;
    Ok(())
}

pub(crate) fn read_seed_entry(reader: &mut impl Read) -> Result<SeedEntry> {
    let mut bytes = [0_u8; SEED_INDEX_RECORD_LEN as usize];
    reader.read_exact(&mut bytes)?;
    let expected_crc = u32::from_le_bytes(bytes[44..48].try_into().unwrap());
    if crc32fast::hash(&bytes[..44]) != expected_crc {
        bail!("seed-index entry checksum mismatch");
    }
    Ok(SeedEntry {
        key: u128::from_le_bytes(bytes[0..16].try_into().unwrap()),
        offset: u64::from_le_bytes(bytes[16..24].try_into().unwrap()),
        byte_len: u64::from_le_bytes(bytes[24..32].try_into().unwrap()),
        count: u64::from_le_bytes(bytes[32..40].try_into().unwrap()),
        posting_crc: u32::from_le_bytes(bytes[40..44].try_into().unwrap()),
    })
}

pub(crate) fn write_postings_header(writer: &mut impl Write) -> Result<()> {
    writer.write_all(&POSTINGS_MAGIC)?;
    write_u32(writer, VERSION)?;
    write_u32(writer, 0)?;
    Ok(())
}

pub(crate) fn read_postings_header(reader: &mut impl Read) -> Result<()> {
    expect_magic(reader, POSTINGS_MAGIC, "postings")?;
    expect_version(reader, "postings")?;
    let _reserved = read_u32(reader)?;
    Ok(())
}

pub(crate) fn write_manifest(path: &Path, manifest: Manifest) -> Result<()> {
    let mut writer = std::io::BufWriter::new(
        std::fs::File::create(path)
            .with_context(|| format!("failed to create {}", path.display()))?,
    );
    writer.write_all(&MANIFEST_MAGIC)?;
    write_u32(&mut writer, VERSION)?;
    write_u32(&mut writer, 0)?;
    write_u32(&mut writer, manifest.config.k as u32)?;
    write_u32(&mut writer, manifest.config.s as u32)?;
    write_u64(&mut writer, manifest.page_target_bytes)?;
    write_u64(&mut writer, manifest.max_read_len)?;
    write_u64(&mut writer, manifest.max_record_id_len)?;
    write_u64(&mut writer, manifest.pairs)?;
    write_u64(&mut writer, manifest.pages)?;
    write_u64(&mut writer, manifest.seeds)?;
    write_u64(&mut writer, manifest.postings)?;
    write_u64(&mut writer, manifest.reads_bytes)?;
    write_u64(&mut writer, manifest.pages_bytes)?;
    write_u64(&mut writer, manifest.seeds_bytes)?;
    write_u64(&mut writer, manifest.postings_bytes)?;
    writer.flush()?;
    writer.get_ref().sync_all()?;
    Ok(())
}

pub(crate) fn read_manifest(path: &Path) -> Result<Manifest> {
    let mut reader = std::io::BufReader::new(
        std::fs::File::open(path).with_context(|| format!("failed to open {}", path.display()))?,
    );
    expect_magic(&mut reader, MANIFEST_MAGIC, "manifest")?;
    expect_version(&mut reader, "manifest")?;
    let _reserved = read_u32(&mut reader)?;
    let config = ClosedSyncmerConfig {
        k: read_u32(&mut reader)? as usize,
        s: read_u32(&mut reader)? as usize,
    };
    config
        .validate()
        .context("invalid manifest seed parameters")?;
    Ok(Manifest {
        config,
        page_target_bytes: read_u64(&mut reader)?,
        max_read_len: read_u64(&mut reader)?,
        max_record_id_len: read_u64(&mut reader)?,
        pairs: read_u64(&mut reader)?,
        pages: read_u64(&mut reader)?,
        seeds: read_u64(&mut reader)?,
        postings: read_u64(&mut reader)?,
        reads_bytes: read_u64(&mut reader)?,
        pages_bytes: read_u64(&mut reader)?,
        seeds_bytes: read_u64(&mut reader)?,
        postings_bytes: read_u64(&mut reader)?,
    })
}

pub(crate) fn write_spool_record(writer: &mut impl Write, record: SpoolRecord) -> Result<()> {
    write_u128(writer, record.key)?;
    write_u64(writer, record.pair_id)?;
    Ok(())
}

pub(crate) fn read_spool_record(reader: &mut impl Read) -> Result<Option<SpoolRecord>> {
    let Some(key) = read_u128_or_eof(reader)? else {
        return Ok(None);
    };
    let pair_id = read_u64(reader).context("truncated spool record")?;
    Ok(Some(SpoolRecord { key, pair_id }))
}

pub(crate) fn encode_varint(mut value: u64) -> ([u8; 10], usize) {
    let mut output = [0_u8; 10];
    let mut len = 0;
    loop {
        let mut byte = (value & 0x7f) as u8;
        value >>= 7;
        if value != 0 {
            byte |= 0x80;
        }
        output[len] = byte;
        len += 1;
        if value == 0 {
            return (output, len);
        }
    }
}

pub(crate) fn decode_varints(bytes: &[u8], expected: u64) -> Result<Vec<u64>> {
    let capacity =
        usize::try_from(expected).context("posting count exceeds this platform's address space")?;
    let mut output = Vec::with_capacity(capacity);
    let mut previous = 0_u64;
    let mut value = 0_u64;
    let mut shift = 0_u32;
    for &byte in bytes {
        if shift >= 64 || (shift == 63 && byte & 0x7e != 0) {
            bail!("posting varint overflows u64");
        }
        value |= ((byte & 0x7f) as u64) << shift;
        if byte & 0x80 != 0 {
            shift += 7;
            continue;
        }
        let pair_id = previous
            .checked_add(value)
            .ok_or_else(|| anyhow::anyhow!("posting delta overflows pair ID"))?;
        if !output.is_empty() && pair_id <= previous {
            bail!("posting list is not strictly increasing");
        }
        output.push(pair_id);
        previous = pair_id;
        value = 0;
        shift = 0;
    }
    if shift != 0 {
        bail!("truncated posting varint");
    }
    if output.len() as u64 != expected {
        bail!(
            "posting count mismatch: decoded {}, expected {expected}",
            output.len()
        );
    }
    Ok(output)
}

pub(crate) fn max_encoded_pair_len(max_id_len: usize, max_read_len: usize) -> Result<usize> {
    24_usize
        .checked_add(
            max_id_len
                .checked_mul(2)
                .ok_or_else(|| anyhow::anyhow!("maximum identifier length is too large"))?,
        )
        .and_then(|value| value.checked_add(max_read_len.checked_mul(4)?))
        .ok_or_else(|| anyhow::anyhow!("encoded pair is too large"))
}

pub(crate) fn encoded_pair_len(left: &mintx_io::Record, right: &mintx_io::Record) -> Result<usize> {
    let mut total = 24_usize;
    for record in [left, right] {
        total = total
            .checked_add(record.id.len())
            .and_then(|value| value.checked_add(record.seq.len()))
            .and_then(|value| value.checked_add(record.qual.as_ref().map_or(0, Vec::len)))
            .ok_or_else(|| anyhow::anyhow!("encoded pair is too large"))?;
    }
    Ok(total)
}

pub(crate) fn encode_pair(
    left: &mintx_io::Record,
    right: &mintx_io::Record,
    output: &mut Vec<u8>,
) -> Result<()> {
    write_u32(
        output,
        u32::try_from(left.id.len()).context("left record ID is too long")?,
    )?;
    write_u32(
        output,
        u32::try_from(left.seq.len()).context("left read is too long")?,
    )?;
    write_u32(output, u32::from(left.qual.is_some()))?;
    write_u32(
        output,
        u32::try_from(right.id.len()).context("right record ID is too long")?,
    )?;
    write_u32(
        output,
        u32::try_from(right.seq.len()).context("right read is too long")?,
    )?;
    write_u32(output, u32::from(right.qual.is_some()))?;
    output.extend_from_slice(left.id.as_bytes());
    output.extend_from_slice(&left.seq);
    if let Some(qual) = &left.qual {
        output.extend_from_slice(qual);
    }
    output.extend_from_slice(right.id.as_bytes());
    output.extend_from_slice(&right.seq);
    if let Some(qual) = &right.qual {
        output.extend_from_slice(qual);
    }
    Ok(())
}

pub(crate) fn decode_pair(
    pair_id: u64,
    bytes: &[u8],
    max_read_len: usize,
    max_record_id_len: usize,
) -> Result<ReadPair> {
    if bytes.len() < 24 {
        bail!("encoded pair {pair_id} is shorter than its length header");
    }
    let left_id_len = u32::from_le_bytes(bytes[0..4].try_into().unwrap()) as usize;
    let left_len = u32::from_le_bytes(bytes[4..8].try_into().unwrap()) as usize;
    let left_qual = parse_qual_flag(pair_id, bytes[8..12].try_into().unwrap())?;
    let right_id_len = u32::from_le_bytes(bytes[12..16].try_into().unwrap()) as usize;
    let right_len = u32::from_le_bytes(bytes[16..20].try_into().unwrap()) as usize;
    let right_qual = parse_qual_flag(pair_id, bytes[20..24].try_into().unwrap())?;
    if left_id_len > max_record_id_len || right_id_len > max_record_id_len {
        bail!(
            "encoded pair {pair_id} exceeds max_record_id_len: {left_id_len}, {right_id_len} > {max_record_id_len}"
        );
    }
    if left_len > max_read_len || right_len > max_read_len {
        bail!(
            "encoded pair {pair_id} exceeds max_read_len: {left_len}, {right_len} > {max_read_len}"
        );
    }
    let expected = 24_usize
        .checked_add(left_id_len)
        .and_then(|value| value.checked_add(left_len))
        .and_then(|value| value.checked_add(if left_qual { left_len } else { 0 }))
        .and_then(|value| value.checked_add(right_id_len))
        .and_then(|value| value.checked_add(right_len))
        .and_then(|value| value.checked_add(if right_qual { right_len } else { 0 }))
        .ok_or_else(|| anyhow::anyhow!("encoded pair {pair_id} length overflows"))?;
    if bytes.len() != expected {
        bail!(
            "encoded pair {pair_id} length mismatch: {} != {expected}",
            bytes.len()
        );
    }
    let mut cursor = 24;
    let left_id_end = cursor + left_id_len;
    let left_id = String::from_utf8(bytes[cursor..left_id_end].to_vec())
        .with_context(|| format!("encoded pair {pair_id} has a non-UTF-8 left ID"))?;
    cursor = left_id_end;
    let left_seq_end = cursor + left_len;
    let left_seq = bytes[cursor..left_seq_end].to_vec();
    cursor = left_seq_end;
    let left_quality = if left_qual {
        let end = cursor + left_len;
        let values = bytes[cursor..end].to_vec();
        cursor = end;
        Some(values)
    } else {
        None
    };
    let right_id_end = cursor + right_id_len;
    let right_id = String::from_utf8(bytes[cursor..right_id_end].to_vec())
        .with_context(|| format!("encoded pair {pair_id} has a non-UTF-8 right ID"))?;
    cursor = right_id_end;
    let right_seq_end = cursor + right_len;
    let right_seq = bytes[cursor..right_seq_end].to_vec();
    cursor = right_seq_end;
    let right_quality = right_qual.then(|| bytes[cursor..cursor + right_len].to_vec());
    Ok(ReadPair {
        pair_id: PairId(pair_id),
        left: mintx_io::Record {
            id: left_id,
            seq: left_seq,
            qual: left_quality,
        },
        right: mintx_io::Record {
            id: right_id,
            seq: right_seq,
            qual: right_quality,
        },
    })
}

fn parse_qual_flag(pair_id: u64, bytes: [u8; 4]) -> Result<bool> {
    match u32::from_le_bytes(bytes) {
        0 => Ok(false),
        1 => Ok(true),
        flag => bail!("encoded pair {pair_id} has invalid quality flag {flag}"),
    }
}

fn expect_magic(reader: &mut impl Read, expected: [u8; 8], label: &str) -> Result<()> {
    let mut magic = [0_u8; 8];
    reader
        .read_exact(&mut magic)
        .with_context(|| format!("truncated {label} header"))?;
    if magic != expected {
        bail!("invalid {label} magic");
    }
    Ok(())
}

fn expect_version(reader: &mut impl Read, label: &str) -> Result<()> {
    let version = read_u32(reader)?;
    if version != VERSION {
        bail!("unsupported {label} version {version}, expected {VERSION}");
    }
    Ok(())
}

pub(crate) fn write_u16(writer: &mut impl Write, value: u16) -> Result<()> {
    writer.write_all(&value.to_le_bytes())?;
    Ok(())
}

pub(crate) fn write_u32(writer: &mut impl Write, value: u32) -> Result<()> {
    writer.write_all(&value.to_le_bytes())?;
    Ok(())
}

pub(crate) fn write_u64(writer: &mut impl Write, value: u64) -> Result<()> {
    writer.write_all(&value.to_le_bytes())?;
    Ok(())
}

pub(crate) fn write_u128(writer: &mut impl Write, value: u128) -> Result<()> {
    writer.write_all(&value.to_le_bytes())?;
    Ok(())
}

pub(crate) fn read_u16(reader: &mut impl Read) -> Result<u16> {
    let mut bytes = [0_u8; 2];
    reader.read_exact(&mut bytes)?;
    Ok(u16::from_le_bytes(bytes))
}

pub(crate) fn read_u32(reader: &mut impl Read) -> Result<u32> {
    let mut bytes = [0_u8; 4];
    reader.read_exact(&mut bytes)?;
    Ok(u32::from_le_bytes(bytes))
}

pub(crate) fn read_u64(reader: &mut impl Read) -> Result<u64> {
    let mut bytes = [0_u8; 8];
    reader.read_exact(&mut bytes)?;
    Ok(u64::from_le_bytes(bytes))
}

fn read_u128_or_eof(reader: &mut impl Read) -> Result<Option<u128>> {
    let mut bytes = [0_u8; 16];
    let mut filled = 0;
    while filled < bytes.len() {
        let count = reader.read(&mut bytes[filled..])?;
        if count == 0 {
            if filled == 0 {
                return Ok(None);
            }
            bail!("truncated spool record");
        }
        filled += count;
    }
    Ok(Some(u128::from_le_bytes(bytes)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pair_codec_preserves_complete_records_losslessly() {
        let left = mintx_io::Record {
            id: "read/1 α".into(),
            seq: b"acgtuNRY".to_vec(),
            qual: Some(b"12345678".to_vec()),
        };
        let right = mintx_io::Record {
            id: "read/2".into(),
            seq: b"TGCA".to_vec(),
            qual: None,
        };
        let mut bytes = Vec::new();
        encode_pair(&left, &right, &mut bytes).unwrap();
        let decoded = decode_pair(3, &bytes, 100, 100).unwrap();
        assert_eq!(decoded.pair_id, PairId(3));
        assert_eq!(decoded.left, left);
        assert_eq!(decoded.right, right);
    }

    #[test]
    fn delta_varints_round_trip_boundary_values() {
        let ids = [0_u64, 1, 127, 128, 16_384, u32::MAX as u64, u64::MAX - 1];
        let mut bytes = Vec::new();
        let mut previous = 0;
        for (index, id) in ids.into_iter().enumerate() {
            let delta = if index == 0 { id } else { id - previous };
            let (encoded, len) = encode_varint(delta);
            bytes.extend_from_slice(&encoded[..len]);
            previous = id;
        }
        assert_eq!(decode_varints(&bytes, ids.len() as u64).unwrap(), ids);
    }

    #[test]
    fn varints_reject_non_increasing_postings() {
        let bytes = [1_u8, 0];
        assert!(decode_varints(&bytes, 2).is_err());
    }
}
