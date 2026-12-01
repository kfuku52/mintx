use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;

pub struct FastxReader {
    reader: Box<dyn BufRead>,
    pending_header: Option<HeaderKind>,
    line_buf: String,
    line_no: usize,
}

#[derive(Debug, Clone, Copy, Eq, PartialEq)]
enum HeaderKind {
    Fasta,
    Fastq,
}

impl FastxReader {
    pub fn from_path(path: &Path) -> Result<Self> {
        let file =
            File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
        let reader: Box<dyn Read> = if path
            .extension()
            .and_then(|ext| ext.to_str())
            .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
        {
            Box::new(MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        Ok(Self {
            reader: Box::new(BufReader::new(reader)),
            pending_header: None,
            line_buf: String::new(),
            line_no: 0,
        })
    }

    pub fn next_sequence_into(&mut self, seq: &mut Vec<u8>) -> Result<bool> {
        seq.clear();
        let kind = match self.take_header_kind()? {
            Some(kind) => kind,
            None => return Ok(false),
        };

        self.read_sequence::<false>(kind, seq)?;
        Ok(true)
    }

    fn read_sequence<const CHECK_LAYOUT: bool>(
        &mut self,
        kind: HeaderKind,
        seq: &mut Vec<u8>,
    ) -> Result<()> {
        match kind {
            HeaderKind::Fasta => self.read_fasta_sequence_into(seq),
            HeaderKind::Fastq => self.read_fastq_sequence_into::<CHECK_LAYOUT>(seq),
        }
    }

    pub fn next_pair_into(
        &mut self,
        mate: Option<&mut Self>,
        seq: &mut Vec<u8>,
        other: &mut Vec<u8>,
    ) -> Result<bool> {
        let has_left = self.next_sequence_into(seq)?;
        if let Some(mate) = mate {
            if mate.next_sequence_into(other)? != has_left {
                bail!("paired FASTA/FASTQ inputs contain different record counts");
            }
        } else {
            other.clear();
        }
        Ok(has_left)
    }

    fn take_header_kind(&mut self) -> Result<Option<HeaderKind>> {
        if let Some(header) = self.pending_header.take() {
            return Ok(Some(header));
        }

        loop {
            self.line_buf.clear();
            let bytes = self.reader.read_line(&mut self.line_buf)?;
            if bytes == 0 {
                return Ok(None);
            }
            self.line_no += 1;
            let trimmed = self.line_buf.trim();
            if !trimmed.is_empty() {
                return parse_header_kind(trimmed, self.line_no).map(Some);
            }
        }
    }

    fn read_fasta_sequence_into(&mut self, seq: &mut Vec<u8>) -> Result<()> {
        loop {
            self.line_buf.clear();
            let bytes = self.reader.read_line(&mut self.line_buf)?;
            if bytes == 0 {
                break;
            }
            self.line_no += 1;
            let trimmed = self.line_buf.trim();
            if trimmed.starts_with('>') || trimmed.starts_with('@') {
                self.pending_header = Some(parse_header_kind(trimmed, self.line_no)?);
                break;
            }
            if !trimmed.is_empty() {
                seq.extend_from_slice(trimmed.as_bytes());
            }
        }

        Ok(())
    }

    fn read_fastq_sequence_into<const CHECK_LAYOUT: bool>(
        &mut self,
        seq: &mut Vec<u8>,
    ) -> Result<()> {
        loop {
            self.read_required_line("FASTQ sequence or plus line")?;
            let line = trim_line(&self.line_buf);
            if line.starts_with('+') {
                break;
            }
            if CHECK_LAYOUT && line.len() != line.trim().len() {
                return Err(anyhow::Error::msg(UnusualPairLayout));
            }
            seq.extend_from_slice(line.as_bytes());
        }
        if seq.is_empty() {
            bail!("empty FASTQ sequence at line {}", self.line_no);
        }
        let mut quality_len = 0;
        while quality_len < seq.len() {
            self.read_required_line("FASTQ quality")?;
            quality_len += trim_line(&self.line_buf).len();
        }
        if quality_len != seq.len() {
            bail!(
                "FASTQ sequence/quality length mismatch at line {}: {} != {}",
                self.line_no,
                seq.len(),
                quality_len
            );
        }
        Ok(())
    }

    fn read_required_line(&mut self, label: &str) -> Result<()> {
        self.line_buf.clear();
        let bytes = self.reader.read_line(&mut self.line_buf)?;
        if bytes == 0 {
            bail!("unexpected EOF while reading {label}");
        }
        self.line_no += 1;
        Ok(())
    }
}

// Historical FASTX readers differ on padded FASTQ sequences and indented
// FASTA headers. Keep the separate validation/counting path for those files.
#[derive(Debug)]
pub struct UnusualPairLayout;

impl std::fmt::Display for UnusualPairLayout {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("nonstandard paired FASTX layout")
    }
}

pub fn for_each_checked_pair(
    left: &Path,
    right: &Path,
    mut visit: impl FnMut(&[u8], &[u8]) -> Result<()>,
) -> Result<ReadStats> {
    let mut left = FastxReader::from_path(left)?;
    let mut right = FastxReader::from_path(right)?;
    let (mut left_seq, mut right_seq) = (Vec::new(), Vec::new());
    let mut stats = ReadStats::default();
    for pair in 1_u64.. {
        let left_kind = left.take_header_kind()?;
        let right_kind = right.take_header_kind()?;
        verify_pair_ids(
            pair,
            checked_id(&left, left_kind)?,
            checked_id(&right, right_kind)?,
        )?;
        let (Some(left_kind), Some(right_kind)) = (left_kind, right_kind) else {
            break;
        };
        left_seq.clear();
        right_seq.clear();
        left.read_sequence::<true>(left_kind, &mut left_seq)?;
        right.read_sequence::<true>(right_kind, &mut right_seq)?;
        visit(&left_seq, &right_seq)?;
        stats.records += 2;
        stats.bases += left_seq.len() + right_seq.len();
    }
    Ok(stats)
}

fn checked_id(reader: &FastxReader, kind: Option<HeaderKind>) -> Result<Option<&str>> {
    if kind.is_none() {
        return Ok(None);
    }
    let line = trim_line(&reader.line_buf);
    let header = line
        .strip_prefix(['>', '@'])
        .ok_or_else(|| anyhow::Error::msg(UnusualPairLayout))?;
    Ok(Some(header.split_whitespace().next().unwrap_or(header)))
}

fn verify_pair_ids(pair: u64, left: Option<&str>, right: Option<&str>) -> Result<()> {
    use mintx_io::normalized_pair_id;
    match (left, right) {
        (None, None) => Ok(()),
        (Some(a), Some(b)) if !a.is_empty() && normalized_pair_id(a) == normalized_pair_id(b) => {
            Ok(())
        }
        _ => bail!(
            "paired input mismatch at record {pair}: left={:?}, right={:?}",
            left.unwrap_or("<EOF>"),
            right.unwrap_or("<EOF>")
        ),
    }
}

pub fn validate_pair_ids(left: &Path, right: &Path) -> Result<()> {
    use mintx_io::Reader;
    let mut left = Reader::from_path(left)?;
    let mut right = Reader::from_path(right)?;
    for pair in 1_u64.. {
        let (a, b) = (left.next_record()?, right.next_record()?);
        verify_pair_ids(
            pair,
            a.as_ref().map(|r| r.id.as_str()),
            b.as_ref().map(|r| r.id.as_str()),
        )?;
        if a.is_none() {
            break;
        }
    }
    Ok(())
}

pub fn for_each_sequence<F>(paths: &[std::path::PathBuf], mut f: F) -> Result<ReadStats>
where
    F: FnMut(&[u8]) -> Result<()>,
{
    let mut stats = ReadStats::default();
    for path in paths {
        let mut reader = FastxReader::from_path(path)?;
        let mut seq = Vec::new();
        while reader.next_sequence_into(&mut seq)? {
            stats.records += 1;
            stats.bases += seq.len();
            f(&seq)?;
        }
    }
    Ok(stats)
}

#[derive(Debug, Default, Clone, Copy)]
pub struct ReadStats {
    pub records: usize,
    pub bases: usize,
}

fn trim_line(line: &str) -> &str {
    line.trim_end_matches(['\n', '\r'])
}

fn parse_header_kind(header: &str, line_no: usize) -> Result<HeaderKind> {
    if header.starts_with('>') {
        Ok(HeaderKind::Fasta)
    } else if header.starts_with('@') {
        Ok(HeaderKind::Fastq)
    } else {
        bail!("expected FASTA/FASTQ header at line {line_no}, got {header:?}")
    }
}

#[cfg(test)]
mod tests {
    use std::io::{BufReader, Cursor};

    use super::*;

    fn reader(data: &'static [u8]) -> FastxReader {
        FastxReader {
            reader: Box::new(BufReader::new(Cursor::new(data))),
            pending_header: None,
            line_buf: String::new(),
            line_no: 0,
        }
    }

    #[test]
    fn fastq_sequence_reader_reuses_caller_buffer() {
        let mut reader = reader(b"@read1 comment\nacgtn\n+\n!!!!!\n@read2\nTT\n+\n!!\n");
        let mut seq = Vec::with_capacity(16);
        let ptr = seq.as_ptr();

        assert!(reader.next_sequence_into(&mut seq).unwrap());
        assert_eq!(seq, b"acgtn");
        assert_eq!(seq.as_ptr(), ptr);

        assert!(reader.next_sequence_into(&mut seq).unwrap());
        assert_eq!(seq, b"TT");
        assert_eq!(seq.as_ptr(), ptr);
        assert!(!reader.next_sequence_into(&mut seq).unwrap());
        assert!(seq.is_empty());
    }

    #[test]
    fn fastq_checks_multiline_sequence_and_quality_lengths() {
        let mut r = reader(b"@r\r\nac\r\ngt\r\n+\r\n@@\r\n!!\r\n");
        let mut seq = Vec::new();
        assert!(r.next_sequence_into(&mut seq).unwrap());
        assert_eq!(seq, b"acgt");
        for invalid in [&b"@r\nACG\n+\n!!\n"[..], b"@r\nACG\n+\n!!!!\n"] {
            assert!(reader(invalid).next_sequence_into(&mut seq).is_err());
        }
    }

    #[test]
    fn fasta_sequence_reader_carries_pending_header_between_records() {
        let mut reader = reader(b">tx1 comment\nacg\nTT\n>tx2\ncc\n");
        let mut seq = Vec::new();

        assert!(reader.next_sequence_into(&mut seq).unwrap());
        assert_eq!(seq, b"acgTT");
        assert!(reader.next_sequence_into(&mut seq).unwrap());
        assert_eq!(seq, b"cc");
        assert!(!reader.next_sequence_into(&mut seq).unwrap());
        assert!(seq.is_empty());
    }
}
