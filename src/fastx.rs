use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;

#[cfg(test)]
#[derive(Debug, Clone)]
pub struct Record {
    pub id: String,
    pub seq: Vec<u8>,
}

pub struct FastxReader {
    reader: Box<dyn BufRead>,
    pending_header: Option<String>,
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

    #[cfg(test)]
    pub fn next_record(&mut self) -> Result<Option<Record>> {
        let header = match self.take_header()? {
            Some(header) => header,
            None => return Ok(None),
        };

        if let Some(stripped) = header.strip_prefix('>') {
            return Ok(Some(Record {
                id: first_token(stripped),
                seq: self.read_fasta_sequence()?,
            }));
        }
        if let Some(stripped) = header.strip_prefix('@') {
            return Ok(Some(Record {
                id: first_token(stripped),
                seq: self.read_fastq_sequence()?,
            }));
        }

        bail!(
            "expected FASTA/FASTQ header at line {}, got {:?}",
            self.line_no,
            header
        );
    }

    #[cfg(test)]
    pub fn next_sequence(&mut self) -> Result<Option<Vec<u8>>> {
        let mut seq = Vec::new();
        if self.next_sequence_into(&mut seq)? {
            seq.make_ascii_uppercase();
            Ok(Some(seq))
        } else {
            Ok(None)
        }
    }

    pub fn next_sequence_into(&mut self, seq: &mut Vec<u8>) -> Result<bool> {
        seq.clear();
        let kind = match self.take_header_kind()? {
            Some(kind) => kind,
            None => return Ok(false),
        };

        match kind {
            HeaderKind::Fasta => self.read_fasta_sequence_into(seq)?,
            HeaderKind::Fastq => self.read_fastq_sequence_into(seq)?,
        }
        Ok(true)
    }

    #[cfg(test)]
    fn take_header(&mut self) -> Result<Option<String>> {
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
            let trimmed = trim_line(&self.line_buf).trim();
            if !trimmed.is_empty() {
                return Ok(Some(trimmed.to_string()));
            }
        }
    }

    fn take_header_kind(&mut self) -> Result<Option<HeaderKind>> {
        if let Some(header) = self.pending_header.take() {
            return parse_header_kind(&header, self.line_no).map(Some);
        }

        loop {
            self.line_buf.clear();
            let bytes = self.reader.read_line(&mut self.line_buf)?;
            if bytes == 0 {
                return Ok(None);
            }
            self.line_no += 1;
            let trimmed = trim_line(&self.line_buf).trim();
            if !trimmed.is_empty() {
                return parse_header_kind(trimmed, self.line_no).map(Some);
            }
        }
    }

    #[cfg(test)]
    fn read_fasta_sequence(&mut self) -> Result<Vec<u8>> {
        let mut seq = Vec::new();
        self.read_fasta_sequence_into(&mut seq)?;
        seq.make_ascii_uppercase();
        Ok(seq)
    }

    fn read_fasta_sequence_into(&mut self, seq: &mut Vec<u8>) -> Result<()> {
        seq.clear();

        loop {
            self.line_buf.clear();
            let bytes = self.reader.read_line(&mut self.line_buf)?;
            if bytes == 0 {
                break;
            }
            self.line_no += 1;
            let trimmed = trim_line(&self.line_buf).trim();
            if trimmed.starts_with('>') || trimmed.starts_with('@') {
                self.pending_header = Some(trimmed.to_string());
                break;
            }
            if !trimmed.is_empty() {
                seq.extend_from_slice(trimmed.as_bytes());
            }
        }

        Ok(())
    }

    #[cfg(test)]
    fn read_fastq_sequence(&mut self) -> Result<Vec<u8>> {
        let mut seq = Vec::new();
        self.read_fastq_sequence_into(&mut seq)?;
        seq.make_ascii_uppercase();
        Ok(seq)
    }

    fn read_fastq_sequence_into(&mut self, seq: &mut Vec<u8>) -> Result<()> {
        seq.clear();
        self.read_required_line("FASTQ sequence")?;
        seq.extend_from_slice(trim_line(&self.line_buf).as_bytes());

        self.read_required_line("FASTQ plus")?;
        let plus = trim_line(&self.line_buf);
        if !plus.starts_with('+') {
            bail!(
                "expected FASTQ plus line at line {}, got {:?}",
                self.line_no,
                plus
            );
        }
        self.read_required_line("FASTQ quality")?;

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

#[cfg(test)]
fn first_token(header: &str) -> String {
    header
        .split_whitespace()
        .next()
        .unwrap_or(header)
        .to_string()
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
    fn fastq_reader_uppercases_sequence_and_uses_first_token() {
        let mut reader = reader(b"@read1 comment\nacgtn\n+\n!!!!!\n");
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.id, "read1");
        assert_eq!(record.seq, b"ACGTN");
        assert!(reader.next_record().unwrap().is_none());
    }

    #[test]
    fn fastq_sequence_reader_skips_record_ids() {
        let mut reader = reader(b"@read1 comment\nacgtn\n+\n!!!!!\n");
        let seq = reader.next_sequence().unwrap().unwrap();
        assert_eq!(seq, b"ACGTN");
        assert!(reader.next_sequence().unwrap().is_none());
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
    fn fasta_reader_carries_pending_header_between_records() {
        let mut reader = reader(b">tx1 comment\nacg\nTT\n>tx2\ncc\n");
        let first = reader.next_record().unwrap().unwrap();
        let second = reader.next_record().unwrap().unwrap();

        assert_eq!(first.id, "tx1");
        assert_eq!(first.seq, b"ACGTT");
        assert_eq!(second.id, "tx2");
        assert_eq!(second.seq, b"CC");
        assert!(reader.next_record().unwrap().is_none());
    }

    #[test]
    fn fasta_sequence_reader_carries_pending_header_between_records() {
        let mut reader = reader(b">tx1 comment\nacg\nTT\n>tx2\ncc\n");
        let first = reader.next_sequence().unwrap().unwrap();
        let second = reader.next_sequence().unwrap().unwrap();

        assert_eq!(first, b"ACGTT");
        assert_eq!(second, b"CC");
        assert!(reader.next_sequence().unwrap().is_none());
    }
}
