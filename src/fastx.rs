use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::Path;

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;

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
