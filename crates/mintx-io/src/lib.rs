pub mod paths;

use std::fs::File;
use std::io::{BufRead, BufReader, Read};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;

#[derive(Debug, Clone, Eq, PartialEq)]
pub struct Record {
    pub id: String,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

impl Record {
    pub fn reverse_complement_in_place(&mut self) {
        self.seq.reverse();
        for base in &mut self.seq {
            *base = match *base {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' | b'U' | b'u' => b'A',
                _ => b'N',
            };
        }
        if let Some(qual) = &mut self.qual {
            qual.reverse();
        }
    }

    pub fn phred(&self, index: usize) -> u8 {
        self.qual
            .as_ref()
            .and_then(|qual| qual.get(index))
            .copied()
            .map(|value| value.saturating_sub(33).min(60))
            .unwrap_or(40)
    }
}

pub struct Reader {
    input: Box<dyn BufRead>,
    pending_header: Option<String>,
    line: String,
    line_no: usize,
}

impl Reader {
    pub fn from_path(path: &Path) -> Result<Self> {
        let file =
            File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
        let input: Box<dyn Read> = if path
            .extension()
            .and_then(|value| value.to_str())
            .is_some_and(|value| value.eq_ignore_ascii_case("gz"))
        {
            Box::new(MultiGzDecoder::new(file))
        } else {
            Box::new(file)
        };
        Ok(Self::from_bufread(Box::new(BufReader::new(input))))
    }

    pub fn from_bufread(input: Box<dyn BufRead>) -> Self {
        Self {
            input,
            pending_header: None,
            line: String::new(),
            line_no: 0,
        }
    }

    pub fn next_record(&mut self) -> Result<Option<Record>> {
        let Some(header) = self.take_header()? else {
            return Ok(None);
        };
        if let Some(text) = header.strip_prefix('>') {
            return self.read_fasta(text).map(Some);
        }
        if let Some(text) = header.strip_prefix('@') {
            return self.read_fastq(text).map(Some);
        }
        bail!("invalid FASTA/FASTQ header at line {}", self.line_no)
    }

    fn read_fasta(&mut self, header: &str) -> Result<Record> {
        let id = first_token(header);
        let mut seq = Vec::new();
        loop {
            if !self.read_line()? {
                break;
            }
            let line = &self.line;
            if line.starts_with('>') || line.starts_with('@') {
                self.pending_header = Some(line.clone());
                break;
            }
            seq.extend_from_slice(line.trim().as_bytes());
        }
        normalize_sequence(&mut seq);
        Ok(Record {
            id,
            seq,
            qual: None,
        })
    }

    fn read_fastq(&mut self, header: &str) -> Result<Record> {
        let id = first_token(header);
        let mut seq = Vec::new();
        loop {
            if !self.read_line()? {
                bail!("unexpected EOF in FASTQ sequence for {id}");
            }
            let line = &self.line;
            if line.starts_with('+') {
                break;
            }
            seq.extend_from_slice(line.trim().as_bytes());
        }
        if seq.is_empty() {
            bail!("empty FASTQ sequence for {id}");
        }

        let mut qual = Vec::with_capacity(seq.len());
        while qual.len() < seq.len() {
            if !self.read_line()? {
                bail!("unexpected EOF in FASTQ quality for {id}");
            }
            let line = &self.line;
            qual.extend_from_slice(line.as_bytes());
        }
        if qual.len() != seq.len() {
            bail!(
                "FASTQ sequence/quality length mismatch for {id}: {} != {}",
                seq.len(),
                qual.len()
            );
        }
        normalize_sequence(&mut seq);
        Ok(Record {
            id,
            seq,
            qual: Some(qual),
        })
    }

    fn take_header(&mut self) -> Result<Option<String>> {
        if let Some(header) = self.pending_header.take() {
            return Ok(Some(header));
        }
        loop {
            if !self.read_line()? {
                return Ok(None);
            }
            let line = &self.line;
            if line.trim().is_empty() {
                continue;
            }
            if line.starts_with('>') || line.starts_with('@') {
                return Ok(Some(line.clone()));
            }
            bail!(
                "expected FASTA/FASTQ header at line {}, got {:?}",
                self.line_no,
                line
            );
        }
    }

    fn read_line(&mut self) -> Result<bool> {
        self.line.clear();
        if self.input.read_line(&mut self.line)? == 0 {
            return Ok(false);
        }
        self.line_no += 1;
        let len = self.line.trim_end_matches(['\n', '\r']).len();
        self.line.truncate(len);
        Ok(true)
    }
}

#[derive(Debug, Default, Clone, Copy, Eq, PartialEq)]
pub struct ReadStats {
    pub records: u64,
    pub bases: u64,
    pub quality_bases: u64,
}

pub fn for_each_record<F>(paths: &[PathBuf], mut visit: F) -> Result<ReadStats>
where
    F: FnMut(&Record) -> Result<()>,
{
    let mut stats = ReadStats::default();
    for path in paths {
        let mut reader = Reader::from_path(path)?;
        while let Some(record) = reader.next_record()? {
            stats.records += 1;
            stats.bases += record.seq.len() as u64;
            if record.qual.is_some() {
                stats.quality_bases += record.seq.len() as u64;
            }
            visit(&record)?;
        }
    }
    Ok(stats)
}

pub fn normalized_pair_id(id: &str) -> &str {
    id.strip_suffix("/1")
        .or_else(|| id.strip_suffix("/2"))
        .unwrap_or(id)
}

fn first_token(header: &str) -> String {
    header
        .split_whitespace()
        .next()
        .unwrap_or(header)
        .to_string()
}

fn normalize_sequence(seq: &mut [u8]) {
    seq.make_ascii_uppercase();
    for base in seq {
        if *base == b'U' {
            *base = b'T';
        }
    }
}

#[cfg(test)]
mod tests {
    use std::io::{BufReader, Cursor};

    use super::*;

    fn reader(text: &'static [u8]) -> Reader {
        Reader::from_bufread(Box::new(BufReader::new(Cursor::new(text))))
    }

    #[test]
    fn preserves_quality_and_multiline_fastq() {
        let mut reader = reader(b"@r1/1 comment\nacg\ntu\n+\nIII\nII\n");
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.id, "r1/1");
        assert_eq!(record.seq, b"ACGTT");
        assert_eq!(record.qual.as_deref(), Some(&b"IIIII"[..]));
        assert_eq!(record.phred(2), 40);
    }

    #[test]
    fn reverse_complement_reverses_quality() {
        let mut record = Record {
            id: "r".into(),
            seq: b"ACGTN".to_vec(),
            qual: Some(b"12345".to_vec()),
        };
        record.reverse_complement_in_place();
        assert_eq!(record.seq, b"NACGT");
        assert_eq!(record.qual.unwrap(), b"54321");
    }

    #[test]
    fn rejects_quality_length_mismatch() {
        let mut reader = reader(b"@r\nACGT\n+\n!!!\n");
        assert!(reader.next_record().is_err());
    }

    #[test]
    fn preserves_crlf_multiline_fastq_and_quality_whitespace() {
        let mut reader = reader(b"\r\n@r comment\r\n acg \r\ntu\r\n+ r\r\n I\r\nI! \r\n");
        let record = reader.next_record().unwrap().unwrap();
        assert_eq!(record.id, "r");
        assert_eq!(record.seq, b"ACGTT");
        assert_eq!(record.qual.as_deref(), Some(&b" II! "[..]));
        assert!(reader.next_record().unwrap().is_none());
    }

    #[test]
    fn preserves_pending_headers_and_unterminated_last_line() {
        let mut reader = reader(b"\n>one comment\r\nacg\r\n\r\ntu\r\n>two\r\n u ");
        assert_eq!(
            reader.next_record().unwrap().unwrap(),
            Record {
                id: "one".into(),
                seq: b"ACGTT".to_vec(),
                qual: None,
            }
        );
        assert_eq!(reader.next_record().unwrap().unwrap().seq, b"T");
        assert!(reader.next_record().unwrap().is_none());
    }

    #[test]
    fn preserves_error_line_numbers_and_text() {
        let mut invalid = reader(b"\n\r\ninvalid\r\n");
        assert_eq!(
            invalid.next_record().unwrap_err().to_string(),
            "expected FASTA/FASTQ header at line 3, got \"invalid\""
        );
        let mut reader = reader(b"@r\nA\n+\n!\n\ninvalid\n");
        reader.next_record().unwrap().unwrap();
        assert_eq!(
            reader.next_record().unwrap_err().to_string(),
            "expected FASTA/FASTQ header at line 6, got \"invalid\""
        );
    }

    #[test]
    fn preserves_fastq_eof_and_length_errors() {
        for (text, expected) in [
            (&b"@r\nACG\n"[..], "unexpected EOF in FASTQ sequence for r"),
            (&b"@r\n+\n"[..], "empty FASTQ sequence for r"),
            (
                &b"@r\nACG\n+\nII\n"[..],
                "unexpected EOF in FASTQ quality for r",
            ),
            (
                &b"@r\nACG\n+\nIIII\n"[..],
                "FASTQ sequence/quality length mismatch for r: 3 != 4",
            ),
        ] {
            let mut reader = reader(text);
            assert_eq!(reader.next_record().unwrap_err().to_string(), expected);
        }
    }
}
