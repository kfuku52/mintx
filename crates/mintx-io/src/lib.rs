pub mod output;
pub mod paths;
pub mod reads;
pub mod trim;

use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};

use anyhow::{bail, Context, Result};
use flate2::read::MultiGzDecoder;

#[derive(Debug, Default, Clone, Eq, PartialEq)]
pub struct Record {
    pub id: String,
    pub seq: Vec<u8>,
    pub qual: Option<Vec<u8>>,
}

impl Record {
    pub fn reverse_complement_in_place(&mut self) {
        self.seq.reverse();
        for base in &mut self.seq {
            *base = mintx_kmer::complement_base(*base);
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
    prefix: Option<BufWriter<File>>,
    // Reading a FASTA record can leave the next header in `line`.
    pending_header: bool,
    line: String,
    line_no: usize,
}

pub fn is_gzip(path: &Path) -> bool {
    path.extension()
        .is_some_and(|ext| ext.eq_ignore_ascii_case("gz"))
}

// Keep most four-line records within one buffer on either path.
const TEXT_BUFFER: usize = 128 * 1024;

fn gzip_input(reader: impl Read + 'static) -> Box<dyn BufRead> {
    Box::new(BufReader::with_capacity(
        TEXT_BUFFER,
        MultiGzDecoder::new(reader),
    ))
}

/// Open a plain or gzip-compressed text input, including concatenated members.
pub fn open_text(path: &Path) -> Result<Box<dyn BufRead>> {
    let file = File::open(path).with_context(|| format!("failed to open {}", path.display()))?;
    if is_gzip(path) {
        Ok(gzip_input(file))
    } else {
        Ok(Box::new(BufReader::with_capacity(TEXT_BUFFER, file)))
    }
}

impl Reader {
    pub fn from_path(path: &Path) -> Result<Self> {
        Ok(Self::from_bufread(open_text(path)?))
    }

    pub fn from_bufread(input: Box<dyn BufRead>) -> Self {
        Self {
            input,
            prefix: None,
            pending_header: false,
            line: String::new(),
            line_no: 0,
        }
    }

    // Replay exactly the consumed bytes (including a pending FASTA header).
    // Keep the original buffered reader for any suffix needed by the next pass.
    fn replay(self) -> Result<Self> {
        let mut prefix = self.prefix.context("missing replay file")?.into_inner()?;
        prefix.rewind()?;
        Ok(Self::from_bufread(Box::new(BufReader::new(
            prefix.chain(self.input),
        ))))
    }

    pub fn next_record(&mut self) -> Result<Option<Record>> {
        let mut record = Record::default();
        Ok(self.next_record_into(&mut record, None)?.then_some(record))
    }

    fn next_record_into(
        &mut self,
        record: &mut Record,
        mate: Option<MateCheck<'_>>,
    ) -> Result<bool> {
        if !std::mem::take(&mut self.pending_header) {
            // Match read_line's retry behavior when a signal interrupts I/O.
            let buf = loop {
                match self.input.fill_buf() {
                    Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
                    result => break result?,
                }
            };
            if buf.is_empty() {
                return Ok(false);
            }
            if let Some((used, header)) = fastq_record(buf, record) {
                if let Some(expected) = mate {
                    check_mate(header, &record.id, expected)?;
                }
                if let Some(prefix) = &mut self.prefix {
                    prefix.write_all(&buf[..used])?;
                }
                self.input.consume(used);
                self.line_no += 4;
                return Ok(true);
            }
            loop {
                if !self.read_line()? {
                    return Ok(false);
                }
                if !self.line.trim().is_empty() {
                    break;
                }
            }
        }
        *record = if let Some(text) = self.line.strip_prefix('>') {
            let id = first_token(text);
            if let Some(expected) = mate {
                check_mate(text, id, expected)?;
            }
            self.read_fasta(id.to_owned())?
        } else if let Some(text) = self.line.strip_prefix('@') {
            let id = first_token(text);
            if let Some(expected) = mate {
                check_mate(text, id, expected)?;
            }
            self.read_fastq(id.to_owned())?
        } else {
            bail!(
                "expected FASTA/FASTQ header at line {}, got {:?}",
                self.line_no,
                self.line
            )
        };
        Ok(true)
    }

    fn read_fasta(&mut self, id: String) -> Result<Record> {
        let mut seq = Vec::new();
        loop {
            if !self.read_line()? {
                break;
            }
            let line = &self.line;
            if line.starts_with('>') || line.starts_with('@') {
                self.pending_header = true;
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

    fn read_fastq(&mut self, id: String) -> Result<Record> {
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

    fn read_line(&mut self) -> Result<bool> {
        self.line.clear();
        if self.input.read_line(&mut self.line)? == 0 {
            return Ok(false);
        }
        if let Some(prefix) = &mut self.prefix {
            prefix.write_all(self.line.as_bytes())?;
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

enum MateCheck<'a> {
    Paired(u8, &'a mut bool),
    Single(&'a mut Option<(String, u8)>),
}

// Check both conventions before discarding the FASTQ description. A lone
// label is also common on SE reads. Only adjacent complementary labels
// with the same normalized ID establish an interleaved pair.
fn check_mate(header: &str, id: &str, check: MateCheck<'_>) -> Result<()> {
    let slash = match id.as_bytes() {
        [.., b'/', n @ b'1'..=b'2'] => Some(n - b'0'),
        _ => None,
    };
    // Both parsers supply first_token(header). Only the prefix of the
    // next field matters, even for a long CASAVA description.
    let description = if header.len() == id.len() {
        ""
    } else {
        header.trim_start()[id.len()..].trim_start()
    };
    let casava = match description.as_bytes() {
        [n @ b'1'..=b'2', b':', b'Y' | b'N', b':', ..] => Some(n - b'0'),
        _ => None,
    };
    if matches!((slash, casava), (Some(a), Some(b)) if a != b) {
        bail!("conflicting mate labels for {id}");
    }
    let label = slash.or(casava);
    match check {
        MateCheck::Paired(expected, labeled) => {
            if label.is_some_and(|n| n != expected) {
                bail!("reversed or duplicate mate label for {id}, expected R{expected}");
            }
            *labeled = label.is_some();
        }
        MateCheck::Single(previous) => {
            let Some(label) = label else {
                *previous = None;
                return Ok(());
            };
            let id = normalized_pair_id(id);
            if let Some((last, mate)) = previous {
                if *mate != label && last == id {
                    bail!("paired FASTQ records for {id} in SE library");
                }
                id.clone_into(last);
                *mate = label;
            } else {
                *previous = Some((id.to_owned(), label));
            }
        }
    }
    Ok(())
}

// Parse a complete four-line record directly from the reader buffer.
// Leave wrapped, split, unterminated and malformed records untouched for
// the general parser, including its UTF-8 and line-number diagnostics.
fn fastq_record<'a>(buf: &'a [u8], record: &mut Record) -> Option<(usize, &'a str)> {
    if buf.first() != Some(&b'@') {
        return None;
    }
    // A plain four-line record only needs UTF-8 validation on the header.
    // Check both data lines for graphic ASCII before using byte offsets.
    let prefix = &buf[..buf.len().min(512)];
    let end = memchr::memchr(b'\n', prefix)?;
    let header = std::str::from_utf8(&buf[1..end])
        .ok()?
        .trim_end_matches('\r');
    let offset = end + 1;
    let bytes = &buf[offset..];
    let start = &prefix[offset..];
    // Refilled pairs often keep their length. A guessed line end must
    // still pass the byte checks below, including for wrapped sequences.
    let previous = record.seq.len();
    let n = if previous != 0 && start.get(previous) == Some(&b'\n') {
        previous
    } else {
        memchr::memchr(b'\n', start)?
    };
    let (bases, quality, used) = if n > 0
        && n <= bytes.len().saturating_sub(4) / 2
        && &bytes[n..n + 3] == b"\n+\n"
        && bytes[2 * n + 3] == b'\n'
        && bytes[0] != b'+'
        && graphic(&bytes[..n])
        && graphic(&bytes[n + 3..2 * n + 3])
    {
        (&bytes[..n], &bytes[n + 3..2 * n + 3], offset + 2 * n + 4)
    } else {
        // CRLF, whitespace, non-ASCII text and descriptions on the + line.
        fastq_lines(buf, prefix.len(), std::str::from_utf8(start).ok()?)?
    };
    record.id.clear();
    record.id.push_str(first_token(header));
    record.seq.clear();
    record.seq.extend(bases.iter().copied().map(normalize_base));
    let qual = record.qual.get_or_insert_with(Vec::new);
    qual.clear();
    qual.extend_from_slice(quality);
    Some((used, header))
}

fn graphic(bytes: &[u8]) -> bool {
    bytes.iter().fold(true, |ok, b| ok & b.is_ascii_graphic())
}

fn fastq_lines<'a>(
    buf: &'a [u8],
    limit: usize,
    rest: &'a str,
) -> Option<(&'a [u8], &'a [u8], usize)> {
    let (seq, rest) = rest.split_once('\n')?;
    let (plus, rest) = rest.split_once('\n')?;
    if !plus.starts_with('+') || seq.starts_with('+') {
        return None;
    }
    let offset = limit - rest.len();
    // A longer quality line can extend beyond the validated prefix.
    // Check just that line (allowing CRLF) without enlarging the prefix
    // scanned for every short record. Split or wrapped lines still fall back.
    let rest = if rest.len() <= seq.len() && buf.len() > limit {
        let bytes = &buf[offset..];
        std::str::from_utf8(&bytes[..bytes.len().min(seq.len() + 2)]).ok()?
    } else {
        rest
    };
    let (qual, _) = rest.split_once('\n')?;
    let used = offset + qual.len() + 1;
    let bases = seq.trim().as_bytes();
    let quality = qual.trim_end_matches('\r').as_bytes();
    if bases.is_empty() || bases.len() != quality.len() {
        return None;
    }
    Some((bases, quality, used))
}

fn first_token(header: &str) -> &str {
    // Instrument IDs usually end at a plain space or the end of the line.
    // Validate that prefix in bulk, keeping Unicode whitespace semantics.
    let id = memchr::memchr(b' ', header.as_bytes()).map_or(header, |end| &header[..end]);
    if !id.is_empty() && graphic(id.as_bytes()) {
        id
    } else {
        header.split_whitespace().next().unwrap_or("")
    }
}

fn normalize_base(base: u8) -> u8 {
    match base.to_ascii_uppercase() {
        b'U' => b'T',
        b => b,
    }
}

/// Apply the same base normalization as FASTA/FASTQ input.
pub fn normalize_sequence(seq: &mut [u8]) {
    for base in seq {
        *base = normalize_base(*base);
    }
}

#[cfg(test)]
mod tests {
    use std::io::{BufReader, Cursor, Write};

    use super::*;
    use flate2::{write::GzEncoder, Compression};

    fn reader(text: &'static [u8]) -> Reader {
        Reader::from_bufread(Box::new(BufReader::new(Cursor::new(text))))
    }

    fn gzip(bytes: &[u8]) -> Vec<u8> {
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder.write_all(bytes).unwrap();
        encoder.finish().unwrap()
    }

    #[test]
    fn complete_gzip_checks_require_both_unchanged_mates_and_eof() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let left = dir.path().join("one.GZ");
        let right = dir.path().join("two.gz");
        let data = [gzip(b"@one\nAT\n+\nII\n"), gzip(b"@two\nCG\n+\nII\n")].concat();
        std::fs::write(&left, &data)?;
        std::fs::write(&right, &data)?;
        let open = || reads::Reads::fingerprinted_gzip(&left, Some(&right), false);
        let check = || -> Result<_> {
            let (mut reads, check) = open()?;
            for id in ["one", "two"] {
                let fragment = reads.next_fragment()?.unwrap();
                assert_eq!(fragment.left.id, id);
                assert_eq!(fragment.right.unwrap().id, id);
            }
            assert!(reads.next_fragment()?.is_none());
            Ok(check)
        };
        let (unread, incomplete) = open()?;
        drop(unread);
        assert!(!incomplete.unchanged(None));
        assert!(check()?.unchanged(None));
        for mate in [&left, &right] {
            let before = check()?;
            let mut other = data.clone();
            other[4] ^= 1; // Same length, changed gzip header.
            std::fs::write(mate, &other)?;
            assert!(!before.unchanged(None));
            std::fs::write(mate, &data)?;
        }
        let before = check()?;
        std::fs::write(&left, [&data[..], &gzip(b"@three\nTT\n+\nII\n")].concat())?;
        assert!(!before.unchanged(None));
        std::fs::write(&left, &data)?;
        let removed = check()?;
        std::fs::remove_file(right)?;
        assert!(!removed.unchanged(None));
        Ok(())
    }

    #[test]
    fn a_gzip_prefix_check_stops_at_the_observed_bytes() -> Result<()> {
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("reads.fq.gz");
        let first = gzip(b"@one\nACGT\n+\nIIII\n");
        let mut data = first.clone();
        // Enough members to leave a suffix outside decoder lookahead.
        for _ in 0..16384 {
            data.extend_from_slice(&first);
        }
        std::fs::write(&path, &data)?;
        let limit = Some(reads::ReadLimit::Reads(1));
        let check = || -> Result<_> {
            let (input, check) = reads::Reads::fingerprinted_gzip(&path, None, false)?;
            let mut input = input.with_limit(limit);
            assert_eq!(input.next_fragment()?.unwrap().left.seq, b"ACGT");
            assert!(input.next_fragment()?.is_none());
            Ok(check)
        };
        let limited = check()?;
        let full = check()?;
        data.truncate(data.len() - first.len());
        std::fs::write(&path, &data)?;
        assert!(limited.unchanged(limit));
        assert!(!full.unchanged(None));
        let changed = check()?;
        data[4] ^= 1;
        std::fs::write(&path, data)?;
        assert!(!changed.unchanged(limit));
        Ok(())
    }

    #[test]
    fn concatenated_gzip_preserves_mixed_records_and_split_utf8_headers() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("mixed.GZ");
        let seq = "acgu".repeat(40_000);
        let mut input = gzip(format!(">first\r\n{seq}\r\n@read-").as_bytes());
        // A UTF-8 character can straddle two gzip members.
        input.extend(gzip(&[0xce]));
        input.extend(gzip(b"\xb1 description\nac\ngt\n+\n@@"));
        input.extend(gzip(b"!!\n>last\ngg"));
        std::fs::write(&path, input).unwrap();
        let mut reader = Reader::from_path(&path).unwrap();
        let first = reader.next_record().unwrap().unwrap();
        assert_eq!(first.id, "first");
        assert_eq!(first.seq, b"ACGT".repeat(40_000));
        let second = reader.next_record().unwrap().unwrap();
        assert_eq!(second.id, "read-α");
        assert_eq!(second.seq, b"ACGT");
        assert_eq!(second.qual.as_deref(), Some(b"@@!!".as_slice()));
        assert_eq!(reader.next_record().unwrap().unwrap().id, "last");
        assert!(reader.next_record().unwrap().is_none());
    }

    #[test]
    fn corrupted_or_truncated_later_gzip_member_is_an_error() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("reads.fastq.gz");
        let mut input = gzip(b"@a\nAA\n+\nII\n");
        input.extend(gzip(b"@b\nGG\n+\n!!\n"));
        let mut corrupt = input.clone();
        let crc = input.len() - 8;
        corrupt[crc] ^= 1;
        input.pop();
        for bytes in [corrupt, input] {
            std::fs::write(&path, bytes).unwrap();
            let result = for_each_record(std::slice::from_ref(&path), |_| Ok(()));
            assert!(result.is_err());
        }
    }

    #[test]
    fn fastq_lookahead_retries_an_interrupted_read() {
        struct InterruptedOnce(&'static [u8], bool);
        impl std::io::Read for InterruptedOnce {
            fn read(&mut self, dst: &mut [u8]) -> std::io::Result<usize> {
                if std::mem::take(&mut self.1) {
                    return Err(std::io::ErrorKind::Interrupted.into());
                }
                self.0.read(dst)
            }
        }
        let input = InterruptedOnce(b"@r\nACGT\n+\nIIII\n", true);
        let mut reader = Reader::from_bufread(Box::new(BufReader::new(input)));
        assert_eq!(reader.next_record().unwrap().unwrap().seq, b"ACGT");
        assert!(reader.next_record().unwrap().is_none());
    }

    #[test]
    fn fastx_ids_use_the_first_token_or_stay_blank() {
        for (header, expected) in [
            ("", ""),
            (" \t ", ""),
            ("\u{2003}", ""),
            (" \tα description", "α"),
        ] {
            for input in [
                format!(">{header}\nAC\n"),
                format!("@{header}\nAC\n+\nII\n"),
                format!("@{header}\nA\nC\n+\nII\n"),
            ] {
                let mut reader = Reader::from_bufread(Box::new(Cursor::new(input)));
                assert_eq!(reader.next_record().unwrap().unwrap().id, expected);
            }
        }
    }

    #[test]
    fn mate_checks_use_the_first_two_whitespace_fields_on_both_paths() {
        for (header, conflict) in [
            ("a-long-instrument-id:1:2:3:4/1 1:N:0:AGTC 2:Y:0:", false),
            ("a-long-instrument-id:1:2:3:4/1 2:N:0:AGTC", true),
            ("  α/1\t\u{2003}2:Y:0:", true),
            ("x/1\u{b}1:N:0: xx", false),
            ("x/1\u{b}2:N:0: xx", true),
            ("x/1 2:N :0:", false),
        ] {
            let id = header.split_whitespace().next().unwrap();
            for input in [
                format!("@{header}\nAC\n+\nII\n"),
                format!("@{header}\nA\nC\n+\nII\n"),
                format!(">{header}\nAC\n"),
            ] {
                let mut reader = Reader::from_bufread(Box::new(Cursor::new(input)));
                let mut record = Record::default();
                let mut labeled = false;
                let result =
                    reader.next_record_into(&mut record, Some(MateCheck::Paired(1, &mut labeled)));
                if conflict {
                    assert_eq!(
                        result.unwrap_err().to_string(),
                        format!("conflicting mate labels for {id}")
                    );
                } else {
                    assert!(result.unwrap());
                    assert_eq!(record.id, id);
                    assert!(labeled);
                }
            }
        }
    }

    #[test]
    fn buffered_quality_crossing_prefix_matches_line_parser_and_checks_utf8() {
        let seq = "acgu".repeat(75);
        let qual = " !@+".repeat(75);
        let text = format!("@read/1 1:N:0:\r\n{seq}\r\n+read\r\n{qual}\r\n");
        let input = format!("{text}@next\nA\n+\n!\n");
        let mut fast = Record::default();
        let (used, _) = fastq_record(input.as_bytes(), &mut fast).unwrap();
        assert_eq!(used, text.len());
        assert_eq!(fast.seq, b"ACGT".repeat(75));
        assert_eq!(fast.qual.as_deref(), Some(qual.as_bytes()));
        for capacity in [1, 511, 512, 513, used - 1, used, input.len()] {
            let stream = BufReader::with_capacity(capacity, Cursor::new(input.clone()));
            let mut reader = Reader::from_bufread(Box::new(stream));
            assert_eq!(reader.next_record().unwrap().unwrap(), fast);
            assert_eq!(reader.next_record().unwrap().unwrap().id, "next");
            assert!(reader.next_record().unwrap().is_none());
        }
        let mut bad = input.into_bytes();
        bad[used - 3] = 0xff;
        assert!(fastq_record(&bad, &mut fast).is_none());
        let mut reader = Reader::from_bufread(Box::new(Cursor::new(bad)));
        assert!(reader.next_record().is_err());
    }

    #[test]
    fn buffered_fastq_matches_split_records_and_preserves_the_next_header() {
        let input =
            "@α comment\r\n aCguN \r\n+ desc\r\n I!@ \r\n@two\nacg\nt\n+\n!!\n!!\n>last\ngg";
        let mut fast = Record::default();
        let (used, header) = fastq_record(input.as_bytes(), &mut fast).unwrap();
        assert_eq!(header, "α comment");
        assert_eq!(fast.id, "α");
        assert_eq!(fast.seq, b"ACGTN");
        assert_eq!(fast.qual.as_deref(), Some(b" I!@ ".as_slice()));
        assert!(input[used..].starts_with("@two"));
        for size in 1..=input.len() {
            let stream = BufReader::with_capacity(size, Cursor::new(input.as_bytes()));
            let mut reader = Reader::from_bufread(Box::new(stream));
            assert_eq!(reader.next_record().unwrap().unwrap(), fast);
            assert_eq!(reader.next_record().unwrap().unwrap().seq, b"ACGT");
            assert_eq!(reader.next_record().unwrap().unwrap().id, "last");
            assert!(reader.next_record().unwrap().is_none());
        }
    }

    #[test]
    fn reused_length_checks_line_boundaries_and_falls_back_without_consuming() {
        let mut rec = Record::default();
        for input in [
            "@x/1\nacgu\n+\n!!@+\n",
            "@x/2 2:N:0:\nGNcc\n+\nII##\n",
            "@y\nA\nGT\n+\n!!!\n",
            "@z\nACGT\n+\n!\n!!\n!\n",
            "@u\nAUGC\n+\n  ! \n",
            "@a\nACGT\n+\n!!\n!\n",
        ] {
            let mut split = Reader::from_bufread(Box::new(BufReader::with_capacity(
                1,
                Cursor::new(input.as_bytes()),
            )));
            let expected = split.next_record();
            let mut whole = reader(input.as_bytes());
            rec.seq.resize(4, b'N');
            let actual = whole.next_record_into(&mut rec, None);
            match expected {
                Ok(Some(record)) => {
                    assert!(actual.unwrap());
                    assert_eq!(rec, record);
                    assert!(whole.next_record().unwrap().is_none());
                }
                Err(error) => assert_eq!(actual.unwrap_err().to_string(), error.to_string()),
                Ok(None) => panic!("missing record"),
            }
        }
    }

    #[test]
    fn varying_lengths_validate_each_line_before_consuming_the_record() {
        let mut record = Record::default();
        for n in [76, 75, 151, 300, 1, 300] {
            let text = format!("@α/1 1:N:0:AC\n{}\n+\n{}\n", "u".repeat(n), "@".repeat(n));
            let mut bytes = text.as_bytes().to_vec();
            // An invalid byte in a later record cannot invalidate this one.
            bytes.extend_from_slice(b"@later\nA\n+\n\xff\n");
            let (used, header) = fastq_record(&bytes, &mut record).unwrap();
            assert_eq!((used, header), (text.len(), "α/1 1:N:0:AC"));
            assert_eq!(record.id, "α/1");
            assert_eq!(record.seq, vec![b'T'; n]);
            assert_eq!(record.qual.as_deref().unwrap(), vec![b'@'; n]);
            let expected = record.clone();
            for pos in [1, used - n - 5, used - 2] {
                let mut bad = bytes[..used].to_vec();
                bad[pos] = 0xff;
                assert!(fastq_record(&bad, &mut record).is_none());
                assert_eq!(record, expected);
            }
            let mut reader = Reader::from_bufread(Box::new(Cursor::new(bytes)));
            assert_eq!(reader.next_record().unwrap().unwrap(), expected);
            assert!(reader.next_record().is_err());
        }
    }

    #[test]
    fn buffered_fastq_leaves_long_and_invalid_records_for_diagnostics() {
        let seq = "au".repeat(300);
        let text = format!("@long\n{seq}\n+\n{}\n", "I".repeat(seq.len()));
        let mut record = Record::default();
        assert!(fastq_record(text.as_bytes(), &mut record).is_none());
        let mut reader = Reader::from_bufread(Box::new(Cursor::new(text)));
        assert_eq!(
            reader.next_record().unwrap().unwrap().seq,
            b"AT".repeat(300)
        );
        for bad in [b"@id\n+AA\n+\n!!!\n".as_slice(), b"@r\nAC\n+\n!\xff\n"] {
            assert!(fastq_record(bad, &mut record).is_none());
            let mut reader = Reader::from_bufread(Box::new(Cursor::new(bad)));
            assert!(reader.next_record().is_err());
        }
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
