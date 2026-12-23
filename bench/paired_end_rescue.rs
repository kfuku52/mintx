// Standalone read support for the frozen nucleotide pilot. No reference input.
use std::collections::{HashMap, HashSet};
use std::ffi::{c_char, c_int, c_void, CString};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};

const K: usize = 31;
const MAX_SPAN: usize = 600;
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

// Use system zlib so wait4 includes decompression of both input streams.
// gzopen also reads plain FASTQ. Check for deferred errors at EOF.
#[link(name = "z")]
extern "C" {
    fn gzopen(path: *const c_char, mode: *const c_char) -> *mut c_void;
    fn gzread(file: *mut c_void, buf: *mut c_void, len: u32) -> c_int;
    fn gzerror(file: *mut c_void, err: *mut c_int) -> *const c_char;
    fn gzclose(file: *mut c_void) -> c_int;
}
struct Input(*mut c_void);
impl Input {
    fn open(path: &str) -> Result<BufReader<Self>> {
        let name = CString::new(path)?;
        // Both arguments are live NUL-terminated strings. Own the handle until drop.
        let ptr = unsafe { gzopen(name.as_ptr(), c"rb".as_ptr()) };
        if ptr.is_null() {
            return Err(format!("cannot open {path}").into());
        }
        Ok(BufReader::with_capacity(65536, Self(ptr)))
    }
}
impl Read for Input {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        // zlib writes at most len bytes into this exclusive slice.
        let len = buf.len().min(i32::MAX as usize) as u32;
        let n = unsafe { gzread(self.0, buf.as_mut_ptr().cast(), len) };
        if n <= 0 {
            let mut error = 0;
            unsafe { gzerror(self.0, &mut error) };
            if n < 0 || error != 0 {
                return Err(io::Error::other(format!("FASTQ read error {error}")));
            }
        }
        Ok(n as usize)
    }
}
impl Drop for Input {
    fn drop(&mut self) {
        unsafe { gzclose(self.0) };
    }
}

fn mate_id(header: &[u8], mate: u8) -> Result<(&[u8], bool)> {
    let mut fields = header.split(|c| c.is_ascii_whitespace());
    let mut id = fields.next().unwrap();
    let mut tagged = false;
    if let [name @ .., b'/', tag] = id {
        if *tag != mate {
            return Err("wrong mate suffix".into());
        }
        id = name;
        tagged = true;
    }
    if id.is_empty() || !id.iter().all(u8::is_ascii_graphic) {
        return Err("empty or invalid FASTQ ID".into());
    }
    // ENA instrument-name/1 and Illumina 1:N:... annotations.
    match fields.find(|s| !s.is_empty()) {
        Some([.., b'/', tag] | [tag @ (b'1' | b'2'), b':', ..]) => {
            if *tag != mate {
                return Err("wrong mate annotation".into());
            }
            tagged = true;
        }
        _ => (),
    }
    Ok((id, tagged))
}

#[derive(Default)]
struct Record([Vec<u8>; 4]);

impl Record {
    fn next(&mut self, reader: &mut impl BufRead) -> Result<bool> {
        for (i, line) in self.0.iter_mut().enumerate() {
            line.clear();
            if reader.read_until(b'\n', line)? == 0 {
                if i == 0 {
                    return Ok(false);
                }
                return Err("truncated FASTQ".into());
            }
            if line.last() == Some(&b'\n') {
                line.pop();
                if line.last() == Some(&b'\r') {
                    line.pop();
                }
            }
        }
        let [name, seq, plus, qual] = &mut self.0;
        if !name.starts_with(b"@")
            || !plus.starts_with(b"+")
            || (plus.len() > 1 && plus[1..] != name[1..])
            || seq.is_empty()
            || seq.len() != qual.len()
            || !qual.iter().all(u8::is_ascii_graphic)
        {
            return Err("malformed FASTQ".into());
        }
        seq.make_ascii_uppercase();
        if !seq
            .iter()
            .all(|c| matches!(c, b'A' | b'C' | b'G' | b'T' | b'N'))
        {
            return Err("invalid read base".into());
        }
        Ok(true)
    }
}

fn fasta(text: &str) -> Result<Vec<(&str, Vec<u8>)>> {
    let mut ids = HashSet::new();
    let mut records = Vec::new();
    for line in text.lines() {
        if let Some(h) = line.strip_prefix('>') {
            if !ids.insert(h.split_whitespace().next().ok_or("empty FASTA ID")?) {
                return Err("duplicate FASTA ID".into());
            }
            records.push((h, Vec::new()));
        } else {
            let (_, seq) = records.last_mut().ok_or("missing FASTA header")?;
            seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
        }
    }
    for (_, seq) in &records {
        if seq.is_empty() || !seq.iter().all(|c| b"ACGTN".contains(c)) {
            return Err("bad FASTA sequence".into());
        }
    }
    Ok(records)
}

fn complement(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

struct Join<'a> {
    header: &'a str,
    seq: Vec<u8>,
    start: usize,
    end: usize,
}
fn joins<'a>(base: &[(&str, Vec<u8>)], extras: &'a str) -> Result<Vec<Join<'a>>> {
    if base.is_empty() {
        return Err("empty base".into());
    }
    let parent = |i: usize| -> Result<Vec<u8>> {
        let s = &base.get(i / 2).ok_or("bad parent")?.1;
        if s.contains(&b'N') {
            return Err("ambiguous parent".into());
        }
        Ok(if i % 2 == 1 {
            s.iter().rev().copied().map(complement).collect()
        } else {
            s.clone()
        })
    };
    let mut result = Vec::new();
    for (header, seq) in fasta(extras)? {
        let fields: Vec<_> = header.split_whitespace().collect();
        let [id, mm, "via=nt"] = fields[..] else {
            return Err("expected nt record".into());
        };
        let nums = id
            .strip_prefix("pilot_")
            .ok_or("bad ID")?
            .split('_')
            .map(str::parse::<usize>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        let [a, b, n] = nums[..] else {
            return Err("bad ID".into());
        };
        let (left, right) = (parent(a)?, parent(b)?);
        let end = left.len();
        if a / 2 >= b / 2
            || !(90..=180).contains(&n)
            || end.min(right.len()) < n + 45
            || !seq.starts_with(&left)
            || seq[end..] != right[n..]
        {
            return Err("invalid join".into());
        }
        let errors = left[end - n..]
            .iter()
            .zip(&right)
            .filter(|(x, y)| x != y)
            .count();
        if mm != format!("mm={errors}") || errors * 100 > 8 * n {
            return Err("wrong overlap".into());
        }
        result.push(Join {
            header,
            seq,
            start: end - n,
            end,
        });
    }
    Ok(result)
}

// Visit each strand at every physical position. K is odd: a word can
// never be its own reverse complement. Ns break a run.
fn words(seq: &[u8], mut emit: impl FnMut(usize, u64, u64)) {
    let (mut f, mut r, mut len) = (0u64, 0u64, 0);
    for (i, c) in seq.iter().enumerate() {
        let b = match c {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                len = 0;
                continue;
            }
        };
        f = ((f << 2) | b) & ((1 << (2 * K)) - 1);
        r = (r >> 2) | ((3 - b) << (2 * (K - 1)));
        len += 1;
        if len >= K {
            emit(i + 1 - K, f, r);
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Anchor {
    join: usize,
    pos: usize, // left inclusive start or right exclusive end
    right: bool,
}
type Index = HashMap<u64, Anchor>;

fn index(base: &[(&str, Vec<u8>)], extras: &[Join]) -> Index {
    let mut keys = HashMap::new();
    let mut filter = vec![false; 1 << 20];
    let bucket = |k: u64| (k.wrapping_mul(0x9e3779b97f4a7c15) >> 44) as usize;
    for (join, j) in extras.iter().enumerate() {
        words(&j.seq, |p, f, r| {
            let (key, pos, right) = if p + K <= j.start && j.end + K - p <= MAX_SPAN {
                (f, p, false)
            } else if p >= j.end && p + K - (j.start - K) <= MAX_SPAN {
                (r, p + K, true)
            } else {
                return;
            };
            let mut counts = [0; 4];
            for b in &j.seq[p..p + K] {
                counts[((b >> 1) & 3) as usize] += 1;
            }
            if counts.iter().filter(|&&n| n >= 3).count() < 3 {
                return;
            }
            filter[bucket(key)] = true;
            keys.insert(key, (Anchor { join, pos, right }, [0usize; 2]));
        });
    }
    // The small filter only skips absent keys. Count exact occurrences
    // including non-flank and reverse copies, independently in both catalogs.
    for (source, seq) in base
        .iter()
        .map(|s| (0, &s.1))
        .chain(extras.iter().map(|j| (1, &j.seq)))
    {
        words(seq, |_, f, r| {
            for key in [f, r] {
                if filter[bucket(key)] {
                    if let Some((_, n)) = keys.get_mut(&key) {
                        n[source] += 1;
                    }
                }
            }
        });
    }
    keys.into_iter()
        .filter_map(|(k, (a, n))| (n == [1, 1]).then_some((k, a)))
        .collect()
}

fn locate(index: &Index, joins: &[Join], read: &[u8]) -> Option<Anchor> {
    let mut hit = None;
    words(read.get(..K)?, |_, k, _| hit = index.get(&k).copied());
    let a = hit?;
    let seq = &joins[a.join].seq;
    let exact = if a.right {
        seq[a.pos.checked_sub(read.len())?..a.pos]
            .iter()
            .rev()
            .copied()
            .map(complement)
            .eq(read.iter().copied())
    } else {
        seq[a.pos..].starts_with(read)
    };
    exact.then_some(a)
}

#[derive(Default)]
struct Support {
    pairs: usize,
    coords: HashSet<(usize, usize)>,
}

fn scan(
    joins: &[Join],
    index: &Index,
    mut r1: impl BufRead,
    mut r2: impl BufRead,
) -> Result<(usize, Vec<Support>)> {
    let mut support: Vec<Support> = joins.iter().map(|_| Support::default()).collect();
    let mut ids = HashSet::new();
    let (mut a, mut b) = (Record::default(), Record::default());
    loop {
        let ok = a.next(&mut r1)?;
        if ok != b.next(&mut r2)? {
            return Err("unpaired record".into());
        }
        if !ok {
            break;
        }
        let name = mate_id(&a.0[0][1..], b'1')?;
        if name != mate_id(&b.0[0][1..], b'2')? || !ids.insert(Box::<[u8]>::from(name.0)) {
            return Err(format!("mismatched or duplicate IDs at pair {}", ids.len() + 1).into());
        }
        let (s, t) = (&a.0[1], &b.0[1]);
        let Some(x) = locate(index, joins, s) else {
            continue;
        };
        let Some(y) = locate(index, joins, t) else {
            continue;
        };
        if x.join != y.join || x.right == y.right {
            continue;
        }
        let (left, right) = if x.right {
            (y.pos, x.pos)
        } else {
            (x.pos, y.pos)
        };
        if (s.len().max(t.len())..=MAX_SPAN).contains(&(right - left)) {
            let hits = &mut support[x.join];
            hits.pairs += 1;
            hits.coords.insert((left, right));
        }
    }
    if ids.is_empty() {
        return Err("empty FASTQ".into());
    }
    Ok((ids.len(), support))
}

fn write_extras(
    mut out: impl Write,
    joins: &[Join],
    support: &[Support],
    threshold: usize,
) -> io::Result<()> {
    for (j, s) in joins.iter().zip(support) {
        if s.coords.len() >= threshold {
            writeln!(out, ">{}", j.header)?;
            out.write_all(&j.seq)?;
            writeln!(out)?;
        }
    }
    out.flush()
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    let [_, base, nt, r1, r2, pe1, pe2] = &args[..] else {
        return Err("usage: support BASE.fa NT.fa R1.fq.gz R2.fq.gz PE1.fa PE2.fa".into());
    };
    let text = fs::read_to_string(base)?;
    let records = fasta(&text)?;
    let proposals = fs::read_to_string(nt)?;
    let joins = joins(&records, &proposals)?;
    let index = index(&records, &joins);
    let (pairs, support) = scan(&joins, &index, Input::open(r1)?, Input::open(r2)?)?;
    for (threshold, path) in [(1, pe1), (2, pe2)] {
        write_extras(
            BufWriter::new(File::create_new(path)?),
            &joins,
            &support,
            threshold,
        )?;
    }
    println!("pairs={pairs} anchors={}", index.len());
    for (j, s) in joins.iter().zip(&support) {
        println!(
            "{} {} {}",
            j.header.split_whitespace().next().unwrap(),
            s.pairs,
            s.coords.len()
        );
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(mut seed: u32) -> Vec<u8> {
        (0..900)
            .map(|_| {
                seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
                b"ACGT"[(seed >> 30) as usize]
            })
            .collect()
    }

    fn rc(s: &[u8]) -> Vec<u8> {
        s.iter().rev().copied().map(complement).collect()
    }

    fn fastq(pairs: &[(&[u8], &[u8])]) -> [Vec<u8>; 2] {
        let mut streams = [Vec::new(), Vec::new()];
        for (i, &(a, b)) in pairs.iter().enumerate() {
            for (k, read) in [a, b].into_iter().enumerate() {
                let out = &mut streams[k];
                writeln!(out, "@read{i}/{}", k + 1).unwrap();
                out.extend(read);
                writeln!(out, "\n+\n{}", "I".repeat(read.len())).unwrap();
            }
        }
        streams
    }

    fn fixture(s: &[u8]) -> Vec<(&'static str, Vec<u8>)> {
        vec![("a", rc(&s[..500])), ("b", rc(&s[380..]))]
    }

    fn extra(s: &[u8]) -> String {
        format!(
            ">pilot_1_3_120 mm=0 via=nt\n{}\n",
            std::str::from_utf8(s).unwrap()
        )
    }

    #[test]
    fn both_mate_orders_reverse_parents_and_pcr() {
        let s = dna(56);
        let base = fixture(&s);
        let nt = extra(&s);
        let j = joins(&base, &nt).unwrap();
        let idx = index(&base, &j);
        let a = &s[300..410];
        let b = rc(&s[451..570]);
        let reads = [(a, &b[..]), (&b[..90], &a[..90]), (&b, &s[301..411])];
        for n in 1..=3 {
            let [x, y] = fastq(&reads[..n]);
            let (total, hits) = scan(&j, &idx, x.as_slice(), y.as_slice()).unwrap();
            assert_eq!(
                (total, hits[0].pairs, hits[0].coords.len()),
                (n, n, 1 + usize::from(n == 3))
            );
            for threshold in [1, 2] {
                let mut result = Vec::new();
                write_extras(&mut result, &j, &hits, threshold).unwrap();
                assert_eq!(
                    result,
                    if threshold == 1 || n == 3 {
                        nt.as_bytes()
                    } else {
                        b""
                    }
                );
            }
        }
    }

    #[test]
    fn both_flanks_span_and_full_reads_required() {
        let s = dna(56);
        let base = fixture(&s);
        let nt = extra(&s);
        let j = joins(&base, &nt).unwrap();
        let idx = index(&base, &j);
        let a = &s[300..380];
        let b = rc(&s[500..580]);
        let mut mismatch = b.clone();
        mismatch[79] = complement(b[79]);
        let mut ambiguous = a.to_vec();
        ambiguous[15] = b'N';
        let [x, y] = fastq(&[
            (a, &s[200..280]),
            (a, &rc(&s[200..280])), // same flank
            (a, &s[500..580]),
            (&rc(a), &b), // wrong orientation
            (&s[380..450], &b),
            (&s[350..450], &b),
            (a, &rc(&s[450..530])),
            (&s[..80], &rc(&s[521..601])), // span 601
            (&s[300..581], &b),            // read extends beyond mate
            (a, &dna(24)[..80]),
            (a, &mismatch),
            (&ambiguous, &b),
            (&a[..30], &b),
        ]);
        let (_, hits) = scan(&j, &idx, x.as_slice(), y.as_slice()).unwrap();
        assert_eq!(hits[0].pairs, 0);
        let [x, y] = fastq(&[
            (&s[..80], &rc(&s[520..600])),
            (&s[349..449], &rc(&s[431..531])),
        ]);
        let (_, hits) = scan(&j, &idx, x.as_slice(), y.as_slice()).unwrap();
        assert_eq!(hits[0].coords.len(), 2);
    }

    #[test]
    fn repeated_word_on_either_strand_and_cross_join() {
        let s = dna(56);
        let mut base = fixture(&s);
        let nt = extra(&s);
        let mut j = joins(&base, &nt).unwrap();
        let a = &s[300..380];
        assert!(locate(&index(&base, &j), &j, a).is_some());
        for copy in [a[..K].to_vec(), rc(&a[..K])] {
            base.push(("decoy", copy));
            assert!(locate(&index(&base, &j), &j, a).is_none());
            base.pop();
        }
        let t = dna(57);
        base.extend(fixture(&t));
        j.push(Join {
            header: "other",
            seq: t.clone(),
            start: 380,
            end: 500,
        });
        let idx = index(&base, &j);
        let [x, y] = fastq(&[(a, &rc(&t[500..580]))]);
        let (_, hits) = scan(&j, &idx, x.as_slice(), y.as_slice()).unwrap();
        assert!(hits.iter().all(|h| h.pairs == 0));
        j[1].seq[..K].copy_from_slice(&a[..K]);
        assert!(locate(&index(&base, &j), &j, a).is_none());
    }

    #[test]
    fn reject_bad_input() {
        let s = dna(56);
        let base = fixture(&s);
        let nt = extra(&s);
        for bad in [
            nt.replace("via=nt", "via=aa"),
            nt.replace("mm=0", "mm=1"),
            nt.replace("1_3", "1_7"),
            nt.replace("120", "119"),
            nt[..nt.len() - 2].to_string(),
            nt.repeat(2),
        ] {
            assert!(joins(&base, &bad).is_err());
        }
        for bad in ["AC", "\n", ">x\n", ">x\nTT\n>x\nA", ">a\nAX"] {
            assert!(fasta(bad).is_err());
        }
        assert!(joins(&base, "").unwrap().is_empty());
    }

    #[test]
    fn synchronized_valid_fastq_only() {
        let run = |a: &str, b: &str| scan(&[], &Index::new(), a.as_bytes(), b.as_bytes());
        let a = "@x/1\nAC\n+\n!!\n";
        let b = "@x/2\nAC\n+\n!!\n";
        let u = "@x\r\nAN\r\n+x\r\n##\r\n";
        assert!(run(a, b).is_ok() && run(u, u).is_ok());
        assert!(run(&a.repeat(2), &b.repeat(2)).is_err());
        for bad in [
            "",
            a,
            u,
            &b.repeat(2),
            "@y/2\nAC\n+\n!!\n",
            "@/2\nAC\n+\n!!\n",
            "@x/2\nAC\n+",
            "@x/2\nAC\n+\n!",
            "@x/2\nAC\n+\n! ",
            "@x/2\nAX\n+\n!!",
            "@x/2\nAC\n+z\n!!",
            "@x/2\nAC\n-\n!!",
            "x/2\nAC\n+\n!!",
        ] {
            assert!(run(a, bad).is_err(), "{bad:?}");
        }
        for name in ["x 1:N:0:A", "x instrument/1", "x/1", "x 1/1"] {
            assert_eq!(mate_id(name.as_bytes(), b'1').unwrap(), (&b"x"[..], true));
            assert!(mate_id(name.as_bytes(), b'2').is_err());
        }
    }
}
