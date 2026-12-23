//! Raw evidence, before clipping, merging or correction. Standalone (rustc).
use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::process::{Child, ChildStdout, Command, Stdio};

fn words(seq: &[u8], k: usize, mut visit: impl FnMut(usize, u64)) {
    let (mut f, mut r, mut first) = (0u64, 0u64, 0);
    for (i, b) in seq.iter().enumerate() {
        let code = match b.to_ascii_uppercase() {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                first = i + 1;
                continue;
            }
        };
        f = (f << 2 | code) & ((1 << (2 * k)) - 1);
        r = (r >> 2) | ((3 - code) << (2 * k - 2));
        if i + 1 >= first + k {
            visit(i + 1 - k, f.min(r));
        }
    }
}

// A bitmap miss avoids a lookup. Always verify the entire key on a hit.
struct Index<T> {
    bitmap: Vec<u64>,
    map: HashMap<u64, T>,
    shift: u32,
}

impl<T: Default> Index<T> {
    fn new(bits: u32, size: usize) -> Self {
        Self {
            bitmap: vec![0; 1 << (bits - 6)],
            map: HashMap::with_capacity(size),
            shift: 64 - bits,
        }
    }
    fn slot(&self, key: u64) -> usize {
        (key.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> self.shift) as usize
    }
    fn add(&mut self, key: u64) {
        let i = self.slot(key);
        self.bitmap[i >> 6] |= 1 << (i & 63);
        self.map.entry(key).or_default();
    }
    fn get_mut(&mut self, key: u64) -> Option<&mut T> {
        let i = self.slot(key);
        if self.bitmap[i >> 6] >> (i & 63) & 1 == 0 {
            return None;
        }
        self.map.get_mut(&key)
    }
}

#[derive(Default)]
struct Depth {
    last: u32,
    pairs: u32,
}

impl Depth {
    fn observe(&mut self, pair: u32) {
        if self.last != pair {
            self.pairs += 1;
            self.last = pair;
        }
    }
}

struct Fastq {
    child: Child,
    reader: BufReader<ChildStdout>,
    line: Vec<u8>,
}

impl Fastq {
    fn open(path: &str) -> Self {
        let mut child = Command::new("gzip")
            .args(["-dc", path])
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let reader = BufReader::new(child.stdout.take().unwrap());
        Self {
            child,
            reader,
            line: Vec::new(),
        }
    }
    fn line(&mut self) -> &[u8] {
        self.line.clear();
        assert!(self.reader.read_until(b'\n', &mut self.line).unwrap() > 0);
        self.line.trim_ascii_end()
    }
    fn scan(&mut self, mut visit: impl FnMut(&[u8])) {
        assert!(self.line().starts_with(b"@"));
        let seq = self.line();
        let len = seq.len();
        visit(seq);
        assert!(self.line().starts_with(b"+"));
        assert_eq!(self.line().len(), len);
    }
    fn finish(mut self) {
        assert!(self.reader.fill_buf().unwrap().is_empty());
        assert!(self.child.wait().unwrap().success());
    }
}

fn longest(seq: &[u8], k: usize, index: &Index<Depth>, min: u32) -> (usize, usize) {
    let (mut start, mut end, mut best) = (0, 0, (0, 0));
    words(seq, k, |i, key| {
        if index.map[&key].pairs >= min {
            if end != i + k - 1 || end == 0 {
                start = i;
            }
            end = i + k;
            if end - start > best.1 {
                best = (start, end - start);
            }
        }
    });
    best
}

// Intervals arrive in reference order with the same width. Only the part
// extending the previous right endpoint contributes new bases.
#[derive(Default)]
struct Union {
    end: usize,
    bases: usize,
    holes: usize,
    largest: usize,
}

impl Union {
    fn add(&mut self, pos: usize, k: usize) {
        if self.end != 0 && pos > self.end {
            self.holes += 1;
            self.largest = self.largest.max(pos - self.end);
        }
        self.bases += pos + k - pos.max(self.end);
        self.end = pos + k;
    }
}

fn coverage(seq: &[u8], k: usize, counts: &Index<Depth>, copies: &Index<u32>) {
    let [mut all, mut twice, mut unique, mut both] = [(); 4].map(|_| Union::default());
    words(seq, k, |pos, key| {
        let depth = counts.map[&key].pairs;
        if depth > 0 {
            all.add(pos, k);
            if depth >= 2 {
                twice.add(pos, k);
            }
            let n = copies.map[&key];
            assert!(n > 0);
            if n == 1 {
                unique.add(pos, k);
                if depth >= 2 {
                    both.add(pos, k);
                }
            }
        }
    });
    print!(
        "\t{}\t{}\t{}\t{}\t{}\t{}",
        all.bases, twice.bases, unique.bases, both.bases, all.holes, all.largest
    );
}

fn read_pairs(args: &[String], pairs: u32, mut visit: impl FnMut(u32, &[u8])) {
    let mut mates = [Fastq::open(&args[3]), Fastq::open(&args[4])];
    for pair in 1..=pairs {
        for mate in &mut mates {
            mate.scan(|seq| visit(pair, seq));
        }
    }
    for mate in mates {
        mate.finish();
    }
}

// Did one unprocessed read span both consecutive syncmers? Use a prefix
// index, then verify every base of the k + gap string in either orientation.
fn crossings(args: &[String], k: usize, pairs: u32, refs: &[(&str, &str)]) {
    let mut index = Index::<Vec<(usize, Vec<u8>)>>::new(19, 0);
    let mut counts: Vec<_> = refs.iter().map(|_| Depth::default()).collect();
    for (i, (_, s)) in refs.iter().enumerate() {
        assert!((k + 1..=k + 8).contains(&s.len()));
        let rev = s
            .bytes()
            .rev()
            .map(|b| match b {
                b'A' => b'T',
                b'C' => b'G',
                b'G' => b'C',
                b'T' => b'A',
                _ => panic!("ambiguous transition"),
            })
            .collect::<Vec<_>>();
        for text in [s.as_bytes(), &rev] {
            words(&text[..k], k, |_, key| {
                index.add(key);
                index.map.get_mut(&key).unwrap().push((i, text.to_vec()));
            });
        }
    }
    read_pairs(args, pairs, |pair, seq| {
        words(seq, k, |i, key| {
            if let Some(options) = index.get_mut(key) {
                for (j, text) in options {
                    if seq
                        .get(i..i + text.len())
                        .is_some_and(|s| s.eq_ignore_ascii_case(text))
                    {
                        counts[*j].observe(pair);
                    }
                }
            }
        });
    });
    for ((name, _), d) in refs.iter().zip(counts) {
        println!("{name}\t{}", d.pairs);
    }
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let k = args[1].parse::<usize>().unwrap();
    assert!((15..=31).contains(&k));
    let pairs = args[2].parse::<u32>().unwrap();
    let lines = std::fs::read_to_string(&args[5]).unwrap();
    let refs: Vec<_> = lines.lines().map(|l| l.split_once('\t').unwrap()).collect();
    if args[6] == "--crossings" {
        return crossings(&args, k, pairs, &refs);
    }
    let mut counts = Index::<Depth>::new(27, refs.iter().map(|r| r.1.len()).sum());
    for (_, seq) in &refs {
        words(seq.as_bytes(), k, |_, x| counts.add(x));
    }
    read_pairs(&args, pairs, |pair, seq| {
        words(seq, k, |_, x| {
            if let Some(d) = counts.get_mut(x) {
                d.observe(pair);
            }
        });
    });

    // Report uniqueness for the earliest longest run, counting occurrences
    // even within the same transcript and across all TPMs and both strands.
    let mut copies = Index::<u32>::new(24, 0);
    let broad = args.get(7).is_some_and(|s| s == "--coverage");
    if broad {
        for (&key, d) in &counts.map {
            if d.pairs > 0 {
                copies.add(key);
            }
        }
    }
    let mut rows = Vec::new();
    for &(name, seq) in &refs {
        let s = seq.as_bytes();
        let (start, n) = longest(s, k, &counts, 1);
        let (_, twice) = longest(s, k, &counts, 2);
        let run = &s[start..start + n];
        if n >= 100 && 5 * n >= 4 * s.len() {
            words(run, k, |_, x| copies.add(x));
        }
        rows.push((name, s.len(), start, n, twice, run));
    }
    let catalog = std::fs::read_to_string(&args[6]).unwrap();
    for seq in catalog.lines() {
        words(seq.as_bytes(), k, |_, x| {
            if let Some(c) = copies.get_mut(x) {
                *c += 1;
            }
        });
    }
    print!("target\tlength\tstart\traw\ttwice\tunique\tunique2\tmin_pairs");
    if broad {
        print!("\tcovered\treplicated\tspecific\tboth\tholes\tmax_gap");
    }
    println!();
    for ((name, len, start, n, twice, run), (_, seq)) in rows.into_iter().zip(refs) {
        print!("{name}\t{len}\t{start}\t{n}\t{twice}");
        if n < 100 || 5 * n < 4 * len {
            print!("\t.\t.\t.");
        } else {
            let (mut one, mut two, mut min) = (0, 0, u32::MAX);
            words(run, k, |_, x| {
                let c = copies.map[&x];
                assert!(c > 0);
                let depth = counts.map[&x].pairs;
                min = min.min(depth);
                if c == 1 {
                    one += 1;
                    two += usize::from(depth >= 2);
                }
            });
            print!("\t{one}\t{two}\t{min}");
        }
        if broad {
            coverage(seq.as_bytes(), k, &counts, &copies);
        }
        println!();
    }
}
