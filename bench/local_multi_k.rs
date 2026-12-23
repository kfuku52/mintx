//! Standalone, append-only paired rescue after ordinary assembly.
//! Built as a disposable Cargo example by local_multi_k.py.
mod local_multi_k_graph;
mod local_multi_k_reads;

use anyhow::{ensure, Result};
use local_multi_k_graph::reconstruct;
use local_multi_k_reads::{oriented, scan, Index, Link, Pair, Pool, CAP, FLANK};
use mintx_io::Reader;
use std::collections::HashSet;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

type Dna = Vec<u8>;
const RIM: usize = 32;

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}
fn rev(s: &[u8]) -> Dna {
    s.iter().rev().map(|&b| complement(b)).collect()
}

fn words(s: &[u8], k: usize, mut visit: impl FnMut(usize, u64, u64)) {
    let mask = (1u64 << (2 * k)) - 1;
    let (mut valid, mut f, mut r) = (0, 0, 0);
    for (i, &b) in s.iter().enumerate() {
        let x = match b {
            b'A' => 0,
            b'C' => 1,
            b'G' => 2,
            b'T' => 3,
            _ => {
                valid = 0;
                continue;
            }
        };
        valid += 1;
        f = ((f << 2) | x) & mask;
        r = (r >> 2) | ((3 - x) << (2 * k - 2));
        if valid >= k {
            visit(i + 1 - k, f, r);
        }
    }
}

fn parents(path: &Path) -> Result<Vec<Dna>> {
    let mut input = Reader::from_path(path)?;
    let mut base = vec![];
    while let Some(r) = input.next_record()? {
        ensure!(
            r.id == format!("tx{}", base.len() + 1)
                && r.qual.is_none()
                && r.seq.len() >= 150
                && r.seq.iter().all(|b| b"ACGT".contains(b)),
            "invalid parent"
        );
        base.push(r.seq);
    }
    ensure!(
        !base.is_empty() && fs::read(path)?.ends_with(b"\n"),
        "empty or unterminated FASTA"
    );
    Ok(base)
}

fn placement(pair: &Pair, ends: Link, a: usize, b: usize, seq: &[u8]) -> Option<(usize, usize)> {
    let [Some(x), Some(y)] = pair.hits else {
        return None;
    };
    let (l, r, i) = if (x.end, y.end) == ends {
        (x, y, 0)
    } else if (y.end, x.end) == ends {
        (y, x, 1)
    } else {
        return None;
    };
    let shared = (a + b).saturating_sub(seq.len());
    if l.distance.min(r.distance) < shared + FLANK {
        return None;
    }
    let start = a - l.distance;
    let end = seq.len() - b + r.distance;
    let left = &pair.reads[i];
    let right = &pair.reads[1 - i];
    let span = end.checked_sub(start)?;
    (span <= 600
        && span >= left.len().max(right.len())
        && seq[start..end].starts_with(left)
        && seq[start..end].ends_with(&rev(right)))
    .then_some((start, end))
}

#[derive(Default)]
struct Trial {
    ends: Link,
    votes: usize,
    local: usize,
    gap: isize,
    exact: usize,
    support: usize,
    status: &'static str,
    seq: Dna,
    tx: usize,
}

fn attempt(t: &mut Trial, base: &[Dna], pool: &Pool, k: usize) -> &'static str {
    let (x, y) = t.ends;
    let (a, b) = (&pool.bins[x], &pool.bins[y]);
    if a.count.max(b.count) > CAP {
        return "crowded";
    }
    if a.degree != 1 || b.degree != 1 {
        return "competing";
    }
    let mut ids = [&a.ids[..], &b.ids[..]].concat();
    ids.sort_unstable();
    ids.dedup();
    t.local = ids.len();
    let left = oriented(base, x);
    let right = oriented(base, y ^ 1);
    let reads = ids.iter().flat_map(|&i| &pool.pairs[i].reads);
    let seq = match reconstruct(&left, &right, k, reads) {
        Ok(seq) => seq,
        Err(e) => return e,
    };
    t.gap = seq.len() as isize - (left.len() + right.len()) as isize;
    let mut coordinates = HashSet::new();
    for id in ids {
        if let Some(pos) = placement(&pool.pairs[id], t.ends, left.len(), right.len(), &seq) {
            t.exact += 1;
            coordinates.insert(pos);
        }
    }
    t.support = coordinates.len();
    if t.support == 0 {
        return "unsupported";
    }
    t.seq = seq;
    if t.support == 1 {
        "one"
    } else {
        "kept"
    }
}

fn plan(base: &[Dna], pool: &Pool, k: usize) -> Vec<Trial> {
    let mut trials = vec![];
    for (&ends, &votes) in &pool.links {
        let mut t = Trial {
            ends,
            votes,
            ..Default::default()
        };
        t.status = attempt(&mut t, base, pool, k);
        trials.push(t);
    }
    // Primary output has priority over the one-fragment sensitivity.
    let mut seen: HashSet<&[u8]> = base.iter().map(Vec::as_slice).collect();
    let mut next = base.len();
    trials.sort_by_key(|t| t.status == "one");
    for t in trials.iter_mut().filter(|t| t.support != 0) {
        if seen.contains(&rev(&t.seq)[..]) || !seen.insert(&t.seq) {
            t.status = "duplicate";
        } else {
            next += 1;
            t.tx = next;
        }
    }
    trials.sort_by_key(|t| t.ends);
    trials
}

fn write_fasta(out: &mut impl Write, trials: &[Trial], status: &str) -> Result<()> {
    for t in trials.iter().filter(|t| t.status == status) {
        writeln!(out, ">tx{} len={}", t.tx, t.seq.len())?;
        for chunk in t.seq.chunks(80) {
            out.write_all(chunk)?;
            writeln!(out)?;
        }
    }
    out.flush()?;
    Ok(())
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    ensure!(
        args.len() == 6,
        "usage: local_multi_k K BASE R1 R2 EMPTY_OUTPUT_DIR"
    );
    let k: usize = args[1].parse()?;
    ensure!((15..=31).contains(&k) && k % 2 == 1, "invalid k");
    let path = Path::new(&args[2]);
    let out = Path::new(&args[5]);
    fs::create_dir(out)?;
    let base = parents(path)?;
    let index = Index::new(&base);
    let start = Instant::now();
    let pool = scan(&base, &index, &args[3..5])?;
    let scan_us = start.elapsed().as_micros();
    let mut stats = File::create(out.join("counts"))?;
    for (key, n) in [
        ("k", k),
        ("ends", index.eligible.iter().filter(|&&v| v).count()),
        ("seeded", pool.bins.iter().filter(|b| b.count > 0).count()),
        ("scanned", pool.scanned),
        ("recruited", pool.recruited),
        ("two", pool.two),
        ("same", pool.same),
        ("far", pool.far),
        ("links", pool.links.len()),
    ] {
        writeln!(stats, "{key}\t{n}")?;
    }
    drop(index);
    fs::write(out.join("scan_us"), scan_us.to_string())?;
    let trials = plan(&base, &pool, k);
    let mut log = BufWriter::new(File::create(out.join("trace"))?);
    writeln!(log, "a\tb\tvotes\tlocal\tstatus\tgap\texact\tsupport\ttx")?;
    for t in &trials {
        writeln!(
            log,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            t.ends.0, t.ends.1, t.votes, t.local, t.status, t.gap, t.exact, t.support, t.tx
        )?;
    }
    log.flush()?;
    let mut primary = BufWriter::new(File::create(out.join("combined.fa"))?);
    std::io::copy(&mut File::open(path)?, &mut primary)?;
    write_fasta(&mut primary, &trials, "kept")?;
    write_fasta(&mut File::create(out.join("single.fa"))?, &trials, "one")
}

#[cfg(test)]
mod tests {
    use super::*;
    use local_multi_k_reads::Anchor;

    pub fn random(n: usize) -> Dna {
        let mut x = 932_345u64;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1);
                b"ACGT"[(x >> 62) as usize]
            })
            .collect()
    }

    // Two read piles overlap by exactly 20 bases in an unassembled 40-base gap.
    fn fixture(flip: usize, n: usize) -> (Vec<Dna>, Pool, Dna) {
        let s = random(440);
        let mut base = vec![s[..200].to_vec(), s[240..].to_vec()];
        for (i, v) in base.iter_mut().enumerate() {
            if flip & (1 << i) != 0 {
                *v = rev(v);
            }
        }
        let ix = Index::new(&base);
        let mut pool = Pool::new(2);
        for j in 0..n {
            let mut reads = [s[130 - j..230].to_vec(), rev(&s[210..310 + j])];
            if j % 2 == 1 {
                reads.swap(0, 1);
            }
            let hits = reads.each_ref().map(|r| ix.place(&base, r));
            pool.recruit(Pair { reads, hits });
        }
        (base, pool, s)
    }

    #[test]
    fn only_short_k_recovers_missing_edges_all_orientations() {
        for flip in 0..4 {
            let (base, pool, s) = fixture(flip, 2);
            assert_eq!(plan(&base, &pool, 25)[0].status, "disconnected");
            let t = &plan(&base, &pool, 21)[0];
            assert_eq!((t.status, t.support, t.gap, t.tx), ("kept", 2, 40, 3));
            assert_eq!(t.seq, s);
        }
    }

    #[test]
    fn no_support_repeated_coordinates_and_opposing_partners() {
        let (base, mut pool, _) = fixture(0, 0);
        assert!(plan(&base, &pool, 21).is_empty());
        let (mut base, p, _) = fixture(0, 1);
        let pair = &p.pairs[0];
        let duplicate = || Pair {
            reads: pair.reads.clone(),
            hits: pair.hits,
        };
        pool.recruit(duplicate());
        pool.recruit(duplicate());
        let t = &plan(&base, &pool, 21)[0];
        assert_eq!((t.status, t.exact, t.support), ("one", 2, 1));
        base.push(random(190));
        pool.bins.resize_with(6, Default::default);
        let mut other = duplicate();
        other.hits[1] = Some(Anchor {
            end: 4,
            distance: 80,
        });
        pool.recruit(other);
        assert!(plan(&base, &pool, 21)
            .iter()
            .all(|t| t.status == "competing"));
        for _ in 0..CAP {
            pool.recruit(duplicate());
        }
        assert!(plan(&base, &pool, 21).iter().all(|t| t.status == "crowded"));
    }

    #[test]
    fn misleading_mate_and_span_limits() {
        let (base, mut p, s) = fixture(0, 2);
        for pair in &mut p.pairs {
            pair.reads[0][99] = b'N';
        }
        assert_eq!(plan(&base, &p, 21)[0].status, "unsupported");
        let mut pair = Pair {
            reads: [s[..50].to_vec(), rev(&s[390..])],
            hits: [
                Some(Anchor {
                    end: 0,
                    distance: 300,
                }),
                Some(Anchor {
                    end: 3,
                    distance: 300,
                }),
            ],
        };
        for len in [600, 601] {
            let seq = [&s[..50], &vec![b'A'; len - 100], &s[390..]].concat();
            assert_eq!(
                placement(&pair, (0, 3), 300, 300, &seq).is_some(),
                len == 600
            );
        }
        pair.hits[1].as_mut().unwrap().distance = 29;
        assert!(placement(&pair, (0, 3), 300, 300, &s).is_none());
    }

    #[test]
    fn reverse_duplicate_suppressed() {
        let (mut base, p, s) = fixture(0, 2);
        base.push(rev(&s));
        assert_eq!(plan(&base, &p, 21)[0].status, "duplicate");
    }
}
