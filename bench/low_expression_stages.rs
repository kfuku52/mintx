//! Copied into paths/ in the disposable build only. No mutable assembler access.
#[path = "low_expression_coverage.rs"]
mod coverage;

use super::{key, Bridges, Compact, Handle, Support, Transcript, Translation};
use crate::graph::{Graph, STEP};
use mintx_kmer::{
    for_each_canonical_kmer, for_each_closed_syncmer, reverse_complement_sequence as rc,
    ClosedSyncmerConfig,
};
use std::collections::{HashMap, HashSet};
use std::fs::{read_to_string, File, OpenOptions};
use std::io::Write;
use std::sync::OnceLock;

const W: usize = 15;
struct Target {
    name: String,
    seq: Vec<u8>,
    mid: usize,
    raw: std::ops::Range<usize>,
}
struct Watch {
    refs: Vec<Target>,
    anchors: HashMap<u128, Vec<(usize, bool)>>,
    present: Vec<bool>,
}
fn slot(word: u128) -> usize {
    (word as u64)
        .wrapping_mul(0x9e3779b97f4a7c15)
        .wrapping_shr(46) as usize
}
fn watch() -> &'static Watch {
    static LIST: OnceLock<Watch> = OnceLock::new();
    LIST.get_or_init(|| {
        let mut w = Watch {
            refs: vec![],
            anchors: HashMap::new(),
            present: vec![false; 1 << 18],
        };
        for line in read_to_string("watch").unwrap().lines() {
            let v: Vec<_> = line.split('\t').collect();
            let seq = v[1].as_bytes().to_vec();
            let mid = (seq.len() - W) / 2;
            let raw = v[2].parse().unwrap()..v[3].parse().unwrap();
            assert!(raw.start <= mid && raw.end >= mid + W);
            for_each_canonical_kmer(&seq[mid..mid + W], W, |_, a| {
                w.present[slot(a.bits)] = true;
                w.anchors
                    .entry(a.bits)
                    .or_default()
                    .push((w.refs.len(), a.forward));
            });
            w.refs.push(Target {
                name: v[0].into(),
                seq,
                mid,
                raw,
            });
        }
        File::create("linear").unwrap();
        w
    })
}

fn scan(seq: &[u8], mut hit: impl FnMut(usize, usize, bool)) {
    let w = watch();
    if w.refs.is_empty() {
        return;
    }
    for_each_canonical_kmer(seq, W, |i, a| {
        if w.present[slot(a.bits)] {
            if let Some(matches) = w.anchors.get(&a.bits) {
                for &(j, fwd) in matches {
                    hit(j, i, fwd != a.forward);
                }
            }
        }
    });
}

fn common(a: &[u8], b: &[u8]) -> usize {
    a.iter().zip(b).take_while(|(x, y)| x == y).count()
}

// Called for each spelled proposal, all audit reasons, and actual final records.
pub(crate) fn linear(seq: &[u8], kind: &str, id: usize) {
    scan(seq, |j, pos, reverse| {
        let t = &watch().refs[j];
        let rev;
        let (s, i) = if reverse {
            rev = rc(seq);
            (&rev[..], seq.len() - pos - W)
        } else {
            (seq, pos)
        };
        let l = s[..i]
            .iter()
            .rev()
            .zip(t.seq[..t.mid].iter().rev())
            .take_while(|(x, y)| x == y)
            .count();
        let r = common(&s[i..], &t.seq[t.mid..]);
        if l + r >= 100 && (l + r) * 5 >= t.seq.len() * 4 {
            let mut file = OpenOptions::new().append(true).open("linear").unwrap();
            writeln!(
                file,
                "{} {kind} {id} {} {} {} {} {}",
                t.name,
                l + r,
                t.mid - l,
                i - l,
                s.len(),
                reverse as u8
            )
            .unwrap();
        }
    });
}

// Every interior closed syncmer is forced by its own k bases. A matching
// sparse walk must therefore visit the vertex at the chosen central seed.
struct Seed {
    pos: usize,
    bits: u64,
    fwd: bool,
}
fn seeds(seq: &[u8], k: usize) -> Vec<Seed> {
    let mut v = Vec::new();
    for_each_closed_syncmer(seq, ClosedSyncmerConfig { k, s: k - STEP }, |a, fwd| {
        v.push(Seed {
            pos: a.position,
            bits: a.key.bits() as u64,
            fwd,
        });
    });
    v
}
fn sparse_extend(g: &Graph, v: Handle, tail: &[u8]) -> usize {
    let mut todo = vec![(v, 0)];
    let mut seen = HashSet::new();
    let mut best = 0;
    let mut bases = Vec::new();
    while let Some((at, n)) = todo.pop() {
        if !seen.insert((at, n)) {
            continue;
        }
        for e in g.outgoing(at) {
            bases.clear();
            g.append(e, &mut bases);
            let add = common(&bases, &tail[n..]);
            best = best.max(n + add);
            if best == tail.len() {
                return best;
            }
            if add == bases.len() {
                todo.push((g.end(e), n + add));
            }
        }
    }
    best
}

type Gap = (usize, usize, Handle, Handle);
static GAPS: OnceLock<Vec<Gap>> = OnceLock::new();
static FLANKS: OnceLock<Vec<Gap>> = OnceLock::new();

pub(crate) fn sparse(g: &Graph, stage: &str) {
    let mut out = File::create(stage).unwrap();
    let mut gaps = Vec::new();
    let mut transitions = (stage == "built").then(|| File::create("transitions").unwrap());
    let refs = &watch().refs;
    let mut all: Vec<_> = refs.iter().map(|t| seeds(&t.seq, g.k)).collect();
    let extra = coverage::targets();
    all.extend(extra.iter().map(|(_, seq)| seeds(seq, g.k)));
    static VERTICES: OnceLock<HashMap<u64, Handle>> = OnceLock::new();
    // Graph simplification unlinks edges without renumbering vertices.
    let vertices = VERTICES.get_or_init(|| {
        let mut map = HashMap::new();
        let mut mask = vec![false; 1 << 18];
        for a in all.iter().flatten() {
            mask[slot(a.bits.into())] = true;
            map.insert(a.bits, Handle::NONE);
        }
        for i in 0..g.vertices() {
            let h = Handle::new(i);
            let bits = g.bits(h) as u64;
            if mask[slot(bits.into())] {
                if let Some(entry) = map.get_mut(&bits) {
                    *entry = h;
                }
            }
        }
        map
    });
    let node = |a: &Seed| {
        let v = vertices[&a.bits];
        if v == Handle::NONE || a.fwd {
            v
        } else {
            v.rev()
        }
    };
    if std::path::Path::new("coverage").exists() {
        coverage::snapshot(g, stage, &all[refs.len()..], node, &mut gaps, refs.len());
    }
    for (j, (t, s)) in refs.iter().zip(all).enumerate() {
        let a = s
            .iter()
            .min_by_key(|a| (a.pos * 2 + g.k).abs_diff(t.seq.len()))
            .unwrap();
        let margin = t.seq.len() / 5;
        assert!(a.pos >= margin && a.pos + g.k <= t.seq.len() - margin);
        let v = node(a);
        let n = if v == Handle::NONE {
            0
        } else {
            sparse_extend(g, v.rev(), &rc(&t.seq[..a.pos]))
                + g.k
                + sparse_extend(g, v, &t.seq[a.pos + g.k..])
        };
        // Count absent oriented transitions strictly within the raw run.
        let (mut absent, mut blocks, mut prev, mut missing) = (0, 0, Handle::NONE, None);
        let mut breaks = Vec::new();
        for pair in s.windows(2) {
            let (x, y) = (&pair[0], &pair[1]);
            if x.pos < t.raw.start || y.pos + g.k > t.raw.end {
                continue;
            }
            let (u, v) = (node(x), node(y));
            let edge = if u == Handle::NONE {
                None
            } else {
                g.outgoing(u)
                    .find(|&e| g.end(e) == v && g.gap(e) == y.pos - x.pos)
            };
            if let Some(ref mut out) = transitions {
                // Log each absent transition and each candidate for the 20:1 pass.
                let count = edge.map_or(0, |e| g.count(e));
                let max_depth = if count == 0 || count > 15 {
                    0
                } else {
                    [u, v.rev()]
                        .into_iter()
                        .flat_map(|z| g.outgoing(z))
                        .map(|e| g.count(e))
                        .max()
                        .unwrap()
                };
                if count == 0 || (count <= 15 && max_depth / 20 >= count) {
                    let varied = edge.is_some_and(|e| g.varied_starts(e));
                    writeln!(
                        out,
                        "{} {} {} {count} {max_depth} {}",
                        t.name,
                        x.pos,
                        y.pos - x.pos,
                        varied as u8
                    )
                    .unwrap();
                }
            }
            if let Some(e) = edge {
                if let Some(start) = missing.take() {
                    breaks.push(format!("{start}-{}", x.pos));
                    if prev != Handle::NONE {
                        gaps.push((j, start, prev, e));
                    }
                }
                prev = e;
            } else {
                if missing.is_none() {
                    blocks += 1;
                    missing = Some(x.pos);
                }
                absent += 1;
            }
        }
        if let Some(start) = missing {
            breaks.push(format!("{start}-end"));
        }
        writeln!(
            out,
            "{} {n} {absent} {blocks} {}",
            t.name,
            if breaks.is_empty() {
                ".".into()
            } else {
                breaks.join(",")
            }
        )
        .unwrap();
    }
    if stage == "simplified" {
        GAPS.set(gaps).unwrap();
    }
}

pub(super) fn translate(tr: &Translation) {
    FLANKS
        .set(
            GAPS.get()
                .unwrap()
                .iter()
                .map(|&(j, p, a, b)| (j, p, tr.get(a).unwrap(), tr.get(b).unwrap()))
                .collect(),
        )
        .unwrap();
}

fn extend(
    g: &Compact,
    bridges: Option<&Bridges>,
    h: Handle,
    offset: usize,
    tail: &[u8],
) -> (usize, Vec<Handle>) {
    let mut todo = vec![(h, offset, 0, Vec::new())];
    let mut seen = HashSet::new();
    let mut best = (0, Vec::new());
    let mut seq = Vec::new();
    while let Some((at, skip, n, mut path)) = todo.pop() {
        if !seen.insert((at, skip, n)) {
            continue;
        }
        seq.clear();
        g.append(at, skip, &mut seq);
        let add = common(&seq, &tail[n..]);
        if add == 0 && !seq.is_empty() {
            continue;
        }
        path.push(at);
        let matched = n + add;
        if matched > best.0 {
            if matched == tail.len() {
                return (matched, path);
            }
            best = (matched, path.clone());
        }
        if add != seq.len() {
            continue;
        }
        if let Some(b) = bridges.and_then(|bs| bs.next(at)) {
            todo.push((b.next, b.overlap, matched, path));
        } else {
            for &next in g.outgoing(g.end(at)) {
                todo.push((next, g.k, matched, path.clone()));
            }
        }
    }
    best
}

fn label(h: Handle) -> String {
    format!(
        "{}{}",
        h.index() + 1,
        if h.strand() == 0 { "+" } else { "-" }
    )
}

pub(super) fn compact(g: &Compact, extra: Option<(&Bridges, &Support, &[Transcript])>) {
    let bridges = extra.map(|e| e.0);
    let refs = &watch().refs;
    let mut best = vec![(0, Vec::new()); refs.len()];
    // Search all central occurrences, including anchors split across short
    // exact bridges. Every segment is longer than W, so two suffice.
    for (i, seg) in g.segments.iter().enumerate() {
        let h = Handle::new(i);
        let len = seg.len();
        assert!(len > W);
        let mut check = |j: usize, at: Handle, pos: usize| {
            let t = &refs[j];
            let (r, right) = extend(g, bridges, at, pos, &t.seq[t.mid..]);
            if r < W {
                return;
            }
            let (l, left) = extend(g, bridges, at.rev(), len - pos, &rc(&t.seq[..t.mid]));
            if l + r > best[j].0 {
                let mut path: Vec<_> = left.iter().rev().map(|x| x.rev()).collect();
                if path.last() == Some(&at) {
                    path.pop();
                }
                path.extend(right);
                best[j] = (l + r, path);
            }
        };
        scan(g.bases(seg), |j, p, rev| {
            if rev {
                check(j, h.rev(), len - p - W)
            } else {
                check(j, h, p)
            }
        });
        let Some(bs) = bridges else {
            continue;
        };
        for x in [h, h.rev()] {
            let Some(b) = bs.next(x) else {
                continue;
            };
            if b.overlap >= W - 1 {
                continue;
            }
            let mut cross = Vec::new();
            g.append(x, len - W + 1, &mut cross);
            g.append_range(b.next, b.overlap..W, &mut cross);
            scan(&cross, |j, p, rev| {
                if !rev && p < W - 1 {
                    check(j, x, len - W + 1 + p);
                }
            });
        }
    }
    let mut out = File::create(if extra.is_none() {
        "compact"
    } else {
        "bridged"
    })
    .unwrap();
    let mut used = HashSet::new();
    let mut present = HashSet::new();
    if let Some((_, s, txs)) = extra {
        for tx in txs {
            present.extend(tx.path.iter().map(|h| h.index()));
            used.extend(tx.path.windows(2).map(|w| key(w[0], w[1])));
        }
        let mut f = File::create("links").unwrap();
        let mut broad = File::create("coverage.links").unwrap();
        for &(j, pos, a, b) in FLANKS.get().unwrap() {
            if j >= refs.len() {
                let name = &coverage::targets()[j - refs.len()].0;
                writeln!(
                    broad,
                    "{name} {pos} {} {} {} {} {}",
                    label(a),
                    label(b),
                    s.get(a, b),
                    u8::from(bridges.unwrap().next(a).is_some_and(|link| link.next == b)),
                    u8::from(used.contains(&key(a, b)))
                )
                .unwrap();
                continue;
            }
            writeln!(
                f,
                "{} {pos} {} {} {} {} {} {}",
                refs[j].name,
                label(a),
                label(b),
                s.get(a, b),
                s.fragments(a),
                s.fragments(b),
                u8::from(used.contains(&key(a, b)))
            )
            .unwrap();
        }
    }
    for (t, (n, path)) in refs.iter().zip(best) {
        write!(out, "{} {n}", t.name).unwrap();
        if let Some((bs, s, _)) = extra {
            for (i, &h) in path.iter().enumerate() {
                let mut votes = 0;
                let mut rival = 0;
                let mut emitted = false;
                let mut bridge = false;
                if i > 0 {
                    let a = path[i - 1];
                    votes = s.get(a, h);
                    emitted = used.contains(&key(a, h));
                    bridge = bs.next(a).is_some();
                    for (x, y) in [(a, h), (h.rev(), a.rev())] {
                        for &z in g.outgoing(g.end(x)) {
                            if z != y {
                                rival = rival.max(s.get(x, z));
                            }
                        }
                    }
                }
                let across = if i >= 2 { s.get(path[i - 2], h) } else { 0 };
                write!(
                    out,
                    " {}:{}:{}:{votes}:{rival}:{}:{}:{}:{across}",
                    label(h),
                    g.span(h),
                    s.fragments(h),
                    emitted as u8,
                    present.contains(&h.index()) as u8,
                    bridge as u8
                )
                .unwrap();
            }
        }
        writeln!(out).unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::Builder;

    fn sequence() -> Vec<u8> {
        let mut state = 152;
        (0..340)
            .map(|_| {
                state = u64::wrapping_mul(state, 6364136223846793005).wrapping_add(1);
                b"ACGT"[(state >> 62) as usize]
            })
            .collect()
    }

    #[test]
    fn a_missing_transition_breaks_a_walk_even_with_both_vertices() {
        let seq = sequence();
        let k = 25;
        let seeds = seeds(&seq, k);
        let i = seeds.len() / 2;
        let (a, b) = (&seeds[i], &seeds[i + 1]);
        let last = seeds.last().unwrap().pos + k;
        for connected in [true, false] {
            let mut builder = Builder::new(k);
            if connected {
                builder.add_read(&rc(&seq)).unwrap();
            } else {
                builder.add_read(&seq[..a.pos + k]).unwrap();
                builder.add_read(&seq[b.pos..]).unwrap();
            }
            let (graph, frags) = builder.finish();
            let at = |s: &Seed| {
                let h = graph
                    .states()
                    .find(|h| h.strand() == 0 && graph.bits(*h) == s.bits.into())
                    .unwrap();
                if s.fwd {
                    h
                } else {
                    h.rev()
                }
            };
            assert_ne!(at(a), at(b));
            let len = sparse_extend(&graph, at(a), &seq[a.pos + k..]);
            assert_eq!(len, if connected { last - a.pos - k } else { 0 });
            let (g, _, _) = Compact::build(graph, frags.tails);
            let mut longest = 0;
            for i in 0..g.segments.len() {
                let h = Handle::new(i);
                for x in [h, h.rev()] {
                    longest = longest.max(extend(&g, None, x, 0, &seq).0);
                }
            }
            assert_eq!(longest, if connected { seq.len() } else { a.pos + k });
        }
    }

    #[test]
    fn compact_search_takes_the_matching_fork_and_can_end_mid_segment() {
        let seq = sequence();
        let mut alt = seq.clone();
        alt[180] = if alt[180] == b'A' { b'T' } else { b'A' };
        let mut builder = Builder::new(25);
        for s in [&seq, &alt] {
            builder.add_read(s).unwrap();
        }
        let (graph, frags) = builder.finish();
        let (g, _, _) = Compact::build(graph, frags.tails);
        for s in [&seq, &alt] {
            let (n, path) = (0..g.segments.len())
                .map(Handle::new)
                .flat_map(|h| [h, h.rev()])
                .map(|h| extend(&g, None, h, 0, &s[..308]))
                .max_by_key(|v| v.0)
                .unwrap();
            assert_eq!(n, 308);
            assert!(path.len() >= 3);
            let last = *path.last().unwrap();
            let mut bases = Vec::new();
            g.append(last, 0, &mut bases);
            let prefix = rc(&s[..s.len() - bases.len()]);
            assert_eq!(
                extend(&g, None, last.rev(), bases.len(), &prefix).0,
                prefix.len()
            );
        }
    }
}
