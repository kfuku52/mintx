use super::{amino, index, Hit, Index, Marker};
use crate::genetic_code::GeneticCode;

#[derive(Default)]
pub(super) struct Scratch {
    protein: Vec<u8>,
    votes: Vec<(u16, i32)>,
    rows: Rows,
}

impl Scratch {
    pub fn scan(&mut self, index: &Index, code: GeneticCode, dna: &[u8]) -> Vec<Hit> {
        let mut hits = Vec::new();
        let reverse: Vec<_> = dna
            .iter()
            .rev()
            .copied()
            .map(mintx_kmer::complement_base)
            .collect();
        for dna in [dna, &reverse] {
            let mut candidates = Vec::new();
            for offset in 0..3.min(dna.len()) {
                self.protein.clear();
                let mut origin = offset;
                let region = &dna[offset..];
                for triplet in region.chunks_exact(3) {
                    let aa = code.translate(triplet).unwrap_or(b'X');
                    if aa == b'*' {
                        self.orf(index, origin, &mut candidates);
                        origin += 3 * (1 + self.protein.len());
                        self.protein.clear();
                    } else {
                        self.protein.push(amino(aa));
                    }
                }
                self.orf(index, origin, &mut candidates);
            }
            // Retry a partial, high-scoring match in a single continuous
            // nucleotide alignment. No hits or spans are added together.
            candidates.sort_unstable_by_key(|(h, _)| (h.marker, !h.complete, -h.score));
            candidates.dedup_by_key(|(h, _)| h.marker);
            for (mut h, diag) in candidates {
                let marker = &index.markers[h.marker];
                if h.coverage < 0.93 && dna.len() >= 3 * marker.minimum {
                    let band = (marker.matrix.len() as i32 / 5).clamp(48, 192) * 3;
                    let lo = (diag - band).max(0) as usize;
                    let hi = (diag + band + marker.matrix.len() as i32 * 3 + 3)
                        .min(dna.len() as i32) as usize;
                    let codons: Vec<_> = dna[lo..hi]
                        .windows(3)
                        .map(|triplet| match code.translate(triplet) {
                            Some(b'*') => 21,
                            Some(c) => amino(c),
                            None => 20,
                        })
                        .collect();
                    if let Some(rescue) =
                        self.rows
                            .align::<3>(&codons, marker, h.marker, diag - lo as i32, band)
                    {
                        if rescue.score > h.score && (rescue.complete || !h.complete) {
                            h = rescue;
                        }
                    }
                }
                hits.push(h);
            }
        }
        hits.sort_unstable_by_key(|h| (h.marker, !h.complete, -h.score));
        hits.dedup_by_key(|h| h.marker);
        // Even a weak partial can seed a complete codon rescue. Apply the
        // calibrated floor only to fragments that survive both strands.
        hits.retain(|h| h.complete || h.score >= index.markers[h.marker].fragment_floor);
        hits
    }

    fn orf(&mut self, index: &Index, origin: usize, hits: &mut Vec<(Hit, i32)>) {
        let aa = &self.protein;
        if aa.len() < 20 {
            return;
        }
        // Repetitive peptides can produce strong-looking diagonal votes
        // from the same few residues. Ignore ambiguous residues here.
        let mut classes = 0u32;
        for &residue in aa {
            if residue < 20 {
                classes |= 1 << residue;
            }
            if classes.count_ones() >= 5 {
                break;
            }
        }
        if classes.count_ones() < 5 {
            return;
        }
        self.votes.clear();
        for (pos, key) in index::words(aa) {
            // Variants sharing one query word must cast only one vote
            // per marker. Use their median projected profile position.
            for group in index.lookup(key).chunk_by(|a, b| a.marker == b.marker) {
                let seed = &group[group.len() / 2];
                self.votes
                    .push((seed.marker, pos as i32 - i32::from(seed.position)));
            }
        }
        if self.votes.len() < 3 {
            return;
        }
        self.votes.sort_unstable();
        // Vote on query minus profile position. Allow indels and the
        // approximate mapping of ancestral coordinates to model columns.
        let mut votes = &self.votes[..];
        let mut shortlist = Vec::new();
        while let Some(&(marker, _)) = votes.first() {
            let n = votes.partition_point(|v| v.0 == marker);
            if n >= 3 {
                let (mut left, mut best, mut diagonal) = (0, 0, 0);
                for right in 0..n {
                    while votes[right].1 - votes[left].1 > 32 {
                        left += 1;
                    }
                    let count = right + 1 - left;
                    if count > best {
                        best = count;
                        diagonal = votes[(left + right) / 2].1;
                    }
                }
                if best >= 3 {
                    shortlist.push((std::cmp::Reverse(best), marker, diagonal));
                }
            }
            votes = &votes[n..];
        }
        shortlist.sort_unstable();
        let mut best = None;
        for &(std::cmp::Reverse(votes), i, diag) in shortlist.iter().take(6) {
            let marker = &index.markers[i as usize];
            let band = if votes >= 10 {
                (marker.matrix.len() as i32 / 4).clamp(64, 384)
            } else {
                36
            };
            if let Some(h) = self.rows.align::<1>(aa, marker, i as usize, diag, band) {
                if best
                    .as_ref()
                    .is_none_or(|(b, _): &(Hit, i32)| h.score > b.score)
                {
                    best = Some((h, origin as i32 + 3 * diag));
                }
            }
        }
        if let Some(h) = best {
            hits.push(h);
        }
    }
}

#[derive(Default, Clone, Copy)]
struct Cell {
    score: i32,
    matches: u16,
    shifts: u8,
}

impl Cell {
    fn gap(self, extend: Self) -> Self {
        let open = self.score - 56;
        let continued = extend.score - 7;
        if continued > open {
            Self {
                score: continued,
                ..extend
            }
        } else {
            Self {
                score: open,
                ..self
            }
        }
    }

    fn better(self, other: Self) -> Self {
        if other.score > self.score {
            other
        } else {
            self
        }
    }
}

#[derive(Default)]
struct Rows {
    previous: Vec<(Cell, Cell)>,
    current: Vec<(Cell, Cell)>,
}
impl Rows {
    // Banded Smith-Waterman with affine gaps. STRIDE=1 walks residues.
    // STRIDE=3 walks overlapping codons, normally advancing three bases.
    // Only residue pairs on one local path count toward completeness.
    fn align<const STRIDE: usize>(
        &mut self,
        aa: &[u8],
        marker: &Marker,
        id: usize,
        diagonal: i32,
        band: i32,
    ) -> Option<Hit> {
        let zero = Cell::default();
        self.previous.clear();
        self.previous.resize(aa.len() + 8, (zero, zero));
        self.current.clear();
        self.current.resize(aa.len() + 8, (zero, zero));
        let mut best = zero;
        let mut maximum = 0;
        for (i, scores) in marker.matrix.iter().enumerate() {
            maximum += i32::from(*scores.iter().max().unwrap());
            let center = i as i32 * STRIDE as i32 + diagonal;
            let start = (center - band).max(0) as usize;
            let end = ((center + band + 1).max(0) as usize).min(aa.len());
            if start >= end {
                continue;
            }
            let mut gaps = [zero; STRIDE];
            // The band moves right by STRIDE. Clear the old left edge.
            self.current[start..start + 4].fill((zero, zero));
            for (offset, &residue) in aa[start..end].iter().enumerate() {
                let j = start + offset + 4;
                let mut prev = self.previous[j - STRIDE].0;
                if STRIDE == 3 {
                    for skip in [2, 4] {
                        let shifted = self.previous[j - skip].0;
                        if shifted.shifts < 2 && shifted.score - 96 > prev.score {
                            prev = Cell {
                                score: shifted.score - 96,
                                shifts: shifted.shifts + 1,
                                ..shifted
                            };
                        }
                    }
                }
                let emission = match residue {
                    21 => -96,
                    20 => -32,
                    c => scores[c as usize] as i32,
                };
                let pair = Cell {
                    score: prev.score + emission,
                    matches: prev.matches + u16::from(residue < 20),
                    ..prev
                };
                let (above, vertical) = self.previous[j];
                let vertical = above.gap(vertical);
                let gap = &mut gaps[offset % STRIDE];
                *gap = self.current[j - STRIDE].0.gap(*gap);
                let cell = zero.better(pair).better(vertical).better(*gap);
                best = best.better(cell);
                self.current[j] = (cell, vertical);
            }
            std::mem::swap(&mut self.previous, &mut self.current);
        }
        let length = marker.matrix.len();
        let aligned = usize::from(best.matches);
        // Calibrate against the score attainable on this profile, with
        // an absolute 28-unit floor for short local alignments.
        if aligned < 20 || best.score < 224 || best.score * 100 < maximum * 18 {
            return None;
        }
        Some(Hit {
            marker: id,
            complete: aligned >= marker.minimum.min((length * 4).div_ceil(5))
                && best.score * 100 >= maximum * 36,
            score: best.score,
            aligned,
            coverage: aligned as f64 / length as f64,
        })
    }
}
