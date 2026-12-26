//! Read just the lineage data used by the native estimator. Marker keys come
//! from the filenames: NAME can lack the "at<taxon>" suffix.
use super::{index::Seed, Index, Marker, ALPHABET};
use crate::MemoryLimit;
use anyhow::{bail, ensure, Context, Result};
use std::collections::{BTreeMap, BTreeSet};

pub fn valid_name(s: &str) -> bool {
    ["_odb12", "_odb12.2"].iter().any(|suffix| {
        s.strip_suffix(suffix)
            .is_some_and(|stem| valid_id(stem) && stem.len() <= 120)
    })
}

pub(super) fn valid_id(id: &str) -> bool {
    id.as_bytes().first().is_some_and(u8::is_ascii_alphanumeric)
        && id
            .bytes()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, b'_' | b'-'))
}

pub fn valid_date(date: &str) -> bool {
    date.len() == 10
        && date.bytes().enumerate().all(|(i, c)| {
            if i == 4 || i == 7 {
                c == b'-'
            } else {
                c.is_ascii_digit()
            }
        })
        && matches!(date[5..7].parse::<u8>(), Ok(1..=12))
        && matches!(date[8..].parse::<u8>(), Ok(1..=31))
}

#[derive(Default)]
pub struct Builder {
    tables: BTreeMap<String, String>,
    profiles: BTreeMap<String, Vec<[i8; 20]>>,
}

impl Builder {
    /// Feed individual files in any order, without unpacking the archive.
    pub fn add(&mut self, file: &str, text: String) -> Result<()> {
        if let Some(id) = file
            .strip_prefix("hmms/")
            .and_then(|s| s.strip_suffix(".hmm"))
        {
            ensure!(valid_id(id), "invalid marker filename {file}");
            let matrix = parse_hmm(id, &text).with_context(|| format!("invalid {file}"))?;
            ensure!(
                self.profiles.insert(id.to_owned(), matrix).is_none(),
                "duplicate {file}"
            );
        } else {
            ensure!(
                self.tables.insert(file.to_owned(), text).is_none(),
                "duplicate {file}"
            );
        }
        Ok(())
    }

    pub fn build(mut self, memory: MemoryLimit) -> Result<Index> {
        let get = |key: &str| {
            self.tables
                .get(key)
                .with_context(|| format!("missing lineage file {key}"))
        };
        let mut cfg = BTreeMap::new();
        for line in get("dataset.cfg")?
            .lines()
            .map(str::trim)
            .filter(|s| !s.is_empty() && !s.starts_with('#'))
        {
            let (k, v) = line.split_once('=').context("invalid dataset.cfg")?;
            ensure!(
                cfg.insert(k.trim(), v.trim()).is_none(),
                "duplicate dataset.cfg key {k}"
            );
        }
        let name = *cfg.get("name").context("missing dataset.cfg name")?;
        let date = *cfg.get("creation_date").context("missing creation_date")?;
        ensure!(
            valid_name(name) && valid_date(date),
            "invalid lineage name or creation_date (expected NAME_odb12 or NAME_odb12.2 and YYYY-MM-DD)"
        );
        let modern = name.ends_with("_odb12.2");
        if let Some(&version) = cfg.get("OrthoDB_version") {
            ensure!(
                if modern {
                    version == "12.2"
                } else {
                    // bacteria_odb12 also ships with release 12.1. The
                    // unsuffixed format still uses legacy length rules.
                    matches!(version, "12" | "12.0" | "12.1")
                },
                "inconsistent OrthoDB_version"
            );
        }
        let count: usize = cfg
            .get("number_of_BUSCOs")
            .context("missing number_of_BUSCOs")?
            .parse()?;
        ensure!(
            count > 0 && count <= u16::MAX as usize && count == self.profiles.len(),
            "expected {count} markers, found {} profiles",
            self.profiles.len()
        );

        let lengths = if modern || self.tables.contains_key("lengths_cutoff") {
            Some(rows(get("lengths_cutoff")?)?)
        } else {
            None
        };
        let cutoffs = rows(get("scores_cutoff")?)?;
        ensure!(
            lengths.as_ref().is_none_or(|rows| rows.len() == count) && cutoffs.len() == count,
            "lineage cutoff count mismatch"
        );
        let mut markers = Vec::with_capacity(count);
        for (id, matrix) in std::mem::take(&mut self.profiles) {
            let &[cutoff] = cutoffs
                .get(id.as_str())
                .with_context(|| format!("missing score for {id}"))?
                .as_slice()
            else {
                bail!("invalid score cutoff for {id}");
            };
            // Empirical fragment threshold. Scale by 1.10 * 8 as 44/5
            // so exact eighth-unit boundaries stay exact before rounding up.
            let fragment_floor = (cutoff * 44.0 / 5.0).ceil();
            ensure!(
                (1.0..=f64::from(i32::MAX)).contains(&fragment_floor),
                "invalid score cutoff for {id}"
            );
            let minimum = if let Some(lengths) = &lengths {
                let row = lengths
                    .get(id.as_str())
                    .with_context(|| format!("missing length for {id}"))?;
                let (center, spread) = match (modern, row.as_slice()) {
                    (true, &[median, dispersion]) => (median, dispersion),
                    (false, &[_, sigma, mean]) => (mean, sigma),
                    _ => bail!("wrong lengths_cutoff format for {name} marker {id}"),
                };
                ensure!(
                    center > 0. && spread >= 0. && center <= u16::MAX as f64,
                    "invalid length for {id}"
                );
                // The legacy mean and sigma describe aligned lengths. Modern
                // protein lengths can include many residues outside HMM match
                // states. Preserve the raw lower bound for the DNA length
                // check and cap the required aligned pairs at scoring time.
                let deviations = if modern { 3.0 } else { 2.0 };
                (center - deviations * spread).max(center * 0.6).ceil() as usize
            } else {
                // odb12 may omit lengths_cutoff. Use the same minimum for
                // aligned pairs and the DNA length gate on codon rescue.
                (matrix.len() * 4).div_ceil(5)
            };
            markers.push(Marker::new(id, matrix, minimum, fragment_floor as i32));
        }
        let mut seeds = Vec::new();
        for (i, marker) in markers.iter().enumerate() {
            let consensus: Vec<_> = marker
                .matrix
                .iter()
                .map(|row| row.iter().enumerate().max_by_key(|(_, v)| *v).unwrap().0 as u8)
                .collect();
            Seed::append(&mut seeds, i, marker.matrix.len(), &consensus);
        }
        add_ancestors(get("ancestral")?, false, &markers, &mut seeds, memory)?;
        if let Some(variants) = self.tables.get("ancestral_variants") {
            add_ancestors(variants, true, &markers, &mut seeds, memory)?;
        }
        seeds.sort_unstable();
        seeds.dedup();
        let index = Index::new(name.into(), date.into(), markers, seeds)?;
        memory.check("building completeness index")?;
        Ok(index)
    }
}

fn rows(text: &str) -> Result<BTreeMap<&str, Vec<f64>>> {
    let mut out = BTreeMap::new();
    for line in text.lines().filter(|s| !s.trim().is_empty()) {
        let mut fields = line.split_whitespace();
        let id = fields.next().unwrap();
        let values = fields
            .map(str::parse)
            .collect::<Result<Vec<f64>, _>>()
            .with_context(|| format!("invalid cutoff row {id}"))?;
        ensure!(
            values.iter().all(|x| x.is_finite()) && out.insert(id, values).is_none(),
            "invalid or duplicate cutoff row {id}"
        );
    }
    Ok(out)
}

fn add_ancestors(
    text: &str,
    variants: bool,
    markers: &[Marker],
    seeds: &mut Vec<Seed>,
    memory: MemoryLimit,
) -> Result<()> {
    let mut seen = BTreeSet::new();
    let mut records = text.trim().split('>');
    ensure!(records.next() == Some(""), "expected ancestral FASTA");
    for record in records {
        let mut lines = record.lines();
        let header = lines
            .next()
            .and_then(|l| l.split_whitespace().next())
            .context("empty ancestral ID")?;
        ensure!(seen.insert(header), "duplicate ancestor {header}");
        let id = if variants {
            header.rsplit_once('_').map_or(header, |p| p.0)
        } else {
            header
        };
        let i = markers
            .binary_search_by(|m| m.id.as_str().cmp(id))
            .ok()
            .with_context(|| format!("unknown ancestor {header}"))?;
        let mut aa = Vec::new();
        for c in lines.flat_map(|line| line.trim().bytes()) {
            ensure!(
                c.is_ascii_alphabetic() || matches!(c, b'*' | b'-'),
                "invalid ancestral amino acid in {id}"
            );
            aa.push(super::amino(c.to_ascii_uppercase()));
        }
        ensure!(!aa.is_empty(), "empty ancestor {header}");
        Seed::append(seeds, i, markers[i].matrix.len(), &aa);
        if seen.len().is_multiple_of(128) {
            memory.check("indexing lineage proteins")?;
        }
    }
    ensure!(
        !seen.is_empty() && (variants || seen.len() == markers.len()),
        "incomplete ancestral FASTA"
    );
    Ok(())
}

// Approximate background residue frequencies in
// HMMER amino alphabet order. Quantize emission log odds in eighth-bits.
const BACKGROUND: [f64; 20] = [
    0.0788, 0.0152, 0.0535, 0.0668, 0.0397, 0.0695, 0.0229, 0.0590, 0.0594, 0.0964, 0.0238, 0.0414,
    0.0483, 0.0396, 0.0541, 0.0683, 0.0541, 0.0673, 0.0114, 0.0304,
];

fn parse_hmm(id: &str, text: &str) -> Result<Vec<[i8; 20]>> {
    let mut lines = text.lines();
    ensure!(
        lines.next().is_some_and(|s| s.starts_with("HMMER3/")),
        "expected HMMER3 profile"
    );
    let mut length = None;
    let mut name = None;
    let mut amino = false;
    loop {
        let mut fields = lines.next().context("no HMM matrix")?.split_whitespace();
        match fields.next() {
            Some("NAME") => name = fields.next(),
            Some("LENG") => length = Some(fields.next().context("missing LENG")?.parse::<u16>()?),
            Some("ALPH") => amino = fields.next() == Some("amino"),
            Some("HMM") => {
                ensure!(
                    fields.map(str::as_bytes).eq(ALPHABET.as_chunks::<1>().0),
                    "invalid amino acid order"
                );
                break;
            }
            _ => {}
        }
    }
    let name = name.context("missing NAME")?;
    ensure!(
        amino
            && (name == id
                || id
                    .split_once("at")
                    .is_some_and(|(base, taxon)| base == name && taxon.parse::<u64>().is_ok())),
        "inconsistent profile NAME or ALPH for {id}"
    );
    let length = usize::from(length.context("missing LENG")?);
    let mut matrix = Vec::new();
    let mut terminated = false;
    let bg = BACKGROUND.map(|p| -p.ln());
    for line in lines.by_ref() {
        let mut fields = line.split_whitespace();
        let Some(position) = fields.next().and_then(|s| s.parse::<usize>().ok()) else {
            if line.trim() == "//" {
                terminated = true;
                break;
            }
            continue;
        };
        ensure!(
            position == matrix.len() + 1 && position <= length,
            "invalid HMM position"
        );
        let mut row = [0i8; 20];
        for (j, v) in row.iter_mut().enumerate() {
            let field = fields.next().context("missing emission")?;
            *v = if field == "*" {
                -96
            } else {
                let cost = field.parse::<f64>()?;
                ensure!(cost.is_finite() && cost >= 0., "invalid emission");
                ((bg[j] - cost) * 8.0 * std::f64::consts::LOG2_E)
                    .round()
                    .max(-96.) as i8
            };
        }
        ensure!(
            row.iter().any(|v| *v > 0) && row.iter().any(|v| *v < 0),
            "invalid match emissions"
        );
        matrix.push(row);
    }
    ensure!(
        length > 0 && matrix.len() == length && terminated && lines.all(|s| s.trim().is_empty()),
        "truncated or multiple HMM profiles"
    );
    Ok(matrix)
}
