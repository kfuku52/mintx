//! Rank only the members named by the saved map. No regrouping.
use super::*;
use std::cmp::Reverse;

#[derive(Default)]
pub(super) struct Group {
    self_mapped: bool,
    best: Option<(bool, usize, usize, Reverse<String>)>,
    pub members: usize,
    pub complete: usize,
    pub partial: usize,
}

impl Group {
    pub fn selected(&self) -> &str {
        self.best
            .as_ref()
            .map_or(".", |(_, _, _, Reverse(id))| id.as_str())
    }
    pub fn reason(&self) -> &str {
        match &self.best {
            Some((true, ..)) => "baseline_complete",
            Some(_) => "alternate_complete",
            None if self.partial > 0 => "partial_only",
            None => "no_complete",
        }
    }
}

// A short first pass over the membership table handles forward
// references. The export pass verifies every rank against actual calls.
pub(super) fn choose(path: &Path) -> Result<BTreeMap<String, Group>> {
    let mut groups = BTreeMap::<String, Group>::new();
    let mut map = Table::open(path, MAP_HEADER)?;
    while let Some(row) = map.next_row()? {
        let (id, baseline) = (row[0], row[1]);
        ensure!(
            !id.is_empty() && id != "." && !id.contains(char::is_whitespace),
            "invalid transcript ID"
        );
        let (len, aa) = (row[2].parse::<usize>()?, row[3].parse::<usize>()?);
        let g = groups.entry(baseline.into()).or_default();
        g.members += 1;
        g.self_mapped |= id == baseline;
        if aa > 0 {
            g.complete += 1;
            let rank = (id == baseline, aa, len, Reverse(id.to_owned()));
            if g.best.as_ref().is_none_or(|old| rank > *old) {
                g.best = Some(rank);
            }
        }
    }
    ensure!(
        !groups.is_empty() && groups.values().all(|g| g.self_mapped),
        "inconsistent membership in catalog map"
    );
    Ok(groups)
}
