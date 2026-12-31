//! Ordered read digests. Each run contributes only the evidence it has.
//! Repartition a run only for a possible match across different run cuts.
use super::*;
use mintx_io::{normalized_pair_id, Record};
use std::borrow::Cow;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) struct Format {
    pub archive: bool,
    pub lite: bool,
}

impl Format {
    pub fn of(run: &reads::Run) -> Self {
        Self {
            archive: is_archive(&run.left),
            lite: reads::extension(&run.left, "sralite"),
        }
    }
}

#[derive(Clone, Default)]
struct Digests {
    count: u64,
    named: Option<SampleDigest>,
    scored: Option<SampleDigest>,
    bases: Option<SampleDigest>,
    labels: Option<[SampleDigest; 2]>,
}

impl Digests {
    fn read(&mut self, r: &Record, label: Option<u8>, format: Format, plan: Format) {
        if !format.archive {
            let id = normalized_pair_id(&r.id).as_bytes();
            let named = self.named.get_or_insert_with(Default::default);
            named.sequence(id);
            named.read(r, true);
            if let Some(mate) = label {
                if self.count == 0 {
                    self.labels = Some(Default::default());
                }
                if let Some(keys) = &mut self.labels {
                    for (key, n) in keys.iter_mut().zip([mate, 3 - mate]) {
                        key.sequence(id);
                        key.update(&[n]);
                    }
                }
            } else {
                self.labels = None;
            }
        }
        if plan.archive && !format.lite {
            self.scored
                .get_or_insert_with(Default::default)
                .read(r, true);
        }
        if plan.lite {
            self.bases
                .get_or_insert_with(Default::default)
                .read(r, false);
        }
        self.count += 1;
    }

    fn finish(self) -> Key {
        Key {
            count: self.count,
            named: self.named.map(SampleDigest::finish),
            scored: self.scored.map(SampleDigest::finish),
            bases: self.bases.map(SampleDigest::finish),
            labels: self.labels.map(|l| l.map(SampleDigest::finish)),
        }
    }
}

#[derive(Clone)]
pub(super) struct Key {
    pub count: u64,
    pub named: Option<String>,
    scored: Option<String>,
    bases: Option<String>,
    labels: Option<[String; 2]>,
}

impl Key {
    fn same(&self, b: &Self) -> bool {
        if let (Some(a), Some(b)) = (&self.named, &b.named) {
            a == b
        } else if let (Some(a), Some(b)) = (&self.scored, &b.scored) {
            a == b
        } else {
            self.bases.is_some() && self.bases == b.bases
        }
    }

    fn opposite(&self, b: &Self) -> bool {
        matches!((&self.labels, &b.labels), (Some([a,_]), Some([_,b])) if a == b)
    }
}

#[derive(Clone, Copy)]
pub(super) enum Channel {
    All,
    Left,
    Right,
    Singles,
}
use Channel::*;

impl Channel {
    fn visit(self, f: &Fragment, mut add: impl FnMut(&Record)) {
        match (self, &f.right) {
            (All, right) => {
                add(&f.left);
                if let Some(r) = right {
                    add(r);
                }
            }
            (Left, Some(_)) | (Singles, None) => add(&f.left),
            (Right, Some(r)) => add(r),
            _ => {}
        }
    }
}

// Cheap negative filter for whole FASTQ declarations. Neither a name
// match nor a length match is sufficient evidence to reject a library.
#[derive(Clone, Default)]
pub(super) struct Ends {
    pub first: String,
    pub last: String,
    pub first_label: Option<u8>,
    pub last_label: Option<u8>,
}

#[derive(Clone)]
pub(super) struct Span {
    ends: Ends,
    format: Format,
    plan: Format,
    keys: [Digests; 4],
    labeled_pairs: bool,
}

impl Span {
    pub fn new(format: Format, plan: Format) -> Self {
        Self {
            format,
            plan,
            keys: Default::default(),
            ends: Ends::default(),
            labeled_pairs: true,
        }
    }

    pub fn fragment(&mut self, f: &Fragment, input: &Reads) {
        if !self.format.archive {
            let id = normalized_pair_id(&f.left.id);
            if self.keys[All as usize].count == 0 {
                self.ends.first = id.into();
                self.ends.first_label = input.single_mate_label();
            }
            id.clone_into(&mut self.ends.last);
            self.ends.last_label = input.single_mate_label();
        }
        if f.right.is_some() {
            self.labeled_pairs &= input.paired_mate_labels() == [true, true];
        }
        for channel in [All, Left, Right, Singles] {
            // FASTQ is either all singles or all pairs.
            if matches!(channel, Singles) && !self.format.archive {
                continue;
            }
            channel.visit(f, |r| {
                self.keys[channel as usize].read(
                    r,
                    input.single_mate_label(),
                    self.format,
                    self.plan,
                );
            });
        }
    }

    pub fn finish(self, pin: Option<Arc<Pin>>) -> Result<Summary> {
        let keys = self.keys.map(Digests::finish);
        let left = &keys[Left as usize];
        ensure!(
            self.labeled_pairs || left.named.is_none() || left.named != keys[Right as usize].named,
            "duplicate FASTQ mates without complementary labels"
        );
        Ok(Summary {
            keys,
            pin,
            ends: self.ends,
        })
    }
}

pub(super) struct Pin {
    pub run: reads::Run,
    pub decoded: String,
}

pub(super) struct Summary {
    pub ends: Ends,
    keys: [Key; 4],
    pin: Option<Arc<Pin>>,
}

impl Summary {
    pub fn key(&self, channel: Channel) -> &Key {
        &self.keys[channel as usize]
    }

    pub fn labelled(&self) -> bool {
        self.key(All).labels.is_some()
    }

    // The selected prefix is specified by the projection length. Drain the
    // rest too, so a changed file or decoder cannot disprove a match.
    fn divide(&self, channel: Channel, lengths: &[u64]) -> Result<Vec<Key>> {
        let pin = self.pin.as_ref().context("missing run for comparison")?;
        let mut parts = Vec::with_capacity(lengths.len());
        let mut hashes = Digests::default();
        let format = Format::of(&pin.run);
        let plan = Format {
            archive: true,
            lite: true,
        };
        let decoded = scan(&pin.run, |f, input| {
            channel.visit(f, |r| {
                if let Some(&n) = lengths.get(parts.len()) {
                    hashes.read(r, input.single_mate_label(), format, plan);
                    if hashes.count == n {
                        parts.push(std::mem::take(&mut hashes).finish());
                    }
                }
            });
            Ok(())
        })?;
        ensure!(
            decoded == pin.decoded && parts.len() == lengths.len(),
            "decoded reads changed during comparison for run {}",
            pin.run.id
        );
        Ok(parts)
    }
}

pub(super) fn scan(
    run: &reads::Run,
    mut visit: impl FnMut(&Fragment, &Reads) -> Result<()>,
) -> Result<String> {
    let (mut input, lite) = reads::open_short(run)?;
    let archive = is_archive(&run.left);
    let mut decoded = SampleDigest::default();
    let mut f = Fragment::default();
    while reads::read_short(&mut input, lite, &mut f)? {
        if archive {
            decoded.fragment(&f, !lite);
        } else {
            decoded.fastq_fragment(&f, &input);
        }
        visit(&f, &input)?;
    }
    Ok(decoded.finish())
}

// Align both projections at the union of their run boundaries. Reuse
// existing hashes for every uncut piece, including all one-to-one matches.
pub(super) struct Track<'a> {
    pub parts: &'a [Arc<Summary>],
    pub channel: Channel,
}

impl<'a> Track<'a> {
    fn ends(&self) -> impl Iterator<Item = u64> + '_ {
        self.parts.iter().scan(0, |end, s| {
            *end += s.key(self.channel).count;
            Some(*end)
        })
    }

    fn align(&self, ends: &[u64]) -> Result<Vec<Cow<'a, Key>>> {
        let mut aligned = Vec::with_capacity(ends.len());
        let mut start = 0;
        for s in self.parts {
            let key = s.key(self.channel);
            if key.count == 0 {
                continue;
            }
            let end = start + key.count;
            if ends[aligned.len()] == end {
                aligned.push(Cow::Borrowed(key));
            } else {
                let mut lengths = Vec::new();
                for &cut in &ends[aligned.len()..] {
                    lengths.push(cut - start);
                    start = cut;
                    if cut == end {
                        break;
                    }
                }
                aligned.extend(
                    s.divide(self.channel, &lengths)?
                        .into_iter()
                        .map(Cow::Owned),
                );
            }
            start = end;
        }
        Ok(aligned)
    }

    pub fn matches(&self, b: &Track<'_>, check_labels: bool) -> Result<bool> {
        if let ([a], [b_part]) = (self.parts, b.parts) {
            let (a, b) = (a.key(self.channel), b_part.key(b.channel));
            ensure!(
                a.count > 0 && a.count == b.count,
                "inconsistent read counts"
            );
            ensure!(
                !check_labels || !a.opposite(b),
                "complementary FASTQ mate streams declared as SE"
            );
            return Ok(a.same(b));
        }
        let mut ends: Vec<_> = self.ends().chain(b.ends()).filter(|&n| n > 0).collect();
        ends.sort_unstable();
        ends.dedup();
        let a = self.align(&ends)?;
        let b = b.align(&ends)?;
        ensure!(
            !ends.is_empty() && a.len() == ends.len() && b.len() == ends.len(),
            "inconsistent read boundaries"
        );
        ensure!(
            !check_labels || !a.iter().zip(&b).all(|(a, b)| a.opposite(b)),
            "complementary FASTQ mate streams declared as SE"
        );
        Ok(a.iter().zip(b).all(|(a, b)| a.same(&b)))
    }
}
